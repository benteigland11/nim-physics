## Shared, verified construction of the test runner. Every caller receives its
## own writable executable copy.
import std/[os, osproc, strutils, algorithm, json, streams, tables, times]
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import tools/test_sha256_backend
loadOptionalSha256()
when defined(posix):
  import std/posix
  proc fixtureFlock(fd: cint; operation: cint): cint {.importc: "flock", header: "<sys/file.h>".}
  var fixtureLockEx {.importc: "LOCK_EX", header: "<sys/file.h>".}: cint
  var fixtureLockUn {.importc: "LOCK_UN", header: "<sys/file.h>".}: cint

type RunnerFixture* = object
  path*: string
  code*: int
  output*: string
  shared*: bool

const
  runnerFlags = ["c", "-d:release", "--hints:off"]
  writableExe = {fpUserRead, fpUserWrite, fpUserExec, fpGroupRead, fpGroupExec,
                 fpOthersRead, fpOthersExec}
  masterExe = {fpUserRead, fpUserExec, fpGroupRead, fpGroupExec, fpOthersRead, fpOthersExec}

proc fixtureHash(path: string): string =
  var f = open(path, fmRead)
  defer: f.close()
  let h = newFastSha256()
  var buf = newString(65536)
  while true:
    let n = f.readBuffer(addr buf[0], buf.len)
    if n <= 0: break
    updateFastSha256(h, addr buf[0], n)
  finishFastSha256(h)

proc eraseFile(path: string) =
  if fileExists(path) or symlinkExists(path): removeFile(path)

proc privateCopy(source, destination: string) =
  let tmp = destination & ".copy" & $getCurrentProcessId()
  eraseFile(tmp)
  try:
    copyFile(source, tmp)
    setFilePermissions(tmp, writableExe)
    moveFile(tmp, destination)
  finally:
    eraseFile(tmp)

proc build(repoRoot, output, cache: string): tuple[output: string, code: int] =
  var args = @runnerFlags
  args.add ["--path:" & repoRoot, "--nimcache:" & cache, "-o:" & output,
            repoRoot / "tools" / "run_tests.nim"]
  let p = startProcess("nim", workingDir = repoRoot, args = args,
                       options = {poUsePath, poStdErrToStdOut})
  try:
    result.output = p.outputStream.readAll()
    result.code = p.waitForExit()
  finally:
    p.close()

proc privateBuild(repoRoot, privateDir: string): RunnerFixture =
  result.path = privateDir / "run_tests".addFileExt(ExeExt)
  try:
    createDir(privateDir)
    let b = build(repoRoot, result.path, privateDir / "nimcache_runner")
    result.code = b.code
    result.output = b.output
  except CatchableError as e:
    result.code = 1
    result.output = e.msg

proc absPath(p: string): string = normalizedPath(absolutePath(p))

proc fileRecord(p: string): string =
  if symlinkExists(p):
    result = p & "\tlink:" & expandSymlink(p)
    if fileExists(p): result.add ":" & fixtureHash(p)
  elif fileExists(p):
    result = p & "\t" & fixtureHash(p)
  else:
    result = p & "\tabsent"

proc addTree(paths: var seq[string]; dir: string; visited: var seq[string]) =
  if symlinkExists(dir):
    if dir notin paths: paths.add dir
  if not dirExists(dir):
    if dir notin paths: paths.add dir
    return
  let canonical = expandFilename(dir)
  if canonical in visited: return
  visited.add canonical
  for kind, p in walkDir(dir):
    if kind in {pcDir, pcLinkToDir}:
      if extractFilename(p) == "nimcache": continue
      paths.addTree(p, visited)
    else:
      paths.add p

proc identifierTokens(text: string): seq[string] =
  var i = 0
  while i < text.len:
    if text[i] in IdentStartChars:
      var j = i + 1
      while j < text.len and text[j] in IdentChars: inc j
      result.add text[i ..< j]
      i = j
    else: inc i

proc inputKey(repoRoot: string): string =
  let root = absPath(repoRoot)
  var paths: seq[string]
  var visited: seq[string]
  paths.addTree(root / "tools", visited)
  paths.addTree(root / "cg" / "universal_parallel_test_runner_nim", visited)
  # Follow every project module named by the runner or one of its transitive
  # dependencies. Include all matching candidates to cover path resolution.
  var modules = initTable[string, seq[string]]()
  for base in [root, root / "src", root / "tools", root / "cg"]:
    if dirExists(base):
      if base == root or base == root / "src":
        for kind, p in walkDir(base):
          if kind in {pcFile, pcLinkToFile} and p.endsWith(".nim"):
            let n = extractFilename(p).changeFileExt("")
            modules.mgetOrPut(n, @[]).add absPath(p)
      if base != root / "src" or dirExists(root / "src" / "nim_physics"):
        discard
  for base in [root / "tools", root / "cg"]:
    if dirExists(base):
      for p in walkDirRec(base, yieldFilter = {pcFile}):
        if p.endsWith(".nim") or p.endsWith(".inc"):
          let n = extractFilename(p).changeFileExt("")
          modules.mgetOrPut(n, @[]).add absPath(p)

  var queue = @[root / "tools" / "run_tests.nim"]
  var seen = initTable[string, bool]()
  while queue.len > 0:
    let p = queue.pop()
    if p in seen: continue
    seen[p] = true
    paths.add p
    if fileExists(p) and (p.endsWith(".nim") or p.endsWith(".inc")):
      for token in identifierTokens(readFile(p)):
        let local = p.parentDir / (token & ".nim")
        if fileExists(local) and local notin seen: queue.add local
        if token in modules:
          for candidate in modules[token]:
            if candidate notin seen: queue.add candidate

  var fields = @[root] & @runnerFlags
  let nim = findExe("nim")
  if nim.len == 0: raise newException(OSError, "Nim compiler not found")
  let realNim = expandFilename(nim)
  fields.add [nim, realNim, fixtureHash(realNim)]
  let version = execCmdEx(quoteShell(nim) & " --version")
  fields.add [$version.exitCode, version.output]
  for cc in ["gcc", "cc", "clang", getEnv("CC")]:
    if cc.len == 0: continue
    let exe = findExe(cc)
    fields.add cc
    if exe.len > 0:
      let actual = expandFilename(exe)
      fields.add [actual, fixtureHash(actual)]
    else: fields.add "absent"

  for start in [root / "tools", root, absPath(getCurrentDir())]:
    for d in parentDirs(start, fromRoot = true, inclusive = true):
      for name in ["nim.cfg", "config.nims", "nimble.paths"]:
        paths.add d / name
  for name in ["nim.cfg", "config.nims"]:
    paths.add realNim.parentDir.parentDir / "config" / name
    paths.add getConfigDir() / "nim" / name
  for name in ["run_tests.nims", "run_tests.nim.cfg", "run_tests.cfg", "run_tests.nimcfg"]:
    paths.add root / "tools" / name
  paths.add root / "nim_physics.nimble"

  var sorted: seq[string]
  for p in paths:
    let a = absPath(p)
    if a notin sorted: sorted.add a
  sorted.sort()
  for p in sorted: fields.add fileRecord(p)

  var env: seq[string]
  for k, v in envPairs():
    if k notin ["NIM_PHYSICS_SHARED_RUNNER_DIR", "NIM_PHYSICS_GROUP_MEMBER"]:
      env.add canonicalEncode([k, v])
  env.sort()
  fields.add canonicalEncode(env)
  fastSha256Hex(canonicalEncode(fields))

proc acquireTestRunner*(repoRoot, privateDir: string): RunnerFixture =
  let sharedDir = getEnv("NIM_PHYSICS_SHARED_RUNNER_DIR")
  if sharedDir.len == 0:
    return privateBuild(repoRoot, privateDir)
  when not defined(posix):
    return privateBuild(repoRoot, privateDir)
  else:
    result.path = privateDir / "run_tests".addFileExt(ExeExt)
    result.code = 1
    if not dirExists(sharedDir) or symlinkExists(sharedDir):
      return privateBuild(repoRoot, privateDir)
    var fd: cint = -1
    let master = sharedDir / "run_tests".addFileExt(ExeExt)
    let meta = sharedDir / "runner.json"
    let temp = sharedDir / "run_tests.tmp".addFileExt(ExeExt)
    try:
      createDir(privateDir)
      fd = posix.open((sharedDir / "lock").cstring, O_RDWR or O_CREAT, Mode(0o600))
      if fd < 0: raise newException(IOError, "cannot open shared runner lock")
      while fixtureFlock(fd, fixtureLockEx) != 0:
        if errno != EINTR: raise newException(IOError, "cannot lock shared runner")
      let before = inputKey(repoRoot)
      var valid = false
      try:
        if fileExists(master) and not symlinkExists(master) and
           fileExists(meta) and not symlinkExists(meta):
          let m = parseJson(readFile(meta))
          valid = m.kind == JObject and m{"key"}.getStr == before and
                  m{"sha256"}.getStr == fixtureHash(master) and
                  fpUserExec in getFilePermissions(master)
      except CatchableError:
        valid = false
      if not valid:
        eraseFile(meta)
        eraseFile(temp)
        let b = build(repoRoot, temp, sharedDir / "nimcache")
        result.output = b.output
        result.code = b.code
        if b.code != 0:
          return
        if not fileExists(temp):
          result.code = 1
          result.output.add "\nshared runner build produced no executable\n"
          return
        let after = inputKey(repoRoot)
        if after != before:
          result.code = 1
          result.output.add "\nrunner inputs changed during compilation\n"
          return
        let digest = fixtureHash(temp)
        setFilePermissions(temp, masterExe)
        eraseFile(master)
        moveFile(temp, master)
        let mt = meta & ".tmp"
        writeFile(mt, $(%*{"key": before, "sha256": digest}) & "\n")
        moveFile(mt, meta)
      privateCopy(master, result.path)
      let m = parseJson(readFile(meta))
      if fixtureHash(result.path) != m{"sha256"}.getStr:
        eraseFile(result.path)
        raise newException(IOError, "private runner copy does not match shared runner")
      result.code = 0
      result.shared = valid
    except CatchableError as e:
      result.code = 1
      result.output.add "\n" & e.msg
    finally:
      if fd >= 0:
        eraseFile(temp)
        discard fixtureFlock(fd, fixtureLockUn)
        discard posix.close(fd)
