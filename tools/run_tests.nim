## nim-physics parallel test runner (Build Slice 59, spec: vault Note 235;
## Build Slice 69, spec: vault Note 275).
## Default 'nimble test' entry point. Compiles every <tests-dir>/test_*.nim once,
## runs it (unsharded or as verified shards) on a bounded pool of worker threads,
## and fails on any failed, crashed, timed-out, regressed or missing file.
##
## Usage: run_tests [-j:N] [--debug | --fast] [--resume | --rebuild | --no-binary-cache]
##                  [--only:SUBSTR]... [--timeout:SEC]
##                  [--flags:"..."] [--no-shards] [--budget:warn|strict]
##                  [--update-time-budget] [--update-shards] [--update-baseline]
##                  [--tests-dir:DIR] [--build-dir:DIR] [--src-path:DIR] [--nim:EXE]
## Env: NIM_PHYSICS_TEST_JOBS (worker count), NIM_PHYSICS_TEST_ARGS (extra args).
import std/[os, osproc, strutils, tables, times, monotimes, parseopt, locks, streams,
            algorithm, json]
when defined(posix):
  import std/posix
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import cg/universal_bench_stats_nim/src/bench_stats_lib

const
  keySchema = "s69-v2"
  keyPrefix = "s69-v2:"

type
  Phase = object
    job, phase: string
    startS, seconds: float
    exitCode: int
    reused: bool
  Job = object
    id: string
    fi: int
    shard: int                  ## -1 for an unsharded file
    selectors: seq[string]
    key: string
    reused: bool
    queued: bool
    completed: bool
    exitCode, okCount, failedCount: int
    timedOut: bool
    seconds: float
  FileState = object
    name, file, bin, tempBin, cache, meta: string
    args, effective: seq[string]
    compileKey, cacheHash: string
    keyOk: bool
    cold: bool
    sharded, stale: bool
    plan: ShardPlan
    hasPlan: bool
    jobs: seq[int]
    remaining: int
    needCompile: bool
    compileOutput: string
    activeSeconds: float
    phases: seq[Phase]
    reusedShards: int
    result: RunResult
    finished: bool
    sourceHash: string
    compileFailed, compileTimedOut: bool
    compileExit: int
    savedLog, binaryKey, cacheBlocked, depMode, decision, initialPerTest: string
    dependencies: seq[string]
    compilerInvoked, binaryHit, uncacheable, resumePartial, inputsInvalid: bool
    priorUnavailable, sourceChanged: bool
    lookupS: float
  Pending = object
    job: int
    estimate: float

var
  gPerTest: seq[string]
  gFiles: seq[FileState]
  gJobs: seq[Job]
  gPending: seq[Pending]
  gActive: int
  gLock: Lock
  gChan: Channel[int]
  gProcs: seq[Process]
  gStarts: seq[float]
  gTimedOut: seq[bool]
  gTimeout: float
  gCompileTimeout: float
  gCompiling: seq[bool]
  gNim: string
  gEcho: bool
  gSerial: bool
  gResPath: string
  gRunDir: string
  gOrigin: MonoTime
  gSharedKey: string
  gSharedOk: bool
  gFinalChanges: seq[tuple[name, detail: string]]

proc nowS(): float =
  float(inNanoseconds(getMonoTime() - gOrigin)) / 1e9

proc f3(x: float): string = formatFloat(x, ffDecimal, 3)

proc safeRead(path: string): string =
  if fileExists(path): readFile(path) else: ""

proc removeIfExists(path: string) =
  if fileExists(path) or symlinkExists(path): removeFile(path)

proc atomicWrite(path, content: string) =
  let tmp = path & ".tmp" & $getCurrentProcessId()
  writeFile(tmp, content)
  moveFile(tmp, path)

proc die(msg: string; code = 2) {.noreturn.} =
  echo "run_tests: ", msg
  quit(code)

proc sidecarPath(id: string): string = gRunDir / "resume" / (id & ".json")
proc jobLogPath(id: string): string = gRunDir / "jobs" / (id & ".log")

proc normAbs(path: string): string = normalizedPath(absolutePath(path))

proc pathLabel(path: string): string =
  let a = normAbs(path)
  let cwd = normAbs(getCurrentDir())
  let r = relativePath(a, cwd)
  if r == ".." or r.startsWith(".." & DirSep) or isAbsolute(r): a else: r

proc fileIdentity(path: string): string =
  ## Explicit present/absent encoding for a configuration or root file.
  if symlinkExists(path):
    result = "link:" & canonicalEncode([expandSymlink(path)])
    if fileExists(path): result.add " content:" & sha256Hex(readFile(path))
  elif fileExists(path):
    result = "file:" & sha256Hex(readFile(path))
  elif dirExists(path):
    raise newException(IOError, "expected a file, found directory: " & path)
  else:
    result = "absent"

proc isPerTestConfig(name: string): bool =
  if not name.startsWith("test_"): return false
  let ext = splitFile(name).ext
  ext in [".nims", ".cfg", ".nimcfg"]

type SourceCollector = object
  entries: Table[string, string]
  testDirs: seq[string]

proc collectTree(c: var SourceCollector; root, dir: string; widgetTree: bool) =
  for kind, path in walkDir(dir, checkDir = true):
    let name = extractFilename(path)
    let ext = splitFile(name).ext
    let inTests = normAbs(dir) in c.testDirs
    if widgetTree and name in [".validation_stamp.json", "changelog.json"]:
      continue
    if kind in {pcDir, pcLinkToDir} and widgetTree and name == "nimcache":
      continue
    if inTests:
      if name.startsWith("test_") and ext notin [".nim", ".nims", ".cfg", ".nimcfg"] and
         kind notin {pcDir, pcLinkToDir}:
        continue
      if name in ["shards.json", "expected_ok.tsv", "timings_seed.tsv", "time_budget.tsv"] or
         isPerTestConfig(name):
        continue
    if name in ["timings_seed.tsv", "time_budget.tsv"] and kind == pcFile:
      continue
    let label = pathLabel(path)
    case kind
    of pcDir:
      c.collectTree(root, path, widgetTree)
    of pcLinkToDir:
      c.entries[label] = "link:" & expandSymlink(path)
    of pcLinkToFile:
      var v = "link:" & expandSymlink(path)
      if fileExists(path): v.add " content:" & sha256Hex(readFile(path))
      c.entries[label] = v
    of pcFile:
      c.entries[label] = "file:" & sha256Hex(readFile(path))

proc computeSourceKey(testsDir, srcPath: string): string =
  var c = SourceCollector(entries: initTable[string, string](),
                          testDirs: @[normAbs("tests"), normAbs(testsDir)])
  var roots: seq[tuple[dir: string, widget: bool]]
  for d in ["src", "tests", "cg", "tools", srcPath, testsDir]:
    let a = normAbs(d)
    var found = false
    for r in roots:
      if r.dir == a: found = true
    if not found: roots.add (a, a == normAbs("cg"))
  var fields: seq[string]
  for r in roots:
    let label = pathLabel(r.dir)
    if symlinkExists(r.dir):
      c.entries[label] = "link:" & expandSymlink(r.dir)
      if dirExists(r.dir): c.collectTree(r.dir, r.dir, r.widget)
    elif dirExists(r.dir):
      c.collectTree(r.dir, r.dir, r.widget)
    else:
      c.entries[label] = "absent"
  for f in ["nim_physics.nimble", "config.nims", "nim.cfg", ".gitignore"]:
    c.entries[pathLabel(f)] = fileIdentity(f)
  var keys: seq[string]
  for k in c.entries.keys: keys.add k
  keys.sort()
  for k in keys:
    fields.add k
    fields.add c.entries[k]
  canonicalKey(keyPrefix, "sources", fields)

proc resolveExe(exe: string): string =
  var found = ""
  if isAbsolute(exe) or DirSep in exe:
    if fileExists(exe): found = absolutePath(exe)
  else:
    found = findExe(exe)
  if found.len == 0: return ""
  expandFilename(found)

proc captureCommand(exe: string; args: openArray[string]): string =
  # Worker threads also recheck the toolchain. Serialize process creation with
  # runStreamed so concurrent spawns cannot interfere with each other's pipes.
  acquire(gLock)
  let p = try: startProcess(exe, args = args, options = {poUsePath, poStdErrToStdOut})
          finally: release(gLock)
  try:
    result = p.outputStream.readAll()
    let code = p.waitForExit()
    if code != 0:
      raise newException(OSError, exe & " " & args.join(" ") & " exited " & $code)
  finally:
    p.close()

type Toolchain = object
  fields: seq[string]
  configPaths: seq[string]
  nimVersion: string
  ok: bool

proc addSystemConfigs(paths: var seq[string]; exe: string) =
  if exe.len == 0: return
  let prefix = exe.parentDir.parentDir
  for name in ["nim.cfg", "config.nims"]:
    let p = prefix / "config" / name
    if p notin paths: paths.add p

proc detectToolchain(): Toolchain =
  result.ok = true
  try:
    let nimPath = resolveExe(gNim)
    if nimPath.len == 0: raise newException(OSError, "cannot find Nim compiler: " & gNim)
    result.nimVersion = captureCommand(nimPath, ["--version"])
    result.fields.add ["nim", nimPath, sha256Hex(readFile(nimPath)), result.nimVersion]
    addSystemConfigs(result.configPaths, nimPath)
    # A compiler wrapper delegates to the Nim installation. Include that
    # installation's configuration when the wrapper has no configuration itself.
    let ownCfg = nimPath.parentDir.parentDir / "config" / "nim.cfg"
    if not fileExists(ownCfg):
      let pathNim = resolveExe("nim")
      if pathNim.len > 0 and pathNim != nimPath:
        addSystemConfigs(result.configPaths, pathNim)
  except CatchableError as e:
    result.ok = false
    echo "WARN compiler identity unavailable; resume disabled: ", e.msg

  var compilers = @["gcc", "cc", "clang"]
  if existsEnv("CC") and getEnv("CC").len > 0:
    let cc = getEnv("CC")
    if cc notin compilers: compilers.add cc
  for cc in compilers:
    try:
      var found = resolveExe(cc)
      if found.len == 0 and cc == getEnv("CC"):
        let parts = cc.splitWhitespace()
        if parts.len > 1: found = resolveExe(parts[0])
      if found.len == 0:
        result.fields.add ["cc", cc, "absent"]
        if cc == getEnv("CC"):
          raise newException(OSError, "cannot find CC compiler: " & cc)
      else:
        let version = captureCommand(found, ["--version"]).splitLines()
        let info = getFileInfo(found)
        result.fields.add ["cc", cc, found, (if version.len > 0: version[0] else: ""),
                           $info.size, $info.lastWriteTime.toUnixFloat]
    except CatchableError as e:
      result.ok = false
      echo "WARN C compiler identity unavailable; resume disabled: ", e.msg
  result.fields.add [hostOS, hostCPU]
  for name in ["NIMCACHE", "NIMBLE_DIR", "NIMFLAGS", "CC", "CFLAGS", "CPPFLAGS",
               "LDFLAGS", "CXX", "CXXFLAGS", "LIBRARY_PATH", "C_INCLUDE_PATH",
               "CPLUS_INCLUDE_PATH", "GCC_EXEC_PREFIX", "COMPILER_PATH",
               "NIMTEST_OUTPUT_LVL", "NIMTEST_ABORT_ON_ERROR"]:
    result.fields.add name
    result.fields.add (if existsEnv(name): "present:" & getEnv(name) else: "absent")

proc commonConfigs(testsDir: string; tc: Toolchain): seq[string] =
  var paths: seq[string]
  proc add(path: string) =
    let a = normAbs(path)
    if a notin paths: paths.add a
  for d in parentDirs(normAbs(testsDir), fromRoot = true, inclusive = true):
    add(d / "nim.cfg")
    add(d / "config.nims")
  add(getCurrentDir() / "nim.cfg")
  add(getCurrentDir() / "config.nims")
  for p in tc.configPaths: add(p)
  if tc.configPaths.len == 0:
    let n = findExe(gNim)
    add(n.parentDir.parentDir / "config" / "nim.cfg")
    add(n.parentDir.parentDir / "config" / "config.nims")
  for name in ["nim.cfg", "config.nims"]:
    add(getConfigDir() / "nim" / name)
  for p in paths:
    result.add p
    result.add fileIdentity(p)

proc perFileConfig(testsDir, name: string): seq[string] =
  for ext in [".nims", ".cfg", ".nimcfg"]:
    let p = testsDir / (name & ext)
    result.add pathLabel(p)
    result.add fileIdentity(p)

proc tsvClean(s: string): string =
  s.multiReplace(("\t", " "), ("\n", " "), ("\r", " "))

proc invalidateJob(id: string) =
  removeIfExists(sidecarPath(id))

proc ownedSidecar(filename, name: string): bool =
  if filename == name & ".json": return true
  let prefix = name & "__shard"
  if filename.startsWith(prefix) and filename.endsWith(".json"):
    let mid = filename[prefix.len ..< filename.len - 5]
    return mid.len > 0 and mid.allCharsInSet(Digits)
  false

proc clearFileSidecars(name: string) =
  var doomed: seq[string]
  for p in walkFiles(gRunDir / "resume" / "*"):
    if ownedSidecar(extractFilename(p), name): doomed.add p
  for p in doomed: removeIfExists(p)

proc clearShardLogs(name: string) =
  var doomed: seq[string]
  let prefix = name & "__shard"
  for p in walkFiles(gRunDir / (name & "__shard*.log")):
    let fn = extractFilename(p)
    if fn.startsWith(prefix) and fn.endsWith(".log"):
      let mid = fn[prefix.len ..< fn.len - 4]
      if mid.len > 0 and mid.allCharsInSet(Digits): doomed.add p
  for p in doomed: removeIfExists(p)

proc loadReusable(j: var Job; f: FileState): bool =
  if not f.keyOk or j.key.len == 0: return false
  try:
    let sp = sidecarPath(j.id)
    if not fileExists(sp): return false
    let n = strictJson(readFile(sp))
    if n.kind != JObject: return false
    if n{"schema"}.getStr != keySchema or n{"job"}.getStr != j.id or
       n{"file"}.getStr != f.name or n{"key"}.getStr != j.key:
      return false
    let r = n{"result"}
    if r.isNil or r.kind != JObject: return false
    if r{"exit_code"}.isNil or r{"exit_code"}.kind != JInt or r["exit_code"].getInt != 0:
      return false
    if r{"failed"}.isNil or r["failed"].kind != JInt or r["failed"].getInt != 0:
      return false
    if r{"timed_out"}.isNil or r["timed_out"].kind != JBool or r["timed_out"].getBool:
      return false
    if r{"ok"}.isNil or r["ok"].kind != JInt: return false
    let lp = jobLogPath(j.id)
    if not fileExists(lp): return false
    let log = readFile(lp)
    if sha256Hex(log) != n{"log_sha256"}.getStr: return false
    if f.sharded and verifyShardLog(f.plan, j.shard, log).len > 0: return false
    let cl = gRunDir / (f.name & ".compile.log")
    if not fileExists(cl) or sha256Hex(readFile(cl)) != n{"compile_log_sha256"}.getStr:
      # A partial resume may recompile and change compiler diagnostics. The job
      # output itself remains valid; compilation diagnostics are checked below
      # for fully reused files.
      if not fileExists(cl): return false
    j.exitCode = 0
    j.okCount = r["ok"].getInt
    j.failedCount = 0
    j.timedOut = false
    return true
  except CatchableError:
    return false

proc shardResults(f: FileState): seq[ShardResult] =
  for ji in f.jobs:
    let j = gJobs[ji]
    if j.completed:
      let lp = jobLogPath(j.id)
      if fileExists(lp):
        result.add ShardResult(index: j.shard, exitCode: j.exitCode,
                               timedOut: j.timedOut, log: readFile(lp))
proc runStreamed(w, ji: int; exe: string; args: seq[string]; countMarkers: bool;
                 output: var string): int =
  # Spawn under gLock: otherwise a child spawned by another worker can inherit
  # this child's pipe write end and the reader never sees EOF.
  let started = nowS()
  acquire(gLock)
  let p = try: startProcess(exe, args = args, options = {poUsePath, poStdErrToStdOut})
          finally: release(gLock)
  acquire(gLock)
  gProcs[w] = p
  gStarts[w] = started
  gCompiling[w] = not countMarkers
  gTimedOut[w] = false
  release(gLock)
  var suite = ""
  var previous = started
  var waitError = ""
  try:
    let outS = p.outputStream
    var line = ""
    while outS.readLine(line):
      output.add line
      output.add "\n"
      if gEcho:
        stdout.writeLine(line)
        stdout.flushFile()
      if countMarkers:
        if line.startsWith("[Suite] "):
          suite = line[8 .. ^1]
        let st = markerStatus(line)
        if st.len > 0:
          let t = nowS()
          let name = line.strip[(st.len + 2) .. ^1].strip
          if st == "OK": inc gJobs[ji].okCount
          elif st == "FAILED": inc gJobs[ji].failedCount
          acquire(gLock)
          try:
            gPerTest.add [tsvClean(gFiles[gJobs[ji].fi].name), tsvClean(gJobs[ji].id),
                          tsvClean(suite & "::" & name), f3(t - previous)].join("\t")
          finally: release(gLock)
          previous = t
  except CatchableError as e:
    waitError = e.msg
    try: p.kill() except CatchableError: discard
  result = p.waitForExit()
  acquire(gLock)
  gProcs[w] = nil
  let timed = gTimedOut[w]
  gStarts[w] = -1
  release(gLock)
  p.close()
  if timed: gJobs[ji].timedOut = true
  if waitError.len > 0:
    output.add "run_tests: failed to read output: " & waitError & "\n"
    if result == 0: result = 127

proc shardEstimate(f: FileState; shard: int): float =
  for i in f.plan.shards[shard]:
    result += f.plan.inventory[i].seconds
  if result <= 0: result = unknownTiming

# Build Slice 71: filesystem and process operations for verified binary reuse.

type
  BinarySnapshot = object
    ok: bool
    files: Table[string, string]       ## absolute lexical path -> identity
    analysis: Table[string, SourceAnalysis]
    configs: seq[string]
    configProblems: seq[tuple[path, problem: string]]
    inventory: string
    tools: string
    environment: string
    roots: seq[string]
    allowed: seq[string]
    stdlib: string
    tc: Toolchain
    testsDir, srcPath: string
    light: bool

var
  gSnap: BinarySnapshot
  gRebuild, gNoBinaryCache: bool
  gModeName: string
  gCustomFlags: bool
  gLockFd: cint = -1
  gHashSeconds: float

proc addHashTime(start: MonoTime) =
  let s = float(inNanoseconds(getMonoTime() - start)) / 1e9
  acquire(gLock)
  gHashSeconds += s
  release(gLock)

proc streamHash(path: string): tuple[hash: string, size: int] =
  let start = getMonoTime()
  var f = open(path, fmRead)
  try:
    var state = initSha256()
    var buf = newString(1024 * 1024)
    while true:
      let n = f.readBuffer(addr buf[0], buf.len)
      if n <= 0: break
      if n < buf.len: buf.setLen(n)
      state.updateSha256(buf)
      result.size += n
      if n < 1024 * 1024: break
    result.hash = state.finishSha256()
  finally:
    f.close()
    addHashTime(start)

proc smallHash(data: string): string =
  let start = getMonoTime()
  result = sha256Hex(data)
  addHashTime(start)

proc under(path, root: string): bool =
  path == root or path.startsWith(if root.endsWith($DirSep): root else: root & $DirSep)

proc canonicalOrEmpty(path: string): string =
  try: expandFilename(path)
  except CatchableError: ""

proc dependencyIdentity(path: string): string =
  ## Content and link identity; modification times are never consulted.
  let a = normAbs(path)
  var fields = @[a]
  try:
    if symlinkExists(a):
      fields.add "symlink"
      fields.add expandSymlink(a)
    else:
      fields.add "none"
      fields.add ""
    if fileExists(a):
      let info = getFileInfo(a)
      if info.isSpecial or info.kind != pcFile:
        raise newException(IOError, "not a regular file: " & a)
      fields.add "file"
      fields.add streamHash(a).hash
      fields.add expandFilename(a)
    else:
      fields.add "missing"
  except CatchableError:
    fields.add "unreadable"
  let cwd = normAbs(getCurrentDir())
  if under(a, cwd):
    var parents: seq[string]
    var d = a.parentDir
    while d.len > 0 and under(d, cwd) and d != cwd:
      parents.add d
      let next = d.parentDir
      if next == d: break
      d = next
    parents.reverse()
    for parent in parents:
      if symlinkExists(parent):
        fields.add "parent-link"
        fields.add parent
        fields.add expandSymlink(parent)
        fields.add canonicalOrEmpty(parent)
  canonicalEncode(fields)

proc presentIdentity(path: string): string =
  try:
    if symlinkExists(path) or fileExists(path) or dirExists(path):
      if dirExists(path) and not symlinkExists(path): return "directory"
      if symlinkExists(path) and dirExists(path):
        return canonicalEncode(["directory-link", expandSymlink(path), canonicalOrEmpty(path)])
      return dependencyIdentity(path)
    return "absent"
  except CatchableError:
    return "unreadable"

proc sortedFields(t: Table[string, string]): string =
  var keys: seq[string]
  for k in t.keys: keys.add k
  keys.sort()
  var fields: seq[string]
  for k in keys:
    fields.add k
    fields.add t[k]
  sha256Hex(canonicalEncode(fields))

proc resolveStdlib(tc: Toolchain): string =
  var exe = resolveExe(gNim)
  if exe.len > 0:
    let lib = exe.parentDir.parentDir / "lib"
    if fileExists(lib / "system.nim"): return normAbs(lib)
  exe = resolveExe("nim")
  if exe.len > 0:
    let lib = exe.parentDir.parentDir / "lib"
    if fileExists(lib / "system.nim"): return normAbs(lib)
  ""

proc walkSnapshot(s: var BinarySnapshot; dir: string; widgetTree, toolsTree: bool;
                  testsDirs: seq[string]; inventory, tools: var Table[string, string]) =
  for kind, path0 in walkDir(dir, checkDir = true):
    let path = normAbs(path0)
    let name = extractFilename(path)
    let ext = splitFile(name).ext
    if toolsTree:
      case kind
      of pcDir:
        s.walkSnapshot(path, false, true, testsDirs, inventory, tools)
      of pcLinkToDir:
        tools[path] = canonicalEncode(["link", expandSymlink(path)])
      else:
        tools[path] = dependencyIdentity(path)
        s.files[path] = tools[path]
      continue
    if widgetTree and name in [".validation_stamp.json", "changelog.json"]: continue
    if widgetTree and name == "nimcache" and kind in {pcDir, pcLinkToDir}: continue
    if ext == ".nim":
      inventory["module:" & path] = "nim"
    if kind in {pcLinkToDir, pcLinkToFile}:
      inventory["link:" & path] = canonicalEncode([expandSymlink(path), canonicalOrEmpty(path)])
    case kind
    of pcDir:
      s.walkSnapshot(path, widgetTree, false, testsDirs, inventory, tools)
    of pcLinkToDir:
      discard
    of pcLinkToFile, pcFile:
      # Cache verification never needs generated executable files sitting beside tests.
      if normAbs(dir) in testsDirs and name.startsWith("test_") and
         ext notin [".nim", ".nims", ".cfg", ".nimcfg"]:
        continue
      if not s.light and path notin s.files:
        s.files[path] = dependencyIdentity(path)

proc addAnalyzed(s: var BinarySnapshot; path: string) =
  let a = normAbs(path)
  if a in s.analysis or not fileExists(a): return
  try:
    s.analysis[a] = analyzeSource(readFile(a))
  except CatchableError:
    s.analysis[a] = SourceAnalysis(safety: csUncached, reasons: @["unreadable source"])

proc needsSourceAnalysis(path: string): bool =
  splitFile(path).ext in [".nim", ".nims", ".inc", ""] or splitFile(path).ext == ".nimble"

proc takeSnapshot(testsDir, srcPath: string; tc: Toolchain; previous: seq[string] = @[];
                  full = true; selected: seq[string] = @[]): BinarySnapshot =
  result.ok = tc.ok
  result.testsDir = testsDir
  result.srcPath = srcPath
  result.tc = tc
  result.light = not full
  var inventory = initTable[string, string]()
  var tools = initTable[string, string]()
  try:
    let testsDirs = @[normAbs("tests"), normAbs(testsDir)]
    for d in ["src", "tests", "cg", srcPath, testsDir]:
      let a = normAbs(d)
      if a notin result.roots: result.roots.add a
    for a in result.roots:
      if symlinkExists(a):
        inventory["link:" & a] = canonicalEncode([expandSymlink(a), canonicalOrEmpty(a)])
      if dirExists(a):
        block:
          result.walkSnapshot(a, a == normAbs("cg"), false, testsDirs, inventory, tools)
      elif not fileExists(a):
        inventory["root:" & a] = "absent"
    let toolsDir = normAbs("tools")
    if dirExists(toolsDir):
      result.walkSnapshot(toolsDir, false, true, testsDirs, inventory, tools)
    result.inventory = sortedFields(inventory)
    result.tools = sortedFields(tools)
    result.stdlib = resolveStdlib(tc)
    if result.stdlib.len == 0: result.ok = false
    for a in result.roots & @[toolsDir]:
      result.allowed.add a
      let c = canonicalOrEmpty(a)
      if c.len > 0 and c notin result.allowed: result.allowed.add c

    result.configs = commonConfigs(testsDir, tc)
    for p in [getCurrentDir() / "nim_physics.nimble",
              getCurrentDir() / "nimble.paths",
              testsDir / "nimble.paths"]:
      result.configs.add normAbs(p)
      result.configs.add fileIdentity(p)
    var cfgPaths: seq[string]
    var i = 0
    while i < result.configs.len:
      cfgPaths.add normAbs(result.configs[i])
      i += 2
    for p in cfgPaths:
      if not fileExists(p): continue
      var system = false
      for c in tc.configPaths:
        if normAbs(c) == p: system = true
      var kind = "cfg"
      if p.endsWith(".nims"): kind = "nims"
      elif p.endsWith(".nimble"): kind = "nimble"
      elif p.endsWith("nimble.paths"):
        # Its identity is part of the key; any package it resolves to is checked
        # against the allowed dependency locations below.
        continue
      let problem = analyzeConfig(readFile(p), kind,
        rootConfig = p == normAbs("config.nims") or p == normAbs("nim.cfg"),
        systemConfig = system)
      if problem.len > 0: result.configProblems.add (path: p, problem: problem)

    var env: seq[string]
    for name in ["NIMCACHE", "NIMBLE_DIR", "NIMFLAGS", "CC", "CFLAGS", "CPPFLAGS",
                 "LDFLAGS", "CXX", "CXXFLAGS", "LIBRARY_PATH", "C_INCLUDE_PATH",
                 "CPLUS_INCLUDE_PATH", "GCC_EXEC_PREFIX", "COMPILER_PATH",
                 "NIMTEST_OUTPUT_LVL", "NIMTEST_ABORT_ON_ERROR", "PATH"]:
      env.add name
      env.add sha256Hex(if existsEnv(name): "present:" & getEnv(name) else: "absent")
    result.environment = sha256Hex(canonicalEncode(env))

    for p in previous:
      let a = normAbs(p)
      if a notin result.files:
        result.files[a] = dependencyIdentity(a)
    if full and result.stdlib.len > 0:
      for path in walkDirRec(result.stdlib):
        if path.endsWith(".nim"):
          let a = normAbs(path)
          if a notin result.files:
            result.files[a] = dependencyIdentity(a)
    if full:
      var analyze: seq[string]
      for path in result.files.keys:
        if not (result.stdlib.len > 0 and under(path, result.stdlib)) and
           needsSourceAnalysis(path):
          analyze.add path
      for path in analyze:
        result.addAnalyzed(path)
  except CatchableError as e:
    result.ok = false
    echo "WARN binary cache identity unavailable: ", e.msg

proc isStdlib(s: BinarySnapshot; path: string): bool =
  if s.stdlib.len == 0: return false
  if under(path, s.stdlib): return true
  let c = canonicalOrEmpty(s.stdlib)
  c.len > 0 and under(path, c)

proc inAllowed(s: BinarySnapshot; path: string): bool =
  for r in s.allowed:
    if under(path, r): return true
  false

proc globalCovers(path, testsDir, srcPath: string): bool =
  ## Whether computeSourceKey includes this file's content.
  let a = normAbs(path)
  if a in [normAbs("nim_physics.nimble"), normAbs("config.nims"), normAbs("nim.cfg"),
           normAbs(".gitignore")]:
    return fileExists(a)
  for d in ["src", "tests", "cg", "tools", srcPath, testsDir]:
    let root = normAbs(d)
    if a != root and under(a, root):
      let rel = relativePath(a, root)
      let parts = rel.split(DirSep)
      var dir = root
      var ok = true
      for k in 0 ..< parts.len:
        let part = parts[k]
        if root == normAbs("cg"):
          if part in [".validation_stamp.json", "changelog.json"]: ok = false
          if k < parts.len - 1 and part == "nimcache": ok = false
        if normAbs(dir) in [normAbs("tests"), normAbs(testsDir)]:
          let e = splitFile(part).ext
          if k == parts.len - 1 and part.startsWith("test_") and
             e notin [".nim", ".nims", ".cfg", ".nimcfg"]: ok = false
          if k < parts.len - 1:
            if part in ["shards.json", "expected_ok.tsv", "timings_seed.tsv", "time_budget.tsv"] or
               isPerTestConfig(part): ok = false
          else:
            if part in ["shards.json", "expected_ok.tsv", "timings_seed.tsv", "time_budget.tsv"] or
               isPerTestConfig(part): ok = false
        if k == parts.len - 1 and part in ["timings_seed.tsv", "time_budget.tsv"]: ok = false
        dir = dir / part
        if k < parts.len - 1 and symlinkExists(dir): ok = false
      if ok and fileExists(a): return true
  false

proc resolveLiteral(input, source: string; s: BinarySnapshot): tuple[ok: bool, path: string] =
  if input.len == 0 or isAbsolute(input): return
  let a = normAbs(source.parentDir / input)
  let b = normAbs(getCurrentDir() / input)
  var chosen = ""
  if a == b:
    if fileExists(a): chosen = a
  else:
    let ea = fileExists(a)
    let eb = fileExists(b)
    if ea and eb: return
    if ea: chosen = a
    elif eb: chosen = b
  if chosen.len > 0 and globalCovers(chosen, s.testsDir, s.srcPath):
    return (true, chosen)

proc widgetDirectories(path: string): seq[string] =
  let cwd = normAbs(getCurrentDir())
  for base in [cwd / "cg", cwd / "src" / "cg"]:
    if path != base and under(path, base):
      let rel = relativePath(path, base).split(DirSep)
      if rel.len >= 2:
        let w = base / rel[0]
        if w notin result: result.add w

type KeyResult = object
  ok: bool
  key: string
  mode: DependencyMode
  reason: string

proc fileKey(s: BinarySnapshot; f: FileState; dependencies: seq[string];
             globalKey: string; globalOk: bool): KeyResult =
  if not s.ok or not f.keyOk:
    result.reason = "source or toolchain identity unavailable"
    return
  if gNoBinaryCache:
    result.reason = "binary cache disabled"
    return
  when not defined(posix):
    result.reason = "platform has no exclusive runner lock"
    return
  if f.cacheBlocked.len > 0:
    result.reason = f.cacheBlocked
    return
  if s.configProblems.len > 0:
    result.reason = s.configProblems[0].path & ": " & s.configProblems[0].problem
    return
  try:
    var perConfig: seq[string]
    for ext in [".nims", ".cfg", ".nimcfg"]:
      let p = normAbs(s.testsDir / (f.name & ext))
      perConfig.add p
      perConfig.add presentIdentity(p)
      if fileExists(p):
        let problem = analyzeConfig(readFile(p), if ext == ".nims": "nims" else: "cfg")
        if problem.len > 0:
          result.reason = p & ": " & problem
          return
    var deps = dependencies
    deps.sort()
    let root = normAbs(f.file)
    if deps.len == 0 or root notin deps:
      result.reason = "dependency capture is empty or lacks the root test"
      return
    var depFields, widgets: seq[string]
    var mode = dmExact
    for d in deps:
      if d notin s.files:
        result.reason = "dependency outside the initial snapshot: " & d
        return
      if not fileExists(d):
        result.reason = "missing dependency: " & d
        return
      let canon = canonicalOrEmpty(d)
      let std = s.isStdlib(d)
      let stdCanon = canon.len > 0 and s.isStdlib(canon)
      if not ((s.inAllowed(d) or std) and canon.len > 0 and (s.inAllowed(canon) or stdCanon)):
        result.reason = "external dependency: " & d
        return
      depFields.add (if d == root: "root" else: "dependency")
      depFields.add s.files[d]
      if not (std or stdCanon):
        var analysis: SourceAnalysis
        if d in s.analysis:
          analysis = s.analysis[d]
        else:
          analysis = analyzeSource(readFile(d))
        case analysis.safety
        of csExact: discard
        of csUncached:
          result.reason = d & ": " & analysis.reasons.join(", ")
          return
        of csGlobal:
          for input in analysis.literalInputs:
            let resolved = resolveLiteral(input, d, s)
            if not resolved.ok:
              result.reason = d & ": unresolved or ambiguous compile-time input " & input
              return
          mode = dmGlobal
    var widgetSet: seq[string]
    for d in deps:
      for w in widgetDirectories(d) & widgetDirectories(canonicalOrEmpty(d)):
        if w notin widgetSet: widgetSet.add w
    widgetSet.sort()
    for w in widgetSet:
      let meta = w / "widget.json"
      var version = "absent"
      if fileExists(meta):
        try:
          let j = strictJson(readFile(meta))
          let m = j{"meta"}
          if not m.isNil and m.kind == JObject and not m{"version"}.isNil:
            version = $m{"version"}
          else: version = "invalid"
        except CatchableError:
          version = "invalid"
      widgets.add canonicalEncode([w, presentIdentity(meta), version])
    if mode == dmGlobal and not globalOk:
      result.reason = "global source identity unavailable"
      return
    var groups: seq[InputGroup]
    groups.add (name: "identity", fields: @[binarySchema, "processing-v1", f.name,
                normAbs(getCurrentDir()), gModeName, $gCustomFlags])
    groups.add (name: "arguments", fields: f.effective)
    groups.add (name: "toolchain", fields: @[sha256Hex(canonicalEncode(s.tc.fields))])
    groups.add (name: "dependencies", fields: depFields)
    groups.add (name: "widgets", fields: widgets)
    var configs = s.configs
    configs.add perConfig
    groups.add (name: "configuration", fields: configs)
    groups.add (name: "inventory", fields: @[s.inventory])
    groups.add (name: "runner", fields: @[s.tools])
    groups.add (name: "environment", fields: @[s.environment])
    var modeFields = @[$mode]
    if mode == dmGlobal: modeFields.add globalKey
    groups.add (name: "dependency_mode", fields: modeFields)
    result.mode = mode
    result.key = compileInputKey(groups)
    result.ok = true
  except CatchableError as e:
    result.ok = false
    result.reason = e.msg

proc executableBinary(path: string): bool =
  try:
    if symlinkExists(path) or not fileExists(path): return false
    let info = getFileInfo(path, followSymlink = false)
    if info.kind != pcFile or info.isSpecial: return false
    when defined(posix):
      let perms = info.permissions
      if (perms * {fpUserExec, fpGroupExec, fpOthersExec}) == {}: return false
      return posix.access(path.cstring, X_OK) == 0
    else:
      return true
  except CatchableError:
    return false

type Lookup = object
  decision: ReuseDecision
  metadataPresent, metadataValid: bool
  metadata: BinaryMetadata
  key: KeyResult
  log: string

proc lookupBinary(f: FileState): Lookup =
  result.decision = rdMissing
  result.metadataPresent = fileExists(f.meta) or symlinkExists(f.meta)
  if result.metadataPresent:
    try:
      if symlinkExists(f.meta): raise newException(IOError, "metadata is a symlink")
      result.metadata = parseBinaryMetadata(readFile(f.meta), f.name)
      result.metadataValid = true
    except CatchableError:
      result.metadataValid = false

  var inputsMatch, binaryMatch, logMatch, executable = false
  if result.metadataValid:
    result.key = fileKey(gSnap, f, result.metadata.dependencies, gSharedKey, gSharedOk)
    inputsMatch = result.key.ok and result.key.key == result.metadata.binaryKey and
                  result.key.mode == result.metadata.mode
    if f.resumePartial and result.metadata.compileKey != f.compileKey:
      inputsMatch = false
    if inputsMatch and not gRebuild:
      try:
        executable = executableBinary(f.bin)
        if executable:
          let b = streamHash(f.bin)
          binaryMatch = b.size == result.metadata.binarySize and b.hash == result.metadata.binarySha256
      except CatchableError:
        binaryMatch = false
      try:
        if fileExists(f.savedLog) and not symlinkExists(f.savedLog):
          result.log = readFile(f.savedLog)
          logMatch = smallHash(result.log) == result.metadata.compileLogSha256
      except CatchableError:
        logMatch = false
  result.decision = decideBinaryReuse(result.metadataPresent, result.metadataValid,
    inputsMatch, binaryMatch, logMatch, executable, gRebuild)
  # A missing or incompatible Nim-cache marker must be rebuilt by a real
  # compilation; otherwise every later run would remain classified as cold.
  if result.decision == rdHit and f.cold:
    result.decision = rdInputsChanged

proc dropMetadata(f: FileState) =
  if dirExists(f.meta) and not symlinkExists(f.meta):
    raise newException(IOError, "cannot remove binary metadata: " & f.meta)
  removeIfExists(f.meta)
  if fileExists(f.meta) or symlinkExists(f.meta):
    raise newException(IOError, "cannot remove binary metadata: " & f.meta)

proc removeLeftovers(f: FileState) =
  removeIfExists(f.tempBin)
  let dir = f.meta.parentDir
  let prefixes = [extractFilename(f.meta) & ".tmp", extractFilename(f.savedLog) & ".tmp"]
  var doomed: seq[string]
  for p in walkFiles(dir / "*"):
    let n = extractFilename(p)
    for prefix in prefixes:
      if n.startsWith(prefix) and n[prefix.len .. ^1].allCharsInSet(Digits):
        doomed.add p
  for p in doomed: removeIfExists(p)

proc commonIdentity(s: BinarySnapshot): string =
  canonicalEncode(s.configs & @[s.inventory, s.tools, s.environment, s.stdlib] & s.tc.fields)

proc perTestIdentities(testsDir, name: string): string =
  var fields: seq[string]
  for ext in [".nims", ".cfg", ".nimcfg"]:
    let p = normAbs(testsDir / (name & ext))
    fields.add presentIdentity(p)
  canonicalEncode(fields)

proc freshProblem(f: FileState; dependencies: seq[string]): string =
  ## Recheck discovered inputs and common inputs immediately after compilation.
  try:
    let tc = detectToolchain()
    let fresh = takeSnapshot(gSnap.testsDir, gSnap.srcPath, tc, full = false)
    if not gSnap.ok:
      # Without an initial identity no reusable metadata is published, but still
      # make sure the root test did not change.
      if fileExists(f.file) and f.sourceHash.len > 0 and sha256Hex(readFile(f.file)) != f.sourceHash:
        return "root test changed during compilation"
      return ""
    if not fresh.ok or commonIdentity(fresh) != commonIdentity(gSnap):
      return "common inputs changed during compilation"
    if perTestIdentities(gSnap.testsDir, f.name) != f.initialPerTest:
      return "test configuration changed during compilation"
    for d in dependencies:
      let current = dependencyIdentity(d)
      if d in gSnap.files:
        if current != gSnap.files[d]:
          return "input changed during compilation: " & d
      elif gSnap.inAllowed(d) or gSnap.isStdlib(d):
        # Includes can name files with unusual extensions that were omitted from
        # the initial stdlib list; project files are all present.
        if d notin gSnap.files and not gSnap.isStdlib(d):
          return "new input appeared during compilation: " & d
      for w in widgetDirectories(d):
        let wp = w / "widget.json"
        let initial = if wp in gSnap.files: gSnap.files[wp] else: "absent"
        let nowId = if fileExists(wp) or symlinkExists(wp): dependencyIdentity(wp) else: "absent"
        if initial != nowId:
          return "widget metadata changed during compilation: " & wp
    if fileExists(f.file):
      if sha256Hex(readFile(f.file)) != f.sourceHash:
        return "root test changed during compilation"
    else:
      return "root test disappeared during compilation"
  except CatchableError as e:
    return "cannot verify inputs after compilation: " & e.msg
  ""

when defined(posix):
  proc cFlock(fd: cint; operation: cint): cint {.importc: "flock", header: "<sys/file.h>".}

proc acquireRunnerLock(buildDir: string) =
  when defined(posix):
    try:
      createDir(buildDir)
      let path = buildDir / "runner.lock"
      let fd = posix.open(path.cstring, O_RDWR or O_CREAT or O_CLOEXEC, Mode(0o644))
      if fd < 0: die("cannot open runner lock: " & path)
      discard posix.fcntl(fd, F_SETFD, FD_CLOEXEC)
      while true:
        if cFlock(fd, cint(2 or 4)) == 0: break
        if errno == EINTR: continue
        discard posix.close(fd)
        die("another test runner holds the lock on " & path)
      gLockFd = fd
    except OSError as e:
      die("cannot acquire runner lock: " & e.msg)
    except IOError as e:
      die("cannot acquire runner lock: " & e.msg)

proc compileFile(w, ji: int) =
  let fi = gJobs[ji].fi
  let start = nowS()
  var output = ""
  var code = 127
  var hit = false
  try:
    let lookupStart = nowS()
    var found = Lookup(decision: rdMissing)
    if not gNoBinaryCache:
      found = lookupBinary(gFiles[fi])
    gFiles[fi].lookupS = nowS() - lookupStart
    if gRebuild:
      gFiles[fi].decision = $rdForced
    elif gNoBinaryCache:
      gFiles[fi].decision = "uncached"
    else:
      gFiles[fi].decision = $found.decision

    if found.decision == rdHit:
      hit = true
      output = found.log
      atomicWrite(gRunDir / (gFiles[fi].name & ".compile.log"), output)
      gFiles[fi].binaryKey = found.key.key
      gFiles[fi].dependencies = found.metadata.dependencies
      gFiles[fi].depMode = $found.metadata.mode
      gFiles[fi].binaryHit = true
      code = 0
    else:
      dropMetadata(gFiles[fi])
      removeLeftovers(gFiles[fi])
      gFiles[fi].compilerInvoked = true
      code = runStreamed(w, ji, gNim, gFiles[fi].args, false, output)
      let parsed = splitProcessingOutput(output)
      output = parsed.cleaned
      if gJobs[ji].timedOut:
        output.add "run_tests: compilation timed out\n"
        if code == 0: code = 124
      elif code != 0:
        output.add "run_tests: compilation failed with exit code " & $code & "\n"
      else:
        var deps: seq[string]
        for p in parsed.paths:
          let a = normAbs(p)
          if a notin deps: deps.add a
        deps.sort()
        var checked = deps
        let root = normAbs(gFiles[fi].file)
        if root notin checked: checked.add root
        let problem = freshProblem(gFiles[fi], checked)
        if problem.len > 0:
          gFiles[fi].inputsInvalid = true
          raise newException(IOError, problem)
        if not fileExists(gFiles[fi].tempBin):
          raise newException(IOError, "compiler did not produce a binary")
        if dirExists(gFiles[fi].bin) and not symlinkExists(gFiles[fi].bin):
          raise newException(IOError, "binary destination is a directory")

        var key = KeyResult()
        if parsed.valid:
          key = fileKey(gSnap, gFiles[fi], deps, gSharedKey, gSharedOk)
        else:
          key.reason = "dependency capture failed"
        moveFile(gFiles[fi].tempBin, gFiles[fi].bin)
        atomicWrite(gFiles[fi].savedLog, output)
        atomicWrite(gRunDir / (gFiles[fi].name & ".compile.log"), output)
        if key.ok:
          let b = streamHash(gFiles[fi].bin)
          let m = BinaryMetadata(test: gFiles[fi].name, compileKey: gFiles[fi].compileKey,
            binaryKey: key.key, mode: key.mode, dependencies: deps,
            binarySha256: b.hash, binarySize: b.size, compileLogSha256: smallHash(output))
          if gJobs[ji].timedOut:
            raise newException(IOError, "compilation timed out before publication")
          atomicWrite(gFiles[fi].meta, encodeBinaryMetadata(m))
          gFiles[fi].binaryKey = key.key
          gFiles[fi].dependencies = deps
          gFiles[fi].depMode = $key.mode
        else:
          gFiles[fi].uncacheable = true
          gFiles[fi].depMode = "none"
          gFiles[fi].dependencies = deps
          acquire(gLock)
          echo "NOTE ", gFiles[fi].name, ": binary not cached: ", key.reason
          release(gLock)
        if gFiles[fi].cacheHash.len > 0:
          createDir(gFiles[fi].cache)
          atomicWrite(gFiles[fi].cache / "runner_cache.json",
                      $(%*{"schema": 1, "compiler_options_hash": gFiles[fi].cacheHash}) & "\n")
  except CatchableError as e:
    output.add "run_tests: failed to start: " & e.msg & "\n"
    if code == 0 or code == 127: code = 127
    try: dropMetadata(gFiles[fi]) except CatchableError: discard
  let elapsed = nowS() - start
  acquire(gLock)
  try:
    gFiles[fi].compileOutput = output
    gFiles[fi].phases.add Phase(job: gJobs[ji].id, phase: "compile", startS: start,
                               seconds: elapsed, exitCode: code,
                               reused: hit and gFiles[fi].resumePartial)
    gFiles[fi].needCompile = false
  finally: release(gLock)
  try:
    atomicWrite(gRunDir / (gFiles[fi].name & ".compile.log"), output)
  except CatchableError as e:
    code = 127
    try: dropMetadata(gFiles[fi]) except CatchableError: discard
    acquire(gLock)
    gFiles[fi].compileOutput.add "run_tests: cannot write compile log: " & e.msg & "\n"
    gFiles[fi].phases[^1].exitCode = code
    release(gLock)
  if code != 0:
    gJobs[ji].exitCode = code
  else:
    gJobs[ji].exitCode = 0

proc saveSuccess(ji: int) =
  let fi = gJobs[ji].fi
  if not gFiles[fi].keyOk or gJobs[ji].key.len == 0: return
  let j = gJobs[ji]
  if j.exitCode != 0 or j.failedCount != 0 or j.timedOut: return
  let log = readFile(jobLogPath(j.id))
  if gFiles[fi].sharded and verifyShardLog(gFiles[fi].plan, j.shard, log).len > 0: return
  let compileLog = readFile(gRunDir / (gFiles[fi].name & ".compile.log"))
  let side = %*{
    "schema": keySchema, "job": j.id, "file": gFiles[fi].name, "key": j.key,
    "result": {"exit_code": j.exitCode, "ok": j.okCount, "failed": j.failedCount,
               "timed_out": j.timedOut, "seconds": j.seconds},
    "log_sha256": sha256Hex(log),
    "compile_log_sha256": sha256Hex(compileLog)}
  atomicWrite(sidecarPath(j.id), $side & "\n")

proc executeJob(w, ji: int) =
  let fi = gJobs[ji].fi
  let shard = gJobs[ji].shard
  let start = nowS()
  var output = ""
  var code = 127
  try:
    invalidateJob(gJobs[ji].id)
    var args: seq[string]
    if shard >= 0:
      args = shardSelectors(gFiles[fi].plan, shard)
      if args.len == 0: raise newException(ValueError, "empty selector list")
    code = runStreamed(w, ji, gFiles[fi].bin, args, true, output)
  except CatchableError as e:
    output.add "run_tests: failed to start: " & e.msg & "\n"
    code = 127
  let elapsed = nowS() - start
  gJobs[ji].exitCode = code
  gJobs[ji].seconds = elapsed
  try:
    atomicWrite(jobLogPath(gJobs[ji].id), output)
    if shard >= 0:
      atomicWrite(gRunDir / (gJobs[ji].id & ".log"), output)
    saveSuccess(ji)
  except CatchableError as e:
    gJobs[ji].exitCode = 127
    echo "WARN ", gFiles[fi].name, ": cannot save job output: ", e.msg
  gJobs[ji].completed = true
  acquire(gLock)
  try:
    gFiles[fi].phases.add Phase(job: gJobs[ji].id, phase: "run", startS: start,
                               seconds: elapsed, exitCode: gJobs[ji].exitCode)
  finally: release(gLock)

proc finalizeFile(fi: int) =
  ## Called when every job of the file has finished.
  var r = RunResult(name: gFiles[fi].name)
  var runLog = ""
  let cpath = gRunDir / (gFiles[fi].name & ".compile.log")
  let compileLog = gFiles[fi].compileOutput
  try:
    if gFiles[fi].sharded:
      let sr = shardResults(gFiles[fi])
      let agg = aggregateShards(gFiles[fi].plan, sr)
      runLog = agg.merged
      r.okCount = agg.okCount
      r.failedCount = agg.failedCount
      for ji in gFiles[fi].jobs:
        if gJobs[ji].timedOut: r.timedOut = true
        if gJobs[ji].exitCode != 0 and r.exitCode == 0:
          r.exitCode = gJobs[ji].exitCode
      if not agg.passed and r.exitCode == 0: r.exitCode = 1
    else:
      let ji = gFiles[fi].jobs[0]
      r.exitCode = gJobs[ji].exitCode
      r.okCount = gJobs[ji].okCount
      r.failedCount = gJobs[ji].failedCount
      r.timedOut = gJobs[ji].timedOut
      runLog = safeRead(jobLogPath(gJobs[ji].id))
    if gFiles[fi].compileFailed:
      r.exitCode = gFiles[fi].compileExit
      r.timedOut = r.timedOut or gFiles[fi].compileTimedOut
      runLog = ""
      r.okCount = 0
      r.failedCount = 0
      if gFiles[fi].sharded:
        for ji in gFiles[fi].jobs:
          if gJobs[ji].reused:
            runLog.add safeRead(jobLogPath(gJobs[ji].id))
            r.okCount += gJobs[ji].okCount
    if not fileExists(cpath) or readFile(cpath) != compileLog:
      atomicWrite(cpath, compileLog)
    atomicWrite(gRunDir / (gFiles[fi].name & ".run.log"), runLog)
    atomicWrite(gRunDir / (gFiles[fi].name & ".log"), compileLog & runLog)
    if gFiles[fi].stale:
      let diff = inventoryDiff(gFiles[fi].plan, runLog)
      acquire(gLock)
      try:
        for d in diff: echo "NOTE ", gFiles[fi].name, ": ", d
      finally: release(gLock)
  except CatchableError as e:
    r.exitCode = 127
    echo "WARN ", gFiles[fi].name, ": cannot finalize logs: ", e.msg

  acquire(gLock)
  try:
    var recorded = 0.0
    var compileIdx = -1
    for i, ph in gFiles[fi].phases:
      if not ph.reused: recorded += ph.seconds
      if ph.phase == "compile" and compileIdx < 0: compileIdx = i
    let bookkeeping = max(0.0, gFiles[fi].activeSeconds - recorded)
    if compileIdx < 0:
      gFiles[fi].phases.add Phase(job: gFiles[fi].name, phase: "compile",
                                 startS: nowS(), seconds: bookkeeping, exitCode: 0)
    else:
      gFiles[fi].phases[compileIdx].seconds += bookkeeping
    r.seconds = recorded + bookkeeping
    gFiles[fi].result = r
    gFiles[fi].finished = true
  finally: release(gLock)

proc addFinalBookkeeping(fi: int; extra: float) =
  acquire(gLock)
  try:
    gFiles[fi].result.seconds += extra
    for i in 0 ..< gFiles[fi].phases.len:
      if gFiles[fi].phases[i].phase == "compile":
        gFiles[fi].phases[i].seconds += extra
        break
  finally: release(gLock)

proc nextTestIsBetter(a, b: Pending): bool =
  if gSerial:
    return gFiles[gJobs[a.job].fi].name < gFiles[gJobs[b.job].fi].name
  if a.estimate != b.estimate: return a.estimate > b.estimate
  gJobs[a.job].id < gJobs[b.job].id

proc worker(w: int) {.thread.} =
  {.cast(gcsafe).}:
    while true:
      var ji = -1
      while ji < 0:
        var done = false
        acquire(gLock)
        if gPending.len > 0:
          var best = 0
          for i in 1 ..< gPending.len:
            if nextTestIsBetter(gPending[i], gPending[best]): best = i
          ji = gPending[best].job
          gPending.delete(best)
          inc gActive
        elif gActive == 0:
          done = true
        release(gLock)
        if done: return
        if ji < 0: sleep(5)

      let fi = gJobs[ji].fi
      let start = nowS()
      try:
        acquire(gLock)
        let needs = gFiles[fi].needCompile
        release(gLock)
        var compiled = true
        if needs:
          compileFile(w, ji)
          compiled = gJobs[ji].exitCode == 0 and not gJobs[ji].timedOut
        if compiled:
          if gFiles[fi].sharded:
            acquire(gLock)
            try:
              for other in gFiles[fi].jobs:
                if other != ji and not gJobs[other].completed and
                   not gJobs[other].queued and not gJobs[other].reused:
                  gJobs[other].queued = true
                  gPending.add Pending(job: other,
                    estimate: shardEstimate(gFiles[fi], gJobs[other].shard))
            finally: release(gLock)
          executeJob(w, ji)
        else:
          acquire(gLock)
          try:
            gFiles[fi].compileFailed = true
            gFiles[fi].compileExit = gJobs[ji].exitCode
            gFiles[fi].compileTimedOut = gJobs[ji].timedOut
            gJobs[ji].completed = true
            for other in gFiles[fi].jobs:
              if other != ji and not gJobs[other].completed:
                dec gFiles[fi].remaining
          finally: release(gLock)
      except CatchableError as e:
        gJobs[ji].exitCode = 127
        gJobs[ji].completed = true
        acquire(gLock)
        try:
          gFiles[fi].compileFailed = gFiles[fi].compileFailed or gFiles[fi].needCompile
          if gFiles[fi].needCompile:
            gFiles[fi].compileExit = 127
            for other in gFiles[fi].jobs:
              if other != ji and not gJobs[other].completed and not gJobs[other].queued:
                dec gFiles[fi].remaining
          echo "WARN ", gFiles[fi].name, ": ", e.msg
        finally: release(gLock)

      acquire(gLock)
      gFiles[fi].activeSeconds += nowS() - start
      dec gFiles[fi].remaining
      let last = gFiles[fi].remaining == 0
      release(gLock)

      if last:
        let finalStart = nowS()
        finalizeFile(fi)
        addFinalBookkeeping(fi, nowS() - finalStart)
        gChan.send(fi)

      acquire(gLock)
      dec gActive
      release(gLock)

proc killAll() =
  {.cast(gcsafe).}:
    acquire(gLock)
    for p in gProcs:
      if p != nil:
        try: p.kill() except CatchableError: discard
    release(gLock)

proc onCtrlC() {.noconv.} =
  killAll()
  stdout.writeLine("\nrun_tests: interrupted; completed results kept in " & gResPath &
    "; rerun with: nimble test --resume")
  stdout.flushFile()
  when defined(posix):
    exitnow(130)   # _exit: quit() from the hook runs thread/exit teardown and reports 127
  else:
    quit(130)
proc restrictedFlag(flag: string): bool =
  if not flag.startsWith("-"): return false
  var x = flag
  var i = 0
  while i < x.len and x[i] == '-': inc i
  x = x[i .. ^1]
  for j, c in x:
    if c in {':', '='}:
      x = x[0 ..< j]
      break
  x = x.toLowerAscii.multiReplace(("_", ""), ("-", ""))
  x in ["o", "out", "nimcache", "compileonly", "hints", "hint", "processing",
        "listfullpaths", "genscript", "gendeps", "gencdeps", "run", "r"]

proc loadAverage(): JsonNode =
  try:
    let parts = readFile("/proc/loadavg").splitWhitespace()
    if parts.len > 0:
      let v = parseFloat(parts[0])
      if finite(v): return %v
  except CatchableError:
    discard
  newJNull()

proc readTimings(path: string; timings: var Table[string, float]) =
  for line in safeRead(path).splitLines:
    let f = line.split('\t')
    if f.len != 2 or f[0].len == 0: continue
    try:
      let v = parseFloat(f[1])
      if finite(v) and v >= 0: timings[f[0]] = v
      else: timings[f[0]] = unknownTiming
    except ValueError:
      timings[f[0]] = unknownTiming

proc phaseTotals(f: FileState): tuple[compile, run: float] =
  for ph in f.phases:
    if ph.phase == "compile": result.compile += ph.seconds
    elif ph.phase == "run": result.run += ph.seconds

proc jobKey(f: FileState; shard: int; baseline: Table[string, int]): string =
  var fields = @[f.compileKey, "expected",
    (if f.name in baseline: $baseline[f.name] else: "absent")]
  if shard < 0:
    fields.add "unsharded"
    if f.stale:
      fields.add "stale-manifest"
      fields.add shardPlanHash(f.plan)
  else:
    let selectors = shardSelectors(f.plan, shard)
    fields.add ["shard", $shard, $f.plan.shards.len, $selectors.len]
    fields.add selectors
    fields.add shardPlanHash(f.plan)
  canonicalKey(keyPrefix, "job", fields)

proc legacyComparable(h: JsonNode): bool =
  if not h.hasKey("budget_class"): return true
  h{"budget_class"}.getStr == "F" and
    h{"source_change_class"}.getStr notin ["broad", "unavailable"]

proc main() =
  initLock(gLock)
  var jobs = min(countProcessors(), 8)
  let envJobs = getEnv("NIM_PHYSICS_TEST_JOBS")
  if envJobs.len > 0:
    try: jobs = parseInt(envJobs)
    except ValueError: die("invalid NIM_PHYSICS_TEST_JOBS: " & envJobs)
  var testsDir = "tests"
  var buildDir = "build"
  var srcPath = "src"
  var custom: seq[string]
  var resume, updateBaseline, debugMode, fastMode, noShards = false
  var customFlags, updateBudget, updateShards = false
  var budgetMode = "warn"
  var only: seq[string]
  gNim = "nim"
  var argv = commandLineParams()
  let envArgs = getEnv("NIM_PHYSICS_TEST_ARGS")
  if envArgs.len > 0: argv.add envArgs.splitWhitespace
  var p = initOptParser(argv)
  try:
    for kind, key, val in p.getopt():
      case key
      of "j", "jobs": jobs = parseInt(val)
      of "fast": fastMode = true
      of "debug": debugMode = true
      of "flags":
        customFlags = true
        custom.add val.splitWhitespace
      of "resume": resume = true
      of "rebuild": gRebuild = true
      of "no-binary-cache": gNoBinaryCache = true
      of "help", "h":
        echo "Usage: run_tests [-j:N] [--debug | --fast] [--resume | --rebuild | --no-binary-cache]"
        echo "                 [--only:SUBSTR]... [--timeout:SEC] [--flags:FLAGS] [--no-shards]"
        echo "                 [--budget:warn|strict] [--update-time-budget] [--update-shards]"
        echo "                 [--update-baseline] [--tests-dir:DIR] [--build-dir:DIR]"
        echo "                 [--src-path:DIR] [--nim:EXE]"
        echo "Default: execute every test, reusing only verified compiled binaries."
        echo "--rebuild: compile every selected file, retaining per-file Nim caches."
        echo "--no-binary-cache: compile normally and publish no reusable binary metadata."
        quit(0)
      of "only": only.add val
      of "timeout": gTimeout = parseFloat(val)
      of "compile-timeout":
        gCompileTimeout = parseFloat(val)
        if gCompileTimeout <= 0 or not finite(gCompileTimeout):
          die("--compile-timeout must be a positive finite number")
      of "update-baseline": updateBaseline = true
      of "tests-dir": testsDir = val
      of "build-dir": buildDir = val
      of "src-path": srcPath = val
      of "nim": gNim = val
      of "no-shards": noShards = true
      of "budget": budgetMode = val
      of "update-time-budget": updateBudget = true
      of "update-shards": updateShards = true
      else: die("unknown option " & key)
  except ValueError as e:
    die("invalid option: " & e.msg)
  if int(resume) + int(gRebuild) + int(gNoBinaryCache) > 1:
    die("--resume, --rebuild and --no-binary-cache are mutually exclusive")
  if debugMode and fastMode: die("--debug and --fast cannot be combined")
  if budgetMode notin ["warn", "strict"]: die("unknown budget mode: " & budgetMode)
  if updateShards and resume: die("--update-shards cannot be combined with --resume")
  for f in custom:
    if restrictedFlag(f): die("custom flag is not allowed: " & f)
  jobs = max(1, jobs)
  gEcho = jobs == 1
  gSerial = jobs == 1

  gOrigin = getMonoTime()
  let loadStart = loadAverage()

  let mode = if debugMode: "debug" elif fastMode: "fast" else: "default"
  var extra: seq[string]
  if debugMode: extra.add "--opt:none"
  if fastMode: extra.add "--opt:speed"
  extra.add custom
  let alternate = mode != "default" or customFlags
  let cacheMode = if customFlags and mode == "default": "custom"
                  elif customFlags: mode & "-custom"
                  else: mode

  let realProject = normAbs(testsDir) == normAbs("tests")
  let runDir = buildDir / "test_runs" / "current"
  gRunDir = runDir

  var manifest: seq[string]
  var fileOf = initTable[string, string]()
  for f in walkFiles(testsDir / "test_*.nim"):
    let n = f.extractFilename.changeFileExt("")
    var keep = only.len == 0
    for o in only:
      if o in n: keep = true
    if keep:
      manifest.add n; fileOf[n] = f
  manifest.sort()

  let shardPath = testsDir / "shards.json"
  var shards = ShardManifest(files: initOrderedTable[string, ShardPlan]())
  if fileExists(shardPath) or symlinkExists(shardPath):
    try:
      shards = parseShardManifest(readFile(shardPath))
      if only.len == 0:
        for n in shards.files.keys:
          if not fileExists(testsDir / (n & ".nim")):
            raise newException(ValueError, "manifest entry for missing test file: " & n)
    except CatchableError as e:
      die("invalid shard manifest " & shardPath & ": " & e.msg)

  if updateShards:
    var selected: seq[string]
    for n in manifest:
      if n in shards.files: selected.add n
    manifest = selected

  let baselinePath = testsDir / "expected_ok.tsv"
  let baseline = decodeIntTable(safeRead(baselinePath))
  if only.len == 0 and not updateShards:
    for n in baseline.keys:
      if n notin fileOf: manifest.add n   # deleted/renamed test files surface as MISSING
  if manifest.len == 0:
    echo "run_tests: no ", testsDir / "test_*.nim", " files matched"
    quit(1)

  let budgetPath = testsDir / "time_budget.tsv"
  let budgetPresent = fileExists(budgetPath) or symlinkExists(budgetPath)
  var budget: TimeBudget
  if budgetPresent:
    try: budget = parseTimeBudget(readFile(budgetPath))
    except CatchableError as e:
      die("invalid time budget " & budgetPath & ": " & e.msg)

  acquireRunnerLock(buildDir)
  createDir(runDir); createDir(runDir / "resume"); createDir(runDir / "jobs")
  createDir(buildDir / "tests"); createDir(buildDir / "nimcache")
  writeFile(runDir / "manifest.txt", manifest.join("\n") & "\n")
  gResPath = runDir / "results.tsv"

  let pb = max(1, countProcessors() div jobs)
  var sharedKey = ""
  var sharedOk = true
  try:
    sharedKey = computeSourceKey(testsDir, srcPath)
  except CatchableError as e:
    sharedOk = false
    echo "WARN source identity unavailable; resume disabled: ", e.msg
  let tc = detectToolchain()
  var configs: seq[string]
  try:
    configs = commonConfigs(testsDir, tc)
  except CatchableError as e:
    sharedOk = false
    echo "WARN compiler configuration unavailable; resume disabled: ", e.msg

  gSharedKey = sharedKey
  gSharedOk = sharedOk
  gModeName = mode
  gCustomFlags = customFlags
  var previousDeps: seq[string]
  for n in manifest:
    let mp = buildDir / "tests" / (n & ".build.json")
    if fileExists(mp):
      try:
        previousDeps.add parseBinaryMetadata(readFile(mp), n).dependencies
      except CatchableError:
        discard
  gSnap = takeSnapshot(testsDir, srcPath, tc, previousDeps)
  var blocked = ""
  for flag in custom:
    let parsed = splitFlag(flag)
    if not parsed.hasDash or not cacheableFlag(parsed.name, parsed.value):
      blocked = "custom flag disables binary reuse: " & flag
      break

  let flagsHash = sha256Hex(canonicalEncode(extra & @[$customFlags]))[0 ..< 16]
  var allJobFields: seq[string]
  for n in manifest:
    if n notin fileOf: continue
    var f = FileState(name: n, file: fileOf[n], keyOk: sharedOk and tc.ok, needCompile: true)
    f.bin = absolutePath(buildDir / "tests" / n.addFileExt(ExeExt))
    f.tempBin = absolutePath(buildDir / "tests" / (n & ".compile").addFileExt(ExeExt))
    f.meta = buildDir / "tests" / (n & ".build.json")
    f.cache = if alternate: buildDir / "nimcache_alt" / n / (cacheMode & "-" & flagsHash)
              else: buildDir / "nimcache" / n
    f.savedLog = buildDir / "tests" / (n & ".compile.log")
    f.cacheBlocked = blocked
    f.initialPerTest = perTestIdentities(testsDir, n)
    f.args = @["c", "--path:" & srcPath, "--parallelBuild:" & $pb,
               "--nimcache:" & f.cache, "-o:" & f.tempBin]
    f.args.add extra
    f.args.add ["--hints:on", "--hint:all:off", "--processing:filenames", "--listFullPaths:on"]
    f.args.add f.file
    for a in f.args:
      if a.startsWith("--nimcache:") or a.startsWith("-o:") or a.startsWith("--parallelBuild:"):
        continue
      f.effective.add a
    # Preserve the global resume identity and Nim-cache marker: reporting
    # dependencies does not change the generated code.
    var legacyEffective: seq[string] = @["c", "--hints:off", "--path:" & srcPath]
    legacyEffective.add extra
    legacyEffective.add f.file
    var config: seq[string]
    var sourceHash = ""
    try:
      config = perFileConfig(testsDir, n)
      sourceHash = sha256Hex(readFile(f.file))
      f.sourceHash = sourceHash
      let fields = @[sharedKey, n, sourceHash, mode, $customFlags,
                     $legacyEffective.len] & legacyEffective & config & configs & tc.fields
      f.compileKey = canonicalKey(keyPrefix, "compile", fields)
      var compilerOptions: seq[string]
      for a in legacyEffective:
        if a != f.file: compilerOptions.add a
      f.cacheHash = canonicalKey("", "cache",
        @[mode, $customFlags] & @[canonicalEncode(compilerOptions),
          canonicalEncode(config), tc.nimVersion])
    except CatchableError as e:
      f.keyOk = false
      f.compileKey = ""
      echo "WARN ", n, ": identity unavailable; resume disabled: ", e.msg

    f.cold = true
    try:
      let marker = f.cache / "runner_cache.json"
      if fileExists(marker) and f.cacheHash.len > 0:
        let m = parseJson(readFile(marker))
        f.cold = m.kind != JObject or m{"compiler_options_hash"}.getStr != f.cacheHash
    except CatchableError:
      f.cold = true

    if n in shards.files:
      f.plan = shards.files[n]
      f.hasPlan = true
      if jobs > 1 and not noShards and not updateShards:
        if sourceHash == f.plan.sourceSha256:
          f.sharded = true
        else:
          f.stale = true
          echo "WARN ", n, ": stale shard manifest; running unsharded"

    f.priorUnavailable = true
    try:
      if fileExists(f.meta):
        let previous = parseBinaryMetadata(readFile(f.meta), n)
        f.priorUnavailable = false
        let current = fileKey(gSnap, f, previous.dependencies, sharedKey, sharedOk)
        if current.ok:
          f.sourceChanged = current.key != previous.binaryKey or current.mode != previous.mode
        elif gNoBinaryCache:
          # Disabled caching cannot classify the current binary key.
          f.priorUnavailable = true
        else:
          f.sourceChanged = true
    except CatchableError:
      f.priorUnavailable = true
    let fi = gFiles.len
    if not resume: clearFileSidecars(n)
    let count = if f.sharded: f.plan.shards.len else: 1
    for k in 0 ..< count:
      var j = Job(fi: fi, shard: (if f.sharded: k else: -1))
      j.id = if f.sharded: n & "__shard" & $k else: n
      if f.sharded: j.selectors = shardSelectors(f.plan, k)
      if f.keyOk: j.key = jobKey(f, j.shard, baseline)
      if resume and loadReusable(j, f):
        j.reused = true
        j.completed = true
        inc f.reusedShards
      f.jobs.add gJobs.len
      gJobs.add j
      allJobFields.add [n, j.id, j.key]

    # A fully reused file must still have its original canonical output.
    if f.reusedShards == count:
      var intact = true
      try:
        let cl = runDir / (n & ".compile.log")
        let rl = runDir / (n & ".run.log")
        let canonical = runDir / (n & ".log")
        if not (fileExists(cl) and fileExists(rl) and fileExists(canonical)):
          intact = false
        else:
          let c = readFile(cl)
          let r = readFile(rl)
          let ch = sha256Hex(c)
          for ji in f.jobs:
            let side = parseJson(readFile(sidecarPath(gJobs[ji].id)))
            if side{"compile_log_sha256"}.getStr != ch: intact = false
          if readFile(canonical) != c & r: intact = false
          if f.sharded:
            let agg = aggregateShards(f.plan, shardResults(f))
            if not agg.passed or agg.merged != r: intact = false
          elif readFile(jobLogPath(gJobs[f.jobs[0]].id)) != r:
            intact = false
      except CatchableError:
        intact = false
      if not intact:
        for ji in f.jobs:
          gJobs[ji].reused = false
          gJobs[ji].completed = false
        f.reusedShards = 0

    gFiles.add f

  writeFile(runDir / "runkey.txt", canonicalKey(keyPrefix, "run", allJobFields) & "\n")

  let timingsPath = if alternate: buildDir / "test_runs" / ("timings_" & cacheMode & ".tsv")
                    else: buildDir / "test_runs" / "timings.tsv"
  var timings = initTable[string, float]()
  readTimings(testsDir / "timings_seed.tsv", timings)
  if alternate: readTimings(buildDir / "test_runs" / "timings.tsv", timings)
  readTimings(timingsPath, timings)

  var prior: seq[RunResult]
  var todo = 0
  for fi in 0 ..< gFiles.len:
    let full = gFiles[fi].reusedShards == gFiles[fi].jobs.len
    if full:
      var r = RunResult(name: gFiles[fi].name)
      for ji in gFiles[fi].jobs:
        r.okCount += gJobs[ji].okCount
        gFiles[fi].phases.add Phase(job: gJobs[ji].id, phase: "run", exitCode: 0, reused: true)
        if gFiles[fi].sharded:
          let sp = runDir / (gJobs[ji].id & ".log")
          if not fileExists(sp):
            atomicWrite(sp, readFile(jobLogPath(gJobs[ji].id)))
      gFiles[fi].phases.insert(Phase(job: gJobs[gFiles[fi].jobs[0]].id,
                                    phase: "compile", reused: true), 0)
      gFiles[fi].result = r
      gFiles[fi].finished = true
      gFiles[fi].needCompile = false
      prior.add r
      continue

    inc todo
    let n = gFiles[fi].name
    if gFiles[fi].reusedShards > 0:
      echo "NOTE ", n, ": ", gFiles[fi].reusedShards, " shard(s) reused by --resume"
    # Remove stale shard output from files that will produce a new canonical log.
    clearShardLogs(n)
    for ji in gFiles[fi].jobs:
      if gJobs[ji].reused:
        atomicWrite(runDir / (gJobs[ji].id & ".log"), readFile(jobLogPath(gJobs[ji].id)))
        gFiles[fi].phases.add Phase(job: gJobs[ji].id, phase: "run", reused: true)
      else:
        gJobs[ji].exitCode = 0
        gJobs[ji].okCount = 0
        gJobs[ji].failedCount = 0
        gJobs[ji].timedOut = false
        invalidateJob(gJobs[ji].id)
        removeIfExists(jobLogPath(gJobs[ji].id))
        inc gFiles[fi].remaining

    gFiles[fi].resumePartial = resume and gFiles[fi].reusedShards > 0
    for ji in gFiles[fi].jobs:
      if not gJobs[ji].reused:
        gJobs[ji].queued = true
        var estimate = timings.getOrDefault(n, unknownTiming)
        if not finite(estimate) or estimate < 0: estimate = unknownTiming
        gPending.add Pending(job: ji, estimate: estimate)
        break

  var resF = open(gResPath, fmWrite)
  for r in prior: resF.writeLine(encodeResult(r))
  resF.flushFile()

  # Start enough workers to use newly enqueued shards, up to the requested limit.
  var capacity = jobs
  var possible = 0
  for f in gFiles: possible += f.remaining
  capacity = min(capacity, possible)
  gProcs = newSeq[Process](max(1, capacity))
  gStarts = newSeq[float](max(1, capacity))
  gTimedOut = newSeq[bool](max(1, capacity))
  gCompiling = newSeq[bool](max(1, capacity))
  gChan.open()
  setControlCHook(onCtrlC)
  echo "run_tests: ", manifest.len, " files (", prior.len, " reused by --resume), ", todo,
    " to run, ", jobs, " workers, parallelBuild ", pb, (if extra.len > 0: ", flags " & extra.join(" ") else: "")

  var threads = newSeq[Thread[int]](capacity)
  for i in 0 ..< capacity: createThread(threads[i], worker, i)
  var results = prior
  var got = 0
  while got < todo:
    let (ok, fi) = gChan.tryRecv()
    if ok:
      inc got
      var r: RunResult
      acquire(gLock)
      r = gFiles[fi].result
      release(gLock)
      results.add r
      resF.writeLine(encodeResult(r)); resF.flushFile()
      timings[r.name] = r.seconds
      let good = r.exitCode == 0 and r.failedCount == 0 and not r.timedOut
      echo (if good: "PASS " else: "FAIL "), r.name, " ", formatFloat(r.seconds, ffDecimal, 1),
        "s ok=", r.okCount, " failed=", r.failedCount, " [", got, "/", todo, "]"
    else:
      if gTimeout > 0 or gCompileTimeout > 0:
        let t = nowS()
        acquire(gLock)
        for i in 0 ..< gProcs.len:
          let limit = if gCompiling[i] and gCompileTimeout > 0: gCompileTimeout else: gTimeout
          if limit > 0 and gProcs[i] != nil and t - gStarts[i] > limit and not gTimedOut[i]:
            gTimedOut[i] = true
            try: gProcs[i].kill() except CatchableError: discard
        release(gLock)
      sleep(20)
  if capacity > 0: joinThreads(threads)
  # Final fresh verification: no result is accepted if its compile inputs changed.
  block:
    let finalTc = detectToolchain()
    var finalDeps: seq[string]
    for f in gFiles: finalDeps.add f.dependencies
    let finalSnap = takeSnapshot(testsDir, srcPath, finalTc, finalDeps)
    var finalGlobal = ""
    var finalGlobalOk = false
    try:
      finalGlobal = computeSourceKey(testsDir, srcPath)
      finalGlobalOk = true
    except CatchableError:
      finalGlobalOk = false
    for fi in 0 ..< gFiles.len:
      var problem = ""
      if gFiles[fi].reusedShards != gFiles[fi].jobs.len:
        if gFiles[fi].binaryKey.len > 0:
          let k = fileKey(finalSnap, gFiles[fi], gFiles[fi].dependencies, finalGlobal, finalGlobalOk)
          if not k.ok or k.key != gFiles[fi].binaryKey:
            problem = "compile inputs changed during the run"
        elif not gFiles[fi].compileFailed:
          try:
            if not fileExists(gFiles[fi].file):
              problem = "root test disappeared during the run"
            elif sha256Hex(readFile(gFiles[fi].file)) != gFiles[fi].sourceHash:
              problem = "root test changed during the run"
            for d in gFiles[fi].dependencies:
              if d in gSnap.files and finalSnap.files.getOrDefault(d, "absent") != gSnap.files[d]:
                problem = "input changed during the run: " & d
            if gSnap.ok and commonIdentity(finalSnap) != commonIdentity(gSnap):
              problem = "common inputs changed during the run"
            if perTestIdentities(testsDir, gFiles[fi].name) != gFiles[fi].initialPerTest:
              problem = "test configuration changed during the run"
          except CatchableError as e:
            problem = e.msg
      if gFiles[fi].inputsInvalid and problem.len == 0:
        problem = "compile inputs changed during compilation"
      if problem.len > 0:
        try: dropMetadata(gFiles[fi])
        except CatchableError as e: problem.add "; " & e.msg
        gFinalChanges.add (name: gFiles[fi].name, detail: problem)

  var cacheReport = "file\tdecision\tdependency_mode\tdependency_count\tcompiler_invoked\tlookup_s\n"
  for f in gFiles:
    let fullResume = f.reusedShards == f.jobs.len
    cacheReport.add [tsvClean(f.name),
      (if fullResume: "resumed" else: tsvClean(f.decision)),
      (if f.depMode.len > 0: f.depMode else: "none"),
      $f.dependencies.len, (if f.compilerInvoked: "1" else: "0"), f3(f.lookupS)].join("\t") & "\n"
  writeFile(runDir / "binary_cache.tsv", cacheReport)
  let wall = nowS()
  resF.close()

  # Invalid stored timings are scheduling hints only; do not persist non-finite values.
  var savedTimings = initTable[string, float]()
  for k, v in timings:
    if finite(v) and v >= 0: savedTimings[k] = v
  writeFile(timingsPath, encodeTable(savedTimings))

  var v = verdict(manifest, results, baseline)
  for item in gFinalChanges:
    v.failures.add FileVerdict(name: item.name, status: fsFail, detail: item.detail)
    v.passed = false
  # Duplicate file results must never be hidden by the verdict table.
  var seenResults = initTable[string, bool]()
  for r in results:
    if r.name in seenResults:
      v.failures.add FileVerdict(name: r.name, status: fsFail, detail: "duplicate result")
      v.passed = false
    seenResults[r.name] = true

  var compileSum, runSum = 0.0
  var coldFiles = 0
  var anyReused = false
  var currentTimes = initTable[string, float]()
  var phaseText = ["file", "job", "phase", "start_s", "seconds", "exit_code", "mode",
                   "effective_flags", "cache_state", "reused"].join("\t") & "\n"
  for f in gFiles:
    if f.cold: inc coldFiles
    if f.reusedShards > 0: anyReused = true
    let totals = phaseTotals(f)
    compileSum += totals.compile
    runSum += totals.run
    if abs(f.result.seconds - totals.compile - totals.run) > 0.2:
      echo "WARN ", f.name, ": phase timing mismatch"
    if f.reusedShards != f.jobs.len:
      currentTimes[f.name] = totals.compile + totals.run
    for ph in f.phases:
      phaseText.add [tsvClean(f.name), tsvClean(ph.job), ph.phase, f3(ph.startS),
        f3(ph.seconds), $ph.exitCode, mode, tsvClean(f.effective.join(" ")),
        (if f.cold: "cold" else: "warm"), (if ph.reused: "1" else: "0")].join("\t") & "\n"
  writeFile(runDir / "phases.tsv", phaseText)
  writeFile(runDir / "per_test.tsv", "file\tjob\tsuite::test\tseconds\n" &
    (if gPerTest.len > 0: gPerTest.join("\n") & "\n" else: ""))

  if updateShards and v.passed:
    try:
      for f in gFiles:
        let output = readFile(runDir / (f.name & ".run.log"))
        let currentHash = sha256Hex(readFile(f.file))
        # The source must not have changed while the maintenance run executed.
        if currentHash != f.sourceHash:
          raise newException(ValueError, f.name & " changed during shard maintenance")
        shards.files[f.name] = updateShardPlan(f.plan, output, currentHash)
      atomicWrite(shardPath, encodeShardManifest(shards))
      echo "run_tests: wrote shard manifest ", shardPath
    except CatchableError as e:
      v.failures.add FileVerdict(name: "shards.json", status: fsFail, detail: e.msg)
      v.passed = false

  let loadEnd = loadAverage()
  let eligible = not alternate and not noShards and not updateShards and only.len == 0 and
                 jobs == 8 and not anyReused
  let cold = isColdRun(coldFiles, gFiles.len)
  let rules = BudgetRules(fileFactor: 1.5, fileSlackS: 20.0, newFileS: 120.0, suiteFactor: 1.2)
  let budgetEnabled = budgetPresent or realProject
  var compiledFiles, binaryReusedFiles, changedFiles, uncacheableFiles, compileFailedFiles = 0
  var unavailableFiles = 0
  for f in gFiles:
    if f.compilerInvoked: inc compiledFiles
    if f.binaryHit: inc binaryReusedFiles
    if f.sourceChanged: inc changedFiles
    if f.uncacheable: inc uncacheableFiles
    if f.compileFailed: inc compileFailedFiles
    if f.priorUnavailable: inc unavailableFiles
  let sourceChangeClass = classifySourceChange(gFiles.len, unavailableFiles, changedFiles)
  let budgetClass = classifyBudgetRun(coldFiles, gFiles.len, binaryReusedFiles)
  var selectedBudget = budget
  let fixedSuitePolicy = realProject and fileExists("nim_physics.nimble") and
                         dirExists(srcPath / "nim_physics")
  if fixedSuitePolicy:
    selectedBudget = selectSuiteBudget(budget, budgetClass, 550.0, 600.0, 1800.0, 2100.0)
  var report = BudgetReport(status: (if eligible: "disabled" else: "exempt"))
  if budgetEnabled:
    report = evaluateBudget(selectedBudget, BudgetRun(wallS: wall, files: currentTimes,
      eligible: eligible, strict: budgetMode == "strict", coldFiles: coldFiles,
      selectedFiles: gFiles.len, budgetPresent: budgetPresent, budgetRequired: realProject,
      enforceCold: fixedSuitePolicy), rules)
    for w in report.warnings: echo "BUDGET ", w
  elif cold:
    echo "BUDGET cold run: ", coldFiles, "/", gFiles.len, " files have cold caches"

  let historyPath = buildDir / "test_runs" / "history.jsonl"
  var history: seq[float]
  for line in safeRead(historyPath).splitLines:
    if line.strip.len == 0: continue
    try:
      let h = parseJson(line)
      if h.kind == JObject and h{"mode"}.getStr == "default" and
         h{"cache_class"}.getStr == "incremental" and
         h{"workers"}.getInt == 8 and not h{"failures"}.isNil and h{"failures"}.getInt == 0 and
         legacyComparable(h):
        let w = h{"wall_s"}.getFloat
        if finite(w) and w > 0: history.add w * 1000.0
    except CatchableError:
      discard

  let freshFull = eligible and v.passed
  let comparable = budgetClass == "F" and sourceChangeClass notin ["broad", "unavailable"]
  if freshFull and not cold and comparable: history.add wall * 1000.0
  if history.len > 10: history = history[history.len - 10 .. ^1]
  let stats = computeBenchStats(history)

  proc historyClass(cls, change: string): string =
    if cls == "C": "C"
    elif cls == "W": "W"
    elif change == "broad": "broad"
    else: "F"
  var classSamples = initTable[string, seq[float]]()
  for cls in ["W", "F", "broad", "C"]: classSamples[cls] = @[]
  for line in safeRead(historyPath).splitLines:
    if line.strip.len == 0: continue
    try:
      let h = parseJson(line)
      if h.kind != JObject or h{"failures"}.isNil or h{"failures"}.getInt != 0: continue
      let w = h{"wall_s"}.getFloat
      if not finite(w) or w <= 0: continue
      var cls = h{"budget_class"}.getStr
      if cls.len == 0:
        # Legacy records were compilation runs.
        if h{"cache_class"}.getStr == "cold": cls = "C"
        elif h{"cache_class"}.getStr == "incremental": cls = "F"
      else:
        cls = historyClass(cls, h{"source_change_class"}.getStr)
      if cls in classSamples: classSamples[cls].add w * 1000.0
    except CatchableError:
      discard
  if freshFull:
    classSamples[historyClass(budgetClass, sourceChangeClass)].add wall * 1000.0
  var byClass = newJObject()
  for cls in ["W", "F", "broad", "C"]:
    var samples = classSamples[cls]
    if samples.len > 10: samples = samples[samples.len - 10 .. ^1]
    let st = computeBenchStats(samples)
    byClass[cls] = %*{"count": st.count, "median_ms": st.medianMs, "iqr_ms": st.iqrMs,
                      "mad_ms": st.madMs, "samples_ms": samples}
  let budgetJson = %*{
    "enabled": budgetEnabled,
    "budget_mode": budgetMode,
    "status": report.status,
    "eligible": eligible,
    "wall_s": wall,
    "target_s": (if budgetPresent: %selectedBudget.targetS else: newJNull()),
    "limit_s": (if budgetPresent: %selectedBudget.limitS else: newJNull()),
    "baseline_wall_s": (if budgetPresent and budget.hasBaseline: %budget.baselineWallS else: newJNull()),
    "cold_files": coldFiles,
    "strict_failed": report.strictFailed,
    "warnings": report.warnings,
    "files": currentTimes,
    "load_start": loadStart,
    "load_end": loadEnd,
    "history": {
      "count": stats.count,
      "median_ms": stats.medianMs,
      "iqr_ms": stats.iqrMs,
      "mad_ms": stats.madMs
    }
  }
  let cacheFields = %*{
    "budget_class": budgetClass, "forced_rebuild": gRebuild,
    "compiled_files": compiledFiles, "binary_reused_files": binaryReusedFiles,
    "changed_files": changedFiles, "uncacheable_files": uncacheableFiles,
    "compile_failed_files": compileFailedFiles,
    "source_change_class": sourceChangeClass, "hashing_s": gHashSeconds}
  for k, value in cacheFields: budgetJson[k] = value
  budgetJson["history_by_class"] = byClass
  writeFile(runDir / "budget.json", pretty(budgetJson) & "\n")

  echo "run_tests: budget ", report.status, ", compile ", formatFloat(compileSum, ffDecimal, 1),
    "s, run ", formatFloat(runSum, ffDecimal, 1), "s, cold files ", coldFiles, "/", gFiles.len

  for f in v.files:
    if f.status == fsNew or (f.status == fsPass and f.detail.len > 0):
      echo "NOTE ", f.name, ": ", f.detail
  echo "run_tests: wall ", formatFloat(wall, ffDecimal, 1), " s, files ", manifest.len,
    ", [OK] ", v.totalOk, ", failures ", v.failures.len
  for f in v.failures:
    echo "  FAILED ", f.name, " (", f.status, ": ", f.detail, ")"
    let lines = safeRead(runDir / (f.name & ".log")).splitLines
    for l in lines[max(0, lines.len - 20) .. ^1]: echo "    | ", l

  var resumeCount = 0
  for f in gFiles:
    if f.reusedShards == f.jobs.len: inc resumeCount
  let summary = %*{
    "wall_s": wall, "files": manifest.len, "ok": v.totalOk, "failures": v.failures.len,
    "workers": jobs, "mode": (if customFlags: cacheMode else: mode),
    "cache_class": (if cold: "cold" else: "incremental"),
    "cold_files": coldFiles, "compile_s": compileSum, "run_s": runSum,
    "load_start": loadStart, "load_end": loadEnd, "resumed": resumeCount,
    "budget_status": report.status, "budget_wall_s": wall
  }
  for k, value in cacheFields: summary[k] = value
  summary["budget_target_s"] = (if budgetPresent: %selectedBudget.targetS else: newJNull())
  summary["budget_limit_s"] = (if budgetPresent: %selectedBudget.limitS else: newJNull())
  writeFile(runDir / "summary.json", $summary & "\n")
  if freshFull:
    var hf = open(historyPath, fmAppend)
    hf.writeLine($summary)
    hf.close()

  if updateBaseline and v.passed and only.len == 0:
    var t = initTable[string, int]()
    for r in results: t[r.name] = r.okCount
    writeFile(baselinePath, encodeTable(t))
    echo "run_tests: wrote baseline ", baselinePath

  var exitCode = if not v.passed: 1 elif report.strictFailed: 3 else: 0
  if updateBudget:
    if freshFull and not cold and coldFiles == 0 and exitCode == 0 and gRebuild and
       budgetClass == "F" and compiledFiles == gFiles.len and binaryReusedFiles == 0:
      var updated = TimeBudget(targetS: 600.0, limitS: 660.0)
      if budgetPresent:
        updated.targetS = budget.targetS
        updated.limitS = budget.limitS
      updated.hasBaseline = true
      updated.baselineWallS = wall
      updated.files = currentTimes
      atomicWrite(budgetPath, encodeTimeBudget(updated))
      echo "run_tests: wrote time budget ", budgetPath
    else:
      echo "BUDGET refused --update-time-budget: requires a successful fresh full --rebuild incremental default run at 8 workers"
      if exitCode == 0: exitCode = 3
  quit(exitCode)

main()
