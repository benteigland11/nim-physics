## Build Slice 77: grouped compilation, exact kernels and verified runner reuse.
## Frozen specification: vault Note 307.
import std/[unittest, os, osproc, strutils, tables, json, algorithm, streams, math, times,
            strtabs]
import nim_physics
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import cg/universal_parallel_test_runner_nim/src/parallel_test_groups
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
import tools/compare_test_logs
import ./slice71_world_trace
import ./slice77_trace
import ./slice77_kernel
import ./runner_fixture
when defined(posix):
  import std/posix

const repoRoot = currentSourcePath().parentDir.parentDir
const exePerms = {fpUserRead, fpUserWrite, fpUserExec, fpGroupRead, fpGroupExec,
                  fpOthersRead, fpOthersExec}
let tmpRoot = getTempDir() / ("nphys_s77_" & $getCurrentProcessId() & "_" &
              ($epochTime()).replace(".", "_"))
createDir(tmpRoot)

proc put(path, content: string) =
  createDir(path.parentDir)
  writeFile(path, content)

proc rd(path: string): string =
  if fileExists(path): readFile(path) else: ""

proc drop(path: string) =
  if fileExists(path) or symlinkExists(path): removeFile(path)

proc rowsOf(path: string): seq[string] =
  for l in readFile(path).splitLines:
    if l.len > 0 and not l.startsWith("#"): result.add l

proc compareRows(got, want: seq[string]; label: string) =
  doAssert got.len == want.len, label & ": row count " & $got.len & " != " & $want.len
  for i in 0 ..< got.len:
    doAssert got[i] == want[i], label & ": row " & $i & "\nexpected: " & want[i] &
      "\nactual:   " & got[i]

proc suffix(row: string): string =
  let p = row.split('\t')
  (p[3 .. ^1]).join("\t")

proc worldChecks77[T: SomeFloat]() =
  var expected: seq[string]
  for l in rowsOf(repoRoot / "tests" / "slice77_reference.tsv"):
    if l.startsWith($T & "\t"): expected.add l
  var all: seq[string]
  for name in scenes77:
    var reference: seq[string]
    for mode in modes77:
      let first = run77[T](name, mode)
      let second = run77[T](name, mode)
      compareRows(second, first, name & " repeat " & mode)
      all.add first
      var values: seq[string]
      for l in first: values.add suffix(l)
      if mode == "serial": reference = values
      else: compareRows(values, reference, name & " mode " & mode)
    all.add snapshot77[T](name)
  for name in ["eulerian_two_way", "free_surface_walls", "periodic_eulerian", "hydroelastic"]:
    for transactional in [false, true]:
      if name != "hydroelastic":
        all.add fault77[T](name, true, transactional)
      all.add fault77[T](name, false, transactional)
  compareRows(all, expected, $T & " world traces")

proc allocationChecks77[T: SomeFloat]() =
  var s = makeFluid[T]("closed", 4, 5, 3)
  for _ in 0 ..< 20: s.w.step(T(dt71))
  let g = GridDims(nx: 4, ny: 5, nz: 6, openSide: [true, false, false, false, false, false])
  let n = g.cellCount
  var mask = newSeq[uint8](n)
  var rhs = newSeq[T](n)
  var x = newSeq[T](n)
  for i in 0 ..< n: rhs[i] = T(i mod 7 - 3)
  var scratch = initCgScratch[T](g)
  discard cgSolve(g, mask, rhs, x, T(1e-5), 20, scratch)
  when defined(nimAllocStats):
    let a = getAllocStats()
    for _ in 0 ..< 10: s.w.step(T(dt71))
    let b = getAllocStats()
    for _ in 0 ..< 10:
      discard cgSolve(g, mask, rhs, x, T(1e-5), 20, scratch)
    let c = getAllocStats()
    proc count(v: string): int =
      let i = v.find("allocCount: ")
      parseInt(v[i + 12 ..< v.find(",", i)])
    let allocationsWorld = count($(b - a))
    let allocationsCg = count($(c - b))
    doAssert allocationsWorld == 0, "world allocations: " & $allocationsWorld
    doAssert allocationsCg == 0, "CG allocations: " & $allocationsCg
  else:
    doAssert false, "Slice 77 requires nimAllocStats"

proc hashChunk(text: string; splits: openArray[int]; forcePure = false): string =
  let h = newFastSha256(forcePure)
  var previous = 0
  for cut in splits:
    if cut > previous:
      updateFastSha256(h, unsafeAddr text[previous], cut - previous)
    previous = max(previous, cut)
  if previous < text.len:
    updateFastSha256(h, unsafeAddr text[previous], text.len - previous)
  finishFastSha256(h)

type HashArgs = object
  index: int
  digest: string

proc hashWorker(a: ptr HashArgs) {.thread.} =
  {.cast(gcsafe).}:
    var data = newString(70000 + a.index)
    for i in 0 ..< data.len: data[i] = char((i + a.index) mod 251)
    a.digest = hashChunk(data, [1, 255, 65536])

proc hashingChecks() =
  when defined(cgPureSha256):
    doAssert sha256Backend() == "pure"
  elif defined(linux):
    when defined(posix):
      if fileExists("/lib/x86_64-linux-gnu/libcrypto.so.3") or fileExists("/usr/lib/x86_64-linux-gnu/libcrypto.so.3") or fileExists("/usr/lib64/libcrypto.so.3"):
        doAssert sha256Backend() == "openssl", "OpenSSL accelerator was not registered"
  doAssert fastSha256Hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
  doAssert fastSha256Hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
  let two = "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"
  doAssert fastSha256Hex(two) == "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
  var lengths: seq[int]
  for n in 0 .. 130: lengths.add n
  lengths.add [255, 256, 257, 1023, 1024, 16383, 16384, 65535, 65536, 65537, 1048576]
  for n in lengths:
    var data = newString(n)
    for i in 0 ..< n: data[i] = char(i mod 256)
    let want = sha256Hex(data)
    doAssert fastSha256Hex(data) == want
    doAssert fastSha256Hex(data, forcePure = true) == want
    doAssert hashChunk(data, []) == want
    doAssert hashChunk(data, [0, n div 3, n div 2, n]) == want
    if n <= 130:
      doAssert hashChunk(data, [n div 2], true) == want
  var threads: array[4, Thread[ptr HashArgs]]
  var args: array[4, HashArgs]
  for i in 0 ..< 4:
    args[i].index = i
    createThread(threads[i], hashWorker, addr args[i])
  for i in 0 ..< 4:
    joinThread(threads[i])
    var data = newString(70000 + i)
    for j in 0 ..< data.len: data[j] = char((j + i) mod 251)
    doAssert args[i].digest == sha256Hex(data)
  let finished = newFastSha256()
  updateFastSha256(finished, nil, 0)
  doAssert finishFastSha256(finished) == sha256Hex("")
  var rejected = false
  try: updateFastSha256(finished, nil, 0)
  except ValueError: rejected = true
  doAssert rejected
  let abandoned = newFastSha256()
  closeFastSha256(abandoned)
  closeFastSha256(abandoned)

type
  Project = ref object
    dir, tests, src, build, control, wrapper: string
  Output = object
    output: string
    code: int

let realNim = expandFilename(findExe("nim"))
let initialShared = getEnv("NIM_PHYSICS_SHARED_RUNNER_DIR")
delEnv("NIM_PHYSICS_TEST_ARGS")
delEnv("NIM_PHYSICS_TEST_JOBS")
let acquired = acquireTestRunner(repoRoot, tmpRoot / "runner")
let runner = acquired.path
delEnv("NIM_PHYSICS_SHARED_RUNNER_DIR")

proc project(name: string): Project =
  let d = tmpRoot / name
  result = Project(dir: d, tests: d / "tests", src: d / "src", build: d / "build",
                   control: d / "control", wrapper: d / "control" / "nim_wrapper")
  for p in [result.tests, result.src, result.control, d / "tools"]: createDir(p)
  copyFile(repoRoot / "tools" / "test_group_runtime.nim", d / "tools" / "test_group_runtime.nim")
  let script = "#!/usr/bin/python3\nCTL = " & escape(result.control) & "\nREAL = " &
    escape(realNim) & "\n" & """
import os, sys, subprocess
args=sys.argv[1:]
def rd(n):
 try:
  with open(os.path.join(CTL,n)) as f:return f.read()
 except FileNotFoundError:return ""
if args and args[0]=="--version":
 sys.exit(subprocess.call([REAL]+args))
mode=rd("mode").strip()
rc=subprocess.call([REAL]+args)
if mode=="mutate" and args:
 target=rd("mutate_path").strip() or args[-1]
 with open(target,"a") as f:f.write("# changed during compilation\n")
sys.exit(rc)
"""
  put(result.wrapper, script)
  setFilePermissions(result.wrapper, exePerms)

proc current(p: Project): string = p.build / "test_runs" / "current"
proc meta(p: Project; name = "test_a"): string = p.build / "tests" / (name & ".build.json")
proc binary(p: Project; name = "test_a"): string = p.build / "tests" / name
proc runLog(p: Project; name = "test_a"): string = rd(p.current / (name & ".run.log"))

proc argsOf(p: Project; jobs: int; extra: openArray[string]): seq[string] =
  result = @["-j:" & $jobs, "--tests-dir:" & p.tests, "--build-dir:" & p.build,
             "--src-path:" & p.src]
  when defined(posix):
    result.add "--nim:" & p.wrapper
  for e in extra: result.add e

proc start(p: Project; jobs = 2; extra: openArray[string] = []): Process =
  startProcess(runner, workingDir = p.dir, args = p.argsOf(jobs, extra),
               options = {poStdErrToStdOut})

proc finish(pr: Process): Output =
  result.output = pr.outputStream.readAll()
  result.code = pr.waitForExit()
  pr.close()

proc run(p: Project; jobs = 2; extra: openArray[string] = []): Output =
  finish(p.start(jobs, extra))

proc ok(p: Project; label: string; jobs = 2; extra: openArray[string] = []): Output =
  result = p.run(jobs, extra)
  doAssert result.code == 0, label & "\n" & result.output

proc bad(p: Project; label: string; jobs = 2; extra: openArray[string] = []): Output =
  result = p.run(jobs, extra)
  doAssert result.code != 0, label & " unexpectedly passed\n" & result.output

proc summary(p: Project): JsonNode =
  let t = rd(p.current / "summary.json")
  if t.len == 0: newJObject() else: parseJson(t)

proc invocations(p: Project): int = p.summary(){"compiler_invocations"}.getInt(-1)

proc diag(p: Project; name = "test_a"): seq[string] =
  for l in rd(p.current / "invalidations.tsv").splitLines:
    let f = l.split('\t')
    if f.len >= 4 and f[0] == name: return f[1 .. ^1]
  @["", "", ""]

proc expectDiag(p: Project; kind, groups: string; name = "test_a") =
  let d = p.diag(name)
  doAssert d[0] == kind and d[1] == groups,
    name & ": expected diagnostic " & kind & "/" & groups & ", got " & d.join("/")

proc hit(p: Project; name = "test_a") =
  p.expectDiag("hit", "", name)

proc groups(p: Project; members: openArray[string]; id = "g") =
  put(p.tests / "compile_groups.json",
      $(%*{"schema": 1, "groups": [{"id": id, "members": @members}]}))

proc unit(name: string; body = "check true"): string =
  "import std/unittest\nsuite " & escape(name) & ":\n  test " & escape(name) & ":\n    " &
    body.replace("\n", "\n    ") & "\n"

proc modeOf(p: Project; name: string): string =
  for l in rd(p.current / "groups.tsv").splitLines:
    let f = l.split('\t')
    if f.len >= 4 and f[1] == name: return f[2] & ":" & f[3]

proc sameTime(path, content: string) =
  let t = getLastModificationTime(path)
  writeFile(path, content)
  setLastModificationTime(path, t)

proc plan(p: Project; name: string; tests: openArray[string]; partitions: seq[seq[int]]) =
  var m = ShardManifest()
  if fileExists(p.tests / "shards.json"):
    m = parseShardManifest(readFile(p.tests / "shards.json"))
  var pl = ShardPlan(sourceSha256: sha256Hex(readFile(p.tests / (name & ".nim"))))
  for t in tests: pl.inventory.add TestEntry(suite: name, test: t, seconds: 1.0)
  pl.shards = partitions
  m.files[name] = pl
  put(p.tests / "shards.json", encodeShardManifest(m))

proc waitFor(cond: proc (): bool; seconds = 60.0): bool =
  let deadline = epochTime() + seconds
  while epochTime() < deadline:
    if cond(): return true
    sleep(20)
  false

proc engineChecks() =
  doAssert acquired.code == 0, acquired.output
  let p = project("engine")
  copyFile(repoRoot / "config.nims", p.dir / "config.nims")
  copyDir(repoRoot / "src", p.src)
  copyDir(repoRoot / "cg", p.dir / "cg")
  if dirExists(p.src / "cg") or symlinkExists(p.src / "cg"):
    removeFile(p.src / "cg")
  if not dirExists(p.src / "cg"):
    createSymlink(p.dir / "cg", p.src / "cg")
  let subsystem = p.src / "nim_physics" / "dynamics" / "world_numerical.nim"
  put(p.src / "shadow77.nim", "const shadowValue* = \"original\"\n")
  for (name, precision) in [("test_a", "float64"), ("test_b", "float32"),
                            ("test_c", "float64")]:
    put(p.tests / (name & ".nim"), """
import std/[unittest, os]
import nim_physics
import shadow77
suite "engine":
  test "step":
    var w = initWorld[PRECISION]()
    discard w.createSphereBody(PRECISION(0.2), vec3(PRECISION(0), PRECISION(1), PRECISION(0)), mass = PRECISION(1))
    w.step(PRECISION(1.0 / 120.0))
    echo "precision=PRECISION ", shadowValue, " ", worldStateHash(w)
    check true
""".replace("PRECISION", precision).replace("PRECISION", precision))
  put(p.tests / "test_d.nim", unit("test_d", "echo \"independent\"\ncheck true"))
  p.groups(["test_a", "test_b", "test_c"])

  proc outputs(): seq[string] =
    for n in ["test_a", "test_b", "test_c", "test_d"]: result.add p.runLog(n)

  discard p.ok("engine grouped", 4)
  doAssert p.invocations() == 2, $p.summary()
  doAssert p.summary(){"grouped_builds"}.getInt == 1
  doAssert p.summary(){"grouped_files"}.getInt == 3
  for n in ["test_a", "test_b", "test_c"]:
    doAssert p.modeOf(n).startsWith("grouped:"), p.modeOf(n)
  let base = outputs()
  doAssert "precision=float32" in base[1]
  var compiles = initTable[string, int]()
  for l in rd(p.current / "phases.tsv").splitLines[1 .. ^1]:
    let f = l.split('\t')
    if f.len > 2 and f[2] == "compile": compiles[f[0]] = compiles.getOrDefault(f[0]) + 1
  doAssert compiles.getOrDefault("test_a") == 1
  doAssert compiles.getOrDefault("test_b") == 0
  doAssert compiles.getOrDefault("test_c") == 0

  discard p.ok("engine warm")
  doAssert p.invocations() == 0
  compareRows(outputs(), base, "warm grouped")
  let savedBinaries = p.dir / "saved_grouped_binaries"
  moveDir(p.build / "tests", savedBinaries)
  discard p.ok("engine standalone", 2, ["--no-groups"])
  compareRows(outputs(), base, "grouped versus standalone")
  removeDir(p.build / "tests")
  moveDir(savedBinaries, p.build / "tests")
  discard p.ok("engine regroup")
  doAssert p.invocations() == 0
  compareRows(outputs(), base, "regroup")

  let originalWorld = readFile(subsystem)
  writeFile(subsystem, originalWorld & "\n# Slice 77 copied subsystem edit\n")
  discard p.ok("edit included world subsystem")
  for n in ["test_a", "test_b", "test_c"]:
    doAssert p.diag(n)[0] == "changed", n & " " & p.diag(n).join("/")
  p.hit("test_d")
  compareRows(outputs(), base, "included subsystem")
  writeFile(subsystem, originalWorld)
  discard p.ok("restore included subsystem")

  put(p.tests / "test_d.nim", unit("test_d", "echo \"independent changed\"\ncheck true"))
  discard p.ok("unrelated standalone edit")
  for n in ["test_a", "test_b", "test_c"]: p.hit(n)
  put(p.tests / "test_d.nim", unit("test_d", "echo \"independent\"\ncheck true"))
  discard p.ok("restore standalone")

  # A module in the tests directory shadows the source module only when it has
  # priority; placing a conflicting module directly beside the test exercises it.
  put(p.tests / "shadow77.nim", "const shadowValue* = \"shadow\"\n")
  let shadowed = p.run(2)
  doAssert shadowed.code == 0, shadowed.output
  let shadowOut = outputs()
  for n in ["test_a", "test_b", "test_c"]:
    doAssert p.diag(n)[0] != "hit", "shadowing module did not invalidate " & n
  let shadowBuild = p.build
  # Compare with a standalone build while retaining the verified grouped cache.
  let savedShadow = p.dir / "saved_shadow_binaries"
  moveDir(shadowBuild / "tests", savedShadow)
  discard p.ok("shadow standalone", 2, ["--no-groups"])
  compareRows(outputs(), shadowOut, "shadow grouped versus standalone")
  removeDir(shadowBuild / "tests")
  moveDir(savedShadow, shadowBuild / "tests")
  removeFile(p.tests / "shadow77.nim")
  discard p.ok("remove shadow")
  compareRows(outputs(), base, "shadow removed")

  when defined(posix):
    # Interrupt while one member waits, retaining the completed members.
    let savedC = readFile(p.tests / "test_c.nim")
    put(p.tests / "test_c.nim", savedC & """
block:
  if not fileExists("release77"):
    writeFile("started77", "yes")
    while not fileExists("release77"):
      sleep(20)
""")
    let pr = p.start(3)
    let ready = waitFor(proc (): bool =
      fileExists(p.dir / "started77") and
      fileExists(p.current / "resume" / "test_a.json") and
      fileExists(p.current / "resume" / "test_b.json"))
    doAssert ready, "interruption fixture did not reach the waiting point"
    discard posix.kill(Pid(pr.processID), SIGINT)
    let stopped = finish(pr)
    doAssert stopped.code == 130, stopped.output
    put(p.dir / "release77", "yes")
    let resumed = p.ok("engine resume", 2, ["--resume"])
    doAssert p.summary(){"resumed"}.getInt >= 2, resumed.output
    compareRows(outputs(), base, "resumed engine")
  removeDir(p.dir)

proc cacheChecks() =
  let p = project("cache")
  put(p.src / "leaf.nim", "const leafValue* = \"A\"\n")
  put(p.src / "middle.nim", "import leaf\nexport leaf\n")
  put(p.src / "direct.nim", "import middle\nexport middle\nconst directValue* = \"A\"\n")
  put(p.src / "inc.nim", "const included = \"A\"\n")
  put(p.dir / "cg" / "sample" / "src" / "sample.nim", "const widgetValue* = \"A\"\n")
  put(p.dir / "cg" / "sample" / "widget.json", "{\"meta\":{\"version\":\"1.0.0\"}}\n")
  put(p.dir / "examples" / "example77.nim", "const exampleValue* = \"A\"\n")
  put(p.dir / "benchmarks" / "bench77.nim", "const benchValue* = \"A\"\n")
  let root = """
import std/unittest
import direct
import ../cg/sample/src/sample
import ../examples/example77
import ../benchmarks/bench77
include ../src/inc
include ../src/inc
const rootValue = "A"
suite "test_a":
  test "test_a":
    echo rootValue, leafValue, directValue, included, widgetValue, exampleValue, benchValue
    check true
"""
  # Use exactly one include; repeated includes would redeclare the constant.
  let rootText = root.replace("include ../src/inc\ninclude ../src/inc\n", "include ../src/inc\n")
  put(p.tests / "test_a.nim", rootText)
  discard p.ok("cache initial")
  p.expectDiag("new", "")
  doAssert fileExists(p.meta()), "examples and benchmarks should be cacheable"
  discard p.ok("cache warm")
  p.hit()
  doAssert p.invocations() == 0

  proc mutate(label, path, changed, group: string) =
    let original = readFile(path)
    sameTime(path, changed)
    discard p.ok(label)
    p.expectDiag("changed", group)
    discard p.ok(label & " repeat")
    p.hit()
    sameTime(path, original)
    discard p.ok(label & " restored")
    p.expectDiag("changed", group)

  for (label, path) in [
      ("test source", p.tests / "test_a.nim"),
      ("direct import", p.src / "direct.nim"),
      ("transitive import", p.src / "leaf.nim"),
      ("include", p.src / "inc.nim"),
      ("widget source", p.dir / "cg" / "sample" / "src" / "sample.nim"),
      ("example", p.dir / "examples" / "example77.nim"),
      ("benchmark", p.dir / "benchmarks" / "bench77.nim")]:
    let original = readFile(path)
    let changed = original.replace("\"A\"", "\"B\"")
    doAssert changed != original
    mutate(label, path, changed, "dependencies")
    doAssert not ("B" in p.runLog()), label

  let wm = p.dir / "cg" / "sample" / "widget.json"
  mutate("widget metadata", wm, readFile(wm).replace("1.0.0", "1.0.1"), "widgets")

  put(p.tests / "test_a.nims", "switch(\"define\", \"perTest77\")\n")
  discard p.ok("per-test config")
  p.expectDiag("changed", "configuration")
  removeFile(p.tests / "test_a.nims")
  discard p.ok("remove per-test config")
  p.expectDiag("changed", "configuration")

  put(p.dir / "nim.cfg", "--define:root77\n")
  discard p.ok("root config")
  p.expectDiag("changed", "configuration")
  removeFile(p.dir / "nim.cfg")
  discard p.ok("remove root config")

  discard p.ok("flags", 2, ["--flags:-d:flag77"])
  let flagDiag = p.diag()
  doAssert flagDiag[0] == "changed" and "arguments" in flagDiag[1].split(','), flagDiag.join("/")
  discard p.ok("flags restored")

  let sentinel = "S77_SENTINEL_6f82c1d9_private"
  for name in ["NIMCACHE", "NIMBLE_DIR", "NIMFLAGS", "CC", "CFLAGS", "CPPFLAGS",
               "LDFLAGS", "CXX", "CXXFLAGS", "LIBRARY_PATH", "C_INCLUDE_PATH",
               "CPLUS_INCLUDE_PATH", "GCC_EXEC_PREFIX", "COMPILER_PATH",
               "NIMTEST_OUTPUT_LVL", "NIMTEST_ABORT_ON_ERROR", "PATH"]:
    let existed = existsEnv(name)
    let old = getEnv(name)
    # Restore a stable baseline before each mutation below.
    if name == "CC":
      let found = findExe("cc")
      putEnv(name, found)
    elif name == "PATH":
      putEnv(name, old & $PathSep & tmpRoot)
    elif name == "NIMCACHE":
      putEnv(name, tmpRoot / "environment_cache")
    else:
      putEnv(name, sentinel & (if name == "NIMTEST_ABORT_ON_ERROR": "" else: ""))
    let o = p.run(2)
    if existed: putEnv(name, old) else: delEnv(name)
    doAssert o.code == 0 or name in ["NIMFLAGS", "NIMTEST_OUTPUT_LVL", "NIMTEST_ABORT_ON_ERROR",
                                     "CFLAGS", "CPPFLAGS", "LDFLAGS", "CXXFLAGS",
                                     "LIBRARY_PATH", "C_INCLUDE_PATH", "CPLUS_INCLUDE_PATH",
                                     "GCC_EXEC_PREFIX", "COMPILER_PATH", "NIMBLE_DIR"],
      name & "\n" & o.output
    let d = p.diag()
    doAssert d[0] != "hit", "environment change reused binary: " & name
    var console = o.output
    if name == "NIMTEST_OUTPUT_LVL" and o.code != 0:
      # std/unittest itself reports an invalid enum value from the child test.
      # Only that forwarded child exception is outside runner diagnostics.
      let childMessage = "Invalid enum value: " & sentinel
      doAssert childMessage in o.output or sentinel notin o.output, o.output
      console = console.replace(childMessage, "Invalid enum value: <child exception>")
    var reports = console & rd(p.current / "invalidations.tsv") &
                  rd(p.current / "summary.json") & rd(p.current / "budget.json") &
                  rd(p.current / "groups.tsv") & rd(p.current / "binary_cache.tsv")
    doAssert sentinel notin reports, "environment value disclosed for " & name
    discard p.ok("restore environment " & name)

  # A shadowing module appears and disappears.
  put(p.tests / "direct.nim", readFile(p.src / "direct.nim").replace("\"A\"", "\"S\""))
  discard p.ok("add shadow")
  doAssert p.diag()[0] != "hit"
  removeFile(p.tests / "direct.nim")
  discard p.ok("remove shadow")
  doAssert p.diag()[0] != "hit"

  when defined(posix):
    let leafPath = p.src / "leaf.nim"
    let leafText = readFile(leafPath)
    put(p.src / "links_a" / "leaf.nim", leafText)
    removeFile(leafPath)
    createSymlink(p.src / "links_a" / "leaf.nim", leafPath)
    let firstLink = p.run()
    doAssert firstLink.code == 0, firstLink.output
    put(p.src / "links_b" / "leaf.nim", leafText)
    removeFile(leafPath)
    createSymlink(p.src / "links_b" / "leaf.nim", leafPath)
    discard p.ok("retarget file symlink")
    doAssert p.diag()[0] != "hit"
    removeFile(leafPath)
    put(leafPath, leafText)

    createDir(p.dir / "cg" / "parent_a")
    createDir(p.dir / "cg" / "parent_b")
    put(p.dir / "cg" / "parent_a" / "parentmod.nim", "const parentValue* = 1\n")
    put(p.dir / "cg" / "parent_b" / "parentmod.nim", "const parentValue* = 1\n")
    createSymlink(p.dir / "cg" / "parent_a", p.dir / "cg" / "parent_link")
    let link = project("links")
    copyDir(p.dir / "cg", link.dir / "cg")
    if symlinkExists(link.dir / "cg" / "parent_link"): removeFile(link.dir / "cg" / "parent_link")
    createSymlink(link.dir / "cg" / "parent_a", link.dir / "cg" / "parent_link")
    put(link.tests / "test_a.nim",
        "import ../cg/parent_link/parentmod\n" & unit("test_a", "echo parentValue\ncheck parentValue == 1"))
    discard link.ok("parent link initial")
    discard link.ok("parent link warm")
    link.hit()
    # Change the link itself while preserving contents of the imported file.
    removeFile(link.dir / "cg" / "parent_link")
    createSymlink(link.dir / "cg" / "parent_b", link.dir / "cg" / "parent_link")
    discard link.ok("parent link changed")
    doAssert link.diag()[0] != "hit"

    put(link.dir / "outside77" / "unknown77.nim", "const unknownValue* = 1\n")
    put(link.tests / "test_a.nim", "import ../outside77/unknown77\n" &
        unit("test_a", "check unknownValue == 1"))
    discard link.ok("unknown root")
    doAssert not fileExists(link.meta())
    doAssert link.diag()[0] == "uncacheable"
    discard link.ok("unknown root repeat")
    doAssert not fileExists(link.meta())

    # Escaping link from an allowed root remains uncacheable.
    put(link.dir / "outside77" / "escape77.nim", "const unknownValue* = 1\n")
    createSymlink(link.dir / "outside77" / "escape77.nim", link.src / "escape77.nim")
    put(link.tests / "test_a.nim", "import escape77\n" & unit("test_a", "check unknownValue == 1"))
    discard link.ok("escaping symlink")
    doAssert not fileExists(link.meta())
    removeDir(link.dir)

  let macroP = project("macro")
  put(macroP.src / "generated.nim", "const generatedValue* = 1\n")
  put(macroP.tests / "test_a.nim", """
import std/[macros, unittest]
macro generatedImport(): untyped =
  result = quote do:
    import generated
generatedImport()
suite "test_a":
  test "test_a": check generatedValue in [1, 2]
""")
  put(macroP.tests / "test_b.nim", unit("test_b"))
  discard macroP.ok("macro initial")
  put(macroP.src / "generated.nim", "const generatedValue* = 2\n")
  discard macroP.ok("macro dependency changed")
  doAssert macroP.diag()[0] != "hit"
  macroP.groups(["test_a", "test_b"])
  discard macroP.ok("macro remains standalone")
  doAssert macroP.modeOf("test_a").startsWith("standalone:")
  removeDir(macroP.dir)

  discard p.ok("cache baseline restore")
  let goodMeta = readFile(p.meta())
  let goodBinary = readFile(p.binary())
  let goodLog = readFile(p.build / "tests" / "test_a.compile.log")

  # Legacy metadata without diagnostic groups remains reusable.
  let legacy = parseJson(goodMeta)
  legacy.delete("key_groups")
  put(p.meta(), $legacy & "\n")
  discard p.ok("legacy metadata")
  p.hit()
  let originalRoot = readFile(p.tests / "test_a.nim")
  put(p.tests / "test_a.nim", originalRoot.replace("const rootValue = \"A\"", "const rootValue = \"B\""))
  discard p.ok("legacy changed")
  let ld = p.diag()
  doAssert ld[0] == "changed" and ld[2] == "legacy metadata", ld.join("/")
  put(p.tests / "test_a.nim", originalRoot)
  discard p.ok("legacy restore")

  put(p.meta(), goodMeta[0 ..< goodMeta.len div 2])
  discard p.ok("truncated metadata")
  doAssert p.diag()[0] == "invalid" and p.diag()[2] == "metadata"

  for malformed in 0 .. 3:
    let j = parseJson(goodMeta)
    case malformed
    of 0: j["key_groups"]["unknown"] = %sha256Hex("x")
    of 1: j["key_groups"]["identity"] = %"BAD"
    of 2: j["key_groups"].delete("identity")
    else: j["key_groups"] = %"wrong"
    put(p.meta(), $j)
    discard p.ok("malformed diagnostic metadata")
    doAssert p.diag()[0] == "invalid"

  put(p.binary(), goodBinary[0 ..< goodBinary.len div 2])
  discard p.ok("altered binary")
  doAssert p.diag()[0] == "invalid" and p.diag()[2] == "binary"
  put(p.build / "tests" / "test_a.compile.log", goodLog & "altered\n")
  discard p.ok("altered compile log")
  doAssert p.diag()[0] == "invalid" and p.diag()[2] == "compile_log"

  put(p.tests / "test_a.nim", originalRoot & "\nthis is ((( invalid\n")
  discard p.bad("failed compilation")
  doAssert not fileExists(p.meta())
  discard p.bad("failed compilation repeat", 2, ["--resume"])
  put(p.tests / "test_a.nim", originalRoot)
  discard p.ok("compile repaired")

  when defined(posix):
    put(p.control / "mode", "mutate")
    discard p.bad("edit during compilation", 2, ["--rebuild"])
    doAssert not fileExists(p.meta())
    drop(p.control / "mode")
    put(p.tests / "test_a.nim", originalRoot)
    discard p.ok("after concurrent edit")

  removeFile(p.meta())
  put(p.meta() & ".tmp123", goodMeta)
  discard p.ok("interrupted publication")
  doAssert p.diag()[0] == "new"
  p.expectDiag("new", "")
  removeDir(p.dir)

proc groupChecks() =
  let p = project("groups")
  put(p.src / "alpha.nim", "const sharedValue* = 1\n")
  put(p.src / "beta.nim", "const sharedValue* = 2\n")
  let a = "import alpha\n" & unit("test_a", "echo sharedValue\ncheck sharedValue == 1")
  let b = unit("test_b")
  put(p.tests / "test_a.nim", a)
  put(p.tests / "test_b.nim", "import beta\n" & unit("test_b", "echo sharedValue\ncheck sharedValue == 2"))
  put(p.tests / "test_c.nim", unit("test_c"))
  put(p.tests / "test_d.nim", unit("test_d"))
  p.groups(["test_a", "test_b"])

  # Generator s77-group-v2 compiles every member as its own module, so equal
  # top-level names in different members cannot collide: the group must build
  # and each member must observe only its own imports.
  let collision = p.ok("same names in separate member modules")
  doAssert p.modeOf("test_a") == "grouped:eligible", collision.output & rd(p.current / "groups.tsv")
  doAssert p.modeOf("test_b") == "grouped:eligible", collision.output & rd(p.current / "groups.tsv")
  doAssert "1" in p.runLog("test_a").splitLines and "2" notin p.runLog("test_a").splitLines
  doAssert "2" in p.runLog("test_b").splitLines and "1" notin p.runLog("test_b").splitLines

  put(p.tests / "test_b.nim", b)
  discard p.ok("group repaired")
  discard p.ok("group warm")
  p.hit("test_a"); p.hit("test_b")
  put(p.tests / "test_b.nim", b & "# member edit\n")
  discard p.ok("edit one group member")
  doAssert p.diag("test_a")[0] == "changed" and p.diag("test_b")[0] == "changed"
  put(p.tests / "test_d.nim", unit("test_d", "echo 3\ncheck true"))
  discard p.ok("edit unrelated standalone")
  p.hit("test_a"); p.hit("test_b")

  # A grouped syntax error falls back and retains the original failure.
  put(p.tests / "test_b.nim", b & "this is ((( invalid\n")
  let syntax = p.bad("grouped syntax error")
  doAssert "grouped compilation failed" in p.modeOf("test_a"), syntax.output & rd(p.current / "groups.tsv")
  doAssert "grouped compilation failed" in p.modeOf("test_b"), syntax.output & rd(p.current / "groups.tsv")
  doAssert not fileExists(p.meta("test_b")), syntax.output
  doAssert not ("FAILED test_a (" in syntax.output), syntax.output
  put(p.tests / "test_b.nim", b)
  discard p.ok("repair syntax")

  for (member, _) in [("", 0), ("unknown", 1)]:
    let env = newStringTable(modeCaseSensitive)
    for k, v in envPairs():
      if k != "NIM_PHYSICS_GROUP_MEMBER": env[k] = v
    if member.len > 0: env["NIM_PHYSICS_GROUP_MEMBER"] = member
    let pr = startProcess(p.binary("test_a"), env = env, options = {poStdErrToStdOut})
    let o = finish(pr)
    doAssert o.code == 2, o.output
    doAssert "[OK]" notin o.output

  let validManifest = readFile(p.tests / "compile_groups.json")
  let invalid = [
    "{",
    """{"schema":2,"groups":[]}""",
    """{"schema":1,"groups":[{"id":"BAD","members":["test_a","test_b"]}]}""",
    """{"schema":1,"groups":[{"id":"g","members":["test_a"]}]}""",
    """{"schema":1,"groups":[{"id":"g","members":["test_a","missing"]}]}""",
    """{"schema":1,"groups":[{"id":"g","members":["test_a","test_a"]}]}""",
    """{"schema":1,"groups":[{"id":"g","members":["test_a","test_b"]},{"id":"h","members":["test_b","test_c"]}]}""",
    """{"schema":1,"groups":[{"id":"g","members":["test_a","test_b"]},{"id":"g","members":["test_c","test_d"]}]}""",
    """{"schema":1,"groups":[{"id":"g","members":["test_a","test_b","test_c","test_d","test_e"]}]}"""
  ]
  for text in invalid:
    put(p.tests / "compile_groups.json", text)
    let o = p.run(2)
    doAssert o.code == 2, text & "\n" & o.output
  put(p.tests / "compile_groups.json", validManifest)

  when defined(posix):
    put(p.control / "mode", "mutate")
    put(p.control / "mutate_path", p.tests / "test_b.nim")
    discard p.bad("group input changed during compilation", 2, ["--rebuild"])
    doAssert not fileExists(p.meta("test_a"))
    doAssert not fileExists(p.meta("test_b"))
    doAssert p.invocations() == 3, "grouped input change must not fall back\n" & $p.summary()
    drop(p.control / "mode")
    drop(p.control / "mutate_path")
    put(p.tests / "test_b.nim", b)
    discard p.ok("restore grouped concurrent edit")

  removeFile(p.meta("test_b"))
  discard p.ok("interrupted group publication")
  doAssert p.diag("test_b")[0] == "new"
  discard p.ok("group publication warm")
  p.hit("test_a"); p.hit("test_b")

  # Crashing member does not prevent its companions from running.
  put(p.tests / "test_a.nim", unit("test_a", "quit(7)"))
  let crashed = p.bad("crashing member")
  doAssert "FAIL test_a " in crashed.output and "PASS test_b " in crashed.output, crashed.output
  doAssert "[OK] test_b" in p.runLog("test_b")

  let shardText = """
import std/unittest
suite "test_a":
  test "one": check true
  test "two": check true
"""
  put(p.tests / "test_a.nim", shardText)
  var pl = ShardPlan(sourceSha256: sha256Hex(shardText))
  pl.inventory.add TestEntry(suite: "test_a", test: "one", seconds: 1.0)
  pl.inventory.add TestEntry(suite: "test_a", test: "two", seconds: 1.0)
  pl.shards = @[@[0], @[1]]
  var m = ShardManifest()
  m.files["test_a"] = pl
  put(p.tests / "shards.json", encodeShardManifest(m))
  discard p.ok("grouped shards", 4)
  let groupedShards = p.runLog("test_a")
  discard p.ok("standalone shards", 4, ["--no-groups"])
  doAssert p.runLog("test_a") == groupedShards
  discard p.ok("grouped unsharded", 4, ["--no-shards"])
  doAssert p.runLog("test_a") == groupedShards
  put(p.tests / "shards.json", $(%*{"schema": 1, "files": {}}))
  removeFile(p.tests / "shards.json")
  removeDir(p.dir)

  # Inject each runtime failure into fresh and reused grouped binaries.
  let f = project("failures")
  let injected = [
    ("assert", "check 1 == 2"),
    ("crash", "quit(7)"),
    ("timeout", "importClock()"),
    ("missing", "check true"),
    ("duplicate", "echo \"  [OK] unexpected duplicate\""),
    ("extra", "check true")]
  var fm = ShardManifest()
  for (name, action) in injected:
    let n = "test_" & name
    var text = "import std/[unittest, os]\n"
    text.add "proc importClock() = sleep(600000)\n"
    text.add "suite " & escape(n) & ":\n"
    text.add "  test \"good\": check true\n"
    text.add "  test \"bad\":\n    " & action & "\n"
    if name == "extra":
      # Shard selectors filter out additional unittest declarations, so emit the
      # unexpected result unconditionally to exercise fresh and reused binaries.
      text.add "echo " & escape("  [OK] extra") & "\n"
    put(f.tests / (n & ".nim"), text)
    var fp = ShardPlan(sourceSha256: sha256Hex(text))
    for t in ["good", (if name == "missing": "absent" else: "bad")]:
      fp.inventory.add TestEntry(suite: n, test: t, seconds: 1.0)
    fp.shards = @[@[0], @[1]]
    fm.files[n] = fp
  put(f.tests / "shards.json", encodeShardManifest(fm))
  put(f.tests / "compile_groups.json", $(%*{"schema":1,"groups":[
    {"id":"f1","members":["test_assert","test_crash","test_timeout"]},
    {"id":"f2","members":["test_missing","test_duplicate","test_extra"]}]}))
  for attempt in 0 .. 1:
    let o = f.bad("injected failures", 8, ["--timeout:4", "--compile-timeout:120"])
    for (name, _) in injected:
      let n = "test_" & name
      doAssert ("FAILED " & n & " (") in o.output, n & "\n" & o.output
      if attempt == 1: f.hit(n)
  removeDir(f.dir)

type FixtureArgs = object
  directory: string
  fixture: RunnerFixture

proc fixtureWorker(a: ptr FixtureArgs) {.thread.} =
  a.fixture = acquireTestRunner(repoRoot, a.directory)

proc fixtureChecks() =
  when defined(posix):
    let shared = tmpRoot / "shared_fixture"
    createDir(shared)
    defer: removeDir(shared)
    putEnv("NIM_PHYSICS_SHARED_RUNNER_DIR", shared)
    try:
      var args: array[2, FixtureArgs]
      var threads: array[2, Thread[ptr FixtureArgs]]
      for i in 0 ..< 2:
        args[i].directory = tmpRoot / ("concurrent_" & $i)
        createThread(threads[i], fixtureWorker, addr args[i])
      for i in 0 ..< 2: joinThread(threads[i])
      for i in 0 ..< 2:
        doAssert args[i].fixture.code == 0, args[i].fixture.output
      doAssert args[0].fixture.shared != args[1].fixture.shared,
        "concurrent acquisition should build once and share once"
      let master = shared / "run_tests"
      doAssert fpUserWrite notin getFilePermissions(master)
      let first = args[0].fixture.path
      let second = args[1].fixture.path
      let digest = sha256Hex(readFile(master))
      writeFile(first, "private corruption")
      doAssert sha256Hex(readFile(second)) == digest
      doAssert sha256Hex(readFile(master)) == digest
      removeFile(second)
      let again = acquireTestRunner(repoRoot, tmpRoot / "again")
      doAssert again.code == 0 and again.shared

      setFilePermissions(master, exePerms)
      writeFile(master, "corrupt master")
      let repaired = acquireTestRunner(repoRoot, tmpRoot / "repaired")
      doAssert repaired.code == 0 and not repaired.shared, repaired.output
      doAssert sha256Hex(readFile(repaired.path)) == sha256Hex(readFile(master))

      # Change only an independent copy of the runner inputs.
      let copy = tmpRoot / "runner_inputs"
      createDir(copy)
      copyDir(repoRoot / "tools", copy / "tools")
      createDir(copy / "cg")
      for n in ["universal_parallel_test_runner_nim", "universal_bench_stats_nim"]:
        copyDir(repoRoot / "cg" / n, copy / "cg" / n)
      copyFile(repoRoot / "config.nims", copy / "config.nims")
      let initial = acquireTestRunner(copy, tmpRoot / "copy1")
      doAssert initial.code == 0 and not initial.shared, initial.output
      let tool = copy / "tools" / "run_tests.nim"
      writeFile(tool, readFile(tool) & "\n# changed fixture runner input\n")
      let changed = acquireTestRunner(copy, tmpRoot / "copy2")
      doAssert changed.code == 0 and not changed.shared, changed.output
      let unchanged = acquireTestRunner(copy, tmpRoot / "copy3")
      doAssert unchanged.code == 0 and unchanged.shared, unchanged.output

      delEnv("NIM_PHYSICS_SHARED_RUNNER_DIR")
      let nestedDefault = acquireTestRunner(repoRoot, tmpRoot / "private_default")
      # Private fallback is checked with the actual original compilation path.
      doAssert nestedDefault.code == 0 and not nestedDefault.shared, nestedDefault.output
    finally:
      delEnv("NIM_PHYSICS_SHARED_RUNNER_DIR")
  else:
    discard initialShared.len

proc modeChecks() =
  let p = project("modes")
  put(p.tests / "test_a.nim", unit("test_a", "echo \"mode-a\"\ncheck true"))
  put(p.tests / "test_b.nim", unit("test_b", "echo \"mode-b\"\ncheck true"))
  put(p.tests / "test_c.nim", unit("test_c", "echo \"mode-c\"\ncheck true"))
  p.groups(["test_a", "test_b", "test_c"])
  var want: seq[string]
  for i, jobs in [1, 2, 4, 8]:
    discard p.ok("workers " & $jobs, jobs)
    var got: seq[string]
    for n in ["test_a", "test_b", "test_c"]: got.add p.runLog(n)
    if i == 0: want = got
    else: compareRows(got, want, "worker count")
    for n in ["test_a", "test_b", "test_c"]:
      doAssert p.modeOf(n).startsWith("grouped:")

  put(p.dir / "build" / "unused", "")
  for estimates in [
      "",
      "test_a\t0\ntest_b\t0\ntest_c\t0\n",
      "test_a\t-5\ntest_b\t-1\ntest_c\t-2\n",
      "test_a\tNaN\ntest_b\tNaN\ntest_c\tNaN\n",
      "test_a\tInf\ntest_b\tInf\ntest_c\tInf\n",
      "test_a\t1e308\ntest_b\t1e308\ntest_c\t1e308\n"]:
    let path = p.build / "test_runs" / "timings.tsv"
    if estimates.len == 0: drop(path)
    else: put(path, estimates)
    discard p.ok("scheduling estimates", 4)
    doAssert p.runLog("test_a") == want[0]

  discard p.ok("only one", 2, ["--only:test_a"])
  doAssert p.modeOf("test_a").startsWith("standalone:")
  discard p.ok("only two", 2, ["--only:test_b", "--only:test_c"])
  doAssert p.modeOf("test_b") == "grouped:eligible subset"
  let subset = sha256Hex(canonicalEncode(@["test_b", "test_c"]))[0 ..< 12]
  doAssert dirExists(p.build / "compile_groups" / ("g_" & subset))
  discard p.ok("only two warm", 2, ["--only:test_c", "--only:test_b"])
  p.hit("test_b"); p.hit("test_c")

  for mode in ["--debug", "--fast", "--flags:-d:mode77", "--no-groups"]:
    discard p.ok(mode, 2, [mode])
    for i, n in ["test_a", "test_b", "test_c"]:
      doAssert p.modeOf(n).startsWith("standalone:")
      doAssert p.runLog(n) == want[i]

  discard p.ok("rebuild", 2, ["--rebuild"])
  doAssert p.invocations() == 1
  p.expectDiag("forced", "")
  discard p.ok("no binary cache", 2, ["--no-binary-cache"])
  doAssert p.invocations() == 1
  for n in ["test_a", "test_b", "test_c"]:
    doAssert not fileExists(p.meta(n))
    doAssert p.diag(n)[0] == "uncacheable"
  discard p.ok("resume after uncached", 2, ["--resume"])

  let twoTests = """
import std/unittest
suite "test_a":
  test "one": check true
  test "two": check true
"""
  put(p.tests / "test_a.nim", twoTests)
  p.plan("test_a", ["one", "two"], @[@[0], @[1]])
  put(p.tests / "test_a.nim", twoTests & "# stale plan\n")
  let stale = p.ok("stale shard plan", 4)
  doAssert "stale shard manifest" in stale.output, stale.output
  doAssert "[OK] one" in p.runLog("test_a") and "[OK] two" in p.runLog("test_a")

  let budgetPath = p.tests / "time_budget.tsv"
  var budget = TimeBudget(targetS: 600.0, limitS: 660.0)
  let rules = BudgetRules(fileFactor: 1.5, fileSlackS: 20.0, newFileS: 120.0, suiteFactor: 1.2)
  put(budgetPath, encodeTimeBudget(budget))
  discard p.ok("budget reporting")
  let s = p.summary()
  let b = parseJson(readFile(p.current / "budget.json"))
  for j in [s, b]:
    doAssert j.hasKey("worker_s") and j.hasKey("wall_margin_600_s") and j.hasKey("compiler_invocations")
    doAssert abs(j{"wall_margin_600_s"}.getFloat - (600.0 - j{"wall_s"}.getFloat)) < 1e-9
  doAssert abs(s{"worker_s"}.getFloat -
               (s{"compile_s"}.getFloat + s{"run_s"}.getFloat)) < 1e-9

  for cls in ["W", "F"]:
    let selected =
      if cls == "W": selectSuiteBudget(budget, "W", 550.0, 600.0, 1800.0, 2100.0)
      else: selectSuiteBudget(budget, "F", 550.0, 600.0, 1800.0, 2100.0)
    doAssert selected.targetS == (if cls == "W": 550.0 else: 600.0)
    doAssert selected.limitS == (if cls == "W": 600.0 else: 660.0)
    for boundary in [550.0, 570.0, 600.0, 660.0]:
      for extra in [0.0, 0.001]:
        let wall = boundary + extra
        let r = evaluateBudget(selected, BudgetRun(wallS: wall, eligible: true,
          strict: true, budgetPresent: true), rules)
        doAssert r.strictFailed == (wall > selected.limitS)
        var targetWarning = false
        for w in r.warnings:
          if "target" in w: targetWarning = true
        doAssert targetWarning == (wall > selected.targetS)

  # Tests depending on their source or main-module status must stay standalone.
  put(p.tests / "test_a.nim", """import std/[unittest, os]
when isMainModule:
  suite "test_a":
    test "test_a":
      check getAppFilename().len > 0
""")
  put(p.tests / "test_b.nim", "const source77 = currentSourcePath()" & $(chr(10)) &
    unit("test_b", "check source77.len > 0 and source77[^11 .. ^1] == " & escape("/test_b.nim")))
  put(p.tests / "test_c.nim", unit("test_c"))
  drop(p.tests / "shards.json")
  discard p.ok("source-dependent tests remain standalone")
  doAssert p.modeOf("test_a").startsWith("standalone:uses "), p.modeOf("test_a")
  doAssert p.modeOf("test_b").startsWith("standalone:uses "), p.modeOf("test_b")
  doAssert "[OK] test_a" in p.runLog("test_a")
  doAssert "[OK] test_b" in p.runLog("test_b")

  let report = "S70-1 T=float64 steps=30 maxVolErr=9.235e-15 maxDiv=0.000e+00 retries=0 time=1.185s\n"
  let physical = "S70-4 T=float64 time=0.250 tip=1.0\n"
  for n in ["test_slice70_free_surface", "test_slice70_free_surface32",
            "test_slice70_free_surface_sweep", "test_slice70_free_surface_world"]:
    doAssert compareNamedLogs(n, report & physical,
      report.replace("1.185s", "2.500s") & physical).status == "timing-only"
    doAssert compareNamedLogs(n, report & physical,
      report & physical.replace("0.250", "0.251")).status == "DIFF"
    doAssert compareNamedLogs(n, report, report.replace("retries=0", "retries=1")).status == "DIFF"
    doAssert compareNamedLogs(n, report, report.replace("\n", " trailing\n")).status == "DIFF"
  doAssert compareNamedLogs("test_other", report, report.replace("1.185s", "2.500s")).status == "DIFF"

  doAssert compareNamedLogs("test_slice70_free_surface", physical, physical).status == "identical"

  # Changing each individual key group must identify only that group.
  var inputs: seq[InputGroup]
  for name in keyGroupOrder:
    inputs.add (name: name, fields: @["initial"])
  let initial = digestGroups(inputs)
  doAssert explainReuse(initial, initial).kind == "hit"
  for i in 0 ..< inputs.len:
    var changed = inputs
    changed[i].fields = @["changed"]
    let d = explainReuse(initial, digestGroups(changed))
    doAssert d.kind == "changed" and d.groups == @[inputs[i].name]
  removeDir(p.dir)

suite "Slice 77 suite throughput and exact runtime":
  test "T77-1: world traces and kernel bits":
    worldChecks77[float64]()
    worldChecks77[float32]()
    var kernels = kernel77[float32]()
    kernels.add kernel77[float64]()
    compareRows(kernels, rowsOf(repoRoot / "tests" / "slice77_kernel_reference.tsv"), "kernel sweep")

  test "T77-2: kernel and fault sweep":
    var expected: seq[string]
    for l in rowsOf(repoRoot / "tests" / "slice77_reference.tsv"):
      if "\tfault-" in l: expected.add l
    var actual: seq[string]
    for name in ["eulerian_two_way", "free_surface_walls", "periodic_eulerian", "hydroelastic"]:
      for transactional in [false, true]:
        if name != "hydroelastic":
          actual.add fault77[float32](name, true, transactional)
        actual.add fault77[float32](name, false, transactional)
        if name != "hydroelastic":
          actual.add fault77[float64](name, true, transactional)
        actual.add fault77[float64](name, false, transactional)
    expected.sort()
    actual.sort()
    compareRows(actual, expected, "fault sweep")
    hashingChecks()
    allocationChecks77[float32]()
    allocationChecks77[float64]()

when not defined(s77KernelOnly):
  suite "Slice 77 runner integration":
    test "T77-3: grouped end-to-end runner":
      engineChecks()
    test "T77-4: cache and diagnostic sweep":
      cacheChecks()
      groupChecks()
    test "T77-5: shared runner fixture":
      fixtureChecks()
    test "T77-6: modes, scheduling and budgets":
      modeChecks()

removeDir(tmpRoot)
