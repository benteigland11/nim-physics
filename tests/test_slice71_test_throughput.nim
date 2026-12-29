## Build Slice 71: verified binary reuse and exact runtime kernels (vault Note 283).
import std/[unittest, os, osproc, strutils, tables, json, algorithm, streams, math, times, sequtils]
import nim_physics
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib
import slice71_world_trace
when defined(posix):
  import std/posix

const repoRoot = currentSourcePath().parentDir.parentDir
let tmpRoot = getTempDir() / ("nphys_s71_" & $getCurrentProcessId() & "_" & ($epochTime()).replace(".", "_"))
let runner = tmpRoot / "run_tests".addFileExt(ExeExt)

proc bits[T: SomeFloat](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x))
  else: cast[uint64](x)

proc golden(parallel: bool): seq[string] =
  for l in readFile(repoRoot / "tests" / "slice71_reference.tsv").splitLines:
    if l.len == 0 or l.startsWith("#"): continue
    let mode = l.split('\t')[1]
    let p = mode.startsWith("parallel") or mode == "try"
    if p == parallel: result.add l

proc compareTraces(got, want: seq[string]) =
  doAssert got.len == want.len
  var mismatches = 0
  for i in 0 ..< min(got.len, want.len):
    if got[i] != want[i]:
      inc mismatches
      checkpoint("expected: " & want[i] & "\nactual:   " & got[i])
  doAssert mismatches == 0

proc cachedOperators[T: SomeFloat]() =
  var scratch: CgScratch[T]
  for dims in [[1, 1, 1], [2, 3, 4], [4, 5, 3], [8, 8, 8]]:
    for regime in 0 .. 2:
      var g = GridDims(nx: dims[0], ny: dims[1], nz: dims[2])
      if regime == 1: g.periodic = [true, true, true]
      if regime == 2:
        g.periodic = [true, false, true]
        g.openSide = [true, false, true, false, false, true]
      let n = g.cellCount
      scratch.r.setLen(n); scratch.d.setLen(n); scratch.q.setLen(n)
      for kind in 0 .. 5:
        let mask = kernelMask(n, kind, seed = 1)
        var x, y, z = newSeq[T](n)
        for c in 0 ..< n:
          if mask[c] != cellFluid: x[c] = T(NaN)
          elif c mod 3 == 0: x[c] = T(-0.0)
          else: x[c] = T(float(c mod 7 - 3) * 0.125)
        applyPoisson(g, mask, x, y)
        applyPoissonCached(g, mask, x, z, scratch)
        var same = true
        for c in 0 ..< n:
          if bits(y[c]) != bits(z[c]): same = false
        doAssert same
  # Converged and zero-iteration solves must not create a cache.
  let g = GridDims(nx: 3, ny: 3, nz: 3)
  let n = g.cellCount
  let mask = newSeq[uint8](n)
  var scratch2 = initCgScratch[T](g)
  var rhs = newSeq[T](n)
  var x = newSeq[T](n)
  for c in 0 ..< n: rhs[c] = T(c + 1)
  var converged = newSeq[T](n)
  var zeroRhs = newSeq[T](n)
  when defined(nimAllocStats):
    let lazyBefore = getAllocStats()
    discard cgSolve(g, mask, rhs, x, T(1e-5), 0, scratch2)
    discard cgSolve(g, mask, zeroRhs, converged, T(1e-5), 20, scratch2)
    let lazyDelta = getAllocStats() - lazyBefore
    let lazyText = $lazyDelta
    let la = lazyText.find("allocCount: ")
    doAssert parseInt(lazyText[la + 12 ..< lazyText.find(",", la)]) == 0
  else:
    discard cgSolve(g, mask, rhs, x, T(1e-5), 0, scratch2)
    discard cgSolve(g, mask, zeroRhs, converged, T(1e-5), 20, scratch2)
  for c in 0 ..< n: x[c] = T(0)
  for c in 0 ..< n: x[c] = T(0)
  discard cgSolve(g, mask, rhs, x, T(1e-5), 20, scratch2)
  when defined(nimAllocStats):
    let before = getAllocStats()
    for _ in 0 ..< 5:
      for c in 0 ..< n: x[c] = T(0)
      discard cgSolve(g, mask, rhs, x, T(1e-5), 20, scratch2)
    let delta = getAllocStats() - before
    let rendered = $delta
    let a = rendered.find("allocCount: ")
    let e = rendered.find(",", a)
    doAssert parseInt(rendered[a + 12 ..< e]) == 0

proc worldChecks[T: SomeFloat]() =
  # Checkpoints for closed fluid with a rigid body and for mooring.
  for kind in 0 .. 1:
    var s: Scene71[T]
    if kind == 0: s = makeFluid[T]("closed", 4, 5, 3)
    else: s = makeMooring[T]()
    s.w.step(T(dt71))
    let initial = digest(s)
    let initialHash = worldStateHash(s.w)
    var restored = s
    if kind == 0:
      # Eulerian fluids are not serialized by default; verify refusal and
      # continue an independent in-memory copy.
      doAssert saveWorldBytes(s.w).error == seUnsupportedActiveSubsystem
      let partial = saveWorldBytes(s.w, allowPartial = true)
      doAssert partial.error == seOk
    else:
      let saved = saveWorldBytes(s.w)
      doAssert saved.error == seOk
      restored.w = initWorld[T]()
      doAssert restoreWorldBytes(restored.w, saved.data) == seOk
    if kind == 0:
      doAssert digest(restored) == initial
      doAssert worldStateHash(restored.w) == initialHash
    else:
      doAssert saveWorldBytes(restored.w).data == saveWorldBytes(s.w).data

    for bad in [T(Inf), T(-Inf), T(NaN)]:
      let r = s.w.tryStep(bad)
      doAssert not r.isOk
      doAssert digest(s) == initial
      doAssert worldStateHash(s.w) == initialHash

    let a = s.runScene(0, steps = 3)
    let b = restored.runScene(0, steps = 3)
    doAssert a == b

    if kind == 0:
      # Change topology after copying: both independent worlds must agree.
      for flip in 0 .. 1:
        var target = if flip == 0: addr s else: addr restored
        target[].w.eulerian(target[].fh).userCellKind[0] = cellSolid
        target[].w.eulerian(target[].fh).resetCellsFromUser()
      doAssert s.runScene(0, steps = 2) == restored.runScene(0, steps = 2)

  var free = makeFluid[T]("free", 4, 5, 3)
  free.w.step(T(dt71))
  let beforeFree = digest(free)
  doAssert saveWorldBytes(free.w).error == seUnsupportedActiveSubsystem
  let badFree = free.w.tryStep(T(Inf))
  doAssert not badFree.isOk
  doAssert digest(free) == beforeFree
  doAssert free.bodies.len >= 2
  var topologies: seq[seq[uint8]]
  for step in 0 ..< 3:
    free.prepare(step)
    free.w.step(T(dt71))
    let k = free.w.eulerian(free.fh).cellKind
    if k notin topologies: topologies.add k
  doAssert topologies.len >= 2

  for kind in 0 .. 2:
    var s: Scene71[T]
    if kind == 0: s = makeFluid[T]("periodic", 4, 5, 3)
    elif kind == 1: s = makeFluid[T]("free", 4, 5, 3)
    else: s = makeMooring[T]()
    for _ in 0 ..< 20: s.w.step(T(dt71))
    when defined(nimAllocStats):
      let before = getAllocStats()
      for _ in 0 ..< 10: s.w.step(T(dt71))
      let delta = getAllocStats() - before
      let rendered = $delta
      let a = rendered.find("allocCount: ")
      let e = rendered.find(",", a)
      let count = parseInt(rendered[a + 12 ..< e])
      checkpoint($T & " " & s.name & " allocations=" & $count)
      doAssert count == 0

type
  Project = ref object
    dir, tests, src, build, control, wrapper: string
  Output = object
    output: string
    code: int

let realNim = expandFilename(findExe("nim"))
const exePerms = {fpUserRead, fpUserWrite, fpUserExec, fpGroupRead, fpGroupExec, fpOthersRead, fpOthersExec}

proc readOr(path: string): string =
  if fileExists(path): readFile(path) else: ""

proc put(path, content: string) =
  createDir(path.parentDir)
  writeFile(path, content)

proc wrapperScript(control: string): string =
  result = "#!/usr/bin/python3\nCTL = " & escape(control) & "\nREAL = " & escape(realNim) & "\n" & """
import os, sys, time, subprocess
def path(n): return os.path.join(CTL, n)
def rd(n):
    try:
        with open(path(n)) as f: return f.read()
    except FileNotFoundError: return ""
def log(s):
    with open(path("calls"), "a") as f: f.write(s + "\n")
args = sys.argv[1:]
if args and args[0] == "--version":
    log("version")
    r = subprocess.call([REAL] + args)
    sys.stdout.write(rd("version"))
    sys.exit(r)
log("compile")
mode = rd("mode").strip()
out = ""
for a in args:
    if a.startswith("-o:"): out = a[3:]
def pause():
    with open(path("marker.tmp"), "w") as f: f.write(str(os.getpid()))
    os.replace(path("marker.tmp"), path("marker"))
    while not os.path.exists(path("release")):
        time.sleep(0.05)
if mode in ("before", "during"):
    if mode == "during":
        print("fixture compiler entered", flush=True)
    pause()
if mode == "partial":
    with open(out, "w") as f: f.write("partial")
    pause()
rc = subprocess.call([REAL] + args)
if mode == "after": pause()
if mode == "mutate":
    with open(args[-1], "a") as f: f.write("# changed during compilation\n")
sys.exit(rc)
"""

proc project(name: string): Project =
  let d = tmpRoot / name
  result = Project(dir: d, tests: d / "tests", src: d / "src", build: d / "build",
                   control: d / "control", wrapper: d / "control" / "nim_wrapper")
  for p in [result.tests, result.src, result.control, d / "tools"]: createDir(p)
  writeFile(result.wrapper, wrapperScript(result.control))
  setFilePermissions(result.wrapper, exePerms)

proc countLog(p: Project; text: string): string =
  let counter = p.control / "executions"
  "import std/syncio\nblock:\n  let counter = open(" & escape(counter) & ", fmAppend)\n  counter.writeLine(" &
    escape(text) & ")\n  counter.close()\n"

proc count(p: Project): int = readOr(p.control / "executions").splitLines.filterIt(it.len > 0).len
proc calls(p: Project): int =
  for l in readOr(p.control / "calls").splitLines:
    if l == "compile": inc result

proc current(p: Project): string = p.build / "test_runs" / "current"
proc binPath(p: Project; name = "test_a"): string = p.build / "tests" / name
proc metaPath(p: Project; name = "test_a"): string = p.build / "tests" / (name & ".build.json")
proc logPath(p: Project; name = "test_a"): string = p.build / "tests" / (name & ".compile.log")
proc runLog(p: Project; name = "test_a"): string = readOr(p.current / (name & ".run.log"))

proc summary(p: Project): JsonNode =
  let t = readOr(p.current / "summary.json")
  if t.len == 0: newJObject() else: parseJson(t)

proc argsFor(p: Project; jobs: int; extra: openArray[string]; compiler = ""): seq[string] =
  result = @["-j:" & $jobs, "--tests-dir:" & p.tests, "--build-dir:" & p.build,
             "--src-path:" & p.src, "--nim:" & (if compiler.len > 0: compiler else: p.wrapper)]
  result.add extra

proc run(p: Project; jobs = 2; extra: openArray[string] = []; compiler = ""): Output =
  let pr = startProcess(runner, workingDir = p.dir, args = argsFor(p, jobs, extra, compiler),
                        options = {poStdErrToStdOut})
  try:
    result.output = pr.outputStream.readAll()
    result.code = pr.waitForExit()
  finally:
    pr.close()

proc decision(p: Project; name = "test_a"): string =
  for l in readOr(p.current / "binary_cache.tsv").splitLines:
    let f = l.split('\t')
    if f.len >= 6 and f[0] == name: return f[1]

type Expect = enum eCompiled, eHit, eFailed

proc expectRun(p: Project; label: string; e: Expect; jobs = 2; extra: openArray[string] = [];
               compiler = ""): Output =
  let beforeCalls = calls(p)
  let beforeCount = count(p)
  result = run(p, jobs, extra, compiler)
  case e
  of eCompiled:
    if result.code != 0 or calls(p) <= beforeCalls:
      checkpoint(label & "\n" & result.output)
    doAssert result.code == 0
    doAssert calls(p) > beforeCalls
    doAssert count(p) > beforeCount
  of eHit:
    if result.code != 0 or calls(p) != beforeCalls:
      checkpoint(label & "\n" & result.output)
    doAssert result.code == 0
    doAssert calls(p) == beforeCalls
    doAssert count(p) > beforeCount
  of eFailed:
    if result.code == 0:
      checkpoint(label & "\n" & result.output)
    doAssert result.code != 0

proc sameTimeEdit(path, content: string) =
  let old = getLastModificationTime(path)
  writeFile(path, content)
  setLastModificationTime(path, old)

when defined(posix):
  proc waitFile(path: string; seconds = 30.0): bool =
    let deadline = epochTime() + seconds
    while epochTime() < deadline:
      if fileExists(path) and getFileSize(path) > 0: return true
      sleep(20)
    false

  proc resetControl(p: Project) =
    for n in ["mode", "marker", "release"]:
      removeFile(p.control / n)

  proc startRunner(p: Project; jobs = 2; extra: openArray[string] = []): Process =
    startProcess(runner, workingDir = p.dir, args = argsFor(p, jobs, extra),
                 options = {poStdErrToStdOut})

  proc finish(pr: Process): Output =
    result.output = pr.outputStream.readAll()
    result.code = pr.waitForExit()
    pr.close()

  proc stopRunner(p: Project; pr: Process; signal = posix.SIGINT): Output =
    discard posix.kill(Pid(pr.processID), signal)
    let marker = readOr(p.control / "marker").strip
    if signal == posix.SIGKILL and marker.len > 0:
      discard posix.kill(Pid(parseInt(marker)), posix.SIGKILL)
    result = finish(pr)
    if marker.len > 0:
      let pid = Pid(parseInt(marker))
      for _ in 0 ..< 50:
        if posix.kill(pid, 0) != 0: break
        sleep(20)
      if posix.kill(pid, 0) == 0:
        discard posix.kill(pid, posix.SIGKILL)
    p.resetControl()

proc savePlan(p: Project; name: string; tests: openArray[string]; partitions: seq[seq[int]]) =
  var m = ShardManifest()
  if fileExists(p.tests / "shards.json"):
    m = parseShardManifest(readFile(p.tests / "shards.json"))
  var plan = ShardPlan(sourceSha256: sha256Hex(readFile(p.tests / (name & ".nim"))))
  for t in tests: plan.inventory.add TestEntry(suite: "s", test: t, seconds: 1.0)
  plan.shards = partitions
  m.files[name] = plan
  writeFile(p.tests / "shards.json", encodeShardManifest(m))

proc simple(name: string): Project =
  result = project(name)
  put(result.src / "value.nim", "const fixtureValue* = \"value-A\"\n")
  put(result.tests / "test_a.nim", "import value\n" & result.countLog("a") & "echo fixtureValue\n")

proc executable(path: string) = setFilePermissions(path, exePerms)

createDir(tmpRoot)
delEnv("NIM_PHYSICS_TEST_ARGS")
delEnv("NIM_PHYSICS_TEST_JOBS")
proc buildOnly(): Output =
  let pr = startProcess("nim", workingDir = repoRoot,
    args = ["c", "-d:release", "--hints:off", "--path:" & repoRoot,
            "--nimcache:" & (repoRoot / "build" / "nimcache_alt" / "_slice71_runner"), "-o:" & runner,
            repoRoot / "tools" / "run_tests.nim"], options = {poUsePath, poStdErrToStdOut})
  result.output = pr.outputStream.readAll()
  result.code = pr.waitForExit()
  pr.close()

try:
  let built = buildOnly()
  if built.code != 0: echo built.output
  suite "Slice 71 verified binary reuse and exact kernels":
    test "T71-1: world-step and kernel traces match the baseline":
      let header = readFile(repoRoot / "tests" / "slice71_reference.tsv").splitLines[0]
      check header == "# Slice 71 baseline traces generated at commit bf19a3b2084ab7403fed026632df77ab0e92b5f9"
      var got = serialTraces[float32]()
      got.add serialTraces[float64]()
      compareTraces(got, golden(false))
      var iterated = 0
      for l in got:
        let f = l.split('\t')
        if f[1] == "serial" and f[4] != "0": inc iterated
      check iterated >= 32
      cachedOperators[float32]()
      cachedOperators[float64]()

    test "T71-2: parallel, transactional, snapshot and allocation checks":
      var got = parallelTraces[float32]()
      got.add parallelTraces[float64]()
      compareTraces(got, golden(true))
      worldChecks[float32]()
      worldChecks[float64]()

    test "T71-3: real-engine and independent tests execute on every cached run":
      check built.code == 0
      let p = project("engine")
      copyFile(repoRoot / "config.nims", p.dir / "config.nims")
      copyDir(repoRoot / "src", p.src)
      copyDir(repoRoot / "cg", p.dir / "cg")
      # The repository's src/cg link is copied as a link to the isolated widgets.
      if dirExists(p.src / "cg") or symlinkExists(p.src / "cg"):
        removeFile(p.src / "cg")
      if not dirExists(p.src / "cg"):
        createSymlink(p.dir / "cg", p.src / "cg")
      put(p.tests / "test_a.nim", p.countLog("engine") & """
import nim_physics
var w = initWorld[float64]()
var ec = defaultEulerianConfig[float64](4, 3, 3, 0.25)
var fluid = initEulerianFluid(ec)
for i in 0 ..< fluid.u.len: fluid.u[i] = float64(i mod 5) * 0.1
fluid.resetCellsFromUser()
let h = w.addEulerianFluid(fluid)
w.step(1.0 / 120.0)
var sum = 0.0
for x in w.eulerian(h).p: sum += x
echo "engine=", sum, " iterations=", w.eulerian(h).stats.cgIters
""")
      put(p.tests / "test_b.nim", p.countLog("independent") & "echo \"independent\"\n")
      let first = p.expectRun("engine first", eCompiled, 2)
      check first.code == 0
      check p.calls() == 2
      check p.count() == 2
      check p.summary()["budget_class"].getStr == "C"
      let engineOut = p.runLog()
      check "engine=" in engineOut
      let second = p.expectRun("engine cached", eHit, 2)
      check second.code == 0
      check p.calls() == 2
      check p.count() == 4
      check p.runLog() == engineOut
      check p.summary()["budget_class"].getStr == "W"
      check p.summary()["binary_reused_files"].getInt == 2
      check p.summary()["resumed"].getInt == 0
      let rebuilt = p.expectRun("engine rebuild", eCompiled, 2, ["--rebuild"])
      check rebuilt.code == 0
      check p.calls() == 4
      check p.count() == 6
      check p.runLog() == engineOut
      check p.summary()["budget_class"].getStr == "F"
      check p.summary()["forced_rebuild"].getBool

      # Independent dependency check with --genScript.
      let script = p.control / "script_cache" / "test_a.deps"
      let (so, sc) = execCmdEx(quoteShell(realNim) & " c --hints:off --path:" & quoteShell(p.src) &
        " --path:" & quoteShell(p.dir) & " --nimcache:" & quoteShell(p.control / "script_cache") &
        " --genScript:on " & quoteShell(p.tests / "test_a.nim"), workingDir = p.dir)
      if sc != 0: checkpoint(so)
      check sc == 0
      if sc == 0:
        let meta = parseBinaryMetadata(readFile(p.metaPath()), "test_a")
        var missing = 0
        var checked = 0
        for dep in readFile(script).splitLines:
          if dep.strip.len == 0: continue
          inc checked
          if normalizedPath(absolutePath(dep.strip)) notin meta.dependencies:
            inc missing
            checkpoint("missing dependency: " & dep)
        check checked > 10
        check missing == 0

      let disabled = p.expectRun("engine disabled cache", eCompiled, 2, ["--no-binary-cache"])
      check disabled.code == 0
      check not fileExists(p.metaPath())
      check not fileExists(p.metaPath("test_b"))
      removeDir(p.dir)

    test "T71-4: source, widget, toolchain, configuration and environment invalidation":
      let p = project("invalidation")
      let leaf = p.src / "leaf.nim"
      let direct = p.src / "direct.nim"
      let included = p.src / "included.nim"
      let deep = p.src / "deep.nim"
      let generated = p.src / "generated_leaf.nim"
      let templ = p.src / "templated.nim"
      let widget = p.dir / "cg" / "sample_widget"
      let wsrc = widget / "src" / "widget_code.nim"
      let wmeta = widget / "widget.json"
      let conditional = p.src / "conditional_leaf.nim"
      proc constant(name, value: string): string =
        if value.len >= 0: "const " & name & "* = " & escape(value) & "\n"
        else: ""
      put(leaf, constant("leafValue", "A"))
      put(direct, "import leaf\nexport leaf\nconst directValue* = \"A\"\n")
      put(deep, constant("deepValue", "A"))
      put(included, "include deep\nconst includedValue* = \"A\"\n")
      put(generated, constant("generatedValue", "A"))
      put(templ, "template templateValue*(): string = \"A\"\n")
      put(wsrc, constant("widgetValue", "A"))
      let metadataA = """{"meta":{"version":"1.0.0"}}"""
      put(wmeta, metadataA)
      put(conditional, constant("conditionalValue", "A"))
      let root = p.tests / "test_a.nim"
      let rootText = """
import direct, templated, ../cg/sample_widget/src/widget_code
include ../src/included
import std/[macros, os]
macro generatedImport(): untyped =
  result = quote do:
    import generated_leaf
generatedImport()
when defined(fixtureConditional):
  import conditional_leaf
else:
  const conditionalValue = "-"
const rootValue = "A"
const modeValue = "mode-" & (when defined(fixtureDefine): "1" else: "0")
""" & p.countLog("a") & """
echo rootValue, leafValue, directValue, deepValue, includedValue, generatedValue,
     templateValue(), widgetValue, conditionalValue, modeValue
"""
      put(root, rootText)
      let other = p.tests / "test_b.nim"
      put(other, p.countLog("b") & "echo \"other-A\"\n")
      proc outA(): string = p.runLog().strip

      discard p.expectRun("initial", eCompiled, 4)
      check fileExists(p.metaPath())
      discard p.expectRun("initial repeat", eHit, 4)
      let originalOut = outA()

      proc mutation(label, path, changed: string; jobs = 2) =
        let original = readFile(path)
        let before = outA()
        sameTimeEdit(path, changed)
        discard p.expectRun(label, eCompiled, jobs)
        doAssert p.decision("test_a") != "rdHit"
        doAssert outA() != before
        discard p.expectRun(label & " repeat", eHit, jobs)
        writeFile(path, original)
        discard p.expectRun(label & " restored", eCompiled, jobs)
        doAssert outA() == before

      mutation("root test", root, rootText.replace("const rootValue = \"A\"", "const rootValue = \"B\""))
      mutation("direct import", direct, readFile(direct).replace("\"A\"", "\"B\""))
      mutation("transitive import", leaf, constant("leafValue", "B"), 1)
      mutation("nested include", deep, constant("deepValue", "B"), 8)
      mutation("include", included, readFile(included).replace("\"A\"", "\"B\""))
      mutation("macro-generated import", generated, constant("generatedValue", "B"))
      mutation("expanded template", templ, readFile(templ).replace("\"A\"", "\"B\""), 4)
      mutation("widget source", wsrc, constant("widgetValue", "B"))
      check outA() == originalOut

      for change in 0 .. 1:
        if change == 0:
          writeFile(wmeta, """{"meta":{"version":"1.1.0"}}""")
        else:
          removeFile(wmeta)
        discard p.expectRun("widget metadata", eCompiled)
        check p.decision() != "rdHit"
        discard p.expectRun("widget metadata repeat", eHit)
      writeFile(wmeta, metadataA)
      discard p.expectRun("widget metadata restored", eCompiled)
      discard p.expectRun("widget metadata restored repeat", eHit)

      # Ignored widget bookkeeping and unrelated test edits preserve this binary.
      put(widget / "changelog.json", "[]")
      put(widget / ".validation_stamp.json", "{}")
      writeFile(other, p.countLog("b") & "echo \"other-B\"\n")
      let unrelated = p.expectRun("unrelated test", eCompiled, 4)
      check unrelated.code == 0
      check p.decision("test_a") == "rdHit"
      check p.decision("test_b") != "rdHit"
      check p.summary()["compiled_files"].getInt == 1
      check p.summary()["source_change_class"].getStr == "broad"
      check p.summary()["changed_files"].getInt == 1
      check "other-B" in p.runLog("test_b")
      removeFile(other)

      discard p.expectRun("define", eCompiled, 2, ["--flags:-d:fixtureDefine"])
      check outA().endsWith("1")
      discard p.expectRun("define repeat", eHit, 2, ["--flags:-d:fixtureDefine"])
      discard p.expectRun("conditional dependency", eCompiled, 2, ["--flags:-d:fixtureConditional"])
      check outA().endsWith("Amode-0")
      writeFile(conditional, constant("conditionalValue", "B"))
      discard p.expectRun("conditional dependency edit", eCompiled, 2, ["--flags:-d:fixtureConditional"])
      check outA().endsWith("Bmode-0")
      writeFile(p.dir / "nim.cfg", "--define:fixtureDefine\n")
      discard p.expectRun("configured define", eCompiled)
      check outA().endsWith("1")
      discard p.expectRun("undefine", eCompiled, 2, ["--flags:-u:fixtureDefine"])
      check outA().endsWith("0")
      discard p.expectRun("undefine repeat", eHit, 2, ["--flags:-u:fixtureDefine"])
      removeFile(p.dir / "nim.cfg")
      discard p.expectRun("remove nim.cfg", eCompiled)

      for mode in ["--debug", "--fast"]:
        discard p.expectRun(mode, eCompiled, 2, [mode])
        discard p.expectRun(mode & " repeat", eHit, 2, [mode])
      discard p.expectRun("default after modes", eCompiled)
      discard p.expectRun("default after modes repeat", eHit)

      writeFile(p.control / "version", "fixture compiler version changed\n")
      discard p.expectRun("version change", eCompiled)
      discard p.expectRun("version change repeat", eHit)
      removeFile(p.control / "version")
      discard p.expectRun("version restored", eCompiled)

      let wrapperBytes = readFile(p.wrapper)
      let replacement = p.control / "replacement"
      writeFile(replacement, wrapperBytes & "\n# changed wrapper bytes\n")
      executable(replacement)
      moveFile(replacement, p.wrapper)
      discard p.expectRun("wrapper bytes", eCompiled)
      discard p.expectRun("wrapper bytes repeat", eHit)

      let secondWrapper = p.control / "second_nim"
      writeFile(secondWrapper, wrapperBytes & "\n# second compiler\n")
      executable(secondWrapper)
      let selected = p.control / "selected_nim"
      createSymlink(p.wrapper, selected)
      discard p.expectRun("selected compiler symlink", eHit, 2, [], selected)
      discard p.expectRun("selected compiler repeat", eHit, 2, [], selected)
      removeFile(selected)
      createSymlink(secondWrapper, selected)
      discard p.expectRun("retarget compiler", eCompiled, 2, [], selected)
      discard p.expectRun("retarget compiler repeat", eHit, 2, [], selected)
      discard p.expectRun("original compiler", eCompiled)

      # Per-test, root and ancestor configurations.
      let ancestor = p.dir / "nested"
      discard ancestor
      for cfg in [p.tests / "test_a.nims", p.dir / "config.nims", p.dir / "tests" / "config.nims"]:
        put(cfg, "switch(\"define\", \"fixtureDefine\")\n")
        discard p.expectRun("add " & cfg, eCompiled)
        check outA().endsWith("1")
        discard p.expectRun("add repeat " & cfg, eHit)
        put(cfg, "switch(\"define\", \"fixtureConditional\")\n")
        discard p.expectRun("edit " & cfg, eCompiled)
        check outA().endsWith("Bmode-0")
        discard p.expectRun("edit repeat " & cfg, eHit)
        removeFile(cfg)
        discard p.expectRun("remove " & cfg, eCompiled)
        discard p.expectRun("remove repeat " & cfg, eHit)

      let envName = "NIMTEST_OUTPUT_LVL"
      let hadEnv = existsEnv(envName)
      let oldEnv = getEnv(envName)
      try:
        delEnv(envName)
        discard p.run(2)
        var keys: seq[string]
        let absentKey = parseJson(readFile(p.metaPath()))["binary_key"].getStr
        keys.add absentKey
        putEnv(envName, "")
        discard p.expectRun("empty environment", eCompiled)
        keys.add parseJson(readFile(p.metaPath()))["binary_key"].getStr
        discard p.expectRun("empty environment repeat", eHit)
        putEnv(envName, "fixture-secret-value-71")
        discard p.expectRun("nonempty environment", eCompiled)
        keys.add parseJson(readFile(p.metaPath()))["binary_key"].getStr
        discard p.expectRun("nonempty environment repeat", eHit)
        check keys[0] != keys[1] and keys[1] != keys[2] and keys[0] != keys[2]
        check "fixture-secret-value-71" notin readFile(p.metaPath())
        check "fixture-secret-value-71" notin readFile(p.current / "summary.json")
        check "fixture-secret-value-71" notin readFile(p.current / "binary_cache.tsv")
        delEnv(envName)
        discard p.expectRun("absent environment", eCompiled)
        check parseJson(readFile(p.metaPath()))["binary_key"].getStr == absentKey
      finally:
        if hadEnv: putEnv(envName, oldEnv) else: delEnv(envName)

      # A new module beside the test shadows the module under src.
      let shadow = p.tests / "leaf.nim"
      put(shadow, constant("leafValue", "S"))
      discard p.expectRun("shadow added", eCompiled)
      discard p.expectRun("shadow added repeat", eHit)
      removeFile(shadow)
      discard p.expectRun("shadow removed", eCompiled)
      discard p.expectRun("shadow removed repeat", eHit)

      # Direct import search: root tests directory takes precedence for relative imports.
      let q = simple("links")
      let targetA = q.src / "target_a.nim"
      let targetB = q.src / "target_b.nim"
      put(targetA, constant("fixtureValue", "link-A"))
      put(targetB, constant("fixtureValue", "link-B"))
      let link = q.src / "value.nim"
      removeFile(link)
      createSymlink(targetA, link)
      discard q.expectRun("symlink", eCompiled, 1)
      check "link-A" in q.runLog()
      discard q.expectRun("symlink repeat", eHit, 1)
      removeFile(link)
      createSymlink(targetB, link)
      discard q.expectRun("symlink retarget", eCompiled, 1)
      check "link-B" in q.runLog()
      discard q.expectRun("symlink retarget repeat", eHit, 1)
      removeFile(targetB)
      var executions = q.count()
      discard q.expectRun("broken symlink", eFailed, 1)
      check q.count() == executions
      check not fileExists(q.metaPath())
      put(targetB, constant("fixtureValue", "link-B"))
      discard q.expectRun("symlink repaired", eCompiled, 1)
      put(q.tests / "value.nim", constant("fixtureValue", "shadow-B"))
      discard q.expectRun("direct shadow", eCompiled, 1)
      check "shadow-B" in q.runLog()
      discard q.expectRun("direct shadow repeat", eHit, 1)
      removeFile(q.tests / "value.nim")
      discard q.expectRun("direct shadow removed", eCompiled, 1)
      check "link-B" in q.runLog()
      removeFile(link)
      executions = q.count()
      discard q.expectRun("deleted dependency", eFailed, 1)
      check q.count() == executions
      check not fileExists(q.metaPath())

      # Global fallback and unsupported compile-time inputs.
      let g = project("fallback")
      put(g.src / "data.txt", "data-A")
      put(g.tests / "test_a.nim", g.countLog("a") &
        "const data = staticRead(\"../src/data.txt\")\necho data\n")
      discard g.expectRun("global fallback", eCompiled)
      check fileExists(g.metaPath())
      check parseJson(readFile(g.metaPath()))["mode"].getStr == "global"
      discard g.expectRun("global fallback repeat", eHit)
      sameTimeEdit(g.src / "data.txt", "data-B")
      discard g.expectRun("global fallback edit", eCompiled)
      check "data-B" in g.runLog()
      discard g.expectRun("global fallback edit repeat", eHit)

      let external = tmpRoot / "external.txt"
      put(external, "external")
      let unsupported = [
        "const data = staticRead(" & escape(external) & ")\necho data\n",
        "import std/envvars\nconst data = getEnv(\"NIMTEST_ABORT_ON_ERROR\")\necho \"env:\", data\n",
        "import std/osproc\nconst data = staticExec(\"echo subprocess\")\necho data\n",
        "const data = staticExec(\"echo another subprocess\")\necho data\n"]
      for i, codeText in unsupported:
        if i == 3: break
        put(g.tests / "test_a.nim", g.countLog("a") & codeText)
        discard g.expectRun("unsupported " & $i, eCompiled)
        check not fileExists(g.metaPath())
        discard g.expectRun("unsupported repeat " & $i, eCompiled)
        check not fileExists(g.metaPath())

      let h = simple("flags")
      discard h.expectRun("flags initial", eCompiled)
      for flag in ["--hints:off", "--hint:Processing:on", "--processing:off", "--listFullPaths:off",
                   "--genScript:x", "--gen_deps:on", "--genCDeps:on", "--compileOnly:on", "--run", "-r:off"]:
        let o = h.run(2, ["--flags:" & flag])
        checkpoint(flag & ": " & o.output)
        check o.code == 2
      discard h.expectRun("unsafe custom flag", eCompiled, 2, ["--flags:--path:" & h.src])
      check not fileExists(h.metaPath())
      removeDir(p.dir); removeDir(q.dir); removeDir(g.dir); removeDir(h.dir)

    test "T71-5: corruption, publication, interruption, failures and locks":
      let p = simple("corruption")
      discard p.expectRun("corruption initial", eCompiled)
      let goodBin = readFile(p.binPath())
      let goodMeta = readFile(p.metaPath())
      let goodLog = readFile(p.logPath())

      proc rebuildCase(label: string) =
        discard p.expectRun(label, eCompiled, 4)
        doAssert p.decision() != "rdHit"
        doAssert fileExists(p.metaPath())
        doAssert "value-A" in p.runLog()
        discard p.expectRun(label & " repeat", eHit, 4)

      removeFile(p.binPath())
      rebuildCase("deleted binary")
      writeFile(p.binPath(), "")
      rebuildCase("zero binary")
      writeFile(p.binPath(), readFile(p.binPath())[0 ..< readFile(p.binPath()).len div 2])
      rebuildCase("half binary")
      var flipped = readFile(p.binPath())
      flipped[flipped.len div 2] = char(ord(flipped[flipped.len div 2]) xor 1)
      sameTimeEdit(p.binPath(), flipped)
      rebuildCase("flipped binary")
      setFilePermissions(p.binPath(), {fpUserRead, fpUserWrite})
      rebuildCase("nonexecutable binary")

      removeFile(p.metaPath())
      rebuildCase("deleted metadata")
      writeFile(p.metaPath(), goodMeta[0 ..< goodMeta.len div 2])
      rebuildCase("truncated metadata")
      removeFile(p.logPath())
      rebuildCase("deleted log")
      writeFile(p.logPath(), if goodLog.len > 0: goodLog[0 ..< goodLog.len div 2] else: "changed")
      rebuildCase("truncated log")

      let baseMeta = readFile(p.metaPath()).strip
      writeFile(p.metaPath(), "{\"schema\":\"s71-v1\"," & baseMeta[1 .. ^1])
      rebuildCase("duplicate metadata key")
      for kind in 0 .. 3:
        let j = parseJson(readFile(p.metaPath()))
        case kind
        of 0: j["unknown"] = %true
        of 1: j["binary_size"] = %"wrong"
        of 2: j["schema"] = %"unknown-schema"
        else:
          j.delete("schema")
        if kind == 3:
          writeFile(p.metaPath(), $ %*{"compile_key": j["compile_key"].getStr,
                                       "binary_sha256": j["binary_sha256"].getStr})
        else:
          writeFile(p.metaPath(), $j)
        rebuildCase("invalid metadata " & $kind)
      let legacy = parseJson(readFile(p.metaPath()))
      legacy["schema"] = %"s69-v2"
      writeFile(p.metaPath(), $legacy)
      rebuildCase("legacy metadata")

      # On-disk states left by interrupted publication.
      removeFile(p.metaPath())
      writeFile(p.binPath(), goodBin)
      executable(p.binPath())
      writeFile(p.logPath(), "old compiler log\n")
      rebuildCase("new binary, old log")
      removeFile(p.metaPath())
      writeFile(p.binPath(), goodBin)
      executable(p.binPath())
      writeFile(p.logPath(), goodLog)
      rebuildCase("new binary, new log")
      removeFile(p.metaPath())
      writeFile(p.metaPath() & ".tmp123", goodMeta)
      rebuildCase("metadata temporary file")
      check not fileExists(p.metaPath() & ".tmp123")

      when defined(posix):
        for mode in ["before", "during", "partial", "after"]:
          p.resetControl()
          writeFile(p.control / "mode", mode)
          let executions = p.count()
          let pr = p.startRunner(2, ["--rebuild"])
          let ready = waitFile(p.control / "marker")
          check ready
          check not fileExists(p.metaPath())
          if mode == "partial":
            var foundPartial = false
            for k, f in walkDir(p.build / "tests"):
              if k == pcFile and f.extractFilename.startsWith("test_a") and
                 f != p.binPath() and getFileSize(f) == 7:
                if readFile(f) == "partial": foundPartial = true
            check foundPartial
          let stopped = p.stopRunner(pr)
          check stopped.code == 130
          check p.count() == executions
          check not fileExists(p.metaPath())
          rebuildCase("after interrupted " & mode)

        # Runtime interruption with two shards.
        let r = project("runtime_interrupt")
        put(r.tests / "test_a.nim", r.countLog("a") & """
import std/[unittest, os]
suite "s":
  test "quick":
    check true
  test "waiting":
    if not fileExists("release"):
      writeFile("started", "yes")
      while not fileExists("release"):
        sleep(20)
    check true
""")
        r.savePlan("test_a", ["quick", "waiting"], @[@[0], @[1]])
        let pr = r.startRunner(2)
        let side = r.current / "resume" / "test_a__shard0.json"
        let deadline = epochTime() + 30
        while epochTime() < deadline and not (fileExists(side) and fileExists(r.dir / "started")):
          sleep(20)
        check fileExists(side)
        check fileExists(r.dir / "started")
        check r.stopRunner(pr).code == 130
        let priorCalls = r.calls()
        let priorCount = r.count()
        writeFile(r.dir / "release", "yes")
        let resumed = r.run(2, ["--resume"])
        checkpoint(resumed.output)
        check resumed.code == 0
        check r.calls() == priorCalls
        check r.count() == priorCount + 1
        check r.decision() == "rdHit"

        removeFile(r.dir / "release")
        removeFile(r.dir / "started")
        let pr2 = r.startRunner(2)
        let deadline2 = epochTime() + 30
        while epochTime() < deadline2 and not (fileExists(side) and fileExists(r.dir / "started")):
          sleep(20)
        check fileExists(r.dir / "started")
        check r.stopRunner(pr2).code == 130
        writeFile(r.dir / "release", "yes")
        let freshBefore = r.count()
        discard r.expectRun("fresh after runtime interruption", eHit)
        check r.count() == freshBefore + 2
        check r.summary()["resumed"].getInt == 0
        removeDir(r.dir)

      # Syntax errors never execute a stale binary.
      let source = readFile(p.tests / "test_a.nim")
      writeFile(p.tests / "test_a.nim", source & "this is ((( invalid\n")
      let executions = p.count()
      for _ in 0 .. 1:
        discard p.expectRun("syntax error", eFailed)
        check p.count() == executions
        check not fileExists(p.metaPath())
      writeFile(p.tests / "test_a.nim", source)
      rebuildCase("syntax repaired")

      when defined(posix):
        writeFile(p.control / "mode", "mutate")
        let beforeMutation = p.count()
        discard p.expectRun("source changed during compilation", eFailed, 2, ["--rebuild"])
        check p.count() == beforeMutation
        check not fileExists(p.metaPath())
        p.resetControl()
        writeFile(p.tests / "test_a.nim", source)
        rebuildCase("restore concurrent edit")

        # The owning runner holds an exclusive lock.
        writeFile(p.control / "mode", "before")
        let owner = p.startRunner(2, ["--rebuild"])
        check waitFile(p.control / "marker")
        proc treeState(dir: string): Table[string, string] =
          if dirExists(dir):
            for f in walkDirRec(dir):
              result[f] = sha256Hex(readFile(f))
        let beforeLock = treeState(p.build)
        let callsBefore = p.calls()
        let second = p.run(2, ["--only:test_a"])
        check second.code == 2
        check treeState(p.build) == beforeLock
        check p.calls() == callsBefore

        let independent = simple("independent_lock")
        let ind = independent.run(2)
        check ind.code == 0
        let originalBuild = p.build
        let originalWrapper = p.wrapper
        p.build = p.dir / "other_build"
        let alternate = p.control / "alternate_nim"
        createDir(p.dir / "alternate_control")
        writeFile(alternate, wrapperScript(p.dir / "alternate_control"))
        executable(alternate)
        p.wrapper = alternate
        let concurrent = p.run(2)
        check concurrent.code == 0
        p.wrapper = originalWrapper
        p.build = originalBuild

        let killed = p.stopRunner(owner, posix.SIGKILL)
        check killed.code != 0
        rebuildCase("lock released after owner death")
        removeDir(independent.dir)
      discard goodBin
      removeDir(p.dir)

      # Runtime failures fail both with newly compiled and with cached binaries.
      let f = project("runtime_failures")
      let cases = [
        ("assertfail", "check 1 == 2"),
        ("crash", "quit(7)"),
        ("timeout", "sleep(600000)"),
        ("missing", "check true"),
        ("duplicate", "echo \"  [OK] unexpected duplicate\"")]
      for (name, action) in cases:
        let testName = "test_" & name
        let imports = if name == "timeout": "unittest, os" else: "unittest"
        put(f.tests / (testName & ".nim"), f.countLog(name) &
          "import std/[" & imports & "]\nsuite \"s\":\n  test \"good\": check true\n  test \"bad\":\n    " & action & "\n")
        f.savePlan(testName, ["good", if name == "missing": "absent" else: "bad"], @[@[0], @[1]])
      for attempt in 0 .. 1:
        let before = f.calls()
        # Compilation can take longer under the full parallel suite; the short
        # timeout is intended to exercise runtime timeouts.
        let o = f.run(8, ["--timeout:4", "--compile-timeout:120"])
        checkpoint(o.output)
        check o.code == 1
        if attempt == 0: check f.calls() == before + cases.len
        else: check f.calls() == before
        for (name, _) in cases:
          check fileExists(f.metaPath("test_" & name))
          check ("FAILED test_" & name & " (") in o.output
          if attempt == 1: check f.decision("test_" & name) == "rdHit"
      removeDir(f.dir)

    test "T71-6: modes, shards and budget classification":
      let p = simple("modes")
      put(p.tests / "test_s.nim", p.countLog("s") & """
import std/unittest
suite "s":
  test "one": check true
  test "two": check true
  test "three": check true
""")
      p.savePlan("test_s", ["one", "two", "three"], @[@[0], @[1, 2]])

      proc executions(label: string): int =
        for l in readOr(p.control / "executions").splitLines:
          if l == label: inc result

      discard p.expectRun("sharded first", eCompiled, 4)
      check executions("s") == 2
      check executions("a") == 1
      discard p.expectRun("sharded cached", eHit, 4)
      check executions("s") == 4
      check executions("a") == 2

      p.savePlan("test_s", ["one", "two", "three"], @[@[0, 1], @[2]])
      discard p.expectRun("changed shard plan", eHit, 4)
      check executions("s") == 6

      put(p.tests / "test_new.nim", p.countLog("new") & "echo \"new\"\n")
      discard p.expectRun("new test", eCompiled, 4)
      check p.summary()["compiled_files"].getInt == 3

      let serial = p.expectRun("serial", eHit, 1)
      check "value-A" in serial.output
      check executions("s") == 9

      writeFile(p.tests / "test_new.nim", p.countLog("new") & "echo \"new edited\"\n")
      discard p.expectRun("one of three tests edited", eCompiled, 4)
      check p.summary()["source_change_class"].getStr == "partial"
      check p.summary()["compiled_files"].getInt == 1
      check p.decision("test_a") == "rdHit"

      let beforeA = executions("a")
      let beforeS = executions("s")
      discard p.expectRun("only", eHit, 2, ["--only:test_s"])
      check executions("a") == beforeA
      check executions("s") == beforeS + 2

      discard p.expectRun("unsharded", eHit, 8, ["--no-shards"])
      check executions("s") == beforeS + 3

      removeFile(p.build / "nimcache" / "test_a" / "runner_cache.json")
      discard p.expectRun("missing Nim-cache marker", eCompiled, 4)
      check p.summary()["compiled_files"].getInt == 1
      check p.decision("test_a") != "rdHit"
      check fileExists(p.build / "nimcache" / "test_a" / "runner_cache.json")
      discard p.expectRun("restored Nim-cache marker", eHit, 4)
      check p.summary()["cold_files"].getInt == 0

      discard p.expectRun("debug", eCompiled, 2, ["--debug"])
      discard p.expectRun("debug cached", eHit, 1, ["--debug"])
      check p.summary()["mode"].getStr == "debug"

      discard p.expectRun("fast", eCompiled, 2, ["--fast"])
      discard p.expectRun("fast cached", eHit, 2, ["--fast"])

      discard p.expectRun("custom flags", eCompiled, 2, ["--flags:--mm:orc"])
      discard p.expectRun("custom flags cached", eHit, 2, ["--flags:--mm:orc"])
      discard p.expectRun("different custom flags", eCompiled, 2, ["--flags:--mm:arc"])

      discard p.expectRun("return to default", eCompiled, 8)
      let resumeBefore = p.count()
      let resumeCalls = p.calls()
      let resumed = p.run(8, ["--resume"])
      check resumed.code == 0
      check p.count() == resumeBefore
      check p.calls() == resumeCalls
      check p.summary()["resumed"].getInt == 3

      for pair in [["--resume", "--rebuild"], ["--resume", "--no-binary-cache"],
                   ["--rebuild", "--no-binary-cache"]]:
        let untouched = tmpRoot / ("conflict_" & pair[0][2 .. ^1] & pair[1][2 .. ^1])
        let previous = p.build
        p.build = untouched
        let o = p.run(2, pair)
        check o.code == 2
        check not dirExists(untouched)
        p.build = previous

      # Pure budget and classification checks.
      let base = parseTimeBudget("# schema=1\n@target_s\t600\n@limit_s\t660\n@baseline_wall_s\tnone\n")
      let rules = BudgetRules(fileFactor: 1.5, fileSlackS: 20.0, newFileS: 120.0, suiteFactor: 1.2)
      proc policy(cls: string; wall: float; strict = true): BudgetReport =
        let b = selectSuiteBudget(base, cls, 550.0, 600.0, 1800.0, 2100.0)
        evaluateBudget(b, BudgetRun(wallS: wall, eligible: true, strict: strict,
          coldFiles: (if cls == "C": 2 else: 0), selectedFiles: 2,
          budgetPresent: true, budgetRequired: true, enforceCold: true), rules)
      for (cls, target, limit) in [("W", 550.0, 600.0), ("F", 600.0, 660.0), ("C", 1800.0, 2100.0)]:
        let selected = selectSuiteBudget(base, cls, 550.0, 600.0, 1800.0, 2100.0)
        check selected.targetS == target
        check selected.limitS == limit
        check policy(cls, target - 0.1).warnings.len == (if cls == "C": 1 else: 0)
        if cls != "C":
          check policy(cls, target).status == "pass"
          check policy(cls, target + 0.1).status == "warn"
        check not policy(cls, limit).strictFailed
        check policy(cls, limit + 0.1).strictFailed
        check not policy(cls, limit + 0.1, false).strictFailed
        for bad in [NaN, Inf, -Inf, -1.0]:
          check policy(cls, bad).strictFailed
      check base.targetS == 600 and base.limitS == 660
      check classifyBudgetRun(0, 2, 2) == "W"
      check classifyBudgetRun(0, 2, 1) == "F"
      check classifyBudgetRun(0, 2, 0) == "F"
      check classifyBudgetRun(1, 2, 0) == "C"
      check classifyBudgetRun(2, 2, 2) == "C"
      check classifySourceChange(4, 2, 0) == "unavailable"
      check classifySourceChange(4, 0, 2) == "broad"
      check classifySourceChange(4, 0, 1) == "partial"
      check classifySourceChange(4, 0, 0) == "unchanged"

      for data in ["", "abc", repeat("x", 55), repeat("y", 56), repeat("z", 64), repeat("q", 1000)]:
        var state = initSha256()
        var off = 0
        while off < data.len:
          let n = min(17, data.len - off)
          state.updateSha256(data[off ..< off + n])
          off += n
        check state.finishSha256() == sha256Hex(data)
      check sha256Hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"

      # Fixture budgets: broad and cached runs are enforced.
      let b = project("budgets")
      put(b.src / "shared.nim", "const sharedValue* = 1\n")
      for n in ["test_a", "test_b"]:
        put(b.tests / (n & ".nim"), b.countLog(n) & "import shared\necho sharedValue\n")
      let generous = "# schema=1\n@target_s\t600\n@limit_s\t660\n@baseline_wall_s\tnone\n"
      let tiny = "# schema=1\n@target_s\t0.000001\n@limit_s\t0.000001\n@baseline_wall_s\tnone\n"
      let budgetFile = b.tests / "time_budget.tsv"
      put(budgetFile, generous)
      let history = b.build / "test_runs" / "history.jsonl"
      put(history, """{"wall_s":1.25,"mode":"default","cache_class":"incremental","workers":8,"failures":0}""" & "\n")

      discard b.expectRun("cold budget", eCompiled, 8)
      check b.summary()["budget_class"].getStr == "C"
      let coldRefusal = b.run(8, ["--rebuild", "--update-time-budget"])
      # Reset markers to make the following update a cold one.
      discard coldRefusal
      put(budgetFile, generous)
      for n in ["test_a", "test_b"]:
        removeFile(b.build / "nimcache" / n / "runner_cache.json")
      check b.run(8, ["--rebuild", "--update-time-budget"]).code == 3
      check readFile(budgetFile) == generous

      let cachedRefusal = b.run(8, ["--update-time-budget"])
      check cachedRefusal.code == 3
      check b.summary()["budget_class"].getStr == "W"
      check readFile(budgetFile) == generous

      let updated = b.run(8, ["--rebuild", "--update-time-budget"])
      checkpoint(updated.output)
      check updated.code == 0
      check readFile(budgetFile) != generous
      let recorded = readFile(budgetFile)

      check b.run(8, ["--resume", "--update-time-budget"]).code == 3
      check readFile(budgetFile) == recorded

      put(budgetFile, tiny)
      let cachedStrict = b.run(8, ["--budget:strict"])
      check cachedStrict.code == 3
      check b.summary()["budget_class"].getStr == "W"
      put(b.src / "shared.nim", "const sharedValue* = 2\n")
      let broadStrict = b.run(8, ["--budget:strict"])
      check broadStrict.code == 3
      check b.summary()["budget_class"].getStr == "F"
      check b.summary()["source_change_class"].getStr == "broad"
      check b.summary()["compiled_files"].getInt == 2
      let classHistory = parseJson(readFile(b.current / "budget.json"))["history_by_class"]
      for cls in ["W", "F", "broad", "C"]:
        check classHistory.hasKey(cls)
      check classHistory["F"]["count"].getInt >= 1
      check readFile(history).startsWith("""{"wall_s":1.25""")

      put(budgetFile, generous)
      put(b.tests / "test_a.nim", "echo (((\n")
      let failedUpdate = b.run(8, ["--rebuild", "--update-time-budget"])
      check failedUpdate.code == 1
      check readFile(budgetFile) == generous
      removeDir(p.dir)
      removeDir(b.dir)
finally:
  removeDir(tmpRoot)
