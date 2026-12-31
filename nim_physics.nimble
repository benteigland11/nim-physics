# Package

version       = "0.1.0"
author        = "Ben Teigland (via Grok Bot)"
description   = "Autonomous general-purpose 3D physics engine in Nim"
license       = "MIT"
srcDir        = "src"
installDirs   = @["nim_physics", "cg"]
installFiles  = @["nim_physics.nim"]

# Dependencies

requires "nim >= 2.0.0"

# Tasks

import std/[algorithm, strutils, os]

proc runTestRunner(extra: string) =
  ## Build Slice 59: the suite runs in parallel through tools/run_tests.nim (vault Note 235).
  ## Args after the task name are forwarded, e.g. nimble test --resume, nimble test -j:4.
  ## NIM_PHYSICS_TEST_ARGS / NIM_PHYSICS_TEST_JOBS also work when nimble eats an option.
  mkDir("build/tools")
  exec "nim c -d:release --hints:off --path:. --nimcache:build/nimcache/_runner -o:build/tools/run_tests tools/run_tests.nim"
  var args = extra
  var seen = false
  for p in commandLineParams():
    if seen: args.add " " & quoteShell(p)
    elif p == "test" or p == "test_serial": seen = true
  exec "build/tools/run_tests" & args

task test, "Run every tests/test_*.nim in parallel (bounded workers, verified binary reuse, every test executed); --resume, --rebuild, --no-binary-cache, -j:N, --only:X, --debug, --fast, --flags:X, --no-shards, --no-groups, --budget:warn|strict, --update-time-budget, --update-shards":
  runTestRunner("")

task test_serial, "Run the full suite one file at a time with live output (debugging)":
  runTestRunner(" -j:1")

task examples, "Compile and run all runnable examples/*.nim":
  mkDir("build/examples")
  var files = listFiles("examples")
  files.sort()
  var ran = 0
  for path in files:
    let fileName = path.split({'/', '\\'})[^1]
    if fileName.endsWith(".nim"):
      let binName = "build/examples/" & fileName[0 .. ^5]
      echo "=== Running " & path & " ==="
      exec "nim c -r --hints:off --path:src -o:" & binName & " " & path
      inc ran
  if ran == 0:
    echo "No examples/*.nim files found!"
    quit(1)

task bench, "Run reproducible benchmark suite (-d:release --mm:arc, no nimAllocStats)":
  mkDir("build/benchmarks")
  exec "nim c -r -d:release --mm:arc --hints:off --path:src -o:build/benchmarks/bench_suite benchmarks/bench_suite.nim --validate-hashes"

task bench_validation, "Benchmark Slice 67 numerical validation in f64 and f32 (-d:release --mm:arc)":
  mkDir("build/benchmarks")
  var extra = ""
  var seen = false
  for arg in commandLineParams():
    if seen: extra.add " " & quoteShell(arg)
    elif arg == "bench_validation": seen = true
  for precision in ["f64", "f32"]:
    var defs = ""
    if precision == "f32": defs = " -d:f32"
    let bin = "build/benchmarks/bench_numerical_validation_" & precision
    exec "nim c -d:release --mm:arc --hints:off --path:src --path:." & defs & " -o:" & bin & " benchmarks/bench_numerical_validation.nim"
    exec bin & extra

task bench_allocs, "Run steady-state allocation audit (-d:release -d:nimAllocStats --mm:arc)":
  var forwarded: seq[string]
  var seen = false
  for rawArg in commandLineParams():
    var arg = rawArg
    # Nimble rewrites known --option=value arguments as --option:value.
    for key in ["--scene", "--prec", "--threads", "--warmup", "--frames", "--csv"]:
      if arg.startsWith(key & ":"):
        arg = key & "=" & arg[key.len+1 .. ^1]
        break
    if seen: forwarded.add(arg)
    elif arg == "bench_allocs": seen = true
  let envArgs = getEnv("NIM_PHYSICS_BENCH_ARGS").splitWhitespace()
  if forwarded.len > 0 and envArgs.len > 0:
    echo "ERROR: use either bench_allocs arguments or NIM_PHYSICS_BENCH_ARGS, not both"
    quit(2)
  if envArgs.len > 0: forwarded = envArgs
  var extra = ""
  for arg in forwarded:
    if arg == "--alloc-report-only":
      echo "ERROR: nimble bench_allocs does not accept --alloc-report-only"
      quit(2)
    extra.add " " & quoteShell(arg)
  mkDir("build/benchmarks")
  # NimScript does not provide execCmd; gorgeEx returns the exact child status.
  proc runExact(command, statusFile: string): int =
    let (output, status) = gorgeEx(command)
    echo output
    result = status

  let statusFile = "build/benchmarks/bench_allocs_status"
  let bin = "build/benchmarks/bench_suite_allocs"
  let compileCode = runExact("nim c -d:release -d:nimAllocStats --mm:arc --threads:on --hints:off --path:src -o:" & bin & " benchmarks/bench_suite.nim", statusFile)
  if compileCode != 0:
    quit(compileCode)
  let code = runExact(bin & " --require-zero-alloc --validate-hashes" & extra, statusFile)
  if code == 0:
    discard
  elif code == 1 or code == 2:
    quit(code)
  else:
    quit(2)

task verify_pkg, "Verify clean nimble install (local, git-URL, develop) + external consumer step()":
  proc qs(s: string): string = "'" & s.replace("'", "'\"'\"'") & "'"
  let repoDir = thisDir()
  let (gitBefore, gitBeforeCode) = gorgeEx("git -C " & qs(repoDir) & " status --porcelain")
  if gitBeforeCode != 0:
    echo "verify_pkg: git status failed"
    quit(1)

  let (tmpBaseRaw, mkTmpCode) = gorgeEx("mktemp -d /tmp/nim_physics_verify_pkg.XXXXXX")
  if mkTmpCode != 0:
    echo "verify_pkg: mktemp failed"
    quit(1)
  let tmpBase = tmpBaseRaw.strip()

  let consumerNimble = """
version       = "0.1.0"
author        = "verify_pkg"
description   = "External consumer verification package for nim_physics"
license       = "MIT"
srcDir        = "src"
bin           = @["consumer"]
requires "nim >= 2.0.0"
requires "nim_physics"
"""

  let consumerSrc = """
import nim_physics
import std/math

var w = initWorld[float64]()
let floorH = w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))
let boxHandle = w.createBoxBody(vec3(0.5, 0.5, 0.5), vec3(0.0, 2.0, 0.0), mass = 1.0)

var totalBegins = 0
var totalHits = 0
for _ in 0 ..< 60:
  w.step(1.0 / 60.0)
  totalBegins += w.contactEvents.beginEvents.len
  totalHits += w.contactEvents.hitEvents.len

let pos = w.bodyPos(boxHandle)
let y = pos.y
doAssert y > 0.35 and y < 0.75, "Unexpected resting box y: " & $y
doAssert totalBegins == 1, "Expected 1 Begin contact event, got " & $totalBegins
doAssert totalHits >= 1, "Expected >= 1 Hit contact event, got " & $totalHits
doAssert w.activeContacts.len == 1, "Expected 1 active contact, got " & $w.activeContacts.len

var fNoFloor = defaultQueryFilter()
fNoFloor.ignoreBody = floorH
let aabbHits = w.overlapAabb(aabb(vec3(-1.0, 0.0, -1.0), vec3(1.0, 2.0, 1.0)), fNoFloor)
doAssert aabbHits.len == 1 and aabbHits[0].body == boxHandle, "overlapAabb failed"
let ptHits = w.overlapPoint(pos, fNoFloor)
doAssert ptHits.len == 1 and ptHits[0].body == boxHandle, "overlapPoint failed"
let shHits = w.overlapShape(sphereShape(0.25), transform(identityQuat[float64](), pos), fNoFloor)
doAssert shHits.len == 1 and shHits[0].body == boxHandle, "overlapShape failed"

let m = encodeMorton3D(1'u32, 2'u32, 3'u32)
doAssert m == 53'u32, "Unexpected morton code: " & $m

var h1 = initStateHasher()
h1.update(-0.0'f64)
h1.update(pos)
var h2 = initStateHasher()
h2.update(0.0'f64)
h2.update(pos)
doAssert h1.finish() == h2.finish(), "StateHasher -0.0 normalization failed"

let isl = buildIslands(4, @[(0'i32, 1'i32), (2'i32, 3'i32)])
doAssert isl.islandCount == 2, "Unexpected islandCount: " & $isl.islandCount

let col = colorConstraints(4, @[(0'i32, 1'i32), (1'i32, 2'i32), (2'i32, -1'i32)])
doAssert col.overflowCount == 0, "Unexpected overflowCount: " & $col.overflowCount
doAssert col.colorOf[0] != col.colorOf[1], "Adjacent edges received same color"

# Slice 53: external snapshot / checkpoint round trip
var snapDst: seq[byte] = @[]
doAssert saveWorldBytesInto(w, snapDst) == seOk, "saveWorldBytesInto failed"
let snapSaved = saveWorldBytes(w)
doAssert snapSaved.error == seOk and snapSaved.data == snapDst, "saveWorldBytes failed"
let snapHash = w.worldStateHash()
for _ in 0 ..< 10:
  w.step(1.0 / 60.0)
var snapCp = initWorldCheckpoint[float64]()
doAssert saveCheckpoint(w, snapCp) == seOk, "saveCheckpoint failed"
let snapCpHash = w.worldStateHash()
for _ in 0 ..< 10:
  w.step(1.0 / 60.0)
doAssert restoreCheckpoint(w, snapCp) == seOk, "restoreCheckpoint failed"
doAssert w.worldStateHash() == snapCpHash, "checkpoint rollback hash mismatch"
doAssert restoreWorldBytes(w, snapDst) == seOk, "restoreWorldBytes failed"
doAssert w.worldStateHash() == snapHash, "restoreWorldBytes hash mismatch"
let snapLoaded = loadWorldBytes[float64](snapDst)
doAssert snapLoaded.error == seOk and snapLoaded.world.worldStateHash() == snapHash, "loadWorldBytes failed"
doAssert validateWorldBytes(snapDst) == seOk, "validateWorldBytes failed"
var snapBad = snapDst
snapBad[0] = byte('X')
doAssert restoreWorldBytes(w, snapBad) == seBadMagic, "bad magic not rejected"
doAssert w.worldStateHash() == snapHash, "world mutated on rejected restore"

# Slice 67: public numerical validation API
var numW = initWorld[float64]()
let numH = numW.createSphereBody(0.5, vec3(0.0, 2.0, 0.0), mass = 1.0)
doAssert numW.numericalConfig().policy == npStrict
var caughtNumerical = false
try:
  numW.applyForce(numH, vec3(NaN, 0.0, 0.0))
except NumericalError as e:
  caughtNumerical = e.diagnostic.phase == npApi and e.diagnostic.fault == nfNonFinite
doAssert caughtNumerical, "NumericalError was not raised for a NaN force"
doAssert numW.tryStep(1.0 / 60.0).isOk
doAssert not numW.tryStep(Inf).isOk
# Slice 70: external consumer enables free-surface liquid and steps the world
proc consumerFreeSurface[T: SomeFloat](): float64 =
  var lc = defaultSolverConfig[T]()
  lc.gravity = vec3(T(0), T(0), T(-9.81))
  var lw = initWorld[T](lc)
  let fh = lw.addEulerianFluid(initEulerianFluid(defaultEulerianConfig[T](8, 8, 8, T(0.125))))
  lw.setEulerianFreeSurface(fh, defaultFreeSurfaceConfig[T]())
  lw.fillEulerianLiquid(fh, vec3(T(0), T(0), T(0)), vec3(T(0.5), T(1), T(0.5)))
  for _ in 0 ..< 3:
    lw.step(T(1.0 / 60.0))
  doAssert lw.eulerian(fh).eulerianFreeSurfaceEnabled()
  let volume = float64(lw.eulerian(fh).eulerianLiquidVolume())
  doAssert abs(volume - 0.25) <= (when T is float32: 1e-5 else: 1e-12)
  volume
doAssert consumerFreeSurface[float64]() > 0.0
doAssert consumerFreeSurface[float32]() > 0.0
echo "VERIFY_PKG_CONSUMER_OK y=" & $y & " begins=" & $totalBegins & " hits=" & $totalHits & " morton=" & $m & " hash=" & $h1.finish() & " islands=" & $isl.islandCount & " snapshot_bytes=" & $snapDst.len
"""

  proc runConsumer(modeName, nimbleDir, consumerDir: string) =
    mkDir(consumerDir & "/src")
    writeFile(consumerDir & "/consumer.nimble", consumerNimble)
    writeFile(consumerDir & "/src/consumer.nim", consumerSrc)
    let cmd = "NIMBLE_DIR=" & qs(nimbleDir) & " nimble build -y"
    withDir(consumerDir):
      exec cmd
      let (outStr, rc) = gorgeEx(qs(consumerDir & "/consumer"))
      if rc != 0 or not outStr.contains("VERIFY_PKG_CONSUMER_OK"):
        echo "verify_pkg [" & modeName & "] consumer failed: " & outStr
        quit(1)
      echo "=== [" & modeName & "] " & outStr.strip() & " ==="

  try:
    # Mode (a): Local nimble install -y
    echo "=== verify_pkg (a): Local nimble install -y ==="
    let nimbleA = tmpBase & "/nimble_local"
    let consumerA = tmpBase & "/consumer_local"
    mkDir(nimbleA)
    withDir(repoDir):
      exec "NIMBLE_DIR=" & qs(nimbleA) & " nimble install -y"
    runConsumer("local", nimbleA, consumerA)

    # Mode (b): Git-URL nimble install -y file://<repo>
    echo "=== verify_pkg (b): Git-URL nimble install -y ==="
    let nimbleB = tmpBase & "/nimble_git"
    let consumerB = tmpBase & "/consumer_git"
    mkDir(nimbleB)
    var gitSource = repoDir
    if gitBefore.strip().len > 0:
      echo "=== verify_pkg (b): working tree has uncommitted changes; snapshotting to temp git repo ==="
      let snapDir = tmpBase & "/git_snap"
      mkDir(snapDir)
      exec "cp -a " & qs(repoDir & "/nim_physics.nimble") & " " &
           qs(repoDir & "/config.nims") & " " &
           qs(repoDir & "/src") & " " &
           qs(repoDir & "/cg") & " " & qs(snapDir)
      withDir(snapDir):
        exec "git init -q && git config user.email verify@local && git config user.name verify && git add -A && git commit -q -m snapshot"
      gitSource = snapDir
    withDir(tmpBase):
      exec "NIMBLE_DIR=" & qs(nimbleB) & " nimble install -y " & qs("file://" & gitSource)
    runConsumer("git-url", nimbleB, consumerB)

    # Mode (c): Editable nimble develop -a:<repo> -y
    echo "=== verify_pkg (c): nimble develop -a:<repo> -y ==="
    let nimbleC = tmpBase & "/nimble_dev"
    let consumerC = tmpBase & "/consumer_dev"
    mkDir(nimbleC)
    mkDir(consumerC & "/src")
    writeFile(consumerC & "/consumer.nimble", consumerNimble)
    writeFile(consumerC & "/src/consumer.nim", consumerSrc)
    withDir(consumerC):
      exec "NIMBLE_DIR=" & qs(nimbleC) & " nimble develop -a:" & qs(repoDir) & " -y"
    runConsumer("develop", nimbleC, consumerC)

    let (gitAfter, gitAfterCode) = gorgeEx("git -C " & qs(repoDir) & " status --porcelain")
    if gitAfterCode != 0 or gitAfter != gitBefore:
      echo "verify_pkg: git status changed during packaging verification!"
      echo "Before:\n" & gitBefore
      echo "After:\n" & gitAfter
      quit(1)
    echo "=== verify_pkg: ALL 3 MODES PASSED (git status unchanged) ==="
  finally:
    rmDir(tmpBase)
