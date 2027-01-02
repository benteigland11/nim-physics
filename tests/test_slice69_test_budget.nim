## Build Slice 69: checked optimization, exact sharding, safe resume, time budget
## and exact restitution caching (vault Note 275). All runner fixtures live in a
## unique temporary directory.
import std/[unittest, os, osproc, strutils, tables, json, algorithm, streams, math, times]
import nim_physics
import cg/universal_parallel_test_runner_nim/src/parallel_test_runner_lib
import ./runner_fixture
import cg/universal_hertz_mindlin_contact_nim/src/hertz_mindlin_contact_lib
import tools/compare_test_logs
when defined(posix):
  import std/posix

const repoRoot = currentSourcePath().parentDir.parentDir
const
  newOptimized = [
    "test_slice15_multiphysics_morton",
    "test_slice65_snapshot_wave4",
    "test_slice14_pbf_fluid",
    "test_slice28",
    "test_slice40_cosserat_rods",
    "test_slice62_stream_function_waves",
    "test_slice24",
    "test_slice63_snapshot_wave3",
    "test_slice45_external_validation",
    "test_slice48_aerodynamics",
    "test_slice20",
    "test_slice55_world_substep_unification",
    "test_slice58_marine_propulsion",
    "test_slice59_test_runner",
    "test_slice42_mls_mpm3d",
    "test_slice19_rheology_sawarm_mpxsph",
    "test_slice18_multiphase_cfl_slab",
    "test_simd_and_thin_shell_ccd",
    "test_slice47_shadow_dedup_wave2",
    "test_slice25_aniso_porous_friction_heat",
    "test_slice21",
    "test_slice30",
    "test_parallel_and_bench",
    "test_slice61_snapshot_wave2",
    "test_slice27",
    "test_slice8_parallel_and_stack_epa",
    "test_slice32_soot_rough_radiation"
  ]
  oldOptimized = [
    "test_slice56_mooring_cables",
    "test_slice57_snapshot_subsystems",
    "test_slice66_eulerian_flows",
    "test_slice66_eulerian_grid",
    "test_slice66_eulerian_sweep32",
    "test_slice66_eulerian_sweep64",
    "test_slice67_nonfinite_sweep32",
    "test_slice67_nonfinite_sweep64",
    "test_slice67_nonfinite_validation",
    "test_slice67_nonfinite_validation32",
    "test_slice68_two_way_coupling",
    "test_slice68_two_way_coupling32",
    "test_slice68_two_way_stability",
    "test_slice68_two_way_stability32",
    "test_slice68_two_way_sweep",
    "test_slice68_two_way_sweep32",
    "test_slice68_two_way_world",
    "test_slice68_two_way_world32"
  ]
  debugFiles = [
    "test_collision",
    "test_compound_and_inertia",
    "test_dynamics",
    "test_integrators_and_rotation",
    "test_math_invariants",
    "test_slice10_extended_joints",
    "test_slice12_articulations",
    "test_slice13_rotational_ccd",
    "test_slice16_multiphysics_world",
    "test_slice17_slab_simd_and_6way_coupling",
    "test_slice22",
    "test_slice23",
    "test_slice26",
    "test_slice29",
    "test_slice31_ncg_cavitation",
    "test_slice33_cavitation_erosion_aniso_fresnel",
    "test_slice34_combustion_spectral",
    "test_slice35_fouling_acoustics",
    "test_slice36_broadband_spallation",
    "test_slice37_reverb_flake_transport",
    "test_slice38_vibro_pbe_shields",
    "test_slice39_packaging_and_dedup",
    "test_slice41_public_api_events_overlaps",
    "test_slice43_ccd_and_scaling",
    "test_slice44_electromagnetics3d",
    "test_slice46_brittle_fracture",
    "test_slice49_shadow_dedup_wave3",
    "test_slice50_vehicle_dynamics",
    "test_slice51_shadow_dedup_wave4",
    "test_slice52_orbital_nbody",
    "test_slice53_snapshot_rollback",
    "test_slice54_marine_hydro",
    "test_slice60_steep_waves",
    "test_slice64_granular_dem",
    "test_slice9_terrain_and_narrowphase",
    "test_smoke",
    "test_soft_and_fields"
  ]

let tmpRoot = getTempDir() / ("nphys_s69_" & $getCurrentProcessId() & "_" & ($epochTime()).replace(".", "_"))
let controlDir = tmpRoot / "control"
let runner = tmpRoot / "run_tests".addFileExt(ExeExt)

type
  Project = object
    dir, tests, src, build: string
  Output = object
    output: string
    code: int

proc project(name: string): Project =
  let d = tmpRoot / name
  result = Project(dir: d, tests: d / "tests", src: d / "src", build: d / "build")
  createDir(result.tests)
  createDir(result.src)

proc runProc(exe: string; args: openArray[string]): Output =
  let p = startProcess(exe, workingDir = repoRoot, args = args,
                       options = {poUsePath, poStdErrToStdOut})
  try:
    result.output = p.outputStream.readAll()
    result.code = p.waitForExit()
  finally:
    p.close()

proc run(p: Project; jobs = 4; extra: openArray[string] = []): Output =
  var args = @["-j:" & $jobs, "--tests-dir:" & p.tests, "--build-dir:" & p.build,
               "--src-path:" & p.src]
  args.add extra
  result = runProc(runner, args)

proc current(p: Project): string = p.build / "test_runs" / "current"

proc readOr(path: string): string =
  if fileExists(path): readFile(path) else: ""

proc rows(p: Project; file: string): seq[seq[string]] =
  let lines = readOr(p.current / file).splitLines
  for i in 1 ..< lines.len:
    if lines[i].len > 0: result.add lines[i].split('\t')

proc compiledCount(p: Project; name: string): int =
  for r in rows(p, "phases.tsv"):
    if r[0] == name and r[2] == "compile" and r[9] == "0": inc result

proc executedJobs(p: Project): seq[string] =
  for r in rows(p, "phases.tsv"):
    if r[2] == "run" and r[9] == "0": result.add r[1]
  result.sort()

proc makePlan(p: Project; name: string; tests: openArray[(string, string)];
              partitions: seq[seq[int]]): ShardPlan =
  result.sourceSha256 = sha256Hex(readFile(p.tests / (name & ".nim")))
  for (s, t) in tests:
    result.inventory.add TestEntry(suite: s, test: t, seconds: 1.0)
  result.shards = partitions

proc savePlans(p: Project; plans: openArray[(string, ShardPlan)]) =
  var m: ShardManifest
  for (n, plan) in plans: m.files[n] = plan
  writeFile(p.tests / "shards.json", encodeShardManifest(m))

proc actualTests(p: Project; name: string): seq[string] =
  for b in parseTestLog(readOr(p.current / (name & ".run.log"))).blocks:
    result.add b.suite & "::" & b.test & "=" & b.status

proc checkPhases(p: Project) =
  for r in decodeResults(readOr(p.current / "results.tsv")):
    var c, x = 0.0
    for ph in rows(p, "phases.tsv"):
      if ph[0] == r.name:
        if ph[2] == "compile": c += parseFloat(ph[4])
        elif ph[2] == "run": x += parseFloat(ph[4])
    checkpoint(r.name & " total=" & $r.seconds & " compile=" & $c & " run=" & $x)
    check abs(r.seconds - c - x) <= 0.2

let simpleSrc = """
import std/unittest
suite "alpha":
  test "one":
    echo "output one"
    check true
  test "same":
    echo "output two"
    check true
suite "beta":
  test "same":
    echo "output three"
    check true
"""
let simpleTests = @[("alpha", "one"), ("alpha", "same"), ("beta", "same")]
let plainSrc = "echo \"plain program passed\"\n"

proc simpleProject(name: string): Project =
  result = project(name)
  writeFile(result.tests / "test_shard.nim", simpleSrc)
  writeFile(result.tests / "test_plain.nim", plainSrc)
  writeFile(result.tests / "expected_ok.tsv", "test_shard\t3\ntest_plain\t0\n")
  savePlans(result, [("test_shard", makePlan(result, "test_shard", simpleTests,
                                            @[@[0, 2], @[1]]))])

createDir(tmpRoot)
createDir(controlDir)
let buildRunner = acquireTestRunner(repoRoot, tmpRoot)
delEnv("NIM_PHYSICS_SHARED_RUNNER_DIR")
if buildRunner.code != 0: echo buildRunner.output

proc forbiddenConfig(text: string): seq[string] =
  for raw in text.splitLines:
    let line = raw.split('#')[0].strip
    if line.len == 0: continue
    let low = line.toLowerAscii.replace(" ", "").replace("\"", "").replace("'", "")
      .replace("_", "")
    for bad in ["-d:release", "-d:danger", "define,release", "define,danger",
                "--define:release", "--define:danger", "-ffast-math", "--opt:size",
                "opt,size", "-o1"]:
      if bad in low: result.add line
    for opt in ["checks", "assertions", "boundchecks", "overflowchecks", "rangechecks",
                "fieldchecks", "objectchecks", "stacktrace", "linetrace", "linetrack",
                "floatchecks", "nanchecks", "infchecks"]:
      # Match whole option names, so "checks" does not match "boundchecks".
      var i = low.find(opt)
      while i >= 0:
        let beforeOk = i == 0 or low[i - 1] notin {'a'..'z'}
        let after = i + opt.len
        if beforeOk and after < low.len and low[after] in {':', '=', ','}:
          let setting = low[after + 1 .. ^1]
          if setting.startsWith("off"):
            result.add line
          elif opt == "checks" and setting.startsWith("on"):
            result.add line
        i = low.find(opt, i + 1)

proc restoreRunOnly(p: Project; expected: seq[string]) =
  let o = run(p, 4, ["--resume"])
  checkpoint("restore partial\n" & o.output)
  check o.code == 0
  check executedJobs(p) == expected

suite "Slice 69 test-suite wall-time budget":
  test "T69-0: repository configuration":
    check buildRunner.code == 0
    check newOptimized.len == 27
    check oldOptimized.len == 18
    check debugFiles.len == 37
    for n in newOptimized:
      let path = repoRoot / "tests" / (n & ".nims")
      checkpoint(path)
      require fileExists(path)
      let c = readFile(path)
      check "switch(\"opt\", \"speed\")" in c
      check "nimAllocStats" notin c
    var alloc = 0
    for n in oldOptimized:
      let path = repoRoot / "tests" / (n & ".nims")
      checkpoint(path)
      require fileExists(path)
      let c = readFile(path)
      check "switch(\"opt\", \"speed\")" in c
      if "switch(\"define\", \"nimAllocStats\")" in c:
        inc alloc
        check n notin ["test_slice56_mooring_cables", "test_slice57_snapshot_subsystems"]
    check alloc == 16
    const slice70Optimized = ["test_slice70_free_surface", "test_slice70_free_surface32",
                              "test_slice70_free_surface_world", "test_slice70_free_surface_sweep"]
    check slice70Optimized.len == 4
    var slice70Alloc = 0
    for n in slice70Optimized:
      let path = repoRoot / "tests" / (n & ".nims")
      checkpoint(path)
      require fileExists(path)
      let c = readFile(path)
      check "switch(\"opt\", \"speed\")" in c
      if "switch(\"define\", \"nimAllocStats\")" in c:
        inc slice70Alloc
        check n == "test_slice70_free_surface_world"
    check slice70Alloc == 1
    check alloc + slice70Alloc == 17
    for n in @debugFiles & @["test_slice69_test_budget"]:
      checkpoint(n)
      check "speed" notin readOr(repoRoot / "tests" / (n & ".nims"))
    var configs: seq[string]
    for path in walkFiles(repoRoot / "tests" / "test_*.nims"):
      configs.add extractFilename(path)
      checkpoint(path)
      check forbiddenConfig(readFile(path)).len == 0
    configs.sort()
    let rootConfig = readFile(repoRoot / "config.nims")
    check forbiddenConfig(rootConfig).len == 0
    check "-ffp-contract=off" in rootConfig
    if findExe("git").len > 0 and (fileExists(repoRoot / ".git") or dirExists(repoRoot / ".git")):
      let g = runProc("git", ["-C", repoRoot, "ls-files", "--", "tests"])
      check g.code == 0
      var tracked: seq[string]
      for line in g.output.splitLines:
        if line.startsWith("tests/test_") and line.endsWith(".nims"):
          tracked.add extractFilename(line)
      tracked.sort()
      check configs == tracked
      check tracked.len == 120  # DF-1 adds three flight test configs. Slice 89 adds two flex-coupling test configs. Slice 88 adds seven flexible-beam test configs. Slice 87 adds three allocation-instrumented test configs. Slice 86 adds four hydraulic test configs. Slice 72 adds three .nims configs; Slice 73 adds four; Slice 74 adds eight; Slice 75 adds eight; Slice 76 adds nine; Slice 78 adds one; Slice 79 adds one; Slice 80 adds twelve; Slice 81 adds two; Slice 82 adds one; Slice 83 adds one

  test "T69-1: manifest inventory":
    let m = parseShardManifest(readFile(repoRoot / "tests" / "shards.json"))
    let expected = [
      ("test_slice57_snapshot_subsystems", 4, 14),
      ("test_slice65_snapshot_wave4", 2, 20),
      ("test_slice15_multiphysics_morton", 2, 11),
      ("test_slice14_pbf_fluid", 2, 10),
      ("test_slice28", 2, 20),
      ("test_slice70_free_surface", 2, 7),
      ("test_slice70_free_surface32", 2, 7),
      ("test_slice84_tracked", 3, 18)]  # Slice 85 shards the tracked-vehicle suite (Note 341)
    check m.files.len == expected.len
    var total = 0
    for (n, shardCount, testCount) in expected:
      checkpoint(n)
      require n in m.files
      let plan = m.files[n]
      check plan.shards.len == shardCount
      check plan.inventory.len == testCount
      check plan.sourceSha256 == sha256Hex(readFile(repoRoot / "tests" / (n & ".nim")))
      var union: seq[int]
      var weights: seq[float]
      for sh in plan.shards: union.add sh
      union.sort()
      var all: seq[int]
      for i in 0 ..< plan.inventory.len:
        all.add i
        weights.add plan.inventory[i].seconds
      check union == all
      check lptPartition(weights, shardCount) == plan.shards
      total += plan.inventory.len
    check total == 107  # 89 + 18 (test_slice84_tracked)
    let weights = @[2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0]
    check lptPartition(weights, 3) == @[@[0, 3, 6], @[1, 4], @[2, 5]]
    for _ in 0 ..< 5:
      check lptPartition(weights, 3) == lptPartition(weights, 3)
    check sha256Hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    check sha256Hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"

  test "T69-2: invalid manifests":
    let p = simpleProject("invalid")
    let original = readFile(p.tests / "shards.json")
    template rejects(label: string; body: untyped) =
      block:
        var n {.inject.} = parseJson(original)
        block:
          body
        var rejected = false
        try: discard parseShardManifest($n)
        except ValueError: rejected = true
        checkpoint(label)
        if label != "missing file":
          check rejected
        writeFile(p.tests / "shards.json", $n)
        let o = run(p, 2)
        checkpoint(o.output)
        check o.code == 2
        check readOr(p.current / "phases.tsv").splitLines.len <= 1
    rejects("empty shard"):
      n["files"]["test_shard"]["shards"] = %*[[0, 1, 2], []]
    rejects("missing assignment"):
      n["files"]["test_shard"]["shards"] = %*[[0], [1]]
    rejects("duplicate assignment"):
      n["files"]["test_shard"]["shards"] = %*[[0, 1], [1, 2]]
    rejects("out-of-range index"):
      n["files"]["test_shard"]["shards"] = %*[[0, 1], [2, 3]]
    rejects("duplicate inventory"):
      let inventory = n["files"]["test_shard"]["inventory"].getElems()
      n["files"]["test_shard"]["inventory"] = %[inventory[0], inventory[0], inventory[2]]
    rejects("unknown schema"):
      n["schema"] = %2
    rejects("unknown field"):
      n["unexpected"] = %true
    rejects("non-basename"):
      let entry = n["files"]["test_shard"]
      n["files"].delete("test_shard")
      n["files"]["../test_shard"] = entry
    rejects("missing file"):
      let entry = n["files"]["test_shard"]
      n["files"]["test_absent"] = entry

    var ambiguous = makePlan(p, "test_shard", [("P", "a*"), ("P", "ab")], @[@[0], @[1]])
    var rejected = false
    try: discard parseShardManifest($(%*{"schema": 1, "files": {"test_shard": shardPlanJson(ambiguous)}}))
    except ValueError: rejected = true
    check rejected
    savePlans(p, [("test_shard", ambiguous)])
    let bad = run(p, 2)
    check bad.code == 2
    var emptyPlan = ambiguous
    emptyPlan.shards[0] = @[]
    rejected = false
    try: discard shardSelectors(emptyPlan, 0)
    except ValueError: rejected = true
    check rejected

    writeFile(p.tests / "test_shard.nim", """
import std/unittest
suite "float64":
  test "same": check true
suite "float32":
  test "same": check true
""")
    removeFile(p.tests / "test_plain.nim")
    writeFile(p.tests / "expected_ok.tsv", "test_shard\t2\n")
    savePlans(p, [("test_shard", makePlan(p, "test_shard",
      [("float64", "same"), ("float32", "same")], @[@[0], @[1]]))])
    let good = run(p, 2)
    checkpoint(good.output)
    check good.code == 0
    check actualTests(p, "test_shard") == @["float64::same=OK", "float32::same=OK"]

    # Maintenance updates retain assignments and incorporate a newly added test.
    let old = parseShardManifest(readFile(p.tests / "shards.json")).files["test_shard"]
    writeFile(p.tests / "test_shard.nim", readFile(p.tests / "test_shard.nim") &
      "suite \"float32 extra\":\n  test \"added\": check true\n")
    let updated = run(p, 2, ["--update-shards"])
    checkpoint(updated.output)
    check updated.code == 0
    let nowPlan = parseShardManifest(readFile(p.tests / "shards.json")).files["test_shard"]
    check nowPlan.inventory.len == 3
    check nowPlan.shards.len == old.shards.len
    check 0 in nowPlan.shards[0]
    check 1 in nowPlan.shards[1]
    check 2 in nowPlan.shards[0]
    check nowPlan.inventory[2].seconds == 0
    check nowPlan.sourceSha256 == sha256Hex(readFile(p.tests / "test_shard.nim"))

  test "T69-3: end-to-end sharding across workers":
    let p = simpleProject("workers")
    for j in [1, 2, 4, 8]:
      let o = run(p, j)
      checkpoint("j=" & $j & "\n" & o.output)
      check o.code == 0
      check actualTests(p, "test_shard") == @["alpha::one=OK", "alpha::same=OK", "beta::same=OK"]
      let results = decodeResults(readFile(p.current / "results.tsv"))
      check results.len == 2
      var oks = 0
      for r in results: oks += r.okCount
      check oks == 3
      check compiledCount(p, "test_shard") == 1
      check compiledCount(p, "test_plain") == 1
      checkPhases(p)
      if j == 1:
        check not fileExists(p.current / "test_shard__shard0.log")
        check not fileExists(p.current / "test_shard__shard1.log")
        check "[OK] one" in o.output
        check "plain program passed" in o.output
        check o.output.find("PASS test_plain") < o.output.find("PASS test_shard")
      else:
        check fileExists(p.current / "test_shard__shard0.log")
        check fileExists(p.current / "test_shard__shard1.log")
    let only = run(p, 4, ["--only:test_shard"])
    checkpoint(only.output)
    check only.code == 0
    check executedJobs(p) == @["test_shard__shard0", "test_shard__shard1"]
    check compiledCount(p, "test_shard") == 1
    let unsharded = run(p, 4, ["--no-shards"])
    check unsharded.code == 0
    check executedJobs(p) == @["test_plain", "test_shard"]
    let meta = parseJson(readFile(p.build / "tests" / "test_shard.build.json"))
    check meta["binary_sha256"].getStr == sha256Hex(readFile(p.build / "tests" / "test_shard".addFileExt(ExeExt)))

  test "T69-4: injected failures":
    let p = project("failures")
    let cases = [
      ("test_assertfail", "check 1 == 2"),
      ("test_crash", "quit(7)"),
      ("test_duplicate", "echo \"  [OK] unexpected duplicate\""),
      ("test_missingtest", "check true")]
    var plans: seq[(string, ShardPlan)]
    var baseline = ""
    for (n, action) in cases:
      let src = "import std/unittest\nsuite \"s\":\n  test \"good\": check true\n  test \"bad\":\n    " &
        action & "\n"
      writeFile(p.tests / (n & ".nim"), src)
      let second = if n == "test_missingtest": "never emitted" else: "bad"
      plans.add (n, makePlan(p, n, [("s", "good"), ("s", second)], @[@[0], @[1]]))
      baseline.add n & "\t2\n"
    writeFile(p.tests / "test_compilefail.nim", "this is not valid nim\n")
    baseline.add "test_compilefail\t0\n"
    writeFile(p.tests / "test_compilefail.nims", "# fixture\n")
    plans.add ("test_compilefail", makePlan(p, "test_compilefail",
      [("s", "good"), ("s", "bad")], @[@[0], @[1]]))
    writeFile(p.tests / "expected_ok.tsv", baseline)

    # Each failure is a separate runner invocation, sharing one compiled fixture project.
    savePlans(p, plans)
    var expectedNames: seq[string]
    for (n, _) in cases: expectedNames.add n
    expectedNames.add "test_compilefail"
    for n in expectedNames:
      let o = run(p, 4, ["--only:" & n])
      checkpoint(n & "\n" & o.output)
      check o.code == 1
      check ("FAILED " & n & " (") in o.output
    for r in rows(p, "phases.tsv"):
      if r[0] == "test_compilefail":
        check r[2] != "run"

    let good = simpleProject("aggregate")
    let o = run(good, 2)
    check o.code == 0
    let plan = parseShardManifest(readFile(good.tests / "shards.json")).files["test_shard"]
    var sr: seq[ShardResult]
    for k in 0 ..< 2:
      sr.add ShardResult(index: k, exitCode: 0,
        log: readFile(good.current / ("test_shard__shard" & $k & ".log")))
    check aggregateShards(plan, sr).passed
    check not aggregateShards(plan, sr[0 .. 0]).passed
    check not aggregateShards(plan, sr & @[sr[1]]).passed

    let manifestBefore = readFile(good.tests / "shards.json")
    writeFile(good.tests / "test_shard.nim", simpleSrc & "suite \"beta again\":\n  test \"new test\": check true\n")
    let stale = run(good, 4)
    checkpoint(stale.output)
    check stale.code == 0
    check "WARN test_shard: stale shard manifest; running unsharded" in stale.output
    check "only in new output: beta again::new test" in stale.output
    check executedJobs(good) == @["test_plain", "test_shard"]
    check actualTests(good, "test_shard") == @[
      "alpha::one=OK", "alpha::same=OK", "beta::same=OK", "beta again::new test=OK"]
    check readFile(good.tests / "shards.json") == manifestBefore

  test "T69-5: resume invalidation":
    let p = simpleProject("resume")
    writeFile(p.src / "shared_value.nim", "const fixtureNumericValue* = 1\n")
    writeFile(p.tests / "test_plain.nim", "import shared_value\necho \"plain \", fixtureNumericValue\n")
    let first = run(p, 4)
    checkpoint(first.output)
    check first.code == 0
    let allJobs = @["test_plain", "test_shard__shard0", "test_shard__shard1"]
    let again = run(p, 4, ["--resume"])
    checkpoint(again.output)
    check again.code == 0
    check "(2 reused by --resume), 0 to run" in again.output
    check executedJobs(p).len == 0

    let wrapper = controlDir / "nim_wrapper"
    let versionControl = controlDir / "nim_version"
    when defined(posix):
      writeFile(versionControl, "one")
      writeFile(wrapper, "#!/bin/sh\nif [ \"$1\" = \"--version\" ]; then\n" &
        "  nim --version || exit $?\n  cat " & quoteShell(versionControl) &
        "\n  exit 0\nfi\nexec nim \"$@\"\n")
      writeFile(wrapper, readFile(wrapper))
      setFilePermissions(wrapper, {fpUserRead, fpUserWrite, fpUserExec,
                                   fpGroupRead, fpGroupExec, fpOthersRead, fpOthersExec})

    proc restoreRun() =
      let o = run(p, 4, ["--resume"])
      checkpoint("restore\n" & o.output)
      check o.code == 0
      check executedJobs(p) == allJobs

    proc changed(label: string; args: openArray[string]; expected: seq[string]) =
      let o = run(p, 4, @["--resume"] & @args)
      checkpoint(label & "\n" & o.output)
      check o.code == 0
      check executedJobs(p) == expected

    let cfg = p.tests / "test_shard.nims"
    writeFile(cfg, "# changed configuration\nswitch(\"define\", \"fixtureChange\")\n")
    changed("per-test configuration", [], @["test_shard__shard0", "test_shard__shard1"])
    removeFile(cfg)
    restoreRunOnly(p, @["test_shard__shard0", "test_shard__shard1"])

    writeFile(p.src / "shared_value.nim", "const fixtureNumericValue* = 2\n")
    check getFileSize(p.src / "shared_value.nim") == "const fixtureNumericValue* = 1\n".len
    changed("shared source", [], allJobs)
    writeFile(p.src / "shared_value.nim", "const fixtureNumericValue* = 1\n")
    restoreRun()

    for args in [@["--debug"], @["--fast"], @["--flags:--opt:none"]]:
      changed(args.join(" "), args, allJobs)
      restoreRun()

    let manifestBefore = readFile(p.tests / "shards.json")
    savePlans(p, [("test_shard", makePlan(p, "test_shard", simpleTests, @[@[0], @[1, 2]]))])
    changed("partition", [], @["test_shard__shard0", "test_shard__shard1"])
    writeFile(p.tests / "shards.json", manifestBefore)
    restoreRunOnly(p, @["test_shard__shard0", "test_shard__shard1"])

    let localCfg = p.tests / "config.nims"
    writeFile(localCfg, "switch(\"define\", \"fixtureLocalConfig\")\n")
    changed("tests configuration", [], allJobs)
    removeFile(localCfg)
    restoreRun()

    when defined(posix):
      changed("wrapper initial", ["--nim:" & wrapper], allJobs)
      let same = run(p, 4, ["--resume", "--nim:" & wrapper])
      check same.code == 0
      check executedJobs(p).len == 0
      let wrapperBefore = readFile(wrapper)
      writeFile(versionControl, "two")
      changed("compiler version", ["--nim:" & wrapper], allJobs)
      check readFile(wrapper) == wrapperBefore
      restoreRun()

    removeFile(p.current / "jobs" / "test_shard__shard1.log")
    changed("deleted shard log", [], @["test_shard__shard1"])
    writeFile(p.current / "resume" / "test_plain.json", "{\"schema\":")
    changed("truncated sidecar", [], @["test_plain"])

    for f in walkFiles(p.current / "resume" / "*.json"):
      removeFile(f)
    writeFile(p.current / "runkey.txt", "A45B2C9E2431\n")
    changed("legacy resume key", [], allJobs)

    for flag in ["--flags:-o:other", "--flags:--out:other", "--flags:--nimcache:other",
                 "--flags:--compileOnly"]:
      let o = run(p, 2, [flag])
      checkpoint(o.output)
      check o.code == 2
    check run(p, 2, ["--debug", "--fast"]).code == 2
    check run(p, 2, ["--budget:unknown"]).code == 2
    check run(p, 2, ["--update-shards", "--resume"]).code == 2

  test "T69-6: interrupted run":
    when defined(posix):
      let p = project("interrupt")
      let started = controlDir / "interrupt_started"
      let release = controlDir / "interrupt_release"
      writeFile(p.tests / "test_interrupt.nim", """
import std/[unittest, os]
suite "interrupt":
  test "quick":
    echo "quick completed"
    check true
  test "waiting":
    writeFile(START_VALUE, $getCurrentProcessId())
    while not fileExists(RELEASE_VALUE):
      sleep(20)
    echo "waiting completed"
    check true
""".replace("START_VALUE", escape(started)).replace("RELEASE_VALUE", escape(release)))
      writeFile(p.tests / "expected_ok.tsv", "test_interrupt\t2\n")
      savePlans(p, [("test_interrupt", makePlan(p, "test_interrupt",
        [("interrupt", "quick"), ("interrupt", "waiting")], @[@[0], @[1]]))])
      let proc0 = startProcess(runner, workingDir = repoRoot,
        args = ["-j:2", "--tests-dir:" & p.tests, "--build-dir:" & p.build, "--src-path:" & p.src],
        options = {poStdErrToStdOut})
      let side = p.current / "resume" / "test_interrupt__shard0.json"
      let deadline = epochTime() + 30.0
      while epochTime() < deadline:
        if fileExists(side) and readOr(started).len > 0: break
        sleep(50)
      let ready = fileExists(side) and readOr(started).len > 0
      check ready
      let savedLog = readOr(p.current / "jobs" / "test_interrupt__shard0.log")
      let savedSide = readOr(side)
      discard posix.kill(Pid(proc0.processID), SIGINT)
      let ec = proc0.waitForExit()
      let outText = proc0.outputStream.readAll()
      proc0.close()
      checkpoint(outText)
      check ec == 130
      if ready:
        let pid = Pid(parseInt(readFile(started).strip))
        var alive = posix.kill(pid, 0) == 0
        for _ in 0 ..< 40:
          if not alive: break
          sleep(25)
          alive = posix.kill(pid, 0) == 0
        check not alive
      writeFile(release, "continue")
      let resumed = run(p, 2, ["--resume"])
      checkpoint(resumed.output)
      check resumed.code == 0
      check executedJobs(p) == @["test_interrupt__shard1"]
      check compiledCount(p, "test_interrupt") == 0
      check readOr(p.current / "jobs" / "test_interrupt__shard0.log") == savedLog
      check readOr(side) == savedSide
      check actualTests(p, "test_interrupt") == @["interrupt::quick=OK", "interrupt::waiting=OK"]

  test "T69-7: checks remain enabled":
    let p = project("runtime")
    let failing = [
      ("test_bounds", "import std/os\nvar a = @[1, 2]\nvar i = paramCount() + 3\necho a[i]\n"),
      ("test_overflow", "import std/os\nvar a = high(int) - paramCount()\ninc a\necho a\n"),
      ("test_check", "import std/unittest\nsuite \"s\":\n  test \"bad\":\n    check 1 + 1 == 3\n"),
      ("test_assert", "import std/os\nassert paramCount() == 99\n"),
      ("test_doassert", "import std/os\ndoAssert paramCount() == 99\n")]
    for (n, body) in failing:
      writeFile(p.tests / (n & ".nim"), body)
      writeFile(p.tests / (n & ".nims"), "switch(\"opt\", \"speed\")\n")
    let passing = """
import std/os
var zero = paramCount().float
let nanValue = zero / zero
let infValue = 1.0 / zero
echo "release=", defined(release), " danger=", defined(danger)
echo "nan=", nanValue != nanValue, " inf=", infValue > 1.0e308
echo "stack=", compileOption("stacktrace"), " lines=", compileOption("lineTrace")
"""
    writeFile(p.tests / "test_floating.nim", passing)
    writeFile(p.tests / "test_floating.nims", "switch(\"opt\", \"speed\")\n")
    let o = run(p, 6)
    checkpoint(o.output)
    check o.code == 1
    let results = decodeResults(readFile(p.current / "results.tsv"))
    check results.len == 6
    for r in results:
      checkpoint(r.name)
      check compiledCount(p, r.name) == 1
      if r.name == "test_floating":
        check r.exitCode == 0
      else:
        check r.exitCode != 0
        var ran = false
        for ph in rows(p, "phases.tsv"):
          if ph[0] == r.name and ph[2] == "run": ran = true
          if ph[0] == r.name and ph[2] == "compile": check ph[5] == "0"
        check ran
    let floating = readOr(p.current / "test_floating.run.log")
    check "release=false danger=false" in floating
    check "nan=true inf=true" in floating
    check "stack=true lines=true" in floating
    let dbg = run(p, 2, ["--only:test_floating", "--debug"])
    checkpoint(dbg.output)
    check dbg.code == 0
    var found = false
    for ph in rows(p, "phases.tsv"):
      if ph[0] == "test_floating" and ph[2] == "compile":
        check "--opt:none" in ph[7]
        found = true
    check found
    check dirExists(p.build / "nimcache_alt" / "test_floating")

  test "T69-8: budget and normalization":
    let text = "# schema=1\n@target_s\t600\n@limit_s\t660\n@baseline_wall_s\tnone\ntest_a\t100\ntest_b\t4\n"
    let b = parseTimeBudget(text)
    let rules = BudgetRules(fileFactor: 1.5, fileSlackS: 20, newFileS: 120, suiteFactor: 1.2)
    proc evaluate(files: openArray[(string, float)]; wall = 100.0; strict = false;
                  eligible = true; cold = 0; budget = TimeBudget(); useCustom = false): BudgetReport =
      var t = initTable[string, float]()
      for (n, v) in files: t[n] = v
      evaluateBudget((if useCustom: budget else: b),
        BudgetRun(wallS: wall, files: t, eligible: eligible, strict: strict,
                  coldFiles: cold, selectedFiles: 2, budgetPresent: true, budgetRequired: true),
        rules)

    check evaluate([("test_a", 150.0)]).warnings.len == 0
    check evaluate([("test_a", 150.1)]).warnings.len == 1
    check evaluate([("test_b", 24.0)]).warnings.len == 0
    check evaluate([("test_b", 24.1)]).warnings.len == 1
    check evaluate([("test_new", 120.0)]).warnings.len == 0
    check evaluate([("test_new", 120.1)]).warnings.len == 1
    check evaluate([], 600.0).warnings.len == 0
    check evaluate([], 600.1).warnings.len == 1
    check not evaluate([], 600.1, strict = true).strictFailed
    check not evaluate([], 660.0, strict = true).strictFailed
    check evaluate([], 660.1, strict = true).strictFailed
    check not evaluate([], 660.1, strict = false).strictFailed
    var relative = b
    relative.hasBaseline = true
    relative.baselineWallS = 400
    check evaluate([], 480.0, budget = relative, useCustom = true).warnings.len == 0
    check evaluate([], 481.0, budget = relative, useCustom = true).warnings.len == 1
    let exempt = evaluate([], 700.0, strict = true, eligible = false)
    check exempt.status == "exempt"
    check not exempt.strictFailed
    let cold = evaluate([], 700.0, strict = true, cold = 1)
    check cold.cold
    check not cold.strictFailed
    check not evaluate([], 700.0, strict = true, cold = 0).cold
    check evaluate([], 700.0, strict = true, cold = 0).strictFailed

    for bad in [
      text.replace("test_a\t100", "test_a\t-1"),
      text.replace("test_a\t100", "test_a\t0"),
      text.replace("test_a\t100", "test_a\tNaN"),
      text.replace("test_a\t100", "test_a\tinf"),
      text.replace("test_a\t100", "test_a\tInfinity"),
      text & "test_a\t101\n",
      text & "test_c 3\n",
      text.replace("@limit_s\t660", "@limit_s\t500"),
      text.replace("# schema=1", "# schema=2")]:
      var rejected = false
      try: discard parseTimeBudget(bad)
      except ValueError: rejected = true
      checkpoint(bad)
      check rejected

    let samples = [
      ("test_slice57_snapshot_subsystems",
       "  [S57-A float64] cases=22, all immediate+60-step hashes equal: true, elapsed 72.62 s",
       "  [S57-A float64] cases=22, all immediate+60-step hashes equal: true, elapsed <TIME> s"),
      ("test_slice65_snapshot_wave4",
       "  [S65-7 f32] grains=0 bytes=3783 mismatches=0 (0.1 s) -> PASS",
       "  [S65-7 f32] grains=0 bytes=3783 mismatches=0 (<TIME> s) -> PASS"),
      ("test_slice65_snapshot_wave4",
       "  [S65-7 f64] sweep wall time 12.5 s",
       "  [S65-7 f64] sweep wall time <TIME> s"),
      ("test_slice43_ccd_and_scaling",
       "  [SCALE-2] box_pile: T4=39.08ms T8=37.51ms ratio=0.96x hash=0x335ef5a298f742ed",
       "  [SCALE-2] box_pile: T4=<TIME>ms T8=<TIME>ms ratio=<TIME>x hash=0x335ef5a298f742ed"),
      ("test_slice61_snapshot_wave2",
       "  [S61-8 float32] vehicle: bytes=3833 step_median_us=82.46 save_median_us=93.57 (113.47% of step) restore_median_us=109.77 (133.13% of step)",
       "  [S61-8 float32] vehicle: bytes=3833 step_median_us=<TIME> save_median_us=<TIME> (<TIME>% of step) restore_median_us=<TIME> (<TIME>% of step)"),
      ("test_slice63_snapshot_wave3",
       "  [S63-8 float64] articulations: bytes=10504 step_median_us=4033.44 save_median_us=245.50 (6.12% of step) restore_median_us=383.10 (9.24% of step)",
       "  [S63-8 float64] articulations: bytes=10504 step_median_us=<TIME> save_median_us=<TIME> (<TIME>% of step) restore_median_us=<TIME> (<TIME>% of step)"),
      ("test_slice66_eulerian_flows",
       "  [S66-3 float64] t=21.48 steps=1375 (Ghia -0.21090) 30.5s",
       "  [S66-3 float64] t=21.48 steps=1375 (Ghia -0.21090) <TIME>s"),
      ("test_slice68_two_way_coupling32",
       "  [S68-10 float32] 32^3 + 3 spheres: two-way 639.8 ms/step, 235 CG it/step, allocs 0; one-way 855.0 ms/step, 420 CG it/step, allocs 0",
       "  [S68-10 float32] 32^3 + 3 spheres: two-way <TIME> ms/step, 235 CG it/step, allocs 0; one-way <TIME> ms/step, 420 CG it/step, allocs 0"),
      ("test_slice68_two_way_sweep",
       "  [S68-sweep float64] 21 cases in 81.5 s: crashes 0",
       "  [S68-sweep float64] 21 cases in <TIME> s: crashes 0"),
      ("test_slice68_two_way_world32",
       "  [S68-7 float32] 2 x 240 steps in 79.3 s; hash 38DC84D41C255E6F",
       "  [S68-7 float32] 2 x 240 steps in <TIME> s; hash 38DC84D41C255E6F")]
    for (n, raw, normalized) in samples:
      checkpoint(n & ": " & raw)
      let rule = rulesFor(n)
      check normalizeTimings(raw & "\r\n", rule) == normalized & "\r\n"
      check normalizeTimings(raw, rule) == normalized
      check normalizeTimings("prefix" & raw & "\n", rule) == "prefix" & raw & "\n"

      let altered = normalized.replace("<TIME>", "987.25")
      let suiteBefore = "\n[Suite] s\n"
      let marker = "\n  [OK] t\n"
      let before = suiteBefore & raw & "\n  slept at step 31 (0.52 s) hash=0x1234 bytes=55" & marker
      let afterTiming = before.replace(raw, altered)
      check compareTestLogs(before, before, rule, true).status == "identical"
      check compareTestLogs(before, afterTiming, rule, true).status == "timing-only"
      check compareTestLogs(before, afterTiming, rule, false).status == "timing-only"
      for changed in [
        afterTiming.replace("0.52 s", "0.53 s"),
        afterTiming.replace("hash=0x1234", "hash=0x1235"),
        afterTiming.replace("hash=0x1234 bytes=55", "hash=0x1234 bytes=56")]:
        check compareTestLogs(before, changed, rule, true).status == "DIFF"
        check compareTestLogs(before, changed, rule, false).status == "DIFF"
      if "bytes=" in raw:
        let physical = before.replace("bytes=3783", "bytes=9999").replace("bytes=3833", "bytes=9999")
          .replace("bytes=10504", "bytes=9999")
        check compareTestLogs(before, physical, rule, true).status == "DIFF"

    let p = simpleProject("budget")
    writeFile(p.tests / "time_budget.tsv", text)
    let o = run(p, 2, ["--budget:strict"])
    checkpoint(o.output)
    check o.code == 0
    check readFile(p.tests / "time_budget.tsv") == text
    check fileExists(p.current / "budget.json")
    check parseJson(readFile(p.current / "summary.json"))["budget_status"].getStr == "exempt"
    let refused = run(p, 2, ["--update-time-budget"])
    check refused.code == 3
    check readFile(p.tests / "time_budget.tsv") == text

    # Invalid scheduling data affects only scheduling.
    writeFile(p.build / "test_runs" / "timings.tsv", "test_shard\tNaN\ntest_plain\t-5\n")
    let invalidTiming = run(p, 2)
    checkpoint(invalidTiming.output)
    check invalidTiming.code == 0

    # A full eight-worker run is cold first, then incremental with retained caches.
    removeFile(p.build / "nimcache" / "test_shard" / "runner_cache.json")
    removeFile(p.build / "nimcache" / "test_plain" / "runner_cache.json")
    let coldRun = run(p, 8)
    checkpoint(coldRun.output)
    check coldRun.code == 0
    check parseJson(readFile(p.current / "summary.json"))["cache_class"].getStr == "cold"
    let warmRun = run(p, 8, ["--budget:strict"])
    checkpoint(warmRun.output)
    check warmRun.code == 0
    let warm = parseJson(readFile(p.current / "summary.json"))
    check warm["cache_class"].getStr == "incremental"
    check warm["cold_files"].getInt == 0
    check readFile(p.tests / "time_budget.tsv") == text
    let resumed = run(p, 8, ["--resume"])
    check resumed.code == 0
    check parseJson(readFile(p.current / "summary.json"))["budget_status"].getStr == "exempt"

    writeFile(p.tests / "time_budget.tsv", text.replace("test_a\t100", "test_a\t0"))
    check run(p, 2).code == 2

proc hashBits[T: float32 or float64](x: T): string =
  when T is float32: $cast[uint32](x)
  else: $cast[uint64](x)

proc granularWorldCheck[T: float32 or float64]() =
  var sys = initGranularSystem[T]()
  for e in [0.2, 0.5, 1.0]:
    discard sys.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(e), T(0.4)))
  sys.materials[0].restitution = T(0.7)
  discard sys.addGranularMaterial(initGranularMaterial(T(1e7), T(0.3), T(2500), T(0.5), T(0.4)))
  for i in 0 ..< sys.materials.len:
    for j in 0 ..< sys.materials.len:
      let e = sqrt(float(sys.materials[i].restitution) * float(sys.materials[j].restitution))
      let expected = T(alphaForRestitution(min(e, 1.0)))
      check hashBits(sys.granularPairAlpha(i, j)) == hashBits(expected)
  discard sys.addGrain(vec3(T(0), T(0.005), T(0)), T(0.005), 0'i32)
  discard sys.addGrain(vec3(T(0.012), T(0.006), T(0)), T(0.005), 1'i32)
  discard sys.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))

  var w = initWorld[T]()
  discard w.addGranularSystem(sys)
  w.step(T(1.0 / 120.0))
  var saved: seq[byte]
  check saveWorldBytesInto(w, saved) == seOk
  let savedHash = w.worldStateHash()

  var restored = initWorld[T]()
  check restoreWorldBytes(restored, saved) == seOk
  var savedAgain: seq[byte]
  check saveWorldBytesInto(restored, savedAgain) == seOk
  check saved == savedAgain
  check savedHash == restored.worldStateHash()

  w.step(T(1.0 / 120.0))
  restored.step(T(1.0 / 120.0))
  check w.worldStateHash() == restored.worldStateHash()
  var nextA, nextB: seq[byte]
  check saveWorldBytesInto(w, nextA) == seOk
  check saveWorldBytesInto(restored, nextB) == seOk
  check nextA == nextB

proc errorOf(c: var AlphaCache; e: float; cached: bool): string =
  try:
    if cached: discard cachedAlphaForRestitution(c, e, 1)
    else: discard alphaForRestitution(e, 1)
  except AssertionDefect as ex:
    return ex.msg

suite "Slice 69 granular cache":
  test "T69-9: exact granular cache and world step":
    var cache: AlphaCache
    var inputs = @[0.01, 0.1, 0.3, 0.6, 0.9, 1.0,
                   cast[float64](cast[uint64](0.6) - 1'u64), cast[float64](cast[uint64](0.6) + 1'u64)]
    for e in inputs:
      let expected = cast[uint64](alphaForRestitution(e))
      check cast[uint64](cachedAlphaForRestitution(cache, e)) == expected
      check cast[uint64](cachedAlphaForRestitution(cache, e)) == expected
    check alphaCacheLen(cache) == inputs.len
    check alphaCacheMisses(cache) == inputs.len
    check alphaCacheHits(cache) == inputs.len
    let other = cachedAlphaForRestitution(cache, 0.6, 2)
    check cast[uint64](other) == cast[uint64](alphaForRestitution(0.6, 2))
    check alphaCacheLen(cache) == inputs.len + 1
    for bad in [0.0, -0.0, -0.2, 1.1, NaN, Inf, NegInf]:
      let a = errorOf(cache, bad, false)
      let b = errorOf(cache, bad, true)
      check a.len > 0
      check a == b
    check alphaCacheLen(cache) == inputs.len + 1

    var ring: AlphaCache
    let first = cachedAlphaForRestitution(ring, 0.01, 1)
    for i in 2 .. 65:
      discard cachedAlphaForRestitution(ring, float(i) / 100.0, 1)
    check alphaCacheLen(ring) == 64
    check alphaCacheMisses(ring) == 65
    let recomputed = cachedAlphaForRestitution(ring, 0.01, 1)
    check alphaCacheMisses(ring) == 66
    check cast[uint64](first) == cast[uint64](recomputed)

    granularWorldCheck[float32]()
    granularWorldCheck[float64]()

removeDir(tmpRoot)
