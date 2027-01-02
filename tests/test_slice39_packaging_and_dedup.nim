## Build Slice 39: Nimble Packaging & Cartograph Zero-Duplication Gate Tests.
##
## Gates verified:
##   1. Import Path Hygiene (0 occurrences of "../cg/" in src/**/*.nim)
##   2. Symlink & Zero Checked-In Copy Check (src/cg -> ../cg symlink + manifest checks)
##   3. Tier A Zero-Duplication & Adversarial Sweeps (determinism, islands, graph_color)
##      + End-to-End PhysicsWorld[T].step() test (f32 & f64)
##   4. Cartograph Widget Coverage Ledger (all 36 cg/ widgets accounted for; 17 active src/
##      + 1 benchmark widget = 18 live-imported, 18 deferred shadow widgets)

import std/[unittest, os, strutils, algorithm, sets, math]
import nim_physics

const
  RepoRoot = parentDir(parentDir(currentSourcePath()))

proc walkNimFiles(root: string): seq[string] =
  for path in walkDirRec(root, yieldFilter = {pcFile}):
    if path.endsWith(".nim"):
      result.add(path)
  result.sort()

suite "Slice 39 — Gate 1: Import Path Hygiene":
  test "zero relative ../cg/ imports anywhere under src/":
    let srcDir = RepoRoot / "src" / "nim_physics"
    var files = walkNimFiles(srcDir)
    files.add(RepoRoot / "src" / "nim_physics.nim")
    check files.len >= 40
    var offending: seq[string] = @[]
    for f in files:
      let content = readFile(f)
      if content.contains("../cg/"):
        offending.add(f)
    check offending.len == 0

suite "Slice 39 — Gate 2: Symlink, Manifest & Zero Checked-In Copy":
  test "src/cg is a directory symlink pointing to ../cg":
    let linkPath = RepoRoot / "src" / "cg"
    let info = getFileInfo(linkPath, followSymlink = false)
    check info.kind == pcLinkToDir
    let target = expandSymlink(linkPath)
    check target == "../cg"

  test "nim_physics.nimble has installDirs, installFiles, verify_pkg, and no install hooks":
    let nimbleText = readFile(RepoRoot / "nim_physics.nimble")
    check nimbleText.contains("""installDirs   = @["nim_physics", "cg"]""")
    check nimbleText.contains("""installFiles  = @["nim_physics.nim"]""")
    check nimbleText.contains("task verify_pkg")
    check not nimbleText.contains("before install:")
    check not nimbleText.contains("after install:")

  test "config.nims configures src and . search paths":
    let cfgText = readFile(RepoRoot / "config.nims")
    check cfgText.contains("""switch("path", "src")""")
    check cfgText.contains("""switch("path", ".")""")

suite "Slice 39 — Gate 3: Tier A Zero-Duplication & Adversarial Sweeps":
  test "static zero-duplication check on determinism, islands, and graph_color":
    let detText = readFile(RepoRoot / "src" / "nim_physics" / "determinism.nim")
    check detText.contains("import cg/universal_fp_state_hash_nim/src/fp_state_hash_lib")
    check not detText.contains("func mixBytes")

    let islText = readFile(RepoRoot / "src" / "nim_physics" / "dynamics" / "islands.nim")
    check islText.contains("import cg/universal_union_find_nim/src/union_find_lib")
    check not islText.contains("UnionFind* = object")
    check islText.contains("connectedComponents(")

    let gcText = readFile(RepoRoot / "src" / "nim_physics" / "dynamics" / "graph_color.nim")
    check gcText.contains("import cg/universal_graph_coloring_nim/src/graph_coloring_lib")
    check gcText.contains("GraphColorResult* = EdgeColorResult")
    check gcText.contains("colorEdges(")
    # Ensure colorConstraints does not shadow bodyMask allocation
    let idxStart = gcText.find("proc colorConstraints*(")
    let idxEnd = gcText.find("proc colorConstraintsInto*(")
    check idxStart >= 0 and idxEnd > idxStart
    let ccBody = gcText[idxStart ..< idxEnd]
    check not ccBody.contains("var bodyMask = newSeq[uint64]")

  test "StateHasher adversarial sweep (f32 & f64): signed zero, subnormals, Inf, Vec3/Quat parity":
    template runHasherSweep(T: typedesc) =
      # -0.0 == +0.0
      var hPos = initStateHasher()
      var hNeg = initStateHasher()
      hPos.update(T(0.0))
      hNeg.update(T(-0.0))
      check hPos.finish() == hNeg.finish()

      # Subnormal, Inf, -Inf, normal values
      let subnorm = when sizeof(T) == 4: cast[T](1'u32) else: cast[T](1'u64)
      let posInf = T(Inf)
      let negInf = T(-Inf)
      let vals = [T(0.0), T(-0.0), subnorm, -subnorm, T(1.25), T(-3.5), posInf, negInf]

      var r1 = initStateHasher()
      var r2 = initStateHasher()
      for v in vals:
        r1.update(v)
        r2.update(v)
      check r1.finish() == r2.finish()

      # Distinct values produce distinct hashes
      var hA = initStateHasher()
      var hB = initStateHasher()
      hA.update(posInf)
      hB.update(negInf)
      check hA.finish() != hB.finish()

      # Vec3 and Quat overload parity with scalar calls
      let v = vec3(T(-0.0), T(2.75), subnorm)
      let q = quat(T(0.1), T(-0.2), T(0.3), T(0.92736185))
      var hStruct = initStateHasher()
      hStruct.update(v)
      hStruct.update(q)

      var hScalar = initStateHasher()
      hScalar.update(v.x)
      hScalar.update(v.y)
      hScalar.update(v.z)
      hScalar.update(q.x)
      hScalar.update(q.y)
      hScalar.update(q.z)
      hScalar.update(q.w)
      check hStruct.finish() == hScalar.finish()

    runHasherSweep(float32)
    runHasherSweep(float64)

  test "UnionFind & buildIslands adversarial sweep: sizes, edge permutations, out-of-range, parity":
    var rng = 0x9e3779b97f4a7c15'u64
    proc nextU64(): uint64 =
      rng = rng xor (rng shl 13)
      rng = rng xor (rng shr 7)
      rng = rng xor (rng shl 17)
      rng

    var resInto: IslandResult
    var ufParent: seq[int32]
    var ufRank: seq[uint8]
    var rootToIsland: seq[int32]

    for n in [0, 1, 2, 16, 128, 512]:
      # Build mixed topology: chain segments + star + out-of-range/negative edges
      var edges: seq[tuple[a, b: int32]] = @[
        (-1'i32, 0'i32),
        (0'i32, int32(n + 5)),
        (-5'i32, -2'i32)
      ]
      if n >= 2:
        # Chain on first quarter
        let q = max(2, n div 4)
        for i in 0 ..< q - 1:
          edges.add((int32(i), int32(i + 1)))
        # Star on second quarter
        if n >= 8:
          let hub = int32(n div 2)
          for k in 1 .. min(10, n - int(hub) - 1):
            edges.add((hub, hub + int32(k)))

      let base = buildIslands(n, edges)
      buildIslandsInto(n, edges, resInto, ufParent, ufRank, rootToIsland)
      check base.islandCount == resInto.islandCount
      check base.islandOf == resInto.islandOf
      for k in 0 ..< base.islandCount:
        check base.members[k] == resInto.members[k]

      # Canonical order-independence across 5 random edge permutations
      var perm = edges
      for _ in 0 ..< 5:
        for i in countdown(perm.len - 1, 1):
          let j = int(nextU64() mod uint64(i + 1))
          swap(perm[i], perm[j])
        let alt = buildIslands(n, perm)
        check alt.islandCount == base.islandCount
        check alt.islandOf == base.islandOf
        check alt.members == base.members

    # Complete graph K_16 -> 1 island
    var k16: seq[tuple[a, b: int32]] = @[]
    for i in 0'i32 ..< 16'i32:
      for j in (i + 1) ..< 16'i32:
        k16.add((i, j))
    let kRes = buildIslands(16, k16)
    check kRes.islandCount == 1
    check kRes.members[0].len == 16

    # Disconnected graph -> n islands
    let dRes = buildIslands(32, @[])
    check dRes.islandCount == 32

  test "colorConstraints adversarial sweep: numColors, staticColorStart, star overflow, conflict-free & parity":
    var resInto: GraphColorResult
    var bodyMask: seq[uint64]

    # Mixed dynamic-dynamic, dynamic-static, static-static edges
    var mixedEdges: seq[tuple[a, b: int32]] = @[]
    for i in 0'i32 ..< 15'i32:
      mixedEdges.add((i, i + 1))
      mixedEdges.add((i, -1'i32))
    mixedEdges.add((-1'i32, -2'i32))
    mixedEdges.add((0'i32, 15'i32))

    for nc in [2, 4, 8, 24, 64]:
      for scs in [0, nc div 2, nc - 1, nc + 5]:
        let r = colorConstraints(16, mixedEdges, nc, scs)
        colorConstraintsInto(16, mixedEdges, resInto, bodyMask, nc, scs)
        check r.numColors == resInto.numColors
        check r.overflowColor == resInto.overflowColor
        check r.overflowCount == resInto.overflowCount
        check r.colorOf == resInto.colorOf
        check r.buckets == resInto.buckets

        # Conflict-free invariant on all non-overflow colors
        for c in 0 ..< r.overflowColor:
          var seen = initHashSet[int32]()
          for ei in r.buckets[c]:
            let e = mixedEdges[int(ei)]
            if e.a >= 0 and e.a < 16:
              check e.a notin seen
              seen.incl(e.a)
            if e.b >= 0 and e.b < 16:
              check e.b notin seen
              seen.incl(e.b)

    # 100-edge star forcing overflow bucket (body 0 has degree 100 > 23 non-overflow colors)
    var starEdges: seq[tuple[a, b: int32]] = @[]
    for i in 1'i32 .. 100'i32:
      starEdges.add((0'i32, i))
    let starRes = colorConstraints(101, starEdges, numColors = 24, staticColorStart = 20)
    check starRes.overflowCount == 100 - 23
    check starRes.buckets[starRes.overflowColor].len == 77

  test "End-to-end PhysicsWorld[T].step() determinism & stack stability (f32 & f64)":
    proc runStackSim[T: SomeFloat](): tuple[hash: uint64, topY: T] =
      var w = initWorld[T]()
      let floorShape = boxShape(vec3(T(20.0), T(0.5), T(20.0)))
      discard w.createBody(defaultBodyDef[T](
        floorShape, btStatic,
        pos = vec3(T(0.0), T(-0.5), T(0.0)), rot = identityQuat[T](), mass = T(0.0)
      ))
      let boxS = boxShape(vec3(T(0.5), T(0.5), T(0.5)))
      var handles: seq[BodyHandle] = @[]
      for k in 0 ..< 3:
        handles.add(w.createBody(defaultBodyDef[T](
          boxS, btDynamic,
          pos = vec3(T(0.0), T(0.6 + float(k) * 1.1), T(0.0)),
          rot = identityQuat[T](),
          mass = T(1.0)
        )))
      for _ in 0 ..< 60:
        w.step(T(1.0 / 60.0))

      # Confirm islands and colors were exercised during step()
      check w.lastIslands.islandCount >= 1
      check w.lastColors.numColors == 24

      var h = initStateHasher()
      for bh in handles:
        let di = int(w.arena.denseIndex(bh))
        h.update(w.arena.sims[di].pos)
        h.update(w.arena.sims[di].rot)
      let topIdx = int(w.arena.denseIndex(handles[^1]))
      (hash: h.finish(), topY: w.arena.sims[topIdx].pos.y)

    let run64A = runStackSim[float64]()
    let run64B = runStackSim[float64]()
    check run64A.hash == run64B.hash
    check run64A.topY > 2.0 and run64A.topY < 3.0

    let run32A = runStackSim[float32]()
    let run32B = runStackSim[float32]()
    check run32A.hash == run32B.hash
    check run32A.topY > 2.0'f32 and run32A.topY < 3.0'f32

suite "Slice 39 — Gate 4: Cartograph Widget Coverage Ledger":
  test "all 68 cg/ widgets accounted for; 66 active src/ + 1 bench + 1 tools = 68 live-imported (100.0%), 0 deferred":
    let cgDir = RepoRoot / "cg"
    var allWidgets: seq[string] = @[]
    for kind, path in walkDir(cgDir):
      if kind == pcDir:
        let name = extractFilename(path)
        if name.startsWith("universal_") and name.endsWith("_nim"):
          allWidgets.add(name)
    allWidgets.sort()
    check allWidgets.len == 68

    # Scan src/ for live cg/universal_*_nim imports
    var srcFiles = walkNimFiles(RepoRoot / "src" / "nim_physics")
    srcFiles.add(RepoRoot / "src" / "nim_physics.nim")
    var activeSrc = initHashSet[string]()
    for f in srcFiles:
      let text = readFile(f)
      for w in allWidgets:
        if text.contains("cg/" & w & "/src/"):
          activeSrc.incl(w)

    # Scan benchmarks/ and tests/ for universal_bench_stats_nim
    var benchImported = false
    for f in walkNimFiles(RepoRoot / "benchmarks"):
      if readFile(f).contains("universal_bench_stats_nim/src/"):
        benchImported = true

    check benchImported
    # Build Slice 59: tools/run_tests.nim (the default nimble test runner) imports the test-runner widget
    check readFile(RepoRoot / "tools" / "run_tests.nim").contains("universal_parallel_test_runner_nim/src/")
    check activeSrc.len == 66

    const ExpectedActiveSrc = [
      "universal_acoustic_probe3d_nim",
      "universal_aerodynamics3d_nim",
      "universal_contact_manifold3d_nim",
      "universal_convex_fracture3d_nim",
      "universal_cosserat_rod3d_nim",
      "universal_curve_validation_nim",
      "universal_electromagnetics3d_nim",
      "universal_fork_join_pool_nim",
      "universal_fp_state_hash_nim",
      "universal_graph_coloring_nim",
      "universal_hypergraph_coloring_nim",
      "universal_mls_mpm3d_nim",
      "universal_morton3d_nim",
      "universal_onb3d_nim",
      "universal_pair_events_nim",
      "universal_radix_sort64_nim",
      "universal_reverb_enclosure3d_nim",
      "universal_simd4_nim",
      "universal_spectral_psd_nim",
      "universal_swing_twist3d_nim",
      "universal_thin_shell_ccd_nim",
      "universal_track_terramechanics_nim",
      "universal_union_find_nim",
      "universal_vibro_panel3d_nim",
      "universal_view_factor3d_nim",
      # Build Slice 47 Wave 2 shadow-widget deduplication
      "universal_aabb3d_nim",
      "universal_cloth_bending_nim",
      "universal_gen_arena_nim",
      "universal_inertia3d_nim",
      "universal_quat3d_nim",
      "universal_rigid_rotation_nim",
      "universal_snh_xpbd_nim",
      "universal_spatial_hash3d_nim",
      "universal_symplectic_integrators_nim",
      # Build Slice 49 Wave 3 shadow-widget deduplication
      "universal_dynamic_bvh3d_nim",
      "universal_featherstone_aba_nim",
      "universal_gjk_epa3d_nim",
      "universal_heightfield3d_nim",
      "universal_rotational_ccd3d_nim",
      "universal_static_bvh3d_nim",
      # Build Slice 50 vehicle & tire dynamics
      "universal_vehicle_tire3d_nim",
      # Build Slice 51 Wave 4 final fluid shadow-widget deduplication (44/44 = 100%)
      "universal_fluid_coupling3d_nim",
      # Build Slice 52 3D orbital mechanics, N-body & astrodynamics (45/45 = 100%)
      "universal_orbital_nbody3d_nim",
      # Build Slice 53 deterministic binary snapshot & rollback (46/46 = 100%)
      "universal_binary_codec_nim",
      # Build Slice 54 3D marine hydrodynamics, waves, added mass & Prony radiation (47/47 = 100%)
      "universal_marine_hydro3d_nim",
      # Build Slice 56 3D dynamic mooring lines & subsea cable dynamics (48/48 = 100%)
      "universal_mooring_cable3d_nim",
      # Build Slice 58 3D ship propulsion & maneuvering (49/49 = 100%)
      "universal_marine_propulsion3d_nim",
      "universal_pbf_fluid3d_nim",
      "universal_rheology3d_nim",
      # Build Slice 60 nonlinear steep water waves (Stokes-5 & Gerstner) (51/51 = 100%)
      "universal_steep_waves_nim",
      # Build Slice 64 3D granular DEM (Hertz-Mindlin contact laws) (52/52 = 100%)
      "universal_hertz_mindlin_contact_nim",
      # Build Slice 66 3D Eulerian MAC-grid pressure projection (53/53 = 100%)
      "universal_mac_grid_poisson3d_nim",
      # Build Slice 67 world-wide non-finite validation (54/54 = 100%)
      "universal_finite_check_nim",
      # Build Slice 68 two-way rigid <-> Eulerian coupling Jacobian (55/55 = 100%)
      "universal_rigid_face_coupling_nim",
      # Build Slice 70 3D free-surface liquid transport (56/56 = 100%)
      "universal_vof_transport3d_nim",
      # Build Slice 72: variable-mass compound bodies
      "universal_slosh_emm_nim",
      "universal_variable_mass3d_nim",
      # Build Slice 74: 3D tendons, pulleys, winches and muscles
      "universal_tendon3d_nim",
      "universal_pressure_field_contact3d_nim",
      # Build Slice 78: thermal rigid bodies
      "universal_thermal_network_nim",
      # Build Slice 80: unresolved CFD-DEM drag closures
      "universal_cfd_dem_closures_nim",
      # Build Slice 82: engine, clutch and transmission
      "universal_drivetrain_nim",
      # Build Slice 86: hydraulic cylinders and valves
      "universal_fluid_power_nim",
      # Build Slice 88: flexible beams
      "universal_sym_eigen_nim",
      "universal_beam_fe3d_nim",
      # Build Slice 90: DF-1 aircraft flight tables
      "universal_multilinear_table_nim"
    ]
    for w in ExpectedActiveSrc:
      check w in activeSrc

    var deferred: seq[string] = @[]
    for w in allWidgets:
      if w notin activeSrc and w notin ["universal_bench_stats_nim", "universal_parallel_test_runner_nim"]:
        deferred.add(w)
    check deferred.len == 0
    echo "Cartograph ledger: ", allWidgets.len, " total = ", activeSrc.len, " active src/ + 1 bench + 1 tools = ", activeSrc.len + 2,
      " live-imported (", formatFloat((activeSrc.len + 2).float / allWidgets.len.float * 100.0, ffDecimal, 1), "%), ",
      deferred.len, " deferred shadow widgets"
