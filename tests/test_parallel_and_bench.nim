## Build Slice 6 verification & numerical invariant test suite:
##   PAR-1   : Rigid multi-island stepParallel vs serial step bitwise hash equality (T=1,2,4,8)
##   PAR-2   : Hypergraph coloring correctness (Kuhn, Freudenthal, hinges, static masking, >64 colors)
##   PAR-3   : Soft-body stepSoftBodyParallel bitwise hash equality (T=1,2,4,8)
##   PAR-4   : ForkJoinPool lifecycle, edge counts, bmCond & bmSpinPark, 100k exact atomic sum
##   ALLOC-1 : Fields-Y4-1000 zero steady-state allocations (-d:nimAllocStats)
##   ALLOC-2 : SoftBody SNH & Cloth+SH zero steady-state allocations (-d:nimAllocStats)
##   ALLOC-3 : PhysicsWorld serial & parallel zero steady-state allocations (-d:nimAllocStats)
##   BENCH-1 : universal-bench-stats-nim exactness & parseAllocStatsText

import std/[atomics, math, strformat, strutils, unittest]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

proc buildTestPyramids[T: SomeFloat](numIslands, layers: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = numIslands * 24 + 4)
  var gDef = defaultBodyDef[T](boxShape(vec3(T(200), T(1), T(200))), btStatic)
  gDef.pos = vec3(T(0), T(-1), T(0))
  gDef.friction = T(0.6)
  discard result.createBody(gDef)
  let hx = T(0.5)
  let cubeShape = boxShape(vec3(hx, hx, hx))
  let spacing = T(layers) * T(2.5) + T(4)
  for isl in 0 ..< numIslands:
    let baseX = T(isl) * spacing
    for row in 0 ..< layers:
      let count = layers - row
      let y = hx + T(row) * (T(2) * hx)
      let xStart = baseX - T(count - 1) * (hx * T(1.05))
      for col in 0 ..< count:
        var def = defaultBodyDef[T](cubeShape, btDynamic, mass = T(1))
        def.pos = vec3(xStart + T(col) * (T(2.1) * hx), y, T(0))
        def.friction = T(0.6)
        discard result.createBody(def)

proc buildTestRagdolls[T: SomeFloat](numChains, linksPerChain: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = numChains * linksPerChain + 4)
  var gDef = defaultBodyDef[T](boxShape(vec3(T(200), T(1), T(200))), btStatic)
  gDef.pos = vec3(T(0), T(-1), T(0))
  discard result.createBody(gDef)
  let segShape = boxShape(vec3(T(0.25), T(0.45), T(0.25)))
  for c in 0 ..< numChains:
    let bx = T(c) * T(5.0)
    var prev = InvalidBodyHandle
    for k in 0 ..< linksPerChain:
      var def = defaultBodyDef[T](segShape, btDynamic, mass = T(1))
      def.pos = vec3(bx + T(k) * T(0.05), T(6.0) - T(k) * T(0.95), T(0))
      let h = result.createBody(def)
      if k > 0:
        var jd = ballSocketJointDef[T](
          prev, h,
          vec3(T(0), T(-0.475), T(0)),
          vec3(T(0), T(0.475), T(0)),
        )
        jd.collideConnected = false
        discard result.addJoint(jd)
      prev = h

type
  StressSumCtx = object
    data: ptr UncheckedArray[int64]
    total: Atomic[int64]

proc stressSumWorker(startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr StressSumCtx](ctx)
  var s = 0'i64
  for i in startIdx ..< endIdx:
    s += c.data[i]
  discard c.total.fetchAdd(s, moRelaxed)

suite "Build Slice 6 — Parallelism, Hypergraph Coloring & Bench Stats":
  test "PAR-2: Hypergraph coloring on Kuhn, Freudenthal, cloth hinges, static mask & 96-star":
    let kuhn = boxTetMesh[float64](3, 3, 3, vec3(1.0, 1.0, 1.0))
    let csrK = buildCsrFromFixedArity(kuhn.tets)
    for ord in [coNatural, coLargestFirst, coDsatur]:
      let col = colorHypergraph(kuhn.verts.len, csrK.offsets, csrK.vertices, ord)
      check verifyHypergraphColoring(kuhn.verts.len, csrK.offsets, csrK.vertices, col) == 0
      check col.numColors > 0

    let freud = boxTetMesh[float64](3, 3, 3, vec3(1.0, 1.0, 1.0), sixTet = true)
    let csrF = buildCsrFromFixedArity(freud.tets)
    let colF = colorHypergraph(freud.verts.len, csrF.offsets, csrF.vertices, coLargestFirst)
    check verifyHypergraphColoring(freud.verts.len, csrF.offsets, csrF.vertices, colF) == 0

    let cloth = clothGrid[float64](6, 6, 1.0, 1.0)
    var sb = initClothSoftBody[float64](cloth, 1.0, 1e-5, 1e-3)
    sb.pinVertex(0)
    sb.ensureColors()
    check sb.hingeColors.numColors > 0
    check sb.edgeColors.numColors > 0

    # Synthetic 96-star requiring >= 96 colors (verifies multi-word uint64 bitsets)
    var star = newSeq[array[2, int32]](96)
    for i in 0 ..< 96:
      star[i] = [0'i32, int32(i + 1)]
    let csrS = buildCsrFromFixedArity(star)
    let colS = colorHypergraph(97, csrS.offsets, csrS.vertices, coLargestFirst)
    check colS.numColors == 96
    check verifyHypergraphColoring(97, csrS.offsets, csrS.vertices, colS) == 0
    let colS2 = colorHypergraph(97, csrS.offsets, csrS.vertices, coLargestFirst)
    check colS.colorOf == colS2.colorOf

  test "PAR-4: ForkJoinPool stress test (100k exact sum, bmCond & bmSpinPark, edge counts)":
    const N = 100_000
    var arr = newSeq[int64](N)
    var expected = 0'i64
    for i in 0 ..< N:
      arr[i] = int64(i + 1)
      expected += arr[i]

    for mode in [bmCond, bmSpinPark]:
      for t in [1, 2, 4, 8]:
        var pool = initForkJoinPool(t, mode, spinIters = 1000)
        pool.parallelFor(0, 16, stressSumWorker, nil)
        var ctx = StressSumCtx(data: cast[ptr UncheckedArray[int64]](addr arr[0]))
        ctx.total.store(0'i64, moRelaxed)
        pool.parallelFor(N, 256, stressSumWorker, addr ctx)
        check ctx.total.load(moAcquire) == expected
        # Count < threads check
        ctx.total.store(0'i64, moRelaxed)
        pool.parallelFor(3, 1, stressSumWorker, addr ctx)
        check ctx.total.load(moAcquire) == 6'i64
        pool.shutdown()

  test "BENCH-1: universal-bench-stats-nim exactness & parseAllocStatsText":
    let s = computeBenchStats(@[9.0, 1.0, 5.0, 3.0, 7.0, 2.0, 8.0, 4.0, 6.0])
    check abs(s.medianMs - 5.0) < 1e-12
    check abs(s.p25Ms - 3.0) < 1e-12
    check abs(s.p75Ms - 7.0) < 1e-12
    check abs(s.iqrMs - 4.0) < 1e-12
    check abs(s.madMs - 2.0) < 1e-12
    check abs(s.p95Ms - 8.6) < 1e-12
    check abs(s.p99Ms - 8.92) < 1e-12
    check abs(s.stepsPerSec - 200.0) < 1e-9
    let d = parseAllocStatsText("(allocCount: 17, deallocCount: 15)")
    check d.allocs == 17 and d.deallocs == 15

template runParallelPrecisionSuite(T: typedesc; tName: string) =
  suite "Build Slice 6 — Precision Suite (" & tName & ")":
    test "PAR-1: Rigid stepParallel == serial step exact 64-bit hash (Ragdolls-8x6 & Pyramids-8x6)":
      let dt = T(1.0 / 60.0)
      var wPyrSer = buildTestPyramids[T](8, 6)
      for _ in 0 ..< 60:
        wPyrSer.step(dt)
      let refPyr = worldStateHash(wPyrSer)

      var wRagSer = buildTestRagdolls[T](8, 6)
      for _ in 0 ..< 60:
        wRagSer.step(dt)
      let refRag = worldStateHash(wRagSer)

      for t in [1, 2, 4, 8]:
        var pool = initForkJoinPool(t, bmSpinPark)
        var wPyr = buildTestPyramids[T](8, 6)
        var wRag = buildTestRagdolls[T](8, 6)
        for _ in 0 ..< 60:
          wPyr.stepParallel(dt, pool)
          wRag.stepParallel(dt, pool)
        pool.shutdown()
        check worldStateHash(wPyr) == refPyr
        check worldStateHash(wRag) == refRag
      echo "  [PAR-1 ", tName, "] Pyramids-8x6=0x", toHex(refPyr, 16), " Ragdolls-8x6=0x", toHex(refRag, 16), " (T=1,2,4,8 exact)"

    test "PAR-3: SoftBody stepSoftBodyParallel exact 64-bit hash across T=1,2,4,8":
      let dt = T(1.0 / 60.0)
      let planes = @[softPlane[T](vec3(T(0), T(1), T(0)), T(0), T(0.5))]
      var cfgTet = defaultSoftSolverConfig[T]()
      cfgTet.substeps = 4
      cfgTet.contactPasses = 1

      var cfgCloth = defaultSoftSolverConfig[T]()
      cfgCloth.substeps = 4
      cfgCloth.contactPasses = 1
      cfgCloth.enableSelfCollision = true
      cfgCloth.useDihedralBend = true

      var refTet = 0'u64
      var refCloth = 0'u64
      for minBucket in [1, 128]:
        for idx, t in [1, 2, 4, 8]:
          var pool = initForkJoinPool(t, bmSpinPark)
          let tetMesh = boxTetMesh[T](3, 3, 3, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.8), T(0)))
          var sbTet = initTetSoftBody[T](tetMesh, T(1000), T(50_000), T(0.35))
          sbTet.pinVertex(0)
          let clothMesh = clothGrid[T](8, 8, T(1.5), T(1.5), vec3(T(0), T(2.0), T(0)))
          var sbCloth = initClothSoftBody[T](clothMesh, T(1.0), T(1e-5), T(1e-3), vertexRadius = T(0.03))
          sbCloth.pinVertex(0)
          sbCloth.pinVertex(8)

          for _ in 0 ..< 15:
            sbTet.stepSoftBodyParallel(dt, pool, planes = planes, cfg = cfgTet, minParallelBucket = minBucket)
            sbCloth.stepSoftBodyParallel(dt, pool, cfg = cfgCloth, minParallelBucket = minBucket)
          pool.shutdown()

          let hTet = hashSoftBody(sbTet)
          let hCloth = hashSoftBody(sbCloth)
          if minBucket == 1 and idx == 0:
            refTet = hTet
            refCloth = hCloth
          else:
            check hTet == refTet
            check hCloth == refCloth
      echo "  [PAR-3 ", tName, "] Tet=0x", toHex(refTet, 16), " Cloth=0x", toHex(refCloth, 16), " (T=1,2,4,8 exact)"

    test "ALLOC-1, ALLOC-2, ALLOC-3: Zero steady-state allocations":
      let dt = T(1.0 / 60.0)
      # ALLOC-1: Fields-Y4-1000
      var field = CompositeConservativeField[T](fields: @[
        pointGravityField[T](zeroVec3[T](), T(10.0), T(0.1)),
        harmonicWellField[T](vec3(T(1), T(0), T(0)), T(0.5)),
      ])
      var parts = newSeq[ParticleState[T]](1000)
      for i in 0 ..< 1000:
        parts[i] = ParticleState[T](x: vec3(T(2), T(0.1) * T(i mod 10), T(0)), v: vec3(T(0), T(1.5), T(0)))
      for _ in 0 ..< 5:
        for i in 0 ..< 1000:
          stepParticleYoshida4(parts[i], field, T(1.0 / 120.0))
      let aFields = measureAllocDelta:
        for _ in 0 ..< 20:
          for i in 0 ..< 1000:
            stepParticleYoshida4(parts[i], field, T(1.0 / 120.0))

      # ALLOC-2: SoftCube-n3 & Cloth-16x16+SH
      let planes = @[softPlane[T](vec3(T(0), T(1), T(0)), T(0), T(0.5))]
      let tetMesh = boxTetMesh[T](3, 3, 3, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.6), T(0)))
      var sbTet = initTetSoftBody[T](tetMesh, T(1000), T(50_000), T(0.35))
      var cfgTet = defaultSoftSolverConfig[T]()
      cfgTet.substeps = 4
      cfgTet.contactPasses = 1
      for _ in 0 ..< 5:
        sbTet.stepSoftBody(dt, planes = planes, cfg = cfgTet)
      let aSoftTet = measureAllocDelta:
        for _ in 0 ..< 10:
          sbTet.stepSoftBody(dt, planes = planes, cfg = cfgTet)

      let clothMesh = clothGrid[T](16, 16, T(2.0), T(2.0), vec3(T(0), T(2.5), T(0)))
      var sbCloth = initClothSoftBody[T](clothMesh, T(1.0), T(1e-5), T(1e-3), vertexRadius = T(0.03))
      sbCloth.pinVertex(0)
      sbCloth.pinVertex(16)
      var cfgCloth = defaultSoftSolverConfig[T]()
      cfgCloth.substeps = 4
      cfgCloth.contactPasses = 1
      cfgCloth.enableSelfCollision = true
      cfgCloth.useDihedralBend = true
      for _ in 0 ..< 5:
        sbCloth.stepSoftBody(dt, cfg = cfgCloth)
      let aSoftCloth = measureAllocDelta:
        for _ in 0 ..< 10:
          sbCloth.stepSoftBody(dt, cfg = cfgCloth)

      # ALLOC-3: Pyramid-10 serial & Pyramids-8x6 parallel (T=4)
      var wSer = buildTestPyramids[T](1, 10)
      for _ in 0 ..< 10:
        wSer.step(dt)
      let aWorldSer = measureAllocDelta:
        for _ in 0 ..< 20:
          wSer.step(dt)

      var wPar = buildTestPyramids[T](8, 6)
      var pool = initForkJoinPool(4, bmSpinPark)
      for _ in 0 ..< 10:
        wPar.stepParallel(dt, pool)
      let aWorldPar = measureAllocDelta:
        for _ in 0 ..< 20:
          wPar.stepParallel(dt, pool)
      pool.shutdown()

      when defined(nimAllocStats):
        echo "  [ALLOC ", tName, "] fields=", aFields.allocs, " softTet=", aSoftTet.allocs, " softCloth=", aSoftCloth.allocs, " worldSer=", aWorldSer.allocs, " worldPar=", aWorldPar.allocs
        check aFields.allocs == 0
        check aSoftTet.allocs == 0
        check aSoftCloth.allocs == 0
        check aWorldSer.allocs == 0
        check aWorldPar.allocs == 0
      else:
        check aFields.allocs == 0
        check aSoftTet.allocs == 0
        check aSoftCloth.allocs == 0
        check aWorldSer.allocs == 0
        check aWorldPar.allocs == 0

runParallelPrecisionSuite(float32, "float32")
runParallelPrecisionSuite(float64, "float64")
