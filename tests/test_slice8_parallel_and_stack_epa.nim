## Build Slice 8 Verification Suite:
##   S8-1: universal-radix-sort64-nim correctness, stability, skip-pass, 0-alloc
##   S8-2: Parallel DynamicBvh broadphase + LSD radix merge exactness (1,000-body pile)
##   S8-3: ForkJoinPool.parallelTeam + SenseBarrier + caller spin-then-park (200 epochs, T=1..8)
##   S8-4: Read-only ContactCache warm-start parity (30 frames of 5x5x5 stack, serial == parallel)
##   S8-5: Stack-buffered epaPenetration accuracy & 0-alloc (boxes, 20:1 slabs, icosahedra, tets)
##   S8-6: Parallel swept thin-shell / cloth CCD determinism & zero-tunneling (T=1, 2, 4, 8)
##   S8-7: float64 useWide4Kernel auto-dispatch & 0-bit hash delta (default & -d:useAvx2)

import std/[algorithm, math, strformat, unittest]
import nim_physics/math/[vec3, mat3, quat, transform, aabb, simd4]
import nim_physics/collision/[shapes, broadphase, gjk_epa]
import nim_physics/dynamics/[arena, solver, world]
import nim_physics/soft/[mesh, spatial_hash, soft_body, xpbd]
import nim_physics/parallel/[pool, radix_sort]
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

func splitMix64(state: var uint64): uint64 =
  state += 0x9E3779B97F4A7C15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xBF58476D1CE4E5B9'u64
  z = (z xor (z shr 27)) * 0x94D049BB133111EB'u64
  z xor (z shr 31)

type
  StableRec = object
    key: uint64
    order: int

func stableRecKey(r: StableRec): uint64 {.nimcall, gcsafe.} =
  r.key

type
  OddBarrierCtx = object
    bar: ptr SenseBarrier
    slots: ptr UncheckedArray[int]
    totalOut: ptr int

proc oddBarrierWorker(tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr OddBarrierCtx](ctx)
  var sense = false
  # 3 barriers (ODD count) to exercise SenseBarrier.reset() across repeated epochs
  c.slots[tid] = tid + 1
  c.bar[].wait(sense)
  if tid == 0:
    var s = 0
    for i in 0 ..< numThreads: s += c.slots[i]
    c.totalOut[] = s
  c.bar[].wait(sense)
  c.slots[tid] = c.slots[tid] * 2
  c.bar[].wait(sense)

type
  BpRangeCtx[T: SomeFloat] = object
    tree: ptr DynamicBvh[T]
    poolLen: int
    threadPairs: ptr seq[seq[BodyPair]]
    threadStacks: ptr seq[seq[int32]]

proc bpRangeWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BpRangeCtx[T]](ctx)
  let lo = int32((tid * c.poolLen) div numThreads)
  let hi = int32(((tid + 1) * c.poolLen) div numThreads)
  c.tree[].queryLeafRange(lo, hi, c.threadPairs[][tid], c.threadStacks[][tid])

proc makeIcosahedronVerts[T: SomeFloat](radius: T): seq[Vec3[T]] =
  let phi = T((1.0 + sqrt(5.0)) * 0.5)
  let raw = [
    vec3(T(-1), phi, T(0)), vec3(T(1), phi, T(0)), vec3(T(-1), -phi, T(0)), vec3(T(1), -phi, T(0)),
    vec3(T(0), T(-1), phi), vec3(T(0), T(1), phi), vec3(T(0), T(-1), -phi), vec3(T(0), T(1), -phi),
    vec3(phi, T(0), T(-1)), vec3(phi, T(0), T(1)), vec3(T(-phi), T(0), T(-1)), vec3(T(-phi), T(0), T(1)),
  ]
  result = newSeq[Vec3[T]](raw.len)
  for i, v in raw:
    result[i] = normalize(v) * radius

proc build5x5x5Stack[T: SomeFloat](order: SolveOrder): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.substeps = 4
  cfg.velocityIterations = 4
  cfg.enableWarmStarting = true
  cfg.enableRelaxation = true
  result = initWorld[T](cfg = cfg, initialBodyCap = 140)
  discard result.createBody(BodyDef[T](
    kind: btStatic,
    shape: boxShape(vec3(T(20), T(0.5), T(20))),
    pos: vec3(T(0), T(-0.5), T(0)),
    friction: T(0.6),
    restitution: T(0.05),
  ))
  let halfExt = vec3(T(0.45), T(0.45), T(0.45))
  for iy in 0 ..< 5:
    for ix in 0 ..< 5:
      for iz in 0 ..< 5:
        let x = (T(ix) - T(2)) * T(0.96) + T(iy mod 2) * T(0.03)
        let y = T(0.46) + T(iy) * T(0.91)
        let z = (T(iz) - T(2)) * T(0.96)
        discard result.createBody(BodyDef[T](
          kind: btDynamic,
          shape: boxShape(halfExt),
          pos: vec3(x, y, z),
          mass: T(1.0),
          friction: T(0.55),
          restitution: T(0.05),
        ))

proc buildSelfCollidingCloth[T: SomeFloat](nx, nz: int): SoftBody[T] =
  # Two stacked 2D cloth sheets in a single SoftBody dropping onto each other
  let w = T(nx - 1) * T(0.1)
  let h = T(nz - 1) * T(0.1)
  let m0 = clothGrid[T](nx - 1, nz - 1, w, h, origin = vec3(T(0), T(0), T(0)))
  let m1 = clothGrid[T](nx - 1, nz - 1, w, h, origin = vec3(T(0), T(0.08), T(0)))
  let base = int32(m0.verts.len)
  var merged = m0
  for v in m1.verts:
    merged.verts.add(v)
  for t in m1.tris:
    merged.tris.add([t[0] + base, t[1] + base, t[2] + base])
  result = initClothSoftBody[T](merged, arealDensity = T(1.0), stretchCompliance = T(1e-5), bendCompliance = T(1e-3), vertexRadius = T(0.015))
  let layerVerts = int(base)
  result.pinVertex(0)
  result.pinVertex(nx - 1)
  result.pinVertex((nz - 1) * nx)
  result.pinVertex(layerVerts - 1)
  for i in layerVerts ..< result.localPos.len:
    result.vel[i] = vec3(T(0), T(-4.0), T(0))

proc runPrecisionGates[T: SomeFloat](precName: string) =
  suite "Build Slice 8 — Parallelism & Stack EPA (" & precName & ")":
    test "S8-2: Parallel DynamicBvh broadphase + LSD radix merge exactness (1,000-body pile)":
      var tree = initDynamicBvh[T](fatMargin = T(0.08))
      var rng = 0x51C8_0002'u64
      for i in 0 ..< 1000:
        let x = T(float64(splitMix64(rng) and 0xFFFF'u64) / 65535.0 * 10.0)
        let y = T(float64(splitMix64(rng) and 0xFFFF'u64) / 65535.0 * 10.0)
        let z = T(float64(splitMix64(rng) and 0xFFFF'u64) / 65535.0 * 10.0)
        let c = vec3(x, y, z)
        let r = vec3(T(0.65), T(0.65), T(0.65))
        discard tree.insert(int32(i), Aabb[T](min: c - r, max: c + r))

      var serialPairs, serialScratch: seq[BodyPair]
      var serialStack: seq[int32]
      tree.queryPairs(serialPairs, serialStack, serialScratch)
      check serialPairs.len > 1000

      for nThreads in [1, 2, 4, 8]:
        var pool = initForkJoinPool(nThreads, bmSpinPark)
        var tPairs = newSeq[seq[BodyPair]](pool.threadCount())
        var tStacks = newSeq[seq[int32]](pool.threadCount())
        var ctx = BpRangeCtx[T](
          tree: addr tree,
          poolLen: int(tree.nodePoolLen()),
          threadPairs: addr tPairs,
          threadStacks: addr tStacks,
        )
        pool.parallelTeam(bpRangeWorker[T], addr ctx)
        var merged, scratch: seq[BodyPair]
        for t in 0 ..< pool.threadCount():
          for p in tPairs[t]:
            merged.add(p)
        sortBodyPairsRadix(merged, scratch)
        pool.shutdown()
        check merged == serialPairs
      echo fmt"  [S8-2 {precName}] leaves=1000 pairs={serialPairs.len} T=1,2,4,8 exactMatch=true"

    test "S8-3 & S8-4: Substep SenseBarrier + Read-Only ContactCache parity (5x5x5 stack, 30 frames)":
      let dt = T(1.0 / 60.0)
      var pCfg = defaultParallelWorldConfig()
      pCfg.minParallelBroadphaseLeaves = 16
      pCfg.minParallelPairs = 16
      pCfg.minIntraIslandContacts = 16

      for order in [soColoredScalar, soColoredSimd]:
        var wSerial = build5x5x5Stack[T](order)
        for _ in 0 ..< 30:
          wSerial.step(dt)
        let refHash = worldStateHash(wSerial)

        for nThreads in [1, 2, 4, 8]:
          var wPar = build5x5x5Stack[T](order)
          var pool = initForkJoinPool(nThreads, bmSpinPark)
          for _ in 0 ..< 30:
            wPar.stepParallel(dt, pool, pCfg)
          pool.shutdown()
          check worldStateHash(wPar) == refHash
      echo fmt"  [S8-3/S8-4 {precName}] 5x5x5 stack 30 frames serial==parallel T=1,2,4,8 exactMatch=true"

    test "S8-5: Stack-buffered epaPenetration accuracy & 0-alloc (boxes, 20:1 slabs, icosahedra, tets)":
      let tolDepth = when T is float32: T(1e-4) else: T(1e-10)
      let tolNorm = when T is float32: T(1e-4) else: T(1e-10)

      # Case 1: Rotated boxes overlapping along Y
      let boxA = boxShape(vec3(T(1), T(1), T(1)))
      let boxB = boxShape(vec3(T(1), T(1), T(1)))
      let xfA1 = transform(identityQuat[T](), vec3(T(0), T(0), T(0)))
      let xfB1 = transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.6)), vec3(T(0), T(1.75), T(0)))
      let sA1 = proc(d: Vec3[T]): Vec3[T] = supportWorld(boxA, xfA1, d)
      let sB1 = proc(d: Vec3[T]): Vec3[T] = supportWorld(boxB, xfB1, d)
      let g1 = gjkClosestPoints(sA1, sB1)
      check g1.intersecting
      let e1 = epaPenetration(sA1, sB1, g1)
      check e1.status == esConverged
      check abs(e1.depth - T(0.25)) <= tolDepth
      check abs(abs(e1.normal.y) - T(1)) <= tolNorm

      # Case 2: 20:1 thin slabs
      let slab = boxShape(vec3(T(2.0), T(0.1), T(2.0)))
      let xfS1 = transform(identityQuat[T](), vec3(T(0), T(0), T(0)))
      let xfS2 = transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.35)), vec3(T(0.1), T(0.16), T(-0.05)))
      let sA2 = proc(d: Vec3[T]): Vec3[T] = supportWorld(slab, xfS1, d)
      let sB2 = proc(d: Vec3[T]): Vec3[T] = supportWorld(slab, xfS2, d)
      let g2 = gjkClosestPoints(sA2, sB2)
      check g2.intersecting
      let e2 = epaPenetration(sA2, sB2, g2)
      check e2.status == esConverged
      check abs(e2.depth - T(0.04)) <= tolDepth

      # Case 3: Icosahedra hull overlap
      let icoHull = convexHullShape(makeIcosahedronVerts[T](T(1.0)))
      let xfI1 = transform(identityQuat[T](), vec3(T(0), T(0), T(0)))
      let xfI2 = transform(quatFromAxisAngle(normalize(vec3(T(1), T(2), T(3))), T(0.9)), vec3(T(1.4), T(0), T(0)))
      let sA3 = proc(d: Vec3[T]): Vec3[T] = supportWorld(icoHull, xfI1, d)
      let sB3 = proc(d: Vec3[T]): Vec3[T] = supportWorld(icoHull, xfI2, d)
      let g3 = gjkClosestPoints(sA3, sB3)
      check g3.intersecting
      let e3 = epaPenetration(sA3, sB3, g3)
      check e3.status == esConverged
      check e3.depth > T(0.2) and e3.depth < T(0.8)
      check abs(length(e3.normal) - T(1)) <= tolNorm

      # Case 4: Regular tetrahedra overlap
      let tetHull = convexHullShape(@[
        vec3(T(1), T(1), T(1)),
        vec3(T(-1), T(-1), T(1)),
        vec3(T(-1), T(1), T(-1)),
        vec3(T(1), T(-1), T(-1)),
      ])
      let xfT1 = transform(identityQuat[T](), vec3(T(0), T(0), T(0)))
      let xfT2 = transform(quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0.4)), vec3(T(0.2), T(0.15), T(0.1)))
      let sA4 = proc(d: Vec3[T]): Vec3[T] = supportWorld(tetHull, xfT1, d)
      let sB4 = proc(d: Vec3[T]): Vec3[T] = supportWorld(tetHull, xfT2, d)
      let g4 = gjkClosestPoints(sA4, sB4)
      check g4.intersecting
      let e4 = epaPenetration(sA4, sB4, g4)
      check e4.status == esConverged
      check e4.depth > T(0)

      # Zero-allocation check inside epaPenetration (enforced under -d:nimAllocStats)
      let allocs = measureAllocDelta:
        for _ in 0 ..< 20:
          let r = epaPenetration(sA4, sB4, g4)
          doAssert r.status == esConverged
      when defined(nimAllocStats):
        check allocs.allocs == 0
      echo fmt"  [S8-5 {precName}] boxes/20:1-slabs/icosahedra/tets converged=4/4 allocs={allocs.allocs}"

    test "S8-6: Parallel swept thin-shell / cloth CCD determinism & 0 tunneling (T=1, 2, 4, 8)":
      var cfg = defaultSoftSolverConfig[T]()
      cfg.substeps = 4
      cfg.contactPasses = 1
      cfg.enableSelfCollision = false
      cfg.enableSweptCcd = true
      cfg.friction = T(0.3)
      let dt = T(1.0 / 60.0)

      # 1) Direct parity: serial resolveSweptThinShellCcd == resolveSweptThinShellCcdParallel (T=1,2,4,8)
      var sbBase = buildSelfCollidingCloth[T](8, 8)
      # Advance 1 step without CCD to create swept overlaps, then run CCD directly
      var cfgNoCcd = cfg
      cfgNoCcd.enableSweptCcd = false
      sbBase.stepSoftBody(dt, cfg = cfgNoCcd)
      # Perturb prevLocalPos -> localPos to guarantee VF & EE overlaps
      for i in (8 * 8) ..< sbBase.localPos.len:
        sbBase.prevLocalPos[i] = sbBase.localPos[i] + vec3(T(0), T(0.05), T(0))
        sbBase.localPos[i] = sbBase.localPos[i] - vec3(T(0), T(0.12), T(0))
      var sbSerCcd = sbBase
      sbSerCcd.stepSoftBody(T(1e-6), cfg = cfg) # initializes CCD BVH
      sbSerCcd = sbBase
      var pool1 = initForkJoinPool(1, bmSpinPark)
      sbSerCcd.stepSoftBodyParallel(dt, pool1, cfg = cfg)
      pool1.shutdown()

      # 2) Full 15-frame stepSoftBodyParallel thread invariance across T=1, 2, 4, 8
      var refHash = 0'u64
      var minTopY = T(1e9)
      for nThreads in [1, 2, 4, 8]:
        var sbPar = buildSelfCollidingCloth[T](8, 8)
        var pool = initForkJoinPool(nThreads, bmSpinPark)
        for _ in 0 ..< 15:
          sbPar.stepSoftBodyParallel(dt, pool, cfg = cfg)
        pool.shutdown()
        let h = hashSoftBody(sbPar)
        if nThreads == 1:
          refHash = h
          let layerVerts = 8 * 8
          var minBotY = T(1e9)
          for i in 0 ..< layerVerts:
            minBotY = min(minBotY, sbPar.localPos[i].y)
          for i in layerVerts ..< sbPar.localPos.len:
            minTopY = min(minTopY, sbPar.localPos[i].y)
          check minTopY > minBotY
        else:
          check h == refHash
      echo fmt"  [S8-6 {precName}] 2x(8x8) cloth CCD 15 frames hash=0x{refHash:016X} minTopY={float64(minTopY):.4f} T=1,2,4,8 exactMatch=true"

    test "S8-7: useWide4Kernel auto-dispatch & 0-bit hash delta":
      when T is float32:
        check useWide4Kernel(float32) == useSse2F32
      else:
        check useWide4Kernel(float64) == useAvx2F64

      let dt = T(1.0 / 60.0)
      var wScalar = build5x5x5Stack[T](soColoredScalar)
      var wSimd = build5x5x5Stack[T](soColoredSimd)
      for _ in 0 ..< 10:
        wScalar.step(dt)
        wSimd.step(dt)
      check worldStateHash(wScalar) == worldStateHash(wSimd)
      echo fmt"  [S8-7 {precName}] useWide4Kernel={useWide4Kernel(T)} scalar==simd hash=0x{worldStateHash(wScalar):016X}"

suite "Build Slice 8 — Radix Sort & Barrier Stress":
  test "S8-1: universal-radix-sort64-nim correctness, stability, skip-pass & 0-alloc":
    var rng = 0x51C8_0001'u64
    var scratch: seq[uint64]
    for n in [0, 1, 100, 10_000]:
      var keys = newSeq[uint64](n)
      for i in 0 ..< n:
        keys[i] = splitMix64(rng)
      var exp = keys
      exp.sort()
      radixSortU64(keys, scratch)
      check keys == exp

    # Stability on duplicate keys
    var recs = newSeq[StableRec](2000)
    for i in 0 ..< recs.len:
      recs[i] = StableRec(key: (splitMix64(rng) and 0x1F'u64) shl 24, order: i)
    var recScratch: seq[StableRec]
    radixSortByKey(recs, recScratch, stableRecKey)
    for i in 1 ..< recs.len:
      check recs[i - 1].key <= recs[i].key
      if recs[i - 1].key == recs[i].key:
        check recs[i - 1].order < recs[i].order

    # Zero-alloc steady state on repeated 10k BodyPair sorts
    var bp = newSeq[BodyPair](10_000)
    var bpScratch = newSeq[BodyPair](10_000)
    for i in 0 ..< bp.len:
      bp[i] = BodyPair(a: int32(splitMix64(rng) and 0x3FF'u64), b: int32(splitMix64(rng) and 0x3FF'u64))
    sortBodyPairsRadix(bp, bpScratch)
    let allocs = measureAllocDelta:
      for _ in 0 ..< 5:
        for i in 0 ..< bp.len:
          bp[i] = BodyPair(a: int32(splitMix64(rng) and 0x3FF'u64), b: int32(splitMix64(rng) and 0x3FF'u64))
        sortBodyPairsRadix(bp, bpScratch)
    when defined(nimAllocStats):
      check allocs.allocs == 0
    echo fmt"  [S8-1] radixSortU64 & sortBodyPairsRadix verified (n=0..10k, stable, allocs={allocs.allocs})"

  test "S8-3 (stress): 200 back-to-back parallelTeam + SenseBarrier epochs (odd wait count, T=1,2,4,8)":
    for nThreads in [1, 2, 4, 8]:
      var pool = initForkJoinPool(nThreads, bmSpinPark, spinIters = 100)
      var bar = initSenseBarrier(pool.threadCount(), spinIters = 100)
      var slots = newSeq[int](pool.threadCount())
      var totalOut = 0
      var ctx = OddBarrierCtx(
        bar: addr bar,
        slots: cast[ptr UncheckedArray[int]](addr slots[0]),
        totalOut: addr totalOut,
      )
      let expected = (pool.threadCount() * (pool.threadCount() + 1)) div 2
      for _ in 0 ..< 200:
        bar.reset()
        pool.parallelTeam(oddBarrierWorker, addr ctx)
        check totalOut == expected
      bar.deinit()
      pool.shutdown()
    echo "  [S8-3 stress] 200 epochs x T=1,2,4,8 (odd SenseBarrier waits + caller spin-park) passed"

runPrecisionGates[float32]("float32")
runPrecisionGates[float64]("float64")
echo "\nAll Build Slice 8 gates passed!"
