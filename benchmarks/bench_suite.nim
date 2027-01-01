## Standard 6-scene reproducible benchmark & allocation-audit suite for nim-physics.
##
## Scenes:
##   1. rigid_pyramid        — 10-layer (55b) and 15-layer (120b) box pyramids
##   2. rigid_ragdoll_islands — 8x6 articulated ragdoll chains (48b, 40j) & 8x6 pyramids (168b) across T=1,2,4,8
##   3. bvh_scaling          — DynamicBvh update + queryPairs at N=256, 1024, 4096
##   4. soft_snh_cube        — Coupled 2x2 SNH tet cube (n=3, n=5 serial; n=12 parallel T=1,2,4,8)
##   5. cloth_self_collision — 16x16 & 24x24 cloth with dihedral bend + SpatialHash3D self-collision
##   6. fields_yoshida4      — 1,000 particles under 4th-order symplectic Yoshida4 conservative field
##   (+ later slices, e.g. granular_pour — Slice 64 Hertz-Mindlin DEM pour with rigid coupling,
##    eulerian_smoke_32 — Slice 66 32^3 MAC-grid smoke around a kinematic box)
##    eulerian_two_way_32 — Slice 68 32^3 water tank with 3 two-way coupled spheres
##    eulerian_free_surface_32 — Slice 70 32^3 free-surface tank with 3 two-way coupled spheres
##    cfd_dem_bed — Slice 80 288 grains settling through water, unresolved CFD-DEM on an 8x16x8 MAC grid
##    tendon_world — Slice 74 100 wrapped tendons with dynamic sphere and cylinder obstacles
##    free_surface_resting — Slice 75 resting-mode free-surface tank with a heavy cube on the floor
##    hydroelastic_stack — Slice 76 10-box hydroelastic stack (compliant / rigid-material) + 50 compliant spheres

import std/[math, monotimes, os, strutils, strformat, times]
import ../src/nim_physics
import cg/universal_marine_propulsion3d_nim/src/marine_propulsion3d_lib as mpProp
import ../src/nim_physics/fields/propulsion
import ./bench_harness
import ./bench_alloc_gate
import ./tendon_world

type
  BenchRecord = object
    name: string
    prec: string
    threads: int
    stats: BenchStats
    allocsPerStep: float64
    hashHex: string
    audit: AllocAudit
    measured: bool

template benchWarmup(opt: BenchCliOptions; warm: var AllocAudit; count: int; body: untyped) =
  if opt.isStrict:
    auditWarmup(warm, count):
      body
  else:
    block:
      body

template benchMeasure(opt: BenchCliOptions; delta: var AllocDelta; audit: var AllocAudit; count: int; body: untyped) =
  if opt.isStrict:
    auditWindow(audit, count):
      body
    delta = AllocDelta(allocs: audit.allocs, deallocs: audit.deallocs)
  else:
    delta = measureAllocDelta:
      body

func attachAudit(opt: BenchCliOptions; r: BenchRecord; audit, warm: AllocAudit): BenchRecord =
  result = r
  if opt.isStrict:
    result.audit = audit
    result.audit.warmupSteps = warm.warmupSteps
    result.audit.warmupAllocs = warm.warmupAllocs
    result.audit.warmupDeallocs = warm.warmupDeallocs
    result.measured = true

proc emitRecord(records: var seq[BenchRecord]; r: BenchRecord) =
  records.add(r)
  echo formatMarkdownRow(
    r.name & " (T=" & $r.threads & ")",
    r.prec,
    r.stats,
    r.allocsPerStep,
    r.hashHex,
  )

# --- Scene Builders ---

proc buildPyramidWorld[T: SomeFloat](layers: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  result = initWorld[T](cfg = cfg, initialBodyCap = layers * (layers + 1) div 2 + 4)

  var gDef = defaultBodyDef[T](boxShape(vec3(T(50), T(1), T(50))), btStatic)
  gDef.pos = vec3(T(0), T(-1), T(0))
  gDef.friction = T(0.6)
  discard result.createBody(gDef)

  let hx = T(0.5)
  let cubeShape = boxShape(vec3(hx, hx, hx))
  for row in 0 ..< layers:
    let count = layers - row
    let y = hx + T(row) * (T(2) * hx)
    let xStart = -T(count - 1) * (hx * T(1.05))
    for col in 0 ..< count:
      var def = defaultBodyDef[T](cubeShape, btDynamic, mass = T(1))
      def.pos = vec3(xStart + T(col) * (T(2.1) * hx), y, T(0))
      def.friction = T(0.6)
      discard result.createBody(def)

proc buildMultiIslandPyramids[T: SomeFloat](numIslands, layers: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  let perIsl = layers * (layers + 1) div 2
  result = initWorld[T](cfg = cfg, initialBodyCap = numIslands * perIsl + 4)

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

proc buildMultiIslandRagdolls[T: SomeFloat](numChains, linksPerChain: int): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  let nBodies = numChains * linksPerChain + 4
  result = initWorld[T](cfg = cfg, initialBodyCap = nBodies)
  result.reserveScratch(nBodies, nBodies * 8, nBodies * 8)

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

# --- Benchmark Runners ---

proc runRigidPyramid[T: SomeFloat](
  precName: string;
  layers: int;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
) =
  var w = buildPyramidWorld[T](layers)
  let dt = T(1.0 / 60.0)
  var benchWarm138 = initAllocAudit()
  var benchAudit138 = initAllocAudit()
  benchWarmup(opt, benchWarm138, opt.warmup):
    for _ in 0 ..< opt.warmup:
      w.step(dt)

  var samples = newSeq[float64](opt.frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit138, opt.frames):
    for f in 0 ..< opt.frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
  let stats = computeBenchStats(samples)
  let hHex = toHex(worldStateHash(w), 16)
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "rigid_pyramid_" & $layers,
    prec: precName,
    threads: 1,
    stats: stats,
    allocsPerStep: allocPerStep,
    hashHex: hHex,
  ), benchAudit138, benchWarm138))

proc runRigidMultiIsland[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  let dt = T(1.0 / 60.0)
  let tCounts = selectedThreadCounts(opt)

  # 1) 8x6 Pyramids (168 bodies)
  var refHashPyr = 0'u64
  block:
    var wSer = buildMultiIslandPyramids[T](8, 6)
    for _ in 0 ..< opt.warmup:
      wSer.step(dt)
    for _ in 0 ..< opt.frames:
      wSer.step(dt)
    refHashPyr = worldStateHash(wSer)

  for t in tCounts:
    var w = buildMultiIslandPyramids[T](8, 6)
    var pool = initForkJoinPool(t, bmSpinPark)
    var benchWarm182 = initAllocAudit()
    var benchAudit182 = initAllocAudit()
    benchWarmup(opt, benchWarm182, opt.warmup):
      for _ in 0 ..< opt.warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](opt.frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit182, opt.frames):
      for f in 0 ..< opt.frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    pool.shutdown()

    let hVal = worldStateHash(w)
    if opt.validateHashes and hVal != refHashPyr:
      echo "HASH MISMATCH rigid_pyramids_8x6 ", precName, " T=", t,
           " got=", toHex(hVal, 16), " expected=", toHex(refHashPyr, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "rigid_pyramids_8x6",
      prec: precName,
      threads: t,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(hVal, 16),
    ), benchAudit182, benchWarm182))

  # 2) 8x6 Ragdolls (48 bodies, 40 joints)
  var refHashRag = 0'u64
  block:
    var wSer = buildMultiIslandRagdolls[T](8, 6)
    for _ in 0 ..< opt.warmup:
      wSer.step(dt)
    for _ in 0 ..< opt.frames:
      wSer.step(dt)
    refHashRag = worldStateHash(wSer)

  for t in tCounts:
    var w = buildMultiIslandRagdolls[T](8, 6)
    var pool = initForkJoinPool(t, bmSpinPark)
    var benchWarm221 = initAllocAudit()
    var benchAudit221 = initAllocAudit()
    benchWarmup(opt, benchWarm221, opt.warmup):
      for _ in 0 ..< opt.warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](opt.frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit221, opt.frames):
      for f in 0 ..< opt.frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    pool.shutdown()

    let hVal = worldStateHash(w)
    if opt.validateHashes and hVal != refHashRag:
      echo "HASH MISMATCH rigid_ragdolls_8x6 ", precName, " T=", t,
           " got=", toHex(hVal, 16), " expected=", toHex(refHashRag, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "rigid_ragdolls_8x6",
      prec: precName,
      threads: t,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(hVal, 16),
    ), benchAudit221, benchWarm221))

proc runBvhScaling[T: SomeFloat](
  precName: string;
  nBodies: int;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
) =
  var tree = initDynamicBvh[T](nBodies * 2)
  var proxies = newSeq[ProxyId](nBodies)
  var pos = newSeq[Vec3[T]](nBodies)
  var vel = newSeq[Vec3[T]](nBodies)
  let side = int(ceil(pow(float64(nBodies), 1.0 / 3.0)))
  for i in 0 ..< nBodies:
    let ix = i mod side
    let iy = (i div side) mod side
    let iz = i div (side * side)
    pos[i] = vec3(T(ix) * T(1.8), T(iy) * T(1.8), T(iz) * T(1.8))
    let ph = float64(i) * 0.37
    vel[i] = vec3(T(sin(ph) * 0.5), T(cos(ph * 1.3) * 0.5), T(sin(ph * 0.7) * 0.5))
    let ab = Aabb[T](min: pos[i] - vec3(T(0.5), T(0.5), T(0.5)), max: pos[i] + vec3(T(0.5), T(0.5), T(0.5)))
    proxies[i] = tree.insert(int32(i), ab)

  var pairs = newSeqOfCap[BodyPair](nBodies * 4)
  var pairScratch = newSeqOfCap[BodyPair](nBodies * 4)
  var stack = newSeqOfCap[int32](128)
  let dt = T(1.0 / 60.0)

  var benchWarm280 = initAllocAudit()
  var benchAudit280 = initAllocAudit()
  benchWarmup(opt, benchWarm280, opt.warmup):
    for _ in 0 ..< opt.warmup:
      for i in 0 ..< nBodies:
        let d = vel[i] * dt
        pos[i] = pos[i] + d
        let ab = Aabb[T](min: pos[i] - vec3(T(0.5), T(0.5), T(0.5)), max: pos[i] + vec3(T(0.5), T(0.5), T(0.5)))
        discard tree.update(proxies[i], ab, d)
      tree.queryPairs(pairs, stack, pairScratch)

  var samples = newSeq[float64](opt.frames)
  var pairCountAcc = 0'u64
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit280, opt.frames):
    for f in 0 ..< opt.frames:
      let t0 = getMonoTime()
      for i in 0 ..< nBodies:
        let d = vel[i] * dt
        pos[i] = pos[i] + d
        let ab = Aabb[T](min: pos[i] - vec3(T(0.5), T(0.5), T(0.5)), max: pos[i] + vec3(T(0.5), T(0.5), T(0.5)))
        discard tree.update(proxies[i], ab, d)
      tree.queryPairs(pairs, stack, pairScratch)
      let t1 = getMonoTime()
      samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
      pairCountAcc += uint64(pairs.len)

  var h = initStateHasher()
  h.updateUint64(pairCountAcc)
  for i in 0 ..< min(16, pairs.len):
    h.updateUint64(uint64(pairs[i].a))
    h.updateUint64(uint64(pairs[i].b))
  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "bvh_scaling_" & $nBodies,
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(h.finish(), 16),
  ), benchAudit280, benchWarm280))

proc runSoftCube[T: SomeFloat](
  precName: string;
  nDiv: int;
  parallelSweep: bool;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  let dt = T(1.0 / 60.0)
  let planes = @[softPlane[T](vec3(T(0), T(1), T(0)), T(0), T(0.5))]
  var cfg = defaultSoftSolverConfig[T]()
  cfg.substeps = 6
  cfg.contactPasses = 1

  if not parallelSweep:
    let mesh = boxTetMesh[T](nDiv, nDiv, nDiv, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.6), T(0)))
    var sb = initTetSoftBody[T](mesh, T(1000), T(50_000), T(0.35))
    var benchWarm328 = initAllocAudit()
    var benchAudit328 = initAllocAudit()
    benchWarmup(opt, benchWarm328, opt.warmup):
      for _ in 0 ..< opt.warmup:
        sb.stepSoftBody(dt, planes = planes, cfg = cfg)
    var samples = newSeq[float64](opt.frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit328, opt.frames):
      for f in 0 ..< opt.frames:
        let t0 = getMonoTime()
        sb.stepSoftBody(dt, planes = planes, cfg = cfg)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "soft_snh_cube_n" & $nDiv,
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(hashSoftBody(sb), 16),
    ), benchAudit328, benchWarm328))
  else:
    let tCounts = selectedThreadCounts(opt)
    var refHash = 0'u64
    var hasRef = false
    let framesPar = if opt.isStrict: opt.frames else: min(opt.frames, 20)
    let warmupPar = if opt.isStrict: opt.warmup else: min(opt.warmup, 5)
    for t in tCounts:
      let mesh = boxTetMesh[T](nDiv, nDiv, nDiv, vec3(T(1), T(1), T(1)), vec3(T(0), T(0.6), T(0)))
      var sb = initTetSoftBody[T](mesh, T(1000), T(50_000), T(0.35))
      sb.ensureColors()
      var pool = initForkJoinPool(t, bmSpinPark)
      var benchWarm357 = initAllocAudit()
      var benchAudit357 = initAllocAudit()
      benchWarmup(opt, benchWarm357, warmupPar):
        for _ in 0 ..< warmupPar:
          sb.stepSoftBodyParallel(dt, pool, planes = planes, cfg = cfg)
      var samples = newSeq[float64](framesPar)
      var allocs: AllocDelta
      benchMeasure(opt, allocs, benchAudit357, framesPar):
        for f in 0 ..< framesPar:
          let t0 = getMonoTime()
          sb.stepSoftBodyParallel(dt, pool, planes = planes, cfg = cfg)
          let t1 = getMonoTime()
          samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
      pool.shutdown()
      let hVal = hashSoftBody(sb)
      if not hasRef:
        refHash = hVal
        hasRef = true
      elif opt.validateHashes and hVal != refHash:
        echo "HASH MISMATCH soft_snh_cube_n", nDiv, " ", precName, " T=", t
        hashOk = false
      let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, framesPar)) else: -1.0
      emitRecord(records, attachAudit(opt, BenchRecord(
        name: "soft_snh_cube_n" & $nDiv & "_par",
        prec: precName,
        threads: t,
        stats: computeBenchStats(samples),
        allocsPerStep: allocPerStep,
        hashHex: toHex(hVal, 16),
      ), benchAudit357, benchWarm357))

proc runClothSelfCollision[T: SomeFloat](
  precName: string;
  gridN: int;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
) =
  let mesh = clothGrid[T](gridN, gridN, T(2.0), T(2.0), vec3(T(0), T(2.5), T(0)))
  var sb = initClothSoftBody[T](mesh, T(1.0), T(1e-5), T(1e-3), vertexRadius = T(0.03))
  sb.pinVertex(0)
  sb.pinVertex(gridN)
  var cfg = defaultSoftSolverConfig[T]()
  cfg.substeps = 6
  cfg.contactPasses = 1
  cfg.enableSelfCollision = true
  cfg.useDihedralBend = true
  let dt = T(1.0 / 60.0)

  var benchWarm401 = initAllocAudit()
  var benchAudit401 = initAllocAudit()
  benchWarmup(opt, benchWarm401, opt.warmup):
    for _ in 0 ..< opt.warmup:
      sb.stepSoftBody(dt, cfg = cfg)
  var samples = newSeq[float64](opt.frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit401, opt.frames):
    for f in 0 ..< opt.frames:
      let t0 = getMonoTime()
      sb.stepSoftBody(dt, cfg = cfg)
      let t1 = getMonoTime()
      samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "cloth_" & $gridN & "x" & $gridN & "_sh",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(hashSoftBody(sb), 16),
  ), benchAudit401, benchWarm401))

proc runFieldsYoshida4[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
) =
  const N = 1000
  var field = CompositeConservativeField[T](fields: @[
    pointGravityField[T](zeroVec3[T](), T(10.0), T(0.1)),
    harmonicWellField[T](vec3(T(1), T(0), T(0)), T(0.5)),
  ])
  var particles = newSeq[ParticleState[T]](N)
  for i in 0 ..< N:
    let a = float64(i) * 0.017
    particles[i] = ParticleState[T](
      x: vec3(T(2.0 * cos(a)), T(2.0 * sin(a)), T(0.2 * sin(a * 3.0))),
      v: vec3(T(-1.5 * sin(a)), T(1.5 * cos(a)), T(0.1)),
    )
  let dt = T(1.0 / 120.0)

  var benchWarm442 = initAllocAudit()
  var benchAudit442 = initAllocAudit()
  benchWarmup(opt, benchWarm442, opt.warmup):
    for _ in 0 ..< opt.warmup:
      for i in 0 ..< N:
        stepParticleYoshida4(particles[i], field, dt)

  var samples = newSeq[float64](opt.frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit442, opt.frames):
    for f in 0 ..< opt.frames:
      let t0 = getMonoTime()
      for i in 0 ..< N:
        stepParticleYoshida4(particles[i], field, dt)
      let t1 = getMonoTime()
      samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6

  var h = initStateHasher()
  for i in 0 ..< N:
    h.update(particles[i].x)
    h.update(particles[i].v)
  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "fields_yoshida4_1000",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(h.finish(), 16),
  ), benchAudit442, benchWarm442))


proc runSingleIslandPileSimd[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc makePile(order: SolveOrder): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.solveOrder = order
    cfg.enableSleeping = false
    cfg.substeps = 4
    cfg.velocityIterations = 2
    result = initWorld[T](cfg = cfg, initialBodyCap = 1004)
    var gDef = defaultBodyDef[T](boxShape(vec3(T(30), T(0.5), T(30))), kind = btStatic, pos = vec3(T(0), T(-0.5), T(0)))
    gDef.friction = T(0.6)
    discard result.createBody(gDef)
    let hx = T(0.25)
    let step = T(0.495)
    let off = -T(9) * step * T(0.5)
    for y in 0 ..< 10:
      for z in 0 ..< 10:
        for x in 0 ..< 10:
          var bd = defaultBodyDef[T](
            boxShape(vec3(hx, hx, hx)),
            kind = btDynamic,
            pos = vec3(off + T(x) * step, hx + T(y) * step, off + T(z) * step),
            mass = T(1.0),
          )
          bd.friction = T(0.5)
          bd.restitution = T(0.1)
          discard result.createBody(bd)

  let dt = T(1.0 / 60.0)
  var pCfg = defaultParallelWorldConfig()
  pCfg.minIntraIslandContacts = 64
  pCfg.minColorBucketParallel = 16
  let warmup = if opt.isStrict: opt.warmup else: min(opt.warmup, 5)
  let frames = if opt.isStrict: opt.frames else: min(opt.frames, 20)

  # Baseline: soColoredScalar T=1
  var refHash = 0'u64
  block:
    var w = makePile(soColoredScalar)
    var benchWarm511 = initAllocAudit()
    var benchAudit511 = initAllocAudit()
    benchWarmup(opt, benchWarm511, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit511, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = worldStateHash(w)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "single_island_pile_scalar",
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(refHash, 16),
    ), benchAudit511, benchWarm511))

  # Wide-4 SIMD across selected thread counts
  for nt in selectedThreadCounts(opt):
    var w = makePile(soColoredSimd)
    var pool = initForkJoinPool(nt)
    var benchWarm535 = initAllocAudit()
    var benchAudit535 = initAllocAudit()
    benchWarmup(opt, benchWarm535, warmup):
      for _ in 0 ..< warmup:
        if nt == 1: w.step(dt) else: w.stepParallel(dt, pool, pCfg)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit535, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        if nt == 1: w.step(dt) else: w.stepParallel(dt, pool, pCfg)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    pool.shutdown()
    let h = worldStateHash(w)
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH in single_island_pile_simd (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "single_island_pile_simd",
      prec: precName,
      threads: nt,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit535, benchWarm535))

proc runClothSweptCcd[T: SomeFloat](
  precName: string;
  nGrid: int;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
) =
  let cm = clothGrid[T](nGrid, nGrid, T(1.5), T(1.5), vec3(T(0), T(0.6), T(0)))
  var sb = initClothSoftBody(cm, T(0.5), T(0.0), T(1e-3), T(0.01))
  sb.pinVertex(0)
  sb.pinVertex(nGrid)
  var cfg = defaultSoftSolverConfig[T]()
  cfg.substeps = 4
  cfg.contactPasses = 1
  cfg.enableSweptCcd = true
  cfg.friction = T(0.4)
  let floorPl = [softPlane(vec3(T(0), T(1), T(0)), T(0))]
  let dt = T(1.0 / 60.0)
  let warmup = if opt.isStrict: opt.warmup else: min(opt.warmup, 5)
  let frames = if opt.isStrict: opt.frames else: min(opt.frames, 25)

  var benchWarm580 = initAllocAudit()
  var benchAudit580 = initAllocAudit()
  benchWarmup(opt, benchWarm580, warmup):
    for _ in 0 ..< warmup:
      stepSoftBody(sb, dt, planes = floorPl, cfg = cfg)

  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit580, frames):
    for f in 0 ..< frames:
      let t0 = getMonoTime()
      stepSoftBody(sb, dt, planes = floorPl, cfg = cfg)
      let t1 = getMonoTime()
      samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "cloth_swept_ccd_" & $nGrid & "x" & $nGrid,
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(hashSoftBody(sb), 16),
  ), benchAudit580, benchWarm580))

proc runClothSweptCcdPar[T: SomeFloat](
  precName: string;
  nGrid: int;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  var cfg = defaultSoftSolverConfig[T]()
  cfg.substeps = 4
  cfg.contactPasses = 1
  cfg.enableSweptCcd = true
  cfg.friction = T(0.4)
  let floorPl = [softPlane(vec3(T(0), T(1), T(0)), T(0))]
  let dt = T(1.0 / 60.0)
  let warmup = if opt.isStrict: opt.warmup else: min(opt.warmup, 5)
  let frames = if opt.isStrict: opt.frames else: min(opt.frames, 20)

  var refHash = 0'u64
  for t in [1, 2, 4, 8]:
    let cm = clothGrid[T](nGrid, nGrid, T(2.0), T(2.0), vec3(T(0), T(0.6), T(0)))
    var sb = initClothSoftBody(cm, T(0.5), T(0.0), T(1e-3), T(0.01))
    sb.pinVertex(0)
    sb.pinVertex(nGrid)
    var pool = initForkJoinPool(t)
    var benchWarm624 = initAllocAudit()
    var benchAudit624 = initAllocAudit()
    benchWarmup(opt, benchWarm624, warmup):
      for _ in 0 ..< warmup:
        stepSoftBodyParallel(sb, dt, pool, planes = floorPl, cfg = cfg, minParallelBucket = 32)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit624, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        stepSoftBodyParallel(sb, dt, pool, planes = floorPl, cfg = cfg, minParallelBucket = 32)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = hashSoftBody(sb)
    pool.shutdown()
    if t == 1:
      refHash = h
    elif opt.validateHashes and h != refHash:
      hashOk = false
      echo "HASH MISMATCH cloth_swept_ccd_par ", precName, " T=", t,
           " expected=", toHex(refHash, 16), " got=", toHex(h, 16)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "cloth_swept_ccd_par_" & $nGrid & "x" & $nGrid,
      prec: precName,
      threads: t,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit624, benchWarm624))

proc runTerrainHeightFieldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
) =
  var cfg = defaultSolverConfig[T]()
  cfg.enableSleeping = false
  let nBoxes = 16
  var w = initWorld[T](cfg = cfg, initialBodyCap = nBoxes + 4)
  w.reserveScratch(nBoxes + 4, (nBoxes + 4) * 8, (nBoxes + 4) * 8)

  let nx = 33
  let nz = 33
  var heights = newSeq[T](nx * nz)
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      let x = T(ix) * T(0.5) - T(8.0)
      let z = T(iz) * T(0.5) - T(8.0)
      heights[iz * nx + ix] = T(0.25) * sin(x * T(0.5)) * cos(z * T(0.5))
  let hf = initHeightField(nx, nz, T(0.5), T(0.5), heights, vec3(T(-8), T(0), T(-8)))
  discard w.createHeightFieldBody(hf)

  let boxS = boxShape(vec3(T(0.4), T(0.4), T(0.4)))
  for i in 0 ..< nBoxes:
    let gx = T(i mod 4) * T(1.5) - T(2.25)
    let gz = T(i div 4) * T(1.5) - T(2.25)
    var def = defaultBodyDef[T](boxS, btDynamic, pos = vec3(gx, T(1.2), gz), mass = T(1))
    discard w.createBody(def)

  let dt = T(1.0 / 60.0)
  var benchWarm682 = initAllocAudit()
  var benchAudit682 = initAllocAudit()
  benchWarmup(opt, benchWarm682, max(opt.warmup, 25)):
    for _ in 0 ..< max(opt.warmup, 25):
      w.step(dt)

  var samples = newSeq[float64](opt.frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit682, opt.frames):
    for f in 0 ..< opt.frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, opt.frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "terrain_heightfield_16b",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(worldStateHash(w), 16),
  ), benchAudit682, benchWarm682))

proc runCompoundTablesBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildTablesWorld(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.substeps = 4
    result = initWorld[T](cfg = cfg, initialBodyCap = 16)
    result.reserveScratch(16, 128, 128)
    discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(50), T(1), T(50))), btStatic, pos = vec3(T(0), T(-1), T(0))))
    var inputs: seq[CompoundChildInput[T]] = @[
      compoundChildInput(boxShape(vec3(T(1.0), T(0.1), T(1.0))), transform(identityQuat[T](), vec3(T(0), T(1.1), T(0))), T(4.0)),
      compoundChildInput(boxShape(vec3(T(0.1), T(0.5), T(0.1))), transform(identityQuat[T](), vec3(T(-0.8), T(0.5), T(-0.8))), T(1.0)),
      compoundChildInput(boxShape(vec3(T(0.1), T(0.5), T(0.1))), transform(identityQuat[T](), vec3(T( 0.8), T(0.5), T(-0.8))), T(1.0)),
      compoundChildInput(boxShape(vec3(T(0.1), T(0.5), T(0.1))), transform(identityQuat[T](), vec3(T(-0.8), T(0.5), T( 0.8))), T(1.0)),
      compoundChildInput(boxShape(vec3(T(0.1), T(0.5), T(0.1))), transform(identityQuat[T](), vec3(T( 0.8), T(0.5), T( 0.8))), T(1.0)),
    ]
    let table = buildCompoundShape(inputs, recenterToCom = true)
    for k in 0 ..< 8:
      let x = T(k mod 4) * T(3.0) - T(4.5)
      let z = T(k div 4) * T(3.0) - T(1.5)
      discard result.createCompoundBody(table, btDynamic, authoringPos = vec3(x, T(0.05), z), friction = T(0.6))

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames
  var refHash = 0'u64

  # Serial baseline
  block:
    var w = buildTablesWorld()
    var benchWarm736 = initAllocAudit()
    var benchAudit736 = initAllocAudit()
    benchWarmup(opt, benchWarm736, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit736, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = worldStateHash(w)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "compound_tables_8",
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(refHash, 16),
    ), benchAudit736, benchWarm736))

  # Parallel T=1..8 hash check
  for nt in selectedThreadCounts(opt):
    var w = buildTablesWorld()
    var pool = initForkJoinPool(nt)
    var benchWarm760 = initAllocAudit()
    var benchAudit760 = initAllocAudit()
    benchWarmup(opt, benchWarm760, warmup):
      for _ in 0 ..< warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit760, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = worldStateHash(w)
    pool.shutdown()
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH compound_tables_8 (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "compound_tables_8_par",
      prec: precName,
      threads: nt,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit760, benchWarm760))


proc buildBenchRagdoll[T: SomeFloat](basePos: Vec3[T]): Articulation[T] =
  proc bInertia(mass, hx, hy, hz: T): Mat3[T] =
    let sx = T(2) * hx; let sy = T(2) * hy; let sz = T(2) * hz
    mat3FromColumns(
      vec3(mass * (sy * sy + sz * sz) / T(12), T(0), T(0)),
      vec3(T(0), mass * (sx * sx + sz * sz) / T(12), T(0)),
      vec3(T(0), T(0), mass * (sx * sx + sy * sy) / T(12)),
    )
  result = initArticulation[T](floatingBase = true, basePos = basePos, baseRot = identityQuat[T]())
  var torso = defaultArtLinkDef[T](-1'i32, ajFixed, T(8.0), bInertia(T(8.0), T(0.18), T(0.28), T(0.12)))
  torso.hasCollider = true; torso.shape = boxShape(vec3(T(0.18), T(0.28), T(0.12))); torso.friction = T(0.6)
  let iTorso = result.addLink(torso)

  var head = defaultArtLinkDef[T](iTorso, ajSpherical, T(2.5), bInertia(T(2.5), T(0.11), T(0.11), T(0.11)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.30), T(0))), com = vec3(T(0), T(0.12), T(0)))
  head.damping = T(0.5); head.armature = T(0.01)
  head.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(0.7), swingLimitZ: T(0.6), twistLower: T(-0.8), twistUpper: T(0.8), baumgarte: T(0.2))
  head.hasCollider = true; head.shape = sphereShape(T(0.11)); head.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(0.12), T(0))); head.friction = T(0.5)
  discard result.addLink(head)

  var lArm = defaultArtLinkDef[T](iTorso, ajSpherical, T(2.0), bInertia(T(2.0), T(0.15), T(0.06), T(0.06)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.22), T(0.20), T(0))), com = vec3(T(-0.15), T(0), T(0)))
  lArm.damping = T(0.4); lArm.armature = T(0.01)
  lArm.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(1.1), swingLimitZ: T(1.0), twistLower: T(-1.0), twistUpper: T(1.0), baumgarte: T(0.2))
  lArm.hasCollider = true; lArm.shape = boxShape(vec3(T(0.14), T(0.055), T(0.055))); lArm.colliderOffset = transform(identityQuat[T](), vec3(T(-0.15), T(0), T(0))); lArm.friction = T(0.6)
  let iLArm = result.addLink(lArm)

  var lFore = defaultArtLinkDef[T](iLArm, ajRevolute, T(1.5), bInertia(T(1.5), T(0.14), T(0.05), T(0.05)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.30), T(0), T(0))), axis = vec3(T(0), T(0), T(1)), com = vec3(T(-0.14), T(0), T(0)))
  lFore.damping = T(0.3); lFore.armature = T(0.01)
  lFore.limit = ArtLimitConfig[T](enabled: true, lower: T(-0.1), upper: T(2.2), baumgarte: T(0.2))
  lFore.hasCollider = true; lFore.shape = boxShape(vec3(T(0.13), T(0.05), T(0.05))); lFore.colliderOffset = transform(identityQuat[T](), vec3(T(-0.14), T(0), T(0))); lFore.friction = T(0.6)
  discard result.addLink(lFore)

  var rArm = defaultArtLinkDef[T](iTorso, ajSpherical, T(2.0), bInertia(T(2.0), T(0.15), T(0.06), T(0.06)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.22), T(0.20), T(0))), com = vec3(T(0.15), T(0), T(0)))
  rArm.damping = T(0.4); rArm.armature = T(0.01)
  rArm.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(1.1), swingLimitZ: T(1.0), twistLower: T(-1.0), twistUpper: T(1.0), baumgarte: T(0.2))
  rArm.hasCollider = true; rArm.shape = boxShape(vec3(T(0.14), T(0.055), T(0.055))); rArm.colliderOffset = transform(identityQuat[T](), vec3(T(0.15), T(0), T(0))); rArm.friction = T(0.6)
  discard result.addLink(rArm)

  var lThigh = defaultArtLinkDef[T](iTorso, ajSpherical, T(3.5), bInertia(T(3.5), T(0.07), T(0.18), T(0.07)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.10), T(-0.30), T(0))), com = vec3(T(0), T(-0.18), T(0)))
  lThigh.damping = T(0.5); lThigh.armature = T(0.01)
  lThigh.limit = ArtLimitConfig[T](enabled: true, swingLimitY: T(1.0), swingLimitZ: T(0.9), twistLower: T(-0.7), twistUpper: T(0.7), baumgarte: T(0.2))
  lThigh.hasCollider = true; lThigh.shape = boxShape(vec3(T(0.065), T(0.17), T(0.065))); lThigh.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(-0.18), T(0))); lThigh.friction = T(0.6)
  let iLThigh = result.addLink(lThigh)

  var lShin = defaultArtLinkDef[T](iLThigh, ajRevolute, T(2.5), bInertia(T(2.5), T(0.06), T(0.18), T(0.06)),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.36), T(0))), axis = vec3(T(1), T(0), T(0)), com = vec3(T(0), T(-0.18), T(0)))
  lShin.damping = T(0.4); lShin.armature = T(0.01)
  lShin.limit = ArtLimitConfig[T](enabled: true, lower: T(-2.1), upper: T(0.05), baumgarte: T(0.2))
  lShin.hasCollider = true; lShin.shape = boxShape(vec3(T(0.055), T(0.17), T(0.055))); lShin.colliderOffset = transform(identityQuat[T](), vec3(T(0), T(-0.18), T(0))); lShin.friction = T(0.6)
  discard result.addLink(lShin)
  result.finalizeArticulation()

proc runArticulationRagdollsBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildRagdollsWorld(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.substeps = 4
    result = initWorld[T](cfg = cfg, initialBodyCap = 32)
    result.reserveScratch(32, 256, 512)
    var fl = defaultBodyDef[T](boxShape(vec3(T(50), T(1), T(50))), btStatic, pos = vec3(T(0), T(-1), T(0))); fl.friction = T(0.6); discard result.createBody(fl)
    for k in 0 ..< 8:
      let x = T(k mod 4) * T(2.5) - T(3.75)
      let z = T(k div 4) * T(2.5) - T(1.25)
      var bx = defaultBodyDef[T](boxShape(vec3(T(0.25), T(0.25), T(0.25))), btDynamic,
        pos = vec3(x + T(0.45), T(0.25), z), mass = T(1.5)); bx.friction = T(0.6); discard result.createBody(bx)
      discard result.addArticulation(buildBenchRagdoll[T](vec3(x, T(1.15), z)))

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames
  var refHash = 0'u64

  block:
    var w = buildRagdollsWorld()
    var benchWarm868 = initAllocAudit()
    var benchAudit868 = initAllocAudit()
    benchWarmup(opt, benchWarm868, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit868, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = worldStateHash(w)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "articulation_ragdolls_8",
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(refHash, 16),
    ), benchAudit868, benchWarm868))

  for nt in selectedThreadCounts(opt):
    var w = buildRagdollsWorld()
    var pool = initForkJoinPool(nt)
    var benchWarm891 = initAllocAudit()
    var benchAudit891 = initAllocAudit()
    benchWarmup(opt, benchWarm891, warmup):
      for _ in 0 ..< warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit891, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = worldStateHash(w)
    pool.shutdown()
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH articulation_ragdolls_8 (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "articulation_ragdolls_8_par",
      prec: precName,
      threads: nt,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit891, benchWarm891))

proc runRotationalCcdBladesBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildBladesWorld(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.substeps = 4
    result = initWorld[T](cfg = cfg, initialBodyCap = 64)
    result.reserveScratch(64, 512, 1024)
    # Static tessellated trimesh basin (floor + 4 walls)
    let verts = @[
      vec3(T(-8), T(0), T(-8)), vec3(T(8), T(0), T(-8)),
      vec3(T(8), T(0), T(8)), vec3(T(-8), T(0), T(8)),
      vec3(T(-8), T(6), T(-8)), vec3(T(8), T(6), T(-8)),
      vec3(T(8), T(6), T(8)), vec3(T(-8), T(6), T(8)),
    ]
    let tris = @[
      [0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32], # floor
      [0'i32, 1'i32, 5'i32], [0'i32, 5'i32, 4'i32], # -z wall
      [2'i32, 3'i32, 7'i32], [2'i32, 7'i32, 6'i32], # +z wall
      [1'i32, 2'i32, 6'i32], [1'i32, 6'i32, 5'i32], # +x wall
      [3'i32, 0'i32, 4'i32], [3'i32, 4'i32, 7'i32], # -x wall
    ]
    discard result.createStaticTriMeshBody(
      buildStaticTriMesh(verts, tris), zeroVec3[T](), identityQuat[T](), T(0.3), T(0.5)
    )
    # 12 fast-spinning thin blades (ccdEnabled)
    let bladeShape = boxShape(vec3(T(0.85), T(0.03), T(0.05)))
    for k in 0 ..< 12:
      let x = T((k mod 4) * 3) - T(4.5)
      let z = T((k div 4) * 3) - T(3.0)
      var bd = defaultBodyDef(bladeShape, btDynamic, vec3(x, T(1.5 + float(k mod 3) * 0.6), z), mass = T(1.2))
      bd.linVel = vec3(T(18.0 * (if k mod 2 == 0: 1.0 else: -1.0)), T(-12.0), T(10.0 * (if k mod 3 == 0: -1.0 else: 1.0)))
      bd.angVel = vec3(T(8.0), T(25.0), T(38.0))
      bd.restitution = T(0.5)
      bd.friction = T(0.3)
      bd.ccdEnabled = true
      discard result.createBody(bd)
    # 12 dynamic tumbling target boxes (ccdEnabled)
    let boxS = boxShape(vec3(T(0.28), T(0.18), T(0.22)))
    for k in 0 ..< 12:
      let x = T((k mod 4) * 3) - T(3.5)
      let z = T((k div 4) * 3) - T(2.0)
      var bd = defaultBodyDef(boxS, btDynamic, vec3(x, T(1.0 + float(k mod 2) * 0.8), z), mass = T(1.5))
      bd.linVel = vec3(T(-14.0 * (if k mod 2 == 0: 1.0 else: -1.0)), T(4.0), T(-8.0))
      bd.angVel = vec3(T(15.0), T(-20.0), T(12.0))
      bd.restitution = T(0.4)
      bd.friction = T(0.3)
      bd.ccdEnabled = true
      discard result.createBody(bd)

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames
  var refHash = 0'u64

  block:
    var w = buildBladesWorld()
    var benchWarm976 = initAllocAudit()
    var benchAudit976 = initAllocAudit()
    benchWarmup(opt, benchWarm976, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit976, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = worldStateHash(w)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "rotational_ccd_blades",
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(refHash, 16),
    ), benchAudit976, benchWarm976))

  for nt in selectedThreadCounts(opt):
    var w = buildBladesWorld()
    var pool = initForkJoinPool(nt)
    var benchWarm999 = initAllocAudit()
    var benchAudit999 = initAllocAudit()
    benchWarmup(opt, benchWarm999, warmup):
      for _ in 0 ..< warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit999, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = worldStateHash(w)
    pool.shutdown()
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH rotational_ccd_blades (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "rotational_ccd_blades_par",
      prec: precName,
      threads: nt,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit999, benchWarm999))


proc runPbfDamBreak1728Bench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildDamBreakFluid(): PbfFluidSystem[T] =
    let sp = T(0.05)
    var cfg = defaultPbfConfig[T](sp)
    cfg.supportScale = T(2.1)
    cfg.kernelKind = fkWendlandC2
    cfg.solverMode = psmJacobi
    cfg.substeps = 2
    cfg.iterations = 6
    cfg.vorticityEps = T(0.01)
    result = initPbfFluid[T](cfg, 1728)
    result.addFluidBox(zeroVec3[T](), 12, 12, 12)
    let tank = sampleTankBoundary(
      zeroVec3[T](),
      vec3(T(24) * sp, T(16) * sp, T(12) * sp),
      sp, layers = 2, openTop = true,
    )
    result.setStaticBoundaries(tank)
    result.reserveFluidScratch(result.pos.len, tank.len, 16)

  let dt = T(1.0 / 60.0)
  let warmup = if opt.isStrict: opt.warmup else: min(opt.warmup, 10)
  let frames = if opt.isStrict: opt.frames else: min(opt.frames, 30)
  var refHash = 0'u64

  block:
    var f = buildDamBreakFluid()
    var benchWarm1056 = initAllocAudit()
    var benchAudit1056 = initAllocAudit()
    benchWarmup(opt, benchWarm1056, warmup):
      for _ in 0 ..< warmup:
        f.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit1056, frames):
      for fr in 0 ..< frames:
        let t0 = getMonoTime()
        f.step(dt)
        let t1 = getMonoTime()
        samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = fluidStateHash(f)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "pbf_dam_break_1728",
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(refHash, 16),
    ), benchAudit1056, benchWarm1056))

  for nt in selectedThreadCounts(opt):
    var f = buildDamBreakFluid()
    var pool = initForkJoinPool(nt)
    var benchWarm1079 = initAllocAudit()
    var benchAudit1079 = initAllocAudit()
    benchWarmup(opt, benchWarm1079, warmup):
      for _ in 0 ..< warmup:
        f.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit1079, frames):
      for fr in 0 ..< frames:
        let t0 = getMonoTime()
        f.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = fluidStateHash(f)
    pool.shutdown()
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH pbf_dam_break_1728 (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "pbf_dam_break_1728_par",
      prec: precName,
      threads: nt,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit1079, benchWarm1079))

proc runPbfMortonMixedBench[T: SomeFloat](
  precName: string;
  nx, ny, nz: int;
  sceneLabel: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildMixedFluid(mortonEvery: int): PbfFluidSystem[T] =
    let sp = T(0.05)
    var cfg = defaultPbfConfig[T](sp)
    cfg.supportScale = T(2.1)
    cfg.kernelKind = fkWendlandC2
    cfg.solverMode = psmJacobi
    cfg.substeps = 1
    cfg.iterations = 4
    cfg.vorticityEps = T(0.01)
    cfg.mortonSortInterval = mortonEvery
    result = initPbfFluid[T](cfg, nx * ny * nz)
    result.addFluidBox(vec3(sp, sp, sp), nx, ny, nz)
    # Deterministic Fisher-Yates shuffle + swirling turbulent velocity field
    var rng = 0x9E3779B9'u32
    for i in countdown(result.pos.len - 1, 1):
      rng = rng * 1664525'u32 + 1013904223'u32
      let j = int(rng mod uint32(i + 1))
      swap(result.pos[i], result.pos[j])
    for i in 0 ..< result.pos.len:
      let p = result.pos[i]
      result.vel[i] = vec3(sin(p.y * T(6.0)), cos(p.z * T(6.0)), sin(p.x * T(6.0))) * T(0.6)
    let tank = sampleTankBoundary(
      zeroVec3[T](),
      vec3(T(nx + 4) * sp, T(ny + 6) * sp, T(nz + 4) * sp),
      sp, layers = 1, openTop = true,
    )
    result.setStaticBoundaries(tank)
    result.reserveFluidScratch(result.pos.len, tank.len, 32)

  let dt = T(1.0 / 60.0)
  let warmup = if opt.isStrict: opt.warmup else: min(opt.warmup, 4)
  let frames = if opt.isStrict: opt.frames else: min(opt.frames, 16)

  for mortonEvery in [0, 16]:
    let tag = if mortonEvery == 0: sceneLabel & "_morton0" else: sceneLabel & "_morton16"
    var refHash = 0'u64
    block:
      var f = buildMixedFluid(mortonEvery)
      var benchWarm1149 = initAllocAudit()
      var benchAudit1149 = initAllocAudit()
      benchWarmup(opt, benchWarm1149, warmup):
        for _ in 0 ..< warmup:
          f.step(dt)
      var samples = newSeq[float64](frames)
      var allocs: AllocDelta
      benchMeasure(opt, allocs, benchAudit1149, frames):
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          f.step(dt)
          let t1 = getMonoTime()
          samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
      refHash = fluidStateHash(f)
      let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
      emitRecord(records, attachAudit(opt, BenchRecord(
        name: tag,
        prec: precName,
        threads: 1,
        stats: computeBenchStats(samples),
        allocsPerStep: allocPerStep,
        hashHex: toHex(refHash, 16),
      ), benchAudit1149, benchWarm1149))

    for nt in selectedThreadCounts(opt):
      var f = buildMixedFluid(mortonEvery)
      var pool = initForkJoinPool(nt)
      var benchWarm1172 = initAllocAudit()
      var benchAudit1172 = initAllocAudit()
      benchWarmup(opt, benchWarm1172, warmup):
        for _ in 0 ..< warmup:
          f.stepParallel(dt, pool)
      var samples = newSeq[float64](frames)
      var allocs: AllocDelta
      benchMeasure(opt, allocs, benchAudit1172, frames):
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          f.stepParallel(dt, pool)
          let t1 = getMonoTime()
          samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
      let h = fluidStateHash(f)
      pool.shutdown()
      if opt.validateHashes and h != refHash:
        echo "HASH MISMATCH ", tag, " (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
        hashOk = false
      let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
      emitRecord(records, attachAudit(opt, BenchRecord(
        name: tag & "_par",
        prec: precName,
        threads: nt,
        stats: computeBenchStats(samples),
        allocsPerStep: allocPerStep,
        hashHex: toHex(h, 16),
      ), benchAudit1172, benchWarm1172))


proc runMultiPhysicsWorld6WayBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): tuple[
    c: MultiPhysicsCoupler[T],
    f: PbfFluidSystem[T],
    w: PhysicsWorld[T],
    softs: seq[SoftBody[T]],
    arts: seq[Articulation[T]],
  ] =
    var fCfg = defaultPbfConfig[T]()
    fCfg.particleSpacing = T(0.08)
    fCfg.substeps = 2
    fCfg.iterations = 3
    fCfg.xsphViscosity = T(0.02)
    fCfg.vorticityEps = T(0.0)
    var f = initPbfFluid[T](fCfg, particleCap = 256)
    let tank = sampleTankBoundary[T](
      vec3(T(0.0), T(0.0), T(0.0)),
      vec3(T(0.96), T(0.80), T(0.64)),
      fCfg.particleSpacing,
      layers = 1,
    )
    f.setStaticBoundaries(tank)
    f.addFluidBox(vec3(T(0.08), T(0.08), T(0.08)), 5, 5, 5)

    var wCfg = defaultSolverConfig[T]()
    wCfg.enableSleeping = false
    wCfg.substeps = 2
    var w = initWorld[T](cfg = wCfg, initialBodyCap = 16)
    w.reserveScratch(16, 128, 256)
    discard w.createStaticBox(vec3(T(2.0), T(0.1), T(2.0)), vec3(T(0.5), T(-0.1), T(0.3)))
    discard w.createBoxBody(vec3(T(0.08), T(0.08), T(0.08)), vec3(T(0.65), T(0.30), T(0.32)), mass = T(0.4))

    let mesh = boxTetMesh[T](2, 2, 2, vec3(T(0.16), T(0.16), T(0.16)), vec3(T(0.55), T(0.45), T(0.20)))
    let sb = initTetSoftBody[T](mesh, T(600.0), T(2e4), T(0.3))
    var softs = @[sb]
    var arts: seq[Articulation[T]] = @[]
    var mpCfg = defaultMultiPhysicsConfig[T]()
    var c = initMultiPhysicsCoupler[T](mpCfg)
    (c, f, w, softs, arts)

  let dt = T(1.0 / 60.0)
  let grav = vec3(T(0), T(-9.81), T(0))
  let warmup = max(opt.warmup, 8)
  let frames = opt.frames

  var sc = buildScene()
  var benchWarm1248 = initAllocAudit()
  var benchAudit1248 = initAllocAudit()
  benchWarmup(opt, benchWarm1248, warmup):
    for _ in 0 ..< warmup:
      stepMultiPhysics(sc.c, sc.f, sc.w, sc.softs, sc.arts, grav, dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1248, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      stepMultiPhysics(sc.c, sc.f, sc.w, sc.softs, sc.arts, grav, dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = multiPhysicsStateHash(sc.f, sc.w, sc.softs, sc.arts)

  if opt.validateHashes:
    var sc2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      stepMultiPhysics(sc2.c, sc2.f, sc2.w, sc2.softs, sc2.arts, grav, dt)
    let h2 = multiPhysicsStateHash(sc2.f, sc2.w, sc2.softs, sc2.arts)
    if h2 != refHash:
      echo "HASH MISMATCH multiphysics_world_6way (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "multiphysics_world_6way",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1248, benchWarm1248))

proc runCosseratRodsWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    result = initWorld[T](cfg = cfg, initialBodyCap = 16)
    result.reserveScratch(16, 128, 256)
    discard result.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-1.5), T(0)))
    for k in 0 ..< 4:
      let x = T(k) * T(0.6) - T(0.9)
      let bh = result.createBody(defaultBodyDef[T](
        sphereShape(T(0.08)), btDynamic,
        pos = vec3(x, T(0.0), T(1.0)), rot = identityQuat[T](), mass = T(0.5),
      ))
      var rod = initStraightRod[T](12, T(1.0), T(0.015), T(1000.0), T(5e6), T(0.3), iterations = 8)
      for i in 0 ..< rod.core.pos.len:
        rod.core.pos[i].x += x
      rod.clampNode(0)
      rod.attachPin(12'i32, bh)
      discard result.addCosseratRod(rod)

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1310 = initAllocAudit()
  var benchAudit1310 = initAllocAudit()
  benchWarmup(opt, benchWarm1310, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1310, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH cosserat_rods_world (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "cosserat_rods_world",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1310, benchWarm1310))

proc runPublicApiQueriesEventsBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): tuple[w: PhysicsWorld[T], probeBody: BodyHandle] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg, initialBodyCap = 48)
    w.reserveScratch(48, 256, 512)
    discard w.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
    var probe = InvalidBodyHandle
    for k in 0 ..< 24:
      let gx = T(k mod 6) * T(0.65) - T(1.625)
      let gz = T((k div 6) mod 4) * T(0.65) - T(0.975)
      let gy = T(0.30) + T(k mod 3) * T(0.55)
      let h =
        if (k and 1) == 0:
          w.createBoxBody(vec3(T(0.22), T(0.22), T(0.22)), vec3(gx, gy, gz), mass = T(1.0))
        else:
          w.createSphereBody(T(0.22), vec3(gx, gy, gz), mass = T(1.0))
      if k == 0:
        probe = h
    (w, probe)

  proc stepAndQuery(w: var PhysicsWorld[T]; probe: BodyHandle; hits: var seq[OverlapHit]; dt: T): uint64 =
    w.step(dt)
    var acc = uint64(w.contactEvents.beginEvents.len) +
              uint64(w.contactEvents.persistEvents.len) * 3'u64 +
              uint64(w.contactEvents.endEvents.len) * 7'u64 +
              uint64(w.contactEvents.hitEvents.len) * 13'u64
    let p = w.bodyPos(probe)
    let v = w.bodyLinVel(probe)
    if lengthSq(v) >= T(0):
      acc += 1'u64
    w.overlapAabbInto(aabb(p - vec3(T(1.0), T(1.0), T(1.0)), p + vec3(T(1.0), T(1.0), T(1.0))), hits)
    acc += uint64(hits.len) * 17'u64
    w.overlapShapeInto(sphereShape(T(0.9)), transform(identityQuat[T](), p), hits)
    acc += uint64(hits.len) * 31'u64
    w.overlapPointInto(p, hits)
    acc += uint64(hits.len) * 53'u64
    acc

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var sc = buildScene()
  var hits = newSeqOfCap[OverlapHit](64)
  var benchWarm1392 = initAllocAudit()
  var benchAudit1392 = initAllocAudit()
  benchWarmup(opt, benchWarm1392, warmup):
    for _ in 0 ..< warmup:
      discard stepAndQuery(sc.w, sc.probeBody, hits, dt)
  var samples = newSeq[float64](frames)
  var qAcc = 0'u64
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1392, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      qAcc = qAcc xor (stepAndQuery(sc.w, sc.probeBody, hits, dt) * 2654435761'u64)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  var sh = initStateHasher()
  sh.updateUint64(worldStateHash(sc.w))
  sh.updateUint64(qAcc)
  let refHash = sh.finish()

  if opt.validateHashes:
    var sc2 = buildScene()
    var hits2 = newSeqOfCap[OverlapHit](64)
    for _ in 0 ..< warmup:
      discard stepAndQuery(sc2.w, sc2.probeBody, hits2, dt)
    var qAcc2 = 0'u64
    for _ in 0 ..< frames:
      qAcc2 = qAcc2 xor (stepAndQuery(sc2.w, sc2.probeBody, hits2, dt) * 2654435761'u64)
    var sh2 = initStateHasher()
    sh2.updateUint64(worldStateHash(sc2.w))
    sh2.updateUint64(qAcc2)
    let h2 = sh2.finish()
    if h2 != refHash:
      echo "HASH MISMATCH public_api_queries_events (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "public_api_queries_events",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1392, benchWarm1392))

proc runMlsMpmContinuumBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var wCfg = defaultSolverConfig[T]()
    wCfg.enableSleeping = false
    wCfg.gravity = vec3(T(0), T(-9.81), T(0))
    wCfg.substeps = 1
    result = initWorld[T](cfg = wCfg, initialBodyCap = 16)
    result.reserveScratch(16, 64, 128)
    discard result.createStaticBox(vec3(T(2.0), T(0.1), T(2.0)), vec3(T(0.4), T(-0.1), T(0.4)))
    discard result.createSphereBody(T(0.08), vec3(T(0.42), T(0.50), T(0.42)), mass = T(0.5))

    var mpm = initMlsMpmSystem[T](
      nx = 16'i32, ny = 16'i32, nz = 16'i32, h = T(0.05),
      origin = zeroVec3[T](), gravity = vec3(T(0), T(-9.81), T(0)),
      boundaryPad = 2'i32, maxSubsteps = 4'i32,
    )
    let mEl = mpm.addMpmMaterial(mpmElastic[T](T(4e4), T(0.3)))
    let mSand = mpm.addMpmMaterial(mpmSand[T](T(5e4), T(0.25), T(30.0)))
    discard mpm.addMpmBox(
      vec3(T(0.20), T(0.16), T(0.28)),
      vec3(T(0.36), T(0.32), T(0.44)),
      zeroVec3[T](), T(1000.0), T(0.025), mEl,
    )
    discard mpm.addMpmBox(
      vec3(T(0.44), T(0.16), T(0.28)),
      vec3(T(0.60), T(0.32), T(0.44)),
      zeroVec3[T](), T(1500.0), T(0.025), mSand,
    )
    discard result.addMlsMpmSystem(mpm)

  let dt = T(1.0 / 120.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1472 = initAllocAudit()
  var benchAudit1472 = initAllocAudit()
  benchWarmup(opt, benchWarm1472, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1472, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH mls_mpm_continuum (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "mls_mpm_continuum",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1472, benchWarm1472))

proc runCcdSmallBulletsBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    result = initWorld[T](cfg = cfg, initialBodyCap = 32)
    result.reserveScratch(32, 128, 256)
    discard result.createStaticBox(vec3(T(10), T(0.5), T(10)), vec3(T(0), T(-0.5), T(0)))
    # Two thin static walls at x = -2 and x = +2 so bullets bounce repeatedly with CCD
    var wallR = defaultBodyDef[T](boxShape(vec3(T(0.02), T(3.0), T(6.0))), btStatic, pos = vec3(T(2.0), T(3.0), T(0)))
    wallR.restitution = T(0.9)
    discard result.createBody(wallR)
    var wallL = defaultBodyDef[T](boxShape(vec3(T(0.02), T(3.0), T(6.0))), btStatic, pos = vec3(T(-2.0), T(3.0), T(0)))
    wallL.restitution = T(0.9)
    discard result.createBody(wallL)

    let bulletShape = sphereShape(T(0.05))
    for k in 0 ..< 16:
      let z = T(k mod 4) * T(0.6) - T(0.9)
      let y = T(0.6) + T(k div 4) * T(0.5)
      let dir = if (k and 1) == 0: T(1) else: T(-1)
      var bd = defaultBodyDef[T](bulletShape, btDynamic, pos = vec3(T(0), y, z), mass = T(0.05))
      bd.linVel = vec3(dir * T(60.0), T(0.5), T(0))
      bd.restitution = T(0.9)
      bd.friction = T(0.1)
      bd.ccdEnabled = true
      discard result.createBody(bd)

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1541 = initAllocAudit()
  var benchAudit1541 = initAllocAudit()
  benchWarmup(opt, benchWarm1541, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1541, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH ccd_small_bullets (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "ccd_small_bullets",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1541, benchWarm1541))

proc runElectromagneticsWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    result = initWorld[T](cfg = cfg, initialBodyCap = 16)
    result.reserveScratch(16, 128, 256)
    discard result.createStaticBox(vec3(T(5), T(0.5), T(5)), vec3(T(0), T(-0.5), T(0)))
    let hA = result.createSphereBody(T(0.03), vec3(T(-0.06), T(0.05), T(0)), mass = T(0.1))
    let hB = result.createSphereBody(T(0.03), vec3(T(0.06), T(0.05), T(0)), mass = T(0.1))
    let hC = result.createSphereBody(T(0.02), vec3(T(0), T(0.20), T(0)), mass = T(0.2))
    let hCh = result.createBoxBody(vec3(T(0.2), T(0.2), T(0.2)), vec3(T(0), T(0.5), T(0)), mass = T(1.0))
    discard result.addEmDipole(hA, vec3(T(1.2), T(0), T(0)), softening = T(0.005))
    discard result.addEmDipole(hB, vec3(T(1.2), T(0), T(0)), softening = T(0.005))
    discard result.addEmConductingSphere(hC, T(5.8e7), T(0.02))
    discard result.addEmMaxwellGradientPair(zeroVec3[T](), vec3(T(1), T(0), T(0)), T(0.25), T(100), body = hCh)
    discard result.addEmCurrentSegment(vec3(T(-0.2), T(0.3), T(0)), vec3(T(0.2), T(0.3), T(0)), T(50))
    discard result.addEmConductingSheet(zeroVec3[T](), vec3(T(0), T(1), T(0)), T(13.72), softening = T(0.005))
    discard result.addEmChargedParticle(vec3(T(0), T(0.1), T(0)), vec3(T(1e4), T(0), T(0)), T(1e7), epBoris)
    result.setEmUniformFields(vec3(T(0), T(0.2), T(0)))

  let dt = T(1.0 / 120.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1603 = initAllocAudit()
  var benchAudit1603 = initAllocAudit()
  benchWarmup(opt, benchWarm1603, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1603, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH electromagnetics_world (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "electromagnetics_world",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1603, benchWarm1603))


proc runBrittleFractureWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 2
    cfg.enableSleeping = false
    result = initWorld[T](cfg = cfg, initialBodyCap = 48)
    result.reserveScratch(48, 256, 512)
    discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))

    # 16 resting skConvexHull brittle blocks (pre-threshold steady state -> 0.00 allocs/step)
    let basePoly = makeBoxPolyhedron(cfVec3(T(0.25), T(0.25), T(0.25)))
    let baseTris = triangulatePolyhedron(basePoly)
    var baseVerts = newSeq[Vec3[T]](basePoly.vertices.len)
    for vi in 0 ..< basePoly.vertices.len:
      baseVerts[vi] = fromCfVec3(basePoly.vertices[vi])
    for i in 0 ..< 16:
      let gx = T((i mod 4) - 2) * T(0.8) + T(0.4)
      let gz = T((i div 4) - 2) * T(0.8) + T(0.4)
      let h = result.createBody(BodyDef[T](
        kind: btDynamic,
        pos: vec3(gx, T(0.26), gz),
        rot: identityQuat[T](),
        mass: T(10.0),
        shape: convexHullShape(baseVerts, baseTris, T(0)),
        friction: T(0.5),
        restitution: T(0.05),
        gravityScale: T(1),
      ))
      var d = defaultBrittleBodyDesc[T](impulseThreshold = T(1000.0), fragmentCount = 8, density = T(80.0))
      d.fractureToughnessGc = T(500.0)
      discard result.registerBrittleBody(h, d)

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1677 = initAllocAudit()
  var benchAudit1677 = initAllocAudit()
  benchWarmup(opt, benchWarm1677, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1677, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH brittle_fracture_world (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "brittle_fracture_world",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1677, benchWarm1677))


proc runAerodynamicsWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-9.80665), T(0.0))
    cfg.substeps = 4
    result = initWorld[T](cfg)
    result.aeroSystem.groundY = T(0.0)
    let wingPolar = AirfoilPolar[T](
      clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(15.0 * PI / 180.0),
      cd0: T(0.01), cm0: T(0.0), aspectRatio: T(8.0), oswaldE: T(0.9),
    )
    let glider = result.createBoxBody(vec3(T(0.6), T(0.06), T(1.5)), vec3(T(0.0), T(100.0), T(0.0)), mass = T(10.0))
    discard result.setBodyLinVel(glider, vec3(T(16.0), T(0.0), T(0.0)))
    discard result.aeroSystem.addLiftingSurface(
      glider, span = T(3.0), chord = T(0.375), polar = wingPolar, nStrips = 16,
      tailArm = T(0.9), tailArea = T(0.25), tailIncidence = T(-7.0 * PI / 180.0), tailSlope = T(3.5),
      wagner = true, wagnerInitAlpha = T(0.1), groundEffect = false,
    )
    let rPolar = AirfoilPolar[T](
      clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(14.0 * PI / 180.0),
      cd0: T(0.012), cm0: T(0.0), aspectRatio: T(1000.0), oswaldE: T(1.0),
    )
    let rs = RotorSpec[T](
      numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
      theta0: T(10.0 * PI / 180.0), twist: T(0.0), polar: rPolar, nRadial: 8, nAzimuth: 16,
    )
    let quad = result.createBoxBody(vec3(T(0.3), T(0.08), T(0.3)), vec3(T(10.0), T(5.0), T(0.0)), mass = T(2.2))
    discard result.aeroSystem.addRotor(quad, rs,  T(180.0), hubOffset = vec3( T(0.3), T(0.0), T(0.0)), groundEffect = true)
    discard result.aeroSystem.addRotor(quad, rs, -T(180.0), hubOffset = vec3(-T(0.3), T(0.0), T(0.0)), groundEffect = true)
    let ball = result.createSphereBody(T(0.0366), vec3(T(-5.0), T(10.0), T(0.0)), mass = T(0.145))
    discard result.setBodyLinVel(ball, vec3(T(30.0), T(0.0), T(0.0)))
    discard result.setBodyAngVel(ball, vec3(T(0.0), T(200.0), T(0.0)))
    discard result.aeroSystem.addSphere(ball, radius = T(0.0366), magnus = true)

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1752 = initAllocAudit()
  var benchAudit1752 = initAllocAudit()
  benchWarmup(opt, benchWarm1752, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1752, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH aerodynamics_world (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "aerodynamics_world",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1752, benchWarm1752))


proc runVehicleWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
    cfg.substeps = 2
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    result = initWorld[T](cfg, sc)
    discard result.createBody(defaultBodyDef[T](
      boxShape(vec3(T(500.0), T(1.0), T(500.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))
    ))
    for k in 0 ..< 4:
      let vi = result.makeFourWheelVehicle(
        vec3(T(0.0), T(0.89), T(k) * T(4.0) - T(6.0)),
        mass = T(1500.0), kSusp = T(28000.0), cSusp = T(3500.0), arbK = T(15000.0),
      )
      var ctrl = result.vehicleSystem.vehicles[int(vi)].controls
      ctrl.throttle = T(0.6)
      ctrl.steerAngle = T(0.05) * (if (k and 1) == 0: T(1.0) else: T(-1.0))
      result.setVehicleControls(vi, ctrl)

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1814 = initAllocAudit()
  var benchAudit1814 = initAllocAudit()
  benchWarmup(opt, benchWarm1814, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1814, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH vehicle_world (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "vehicle_world",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1814, benchWarm1814))

proc runVehicleDrivetrainBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
  aero = false;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
    cfg.substeps = 2
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    result = initWorld[T](cfg, sc)
    discard result.createBody(defaultBodyDef[T](
      boxShape(vec3(T(500.0), T(1.0), T(500.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))
    ))
    for k in 0 ..< 4:
      let vi = result.makeFourWheelVehicle(
        vec3(T(0.0), T(0.89), T(k) * T(4.0) - T(6.0)),
        mass = T(1500.0), kSusp = T(28000.0), cSusp = T(3500.0), arbK = T(15000.0),
      )
      var ctrl = result.vehicleSystem.vehicles[int(vi)].controls
      ctrl.throttle = T(0.6)
      ctrl.steerAngle = T(0.05) * (if (k and 1) == 0: T(1.0) else: T(-1.0))
      result.setVehicleControls(vi, ctrl)
      let de = result.setVehicleDrivetrain(vi, defaultHatchbackDrivetrain[T]())
      doAssert de == dtOk
      if aero:
        doAssert result.setVehicleAeroDrag(vi, T(0.8), T(1.225))

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1877 = initAllocAudit()
  var benchAudit1877 = initAllocAudit()
  benchWarmup(opt, benchWarm1877, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1877, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH ", (if aero: "vehicle_aero" else: "vehicle_drivetrain"), " (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: (if aero: "vehicle_aero" else: "vehicle_drivetrain"),
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1877, benchWarm1877))

proc runTrackedVehicleBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
  sceneName = "tracked_vehicle";
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
    cfg.substeps = 2
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    result = initWorld[T](cfg, sc)
    discard result.createBody(defaultBodyDef[T](
      boxShape(vec3(T(500.0), T(1.0), T(500.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))
    ))
    for k in 0 ..< 4:
      let vi = result.makeCrawler(
        vec3(T(0.0), crawlerRideHeight[T](), T(k) * T(4.0) - T(6.0)),
        mass = T(11000.0), length = T(2.67), gauge = T(2.2), width = T(0.38),
        soil = sandyLoamSoil[T]())
      let left = if (k and 1) == 0: T(1.0) else: T(-0.5)
      if sceneName == "tracked_vehicle_legacy":
        result.setTrackedSoilResponse(vi, tsrLegacyDiscrete)
      if sceneName == "tracked_vehicle_lowspeed":
        result.setTrackedFirmGround(vi, T(0.8), T(0.025))
        result.setTrackedControls(vi, TrackedControls[T](speedLeft: T(-0.1), speedRight: T(0.1)))
      else:
        result.setTrackedControls(vi, TrackedControls[T](speedLeft: left, speedRight: T(1.2)))

  let dt = T(1.0 / 120.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarmTracked = initAllocAudit()
  var benchAuditTracked = initAllocAudit()
  benchWarmup(opt, benchWarmTracked, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAuditTracked, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH ", sceneName, " (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: sceneName,
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAuditTracked, benchWarmTracked))

proc runOrbitalWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 2
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    result = initWorld[T](cfg, sc)
    result.orbitalSystem.addCentralBody(
      mu = T(398600.4418),
      poleAxis = vec3(T(0.0), T(0.0), T(1.0)),
      omegaVec = vec3(T(0.0), T(0.0), T(7.2921159e-5)),
      rEq = T(6378.137),
      j2 = T(1.08262668e-3),
      j3 = T(-2.53265648e-6),
      j4 = T(-1.61962159e-6),
      atmoRefRadius = T(6378.137),
      atmoRho0 = T(1.225e-11),
      atmoScaleHeight = T(60.0)
    )
    result.orbitalSystem.nbodyG = T(1e-2)
    result.orbitalSystem.nbodyEps = T(10.0)
    result.orbitalSystem.nbodyMode = onbBarnesHut
    result.orbitalSystem.nbodyTheta = T(0.5)
    result.orbitalSystem.nbodyUseQuadrupole = true

    # 8 rigid 6-DoF spacecraft (gravity-gradient torque + drag + active Tsiolkovsky burn)
    for k in 0 ..< 8:
      let ang = T(float64(k) * 2.0 * PI / 8.0)
      let r = T(6900.0 + float64(k) * 100.0)
      let v = sqrt(T(398600.4418) / r)
      var bdef = defaultBodyDef[T](
        boxShape(vec3(T(2.0), T(1.0), T(0.5))), btDynamic,
        pos = vec3(r * cos(ang), r * sin(ang), T(float64(k - 4) * 40.0)),
        rot = quatFromAxisAngle(vec3(T(0), T(0), T(1)), ang + T(0.05)),
        mass = T(1500.0)
      )
      bdef.linVel = vec3(-v * sin(ang), v * cos(ang), T(0.1))
      bdef.linDamping = T(0)
      bdef.angDamping = T(0)
      let bh = result.createBody(bdef)
      result.orbitalSystem.addSpacecraft(
        bh,
        enableGravityGradient = true,
        dragAreaCd = T(2.5),
        thruster = OrbitalThruster[T](
          active: true,
          dirLocal: vec3(T(0), T(1), T(0)),
          dryMass: T(1000.0),
          propellantMass: T(500.0),
          mdot: T(0.2),
          exhaustVel: T(3.0),
          scaleInertiaWithMass: true
        )
      )

    # 16 mutual N-body bodies (Barnes-Hut theta=0.5, quadrupole)
    for k in 0 ..< 16:
      let ang = T(float64(k) * 2.0 * PI / 16.0)
      let r = T(12000.0 + float64(k mod 4) * 600.0)
      var bdef = defaultBodyDef[T](
        sphereShape(T(5.0)), btDynamic,
        pos = vec3(r * cos(ang), r * sin(ang), T(float64((k mod 5) - 2) * 300.0)),
        rot = identityQuat[T](),
        mass = T(2000.0 + float64(k) * 100.0)
      )
      bdef.linVel = vec3(-T(2.0) * sin(ang), T(2.0) * cos(ang), T(0.0))
      bdef.linDamping = T(0)
      bdef.angDamping = T(0)
      let bh = result.createBody(bdef)
      result.orbitalSystem.addNBodyMember(bh)

  let dt = T(1.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm1989 = initAllocAudit()
  var benchAudit1989 = initAllocAudit()
  benchWarmup(opt, benchWarm1989, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit1989, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH orbital_world (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "orbital_world",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit1989, benchWarm1989))

proc runSnapshotSaveRestoreBench[T: SomeFloat](
  precName: string;
  nBodies: int;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Build Slice 53: snapshot_save_restore on a grid of `nBodies` boxes.
  proc buildScene(): PhysicsWorld[T] =
    result = initWorld[T](initialBodyCap = nBodies + 4)
    discard result.createStaticBox(vec3(T(40), T(0.5), T(40)), vec3(T(0), T(-0.5), T(0)))
    let side = int(ceil(sqrt(float64(nBodies))))
    for i in 0 ..< nBodies:
      let ix = i mod side
      let iz = i div side
      discard result.createBoxBody(vec3(T(0.4), T(0.4), T(0.4)),
        vec3(T(ix) * T(1.0) - T(side) * T(0.5), T(0.4), T(iz) * T(1.0) - T(side) * T(0.5)), mass = T(1))

  let dt = T(1.0 / 60.0)
  var w = buildScene()
  for _ in 0 ..< 60:
    w.step(dt)
  var cp = initWorldCheckpoint[T]()
  var dst: seq[byte] = @[]
  let warmup = max(opt.warmup, 10)
  var benchWarm2049 = initAllocAudit()
  var benchAudit2049 = initAllocAudit()
  benchWarmup(opt, benchWarm2049, warmup):
    for _ in 0 ..< warmup:
      doAssert saveCheckpoint(w, cp) == seOk
      doAssert restoreCheckpoint(w, cp) == seOk
      doAssert saveWorldBytesInto(w, dst) == seOk
  let iters = max(opt.frames, 1)
  var saveSamples = newSeq[float64](iters)
  var restoreSamples = newSeq[float64](iters)
  let hBefore = worldStateHash(w)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit2049, iters):
    for it in 0 ..< iters:
      let t0 = getMonoTime()
      doAssert saveCheckpoint(w, cp) == seOk
      let t1 = getMonoTime()
      doAssert restoreCheckpoint(w, cp) == seOk
      let t2 = getMonoTime()
      saveSamples[it] = float64(inNanoseconds(t1 - t0)) * 1e-6
      restoreSamples[it] = float64(inNanoseconds(t2 - t1)) * 1e-6
  let hAfter = worldStateHash(w)
  if opt.validateHashes and hAfter != hBefore:
    echo "HASH MISMATCH snapshot_save_restore_", nBodies, " (", precName, ")"
    hashOk = false
  var intoAllocs = 0
  var benchSaveAudit2049 = benchAudit2049
  if opt.isStrict:
    var intoAudit = initAllocAudit()
    auditWindow(intoAudit, iters):
      for _ in 0 ..< iters:
        doAssert saveWorldBytesInto(w, dst) == seOk
    intoAllocs = int(intoAudit.allocs)
    benchSaveAudit2049.allocs += intoAudit.allocs
    benchSaveAudit2049.deallocs += intoAudit.deallocs
    benchSaveAudit2049.invalid = benchSaveAudit2049.invalid or intoAudit.invalid
    benchSaveAudit2049.instrumented = benchSaveAudit2049.instrumented and intoAudit.instrumented
    if intoAudit.steps < 1: benchSaveAudit2049.invalid = true
    benchSaveAudit2049.maxStepAllocs += intoAudit.maxStepAllocs
    if intoAudit.violatingSteps > 0:
      benchSaveAudit2049.violatingSteps = 1
      benchSaveAudit2049.firstViolatingStep = -1
  else:
    when defined(nimAllocStats):
      let b0 = getAllocStats()
      for _ in 0 ..< iters:
        doAssert saveWorldBytesInto(w, dst) == seOk
      let b1 = getAllocStats()
      intoAllocs = int(parseAllocStatsText($(b1 - b0)).allocs)
  let name = "snapshot_save_restore_" & $nBodies
  let allocPerOp = if opt.allocAudit: float64(allocs.allocs) / float64(iters) else: -1.0
  let saveStats = computeBenchStats(saveSamples)
  let restoreStats = computeBenchStats(restoreSamples)
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: name & "_save",
    prec: precName,
    threads: 1,
    stats: saveStats,
    allocsPerStep: allocPerOp,
    hashHex: toHex(hAfter, 16),
  ), benchSaveAudit2049, benchWarm2049))
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: name & "_restore",
    prec: precName,
    threads: 1,
    stats: restoreStats,
    allocsPerStep: allocPerOp,
    hashHex: toHex(hAfter, 16),
  ), benchAudit2049, benchWarm2049))
  var intoStr = "n/a"
  when defined(nimAllocStats):
    intoStr = $intoAllocs
  echo "  [", name, " ", precName, "] snapshot_bytes=", checkpointLen(cp),
    " save_median_us=", formatFloat(saveStats.medianMs * 1000.0, ffDecimal, 3),
    " restore_median_us=", formatFloat(restoreStats.medianMs * 1000.0, ffDecimal, 3),
    " tier1_allocs_per_op=", (if opt.allocAudit: formatFloat(allocPerOp, ffDecimal, 2) else: "n/a"),
    " saveWorldBytesInto_allocs_total=", intoStr,
    " iters=", iters




proc runSnapshotWave2Bench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Build Slice 61: snapshot_wave2_save_restore on a vehicle + orbit + fracture scene.
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 2
    cfg.enableSleeping = false
    result = initWorld[T](cfg = cfg, initialBodyCap = 64)
    let ground = result.createBody(defaultBodyDef[T](boxShape(vec3(T(200), T(1), T(200))), btStatic, pos = vec3(T(0), T(-1), T(0))))
    result.registerBodySoil(ground, drySandSoil[T]())
    let v0 = result.makeFourWheelVehicle(vec3(T(0), T(0.89), T(0)), mass = T(1500), arbK = T(12000))
    var c0 = result.vehicleSystem.vehicles[int(v0)].controls
    c0.throttle = T(0.6)
    result.setVehicleControls(v0, c0)
    let mu = T(100000)
    result.orbitalSystem.addCentralBody(mu = mu, poleAxis = vec3(T(0), T(0), T(1)), rEq = T(90), j2 = T(1e-3))
    for i in 0 ..< 3:
      let r = T(100) + T(i) * T(3)
      var bd = defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(T(60) + r, T(40), T(i) * T(0.5)), mass = T(10) + T(i))
      bd.linVel = vec3(T(0), sqrt(mu / r), T(0))
      let h = result.createBody(bd)
      result.orbitalSystem.addNBodyMember(h)
    result.orbitalSystem.nbodyG = T(1)
    result.orbitalSystem.nbodyMode = onbBarnesHut
    let blockH = result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(30), T(0.5), T(30)), rot: identityQuat[T](),
      mass: T(100), shape: boxShape(vec3(T(0.5), T(0.5), T(0.5))), friction: T(0.4), restitution: T(0.3)))
    var d = defaultBrittleBodyDesc[T](impulseThreshold = T(40), fragmentCount = 12, density = T(100))
    d.maxGeneration = 2
    discard result.registerBrittleBody(blockH, d)
    discard result.createBody(BodyDef[T](kind: btDynamic, pos: vec3(T(27.08), T(0.58), T(30.05)), rot: identityQuat[T](),
      linVel: vec3(T(20), T(0), T(0)), mass: T(10), shape: sphereShape(T(0.25)), friction: T(0.4), restitution: T(0.3)))

  let dt = T(1.0 / 60.0)
  var w = buildScene()
  for _ in 0 ..< 60:
    w.step(dt)
  var cp = initWorldCheckpoint[T]()
  var dst: seq[byte] = @[]
  let warmup = max(opt.warmup, 10)
  var benchWarm2154 = initAllocAudit()
  var benchAudit2154 = initAllocAudit()
  benchWarmup(opt, benchWarm2154, warmup):
    for _ in 0 ..< warmup:
      doAssert saveCheckpoint(w, cp) == seOk
      doAssert restoreCheckpoint(w, cp) == seOk
      doAssert saveWorldBytesInto(w, dst) == seOk
  let iters = max(opt.frames, 1)
  var saveSamples = newSeq[float64](iters)
  var restoreSamples = newSeq[float64](iters)
  let hBefore = worldStateHash(w)
  var allocs: AllocDelta
  if opt.isStrict:
    for it in 0 ..< iters:
      auditStep(benchAudit2154):
          let t0 = getMonoTime()
          doAssert saveCheckpoint(w, cp) == seOk
          let t1 = getMonoTime()
          doAssert restoreCheckpoint(w, cp) == seOk
          let t2 = getMonoTime()
          saveSamples[it] = float64(inNanoseconds(t1 - t0)) * 1e-6
          restoreSamples[it] = float64(inNanoseconds(t2 - t1)) * 1e-6
    allocs = AllocDelta(allocs: benchAudit2154.allocs, deallocs: benchAudit2154.deallocs)
  else:
    allocs = measureAllocDelta:
      for it in 0 ..< iters:
        let t0 = getMonoTime()
        doAssert saveCheckpoint(w, cp) == seOk
        let t1 = getMonoTime()
        doAssert restoreCheckpoint(w, cp) == seOk
        let t2 = getMonoTime()
        saveSamples[it] = float64(inNanoseconds(t1 - t0)) * 1e-6
        restoreSamples[it] = float64(inNanoseconds(t2 - t1)) * 1e-6
  let hAfter = worldStateHash(w)
  if opt.validateHashes and hAfter != hBefore:
    echo "HASH MISMATCH snapshot_wave2_save_restore (", precName, ")"
    hashOk = false
  let subs = snapshotSubsystems(checkpointBytes(cp))
  let allocPerOp = if opt.allocAudit: float64(allocs.allocs) / float64(iters) else: -1.0
  let saveStats = computeBenchStats(saveSamples)
  let restoreStats = computeBenchStats(restoreSamples)
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "snapshot_wave2_save_restore_save",
    prec: precName,
    threads: 1,
    stats: saveStats,
    allocsPerStep: allocPerOp,
    hashHex: toHex(hAfter, 16),
  ), benchAudit2154, benchWarm2154))
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "snapshot_wave2_save_restore_restore",
    prec: precName,
    threads: 1,
    stats: restoreStats,
    allocsPerStep: allocPerOp,
    hashHex: toHex(hAfter, 16),
  ), benchAudit2154, benchWarm2154))
  echo "  [snapshot_wave2_save_restore ", precName, "] snapshot_bytes=", checkpointLen(cp),
    " subsystems=", subs,
    " save_median_us=", formatFloat(saveStats.medianMs * 1000.0, ffDecimal, 3),
    " restore_median_us=", formatFloat(restoreStats.medianMs * 1000.0, ffDecimal, 3),
    " iters=", iters

proc benchGust[T: SomeFloat](p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
  vec3(T(3) + T(2) * sin(T(0.7) * t + T(0.1) * p.x), T(0), T(0.5) * cos(t))

proc runSnapshotWave3Bench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Build Slice 63: snapshot_wave3_save_restore on a ragdoll chain + dipoles + rotor (registered wind) scene.
  proc buildScene(): PhysicsWorld[T] =
    ## Ragdoll-like floating 7-link chain + stacked boxes + dipoles + rotor in a registered wind.
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0), T(-9.81), T(0))
    cfg.substeps = 4
    cfg.enableSleeping = false
    result = initWorld[T](cfg)
    discard result.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)), friction = T(0.5))
    for i in 0 ..< 3:
      discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(0.3), T(0.3), T(0.3))), btDynamic,
        pos = vec3(T(0.2) * T(i), T(0.3) + T(0.61) * T(i), T(0)), mass = T(2)))
    var rag = initArticulation[T](floatingBase = true, basePos = vec3(T(0.1), T(3.2), T(0.05)))
    var root = defaultArtLinkDef[T](-1'i32, ajFixed, T(4), diagonalInertia(T(0.4), T(0.4), T(0.4)))
    root.hasCollider = true
    root.shape = boxShape(vec3(T(0.2), T(0.2), T(0.2)))
    var prev = rag.addLink(root)
    for i in 1 ..< 7:
      let kind = if i mod 2 == 1: ajSpherical else: ajRevolute
      var d = defaultArtLinkDef[T](prev, kind, T(1.5), diagonalInertia(T(0.05), T(0.02), T(0.05)),
        xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.45), T(0))),
        axis = vec3(T(1), T(0), T(0)), com = vec3(T(0), T(-0.2), T(0)))
      d.damping = T(0.3)
      d.hasCollider = true
      d.shape = boxShape(vec3(T(0.08), T(0.2), T(0.08)))
      prev = rag.addLink(d)
    discard result.addArticulation(rag)
    let dA = result.createBody(defaultBodyDef[T](sphereShape(T(0.3)), btDynamic, pos = vec3(T(-6), T(4), T(3)), mass = T(1)))
    let dB = result.createBody(defaultBodyDef[T](sphereShape(T(0.3)), btDynamic, pos = vec3(T(-5), T(4.2), T(3)), mass = T(1)))
    discard result.addEmDipole(dA, vec3(T(0), T(2), T(0)))
    discard result.addEmDipole(dB, vec3(T(0.3), T(-2), T(0)))
    result.emSystem.uniformB = vec3(T(0), T(0), T(0.2))
    let rp = AirfoilPolar[T](clAlpha: T(2.0 * PI), alphaZero: T(0), alphaStall: T(14.0 * PI / 180.0),
      cd0: T(0.012), cm0: T(0), aspectRatio: T(1000), oswaldE: T(1))
    let rs = RotorSpec[T](numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
      theta0: T(10.0 * PI / 180.0), twist: T(0), polar: rp, nRadial: 8, nAzimuth: 16)
    let hb = result.createBody(defaultBodyDef[T](boxShape(vec3(T(0.2), T(0.1), T(0.2))), btDynamic, pos = vec3(T(8), T(20), T(3)), mass = T(1.5)))
    discard result.aeroSystem.addRotor(hb, rs, omega = T(150))
    discard result.registerWind("gust", benchGust[T])
    result.setWindByName("gust")

  let dt = T(1.0 / 60.0)
  var w = buildScene()
  for _ in 0 ..< 60:
    w.step(dt)
  var cp = initWorldCheckpoint[T]()
  var dst: seq[byte] = @[]
  let warmup = max(opt.warmup, 10)
  var benchWarm2258 = initAllocAudit()
  var benchAudit2258 = initAllocAudit()
  benchWarmup(opt, benchWarm2258, warmup):
    for _ in 0 ..< warmup:
      doAssert saveCheckpoint(w, cp) == seOk
      doAssert restoreCheckpoint(w, cp) == seOk
      doAssert saveWorldBytesInto(w, dst) == seOk
  let iters = max(opt.frames, 1)
  var saveSamples = newSeq[float64](iters)
  var restoreSamples = newSeq[float64](iters)
  let hBefore = worldStateHash(w)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit2258, iters):
    for it in 0 ..< iters:
      let t0 = getMonoTime()
      doAssert saveCheckpoint(w, cp) == seOk
      let t1 = getMonoTime()
      doAssert restoreCheckpoint(w, cp) == seOk
      let t2 = getMonoTime()
      saveSamples[it] = float64(inNanoseconds(t1 - t0)) * 1e-6
      restoreSamples[it] = float64(inNanoseconds(t2 - t1)) * 1e-6
  let hAfter = worldStateHash(w)
  if opt.validateHashes and hAfter != hBefore:
    echo "HASH MISMATCH snapshot_wave3_save_restore (", precName, ")"
    hashOk = false
  let subs = snapshotSubsystems(checkpointBytes(cp))
  let allocPerOp = if opt.allocAudit: float64(allocs.allocs) / float64(iters) else: -1.0
  let saveStats = computeBenchStats(saveSamples)
  let restoreStats = computeBenchStats(restoreSamples)
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "snapshot_wave3_save_restore_save",
    prec: precName,
    threads: 1,
    stats: saveStats,
    allocsPerStep: allocPerOp,
    hashHex: toHex(hAfter, 16),
  ), benchAudit2258, benchWarm2258))
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "snapshot_wave3_save_restore_restore",
    prec: precName,
    threads: 1,
    stats: restoreStats,
    allocsPerStep: allocPerOp,
    hashHex: toHex(hAfter, 16),
  ), benchAudit2258, benchWarm2258))
  echo "  [snapshot_wave3_save_restore ", precName, "] snapshot_bytes=", checkpointLen(cp),
    " subsystems=", subs,
    " save_median_us=", formatFloat(saveStats.medianMs * 1000.0, ffDecimal, 3),
    " restore_median_us=", formatFloat(restoreStats.medianMs * 1000.0, ffDecimal, 3),
    " iters=", iters

proc runSnapshotSubsystemBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Build Slice 57: snapshot_subsystems benchmark measuring encode/decode us,
  ## snapshot bytes, and step() us for Scene (A) (ocean: ROD1+MARN+MOOR) and a
  ## 1,000-node Cosserat rod (ROD1), to evaluate the codec bulk-helper gate.
  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 5)
  let iters = if opt.isStrict: opt.frames else: max(opt.frames, 10)

  proc buildOceanScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.substeps = 4
    cfg.enableSleeping = false
    var w = initWorld[T](cfg = cfg, initialBodyCap = 16)
    w.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
    addDirectionalJonswapSpectrum(w.marineSystem.env, hs = T(1.0), tp = T(6.5), gamma = T(3.3),
      nFreq = 12, nDir = 4, meanDirRad = T(0.2), spreadS = T(2.0))
    let buoyShape = boxShape(vec3(T(2), T(0.8), T(2)))
    var bDef = defaultBodyDef[T](buoyShape, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(8000))
    bDef.linDamping = T(0.05); bDef.angDamping = T(0.08)
    let buoy = w.createBody(bDef)
    let mIdx = w.marineSystem.attachMarineBody(buoy, hullPartFromShape(buoyShape),
      addedMass = diagonalAddedMass[T](T(2000), T(6000), T(2000), T(3500), T(3500), T(3500)),
      hasAddedMass = true, useFroudeKrylov = true,
      morison = MorisonParams[T](cdLin: T(0.2), cdQuad: T(0.8), cdAng: T(0.4), areaRef: T(4), lengthRef: T(4)))
    discard w.marineSystem.addPronyTerm(mIdx, 1, PronyTerm[T](alpha: T(0.9), beta: T(1.6), c: T(1400), s: T(300)))
    w.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
    w.setMooringCurrent(vec3(T(0.6), T(0), T(0.15)))
    var lt = defaultMoorLineType[T]()
    lt.diameter = T(0.08); lt.massPerLen = T(35); lt.ea = T(4.0e7); lt.dampingBA = T(-0.05)
    lt.cdNormal = T(1.6); lt.cdAxial = T(0.05); lt.caNormal = T(1); lt.caAxial = T(0)
    lt.seabedMuAxial = T(0.2); lt.seabedMuTransverse = T(0.5)
    for d in [vec3(T(1), T(0), T(0)), vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(-1))]:
      discard w.addMooringLine(lt, 24, T(65),
        moorFixed(vec3(d.x * T(52), T(-29.96), d.z * T(52))), moorBody(buoy, vec3(d.x * T(1.6), T(-0.5), d.z * T(1.6))))
    var wr = initStraightRod[T](16, T(1), T(0.02), T(1200), T(5.0e6), T(0.35),
      dir = vec3(T(0.3), T(1), T(0.1)), origin = vec3(T(0), T(0.8), T(0)), iterations = 16, damping = T(1.0))
    wr.attachWeld(0'i32, buoy, vec3(T(0), T(0.8), T(0)))
    discard w.addCosseratRod(wr)
    var rod = initStraightRod[T](16, T(1), T(0.02), T(1200), T(5.0e6), T(0.35), iterations = 24, damping = T(1.5))
    rod.clampNode(0)
    discard w.addCosseratRod(rod)
    w

  proc buildRod1000Scene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg)
    var rod = initStraightRod[T](999, T(50), T(0.02), T(1200), T(5.0e6), T(0.35),
      iterations = 16, damping = T(1.0))
    rod.clampNode(0)
    discard w.addCosseratRod(rod)
    w

  proc measureOne(sceneLabel: string; wInit: PhysicsWorld[T]; records: var seq[BenchRecord]; hashOk: var bool) =
    var w = wInit
    var benchWarm2371 = initAllocAudit()
    var benchAudit2371 = initAllocAudit()
    benchWarmup(opt, benchWarm2371, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var stepSamples = newSeq[float64](iters)
    var benchStepAudit = initAllocAudit()
    var benchStepDelta: AllocDelta
    benchMeasure(opt, benchStepDelta, benchStepAudit, iters):
      for it in 0 ..< iters:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        stepSamples[it] = float64(inNanoseconds(t1 - t0)) * 1e-6
    var cp = initWorldCheckpoint[T]()
    var benchCheckpointWarm = initAllocAudit()
    benchWarmup(opt, benchCheckpointWarm, 3):
      for _ in 0 ..< 3:
        doAssert saveCheckpoint(w, cp) == seOk
        doAssert restoreCheckpoint(w, cp) == seOk
    benchCheckpointWarm.warmupSteps += benchWarm2371.warmupSteps
    benchCheckpointWarm.warmupAllocs += benchWarm2371.warmupAllocs
    benchCheckpointWarm.warmupDeallocs += benchWarm2371.warmupDeallocs
    var saveSamples = newSeq[float64](iters)
    var restoreSamples = newSeq[float64](iters)
    let hBefore = worldStateHash(w)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit2371, iters):
      for it in 0 ..< iters:
        let t0 = getMonoTime()
        doAssert saveCheckpoint(w, cp) == seOk
        let t1 = getMonoTime()
        doAssert restoreCheckpoint(w, cp) == seOk
        let t2 = getMonoTime()
        saveSamples[it] = float64(inNanoseconds(t1 - t0)) * 1e-6
        restoreSamples[it] = float64(inNanoseconds(t2 - t1)) * 1e-6
    let hAfter = worldStateHash(w)
    if opt.validateHashes and hAfter != hBefore:
      echo "HASH MISMATCH ", sceneLabel, " (", precName, ")"
      hashOk = false
    let allocPerOp = if opt.allocAudit: float64(allocs.allocs) / float64(iters) else: -1.0
    let stepStats = computeBenchStats(stepSamples)
    let saveStats = computeBenchStats(saveSamples)
    let restoreStats = computeBenchStats(restoreSamples)
    emitRecord(records, attachAudit(opt, BenchRecord(name: sceneLabel & "_step", prec: precName, threads: 1,
      stats: stepStats, allocsPerStep: (if opt.isStrict: float64(benchStepAudit.allocs) / float64(iters) else: -1.0), hashHex: toHex(hAfter, 16)), benchStepAudit, benchWarm2371))
    emitRecord(records, attachAudit(opt, BenchRecord(name: sceneLabel & "_save", prec: precName, threads: 1,
      stats: saveStats, allocsPerStep: allocPerOp, hashHex: toHex(hAfter, 16)), benchAudit2371, benchCheckpointWarm))
    emitRecord(records, attachAudit(opt, BenchRecord(name: sceneLabel & "_restore", prec: precName, threads: 1,
      stats: restoreStats, allocsPerStep: allocPerOp, hashHex: toHex(hAfter, 16)), benchAudit2371, benchCheckpointWarm))
    let stepUs = stepStats.medianMs * 1000.0
    let saveUs = saveStats.medianMs * 1000.0
    let restoreUs = restoreStats.medianMs * 1000.0
    echo "  [", sceneLabel, " ", precName, "] bytes=", checkpointLen(cp),
      " step_us=", formatFloat(stepUs, ffDecimal, 1),
      " save_us=", formatFloat(saveUs, ffDecimal, 1),
      " (", formatFloat(100.0 * saveUs / max(stepUs, 1e-6), ffDecimal, 2), "%)",
      " restore_us=", formatFloat(restoreUs, ffDecimal, 1),
      " (", formatFloat(100.0 * restoreUs / max(stepUs, 1e-6), ffDecimal, 2), "%)",
      " allocs_per_op=", (if opt.allocAudit: formatFloat(allocPerOp, ffDecimal, 2) else: "n/a")

  measureOne("snapshot_subsystems_ocean", buildOceanScene(), records, hashOk)
  measureOne("snapshot_subsystems_rod1000", buildRod1000Scene(), records, hashOk)

proc runMarineWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 54: 4 marine hulls (barge + deck crate, catamaran, capsule buoy, analytic sphere)
  ## in a 64-component directional JONSWAP sea with Prony radiation & 6x6 added mass.
  proc buildMarineWorld(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.substeps = 2
    cfg.enableSleeping = false
    result = initWorld[T](cfg = cfg, initialBodyCap = 16)
    result.reserveScratch(16, 128, 128)
    result.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(40))
    addDirectionalJonswapSpectrum(
      result.marineSystem.env, hs = T(1.0), tp = T(7.0), gamma = T(3.3),
      nFreq = 16, nDir = 4, meanDirRad = T(0.25), spreadS = T(2.0), seed = 0x54BEEF01'u64
    )
    let bargeS = boxShape(vec3(T(3.0), T(0.6), T(1.5)))
    let barge = result.createBody(defaultBodyDef[T](bargeS, btDynamic, pos = vec3(T(0), T(0.1), T(0)), mass = T(9000)))
    let mB = result.marineSystem.attachMarineBody(
      barge, hullPartFromShape(bargeS),
      addedMass = diagonalAddedMass[T](T(1800), T(6500), T(3200), T(4200), T(6000), T(11000)),
      hasAddedMass = true, useKirchhoffCoriolis = true, useFroudeKrylov = true, useLongWaveDiffraction = true,
      morison = MorisonParams[T](cdLin: T(0.2), cdQuad: T(0.8), cdAng: T(0.5), areaRef: T(6.0), lengthRef: T(3.0))
    )
    discard result.marineSystem.addPronyTerm(mB, 1, PronyTerm[T](alpha: T(0.9), beta: T(1.6), c: T(1400), s: T(300)))
    discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(0.45), T(0.35), T(0.45))), btDynamic, pos = vec3(T(0.2), T(1.06), T(-0.1)), mass = T(160)))

    let pontoon = boxShape(vec3(T(2.5), T(0.4), T(0.4)))
    let cat = result.createBody(defaultBodyDef[T](boxShape(vec3(T(2.5), T(0.4), T(1.8))), btDynamic, pos = vec3(T(9.0), T(0), T(0)), mass = T(3200)))
    discard result.marineSystem.attachMarineBody(
      cat,
      [hullPartFromShape(pontoon, localPos = vec3(T(0), T(0), T(-1.4))),
       hullPartFromShape(pontoon, localPos = vec3(T(0), T(0), T(1.4)))],
      addedMass = diagonalAddedMass[T](T(600), T(2400), T(1500), T(3200), T(2800), T(4200)),
      hasAddedMass = true, useFroudeKrylov = true,
      morison = MorisonParams[T](cdLin: T(0.15), cdQuad: T(0.6), cdAng: T(0.4), areaRef: T(4.0), lengthRef: T(2.5))
    )

    let capS = capsuleShape(T(0.8), T(0.4))
    let capB = result.createBody(defaultBodyDef[T](capS, btDynamic, pos = vec3(T(-6.0), T(0), T(-3.0)), mass = T(500)))
    discard result.marineSystem.attachMarineBody(
      capB, hullPartFromShape(capS),
      addedMass = diagonalAddedMass[T](T(200), T(350), T(200), T(80), T(60), T(80)),
      hasAddedMass = true, useFroudeKrylov = true,
      morison = MorisonParams[T](cdLin: T(0.1), cdQuad: T(0.6), cdAng: T(0.3), areaRef: T(1.5), lengthRef: T(1.6))
    )

    let sphS = sphereShape(T(0.6))
    let sphB = result.createBody(defaultBodyDef[T](sphS, btDynamic, pos = vec3(T(-6.0), T(0), T(3.0)), mass = T(450)))
    discard result.marineSystem.attachMarineBody(
      sphB, hullPartFromShape(sphS),
      addedMass = sphereAddedMass[T](T(1025), T(0.6)),
      hasAddedMass = true, useFroudeKrylov = false, useLongWaveDiffraction = true,
      morison = MorisonParams[T](cdLin: T(0.1), cdQuad: T(0.5), cdAng: T(0.2), areaRef: T(1.13), lengthRef: T(1.2))
    )

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames
  var refHash = 0'u64

  block:
    var w = buildMarineWorld()
    var benchWarm2477 = initAllocAudit()
    var benchAudit2477 = initAllocAudit()
    benchWarmup(opt, benchWarm2477, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit2477, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = worldStateHash(w)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "marine_world",
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(refHash, 16),
    ), benchAudit2477, benchWarm2477))

  for nt in selectedThreadCounts(opt):
    var w = buildMarineWorld()
    var pool = initForkJoinPool(nt)
    var benchWarm2500 = initAllocAudit()
    var benchAudit2500 = initAllocAudit()
    benchWarmup(opt, benchWarm2500, warmup):
      for _ in 0 ..< warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit2500, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = worldStateHash(w)
    pool.shutdown()
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH marine_world (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "marine_world_par",
      prec: precName,
      threads: nt,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit2500, benchWarm2500))

proc runMooringWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 56: 4 catenary mooring lines x 32 segments + marine buoy in JONSWAP sea + current.
  proc buildMooringWorld(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.substeps = 2
    cfg.enableSleeping = false
    result = initWorld[T](cfg = cfg, initialBodyCap = 16)
    result.reserveScratch(16, 128, 128)
    result.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(30))
    addDirectionalJonswapSpectrum(
      result.marineSystem.env, hs = T(1.0), tp = T(6.5), gamma = T(3.3),
      nFreq = 8, nDir = 4, meanDirRad = T(0.2), spreadS = T(2.0), seed = 0x56BEEF01'u64
    )
    let buoyS = boxShape(vec3(T(2.0), T(0.8), T(2.0)))
    let buoy = result.createBody(defaultBodyDef[T](buoyS, btDynamic, pos = vec3(T(0), T(0), T(0)), mass = T(8000)))
    discard result.marineSystem.attachMarineBody(
      buoy, hullPartFromShape(buoyS),
      addedMass = diagonalAddedMass[T](T(2000), T(6000), T(2000), T(3500), T(3500), T(3500)),
      hasAddedMass = true, useFroudeKrylov = true,
      morison = MorisonParams[T](cdLin: T(0.2), cdQuad: T(0.8), cdAng: T(0.4), areaRef: T(4.0), lengthRef: T(4.0))
    )
    result.setMooringEnvironment(waterY = T(0), rho = T(1025), depth = T(30), seabedEnabled = true, useMarineEnv = true)
    result.setMooringCurrent(vec3(T(0.6), T(0), T(0.15)))
    var lt = defaultMoorLineType[T]()
    lt.diameter = T(0.08)
    lt.massPerLen = T(35)
    lt.ea = T(4e7)
    lt.dampingBA = T(-0.05)
    lt.seabedMuAxial = T(0.2)
    lt.seabedMuTransverse = T(0.5)
    for d in [vec3(T(1), T(0), T(0)), vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(-1))]:
      discard result.addMooringLine(
        lt, 32, T(65),
        moorFixed(vec3(d.x * T(52), T(-29.96), d.z * T(52))),
        moorBody(buoy, vec3(d.x * T(1.6), T(-0.5), d.z * T(1.6)))
      )

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames
  var refHash = 0'u64

  block:
    var w = buildMooringWorld()
    var benchWarm2573 = initAllocAudit()
    var benchAudit2573 = initAllocAudit()
    benchWarmup(opt, benchWarm2573, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit2573, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = worldStateHash(w)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "mooring_world",
      prec: precName,
      threads: 1,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(refHash, 16),
    ), benchAudit2573, benchWarm2573))

  for nt in selectedThreadCounts(opt):
    var w = buildMooringWorld()
    var pool = initForkJoinPool(nt)
    var benchWarm2596 = initAllocAudit()
    var benchAudit2596 = initAllocAudit()
    benchWarmup(opt, benchWarm2596, warmup):
      for _ in 0 ..< warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit2596, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = worldStateHash(w)
    pool.shutdown()
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH mooring_world (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: "mooring_world_par",
      prec: precName,
      threads: nt,
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit2596, benchWarm2596))

proc runPropulsionWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 58: 100 KVLCC2-like hulls, each with 1 propeller + 1 slipstream rudder + MMG hull.
  proc buildPropulsionWorld(parallel: bool; threads: int): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.substeps = 2
    cfg.enableSleeping = false
    result = initWorld[T](cfg = cfg, initialBodyCap = 128)
    result.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(100))
    let height = T(0.92)
    let shape = boxShape(vec3(T(3.5), height / T(2), T(0.635)))
    let dEq = T(3.27 / (7.0 * 1.27))
    for k in 0 ..< 100:
      let x = T(float(k mod 10) * 12.0)
      let z = T(float(k div 10) * 6.0)
      let b = result.createBody(defaultBodyDef[T](shape, btDynamic, pos = vec3(x, height / T(2) - dEq, z), mass = T(3351.75)))
      discard result.marineSystem.attachMarineBody(b, hullPartFromShape(shape), useFroudeKrylov = false)
      result.attachHullMmg(b, mpProp.kvlcc2L7Hull[T](), vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)))
      let p = result.attachPropeller(b, vec3(T(-4.83), T(0), T(0)), vec3(T(1), T(0), T(0)),
        T(0.216), T(0.40), T(0.220), T(-0.69), mpProp.kvlcc2L7PropellerCurve[T](), shaftTau = T(0.5))
      let r = result.attachRudder(b, p, mpProp.kvlcc2L7Rudder[T](), maxRate = T(0.2758))
      result.setPropellerRps(p, T(17.95))
      result.setRudderAngle(r, T(if k mod 2 == 0: 0.6109 else: -0.6109))
      discard result.setBodyLinVel(b, vec3(T(1.179), T(0), T(0)))

  let dt = T(1.0 / 60.0)
  let warmup = max(1, opt.warmup)
  let frames = max(1, opt.frames)
  var refHash = 0'u64
  block:
    var w = buildPropulsionWorld(false, 1)
    var benchWarm2654 = initAllocAudit()
    var benchAudit2654 = initAllocAudit()
    benchWarmup(opt, benchWarm2654, warmup):
      for _ in 0 ..< warmup:
        w.step(dt)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit2654, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.step(dt)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    refHash = worldStateHash(w)
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(name: "propulsion_world", prec: precName, threads: 1,
      stats: computeBenchStats(samples), allocsPerStep: allocPerStep, hashHex: toHex(refHash, 16)), benchAudit2654, benchWarm2654))

  for nt in selectedThreadCounts(opt):
    var w = buildPropulsionWorld(true, nt)
    var pool = initForkJoinPool(nt)
    var benchWarm2670 = initAllocAudit()
    var benchAudit2670 = initAllocAudit()
    benchWarmup(opt, benchWarm2670, warmup):
      for _ in 0 ..< warmup:
        w.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit2670, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = worldStateHash(w)
    pool.shutdown()
    if opt.validateHashes and h != refHash:
      echo "HASH MISMATCH propulsion_world (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(name: "propulsion_world_par", prec: precName, threads: nt,
      stats: computeBenchStats(samples), allocsPerStep: allocPerStep, hashHex: toHex(h, 16)), benchAudit2670, benchWarm2670))

  # Kernel cost: propeller + slipstream + rudder + MMG hull evaluation per body.
  block:
    let pc = mpProp.kvlcc2L7PropellerCurve[T]()
    let rc = mpProp.kvlcc2L7Rudder[T]()
    let hc = mpProp.kvlcc2L7Hull[T]()
    let nEval = 200_000
    var acc = T(0)
    let t0 = getMonoTime()
    for k in 0 ..< nEval:
      let u = T(1.0) + T(k mod 100) * T(0.001)
      let pe = mpProp.evalPropeller(pc, T(0.6) * u, T(17.95), T(0.216), T(1025))
      let ur = mpProp.rudderSlipstreamUR(T(0.6) * u, T(0.6) * u, T(17.95), pe.thrust, T(0.216), T(1025),
        rc.kappa, rc.etaRatio, rc.eps, rc.blendCosBeta)
      let rf = mpProp.evalRudderMmg(rc, T(1025), ur, u, T(0.05), T(0.1), T(0.3))
      let hf = mpProp.evalHullMmg(hc, T(1025), u, T(-0.05), T(0.1))
      acc += pe.thrust + ur + rf.fN + hf.x
    let t1 = getMonoTime()
    let nsPer = float64(inNanoseconds(t1 - t0)) / float64(nEval)
    var samples = @[nsPer]
    if acc == T(123456789): echo "unreachable"
    emitRecord(records, BenchRecord(name: "propulsion_kernel_ns_per_body", prec: precName, threads: 1,
      stats: computeBenchStats(samples), allocsPerStep: -1.0, hashHex: "-"))


proc runSteepWavesBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
) =
  ## Build Slice 60: eval throughput (ms per 1e6 points) for linear Airy, Stokes-5, and Gerstner.
  const nPts = 200_000
  const scaleTo1M = 1_000_000.0 / float64(nPts)
  var sysLin = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(50))
  let omega = T(2.0 * PI / 7.0)
  discard sysLin.env.addAiryWave(T(1.5), omega, T(0), T(1), T(0))

  var sysS5 = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(50))
  sysS5.setStokes5Wave(height = T(3.0), period = T(7.0), dirX = T(1), dirZ = T(0))

  var sysGer = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(50))
  sysGer.setGerstnerWave(height = T(3.0), period = T(7.0), dirX = T(1), dirZ = T(0))

  var pts = newSeq[MarVec3[T]](nPts)
  for i in 0 ..< nPts:
    let x = T(float64(i mod 1000) * 0.1)
    let y = T(-1.0 - float64((i div 1000) mod 20) * 0.5)
    pts[i] = marVec3(x, y, T(0))

  let nTrials = max(1, min(5, opt.frames))
  for (label, sys) in [("steep_waves_linear_ms_per_1M", sysLin),
                       ("steep_waves_stokes5_ms_per_1M", sysS5),
                       ("steep_waves_gerstner_ms_per_1M", sysGer)]:
    var samples = newSeq[float64](nTrials)
    var acc = T(0)
    for tr in 0 ..< nTrials:
      let t0 = getMonoTime()
      let tVal = T(0.5 + float64(tr) * 0.1)
      for i in 0 ..< nPts:
        let kin = evalSeaKinematics(sys, pts[i], tVal, true)
        acc += kin.vel.x + kin.vel.y + kin.pDyn * T(1e-4)
      let t1 = getMonoTime()
      samples[tr] = (float64(inNanoseconds(t1 - t0)) * 1e-6) * scaleTo1M
    if acc == T(987654321): echo "unreachable"
    emitRecord(records, BenchRecord(name: label, prec: precName, threads: 1,
      stats: computeBenchStats(samples), allocsPerStep: -1.0, hashHex: "-"))

  # Build Slice 62: Fourier stream-function solve time (N = 16/32/56) and eval throughput.
  block:
    var solveCases: seq[tuple[label: string, hd, ld: float64, n: int]] = @[]
    solveCases.add(("streamfn_solve_N16_ms", 0.3, 6.0, 16))
    solveCases.add(("streamfn_solve_N32_ms", 0.3, 20.0, 32))
    solveCases.add(("streamfn_solve_N56_ms", 0.3, 50.0, 56))
    let firstPrec = if opt.prec == "both": "f32" else: opt.prec
    if not opt.isStrict or precName == firstPrec:
      for cse in solveCases:
        var ss = newSeq[float64](nTrials)
        for tr in 0 ..< nTrials:
          let t0 = getMonoTime()
          let (wv, stt) = solveStreamFunction[float64](cse.hd, 1.0, cse.ld, sfiLength, n = cse.n)
          let t1 = getMonoTime()
          if stt != sfOk or wv.n != cse.n: echo "streamfn solve unexpected status ", stt
          ss[tr] = float64(inNanoseconds(t1 - t0)) * 1e-6
        emitRecord(records, BenchRecord(name: cse.label, prec: "f64", threads: 1,
          stats: computeBenchStats(ss), allocsPerStep: -1.0, hashHex: "-"))
    var sysSf = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(4))
    sysSf.setStreamFunctionWave(height = T(1.2), period = T(9.0), dirX = T(1), dirZ = T(0))
    var ptsSf = newSeq[MarVec3[T]](nPts)
    for i in 0 ..< nPts:
      let x = T(float64(i mod 1000) * 0.1)
      let y = T(-0.2 - float64((i div 1000) mod 20) * 0.15)
      ptsSf[i] = marVec3(x, y, T(0))
    var samplesSf = newSeq[float64](nTrials)
    var accSf = T(0)
    for tr in 0 ..< nTrials:
      let t0 = getMonoTime()
      let tVal = T(0.5 + float64(tr) * 0.1)
      for i in 0 ..< nPts:
        let kin = evalSeaKinematics(sysSf, ptsSf[i], tVal, true)
        accSf += kin.vel.x + kin.vel.y + kin.pDyn * T(1e-4)
      let t1 = getMonoTime()
      samplesSf[tr] = (float64(inNanoseconds(t1 - t0)) * 1e-6) * scaleTo1M
    if accSf == T(987654321): echo "unreachable"
    emitRecord(records, BenchRecord(name: "steep_waves_streamfn_ms_per_1M", prec: precName, threads: 1,
      stats: computeBenchStats(samplesSf), allocsPerStep: -1.0, hashHex: "-"))

proc runGranularPourBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 64: 216 Hertz-Mindlin grains pouring onto a static floor and a dynamic box inside 4 plane walls.
  proc buildScene(): PhysicsWorld[T] =
    var wCfg = defaultSolverConfig[T]()
    wCfg.enableSleeping = false
    wCfg.gravity = vec3(T(0), T(-9.81), T(0))
    wCfg.substeps = 2
    result = initWorld[T](cfg = wCfg, initialBodyCap = 8)
    discard result.createStaticBox(vec3(T(0.5), T(0.05), T(0.5)), vec3(T(0.04), T(-0.05), T(0.04)))
    discard result.createBoxBody(vec3(T(0.015), T(0.015), T(0.015)), vec3(T(0.04), T(0.015), T(0.04)), mass = T(0.05))
    var g = initGranularSystem[T]()
    let mat = g.addGranularMaterial(initGranularMaterial(T(1e6), T(0.3), T(2500), T(0.4), T(0.5), T(0.1)))
    for i in 0 ..< 6:
      for j in 0 ..< 6:
        for k in 0 ..< 6:
          discard g.addGrain(vec3(T(0.007) + T(i) * T(0.0132), T(0.05) + T(k) * T(0.0132), T(0.007) + T(j) * T(0.0132)),
                             T(0.0055 + 0.0005 * float((i + 2 * j + 3 * k) mod 3)), mat)
    discard g.addGranularPlane(zeroVec3[T](), vec3(T(1), T(0), T(0)))
    discard g.addGranularPlane(zeroVec3[T](), vec3(T(0), T(0), T(1)))
    discard g.addGranularPlane(vec3(T(0.08), T(0), T(0.08)), vec3(T(-1), T(0), T(0)))
    discard g.addGranularPlane(vec3(T(0.08), T(0), T(0.08)), vec3(T(0), T(0), T(-1)))
    discard result.addGranularSystem(g)

  let dt = T(1.0 / 120.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm2824 = initAllocAudit()
  var benchAudit2824 = initAllocAudit()
  benchWarmup(opt, benchWarm2824, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit2824, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH granular_pour (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "granular_pour",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit2824, benchWarm2824))

proc runCfdDemBedBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 80: 288 grains settling through water in a closed 8x16x8 MAC tank,
  ## two-way coupled by unresolved CFD-DEM (Gidaspow drag, face-eps projection).
  proc buildScene(): PhysicsWorld[T] =
    let h = 0.004
    var wCfg = defaultSolverConfig[T]()
    wCfg.gravity = vec3(T(0), T(-9.81), T(0))
    wCfg.substeps = 1
    result = initWorld[T](wCfg)
    var ec = defaultEulerianConfig[T](8, 16, 8, T(h))
    ec.fluidDensity = T(1000)
    ec.nu = T(0.001 / 1000.0)
    ec.applyGravity = true
    let fh = result.addEulerianFluid(initEulerianFluid(ec))
    var gc = initGranularConfig[T]()
    gc.stiffnessScale = T(0.0001)
    var g = initGranularSystem[T](gc)
    let mat = g.addGranularMaterial(initGranularMaterial(T(1e6), T(0.3), T(2500), T(0.2), T(0.5), T(0.1)))
    for k in 0 ..< 6:
      for j in 0 ..< 8:
        for i in 0 ..< 6:
          discard g.addGrain(vec3(T((float(i) + 0.5) * 8 * h / 6), T(0.5 * h + (float(j) + 0.5) * 12 * h / 8),
                                  T((float(k) + 0.5) * 8 * h / 6)), T(0.0005), mat)
    discard g.addGranularPlane(zeroVec3[T](), vec3(T(0), T(1), T(0)))
    let gh = result.addGranularSystem(g)
    var cfg = initCfdDemConfig[T](T(0.001))
    cfg.closure = cdGidaspow
    discard result.coupleGranularFluid(gh, fh, cfg)

  let dt = T(1.0 / 240.0)
  let warmup = max(opt.warmup, 60)
  let frames = opt.frames

  var w = buildScene()
  var benchWarm2893 = initAllocAudit()
  var benchAudit2893 = initAllocAudit()
  benchWarmup(opt, benchWarm2893, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit2893, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH cfd_dem_bed (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "cfd_dem_bed",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit2893, benchWarm2893))

proc runEulerianSmoke32Bench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 66: 32^3 MAC-grid smoke (MacCormack, buoyancy, vorticity confinement, implicit viscosity)
  ## around a kinematic box driven through PhysicsWorld.step().
  proc buildScene(): (PhysicsWorld[T], BodyHandle) =
    var wCfg = defaultSolverConfig[T]()
    wCfg.enableSleeping = false
    wCfg.gravity = vec3(T(0), T(-9.81), T(0))
    wCfg.substeps = 1
    var w = initWorld[T](cfg = wCfg, initialBodyCap = 4)
    var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.08), T(0.08), T(0.08))), btKinematic, vec3(T(0.3), T(0.6), T(0.5)))
    bd.linVel = vec3(T(0.2), T(0), T(0))
    let box = w.createBody(bd)
    var cfg = defaultEulerianConfig[T](32, 32, 32, T(1) / T(32))
    cfg.buoyAlpha = T(0.1); cfg.buoyBeta = T(1); cfg.vorticityEps = T(0.2); cfg.nu = T(1e-3)
    var f = initEulerianFluid(cfg)
    f.addSmokeSphere(vec3(T(0.5), T(0.25), T(0.5)), T(0.15), T(1), T(1))
    discard w.addEulerianFluid(f)
    (w, box)

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 5)
  let frames = opt.frames
  proc drive(w: var PhysicsWorld[T]; box: BodyHandle; s: int) =
    discard w.setBodyPos(box, vec3(T(0.3) + T(0.2) * T(s) * dt, T(0.6), T(0.5)))
    w.step(dt)

  var (w, box) = buildScene()
  var benchWarm2955 = initAllocAudit()
  var benchAudit2955 = initAllocAudit()
  benchWarmup(opt, benchWarm2955, warmup):
    for s in 0 ..< warmup:
      w.drive(box, s)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit2955, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.drive(box, warmup + fr)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var (w2, box2) = buildScene()
    for s in 0 ..< (warmup + frames):
      w2.drive(box2, s)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH eulerian_smoke_32 (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "eulerian_smoke_32",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit2955, benchWarm2955))


proc runEulerianTwoWay32Bench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 68: 32^3 closed water tank with 3 two-way coupled spheres (rho_s/rho_f = 0.5, 1, 4),
  ## matrix-free coupled CG pressure solve, driven through PhysicsWorld.step().
  proc buildScene(): PhysicsWorld[T] =
    var wCfg = defaultSolverConfig[T]()
    wCfg.enableSleeping = false
    wCfg.gravity = vec3(T(0), T(0), T(-9.81))
    wCfg.substeps = 1
    var w = initWorld[T](cfg = wCfg, initialBodyCap = 8)
    let h = T(1) / T(32)
    var cfg = defaultEulerianConfig[T](32, 32, 32, h)
    cfg.fluidDensity = T(1000)
    let fh = w.addEulerianFluid(initEulerianFluid(cfg))
    discard w.createBody(defaultBodyDef[T](boxShape[T](vec3(T(0.6), T(0.6), h)), btStatic, vec3(T(0.5), T(0.5), h)))
    let r = T(4) * h
    let vol = T(4.0 / 3.0 * PI) * r * r * r
    for (ratio, x) in [(T(0.5), T(0.25)), (T(1), T(0.5)), (T(4), T(0.75))]:
      let b = w.createBody(defaultBodyDef[T](sphereShape(r), btDynamic, vec3(x, T(0.5), T(0.5)),
                                             mass = ratio * T(1000) * vol))
      w.setEulerianTwoWay(fh, b)
    w

  let dt = T(1.0 / 60.0)
  let warmup = max(opt.warmup, 10)
  let frames = opt.frames
  var w = buildScene()
  var benchWarm3017 = initAllocAudit()
  var benchAudit3017 = initAllocAudit()
  benchWarmup(opt, benchWarm3017, warmup):
    for s in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit3017, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var w2 = buildScene()
    for s in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH eulerian_two_way_32 (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  stderr.writeLine &"eulerian_two_way_32 ({precName}): warmup={warmup} frames={frames} last-step fluidSubsteps={w.eulerianFluids[0].stats.substeps} last-step cgIters={w.eulerianFluids[0].stats.cgIters}"
  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "eulerian_two_way_32",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit3017, benchWarm3017))
proc runEulerianFreeSurface32Bench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 70: 32^3 closed free-surface tank with three two-way coupled spheres.
  proc buildScene(): (PhysicsWorld[T], EulerianHandle) =
    var wCfg = defaultSolverConfig[T]()
    wCfg.enableSleeping = false
    wCfg.gravity = vec3(T(0), T(0), T(-9.81))
    wCfg.substeps = 1
    var w = initWorld[T](cfg = wCfg, initialBodyCap = 8)
    let h = T(1) / T(32)
    var cfg = defaultEulerianConfig[T](32, 32, 32, h)
    cfg.fluidDensity = T(1000)
    let fh = w.addEulerianFluid(initEulerianFluid(cfg))
    w.setEulerianFreeSurface(fh, defaultFreeSurfaceConfig[T]())
    let r = T(0.1)
    let vol = T(4.0 / 3.0 * PI) * r * r * r
    for (ratio, x, z) in [(T(0.5), T(0.25), T(0.5)), (T(1), T(0.5), T(0.5)), (T(2), T(0.75), T(0.7))]:
      let b = w.createBody(defaultBodyDef[T](sphereShape(r), btDynamic, vec3(x, T(0.5), z),
                                             mass = ratio * T(1000) * vol))
      w.setEulerianTwoWay(fh, b)
    for i in 0 ..< 32:
      let x = (float64(i) + 0.5) / 32.0
      let surface = 0.5 + 0.03 * cos(PI * x)
      w.fillEulerianLiquid(fh, vec3(T(i) * h, T(0), T(0)), vec3(T(i + 1) * h, T(1), T(surface)))
    (w, fh)

  let dt = T(1.0 / 60.0)
  var warmup = 3
  var frames = 10
  for i in 1 .. paramCount():
    if paramStr(i).startsWith("--warmup="): warmup = opt.warmup
    if paramStr(i).startsWith("--frames="): frames = opt.frames
  if opt.isStrict:
    warmup = opt.warmup
    frames = opt.frames
  var (w, fh) = buildScene()
  var benchWarm3087 = initAllocAudit()
  var benchAudit3087 = initAllocAudit()
  benchWarmup(opt, benchWarm3087, warmup):
    for _ in 0 ..< warmup:
      w.step(dt)
  var samples = newSeq[float64](frames)
  var substeps = newSeq[int](frames)
  var cg = newSeq[int](frames)
  var retries = newSeq[int](frames)
  var allocs: AllocDelta
  benchMeasure(opt, allocs, benchAudit3087, frames):
    for fr in 0 ..< frames:
      let t0 = getMonoTime()
      w.step(dt)
      let t1 = getMonoTime()
      samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
      substeps[fr] = w.eulerian(fh).stats.substeps
      cg[fr] = w.eulerian(fh).stats.cgIters
      retries[fr] = w.eulerian(fh).freeSurface.stats.pressureRetries
  let refHash = worldStateHash(w)

  if opt.validateHashes:
    var (w2, _) = buildScene()
    for _ in 0 ..< (warmup + frames):
      w2.step(dt)
    let h2 = worldStateHash(w2)
    if h2 != refHash:
      echo "HASH MISMATCH eulerian_free_surface_32 (", precName, "): ", toHex(h2, 16), " != ", toHex(refHash, 16)
      hashOk = false

  var sumSub, sumCg, sumRetry = 0
  for fr in 0 ..< frames:
    sumSub += substeps[fr]; sumCg += cg[fr]; sumRetry += retries[fr]
  let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "eulerian_free_surface_32",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(refHash, 16),
  ), benchAudit3087, benchWarm3087))
  stderr.writeLine &"eulerian_free_surface_32 ({precName}): warmup={warmup} frames={frames} fluidSubsteps/step={float64(sumSub)/float64(max(1,frames)):.2f} cgIters/step={float64(sumCg)/float64(max(1,frames)):.2f} retries={sumRetry}"

proc runTendonWorldBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 74: 100 wrapped tendons, serial and four-thread islands.
  let dt = T(1.0 / 60.0)
  let warmup = opt.warmup
  let frames = opt.frames
  var refHash = 0'u64
  var counts = @[0, 4]
  if opt.threads != "all" and parseInt(opt.threads) != 4:
    counts.add(max(1, parseInt(opt.threads)))
  for nt in counts:
    var w = buildTendonWorld[T]()
    var pool: ForkJoinPool
    if nt > 0: pool = initForkJoinPool(nt)
    var benchWarm3143 = initAllocAudit()
    var benchAudit3143 = initAllocAudit()
    benchWarmup(opt, benchWarm3143, warmup):
      for _ in 0 ..< warmup:
        if nt == 0: w.step(dt)
        else: w.stepParallel(dt, pool)
    var samples = newSeq[float64](frames)
    var allocs: AllocDelta
    benchMeasure(opt, allocs, benchAudit3143, frames):
      for f in 0 ..< frames:
        let t0 = getMonoTime()
        if nt == 0: w.step(dt)
        else: w.stepParallel(dt, pool)
        let t1 = getMonoTime()
        samples[f] = float64(inNanoseconds(t1 - t0)) * 1e-6
    let h = worldStateHash(w)
    if nt > 0: pool.shutdown()
    if nt == 0:
      refHash = h
    elif opt.validateHashes and h != refHash:
      echo "HASH MISMATCH tendon_world (", precName, " T=", nt, "): ", toHex(h, 16), " != ", toHex(refHash, 16)
      hashOk = false
    for t in w.tendonHandles():
      let info = w.tendonInfo(t)
      if not info.geometryValid or classify(info.length) in {fcNan, fcInf, fcNegInf}:
        echo "INVALID tendon_world geometry (", precName, ")"
        hashOk = false
        break
    if opt.allocAudit and not opt.isStrict and allocs.allocs != 0:
      echo "ALLOCATIONS tendon_world (", precName, " T=", nt, "): ", allocs.allocs
      hashOk = false
    let allocPerStep = if opt.allocAudit: float64(allocs.allocs) / float64(max(1, frames)) else: -1.0
    emitRecord(records, attachAudit(opt, BenchRecord(
      name: (if nt == 0: "tendon_world" else: "tendon_world_par"),
      prec: precName,
      threads: max(1, nt),
      stats: computeBenchStats(samples),
      allocsPerStep: allocPerStep,
      hashHex: toHex(h, 16),
    ), benchAudit3143, benchWarm3143))

proc runFreeSurfaceRestingBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 75: resting-mode (escape-only clamp + angular predictor) free-surface tank, 20x12x24, h = 1/32,
  ## heavy cube resting on the floor after a drop. Serial; reported hash checked against a rerun.
  proc buildScene(): PhysicsWorld[T] =
    var wCfg = defaultSolverConfig[T]()
    wCfg.enableSleeping = false
    wCfg.gravity = vec3(T(0), T(0), T(-9.81))
    wCfg.substeps = 1
    var w = initWorld[T](cfg = wCfg, initialBodyCap = 16)
    var cfg = defaultEulerianConfig[T](20, 12, 24, T(1) / T(32))
    cfg.fluidDensity = T(1000)
    let fh = w.addEulerianFluid(initEulerianFluid(cfg))
    var fs = defaultFreeSurfaceConfig[T]()
    fs.containToleranceCells = T(0.5)
    w.setEulerianFreeSurface(fh, fs)
    let side = T(0.25)
    let b = w.createBody(defaultBodyDef[T](boxShape(vec3(side/2, side/2, side/2)), btDynamic,
                                           vec3(T(0.3125), T(0.1875), T(0.30)), mass = T(2000) * side*side*side))
    w.setEulerianTwoWay(fh, b)
    w.fillEulerianLiquid(fh, vec3(T(0), T(0), T(0)), vec3(T(0.625), T(0.375), T(0.53)))
    w

  let dt = T(1.0 / 60.0)
  var warmup = 30
  var frames = 30
  for i in 1 .. paramCount():
    if paramStr(i).startsWith("--warmup="): warmup = opt.warmup
    if paramStr(i).startsWith("--frames="): frames = opt.frames
  if opt.isStrict:
    warmup = opt.warmup
    frames = opt.frames
  var benchWarm3215 = initAllocAudit()
  var benchAudit3215 = initAllocAudit()
  var hashes: array[2, uint64]
  var samples = newSeq[float64](frames)
  var allocCount = 0
  for run in 0 .. 1:
    var w = buildScene()
    if run == 0:
      benchWarmup(opt, benchWarm3215, warmup):
        for _ in 0 ..< warmup:
          w.step(dt)
    else:
      for _ in 0 ..< warmup: w.step(dt)
    var allocs: AllocDelta
    if run == 0:
      benchMeasure(opt, allocs, benchAudit3215, frames):
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          w.step(dt)
          let t1 = getMonoTime()
          if run == 0: samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    else:
      allocs = measureAllocDelta:
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          w.step(dt)
          let t1 = getMonoTime()
          if run == 0: samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    if run == 0: allocCount = allocs.allocs
    hashes[run] = worldStateHash(w)
  if opt.validateHashes and hashes[0] != hashes[1]:
    echo "HASH MISMATCH free_surface_resting (", precName, "): ", toHex(hashes[0], 16), " != ", toHex(hashes[1], 16)
    hashOk = false
  let allocPerStep = if opt.allocAudit: float64(allocCount) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "free_surface_resting",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(hashes[0], 16),
  ), benchAudit3215, benchWarm3215))

proc runHydroelasticStackBench[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  ## Slice 76: 10-box stack alternating compliant (E = 1e6 Pa, d = 10 s/m) and rigid-material boxes on a
  ## static floor, plus 50 compliant spheres (5 x 10 grid) beside it. Serial (hydro worlds run the serial
  ## substep path); reported hash checked against a rerun.
  proc buildScene(): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableSleeping = false
    cfg.gravity = vec3(T(0), T(0), T(-9.81))
    cfg.substeps = 4
    var w = initWorld[T](cfg = cfg, initialBodyCap = 64)
    discard w.createStaticBox(vec3(T(5), T(5), T(0.5)), vec3(T(0), T(0), T(-0.5)), friction = T(0.5))
    let soft = HydroMaterial[T](modulus: T(1e6), dissipation: T(10), friction: T(0.5), resolution: 16)
    let rigid = HydroMaterial[T](rigid: true, friction: T(0.5), resolution: 16)
    for i in 0 ..< 10:
      var bd = defaultBodyDef[T](boxShape[T](vec3(T(0.1), T(0.1), T(0.05))), btDynamic,
                                 vec3(T(0), T(0), T(0.05) + T(0.1) * T(i)))
      bd.mass = T(1)
      let b = w.createBody(bd)
      w.setHydroelastic(b, (if i mod 2 == 0: soft else: rigid))
    for i in 0 ..< 50:
      var bd = defaultBodyDef[T](sphereShape[T](T(0.04)), btDynamic,
                                 vec3(T(0.5) + T(0.1) * T(i mod 5), T(-0.45) + T(0.1) * T(i div 5), T(0.04)))
      bd.mass = T(0.3)
      let s = w.createBody(bd)
      w.setHydroelastic(s, soft)
    w

  let dt = T(1.0 / 60.0)
  var warmup = 60
  var frames = 120
  for i in 1 .. paramCount():
    if paramStr(i).startsWith("--warmup="): warmup = opt.warmup
    if paramStr(i).startsWith("--frames="): frames = opt.frames
  if opt.isStrict:
    warmup = opt.warmup
    frames = opt.frames
  var benchWarm3280 = initAllocAudit()
  var benchAudit3280 = initAllocAudit()
  var hashes: array[2, uint64]
  var samples = newSeq[float64](frames)
  var allocCount = 0
  for run in 0 .. 1:
    var w = buildScene()
    if run == 0:
      benchWarmup(opt, benchWarm3280, warmup):
        for _ in 0 ..< warmup:
          w.step(dt)
    else:
      for _ in 0 ..< warmup: w.step(dt)
    var allocs: AllocDelta
    if run == 0:
      benchMeasure(opt, allocs, benchAudit3280, frames):
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          w.step(dt)
          let t1 = getMonoTime()
          if run == 0: samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    else:
      allocs = measureAllocDelta:
        for fr in 0 ..< frames:
          let t0 = getMonoTime()
          w.step(dt)
          let t1 = getMonoTime()
          if run == 0: samples[fr] = float64(inNanoseconds(t1 - t0)) * 1e-6
    if run == 0:
      allocCount = allocs.allocs
      if opt.allocAudit:
        echo "ALLOCATIONS hydroelastic_stack (", precName, "): ", allocs.allocs, " patches=", w.hydroStats.patches
    hashes[run] = worldStateHash(w)
  if opt.validateHashes and hashes[0] != hashes[1]:
    echo "HASH MISMATCH hydroelastic_stack (", precName, "): ", toHex(hashes[0], 16), " != ", toHex(hashes[1], 16)
    hashOk = false
  let allocPerStep = if opt.allocAudit: float64(allocCount) / float64(max(1, frames)) else: -1.0
  emitRecord(records, attachAudit(opt, BenchRecord(
    name: "hydroelastic_stack",
    prec: precName,
    threads: 1,
    stats: computeBenchStats(samples),
    allocsPerStep: allocPerStep,
    hashHex: toHex(hashes[0], 16),
  ), benchAudit3280, benchWarm3280))

const DispatchSelectors = [
"rigid_pyramid", "rigid_ragdoll_islands", "bvh_scaling", "soft_snh_cube", "cloth_self_collision", "fields_yoshida4", "single_island_pile_simd", "cloth_swept_ccd", "cloth_swept_ccd_par", "terrain_heightfield", "compound_tables_8", "articulation_ragdolls_8", "rotational_ccd_blades", "pbf_dam_break_1728", "pbf_morton_mixed_16k", "pbf_morton_mixed_32k", "multiphysics_world_6way", "cosserat_rods_world", "public_api_queries_events", "mls_mpm_continuum", "ccd_small_bullets", "electromagnetics_world", "brittle_fracture_world", "aerodynamics_world", "vehicle_world", "vehicle_drivetrain", "tracked_vehicle", "tracked_vehicle_legacy", "tracked_vehicle_lowspeed", "vehicle_aero", "orbital_world", "snapshot_save_restore", "snapshot_wave2_save_restore", "snapshot_wave3_save_restore", "snapshot_subsystems", "marine_world", "mooring_world", "propulsion_world", "steep_waves_eval", "granular_pour", "eulerian_smoke_32", "eulerian_two_way_32", "eulerian_free_surface_32", "tendon_world", "free_surface_resting", "hydroelastic_stack", "cfd_dem_bed"
]

proc runAllForPrec[T: SomeFloat](
  precName: string;
  opt: BenchCliOptions;
  records: var seq[BenchRecord];
  hashOk: var bool;
) =
  let manifest = if opt.isStrict: loadAllocManifest() else: @[]
  if shouldRunScene(opt, "rigid_pyramid"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "rigid_pyramid", manifest) else: opt
    runRigidPyramid[T](precName, 10, sceneOpt, records)
    runRigidPyramid[T](precName, 15, sceneOpt, records)
  if shouldRunScene(opt, "rigid_ragdoll_islands"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "rigid_ragdoll_islands", manifest) else: opt
    runRigidMultiIsland[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "bvh_scaling"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "bvh_scaling", manifest) else: opt
    runBvhScaling[T](precName, 256, sceneOpt, records)
    runBvhScaling[T](precName, 1024, sceneOpt, records)
    runBvhScaling[T](precName, 4096, sceneOpt, records)
  if shouldRunScene(opt, "soft_snh_cube"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "soft_snh_cube", manifest) else: opt
    runSoftCube[T](precName, 3, false, sceneOpt, records, hashOk)
    runSoftCube[T](precName, 5, false, sceneOpt, records, hashOk)
    runSoftCube[T](precName, 12, true, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "cloth_self_collision"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "cloth_self_collision", manifest) else: opt
    runClothSelfCollision[T](precName, 16, sceneOpt, records)
    runClothSelfCollision[T](precName, 24, sceneOpt, records)
  if shouldRunScene(opt, "fields_yoshida4"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "fields_yoshida4", manifest) else: opt
    runFieldsYoshida4[T](precName, sceneOpt, records)
  if shouldRunScene(opt, "single_island_pile_simd"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "single_island_pile_simd", manifest) else: opt
    runSingleIslandPileSimd[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "cloth_swept_ccd"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "cloth_swept_ccd", manifest) else: opt
    runClothSweptCcd[T](precName, 16, sceneOpt, records)
  if shouldRunScene(opt, "cloth_swept_ccd_par"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "cloth_swept_ccd_par", manifest) else: opt
    runClothSweptCcdPar[T](precName, 24, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "terrain_heightfield"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "terrain_heightfield", manifest) else: opt
    runTerrainHeightFieldBench[T](precName, sceneOpt, records)
  if shouldRunScene(opt, "compound_tables_8"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "compound_tables_8", manifest) else: opt
    runCompoundTablesBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "articulation_ragdolls_8"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "articulation_ragdolls_8", manifest) else: opt
    runArticulationRagdollsBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "rotational_ccd_blades"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "rotational_ccd_blades", manifest) else: opt
    runRotationalCcdBladesBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "pbf_dam_break_1728"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "pbf_dam_break_1728", manifest) else: opt
    runPbfDamBreak1728Bench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "pbf_morton_mixed_16k"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "pbf_morton_mixed_16k", manifest) else: opt
    runPbfMortonMixedBench[T](precName, 32, 32, 16, "pbf_morton_mixed_16k", sceneOpt, records, hashOk)
  if shouldRunScene(opt, "pbf_morton_mixed_32k"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "pbf_morton_mixed_32k", manifest) else: opt
    runPbfMortonMixedBench[T](precName, 32, 32, 32, "pbf_morton_mixed_32k", sceneOpt, records, hashOk)
  if shouldRunScene(opt, "multiphysics_world_6way"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "multiphysics_world_6way", manifest) else: opt
    runMultiPhysicsWorld6WayBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "cosserat_rods_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "cosserat_rods_world", manifest) else: opt
    runCosseratRodsWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "public_api_queries_events"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "public_api_queries_events", manifest) else: opt
    runPublicApiQueriesEventsBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "mls_mpm_continuum"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "mls_mpm_continuum", manifest) else: opt
    runMlsMpmContinuumBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "ccd_small_bullets"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "ccd_small_bullets", manifest) else: opt
    runCcdSmallBulletsBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "electromagnetics_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "electromagnetics_world", manifest) else: opt
    runElectromagneticsWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "brittle_fracture_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "brittle_fracture_world", manifest) else: opt
    runBrittleFractureWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "aerodynamics_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "aerodynamics_world", manifest) else: opt
    runAerodynamicsWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "vehicle_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "vehicle_world", manifest) else: opt
    runVehicleWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "vehicle_drivetrain"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "vehicle_drivetrain", manifest) else: opt
    runVehicleDrivetrainBench[T](precName, sceneOpt, records, hashOk)
  if opt.isStrict and shouldRunScene(opt, "vehicle_aero"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "vehicle_aero", manifest) else: opt
    runVehicleDrivetrainBench[T](precName, sceneOpt, records, hashOk, aero = true)
  if shouldRunScene(opt, "tracked_vehicle"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "tracked_vehicle", manifest) else: opt
    runTrackedVehicleBench[T](precName, sceneOpt, records, hashOk)
  for trackedScene in ["tracked_vehicle_legacy", "tracked_vehicle_lowspeed"]:
    if shouldRunScene(opt, trackedScene):
      let sceneOpt = if opt.isStrict: applySceneDefaults(opt, trackedScene, manifest) else: opt
      runTrackedVehicleBench[T](precName, sceneOpt, records, hashOk, sceneName = trackedScene)
  if shouldRunScene(opt, "orbital_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "orbital_world", manifest) else: opt
    runOrbitalWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "snapshot_save_restore"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "snapshot_save_restore", manifest) else: opt
    runSnapshotSaveRestoreBench[T](precName, 100, sceneOpt, records, hashOk)
    runSnapshotSaveRestoreBench[T](precName, 1000, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "snapshot_wave2_save_restore"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "snapshot_wave2_save_restore", manifest) else: opt
    runSnapshotWave2Bench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "snapshot_wave3_save_restore"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "snapshot_wave3_save_restore", manifest) else: opt
    runSnapshotWave3Bench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "snapshot_subsystems"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "snapshot_subsystems", manifest) else: opt
    runSnapshotSubsystemBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "marine_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "marine_world", manifest) else: opt
    runMarineWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "mooring_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "mooring_world", manifest) else: opt
    runMooringWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "propulsion_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "propulsion_world", manifest) else: opt
    runPropulsionWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "steep_waves_eval"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "steep_waves_eval", manifest) else: opt
    runSteepWavesBench[T](precName, sceneOpt, records)
  if shouldRunScene(opt, "granular_pour"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "granular_pour", manifest) else: opt
    runGranularPourBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "eulerian_smoke_32"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "eulerian_smoke_32", manifest) else: opt
    runEulerianSmoke32Bench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "eulerian_two_way_32"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "eulerian_two_way_32", manifest) else: opt
    runEulerianTwoWay32Bench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "eulerian_free_surface_32"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "eulerian_free_surface_32", manifest) else: opt
    runEulerianFreeSurface32Bench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "tendon_world"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "tendon_world", manifest) else: opt
    runTendonWorldBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "free_surface_resting"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "free_surface_resting", manifest) else: opt
    runFreeSurfaceRestingBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "hydroelastic_stack"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "hydroelastic_stack", manifest) else: opt
    runHydroelasticStackBench[T](precName, sceneOpt, records, hashOk)
  if shouldRunScene(opt, "cfd_dem_bed"):
    let sceneOpt = if opt.isStrict: applySceneDefaults(opt, "cfd_dem_bed", manifest) else: opt
    runCfdDemBedBench[T](precName, sceneOpt, records, hashOk)

proc legacyMain() =
  let opt = parseBenchCli()
  var records: seq[BenchRecord] = @[]
  var hashOk = true

  echo formatMarkdownHeader()
  echo formatMarkdownSeparator()

  if shouldRunPrec(opt, "f32"):
    runAllForPrec[float32]("f32", opt, records, hashOk)
  if shouldRunPrec(opt, "f64"):
    runAllForPrec[float64]("f64", opt, records, hashOk)

  if opt.csvPath.len > 0:
    var lines = @[formatCsvHeader()]
    for r in records:
      lines.add(formatCsvRow(r.name, r.prec, r.threads, r.stats, r.allocsPerStep, r.hashHex))
    writeFile(opt.csvPath, lines.join("\n") & "\n")
    echo "Wrote CSV: ", opt.csvPath

  if not hashOk:
    quit(1)

proc strictMain() =
  var manifest: seq[AllocManifestEntry]
  var opt: BenchCliOptions
  var expected: seq[AllocExpected]
  var selected: seq[string]
  try:
    manifest = loadAllocManifest()
    if DispatchSelectors != BenchSelectors:
      raise newException(BenchUsageError, "benchmark dispatcher and selector list differ")
    opt = parseStrictBenchCli(commandLineParams(), manifest)
    expected = expandAllocManifest(manifest, opt.scene, opt.prec, opt.threads)
    selected = selectedAllocScenes(manifest, opt.scene)
    if not AllocStatsEnabled:
      raise newException(BenchUsageError, "allocation audit requires compiling with -d:nimAllocStats")
  except CatchableError as e:
    stderr.writeLine("ERROR: " & e.msg)
    quit(2)

  if opt.reportOnly:
    echo "WARNING: report-only allocation audit; allocation violations are diagnostic and do not fail this run."
  echo AllocReallocationNote
  if opt.scene == "ci":
    var excluded: seq[string]
    for name in BenchSelectors:
      if name notin selected: excluded.add(name)
    echo "CI exclusions: ", excluded.join(", ")

  var runOpt = opt
  runOpt.scene = selected.join(",")
  var records: seq[BenchRecord] = @[]
  var hashOk = true
  var executionFailed = false
  echo formatMarkdownHeader()
  echo formatMarkdownSeparator()
  try:
    if shouldRunPrec(opt, "f32"):
      runAllForPrec[float32]("f32", runOpt, records, hashOk)
    if shouldRunPrec(opt, "f64"):
      runAllForPrec[float64]("f64", runOpt, records, hashOk)
  except CatchableError as e:
    executionFailed = true
    stderr.writeLine("ERROR: benchmark execution failed: " & e.msg)

  var actual: seq[AllocGateRecord]
  for r in records:
    actual.add(AllocGateRecord(key: AllocKey(record: r.name, precision: r.prec, threads: r.threads),
                               measured: r.measured, audit: r.audit))
  var gate = evaluateAllocGate(expected, actual, hashOk, opt.reportOnly)
  var lines = @[formatCsvHeader() & ",class,effective_warmup,measured_steps,allocs,deallocs,warmup_allocs,warmup_deallocs,status"]
  for i, r in records:
    var cls = acUnclassified
    var status = "unclassified"
    for e in expected:
      if e.key == actual[i].key:
        cls = e.entry.cls
        status = evaluateOne(e.entry, actual[i]).status
        break
    let a = r.audit
    var csvStatus = status.replace(",", ";")
    if cls != acTiming:
      echo "AUDIT ", keyText(actual[i].key), " class=", className(cls),
        " effective_warmup=", a.warmupSteps, " frames=", a.steps,
        " allocs=", a.allocs, " deallocs=", a.deallocs,
        " warmup_allocs=", a.warmupAllocs, " warmup_deallocs=", a.warmupDeallocs,
        (if a.aggregateOnly: " window=aggregate" elif cls == acCheckpointWave2: " window=per-iteration-combined" else: " window=per-iteration"),
        " status=", status
    else:
      echo "AUDIT ", keyText(actual[i].key), " class=timing status=timing-only"
    lines.add(formatCsvRow(r.name, r.prec, r.threads, r.stats, r.allocsPerStep, r.hashHex) & "," &
      [className(cls), $a.warmupSteps, $a.steps, $a.allocs, $a.deallocs,
       $a.warmupAllocs, $a.warmupDeallocs, csvStatus].join(","))
  for msg in gate.messages:
    echo msg
  if opt.csvPath.len > 0:
    try:
      let parent = parentDir(opt.csvPath)
      if parent.len > 0: createDir(parent)
      writeFile(opt.csvPath, lines.join("\n") & "\n")
      echo "Wrote CSV: ", opt.csvPath
    except CatchableError as e:
      stderr.writeLine("ERROR: could not write CSV " & opt.csvPath & ": " & e.msg)
      gate.code = 2
  if executionFailed: gate.code = 2
  echo "ALLOCATION AUDIT: exit=", gate.code, " records=", records.len, " expected=", expected.len
  quit(gate.code)

proc main() =
  for arg in commandLineParams():
    if arg in ["--require-zero-alloc", "--alloc-audit", "--alloc-report-only"]:
      strictMain()
  legacyMain()

main()
