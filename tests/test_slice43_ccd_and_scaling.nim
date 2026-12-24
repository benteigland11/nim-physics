## Build Slice 43 Verification Suite:
## Small-Body CCD Tunneling Fix & 8-Thread ForkJoinPool v1.3.0 Scaling Regression Gates.
##
## Gates:
##   CCD-1: Multi-radius/speed end-to-end step() sweep (f64 & f32, warm=true/false, soCanonical/soColoredSimd)
##   CCD-2: Shallow-overlap & grazing sep in [-1e-3, +1e-3] sweep (f64 & f32, warm=true/false)
##   CCD-3: Adversarial geometry & filtering (1 cm wall, 45 deg oblique, fast-spinning blade,
##          dynamic-vs-dynamic head-on, ckTriMesh/ckHeightField/ckCompound, sensor & layer mask)
##   CCD-4: Determinism (bitwise S == T1 == T4 == T8) & 0 B steady-state allocations
##   SCALE-1: ForkJoinPool v1.3.0 unit & mode tests (bmSpinPark, bmCond, teamBarrier, defaultPhysicsThreadCount, 0 B allocs)
##   SCALE-2: 8-thread scaling regression gate (pool_micro, 1000-box pile, soft_snh_cube_n12) + bitwise S==T1==T4==T6==T8

import std/[unittest, math, monotimes, times, strformat, algorithm]
import nim_physics

proc fnvMixU64(h: var uint64; v: uint64) {.inline.} =
  h = (h xor v) * 0x100000001b3'u64

proc mixFloat[T: SomeFloat](h: var uint64; x: T) {.inline.} =
  when sizeof(T) == 4:
    let bits = if x == 0.0'f32: 0'u32 else: cast[uint32](x)
    fnvMixU64(h, uint64(bits))
  else:
    let bits = if x == 0.0'f64: 0'u64 else: cast[uint64](x)
    fnvMixU64(h, bits)

proc hashWorld[T: SomeFloat](w: PhysicsWorld[T]): uint64 =
  result = 0xcbf29ce484222325'u64
  for i in 0 ..< w.arena.len:
    let s = w.arena.sims[i]
    let st = w.arena.states[i]
    mixFloat(result, s.pos.x); mixFloat(result, s.pos.y); mixFloat(result, s.pos.z)
    mixFloat(result, s.rot.x); mixFloat(result, s.rot.y); mixFloat(result, s.rot.z); mixFloat(result, s.rot.w)
    mixFloat(result, st.linVel.x); mixFloat(result, st.linVel.y); mixFloat(result, st.linVel.z)
    mixFloat(result, st.angVel.x); mixFloat(result, st.angVel.y); mixFloat(result, st.angVel.z)

proc hashSoftBody[T: SomeFloat](sb: SoftBody[T]): uint64 =
  result = 0xcbf29ce484222325'u64
  for i in 0 ..< sb.localPos.len:
    mixFloat(result, sb.localPos[i].x); mixFloat(result, sb.localPos[i].y); mixFloat(result, sb.localPos[i].z)
    mixFloat(result, sb.vel[i].x); mixFloat(result, sb.vel[i].y); mixFloat(result, sb.vel[i].z)


# ==============================================================================
# Helper: CCD-1 & CCD-2 sphere-vs-static-wall probe
# ==============================================================================

proc runSphereWallCase[T: SomeFloat](
  radius, speed, wallThick, restitution, startGap: T;
  warm: bool;
  order: SolveOrder;
  steps: int = 5;
): tuple[tunneled: bool, maxPen: T, finalX: T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = zeroVec3[T]()
  cfg.enableWarmStarting = warm
  cfg.solveOrder = order
  var w = initWorld[T](cfg)

  let wallHalfX = wallThick * T(0.5)
  let wallCenterX = wallHalfX
  discard w.createStaticBox(
    vec3(wallHalfX, T(5.0), T(5.0)),
    vec3(wallCenterX, T(0.0), T(0.0)),
    restitution = restitution,
    friction = T(0.3),
  )

  # Place sphere so its front surface is at x = -startGap (startGap < 0 => initial overlap)
  let startX = -radius - startGap
  var def = defaultBodyDef(sphereShape(radius), btDynamic, vec3(startX, T(0.0), T(0.0)), mass = T(1.0))
  def.linVel = vec3(speed, T(0.0), T(0.0))
  def.restitution = restitution
  def.friction = T(0.3)
  def.ccdEnabled = true
  let h = w.createBody(def)

  let dt = T(1.0 / 60.0)
  var maxPen = T(0)
  var tunneled = false
  for _ in 0 ..< steps:
    w.step(dt)
    let p = w.bodyPos(h)
    let frontX = p.x + radius
    if p.x > wallCenterX:
      tunneled = true
    if frontX > T(0):
      let pen = frontX
      if pen > maxPen:
        maxPen = pen
  result = (tunneled, maxPen, w.bodyPos(h).x)

proc runCcdSuites[T: SomeFloat](label: string) =
  suite "Slice 43 — Small-Body CCD Hardening (" & label & ")":
    test "CCD-1: Multi-radius/speed end-to-end step() sweep (0 tunneled, 0 deep pen > 2 cm)":
      let radii = [T(0.02), T(0.05), T(0.10), T(0.25)]
      let speeds = [T(20.0), T(60.0), T(150.0), T(300.0)]
      let wallThicks = [T(0.01), T(0.10)]
      let restitutions = [T(0.0), T(0.5)]
      let warms = [true, false]
      let orders = [soCanonical, soColoredSimd]

      var total = 0
      var tunneled = 0
      var deepPen = 0
      var worstPen = T(0)

      for r in radii:
        for v in speeds:
          for wt in wallThicks:
            for e in restitutions:
              for warm in warms:
                for order in orders:
                  let res = runSphereWallCase(r, v, wt, e, T(0.25), warm, order, steps = 5)
                  inc total
                  if res.tunneled:
                    inc tunneled
                  if res.maxPen > T(0.02):
                    inc deepPen
                  if res.maxPen > worstPen:
                    worstPen = res.maxPen

      echo fmt"  [{label}] CCD-1: cases={total} tunneled={tunneled} deepPen={deepPen} worstPen={float(worstPen):.6f}m"
      check tunneled == 0
      check deepPen == 0

    test "CCD-2: Shallow-overlap & grazing sep in [-1e-3, +1e-3] sweep (0 tunneled)":
      let radii = [T(0.05), T(0.10)]
      let speeds = [T(60.0), T(150.0), T(300.0)]
      let wallThicks = [T(0.01), T(0.10)]
      let gaps = [T(-1e-3), T(-1e-4), T(-1e-6), T(0.0), T(1e-6), T(1e-3)]
      let warms = [true, false]

      var total = 0
      var tunneled = 0
      for warm in warms:
        for r in radii:
          for v in speeds:
            for wt in wallThicks:
              for gap in gaps:
                let res = runSphereWallCase(r, v, wt, T(0.5), gap, warm, soCanonical, steps = 5)
                inc total
                if res.tunneled:
                  inc tunneled

      echo fmt"  [{label}] CCD-2: cases={total} tunneled={tunneled}"
      check tunneled == 0

    test "CCD-3: Adversarial geometry (1 cm wall, 45 deg oblique, blade, dyn-dyn, terrain/compound) & sensor/layer filtering":
      let dt = T(1.0 / 60.0)

      # 3a. Oblique 45 deg impact vs 1 cm thin wall
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        discard w.createStaticBox(vec3(T(0.005), T(5.0), T(5.0)), vec3(T(0.005), T(0.0), T(0.0)), restitution = T(0.5))
        var d = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(-0.30), T(0.0), T(0.0)), mass = T(1.0))
        d.linVel = vec3(T(120.0), T(120.0), T(0.0))
        d.restitution = T(0.5)
        d.ccdEnabled = true
        let h = w.createBody(d)
        for _ in 0 ..< 5:
          w.step(dt)
          check w.bodyPos(h).x < T(0.005)

      # 3b. Fast-rotating thin blade vs 1 cm static wall
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        discard w.createStaticBox(vec3(T(0.005), T(5.0), T(5.0)), vec3(T(1.005), T(0.0), T(0.0)), restitution = T(0.3))
        var d = defaultBodyDef(boxShape(vec3(T(0.5), T(0.04), T(0.04))), btDynamic, zeroVec3[T](), mass = T(1.0))
        d.linVel = vec3(T(80.0), T(0.0), T(0.0))
        d.angVel = vec3(T(0.0), T(0.0), T(60.0))
        d.ccdEnabled = true
        let h = w.createBody(d)
        for _ in 0 ..< 5:
          w.step(dt)
          check w.bodyPos(h).x < T(1.005)

      # 3c. Dynamic-vs-dynamic small fast spheres head-on
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        var dA = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(-0.5), T(0.0), T(0.0)), mass = T(1.0))
        dA.linVel = vec3(T(80.0), T(0.0), T(0.0)); dA.restitution = T(0.8); dA.ccdEnabled = true
        var dB = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(0.5), T(0.0), T(0.0)), mass = T(1.0))
        dB.linVel = vec3(T(-80.0), T(0.0), T(0.0)); dB.restitution = T(0.8); dB.ccdEnabled = true
        let hA = w.createBody(dA)
        let hB = w.createBody(dB)
        for _ in 0 ..< 5:
          w.step(dt)
          check w.bodyPos(hA).x < w.bodyPos(hB).x

      # 3d. Small fast sphere vs ckTriMesh, ckHeightField, and ckCompound
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let verts = @[
          vec3(T(-5), T(0), T(-5)), vec3(T(5), T(0), T(-5)),
          vec3(T(5), T(0), T(5)), vec3(T(-5), T(0), T(5)),
        ]
        let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
        discard w.createStaticTriMeshBody(buildStaticTriMesh(verts, tris), zeroVec3[T](), identityQuat[T](), T(0.2), T(0.5))
        var d = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(0.0), T(0.5), T(0.0)), mass = T(1.0))
        d.linVel = vec3(T(0.0), T(-120.0), T(0.0)); d.restitution = T(0.5); d.ccdEnabled = true
        let h = w.createBody(d)
        for _ in 0 ..< 5:
          w.step(dt)
          check w.bodyPos(h).y > T(-0.02)

      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let hf = initHeightField(5, 5, T(4.0), T(4.0), newSeq[T](25), vec3(T(-8), T(0), T(-8)))
        discard w.createHeightFieldBody(hf, zeroVec3[T](), identityQuat[T](), T(0.2), T(0.5))
        var d = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(0.0), T(0.5), T(0.0)), mass = T(1.0))
        d.linVel = vec3(T(0.0), T(-120.0), T(0.0)); d.restitution = T(0.5); d.ccdEnabled = true
        let h = w.createBody(d)
        for _ in 0 ..< 5:
          w.step(dt)
          check w.bodyPos(h).y > T(-0.02)

      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        let cmp = buildCompoundShape(@[
          CompoundChildInput[T](
            shape: boxShape(vec3(T(0.05), T(5.0), T(5.0))),
            localXf: transform(identityQuat[T](), vec3(T(0.05), T(0.0), T(0.0))),
            mass: T(1),
          )
        ])
        discard w.createCompoundBody(cmp, btStatic, zeroVec3[T](), identityQuat[T](), friction = T(0.2), restitution = T(0.5))
        var d = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(-0.30), T(0.0), T(0.0)), mass = T(1.0))
        d.linVel = vec3(T(120.0), T(0.0), T(0.0)); d.restitution = T(0.5); d.ccdEnabled = true
        let h = w.createBody(d)
        for _ in 0 ..< 5:
          w.step(dt)
          check w.bodyPos(h).x < T(0.05)

      # 3e. Sensor pass-through (isSensor = true must NOT clamp fast CCD body)
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        var sDef = defaultBodyDef(boxShape(vec3(T(0.05), T(5.0), T(5.0))), btStatic, vec3(T(0.5), T(0.0), T(0.0)))
        sDef.isSensor = true
        discard w.createBody(sDef)

        var d = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(-0.2), T(0.0), T(0.0)), mass = T(1.0))
        d.linVel = vec3(T(120.0), T(0.0), T(0.0)); d.ccdEnabled = true
        let h = w.createBody(d)
        w.step(dt)
        check w.bodyPos(h).x > T(1.5)

      # 3f. Collision-layer mask exclusion (non-colliding layers must NOT clamp)
      block:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = zeroVec3[T]()
        var w = initWorld[T](cfg)
        var wDef = defaultBodyDef(boxShape(vec3(T(0.05), T(5.0), T(5.0))), btStatic, vec3(T(0.5), T(0.0), T(0.0)))
        wDef.collisionLayer = 0x0002'u32
        wDef.collisionMask = 0x0002'u32
        discard w.createBody(wDef)

        var d = defaultBodyDef(sphereShape(T(0.05)), btDynamic, vec3(T(-0.2), T(0.0), T(0.0)), mass = T(1.0))
        d.linVel = vec3(T(120.0), T(0.0), T(0.0)); d.ccdEnabled = true
        d.collisionLayer = 0x0001'u32
        d.collisionMask = 0x0001'u32
        let h = w.createBody(d)
        w.step(dt)
        check w.bodyPos(h).x > T(1.5)

    test "CCD-4: Bitwise determinism (S == T1 == T4 == T8) & 0 B steady-state allocs":
      proc buildCcdScene(): PhysicsWorld[T] =
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.solveOrder = soColoredSimd
        result = initWorld[T](cfg)
        discard result.createStaticBox(vec3(T(0.05), T(5.0), T(5.0)), vec3(T(1.05), T(0.0), T(0.0)), restitution = T(0.5))
        discard result.createStaticBox(vec3(T(10.0), T(0.5), T(10.0)), vec3(T(0.0), T(-1.5), T(0.0)), restitution = T(0.3))
        for i in 0 ..< 8:
          var d = defaultBodyDef(
            sphereShape(T(0.05)),
            btDynamic,
            vec3(T(-0.3 - 0.15 * float(i)), T(0.2 * float(i mod 4)), T(0.25 * float(i div 4))),
            mass = T(1.0),
          )
          d.linVel = vec3(T(80.0 + 10.0 * float(i)), T(0.0), T(0.0))
          d.restitution = T(0.5)
          d.ccdEnabled = true
          discard result.createBody(d)

      let dt = T(1.0 / 60.0)
      var wS = buildCcdScene()
      for _ in 0 ..< 10:
        wS.step(dt)
      let hSerial = wS.hashWorld()

      for tc in [1, 4, 8]:
        var wP = buildCcdScene()
        var pool = initForkJoinPool(tc)
        for _ in 0 ..< 10:
          wP.stepParallel(dt, pool)
        let hPar = wP.hashWorld()
        pool.shutdown()
        check hPar == hSerial

      # Steady-state 0 B allocation check after warmup
      var wA = buildCcdScene()
      for _ in 0 ..< 10:
        wA.step(dt)
      let memBefore = getOccupiedMem()
      for _ in 0 ..< 20:
        wA.step(dt)
      let memAfter = getOccupiedMem()
      check memAfter == memBefore

# ==============================================================================
# SCALE-1 & SCALE-2: ForkJoinPool v1.3.0 & 8-Thread Scaling Regression Gates
# ==============================================================================

type
  MicroTeamCtx = object
    bar: ptr SenseBarrier
    rounds: int
    accum: array[16, int]

proc microTeamWorker(tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr MicroTeamCtx](ctx)
  var sense = false
  var localSum = 0
  for r in 0 ..< c.rounds:
    localSum += (tid + 1) * (r + 1)
    c.bar[].wait(sense)
  c.accum[tid] = localSum

proc p25Ms(samples: var seq[float64]): float64 =
  samples.sort()
  samples[samples.len div 4]

proc buildPileWorld(): PhysicsWorld[float32] =
  var cfg = defaultSolverConfig[float32]()
  cfg.solveOrder = soColoredSimd
  result = initWorld[float32](cfg)
  discard result.createStaticBox(vec3(30.0'f32, 0.5'f32, 30.0'f32), vec3(0.0'f32, -0.5'f32, 0.0'f32), friction = 0.5'f32)
  let nx = when defined(release): 10 else: 6
  let ny = when defined(release): 10 else: 8
  let nz = when defined(release): 10 else: 6
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        let x = (float32(ix) - float32(nx - 1) * 0.5'f32) * 1.02'f32
        let y = 0.51'f32 + float32(iy) * 1.02'f32
        let z = (float32(iz) - float32(nz - 1) * 0.5'f32) * 1.02'f32
        discard result.createBoxBody(vec3(0.5'f32, 0.5'f32, 0.5'f32), vec3(x, y, z), mass = 1.0'f32, friction = 0.5'f32)

suite "Slice 43 — ForkJoinPool v1.3.0 & 8-Thread Scaling Regression":
  test "SCALE-1: ForkJoinPool v1.3.0 bmSpinPark/bmCond, teamBarrier propagation, defaultPhysicsThreadCount, 0 B allocs":
    check defaultPhysicsThreadCount() >= 1

    for mode in [bmSpinPark, bmCond]:
      var pool = initForkJoinPool(4, mode, spinIters = 256, yieldIters = 16)
      let bar = pool.teamBarrier()
      var ctx = MicroTeamCtx(bar: bar, rounds: 4)
      for _ in 0 ..< 20:
        discard pool.teamBarrier()
        pool.parallelTeam(microTeamWorker, addr ctx)
        for t in 0 ..< pool.threadCount():
          check ctx.accum[t] == (t + 1) * 10
      let memBefore = getOccupiedMem()
      for _ in 0 ..< 200:
        discard pool.teamBarrier()
        pool.parallelTeam(microTeamWorker, addr ctx)
      let memAfter = getOccupiedMem()
      check memAfter == memBefore
      pool.shutdown()

  test "SCALE-2: 8-thread scaling regression gate (pool_micro, box pile, soft_snh_cube) + bitwise S==T1==T4==T6==T8":
    proc benchPoolMicro(tc: int): float64 =
      var pool = initForkJoinPool(tc)
      let bar = pool.teamBarrier()
      var ctx = MicroTeamCtx(bar: bar, rounds: 6)
      for _ in 0 ..< 20:
        discard pool.teamBarrier()
        pool.parallelTeam(microTeamWorker, addr ctx)
      var samples = newSeq[float64](50)
      for i in 0 ..< samples.len:
        let t0 = getMonoTime()
        discard pool.teamBarrier()
        pool.parallelTeam(microTeamWorker, addr ctx)
        let t1 = getMonoTime()
        samples[i] = float64((t1 - t0).inNanoseconds) * 1e-6
      pool.shutdown()
      p25Ms(samples)

    let microT4 = benchPoolMicro(4)
    let microT8 = benchPoolMicro(8)
    echo fmt"  [SCALE-2] pool_micro: T4={microT4*1e3:.2f}us T8={microT8*1e3:.2f}us ratio={microT8/max(microT4, 1e-9):.2f}x"
    check microT8 <= max(microT4 * 2.5, 0.15)

    let dt = 1.0'f32 / 60.0'f32
    var wS = buildPileWorld()
    for _ in 0 ..< 5:
      wS.step(dt)
    let hPileSerial = wS.hashWorld()

    var pileT4, pileT8: float64
    for tc in [1, 4, 6, 8]:
      var wP = buildPileWorld()
      var pool = initForkJoinPool(tc)
      for _ in 0 ..< 5:
        wP.stepParallel(dt, pool)
      check wP.hashWorld() == hPileSerial
      if tc == 4 or tc == 8:
        let nFrames = when defined(release): 20 else: 8
        var samples = newSeq[float64](nFrames)
        for i in 0 ..< nFrames:
          let t0 = getMonoTime()
          wP.stepParallel(dt, pool)
          let t1 = getMonoTime()
          samples[i] = float64((t1 - t0).inNanoseconds) * 1e-6
        if tc == 4: pileT4 = p25Ms(samples)
        else: pileT8 = p25Ms(samples)
      pool.shutdown()

    echo fmt"  [SCALE-2] box_pile: T4={pileT4:.2f}ms T8={pileT8:.2f}ms ratio={pileT8/max(pileT4, 1e-9):.2f}x hash=0x{hPileSerial:016x}"
    let pileRatioLimit = when defined(release): 1.25 else: 1.60
    check pileT8 <= pileT4 * pileRatioLimit

    let cubeN = when defined(release): 12 else: 8
    let planes = [SoftPlane[float32](normal: vec3(0.0'f32, 1.0'f32, 0.0'f32), offset: 0.0'f32, friction: 0.4'f32)]
    var scfg = defaultSoftSolverConfig[float32]()
    scfg.substeps = 6
    scfg.contactPasses = 1
    scfg.useSimdSnh = true

    let mesh = boxTetMesh[float32](cubeN, cubeN, cubeN, vec3(1.0'f32, 1.0'f32, 1.0'f32), vec3(0.0'f32, 0.6'f32, 0.0'f32))
    var sbS = initTetSoftBody[float32](mesh, 1000.0'f32, 50_000.0'f32, 0.35'f32)
    for _ in 0 ..< 4:
      sbS.stepSoftBody(dt, planes = planes, cfg = scfg)
    let hSoftSerial = sbS.hashSoftBody()

    var softT4, softT8: float64
    for tc in [1, 4, 6, 8]:
      var sbP = initTetSoftBody[float32](mesh, 1000.0'f32, 50_000.0'f32, 0.35'f32)
      var pool = initForkJoinPool(tc)
      for _ in 0 ..< 4:
        sbP.stepSoftBodyParallel(dt, pool, planes = planes, cfg = scfg)
      check sbP.hashSoftBody() == hSoftSerial
      if tc == 4 or tc == 8:
        let nFrames = when defined(release): 20 else: 8
        var samples = newSeq[float64](nFrames)
        for i in 0 ..< nFrames:
          let t0 = getMonoTime()
          sbP.stepSoftBodyParallel(dt, pool, planes = planes, cfg = scfg)
          let t1 = getMonoTime()
          samples[i] = float64((t1 - t0).inNanoseconds) * 1e-6
        if tc == 4: softT4 = p25Ms(samples)
        else: softT8 = p25Ms(samples)
      pool.shutdown()

    echo fmt"  [SCALE-2] soft_snh_cube(n={cubeN}): T4={softT4:.2f}ms T8={softT8:.2f}ms ratio={softT8/max(softT4, 1e-9):.2f}x hash=0x{hSoftSerial:016x}"
    let softRatioLimit = when defined(release): 1.25 else: 1.60
    check softT8 <= softT4 * softRatioLimit

runCcdSuites[float32]("float32")
runCcdSuites[float64]("float64")
