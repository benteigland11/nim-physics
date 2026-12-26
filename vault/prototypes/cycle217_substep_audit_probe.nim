import std/[strformat, math, monotimes, times]
import ../../src/nim_physics

proc measureJointWarmLeak[T: SomeFloat](kindName: string; kind: JointKind; label: string) =
  proc buildScene(warm: bool): tuple[w: PhysicsWorld[T], a, b: BodyHandle] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableWarmStarting = warm
    cfg.substeps = 4
    cfg.velocityIterations = 2
    var w = initWorld[T](cfg)
    let a = w.createStaticBox(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(4), T(0)))
    let b = w.createBody(defaultBodyDef(boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic, vec3(T(1.2), T(3.2), T(0.3)), mass = T(2.5)))
    case kind
    of jkDistance:
      discard w.addJoint(distanceJointDef(a, b, zeroVec3[T](), zeroVec3[T](), restLength = T(1.3), hertz = T(15.0), dampingRatio = T(0.8)))
    of jkBallSocket:
      discard w.addJoint(ballSocketJointDef(a, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), hertz = T(20.0), dampingRatio = T(0.9)))
    of jkHinge:
      var jd = hingeJointDef(a, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)), hertz = T(20.0), dampingRatio = T(0.9))
      jd.enableMotor = true
      jd.motorMode = jmmVelocity
      jd.motorSpeed = T(2.0)
      jd.maxMotorTorque = T(15.0)
      discard w.addJoint(jd)
    of jkWeld:
      discard w.addJoint(weldJointDef(a, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), hertz = T(15.0), dampingRatio = T(0.9)))
    of jkPrismatic:
      var jd = prismaticJointDef(a, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), vec3(T(1), T(0), T(0)), hertz = T(20.0), dampingRatio = T(0.9))
      jd.enableMotor = true
      jd.motorMode = jmmVelocity
      jd.motorSpeed = T(0.5)
      jd.maxMotorForce = T(20.0)
      jd.enableLimit = true
      jd.lowerTranslation = T(-0.2)
      jd.upperTranslation = T(0.2)
      discard w.addJoint(jd)
    of jkSwingTwist:
      var jd = swingTwistJointDef(a, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), identityQuat[T](), identityQuat[T](), hertz = T(20.0), dampingRatio = T(0.9))
      jd.enableSwingLimit = true
      jd.swingLimitY = T(0.3)
      jd.swingLimitZ = T(0.3)
      jd.enableTwistLimit = true
      jd.twistMin = T(-0.2)
      jd.twistMax = T(0.2)
      jd.enableMotor = true
      jd.motorMode = jmmVelocity
      jd.motorSpeed = T(1.5)
      jd.maxMotorTorque = T(10.0)
      discard w.addJoint(jd)
    (w, a, b)

  let dt = T(1.0 / 60.0)
  var (wStale, _, bStale) = buildScene(false)
  for _ in 0 ..< 10:
    wStale.step(dt)

  # Capture exact kinematic state after 10 frames, build a fresh world with zero joint impulses
  let p0 = wStale.bodyPos(bStale)
  let q0 = wStale.bodyRot(bStale)
  let v0 = wStale.bodyLinVel(bStale)
  let w0 = wStale.bodyAngVel(bStale)

  var (wFresh, _, bFresh) = buildScene(false)
  let idxF = int(wFresh.arena.denseIndex(bFresh))
  wFresh.arena.sims[idxF].pos = p0
  wFresh.arena.sims[idxF].rot = q0
  wFresh.arena.states[idxF].linVel = v0
  wFresh.arena.states[idxF].angVel = w0
  # Copy refRot if autoRefRot captured at init
  wFresh.joints[0].def.refRot = wStale.joints[0].def.refRot

  wStale.step(dt)
  wFresh.step(dt)

  let dp = length(wStale.bodyPos(bStale) - wFresh.bodyPos(bFresh))
  let hS = worldStateHash(wStale)
  let hF = worldStateHash(wFresh)
  echo fmt"  [{label}] {kindName:<12}: |dp|={float(dp):.6e} m  hashMatch={hS == hF}  stale=0x{hS:016X} fresh=0x{hF:016X}"

proc testOverflowColorDeterminism[T: SomeFloat](label: string) =
  ## Stress-test overflowColor (14 dynamic spheres pressing on 1 central heavy box + floor,
  ## exceeding 8 graph colors so overflowColor bucket is guaranteed non-empty) with restitution > 0.
  proc makeWorld(warm: bool; order: SolveOrder): PhysicsWorld[T] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableWarmStarting = warm
    cfg.solveOrder = order
    cfg.substeps = 4
    cfg.velocityIterations = 2
    result = initWorld[T](cfg)
    discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)), restitution = T(0.4), friction = T(0.5))
    # Central dynamic hub box resting on floor
    var hubDef = defaultBodyDef(boxShape(vec3(T(2.0), T(2.0), T(2.0))), btDynamic, vec3(T(0), T(2.0), T(0)), mass = T(80.0)); hubDef.restitution = T(0.4); hubDef.friction = T(0.5); discard result.createBody(hubDef)
    # 24 spheres resting directly on top of the 4x4m hub top face (y=4.0) -> hub degree >= 24 > MaxColors (forces overflowColor > 0)
    for ix in 0 ..< 5:
      for iz in 0 ..< 5:
        if ix == 2 and iz == 2: continue
        let x = (T(ix) - T(2.0)) * T(0.75)
        let z = (T(iz) - T(2.0)) * T(0.75)
        var def = defaultBodyDef(sphereShape(T(0.30)), btDynamic, vec3(x, T(4.28), z), mass = T(1.0))
        def.linVel = vec3(T(0), T(-3.0), T(0))
        def.restitution = T(0.45)
        def.friction = T(0.4)
        discard result.createBody(def)

  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  defer:
    pool1.shutdown()
    pool4.shutdown()
  var pCfg = defaultParallelWorldConfig()
  pCfg.minIntraIslandContacts = 1  # Force substepTeamWorker on T=4!
  pCfg.minParallelIslands = 100    # Stay in single-island colored path

  let dt = T(1.0 / 60.0)
  for warm in [true, false]:
    for order in [soColoredScalar, soColoredSimd]:
      var wS = makeWorld(warm, order)
      var w1 = makeWorld(warm, order)
      var w4 = makeWorld(warm, order)
      var maxOv = 0
      for _ in 0 ..< 15:
        wS.step(dt)
        w1.stepParallel(dt, pool1, pCfg)
        w4.stepParallel(dt, pool4, pCfg)
        let ov = wS.lastColors.buckets[wS.lastColors.overflowColor].len
        if ov > maxOv: maxOv = ov
      let hS = worldStateHash(wS)
      let h1 = worldStateHash(w1)
      let h4 = worldStateHash(w4)
      let ok = (hS == h1) and (hS == h4)
      echo fmt"  [{label}] overflow warm={warm:<5} order={$order:<15} maxOv={maxOv:2d}  S==T1==T4:{ok}  S=0x{hS:016X} T1=0x{h1:016X} T4=0x{h4:016X}"

echo "=== 1. Joint Warm-Leak Audit (All 6 Joint Kinds, enableWarmStarting=false) ==="
for (name, jk) in [("jkDistance", jkDistance), ("jkBallSocket", jkBallSocket), ("jkHinge", jkHinge), ("jkWeld", jkWeld), ("jkPrismatic", jkPrismatic), ("jkSwingTwist", jkSwingTwist)]:
  measureJointWarmLeak[float64](name, jk, "f64")
for (name, jk) in [("jkDistance", jkDistance), ("jkBallSocket", jkBallSocket), ("jkHinge", jkHinge), ("jkWeld", jkWeld), ("jkPrismatic", jkPrismatic), ("jkSwingTwist", jkSwingTwist)]:
  measureJointWarmLeak[float32](name, jk, "f32")

echo "\n=== 2. Overflow-Color + Restitution + substepTeamWorker Determinism ==="
testOverflowColorDeterminism[float64]("f64")
testOverflowColorDeterminism[float32]("f32")
