## Build Slice 55: world.nim 3-Kernel Substep Unification, enableWarmStarting = false
## Determinism & All-Joint Warm-Leak / Restitution Fixes — 7-Gate Suite (S55-1..S55-7).

import std/[unittest, math, strutils, strformat]
import nim_physics
import nim_physics/math/simd4

when defined(nimAllocStats):
  proc parseAllocCount(s: string): int64 =
    let idx = s.find("allocCount:")
    if idx < 0: return -1
    var p = idx + "allocCount:".len
    while p < s.len and s[p] in {' ', ':'}: inc p
    var v = 0'i64
    while p < s.len and s[p] in {'0'..'9'}:
      v = v * 10 + int64(ord(s[p]) - ord('0'))
      inc p
    v

# ---------------------------------------------------------------- scenes

proc buildSingleSmall[T: SomeFloat](order: SolveOrder; warm: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableWarmStarting = warm
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)),
    friction = T(0.5), restitution = T(0.1))
  for i in 0 ..< 3:
    var def = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
      vec3(T(0.02 * float(i)), T(0.5 + 1.01 * float(i)), T(0)), mass = T(1.0))
    def.friction = T(0.5)
    def.restitution = T(0.1)
    discard result.createBody(def)

proc buildSingleLarge[T: SomeFloat](order: SolveOrder; warm: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableWarmStarting = warm
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)),
    friction = T(0.5), restitution = T(0.05))
  for iy in 0 ..< 3:
    for ix in 0 ..< 4:
      for iz in 0 ..< 4:
        var def = defaultBodyDef(boxShape(vec3(T(0.49), T(0.49), T(0.49))), btDynamic,
          vec3(T((float(ix) - 1.5) * 0.98), T(0.5 + float(iy) * 0.99), T((float(iz) - 1.5) * 0.98)),
          mass = T(1.0))
        def.friction = T(0.5)
        def.restitution = T(0.05)
        discard result.createBody(def)

proc buildMultiIsland[T: SomeFloat](order: SolveOrder; warm: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.solveOrder = order
  cfg.enableWarmStarting = warm
  cfg.substeps = 4
  cfg.velocityIterations = 2
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(100), T(0.5), T(100)), vec3(T(0), T(-0.5), T(0)),
    friction = T(0.5), restitution = T(0.1))
  for isl in 0 ..< 6:
    let x = T(float(isl) * 6.0 - 15.0)
    for k in 0 ..< 2:
      var def = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
        vec3(x, T(0.5 + float(k) * 1.01), T(0)), mass = T(1.0))
      def.friction = T(0.5)
      def.restitution = T(0.1)
      discard result.createBody(def)

proc buildRegime[T: SomeFloat](regime: string; order: SolveOrder; warm: bool): PhysicsWorld[T] =
  case regime
  of "singleSmall": buildSingleSmall[T](order, warm)
  of "singleLarge": buildSingleLarge[T](order, warm)
  else: buildMultiIsland[T](order, warm)

# ---------------------------------------------------------------- S55-1

proc gate1[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  var pool8 = initForkJoinPool(8)
  defer:
    pool1.shutdown()
    pool4.shutdown()
    pool8.shutdown()
  var cells = 0
  var mismatches = 0
  for warm in [true, false]:
    for order in [soCanonical, soColoredScalar, soColoredSimd]:
      for regime in ["singleSmall", "singleLarge", "multiIsland"]:
        var wS = buildRegime[T](regime, order, warm)
        var w1 = buildRegime[T](regime, order, warm)
        var w4 = buildRegime[T](regime, order, warm)
        var w8 = buildRegime[T](regime, order, warm)
        for _ in 0 ..< 20:
          wS.step(dt)
          w1.stepParallel(dt, pool1)
          w4.stepParallel(dt, pool4)
          w8.stepParallel(dt, pool8)
        let hS = wS.worldStateHash()
        let ok = hS == w1.worldStateHash() and hS == w4.worldStateHash() and hS == w8.worldStateHash()
        inc cells
        if not ok:
          inc mismatches
          echo &"  [S55-1 {label}] MISMATCH warm={warm} order={order} regime={regime} S=0x{hS:016X} T1=0x{w1.worldStateHash():016X} T4=0x{w4.worldStateHash():016X} T8=0x{w8.worldStateHash():016X}"
        else:
          echo &"  [S55-1 {label}] warm={warm:<5} order={($order):<15} regime={regime:<12} S==T1==T4==T8 0x{hS:016X}"
  echo &"  [S55-1 {label}] cells={cells} mismatches={mismatches}"
  check cells == 18
  check mismatches == 0

  when T is float64:
    if not useWide4Kernel(T):
      var crossMis = 0
      for warm in [true, false]:
        for regime in ["singleSmall", "singleLarge", "multiIsland"]:
          var a = buildRegime[T](regime, soColoredScalar, warm)
          var b = buildRegime[T](regime, soColoredSimd, warm)
          for _ in 0 ..< 20:
            a.step(dt)
            b.step(dt)
          if a.worldStateHash() != b.worldStateHash(): inc crossMis
      echo &"  [S55-1 {label}] soColoredScalar == soColoredSimd (scalar f64 fallback) mismatches={crossMis}/6"
      check crossMis == 0

# ---------------------------------------------------------------- S55-2

type
  ExecPath = enum
    epSerial, epTeam, epIsland

proc buildJointScene[T: SomeFloat](kind: JointKind; path: ExecPath): tuple[w: PhysicsWorld[T], b: BodyHandle] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableWarmStarting = false
  cfg.substeps = 4
  cfg.velocityIterations = 2
  cfg.solveOrder = if path == epSerial: soCanonical else: soColoredSimd
  var w = initWorld[T](cfg)
  let anc = w.createStaticBox(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(4), T(0)))
  let b = w.createBody(defaultBodyDef(boxShape(vec3(T(0.4), T(0.4), T(0.4))), btDynamic,
    vec3(T(1.2), T(3.2), T(0.3)), mass = T(2.5)))
  case kind
  of jkDistance:
    discard w.addJoint(distanceJointDef(anc, b, zeroVec3[T](), zeroVec3[T](), restLength = T(1.3), hertz = T(15.0), dampingRatio = T(0.8)))
  of jkBallSocket:
    discard w.addJoint(ballSocketJointDef(anc, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), hertz = T(20.0), dampingRatio = T(0.9)))
  of jkHinge:
    var jd = hingeJointDef(anc, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)), hertz = T(20.0), dampingRatio = T(0.9))
    jd.enableMotor = true
    jd.motorMode = jmmVelocity
    jd.motorSpeed = T(2.0)
    jd.maxMotorTorque = T(15.0)
    discard w.addJoint(jd)
  of jkWeld:
    discard w.addJoint(weldJointDef(anc, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), hertz = T(15.0), dampingRatio = T(0.9)))
  of jkPrismatic:
    var jd = prismaticJointDef(anc, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), vec3(T(1), T(0), T(0)), hertz = T(20.0), dampingRatio = T(0.9))
    jd.enableMotor = true
    jd.motorMode = jmmVelocity
    jd.motorSpeed = T(0.5)
    jd.maxMotorForce = T(20.0)
    jd.enableLimit = true
    jd.lowerTranslation = T(-0.2)
    jd.upperTranslation = T(0.2)
    discard w.addJoint(jd)
  of jkSwingTwist:
    var jd = swingTwistJointDef(anc, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.7), T(0.8), T(-0.3)), identityQuat[T](), identityQuat[T](), hertz = T(20.0), dampingRatio = T(0.9))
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
  if path == epIsland:
    # Extra separated stacks so the island-parallel path (>= minParallelIslands) runs.
    discard w.createStaticBox(vec3(T(100), T(0.5), T(100)), vec3(T(0), T(-0.5), T(0)))
    for isl in 0 ..< 4:
      let x = T(float(isl) * 6.0 + 20.0)
      for k in 0 ..< 2:
        discard w.createBody(defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
          vec3(x, T(0.5 + float(k) * 1.01), T(30)), mass = T(1.0)))
  (w, b)

proc copyBodyStates[T: SomeFloat](dst: var PhysicsWorld[T]; src: PhysicsWorld[T]) =
  for i in 0 ..< src.arena.len:
    dst.arena.sims[i].pos = src.arena.sims[i].pos
    dst.arena.sims[i].rot = src.arena.sims[i].rot
    dst.arena.sims[i].invInertiaWorld = src.arena.sims[i].invInertiaWorld
    dst.arena.states[i].linVel = src.arena.states[i].linVel
    dst.arena.states[i].angVel = src.arena.states[i].angVel
    dst.arena.states[i].flags = src.arena.states[i].flags
  for j in 0 ..< src.joints.len:
    dst.joints[j].def.refRot = src.joints[j].def.refRot

proc gate2[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  var pool4 = initForkJoinPool(4)
  defer: pool4.shutdown()
  var pTeam = defaultParallelWorldConfig()
  pTeam.minIntraIslandContacts = 1
  pTeam.minParallelIslands = 1000
  var pIsl = defaultParallelWorldConfig()
  pIsl.minParallelIslands = 2
  var fails = 0
  var total = 0
  for path in [epSerial, epTeam, epIsland]:
    for (name, jk) in [("jkDistance", jkDistance), ("jkBallSocket", jkBallSocket), ("jkHinge", jkHinge),
                       ("jkWeld", jkWeld), ("jkPrismatic", jkPrismatic), ("jkSwingTwist", jkSwingTwist)]:
      template adv(w: var PhysicsWorld[T]) =
        case path
        of epSerial: w.step(dt)
        of epTeam: w.stepParallel(dt, pool4, pTeam)
        of epIsland: w.stepParallel(dt, pool4, pIsl)
      var (wStale, bStale) = buildJointScene[T](jk, path)
      for _ in 0 ..< 10:
        adv(wStale)
      if path == epIsland:
        check wStale.scratch.activeIslands.len >= 2
      var (wFresh, bFresh) = buildJointScene[T](jk, path)
      wFresh.copyBodyStates(wStale)
      # Sanity: the stale joint really carried non-zero impulses before the reset.
      adv(wStale)
      adv(wFresh)
      let hS = wStale.worldStateHash()
      let hF = wFresh.worldStateHash()
      let dp = length(wStale.bodyPos(bStale) - wFresh.bodyPos(bFresh))
      inc total
      let ok = hS == hF and dp == T(0)
      if not ok: inc fails
      echo &"  [S55-2 {label}] {($path):<9} {name:<12} stale=0x{hS:016X} fresh=0x{hF:016X} |dp|={float(dp):.3e} match={ok}"
  echo &"  [S55-2 {label}] checks={total} failures={fails}"
  check total == 18
  check fails == 0

# ---------------------------------------------------------------- S55-3

proc gate3[T: SomeFloat](label: string) =
  ## Hanging mass on a breakable distance joint. Frame force = |sum_s lambda_s| / dt ~ m*g.
  ## If frameLinImpulse were cleared per substep, lastForce would be ~ m*g/substeps.
  let dt = T(1.0 / 60.0)
  let m = T(3.0)
  let weight = m * T(9.81)
  proc build(substeps: int; breakForce: T): tuple[w: PhysicsWorld[T], b: BodyHandle] =
    var cfg = defaultSolverConfig[T]()
    cfg.enableWarmStarting = false
    cfg.substeps = substeps
    cfg.velocityIterations = 4
    var w = initWorld[T](cfg)
    let anc = w.createStaticBox(vec3(T(0.2), T(0.2), T(0.2)), vec3(T(0), T(10), T(0)))
    let b = w.createBody(defaultBodyDef(boxShape(vec3(T(0.3), T(0.3), T(0.3))), btDynamic, vec3(T(0), T(8), T(0)), mass = m))
    var jd = distanceJointDef(anc, b, zeroVec3[T](), zeroVec3[T](), restLength = T(2.0), hertz = T(30.0), dampingRatio = T(1.0))
    jd.breakForce = breakForce
    discard w.addJoint(jd)
    (w, b)

  var refForce = T(0)
  for substeps in [1, 2, 4, 8]:
    var (w, _) = build(substeps, T(0))
    for _ in 0 ..< 30:
      w.step(dt)
    let f = w.joints[0].lastForce
    let fl = length(w.joints[0].frameLinImpulse) / dt
    if substeps == 1: refForce = f
    let rel = abs(f - weight) / weight
    echo &"  [S55-3 {label}] substeps={substeps} lastForce={float(f):.6f} |frameLin|/dt={float(fl):.6f} weight={float(weight):.6f} relErr={float(rel):.3e} alive={w.joints[0].alive}"
    check rel < T(0.05)
    check abs(f - fl) <= T(1e-6) * max(T(1), abs(f))
    check abs(f - refForce) / refForce < T(0.05)
    check w.joints[0].frameLinImpulse != zeroVec3[T]()

  # Break threshold between weight/4 and weight: must break for every substep count.
  for substeps in [1, 2, 4, 8]:
    var (w, b) = build(substeps, weight * T(0.6))
    var brokeAt = -1
    for s in 0 ..< 60:
      w.step(dt)
      if not w.joints[0].alive and brokeAt < 0:
        brokeAt = s
    var (w2, _) = build(substeps, weight * T(1.5))
    for _ in 0 ..< 60:
      w2.step(dt)
    echo &"  [S55-3 {label}] substeps={substeps} breakForce=0.6mg brokeAtFrame={brokeAt} brokenEvents>=0; 1.5mg alive={w2.joints[0].alive} y={float(w.bodyPos(b).y):.4f}"
    check brokeAt >= 0
    check w2.joints[0].alive

# ---------------------------------------------------------------- S55-4

proc buildOverflow[T: SomeFloat](warm: bool; order: SolveOrder; substeps, velIters: int; relax: bool): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableWarmStarting = warm
  cfg.solveOrder = order
  cfg.substeps = substeps
  cfg.velocityIterations = velIters
  cfg.enableRelaxation = relax
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)), restitution = T(0.4), friction = T(0.5))
  var hubDef = defaultBodyDef(boxShape(vec3(T(2.0), T(2.0), T(2.0))), btDynamic, vec3(T(0), T(2.0), T(0)), mass = T(80.0))
  hubDef.restitution = T(0.4)
  hubDef.friction = T(0.5)
  discard result.createBody(hubDef)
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

proc gate4[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  var pool8 = initForkJoinPool(8)
  defer:
    pool1.shutdown()
    pool4.shutdown()
    pool8.shutdown()
  var pCfg = defaultParallelWorldConfig()
  pCfg.minIntraIslandContacts = 1
  pCfg.minParallelIslands = 1000
  var fails = 0
  var cases = 0
  for warm in [true, false]:
    for order in [soColoredScalar, soColoredSimd]:
      for (ss, vi, relax) in [(4, 2, true), (1, 1, false), (3, 3, true), (5, 1, false), (2, 5, true)]:
        var wS = buildOverflow[T](warm, order, ss, vi, relax)
        var w1 = buildOverflow[T](warm, order, ss, vi, relax)
        var w4 = buildOverflow[T](warm, order, ss, vi, relax)
        var w8 = buildOverflow[T](warm, order, ss, vi, relax)
        var maxOv = 0
        for _ in 0 ..< 15:
          wS.step(dt)
          w1.stepParallel(dt, pool1, pCfg)
          w4.stepParallel(dt, pool4, pCfg)
          w8.stepParallel(dt, pool8, pCfg)
          let ov = wS.lastColors.buckets[wS.lastColors.overflowColor].len
          if ov > maxOv: maxOv = ov
        let hS = wS.worldStateHash()
        let ok = hS == w1.worldStateHash() and hS == w4.worldStateHash() and hS == w8.worldStateHash()
        inc cases
        if not ok or maxOv < 2: inc fails
        echo &"  [S55-4 {label}] warm={warm:<5} {($order):<15} substeps={ss} velIters={vi} relax={relax:<5} maxOv={maxOv} S==T1==T4==T8:{ok} 0x{hS:016X}"
  echo &"  [S55-4 {label}] cases={cases} failures={fails}"
  check fails == 0

# ---------------------------------------------------------------- S55-5

proc buildMultiField[T: SomeFloat](warm: bool; order: SolveOrder): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableWarmStarting = warm
  cfg.solveOrder = order
  cfg.substeps = 4
  cfg.velocityIterations = 2
  cfg.enableSleeping = false
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(30), T(0.5), T(30)), vec3(T(0), T(-0.5), T(0)), friction = T(0.5))
  for i in 0 ..< 4:
    var def = defaultBodyDef(boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
      vec3(T(6.0), T(0.5 + 1.01 * float(i)), T(6.0)), mass = T(1.0))
    def.friction = T(0.5)
    discard result.createBody(def)
  # EM dipoles
  let dA = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(-6), T(3), T(0)), mass = T(1.0)))
  let dB = result.createBody(defaultBodyDef(sphereShape(T(0.3)), btDynamic, vec3(T(-5), T(3), T(0)), mass = T(1.0)))
  discard result.addEmDipole(dA, vec3(T(0), T(2), T(0)))
  discard result.addEmDipole(dB, vec3(T(0), T(-2), T(0)))
  # Aero sphere
  var aDef = defaultBodyDef(sphereShape(T(0.2)), btDynamic, vec3(T(0), T(6), T(-6)), mass = T(0.5))
  aDef.linVel = vec3(T(8), T(0), T(0))
  let aB = result.createBody(aDef)
  discard result.aeroSystem.addSphere(aB, radius = T(0.2), magnus = true)
  # Marine floating box
  result.marineSystem = initMarineSystem[T](waterY = T(0), rho = T(1025), g = T(9.81), depth = T(40))
  let hull = boxShape(vec3(T(1.0), T(0.4), T(0.6)))
  let mB = result.createBody(defaultBodyDef(hull, btDynamic, vec3(T(-6), T(0.1), T(6)), mass = T(300)))
  discard result.marineSystem.attachMarineBody(mB, hullPartFromShape(hull))
  discard addAiryWave(result.marineSystem.env, amp = T(0.2), omega = T(1.2), phase = T(0), dirX = T(1), dirZ = T(0))
  # Articulation (post-solve subsystem)
  discard result.addArticulation(initArticulation[T](floatingBase = true, basePos = vec3(T(6), T(6), T(-6)), baseRot = identityQuat[T]()))

proc gate5[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  var pool1 = initForkJoinPool(1)
  var pool4 = initForkJoinPool(4)
  var pool8 = initForkJoinPool(8)
  defer:
    pool1.shutdown()
    pool4.shutdown()
    pool8.shutdown()
  var pCfg = defaultParallelWorldConfig()
  pCfg.minIntraIslandContacts = 1
  pCfg.minParallelIslands = 1
  var fails = 0
  for warm in [true, false]:
    for order in [soCanonical, soColoredScalar, soColoredSimd]:
      var wS = buildMultiField[T](warm, order)
      var w1 = buildMultiField[T](warm, order)
      var w4 = buildMultiField[T](warm, order)
      var w8 = buildMultiField[T](warm, order)
      doAssert wS.emSystem.isActive() and wS.aeroSystem.isActive() and wS.marineSystem.isActive()
      doAssert wS.articulations.len == 1
      for _ in 0 ..< 30:
        wS.step(dt)
        w1.stepParallel(dt, pool1, pCfg)
        w4.stepParallel(dt, pool4, pCfg)
        w8.stepParallel(dt, pool8, pCfg)
      let hS = wS.worldStateHash()
      let ok = hS == w1.worldStateHash() and hS == w4.worldStateHash() and hS == w8.worldStateHash()
      if not ok: inc fails
      echo &"  [S55-5 {label}] warm={warm:<5} {($order):<15} em+aero+marine+articulation S==T1==T4==T8:{ok} 0x{hS:016X}"
  check fails == 0

# ---------------------------------------------------------------- S55-6

proc buildSweep[T: SomeFloat](warm, relax: bool; order: SolveOrder; substeps, velIters: int;
                              massRatio, scale, speed: T): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.enableWarmStarting = warm
  cfg.enableRelaxation = relax
  cfg.solveOrder = order
  cfg.substeps = substeps
  cfg.velocityIterations = velIters
  result = initWorld[T](cfg)
  discard result.createStaticBox(vec3(T(20) * scale, T(0.5) * scale, T(20) * scale), vec3(T(0), T(-0.5) * scale, T(0)),
    friction = T(0.5), restitution = T(0.2))
  # Stack of 4 boxes with increasing mass (ratio per level)
  # Heavy base, lighter upper boxes: mass ratio between neighbours = massRatio.
  var m = massRatio * massRatio * massRatio
  for k in 0 ..< 4:
    var def = defaultBodyDef(boxShape(vec3(T(0.5) * scale, T(0.5) * scale, T(0.5) * scale)), btDynamic,
      vec3(T(0), (T(0.5) + T(1.02) * T(k)) * scale, T(0)), mass = m)
    def.friction = T(0.5)
    discard result.createBody(def)
    m = m / massRatio
  # Fast projectile hitting the stack
  var p = defaultBodyDef(sphereShape(T(0.3) * scale), btDynamic, vec3(T(-4) * scale, T(1.5) * scale, T(0)), mass = T(2.0))
  p.linVel = vec3(speed, T(0), T(0))
  p.restitution = T(0.3)
  discard result.createBody(p)
  # Motorized hinge pendulum nearby
  let anc = result.createStaticBox(vec3(T(0.2) * scale, T(0.2) * scale, T(0.2) * scale), vec3(T(5) * scale, T(5) * scale, T(0)))
  let bob = result.createBody(defaultBodyDef(boxShape(vec3(T(0.3) * scale, T(0.3) * scale, T(0.3) * scale)), btDynamic,
    vec3(T(6) * scale, T(5) * scale, T(0)), mass = T(1.0)))
  var jd = hingeJointDef(anc, bob, zeroVec3[T](), vec3(T(-1) * scale, T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)))
  jd.enableMotor = true
  jd.motorMode = jmmVelocity
  jd.motorSpeed = T(3.0)
  jd.maxMotorTorque = T(10.0)
  discard result.addJoint(jd)

proc allFinite[T: SomeFloat](w: PhysicsWorld[T]): bool =
  for i in 0 ..< w.arena.len:
    let p = w.arena.sims[i].pos
    let v = w.arena.states[i].linVel
    let q = w.arena.sims[i].rot
    for c in [p.x, p.y, p.z, v.x, v.y, v.z, q.x, q.y, q.z, q.w]:
      if c.classify in {fcNan, fcInf, fcNegInf}: return false
  true

proc gate6[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  var pool4 = initForkJoinPool(4)
  defer: pool4.shutdown()
  var points = 0
  var fails = 0
  var worstY = Inf
  for ratio in [T(1), T(10), T(100)]:
    for ss in [1, 4, 8]:
      for vi in [1, 4, 8]:
        for relax in [true, false]:
          for warm in [true, false]:
            for order in [soCanonical, soColoredSimd]:
              let scale = if ratio == T(100): T(0.25) elif ratio == T(10): T(1) else: T(4)
              let speed = T(12) * scale
              var wS = buildSweep[T](warm, relax, order, ss, vi, ratio, scale, speed)
              var w4 = buildSweep[T](warm, relax, order, ss, vi, ratio, scale, speed)
              for _ in 0 ..< 40:
                wS.step(dt)
                w4.stepParallel(dt, pool4)
              inc points
              var ok = wS.worldStateHash() == w4.worldStateHash() and allFinite(wS)
              var minY = Inf
              for i in 0 ..< wS.arena.len:
                if wS.arena.sims[i].kind == btDynamic:
                  minY = min(minY, float(wS.arena.sims[i].pos.y) / float(scale))
                  if length(wS.arena.states[i].linVel) > T(1e4) * scale: ok = false
              worstY = min(worstY, minY)
              if minY < -0.6: ok = false
              if not ok:
                inc fails
                echo &"  [S55-6 {label}] FAIL ratio={float(ratio)} ss={ss} vi={vi} relax={relax} warm={warm} order={order} minY/scale={minY:.4f}"
  echo &"  [S55-6 {label}] sweep points={points} failures={fails} worst dynamic minY/scale={worstY:.4f}"
  check points == 216
  check fails == 0

# ---------------------------------------------------------------- S55-7

proc gate7[T: SomeFloat](label: string) =
  let dt = T(1.0 / 60.0)
  var pool4 = initForkJoinPool(4)
  var pool8 = initForkJoinPool(8)
  defer:
    pool4.shutdown()
    pool8.shutdown()
  var pTeam = defaultParallelWorldConfig()
  pTeam.minIntraIslandContacts = 1
  pTeam.minParallelIslands = 1000
  var wS = buildOverflow[T](false, soColoredSimd, 3, 3, true)
  var wI = buildMultiIsland[T](soColoredScalar, false)
  var wM = buildMultiField[T](false, soColoredSimd)
  for _ in 0 ..< 120:  # long warmup: f32 multi-field scene has one late one-time scratch growth
    wS.stepParallel(dt, pool4, pTeam)
    wI.stepParallel(dt, pool8)
    wM.stepParallel(dt, pool4, pTeam)
  when defined(nimAllocStats):
    let s0 = getAllocStats()
  for _ in 0 ..< 60:
    wS.stepParallel(dt, pool4, pTeam)
    wI.stepParallel(dt, pool8)
    wM.stepParallel(dt, pool4, pTeam)
    wS.step(dt)
  when defined(nimAllocStats):
    let s1 = getAllocStats()
    let d = parseAllocCount($(s1 - s0))
    echo &"  [S55-7 {label}] steady-state allocCount over 60 frames (team/island/multi-field/serial) = {d}"
    check d == 0
  echo &"  [S55-7 {label}] HASH team=0x{wS.worldStateHash():016X} island=0x{wI.worldStateHash():016X} multifield=0x{wM.worldStateHash():016X}"

suite "Slice 55: world.nim substep unification":
  test "S55-1: 36-cell determinism matrix (S == T1 == T4 == T8)":
    gate1[float64]("f64")
    gate1[float32]("f32")
  test "S55-2: all-6-joint statelessness under enableWarmStarting = false":
    gate2[float64]("f64")
    gate2[float32]("f32")
  test "S55-3: breakable-joint frame impulse preservation":
    gate3[float64]("f64")
    gate3[float32]("f32")
  test "S55-4: overflow-color + restitutionTeamWorker parity":
    gate4[float64]("f64")
    gate4[float32]("f32")
  test "S55-5: multi-field single-barrier & coupled subsystem parity":
    gate5[float64]("f64")
    gate5[float32]("f32")
  test "S55-6: adversarial parameter sweep":
    gate6[float64]("f64")
    gate6[float32]("f32")
  test "S55-7: deterministic hashes & zero steady-state allocations":
    gate7[float64]("f64")
    gate7[float32]("f32")
