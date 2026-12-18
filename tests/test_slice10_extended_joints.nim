## Build Slice 10 Numerical Invariant & Verification Suite (JX-1 .. JX-10)
## Extended Joint Suite: Weld (6x6 Schur), Prismatic (5x5 Schur + Speculative Limits),
## Swing-Twist (Exact Analytical Jacobians + Schur Limits + Coupled Soft Damping),
## Velocity/Servo Motors, Breakable Joints, Determinism, Zero Steady-State Allocs.

import std/[unittest, math, strformat]
import nim_physics
from ../cg/universal_swing_twist3d_nim/src/swing_twist3d_lib as st_w import nil

func degToRad[T: SomeFloat](d: float64): T {.inline.} =
  T(d * PI / 180.0)

func radToDeg[T: SomeFloat](r: T): float64 {.inline.} =
  float64(r) * 180.0 / PI

func quatDiff[T: SomeFloat](a, b: st_w.StQuat[T]): T =
  let dp = sqrt(
    (a.x - b.x) * (a.x - b.x) +
    (a.y - b.y) * (a.y - b.y) +
    (a.z - b.z) * (a.z - b.z) +
    (a.w - b.w) * (a.w - b.w)
  )
  let dn = sqrt(
    (a.x + b.x) * (a.x + b.x) +
    (a.y + b.y) * (a.y + b.y) +
    (a.z + b.z) * (a.z + b.z) +
    (a.w + b.w) * (a.w + b.w)
  )
  min(dp, dn)

func swingExcessDeg[T: SomeFloat](sw: st_w.StQuat[T]; limY, limZ: T): float64 =
  ## Measures angular excess beyond the elliptical cone boundary (degrees, >= 0).
  let ay = sin(float64(limY) * 0.5)
  let az = sin(float64(limZ) * 0.5)
  let sy = float64(sw.y)
  let sz = float64(sw.z)
  let rEll = sqrt((sy / ay) * (sy / ay) + (sz / az) * (sz / az))
  if rEll <= 1.0:
    return 0.0
  let swV = sqrt(sy * sy + sz * sz)
  let angCur = 2.0 * arctan2(swV, abs(float64(sw.w)))
  let syB = sy / rEll
  let szB = sz / rEll
  let swVB = sqrt(syB * syB + szB * szB)
  let swWB = sqrt(max(0.0, 1.0 - swVB * swVB))
  let angLim = 2.0 * arctan2(swVB, swWB)
  max(0.0, (angCur - angLim) * 180.0 / PI)

proc setVelocity[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; v, om: Vec3[T]) =
  let i = int(w.arena.denseIndex(h))
  if i >= 0:
    w.arena.states[i].linVel = v
    w.arena.states[i].angVel = om

func boxBodyDef[T: SomeFloat](
  kind: BodyType;
  pos: Vec3[T];
  halfExt: Vec3[T];
  mass: T;
  rot: Quat[T] = identityQuat[T]();
): BodyDef[T] =
  var d = defaultBodyDef[T](boxShape(halfExt), kind, pos = pos, rot = rot, mass = mass)
  d.restitution = T(0.0)
  d.friction = T(0.5)
  d.linDamping = T(0.0)
  d.angDamping = T(0.0)
  d

proc runSwingTwistKickAndGrav[T: SomeFloat](
  limYDeg, limZDeg: float64;
  gravity: Vec3[T];
  initLinVel, initAngVel: Vec3[T];
  dt: T;
  steps: int;
  twistLimDeg: float64 = 30.0;
): tuple[maxSep, maxSwExcDeg, maxTwExcDeg, maxEnergy: float64, anyNan: bool] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = gravity
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[T](cfg)

  let hA = w.createBody(boxBodyDef[T](btStatic, zeroVec3[T](), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
  let hB = w.createBody(boxBodyDef[T](btDynamic, vec3(T(0.5), T(0), T(0)), vec3(T(0.5), T(0.1), T(0.1)), T(1.0)))
  w.setVelocity(hB, initLinVel, initAngVel)

  let limY = degToRad[T](limYDeg)
  let limZ = degToRad[T](limZDeg)
  let twLim = degToRad[T](twistLimDeg)
  discard w.addJoint(swingTwistJointDef[T](
    hA, hB,
    localAnchorA = zeroVec3[T](),
    localAnchorB = vec3(T(-0.5), T(0), T(0)),
    hertz = T(30.0),
    dampingRatio = T(1.0),
    enableSwingLimit = true,
    swingLimitY = limY,
    swingLimitZ = limZ,
    enableTwistLimit = true,
    twistMin = -twLim,
    twistMax = twLim,
  ))

  var maxSep = 0.0
  var maxSwExc = 0.0
  var maxTwExc = 0.0
  var maxE = -1e30
  var anyNan = false

  for stepIdx in 0 ..< steps:
    w.step(dt)
    let ib = int(w.arena.denseIndex(hB))
    let pB = w.arena.sims[ib].pos
    let qB = w.arena.sims[ib].rot
    let vB = w.arena.states[ib].linVel
    let wB = w.arena.states[ib].angVel
    if not isFinite(pB) or not isFinite(qB) or not isFinite(vB) or not isFinite(wB):
      anyNan = true
      break
    let anchorB = pB + rotate(qB, vec3(T(-0.5), T(0), T(0)))
    let sep = float64(length(anchorB))
    if sep > maxSep: maxSep = sep

    let dec = st_w.swingTwistDecompose(st_w.StQuat[T](x: qB.x, y: qB.y, z: qB.z, w: qB.w))
    let (_, twAng) = st_w.swingTwistAngles(dec.swing, dec.twist)
    let swExc = swingExcessDeg(dec.swing, limY, limZ)
    let twExc = max(0.0, abs(radToDeg(twAng)) - twistLimDeg)
    if swExc > maxSwExc: maxSwExc = swExc
    if twExc > maxTwExc: maxTwExc = twExc

    # Mechanical energy: KE_lin + KE_rot - m * dot(g, pB)
    let invI = w.arena.sims[ib].invInertiaWorld
    let (iWorld, okI) = invertSym3x3(invI)
    let keLin = 0.5 * float64(dot(vB, vB))
    let keRot = if okI: 0.5 * float64(dot(wB, iWorld * wB)) else: 0.0
    let pe = -float64(dot(gravity, pB))
    let e = keLin + keRot + pe
    if e > maxE: maxE = e

  (maxSep, maxSwExc, maxTwExc, maxE, anyNan)

proc buildMultiJointScene[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Builds 4 independent islands exercising weld, prismatic, swing-twist, hinge servo, and breakable weld.
  for isl in 0 ..< 4:
    let ox = T(isl) * T(8.0)
    # Island A: 2-link ragdoll (swing-twist + hinge servo)
    let root = w.createBody(boxBodyDef[T](btStatic, vec3(ox, T(3.0), T(0)), vec3(T(0.15), T(0.15), T(0.15)), T(0)))
    let upper = w.createBody(boxBodyDef[T](btDynamic, vec3(ox + T(0.5), T(3.0), T(0)), vec3(T(0.5), T(0.1), T(0.1)), T(1.0)))
    let lower = w.createBody(boxBodyDef[T](btDynamic, vec3(ox + T(1.5), T(3.0), T(0)), vec3(T(0.5), T(0.1), T(0.1)), T(1.0)))
    w.setVelocity(upper, vec3(T(0), T(2.0), T(1.0)), vec3(T(1.0), T(0), T(0)))
    discard w.addJoint(swingTwistJointDef[T](
      root, upper, zeroVec3[T](), vec3(T(-0.5), T(0), T(0)),
      swingLimitY = degToRad[T](60.0), swingLimitZ = degToRad[T](25.0),
      twistMin = degToRad[T](-30.0), twistMax = degToRad[T](30.0),
    ))
    discard w.addJoint(hingeJointDef[T](
      upper, lower, vec3(T(0.5), T(0), T(0)), vec3(T(-0.5), T(0), T(0)),
      vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)),
      enableMotor = true, motorMode = jmmServo, motorTarget = T(PI / 4.0),
      maxMotorTorque = T(15.0), servoHertz = T(5.0), servoDampingRatio = T(1.0),
    ))

    # Island B: Prismatic slider with limits & motor
    let pBase = w.createBody(boxBodyDef[T](btStatic, vec3(ox, T(1.0), T(3.0)), vec3(T(0.15), T(0.15), T(0.15)), T(0)))
    let pSlide = w.createBody(boxBodyDef[T](btDynamic, vec3(ox, T(1.0), T(3.0)), vec3(T(0.2), T(0.2), T(0.2)), T(1.5)))
    discard w.addJoint(prismaticJointDef[T](
      pBase, pSlide, zeroVec3[T](), zeroVec3[T](), vec3(T(1), T(0), T(0)),
      enableLimit = true, lowerTranslation = T(-0.5), upperTranslation = T(0.5),
      enableMotor = true, motorMode = jmmVelocity, motorSpeed = T(1.5), maxMotorForce = T(30.0),
    ))

    # Island C: Breakable weld cantilever
    let wBase = w.createBody(boxBodyDef[T](btStatic, vec3(ox, T(2.0), T(-3.0)), vec3(T(0.15), T(0.15), T(0.15)), T(0)))
    let wArm = w.createBody(boxBodyDef[T](btDynamic, vec3(ox + T(0.5), T(2.0), T(-3.0)), vec3(T(0.5), T(0.1), T(0.1)), T(2.0)))
    discard w.addJoint(weldJointDef[T](
      wBase, wArm, zeroVec3[T](), vec3(T(-0.5), T(0), T(0)),
      breakForce = T(50.0), breakTorque = T(8.0),
    ))

var scGravSwF32 = 0.0
var scGravTwF32 = 0.0
var scGravSwF64 = 0.0
var scGravTwF64 = 0.0

proc runSlice10Suite[T: SomeFloat](label: string) =
  suite "Slice 10 Extended Joint Suite (" & label & ")":

    test "JX-1: Weld 6x6 Schur cantilever (1/10/100 kg) + free tumbling pair":
      let masses = [T(1.0), T(10.0), T(100.0)]
      var seps: array[3, float64]
      var angs: array[3, float64]
      for mi in 0 ..< 3:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.substeps = 4
        cfg.enableSleeping = false
        var w = initWorld[T](cfg)
        let hA = w.createBody(boxBodyDef[T](btStatic, zeroVec3[T](), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
        let hB = w.createBody(boxBodyDef[T](btDynamic, vec3(T(0.5), T(0), T(0)), vec3(T(0.5), T(0.1), T(0.1)), masses[mi]))
        discard w.addJoint(weldJointDef[T](
          hA, hB, zeroVec3[T](), vec3(T(-0.5), T(0), T(0)),
          hertz = T(30.0), dampingRatio = T(1.0),
        ))
        var maxSep = 0.0
        var maxAng = 0.0
        for s in 0 ..< 600:
          w.step(T(1.0 / 60.0))
          let ib = int(w.arena.denseIndex(hB))
          let pB = w.arena.sims[ib].pos
          let qB = w.arena.sims[ib].rot
          let sep = float64(length(pB + rotate(qB, vec3(T(-0.5), T(0), T(0)))))
          let ang = float64(length(jointRotVec(qB)))
          if sep > maxSep: maxSep = sep
          if ang > maxAng: maxAng = ang
        seps[mi] = maxSep
        angs[mi] = maxAng
        check maxSep < 5e-4
        check maxAng < 1e-4

      let spread = (max(max(seps[0], seps[1]), seps[2]) - min(min(seps[0], seps[1]), seps[2])) / max(seps[0], 1e-12)
      let spreadTol = when T is float32: 1e-4 else: 1e-5
      check spread < spreadTol

      # Free tumbling welded pair (10s, zero gravity): angular momentum conservation
      var cfgT = defaultSolverConfig[T]()
      cfgT.gravity = zeroVec3[T]()
      cfgT.substeps = 4
      cfgT.enableSleeping = false
      var wt = initWorld[T](cfgT)
      # Two isotropic cubes welded into an anisotropic 3D tumbling dumbbell
      let a = wt.createBody(boxBodyDef[T](btDynamic, vec3(T(-0.5), T(0), T(0)), vec3(T(0.25), T(0.25), T(0.25)), T(2.0)))
      let b = wt.createBody(boxBodyDef[T](btDynamic, vec3(T(0.5), T(0), T(0)), vec3(T(0.2), T(0.2), T(0.2)), T(3.0)))
      let cm = vec3(T(0.1), T(0), T(0))
      let w0 = vec3(T(0.5), T(-0.7), T(0.4))
      wt.setVelocity(a, cross(w0, vec3(T(-0.5), T(0), T(0)) - cm), w0)
      wt.setVelocity(b, cross(w0, vec3(T(0.5), T(0), T(0)) - cm), w0)
      discard wt.addJoint(weldJointDef[T](a, b, vec3(T(0.5), T(0), T(0)), vec3(T(-0.5), T(0), T(0))))

      proc totalAngMom(w: PhysicsWorld[T]): Vec3[T] =
        result = zeroVec3[T]()
        for i in 0 ..< w.arena.len:
          let im = w.arena.states[i].invMass
          if im <= T(0): continue
          let m = T(1) / im
          let (iw, ok) = invertSym3x3(w.arena.sims[i].invInertiaWorld)
          let lOrb = cross(w.arena.sims[i].pos, w.arena.states[i].linVel * m)
          let lSpin = if ok: iw * w.arena.states[i].angVel else: zeroVec3[T]()
          result = result + lOrb + lSpin

      let l0 = totalAngMom(wt)
      var maxRelDL = 0.0
      for s in 0 ..< 600:
        wt.step(T(1.0 / 60.0))
        let lCur = totalAngMom(wt)
        let rel = float64(length(lCur - l0)) / float64(length(l0))
        if rel > maxRelDL: maxRelDL = rel
      echo fmt"  [JX-1 {label}] maxSep={seps[0]:.6e} m maxAng={angs[0]:.3e} rad spread={spread:.3e} tumble|dL|/|L0|={maxRelDL:.3e}"
      check maxRelDL < 1e-4

    test "JX-2: Prismatic 5x5 Schur lateral kick + horizontal speculative limits":
      # Part A: vertical slider with 3 m/s lateral kick + spin at 30 Hz, 2 s
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg)
      let hA = w.createBody(boxBodyDef[T](btStatic, zeroVec3[T](), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
      let hB = w.createBody(boxBodyDef[T](btDynamic, zeroVec3[T](), vec3(T(0.1), T(0.5), T(0.1)), T(1.0)))
      w.setVelocity(hB, vec3(T(3.0), T(0.5), T(0)), vec3(T(0), T(0), T(5.0)))
      discard w.addJoint(prismaticJointDef[T](
        hA, hB, zeroVec3[T](), zeroVec3[T](), vec3(T(0), T(1), T(0)),
        hertz = T(30.0), dampingRatio = T(1.0),
      ))
      var maxPerp = 0.0
      var latePerp = 0.0
      var maxAng = 0.0
      for s in 0 ..< 60:
        w.step(T(1.0 / 30.0))
        let ib = int(w.arena.denseIndex(hB))
        let p = w.arena.sims[ib].pos
        let perp = sqrt(float64(p.x * p.x + p.z * p.z))
        let ang = float64(length(jointRotVec(w.arena.sims[ib].rot)))
        if perp > maxPerp: maxPerp = perp
        if ang > maxAng: maxAng = ang
        if s >= 50 and perp > latePerp: latePerp = perp
      check maxPerp < 5e-3
      check latePerp < 1e-6
      check maxAng < 3e-3

      # Part B: horizontal slider with speculative limits +-0.5 m, v0 = 4 m/s
      var w2 = initWorld[T](cfg)
      let bA = w2.createBody(boxBodyDef[T](btStatic, zeroVec3[T](), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
      let bB = w2.createBody(boxBodyDef[T](btDynamic, zeroVec3[T](), vec3(T(0.2), T(0.2), T(0.2)), T(1.0)))
      w2.setVelocity(bB, vec3(T(4.0), T(0), T(0)), zeroVec3[T]())
      discard w2.addJoint(prismaticJointDef[T](
        bA, bB, zeroVec3[T](), zeroVec3[T](), vec3(T(1), T(0), T(0)),
        enableLimit = true, lowerTranslation = T(-0.5), upperTranslation = T(0.5),
      ))
      var maxX = -1e9
      var hitYet = false
      var minAfterHit = 1e9
      for s in 0 ..< 120:
        w2.step(T(1.0 / 60.0))
        let ib = int(w2.arena.denseIndex(bB))
        let x = float64(w2.arena.sims[ib].pos.x)
        if x > maxX: maxX = x
        if x >= 0.499: hitYet = true
        if hitYet and x < minAfterHit: minAfterHit = x
      let ibEnd = int(w2.arena.denseIndex(bB))
      let finalVx = float64(w2.arena.states[ibEnd].linVel.x)
      echo fmt"  [JX-2 {label}] maxPerp={maxPerp:.4e} late={latePerp:.3e} maxAng={maxAng:.4e} | spec maxX={maxX:.6f} minAfter={minAfterHit:.6f} finVx={finalVx:.3e}"
      check maxX <= 0.5005
      check hitYet
      check minAfterHit >= 0.4995
      check abs(finalVx) < 1e-3

    test "JX-3: Prismatic velocity motor, prismatic servo, hinge servo & clamping":
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = zeroVec3[T]()
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg)

      # 1. Prismatic velocity motor (target 1.5 m/s) + effort clamp check
      let a1 = w.createBody(boxBodyDef[T](btStatic, zeroVec3[T](), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
      let b1 = w.createBody(boxBodyDef[T](btDynamic, zeroVec3[T](), vec3(T(0.2), T(0.2), T(0.2)), T(2.0)))
      let jMot = w.addJoint(prismaticJointDef[T](
        a1, b1, zeroVec3[T](), zeroVec3[T](), vec3(T(1), T(0), T(0)),
        enableMotor = true, motorMode = jmmVelocity, motorSpeed = T(1.5), maxMotorForce = T(4.0),
      ))
      # First step: force clamped to 4 N -> a <= 2 m/s^2 -> dv <= 2/60 = 0.03333 m/s
      w.step(T(1.0 / 60.0))
      let ib1 = int(w.arena.denseIndex(b1))
      let v1Step = float64(w.arena.states[ib1].linVel.x)
      check v1Step <= (4.0 / 2.0) / 60.0 + 1e-4
      check w.jointForce(jMot) <= T(4.01)
      # Run 2s so it reaches 1.5 m/s
      for s in 0 ..< 120:
        w.step(T(1.0 / 60.0))
      let vMot = float64(w.arena.states[ib1].linVel.x)
      check abs(vMot - 1.5) < 1e-3

      # 2. Prismatic position servo (target 0.4 m)
      let a2 = w.createBody(boxBodyDef[T](btStatic, vec3(T(0), T(5.0), T(0)), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
      let b2 = w.createBody(boxBodyDef[T](btDynamic, vec3(T(0), T(5.0), T(0)), vec3(T(0.2), T(0.2), T(0.2)), T(1.0)))
      let jSrv = w.addJoint(prismaticJointDef[T](
        a2, b2, zeroVec3[T](), zeroVec3[T](), vec3(T(1), T(0), T(0)),
        enableMotor = true, motorMode = jmmServo, motorTarget = T(0.4),
        maxMotorForce = T(100.0), servoHertz = T(5.0), servoDampingRatio = T(1.0),
      ))
      var maxSrvX = -1e9
      for s in 0 ..< 180:
        w.step(T(1.0 / 60.0))
        let x = float64(w.arena.sims[int(w.arena.denseIndex(b2))].pos.x)
        if x > maxSrvX: maxSrvX = x
      let finSrvX = float64(w.arena.sims[int(w.arena.denseIndex(b2))].pos.x)
      check abs(finSrvX - 0.4) < 1e-3
      check maxSrvX <= 0.405

      # 3. Hinge position servo (target pi/4 rad)
      let a3 = w.createBody(boxBodyDef[T](btStatic, vec3(T(0), T(10.0), T(0)), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
      let b3 = w.createBody(boxBodyDef[T](btDynamic, vec3(T(0.5), T(10.0), T(0)), vec3(T(0.5), T(0.1), T(0.1)), T(1.0)))
      let jH = w.addJoint(hingeJointDef[T](
        a3, b3, zeroVec3[T](), vec3(T(-0.5), T(0), T(0)),
        vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1)),
        enableMotor = true, motorMode = jmmServo, motorTarget = T(PI / 4.0),
        maxMotorTorque = T(50.0), servoHertz = T(5.0), servoDampingRatio = T(1.0),
      ))
      for s in 0 ..< 180:
        w.step(T(1.0 / 60.0))
      let ib3 = int(w.arena.denseIndex(b3))
      let qB3 = w.arena.sims[ib3].rot
      let refA = vec3(T(1), T(0), T(0))
      let refB = rotate(qB3, vec3(T(1), T(0), T(0)))
      let hAng = float64(arctan2(dot(cross(refA, refB), vec3(T(0), T(0), T(1))), dot(refA, refB)))
      check abs(hAng - PI / 4.0) < 2e-3

      # Runtime mutator test: setJointServo retargets cleanly
      check w.setJointServo(jSrv, true, T(-0.2), T(100.0), T(5.0), T(1.0))
      for s in 0 ..< 180:
        w.step(T(1.0 / 60.0))
      let retargetX = float64(w.arena.sims[int(w.arena.denseIndex(b2))].pos.x)
      check abs(retargetX - (-0.2)) < 1e-3
      check w.isJointAlive(jH)
      echo fmt"  [JX-3 {label}] motV={vMot:.5f} srvX={finSrvX:.5f} (max={maxSrvX:.5f}) hingeAng={hAng:.5f} (target={PI/4.0:.5f})"

    test "JX-4: Swing-twist 10k random quats + central FD Jacobian check":
      var seed = 0xDEADBEEF12345678'u64
      proc nextU(): T =
        seed = seed * 6364136223846793005'u64 + 1442695040888963407'u64
        T(float64((seed shr 11) and 0x1FFFFFFFFFFFFF'u64) / float64(1'u64 shl 53) * 2.0 - 1.0)

      var maxRecon = T(0)
      for i in 0 ..< 10_000:
        let q = st_w.stNormalize(st_w.stQuat[T](nextU(), nextU(), nextU(), nextU()))
        let d = st_w.swingTwistDecompose(q)
        let err = quatDiff(q, st_w.stMul(d.swing, d.twist))
        if err > maxRecon: maxRecon = err
      let reconTol = when T is float32: T(1e-5) else: T(1e-13)
      check maxRecon < reconTol

      # Central FD Jacobian check at 50 deg swing, 80x20 deg ellipse
      let qSw = quatFromAxisAngle(normalize(vec3(T(0), T(0.6), T(0.8))), degToRad[T](50.0))
      let qTw = quatFromAxisAngle(vec3(T(1), T(0), T(0)), degToRad[T](25.0))
      let q0 = qSw * qTw
      let sq0 = st_w.StQuat[T](x: q0.x, y: q0.y, z: q0.z, w: q0.w)
      let d0 = st_w.swingTwistDecompose(sq0)
      let limY = degToRad[T](80.0)
      let limZ = degToRad[T](20.0)
      let twJ = st_w.twistLimitJacobian(d0.swing)
      let swJ = st_w.swingEllipseLimit(d0.swing, limY, limZ)
      let h = when T is float32: T(3e-3) else: T(1e-6)
      var fdTw: array[3, T]
      var fdSw: array[3, T]
      for ai in 0 ..< 3:
        var ax = zeroVec3[T]()
        if ai == 0: ax.x = T(1)
        elif ai == 1: ax.y = T(1)
        else: ax.z = T(1)
        let qP = quatFromAxisAngle(ax, h) * q0
        let qM = quatFromAxisAngle(ax, -h) * q0
        let dp = st_w.swingTwistDecompose(st_w.StQuat[T](x: qP.x, y: qP.y, z: qP.z, w: qP.w))
        let dm = st_w.swingTwistDecompose(st_w.StQuat[T](x: qM.x, y: qM.y, z: qM.z, w: qM.w))
        let (_, tauP) = st_w.swingTwistAngles(dp.swing, dp.twist)
        let (_, tauM) = st_w.swingTwistAngles(dm.swing, dm.twist)
        fdTw[ai] = (tauP - tauM) / (T(2) * h)
        fdSw[ai] = (
          st_w.swingEllipseLimit(dp.swing, limY, limZ).violation -
          st_w.swingEllipseLimit(dm.swing, limY, limZ).violation
        ) / (T(2) * h)
      let twErr = float64(length(vec3(
        twJ.axisLocal.x * twJ.scale - fdTw[0],
        twJ.axisLocal.y * twJ.scale - fdTw[1],
        twJ.axisLocal.z * twJ.scale - fdTw[2],
      )))
      let swErr = float64(length(vec3(
        swJ.axisLocal.x * swJ.scale - fdSw[0],
        swJ.axisLocal.y * swJ.scale - fdSw[1],
        swJ.axisLocal.z * swJ.scale - fdSw[2],
      )))
      let fdTol = when T is float32: 1e-4 else: 1e-7
      let twRel = twErr / float64(twJ.scale)
      let swRel = swErr / float64(swJ.scale)
      echo fmt"  [JX-4 {label}] maxRecon={float64(maxRecon):.3e} fdTwRel={twRel:.3e} fdSwRel={swRel:.3e}"
      check twRel < fdTol
      check swRel < fdTol

    test "JX-5: Swing-twist 6 m/s kick (45x45, 60x25, 80x20) & scGrav 80x20":
      let cones = [(45.0, 45.0), (60.0, 25.0), (80.0, 20.0)]
      for (cy, cz) in cones:
        let r = runSwingTwistKickAndGrav[T](
          cy, cz, zeroVec3[T](), vec3(T(0), T(6.0), T(0)), vec3(T(2.0), T(0), T(0)),
          T(1.0 / 30.0), 300,
        )
        echo fmt"  [JX-5 {label} kick {int(cy)}x{int(cz)}] sep={r.maxSep:.4e} swExc={r.maxSwExcDeg:.2f}deg twExc={r.maxTwExcDeg:.2f}deg"
        check not r.anyNan
        check r.maxSep < 8e-3
        check r.maxSwExcDeg < 3.5
        check r.maxTwExcDeg < 2.0

      # scGrav 80x20: E0 = 0, 10s, 30 Hz
      let rg = runSwingTwistKickAndGrav[T](
        80.0, 20.0, vec3(T(0), T(-9.81), T(0)), zeroVec3[T](), zeroVec3[T](),
        T(1.0 / 30.0), 300,
      )
      echo fmt"  [JX-5 {label} scGrav 80x20] sep={rg.maxSep:.4e} swExc={rg.maxSwExcDeg:.2f}deg twExc={rg.maxTwExcDeg:.2f}deg maxE={rg.maxEnergy:.5f} J"
      check not rg.anyNan
      check rg.maxSep < 2e-3
      check rg.maxSwExcDeg < 3.0
      check rg.maxTwExcDeg < 2.0
      check rg.maxEnergy <= 1e-3
      when T is float32:
        scGravSwF32 = rg.maxSwExcDeg
        scGravTwF32 = rg.maxTwExcDeg
      else:
        scGravSwF64 = rg.maxSwExcDeg
        scGravTwF64 = rg.maxTwExcDeg

    test "JX-6: Near-180 deg singularity (170x170 cone, 14 m/s kick + exact 180 deg)":
      let q180 = st_w.stQuat[T](T(0), T(0.6), T(0.8), T(0))
      let d180 = st_w.swingTwistDecompose(q180)
      check d180.nearSingularity
      check abs(d180.swing.y * d180.swing.y + d180.swing.z * d180.swing.z + d180.swing.w * d180.swing.w - T(1)) < T(1e-5)
      check abs(d180.twist.x * d180.twist.x + d180.twist.w * d180.twist.w - T(1)) < T(1e-5)

      let rs = runSwingTwistKickAndGrav[T](
        170.0, 170.0, zeroVec3[T](), vec3(T(0), T(14.0), T(0)), vec3(T(3.0), T(0), T(0)),
        T(1.0 / 30.0), 180,
      )
      echo fmt"  [JX-6 {label} 170x170 14m/s] anyNan={rs.anyNan} sep={rs.maxSep:.4e} swExc={rs.maxSwExcDeg:.2f}deg twExc={rs.maxTwExcDeg:.2f}deg"
      check not rs.anyNan
      check rs.maxSwExcDeg < 5.0
      check rs.maxTwExcDeg < 2.0

    test "JX-7: Breakable weld static & impact across substeps {2,4,8} + cantilever torque + wake/re-collide":
      for sub in [2, 4, 8]:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0), T(-9.81), T(0))
        cfg.substeps = sub
        cfg.enableSleeping = false
        var w = initWorld[T](cfg)
        let hA = w.createBody(boxBodyDef[T](btStatic, zeroVec3[T](), vec3(T(0.1), T(0.1), T(0.1)), T(0)))
        let hB = w.createBody(boxBodyDef[T](btDynamic, zeroVec3[T](), vec3(T(0.2), T(0.2), T(0.2)), T(1.0)))
        let jh = w.addJoint(weldJointDef[T](hA, hB, zeroVec3[T](), zeroVec3[T](), hertz = T(60.0), dampingRatio = T(1.0)))
        for s in 0 ..< 60:
          w.step(T(1.0 / 60.0))
        let fStatic = float64(w.jointForce(jh))
        check abs(fStatic - 9.81) < 0.01

        # Apply instant impact dv = -2 m/s
        w.applyImpulse(hB, vec3(T(0), T(-2.0), T(0)))
        w.step(T(1.0 / 60.0))
        let fImpact = float64(w.jointForce(jh))
        echo fmt"  [JX-7 {label} sub={sub}] static={fStatic:.4f} N impact={fImpact:.4f} N"
        check abs(fImpact - 129.81) < 0.5

      # Cantilever breakable torque + survives above / breaks below + wakes & re-collides
      var cfgB = defaultSolverConfig[T]()
      cfgB.gravity = vec3(T(0), T(-9.81), T(0))
      cfgB.substeps = 4
      cfgB.enableSleeping = true
      var wb = initWorld[T](cfgB)
      # Two overlapping dynamic/static boxes welded with collideConnected = false
      let sBase = wb.createBody(boxBodyDef[T](btStatic, zeroVec3[T](), vec3(T(0.2), T(0.2), T(0.2)), T(0)))
      let dArm = wb.createBody(boxBodyDef[T](btDynamic, vec3(T(0.5), T(0), T(0)), vec3(T(0.5), T(0.1), T(0.1)), T(2.0)))
      # Expected cantilever torque = m * g * r = 2 * 9.81 * 0.5 = 9.81 N*m
      let jHigh = wb.addJoint(weldJointDef[T](
        sBase, dArm, zeroVec3[T](), vec3(T(-0.5), T(0), T(0)),
        breakForce = T(100.0), breakTorque = T(15.0), collideConnected = false,
      ))
      for s in 0 ..< 120:
        wb.step(T(1.0 / 60.0))
      check wb.isJointAlive(jHigh)
      check not wb.isJointBroken(jHigh)
      check wb.lastBrokenJoints.len == 0
      let tqSurv = float64(wb.jointTorque(jHigh))
      check abs(tqSurv - 9.81) < 0.2

      # Lower breakTorque below 9.81 N*m -> wakes and breaks on next step
      check wb.setJointBreakThresholds(jHigh, T(100.0), T(5.0))
      wb.step(T(1.0 / 60.0))
      check not wb.isJointAlive(jHigh)
      check wb.isJointBroken(jHigh)
      check wb.lastBrokenJoints.len == 1
      check wb.lastBrokenJoints[0] == jHigh
      let idArm = int(wb.arena.denseIndex(dArm))
      check not wb.arena.isSleeping(idArm)
      # Step more frames: previously non-colliding overlapping bodies now collide & arm falls under gravity
      let yAtBreak = float64(wb.arena.sims[idArm].pos.y)
      for s in 0 ..< 30:
        wb.step(T(1.0 / 60.0))
      check float64(wb.arena.sims[idArm].pos.y) < yAtBreak - 0.5

    test "JX-8: Determinism (worldStateHash(step) == worldStateHash(stepParallel(4)))":
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.substeps = 4
      cfg.enableSleeping = false
      var ws = initWorld[T](cfg)
      var wp = initWorld[T](cfg)
      buildMultiJointScene(ws)
      buildMultiJointScene(wp)

      var pool = initForkJoinPool(4)
      defer: pool.shutdown()

      for s in 0 ..< 60:
        ws.step(T(1.0 / 60.0))
        wp.stepParallel(T(1.0 / 60.0), pool)
        check ws.lastBrokenJoints.len == wp.lastBrokenJoints.len

      let hs = worldStateHash(ws)
      let hp = worldStateHash(wp)
      echo fmt"  [JX-8 {label}] hashSerial=0x{hs:016x} hashParallel=0x{hp:016x} match={hs == hp}"
      check hs == hp

    test "JX-9: Steady-state heap allocations (0.00 allocs/step after reserveScratch)":
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0), T(-9.81), T(0))
      cfg.substeps = 4
      cfg.enableSleeping = false
      var w = initWorld[T](cfg)
      buildMultiJointScene(w)
      w.reserveScratch(64, 256, 256)

      # Warmup
      for s in 0 ..< 15:
        w.step(T(1.0 / 60.0))

      when defined(nimAllocStats):
        let before = getAllocStats()
        const nFrames = 30
        for s in 0 ..< nFrames:
          w.step(T(1.0 / 60.0))
        let after = getAllocStats()
        let diffStr = $(after - before)
        echo fmt"  [JX-9 {label}] stats={diffStr} over {nFrames} steps"
        check diffStr == "(allocCount: 0, deallocCount: 0)"
      else:
        for s in 0 ..< 30:
          w.step(T(1.0 / 60.0))
        echo fmt"  [JX-9 {label}] (compiled without -d:nimAllocStats; run with -d:nimAllocStats for hard alloc gate)"

    test "JX-10: Cartograph universal-swing-twist3d-nim direct integration":
      let q = st_w.stNormalize(st_w.stQuat[T](T(0.1), T(0.2), T(0.3), T(0.9)))
      let dec = st_w.swingTwistDecompose(q)
      check not dec.nearSingularity
      check quatDiff(q, st_w.stMul(dec.swing, dec.twist)) < (when T is float32: T(1e-5) else: T(1e-13))

runSlice10Suite[float32]("float32")
runSlice10Suite[float64]("float64")

suite "Slice 10 Cross-Precision Parity (float32 vs float64)":
  test "JX-5 f32/f64 scGrav 80x20 parity within 0.1 deg":
    let dSw = abs(scGravSwF32 - scGravSwF64)
    let dTw = abs(scGravTwF32 - scGravTwF64)
    echo fmt"  [JX-5 parity] |dSw|={dSw:.4f}deg |dTw|={dTw:.4f}deg"
    check dSw < 0.1
    check dTw < 0.1
