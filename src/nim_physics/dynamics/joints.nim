## Extended 3D Soft Joints for TGS_Soft parameterized over `T: SomeFloat`.
##
## Implements:
## - `jkDistance`: 1-DOF distance constraint with per-substep anchor refresh
## - `jkBallSocket`: 3-DOF spherical joint with exact 3x3 block linear solve
## - `jkHinge`: 5-DOF revolute joint (3x3 block linear + 2-DOF angular alignment
##   + optional angle limits & velocity/servo motor)
## - `jkWeld`: 6-DOF fixed joint with exact 6x6 Schur-complement linear+angular block
## - `jkPrismatic`: 1-DOF slider with exact 5x5 Schur-complement, speculative axial
##   limits, and velocity/servo motor
## - `jkSwingTwist`: Ragdoll elliptical cone + twist joint with exact analytical
##   Jacobians (via Cartograph `universal-swing-twist3d-nim`), Schur-coupled
##   unilateral limits, exact coupled soft damping, and near-180 deg singularity guard
## - Substep-invariant breakable joint impulse accumulation (`|sum_s lambda_s| / dt`)
##
## Every joint refreshes its world lever arms `rA, rB` and joint axes on every
## substep from `pos + deltaPos` and `quatFromRotationVector(deltaRotVec) * rot`
## to prevent pendulum energy blow-up (Note 014).

import std/math
import ../math/[scalar, vec3, mat3, quat, inertia]
import ./arena
import ./contact_cache
import ./solver
from cg/universal_swing_twist3d_nim/src/swing_twist3d_lib as st_w import nil

type
  JointKind* = enum
    jkDistance
    jkBallSocket
    jkHinge
    jkPrismatic
    jkWeld
    jkSwingTwist

  JointMotorMode* = enum
    jmmVelocity
    jmmServo

  JointHandle* = object
    index*: uint32
    gen*: uint32

  JointDef*[T: SomeFloat] = object
    kind*: JointKind
    bodyA*, bodyB*: BodyHandle
    localAnchorA*, localAnchorB*: Vec3[T]
    localAxisA*, localAxisB*: Vec3[T]
    localRefA*, localRefB*: Vec3[T] ## Optional perpendicular reference axes for hinge limits
    localFrameA*, localFrameB*: Quat[T]
    refRot*: Quat[T]                ## q0 = conj(cA)*cB for weld/prismatic
    autoRefRot*: bool               ## true -> captured in addJoint from live poses
    restLength*: T
    hertz*: T
    dampingRatio*: T
    enableLimit*: bool
    lowerAngle*, upperAngle*: T
    lowerTranslation*, upperTranslation*: T
    enableSwingLimit*: bool
    swingLimitY*, swingLimitZ*: T
    enableTwistLimit*: bool
    twistMin*, twistMax*: T
    enableMotor*: bool
    motorMode*: JointMotorMode
    motorSpeed*: T
    motorTarget*: T
    maxMotorTorque*: T
    maxMotorForce*: T
    servoHertz*: T
    servoDampingRatio*: T
    breakForce*: T                  ## <= 0 means unbreakable (N)
    breakTorque*: T                 ## <= 0 means unbreakable (N*m)
    collideConnected*: bool

  JointState*[T: SomeFloat] = object
    alive*: bool
    broken*: bool
    gen*: uint32
    def*: JointDef[T]
    # Cached dense indices refreshed each frame in prepareJoints
    idxA*, idxB*: int32
    # Per-substep warm-started impulses
    distImpulse*: T
    linImpulse*: Vec3[T]            ## world 3D (ball/hinge/weld/swingTwist) or (n1, n2, 0) (prismatic)
    angImpulse*: Vec3[T]            ## world 3D (weld/prismatic)
    angImpulse1*, angImpulse2*: T   ## hinge 2-DOF alignment
    motorImpulse*: T                ## hinge/prismatic/twist motor or servo
    limitImpulse*: T                ## hinge/prismatic axial limit
    swingLimitImpulse*: T           ## swing-twist unilateral swing limit (<= 0)
    twistLimitImpulse*: T           ## swing-twist unilateral twist limit (>= 0 min, <= 0 max)
    # Frame-accumulated impulses for substep-invariant breakable joints
    frameLinImpulse*: Vec3[T]
    frameAngImpulse*: Vec3[T]
    lastForce*: T                   ## |frameLinImpulse| / dt
    lastTorque*: T                  ## |frameAngImpulse| / dt

const
  InvalidJointHandle* = JointHandle(index: high(uint32), gen: 0'u32)

func `==`*(a, b: JointHandle): bool {.inline.} =
  a.index == b.index and a.gen == b.gen

func toStQuat[T: SomeFloat](q: Quat[T]): st_w.StQuat[T] {.inline.} =
  st_w.StQuat[T](x: q.x, y: q.y, z: q.z, w: q.w)

func fromStVec3[T: SomeFloat](v: st_w.StVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func jointRotVec*[T: SomeFloat](q: Quat[T]): Vec3[T] {.inline.} =
  ## Exact canonicalized quaternion logarithm via universal-swing-twist3d-nim.
  fromStVec3(st_w.rotVec(toStQuat(q)))

func quatFromTwistAxis*[T: SomeFloat](twistAxis: Vec3[T]): Quat[T] {.inline.} =
  ## Builds a right-handed unit quaternion whose local +X axis maps to `twistAxis`.
  let a = normalize(twistAxis)
  var (n1, n2) = duffOnb(a)
  if dot(cross(a, n1), n2) < T(0):
    n2 = -n2
  normalize(toQuat(mat3FromColumns(a, n1, n2)))

func invertSym3x3*[T: SomeFloat](m: Mat3[T]): tuple[inv: Mat3[T], ok: bool] {.inline.} =
  ## Scale-invariant 3x3 matrix inverse avoiding float32 determinant underflow
  ## on heavy bodies (Note 039 Trap 4).
  let s = max(max(abs(m.cols[0].x), abs(m.cols[1].y)), abs(m.cols[2].z))
  if s <= eps[T]() * eps[T]():
    return (zeroMat3[T](), false)
  let invS = T(1) / s
  let c0 = m.cols[0] * invS
  let c1 = m.cols[1] * invS
  let c2 = m.cols[2] * invS
  let r0 = cross(c1, c2)
  let det = dot(c0, r0)
  if abs(det) <= eps[T]() * T(1e-3):
    return (zeroMat3[T](), false)
  let invDetS = invS / det
  let r1 = cross(c2, c0)
  let r2 = cross(c0, c1)
  let res = mat3FromColumns(
    vec3(r0.x, r1.x, r2.x) * invDetS,
    vec3(r0.y, r1.y, r2.y) * invDetS,
    vec3(r0.z, r1.z, r2.z) * invDetS,
  )
  (res, true)

func invertSym2x2*[T: SomeFloat](
  k11, k12, k22: T
): tuple[i11, i12, i22: T, ok: bool] {.inline.} =
  ## Scale-invariant 2x2 symmetric SPD matrix inverse.
  let s = max(abs(k11), abs(k22))
  if s <= eps[T]() * eps[T]():
    return (T(0), T(0), T(0), false)
  let invS = T(1) / s
  let a = k11 * invS
  let b = k12 * invS
  let c = k22 * invS
  let det = a * c - b * b
  if det <= eps[T]() * T(1e-3):
    return (T(0), T(0), T(0), false)
  let invDetS = invS / det
  (c * invDetS, -b * invDetS, a * invDetS, true)

func distanceJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB: Vec3[T];
  restLength: T;
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
  breakForce: T = T(0);
  breakTorque: T = T(0);
  collideConnected: bool = false;
): JointDef[T] {.inline.} =
  JointDef[T](
    kind: jkDistance,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: vec3(T(1), T(0), T(0)),
    localAxisB: vec3(T(1), T(0), T(0)),
    localFrameA: identityQuat[T](),
    localFrameB: identityQuat[T](),
    refRot: identityQuat[T](),
    autoRefRot: false,
    restLength: restLength,
    hertz: hertz,
    dampingRatio: dampingRatio,
    servoHertz: T(5.0),
    servoDampingRatio: T(1.0),
    breakForce: breakForce,
    breakTorque: breakTorque,
    collideConnected: collideConnected,
  )

func ballSocketJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB: Vec3[T];
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
  breakForce: T = T(0);
  breakTorque: T = T(0);
  collideConnected: bool = false;
): JointDef[T] {.inline.} =
  JointDef[T](
    kind: jkBallSocket,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: vec3(T(1), T(0), T(0)),
    localAxisB: vec3(T(1), T(0), T(0)),
    localFrameA: identityQuat[T](),
    localFrameB: identityQuat[T](),
    refRot: identityQuat[T](),
    autoRefRot: false,
    hertz: hertz,
    dampingRatio: dampingRatio,
    servoHertz: T(5.0),
    servoDampingRatio: T(1.0),
    breakForce: breakForce,
    breakTorque: breakTorque,
    collideConnected: collideConnected,
  )

func hingeJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB: Vec3[T];
  localAxisA, localAxisB: Vec3[T];
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
  enableLimit: bool = false;
  lowerAngle: T = T(0);
  upperAngle: T = T(0);
  enableMotor: bool = false;
  motorMode: JointMotorMode = jmmVelocity;
  motorSpeed: T = T(0);
  motorTarget: T = T(0);
  maxMotorTorque: T = T(0);
  servoHertz: T = T(5.0);
  servoDampingRatio: T = T(1.0);
  breakForce: T = T(0);
  breakTorque: T = T(0);
  collideConnected: bool = false;
): JointDef[T] {.inline.} =
  let aA = normalize(localAxisA)
  let aB = normalize(localAxisB)
  let (refA, _) = duffOnb(aA)
  let (refB, _) = duffOnb(aB)
  JointDef[T](
    kind: jkHinge,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: aA,
    localAxisB: aB,
    localRefA: refA,
    localRefB: refB,
    localFrameA: identityQuat[T](),
    localFrameB: identityQuat[T](),
    refRot: identityQuat[T](),
    autoRefRot: false,
    hertz: hertz,
    dampingRatio: dampingRatio,
    enableLimit: enableLimit,
    lowerAngle: lowerAngle,
    upperAngle: upperAngle,
    enableMotor: enableMotor,
    motorMode: motorMode,
    motorSpeed: motorSpeed,
    motorTarget: motorTarget,
    maxMotorTorque: maxMotorTorque,
    servoHertz: servoHertz,
    servoDampingRatio: servoDampingRatio,
    breakForce: breakForce,
    breakTorque: breakTorque,
    collideConnected: collideConnected,
  )

func weldJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB: Vec3[T];
  localFrameA: Quat[T] = identityQuat[T]();
  localFrameB: Quat[T] = identityQuat[T]();
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
  breakForce: T = T(0);
  breakTorque: T = T(0);
  collideConnected: bool = false;
): JointDef[T] {.inline.} =
  JointDef[T](
    kind: jkWeld,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: vec3(T(1), T(0), T(0)),
    localAxisB: vec3(T(1), T(0), T(0)),
    localFrameA: normalize(localFrameA),
    localFrameB: normalize(localFrameB),
    refRot: identityQuat[T](),
    autoRefRot: true,
    hertz: hertz,
    dampingRatio: dampingRatio,
    servoHertz: T(5.0),
    servoDampingRatio: T(1.0),
    breakForce: breakForce,
    breakTorque: breakTorque,
    collideConnected: collideConnected,
  )

func prismaticJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB, localAxisA: Vec3[T];
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
  enableLimit: bool = false;
  lowerTranslation: T = T(0);
  upperTranslation: T = T(0);
  enableMotor: bool = false;
  motorMode: JointMotorMode = jmmVelocity;
  motorSpeed: T = T(0);
  motorTarget: T = T(0);
  maxMotorForce: T = T(0);
  servoHertz: T = T(5.0);
  servoDampingRatio: T = T(1.0);
  breakForce: T = T(0);
  breakTorque: T = T(0);
  collideConnected: bool = false;
): JointDef[T] {.inline.} =
  let aA = normalize(localAxisA)
  JointDef[T](
    kind: jkPrismatic,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: aA,
    localAxisB: aA,
    localFrameA: quatFromTwistAxis(aA),
    localFrameB: identityQuat[T](),
    refRot: identityQuat[T](),
    autoRefRot: true,
    hertz: hertz,
    dampingRatio: dampingRatio,
    enableLimit: enableLimit,
    lowerTranslation: lowerTranslation,
    upperTranslation: upperTranslation,
    enableMotor: enableMotor,
    motorMode: motorMode,
    motorSpeed: motorSpeed,
    motorTarget: motorTarget,
    maxMotorTorque: maxMotorForce,
    maxMotorForce: maxMotorForce,
    servoHertz: servoHertz,
    servoDampingRatio: servoDampingRatio,
    breakForce: breakForce,
    breakTorque: breakTorque,
    collideConnected: collideConnected,
  )

func swingTwistJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB: Vec3[T];
  localFrameA: Quat[T] = identityQuat[T]();
  localFrameB: Quat[T] = identityQuat[T]();
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
  enableSwingLimit: bool = true;
  swingLimitY: T = T(PI / 4.0);
  swingLimitZ: T = T(PI / 4.0);
  enableTwistLimit: bool = true;
  twistMin: T = T(-PI / 6.0);
  twistMax: T = T(PI / 6.0);
  enableMotor: bool = false;
  motorMode: JointMotorMode = jmmVelocity;
  motorSpeed: T = T(0);
  motorTarget: T = T(0);
  maxMotorTorque: T = T(0);
  servoHertz: T = T(5.0);
  servoDampingRatio: T = T(1.0);
  breakForce: T = T(0);
  breakTorque: T = T(0);
  collideConnected: bool = false;
): JointDef[T] {.inline.} =
  JointDef[T](
    kind: jkSwingTwist,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: vec3(T(1), T(0), T(0)),
    localAxisB: vec3(T(1), T(0), T(0)),
    localFrameA: normalize(localFrameA),
    localFrameB: normalize(localFrameB),
    refRot: identityQuat[T](),
    autoRefRot: false,
    hertz: hertz,
    dampingRatio: dampingRatio,
    enableSwingLimit: enableSwingLimit,
    swingLimitY: swingLimitY,
    swingLimitZ: swingLimitZ,
    enableTwistLimit: enableTwistLimit,
    twistMin: twistMin,
    twistMax: twistMax,
    enableMotor: enableMotor,
    motorMode: motorMode,
    motorSpeed: motorSpeed,
    motorTarget: motorTarget,
    maxMotorTorque: maxMotorTorque,
    servoHertz: servoHertz,
    servoDampingRatio: servoDampingRatio,
    breakForce: breakForce,
    breakTorque: breakTorque,
    collideConnected: collideConnected,
  )

func currentBodyPose[T: SomeFloat](
  arena: BodyArena[T];
  idx: int32;
): tuple[pos: Vec3[T], rot: Quat[T], invI: Mat3[T]] {.inline.} =
  let p = arena.sims[idx].pos + arena.states[idx].deltaPos
  let dTheta = arena.states[idx].deltaRotVec
  if lengthSq(dTheta) > T(0) and arena.sims[idx].kind == btDynamic:
    let q = normalize(quatFromRotationVector(dTheta) * arena.sims[idx].rot)
    let d = arena.sims[idx].invInertiaBody
    let invI = inertiaWorldInv(diagonalInertia(d.x, d.y, d.z), toMat3(q))
    (p, q, invI)
  else:
    (p, arena.sims[idx].rot, arena.sims[idx].invInertiaWorld)

func buildPointToPointMassMatrix[T: SomeFloat](
  imA, imB: T;
  iIA, iIB: Mat3[T];
  rA, rB: Vec3[T];
): Mat3[T] {.inline.} =
  ## Exact 3x3 effective inverse-mass matrix K for a 3-DOF point-to-point constraint:
  ## `K * p = (imA + imB)*p - rA x (iIA * (rA x p)) - rB x (iIB * (rB x p))`.
  let imSum = imA + imB
  template colFor(e: Vec3[T]): Vec3[T] =
    e * imSum - cross(rA, iIA * cross(rA, e)) - cross(rB, iIB * cross(rB, e))
  mat3FromColumns(
    colFor(vec3(T(1), T(0), T(0))),
    colFor(vec3(T(0), T(1), T(0))),
    colFor(vec3(T(0), T(0), T(1))),
  )

template applyLinImp[T: SomeFloat](
  arena: var BodyArena[T];
  ia, ib: int32;
  dynA, dynB: bool;
  imA, imB: T;
  iIA, iIB: Mat3[T];
  rA, rB, p: Vec3[T];
) =
  if dynA:
    arena.states[ia].linVel = arena.states[ia].linVel - p * imA
    arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, p))
  if dynB:
    arena.states[ib].linVel = arena.states[ib].linVel + p * imB
    arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, p))

template applyAngImp[T: SomeFloat](
  arena: var BodyArena[T];
  ia, ib: int32;
  dynA, dynB: bool;
  iIA, iIB: Mat3[T];
  angP: Vec3[T];
) =
  if dynA:
    arena.states[ia].angVel = arena.states[ia].angVel - (iIA * angP)
  if dynB:
    arena.states[ib].angVel = arena.states[ib].angVel + (iIB * angP)

proc prepareJoints*[T: SomeFloat](
  arena: BodyArena[T];
  joints: var seq[JointState[T]];
) =
  ## Resolves live dense body indices and resets per-frame impulse accumulators.
  for ji in 0 ..< joints.len:
    joints[ji].frameLinImpulse = zeroVec3[T]()
    joints[ji].frameAngImpulse = zeroVec3[T]()
    if not joints[ji].alive:
      joints[ji].idxA = -1'i32
      joints[ji].idxB = -1'i32
      continue
    let ia = arena.denseIndex(joints[ji].def.bodyA)
    let ib = arena.denseIndex(joints[ji].def.bodyB)
    if ia < 0 or ib < 0:
      joints[ji].idxA = -1'i32
      joints[ji].idxB = -1'i32
    else:
      joints[ji].idxA = ia
      joints[ji].idxB = ib

proc warmStartOneJoint*[T: SomeFloat](
  arena: var BodyArena[T];
  j: var JointState[T];
) {.inline.} =
  if not j.alive or j.idxA < 0 or j.idxB < 0:
    return
  let ia = j.idxA
  let ib = j.idxB
  let dynA = arena.sims[ia].kind == btDynamic
  let dynB = arena.sims[ib].kind == btDynamic
  if not dynA and not dynB:
    return
  if (not dynA or arena.isSleeping(ia)) and (not dynB or arena.isSleeping(ib)):
    return

  let imA = arena.states[ia].invMass
  let imB = arena.states[ib].invMass
  let (pA, qA, iIA) = currentBodyPose(arena, ia)
  let (pB, qB, iIB) = currentBodyPose(arena, ib)
  let rA = rotate(qA, j.def.localAnchorA)
  let rB = rotate(qB, j.def.localAnchorB)

  case j.def.kind
  of jkDistance:
    let d = (pB + rB) - (pA + rA)
    let (u, ok) = tryNormalize(d)
    if ok:
      applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, u * j.distImpulse)

  of jkBallSocket, jkHinge:
    applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, j.linImpulse)
    if j.def.kind == jkHinge:
      let axisA = normalize(rotate(qA, j.def.localAxisA))
      let axisB = normalize(rotate(qB, j.def.localAxisB))
      let (u1, u2) = duffOnb(axisA)
      let b1 = cross(axisB, u1)
      let b2 = cross(axisB, u2)
      let angP = b1 * j.angImpulse1 + b2 * j.angImpulse2 +
                 axisA * (j.motorImpulse + j.limitImpulse)
      applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, angP)

  of jkWeld:
    applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, j.linImpulse)
    applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, j.angImpulse)

  of jkPrismatic:
    let cA = qA * j.def.localFrameA
    let a = normalize(rotate(cA, vec3(T(1), T(0), T(0))))
    let (n1, n2) = duffOnb(a)
    let d = (pB + rB) - (pA + rA)
    let s = dot(d, a)
    var axialImp = if j.def.enableMotor: j.motorImpulse else: T(0)
    if j.def.enableLimit and (s <= j.def.lowerTranslation or s >= j.def.upperTranslation):
      axialImp = axialImp + j.limitImpulse
    else:
      j.limitImpulse = T(0)
    let linP = n1 * j.linImpulse.x + n2 * j.linImpulse.y + a * axialImp
    applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, linP)
    applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, j.angImpulse)

  of jkSwingTwist:
    applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, j.linImpulse)
    let cA = qA * j.def.localFrameA
    let cB = qB * j.def.localFrameB
    let qRel = conj(cA) * cB
    let dec = st_w.swingTwistDecompose(toStQuat(qRel))
    let (_, twAng) = st_w.swingTwistAngles(dec.swing, dec.twist)
    var angP = zeroVec3[T]()
    if j.def.enableSwingLimit:
      let swJ = st_w.swingEllipseLimit(dec.swing, j.def.swingLimitY, j.def.swingLimitZ)
      if swJ.active:
        let aSw = normalize(rotate(cA, fromStVec3(swJ.axisLocal)))
        angP = angP + aSw * j.swingLimitImpulse
      else:
        j.swingLimitImpulse = T(0)
    else:
      j.swingLimitImpulse = T(0)

    let twJ = st_w.twistLimitJacobian(dec.swing)
    if twJ.active:
      let aTw = normalize(rotate(cA, fromStVec3(twJ.axisLocal)))
      if j.def.enableTwistLimit and (twAng < j.def.twistMin or twAng > j.def.twistMax):
        angP = angP + aTw * j.twistLimitImpulse
      else:
        j.twistLimitImpulse = T(0)
      if j.def.enableMotor:
        angP = angP + aTw * j.motorImpulse
    else:
      j.twistLimitImpulse = T(0)

    applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, angP)

proc warmStartJoints*[T: SomeFloat](
  arena: var BodyArena[T];
  joints: var openArray[JointState[T]];
) =
  for ji in 0 ..< joints.len:
    warmStartOneJoint(arena, joints[ji])

proc resetOneJointImpulses*[T: SomeFloat](j: var JointState[T]) {.inline.} =
  ## Resets all 9 per-substep warm-started impulse accumulators so
  ## enableWarmStarting = false is genuinely stateless per substep.
  ## Preserves frameLinImpulse, frameAngImpulse, lastForce, lastTorque
  ## so breakable-joint thresholds remain substep-invariant.
  if not j.alive:
    return
  j.distImpulse = T(0)
  j.linImpulse = zeroVec3[T]()
  j.angImpulse = zeroVec3[T]()
  j.angImpulse1 = T(0)
  j.angImpulse2 = T(0)
  j.motorImpulse = T(0)
  j.limitImpulse = T(0)
  j.swingLimitImpulse = T(0)
  j.twistLimitImpulse = T(0)

proc resetJointImpulses*[T: SomeFloat](joints: var openArray[JointState[T]]) {.inline.} =
  for ji in 0 ..< joints.len:
    resetOneJointImpulses(joints[ji])

proc solveOneJoint*[T: SomeFloat](
  arena: var BodyArena[T];
  j: var JointState[T];
  h: T;
  useBias: bool;
) {.inline.} =
  if not j.alive or j.idxA < 0 or j.idxB < 0:
    return
  let ia = j.idxA
  let ib = j.idxB
  let dynA = arena.sims[ia].kind == btDynamic
  let dynB = arena.sims[ib].kind == btDynamic
  if not dynA and not dynB:
    return
  if (not dynA or arena.isSleeping(ia)) and (not dynB or arena.isSleeping(ib)):
    return

  let imA = arena.states[ia].invMass
  let imB = arena.states[ib].invMass

  # Recompute world poses, lever arms, and world inverse inertia per substep
  let (pA, qA, iIA) = currentBodyPose(arena, ia)
  let (pB, qB, iIB) = currentBodyPose(arena, ib)
  let rA = rotate(qA, j.def.localAnchorA)
  let rB = rotate(qB, j.def.localAnchorB)

  let soft =
    if useBias:
      computeSoftCoeffs(j.def.hertz, j.def.dampingRatio, h)
    else:
      SoftCoeffs[T](biasRate: T(0), massCoeff: T(1), impulseCoeff: T(0))

  case j.def.kind
  of jkDistance:
    let d = (pB + rB) - (pA + rA)
    let curLen = length(d)
    let u = if curLen > eps[T](): d * (T(1) / curLen) else: vec3(T(0), T(1), T(0))
    let cErr = curLen - j.def.restLength
    let ruA = cross(rA, u)
    let ruB = cross(rB, u)
    let k = imA + imB + dot(ruA, iIA * ruA) + dot(ruB, iIB * ruB)
    if k > eps[T]() * eps[T]():
      let effMass = T(1) / k
      let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
      let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
      let vn = dot(vB - vA, u)
      let bias = if useBias: soft.biasRate * cErr else: T(0)
      let dLambda = -effMass * soft.massCoeff * (vn + bias) - soft.impulseCoeff * j.distImpulse
      j.distImpulse = j.distImpulse + dLambda
      applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, u * dLambda)

  of jkBallSocket, jkHinge:
    # 1. Exact 3x3 block linear point-to-point solve (scale-invariant inverse)
    let kMat = buildPointToPointMassMatrix(imA, imB, iIA, iIB, rA, rB)
    let (kInv, okK) = invertSym3x3(kMat)
    if okK:
      let cErr = (pB + rB) - (pA + rA)
      let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
      let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
      let vRel = vB - vA
      let bias = if useBias: cErr * soft.biasRate else: zeroVec3[T]()
      let dP = -(kInv * ((vRel + bias) * soft.massCoeff)) - j.linImpulse * soft.impulseCoeff
      j.linImpulse = j.linImpulse + dP
      applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, dP)

    if j.def.kind == jkHinge:
      # 2. 2-DOF angular alignment (keep axisB aligned with axisA)
      let axisA = normalize(rotate(qA, j.def.localAxisA))
      let axisB = normalize(rotate(qB, j.def.localAxisB))
      let (u1, u2) = duffOnb(axisA)
      let b1 = cross(axisB, u1)
      let b2 = cross(axisB, u2)
      let c1 = dot(axisB, u1)
      let c2 = dot(axisB, u2)

      let k11 = dot(b1, iIA * b1) + dot(b1, iIB * b1)
      let k22 = dot(b2, iIA * b2) + dot(b2, iIB * b2)
      let k12 = dot(b1, iIA * b2) + dot(b1, iIB * b2)
      let (i11, i12, i22, okA) = invertSym2x2(k11, k12, k22)
      if okA:
        let wRel = arena.states[ib].angVel - arena.states[ia].angVel
        let jv1 = dot(wRel, b1) + (if useBias: soft.biasRate * c1 else: T(0))
        let jv2 = dot(wRel, b2) + (if useBias: soft.biasRate * c2 else: T(0))
        let dL1 = -soft.massCoeff * (i11 * jv1 + i12 * jv2) - soft.impulseCoeff * j.angImpulse1
        let dL2 = -soft.massCoeff * (i12 * jv1 + i22 * jv2) - soft.impulseCoeff * j.angImpulse2
        j.angImpulse1 = j.angImpulse1 + dL1
        j.angImpulse2 = j.angImpulse2 + dL2
        applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, b1 * dL1 + b2 * dL2)

      # 3. Optional velocity motor or position servo about hinge axis
      if j.def.enableMotor:
        let kMot = dot(axisA, iIA * axisA) + dot(axisA, iIB * axisA)
        if kMot > eps[T]() * eps[T]():
          let wRel = dot(arena.states[ib].angVel - arena.states[ia].angVel, axisA)
          let maxImp = j.def.maxMotorTorque * h
          if j.def.motorMode == jmmVelocity:
            let dL = -(wRel - j.def.motorSpeed) / kMot
            let oldImp = j.motorImpulse
            let newImp = clamp(oldImp + dL, -maxImp, maxImp)
            let deltaImp = newImp - oldImp
            j.motorImpulse = newImp
            applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, axisA * deltaImp)
          elif useBias:
            let refA = normalize(rotate(qA, j.def.localRefA))
            let refB = normalize(rotate(qB, j.def.localRefB))
            let angle = arctan2(dot(cross(refA, refB), axisA), dot(refA, refB))
            var cErr = angle - j.def.motorTarget
            while cErr > T(PI):
              cErr = cErr - T(2.0 * PI)
            while cErr < T(-PI):
              cErr = cErr + T(2.0 * PI)
            let sSoft = computeSoftCoeffs(j.def.servoHertz, j.def.servoDampingRatio, h)
            let dL = -sSoft.massCoeff * (wRel + sSoft.biasRate * cErr) / kMot - sSoft.impulseCoeff * j.motorImpulse
            let oldImp = j.motorImpulse
            let newImp = clamp(oldImp + dL, -maxImp, maxImp)
            let deltaImp = newImp - oldImp
            j.motorImpulse = newImp
            applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, axisA * deltaImp)

      # 4. Optional angular limits about hinge axis
      if j.def.enableLimit and useBias:
        let refA = normalize(rotate(qA, j.def.localRefA))
        let refB = normalize(rotate(qB, j.def.localRefB))
        let sinA = dot(cross(refA, refB), axisA)
        let cosA = dot(refA, refB)
        let angle = arctan2(sinA, cosA)
        let kLim = dot(axisA, iIA * axisA) + dot(axisA, iIB * axisA)
        if kLim > eps[T]() * eps[T]():
          let wRel = dot(arena.states[ib].angVel - arena.states[ia].angVel, axisA)
          if angle < j.def.lowerAngle:
            let cLim = angle - j.def.lowerAngle
            let dL = -(wRel + soft.biasRate * cLim) / kLim
            let oldImp = j.limitImpulse
            let newImp = max(oldImp + dL, T(0))
            let deltaImp = newImp - oldImp
            j.limitImpulse = newImp
            applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, axisA * deltaImp)
          elif angle > j.def.upperAngle:
            let cLim = angle - j.def.upperAngle
            let dL = -(wRel + soft.biasRate * cLim) / kLim
            let oldImp = j.limitImpulse
            let newImp = min(oldImp + dL, T(0))
            let deltaImp = newImp - oldImp
            j.limitImpulse = newImp
            applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, axisA * deltaImp)
          else:
            j.limitImpulse = T(0)

  of jkWeld:
    # Exact 6x6 Schur-complement coupled linear + angular solve
    let kLL = buildPointToPointMassMatrix(imA, imB, iIA, iIB, rA, rB)
    let kAA = mat3FromColumns(
      iIA.cols[0] + iIB.cols[0],
      iIA.cols[1] + iIB.cols[1],
      iIA.cols[2] + iIB.cols[2],
    )
    let (kAAInv, okAA) = invertSym3x3(kAA)
    let cA = qA * j.def.localFrameA
    let cB = qB * j.def.localFrameB
    let qErr = cB * conj(j.def.refRot) * conj(cA)
    let eL = (pB + rB) - (pA + rA)
    let eA = jointRotVec(qErr)
    let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
    let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
    let rhsL = (vB - vA) + (if useBias: eL * soft.biasRate else: zeroVec3[T]())
    let rhsA = (arena.states[ib].angVel - arena.states[ia].angVel) +
               (if useBias: eA * soft.biasRate else: zeroVec3[T]())

    if okAA:
      let c0 = iIA * cross(rA, vec3(T(1), T(0), T(0))) + iIB * cross(rB, vec3(T(1), T(0), T(0)))
      let c1 = iIA * cross(rA, vec3(T(0), T(1), T(0))) + iIB * cross(rB, vec3(T(0), T(1), T(0)))
      let c2 = iIA * cross(rA, vec3(T(0), T(0), T(1))) + iIB * cross(rB, vec3(T(0), T(0), T(1)))
      let u0 = kAAInv * c0
      let u1 = kAAInv * c1
      let u2 = kAAInv * c2
      let sMat = mat3FromColumns(
        vec3(kLL.cols[0].x - dot(c0, u0), kLL.cols[0].y - dot(c1, u0), kLL.cols[0].z - dot(c2, u0)),
        vec3(kLL.cols[1].x - dot(c0, u1), kLL.cols[1].y - dot(c1, u1), kLL.cols[1].z - dot(c2, u1)),
        vec3(kLL.cols[2].x - dot(c0, u2), kLL.cols[2].y - dot(c1, u2), kLL.cols[2].z - dot(c2, u2)),
      )
      let (sInv, okS) = invertSym3x3(sMat)
      if okS:
        let kInvRhsA = kAAInv * (rhsA * soft.massCoeff)
        let bL = -(rhsL * soft.massCoeff) + vec3(dot(c0, kInvRhsA), dot(c1, kInvRhsA), dot(c2, kInvRhsA))
        let xL = sInv * bL
        let xA = -(kInvRhsA + u0 * xL.x + u1 * xL.y + u2 * xL.z)
        let dP = xL - j.linImpulse * soft.impulseCoeff
        let dL = xA - j.angImpulse * soft.impulseCoeff
        j.linImpulse = j.linImpulse + dP
        j.angImpulse = j.angImpulse + dL
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, dP)
        applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, dL)
    else:
      let (kInv, okK) = invertSym3x3(kLL)
      if okK:
        let dP = -(kInv * (rhsL * soft.massCoeff)) - j.linImpulse * soft.impulseCoeff
        j.linImpulse = j.linImpulse + dP
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, dP)

  of jkPrismatic:
    # 1. Exact 5x5 Schur-complement (2 perpendicular linear + 3 world angular)
    let cA = qA * j.def.localFrameA
    let cB = qB * j.def.localFrameB
    let a = normalize(rotate(cA, vec3(T(1), T(0), T(0))))
    let (n1, n2) = duffOnb(a)
    let d = (pB + rB) - (pA + rA)
    let e1 = dot(d, n1)
    let e2 = dot(d, n2)
    let qErr = cB * conj(j.def.refRot) * conj(cA)
    let eA = jointRotVec(qErr)

    let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
    let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
    let vRel = vB - vA
    let rhsL1 = dot(vRel, n1) + (if useBias: soft.biasRate * e1 else: T(0))
    let rhsL2 = dot(vRel, n2) + (if useBias: soft.biasRate * e2 else: T(0))
    let rhsA = (arena.states[ib].angVel - arena.states[ia].angVel) +
               (if useBias: eA * soft.biasRate else: zeroVec3[T]())

    let rAn1 = cross(rA, n1)
    let rBn1 = cross(rB, n1)
    let rAn2 = cross(rA, n2)
    let rBn2 = cross(rB, n2)
    let k11 = imA + imB + dot(rAn1, iIA * rAn1) + dot(rBn1, iIB * rBn1)
    let k22 = imA + imB + dot(rAn2, iIA * rAn2) + dot(rBn2, iIB * rBn2)
    let k12 = dot(rAn1, iIA * rAn2) + dot(rBn1, iIB * rBn2)
    let kAA = mat3FromColumns(
      iIA.cols[0] + iIB.cols[0],
      iIA.cols[1] + iIB.cols[1],
      iIA.cols[2] + iIB.cols[2],
    )
    let (kAAInv, okAA) = invertSym3x3(kAA)
    if okAA:
      let c1 = iIA * rAn1 + iIB * rBn1
      let c2 = iIA * rAn2 + iIB * rBn2
      let u1 = kAAInv * c1
      let u2 = kAAInv * c2
      let s11 = k11 - dot(c1, u1)
      let s22 = k22 - dot(c2, u2)
      let s12 = k12 - dot(c1, u2)
      let (si11, si12, si22, okS) = invertSym2x2(s11, s12, s22)
      if okS:
        let kInvRhsA = kAAInv * (rhsA * soft.massCoeff)
        let b1 = -(rhsL1 * soft.massCoeff) + dot(c1, kInvRhsA)
        let b2 = -(rhsL2 * soft.massCoeff) + dot(c2, kInvRhsA)
        let xL1 = si11 * b1 + si12 * b2
        let xL2 = si12 * b1 + si22 * b2
        let xA = -(kInvRhsA + u1 * xL1 + u2 * xL2)
        let dP1 = xL1 - soft.impulseCoeff * j.linImpulse.x
        let dP2 = xL2 - soft.impulseCoeff * j.linImpulse.y
        let dL = xA - j.angImpulse * soft.impulseCoeff
        j.linImpulse.x = j.linImpulse.x + dP1
        j.linImpulse.y = j.linImpulse.y + dP2
        j.angImpulse = j.angImpulse + dL
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, n1 * dP1 + n2 * dP2)
        applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, dL)
    else:
      let (i11, i12, i22, okL) = invertSym2x2(k11, k12, k22)
      if okL:
        let dP1 = -soft.massCoeff * (i11 * rhsL1 + i12 * rhsL2) - soft.impulseCoeff * j.linImpulse.x
        let dP2 = -soft.massCoeff * (i12 * rhsL1 + i22 * rhsL2) - soft.impulseCoeff * j.linImpulse.y
        j.linImpulse.x = j.linImpulse.x + dP1
        j.linImpulse.y = j.linImpulse.y + dP2
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, n1 * dP1 + n2 * dP2)

    # Axial effective inverse mass
    let rAa = cross(rA, a)
    let rBa = cross(rB, a)
    let kAxis = imA + imB + dot(rAa, iIA * rAa) + dot(rBa, iIB * rBa)

    # 2. Optional axial velocity motor or position servo
    if j.def.enableMotor and kAxis > eps[T]() * eps[T]():
      let maxF = if j.def.maxMotorForce > T(0): j.def.maxMotorForce else: j.def.maxMotorTorque
      let maxImp = maxF * h
      let vA2 = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
      let vB2 = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
      let vn = dot(vB2 - vA2, a)
      if j.def.motorMode == jmmVelocity:
        let dL = -(vn - j.def.motorSpeed) / kAxis
        let oldImp = j.motorImpulse
        let newImp = clamp(oldImp + dL, -maxImp, maxImp)
        let deltaImp = newImp - oldImp
        j.motorImpulse = newImp
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, a * deltaImp)
      elif useBias:
        let s = dot(d, a)
        let sSoft = computeSoftCoeffs(j.def.servoHertz, j.def.servoDampingRatio, h)
        let dL = -sSoft.massCoeff * (vn + sSoft.biasRate * (s - j.def.motorTarget)) / kAxis -
                 sSoft.impulseCoeff * j.motorImpulse
        let oldImp = j.motorImpulse
        let newImp = clamp(oldImp + dL, -maxImp, maxImp)
        let deltaImp = newImp - oldImp
        j.motorImpulse = newImp
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, a * deltaImp)

    # 3. Optional speculative unilateral axial limits
    if j.def.enableLimit and kAxis > eps[T]() * eps[T]():
      let s = dot(d, a)
      let loErr = s - j.def.lowerTranslation
      let hiErr = s - j.def.upperTranslation
      let vA3 = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
      let vB3 = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
      let vn = dot(vB3 - vA3, a)
      if loErr <= T(0):
        let dL =
          if useBias:
            -soft.massCoeff * (vn + soft.biasRate * loErr) / kAxis - soft.impulseCoeff * j.limitImpulse
          else:
            -vn / kAxis
        let oldImp = j.limitImpulse
        let newImp = max(oldImp + dL, T(0))
        let deltaImp = newImp - oldImp
        j.limitImpulse = newImp
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, a * deltaImp)
      elif hiErr >= T(0):
        let dL =
          if useBias:
            -soft.massCoeff * (vn + soft.biasRate * hiErr) / kAxis - soft.impulseCoeff * j.limitImpulse
          else:
            -vn / kAxis
        let oldImp = j.limitImpulse
        let newImp = min(oldImp + dL, T(0))
        let deltaImp = newImp - oldImp
        j.limitImpulse = newImp
        applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, a * deltaImp)
      elif useBias:
        if loErr + vn * h < T(0):
          let dL = -(vn + loErr / h) / kAxis
          let oldImp = j.limitImpulse
          let newImp = max(oldImp + dL, T(0))
          let deltaImp = newImp - oldImp
          j.limitImpulse = newImp
          applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, a * deltaImp)
        elif hiErr + vn * h > T(0):
          let dL = -(vn + hiErr / h) / kAxis
          let oldImp = j.limitImpulse
          let newImp = min(oldImp + dL, T(0))
          let deltaImp = newImp - oldImp
          j.limitImpulse = newImp
          applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, a * deltaImp)

  of jkSwingTwist:
    let cA = qA * j.def.localFrameA
    let cB = qB * j.def.localFrameB
    let qRel = conj(cA) * cB
    let dec = st_w.swingTwistDecompose(toStQuat(qRel))
    let (_, twAng) = st_w.swingTwistAngles(dec.swing, dec.twist)
    let swJ = st_w.swingEllipseLimit(dec.swing, j.def.swingLimitY, j.def.swingLimitZ)
    let twJ = st_w.twistLimitJacobian(dec.swing)
    let aSw = normalize(rotate(cA, fromStVec3(swJ.axisLocal)))
    let aTw = normalize(rotate(cA, fromStVec3(twJ.axisLocal)))

    let kMat = buildPointToPointMassMatrix(imA, imB, iIA, iIB, rA, rB)
    let (kInv, okK) = invertSym3x3(kMat)

    # 1. 3x3 linear point-to-point block with exact coupled soft damping
    if okK:
      var lAng = zeroVec3[T]()
      if j.def.enableSwingLimit and swJ.active:
        lAng = lAng + aSw * j.swingLimitImpulse
      if j.def.enableTwistLimit and twJ.active:
        lAng = lAng + aTw * j.twistLimitImpulse
      if j.def.enableMotor and twJ.active:
        lAng = lAng + aTw * j.motorImpulse
      let cL = cross(iIA * lAng, rA) + cross(iIB * lAng, rB)
      let cErr = (pB + rB) - (pA + rA)
      let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
      let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
      let vRel = vB - vA
      let bias = if useBias: cErr * soft.biasRate else: zeroVec3[T]()
      let dP = -(kInv * ((vRel + bias) * soft.massCoeff + cL * soft.impulseCoeff)) -
               j.linImpulse * soft.impulseCoeff
      j.linImpulse = j.linImpulse + dP
      applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, dP)

    # 2. Schur-coupled unilateral swing-ellipse limit (exact analytical Jacobian)
    if j.def.enableSwingLimit and swJ.active:
      let cErrNorm = swJ.violation / swJ.scale
      let kAngRaw = dot(aSw, iIA * aSw) + dot(aSw, iIB * aSw)
      let cVec = cross(iIA * aSw, rA) + cross(iIB * aSw, rB)
      let kInvC = if okK: kInv * cVec else: zeroVec3[T]()
      let kEff = max(kAngRaw - dot(cVec, kInvC), T(1e-6) * kAngRaw)
      if kEff > eps[T]() * eps[T]():
        let wRel = dot(arena.states[ib].angVel - arena.states[ia].angVel, aSw)
        let bias = if useBias: soft.biasRate * cErrNorm else: T(0)
        let dL = -soft.massCoeff * (wRel + bias) / kEff - soft.impulseCoeff * j.swingLimitImpulse
        let oldImp = j.swingLimitImpulse
        let newImp = min(oldImp + dL, T(0))
        let deltaImp = newImp - oldImp
        j.swingLimitImpulse = newImp
        applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, aSw * deltaImp)
        if okK:
          let linCorr = -kInvC * deltaImp
          j.linImpulse = j.linImpulse + linCorr
          applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, linCorr)
    else:
      j.swingLimitImpulse = T(0)

    # 3. Schur-coupled unilateral twist limit (disabled near 180 deg singularity)
    if j.def.enableTwistLimit and twJ.active:
      let kAngRaw = dot(aTw, iIA * aTw) + dot(aTw, iIB * aTw)
      let cVec = cross(iIA * aTw, rA) + cross(iIB * aTw, rB)
      let kInvC = if okK: kInv * cVec else: zeroVec3[T]()
      let kEff = max(kAngRaw - dot(cVec, kInvC), T(1e-6) * kAngRaw)
      if kEff > eps[T]() * eps[T]():
        let wRel = dot(arena.states[ib].angVel - arena.states[ia].angVel, aTw)
        if twAng < j.def.twistMin:
          let cErrNorm = (twAng - j.def.twistMin) / twJ.scale
          let bias = if useBias: soft.biasRate * cErrNorm else: T(0)
          let dL = -soft.massCoeff * (wRel + bias) / kEff - soft.impulseCoeff * j.twistLimitImpulse
          let oldImp = j.twistLimitImpulse
          let newImp = max(oldImp + dL, T(0))
          let deltaImp = newImp - oldImp
          j.twistLimitImpulse = newImp
          applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, aTw * deltaImp)
          if okK:
            let linCorr = -kInvC * deltaImp
            j.linImpulse = j.linImpulse + linCorr
            applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, linCorr)
        elif twAng > j.def.twistMax:
          let cErrNorm = (twAng - j.def.twistMax) / twJ.scale
          let bias = if useBias: soft.biasRate * cErrNorm else: T(0)
          let dL = -soft.massCoeff * (wRel + bias) / kEff - soft.impulseCoeff * j.twistLimitImpulse
          let oldImp = j.twistLimitImpulse
          let newImp = min(oldImp + dL, T(0))
          let deltaImp = newImp - oldImp
          j.twistLimitImpulse = newImp
          applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, aTw * deltaImp)
          if okK:
            let linCorr = -kInvC * deltaImp
            j.linImpulse = j.linImpulse + linCorr
            applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, linCorr)
        else:
          j.twistLimitImpulse = T(0)
    else:
      j.twistLimitImpulse = T(0)

    # 4. Optional twist velocity motor or position servo
    if j.def.enableMotor and twJ.active:
      let kAngRaw = dot(aTw, iIA * aTw) + dot(aTw, iIB * aTw)
      let cVec = cross(iIA * aTw, rA) + cross(iIB * aTw, rB)
      let kInvC = if okK: kInv * cVec else: zeroVec3[T]()
      let kEff = max(kAngRaw - dot(cVec, kInvC), T(1e-6) * kAngRaw)
      if kEff > eps[T]() * eps[T]():
        let wRel = dot(arena.states[ib].angVel - arena.states[ia].angVel, aTw)
        let maxImp = j.def.maxMotorTorque * h
        if j.def.motorMode == jmmVelocity:
          let dL = -(wRel - j.def.motorSpeed / twJ.scale) / kEff
          let oldImp = j.motorImpulse
          let newImp = clamp(oldImp + dL, -maxImp, maxImp)
          let deltaImp = newImp - oldImp
          j.motorImpulse = newImp
          applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, aTw * deltaImp)
          if okK:
            let linCorr = -kInvC * deltaImp
            j.linImpulse = j.linImpulse + linCorr
            applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, linCorr)
        elif useBias:
          var cErr = twAng - j.def.motorTarget
          while cErr > T(PI):
            cErr = cErr - T(2.0 * PI)
          while cErr < T(-PI):
            cErr = cErr + T(2.0 * PI)
          let cErrNorm = cErr / twJ.scale
          let sSoft = computeSoftCoeffs(j.def.servoHertz, j.def.servoDampingRatio, h)
          let dL = -sSoft.massCoeff * (wRel + sSoft.biasRate * cErrNorm) / kEff -
                   sSoft.impulseCoeff * j.motorImpulse
          let oldImp = j.motorImpulse
          let newImp = clamp(oldImp + dL, -maxImp, maxImp)
          let deltaImp = newImp - oldImp
          j.motorImpulse = newImp
          applyAngImp(arena, ia, ib, dynA, dynB, iIA, iIB, aTw * deltaImp)
          if okK:
            let linCorr = -kInvC * deltaImp
            j.linImpulse = j.linImpulse + linCorr
            applyLinImp(arena, ia, ib, dynA, dynB, imA, imB, iIA, iIB, rA, rB, linCorr)

proc solveJoints*[T: SomeFloat](
  arena: var BodyArena[T];
  joints: var seq[JointState[T]];
  h: T;
  useBias: bool;
) =
  for ji in 0 ..< joints.len:
    solveOneJoint(arena, joints[ji], h, useBias)

proc accumulateOneJointSubstepImpulse*[T: SomeFloat](
  arena: BodyArena[T];
  j: var JointState[T];
) {.inline.} =
  ## Accumulates the solved substep impulse into frameLinImpulse / frameAngImpulse
  ## for substep-invariant frame-averaged breakable joint evaluation (|sum_s lambda_s| / dt).
  if not j.alive or j.idxA < 0 or j.idxB < 0:
    return
  let ia = j.idxA
  let ib = j.idxB
  let dynA = arena.sims[ia].kind == btDynamic
  let dynB = arena.sims[ib].kind == btDynamic
  if not dynA and not dynB:
    return
  if (not dynA or arena.isSleeping(ia)) and (not dynB or arena.isSleeping(ib)):
    return

  case j.def.kind
  of jkDistance:
    let (pA, qA, _) = currentBodyPose(arena, ia)
    let (pB, qB, _) = currentBodyPose(arena, ib)
    let d = (pB + rotate(qB, j.def.localAnchorB)) - (pA + rotate(qA, j.def.localAnchorA))
    let (u, ok) = tryNormalize(d)
    if ok:
      j.frameLinImpulse = j.frameLinImpulse + u * j.distImpulse

  of jkBallSocket:
    j.frameLinImpulse = j.frameLinImpulse + j.linImpulse

  of jkHinge:
    j.frameLinImpulse = j.frameLinImpulse + j.linImpulse
    let (_, qA, _) = currentBodyPose(arena, ia)
    let (_, qB, _) = currentBodyPose(arena, ib)
    let axisA = normalize(rotate(qA, j.def.localAxisA))
    let axisB = normalize(rotate(qB, j.def.localAxisB))
    let (u1, u2) = duffOnb(axisA)
    let b1 = cross(axisB, u1)
    let b2 = cross(axisB, u2)
    j.frameAngImpulse = j.frameAngImpulse + b1 * j.angImpulse1 + b2 * j.angImpulse2 +
                        axisA * (j.motorImpulse + j.limitImpulse)

  of jkWeld:
    j.frameLinImpulse = j.frameLinImpulse + j.linImpulse
    j.frameAngImpulse = j.frameAngImpulse + j.angImpulse

  of jkPrismatic:
    let (_, qA, _) = currentBodyPose(arena, ia)
    let cA = qA * j.def.localFrameA
    let a = normalize(rotate(cA, vec3(T(1), T(0), T(0))))
    let (n1, n2) = duffOnb(a)
    j.frameLinImpulse = j.frameLinImpulse + n1 * j.linImpulse.x + n2 * j.linImpulse.y +
                        a * (j.motorImpulse + j.limitImpulse)
    j.frameAngImpulse = j.frameAngImpulse + j.angImpulse

  of jkSwingTwist:
    j.frameLinImpulse = j.frameLinImpulse + j.linImpulse
    if j.swingLimitImpulse != T(0) or j.twistLimitImpulse != T(0) or j.motorImpulse != T(0):
      let (_, qA, _) = currentBodyPose(arena, ia)
      let (_, qB, _) = currentBodyPose(arena, ib)
      let cA = qA * j.def.localFrameA
      let cB = qB * j.def.localFrameB
      let dec = st_w.swingTwistDecompose(toStQuat(conj(cA) * cB))
      var ang = zeroVec3[T]()
      if j.swingLimitImpulse != T(0):
        let swJ = st_w.swingEllipseLimit(dec.swing, j.def.swingLimitY, j.def.swingLimitZ)
        ang = ang + normalize(rotate(cA, fromStVec3(swJ.axisLocal))) * j.swingLimitImpulse
      if j.twistLimitImpulse != T(0) or j.motorImpulse != T(0):
        let twJ = st_w.twistLimitJacobian(dec.swing)
        ang = ang + normalize(rotate(cA, fromStVec3(twJ.axisLocal))) * (j.twistLimitImpulse + j.motorImpulse)
      j.frameAngImpulse = j.frameAngImpulse + ang

proc accumulateJointSubstepImpulses*[T: SomeFloat](
  arena: BodyArena[T];
  joints: var openArray[JointState[T]];
) =
  for ji in 0 ..< joints.len:
    accumulateOneJointSubstepImpulse(arena, joints[ji])
