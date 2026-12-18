## Core 3D Soft Joints for TGS_Soft parameterized over `T: SomeFloat`.
##
## Implements:
## - `jkDistance`: 1-DOF distance constraint with per-substep anchor refresh
## - `jkBallSocket`: 3-DOF spherical joint with exact 3x3 block linear solve
## - `jkHinge`: 5-DOF revolute joint (3x3 block linear + 2-DOF angular alignment
##   + optional angle limits & velocity motor)
##
## Every joint refreshes its world lever arms `rA, rB` and joint axes on every
## substep from `pos + deltaPos` and `quatFromRotationVector(deltaRotVec) * rot`
## to prevent pendulum energy blow-up (Note 014).

import std/math
import ../math/[scalar, vec3, mat3, quat]
import ./arena
import ./contact_cache
import ./solver

type
  JointKind* = enum
    jkDistance
    jkBallSocket
    jkHinge

  JointHandle* = object
    index*: uint32
    gen*: uint32

  JointDef*[T: SomeFloat] = object
    kind*: JointKind
    bodyA*, bodyB*: BodyHandle
    localAnchorA*, localAnchorB*: Vec3[T]
    localAxisA*, localAxisB*: Vec3[T]
    localRefA*, localRefB*: Vec3[T] ## Optional perpendicular reference axes for hinge limits
    restLength*: T
    hertz*: T
    dampingRatio*: T
    enableLimit*: bool
    lowerAngle*, upperAngle*: T
    enableMotor*: bool
    motorSpeed*: T
    maxMotorTorque*: T
    collideConnected*: bool

  JointState*[T: SomeFloat] = object
    alive*: bool
    gen*: uint32
    def*: JointDef[T]
    # Cached dense indices refreshed each frame in prepareJoints
    idxA*, idxB*: int32
    # Warm-started impulses
    distImpulse*: T
    linImpulse*: Vec3[T]
    angImpulse1*, angImpulse2*: T
    motorImpulse*: T
    limitImpulse*: T

const
  InvalidJointHandle* = JointHandle(index: high(uint32), gen: 0'u32)

func `==`*(a, b: JointHandle): bool {.inline.} =
  a.index == b.index and a.gen == b.gen

func distanceJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB: Vec3[T];
  restLength: T;
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
): JointDef[T] {.inline.} =
  JointDef[T](
    kind: jkDistance,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: vec3(T(1), T(0), T(0)),
    localAxisB: vec3(T(1), T(0), T(0)),
    restLength: restLength,
    hertz: hertz,
    dampingRatio: dampingRatio,
  )

func ballSocketJointDef*[T: SomeFloat](
  bodyA, bodyB: BodyHandle;
  localAnchorA, localAnchorB: Vec3[T];
  hertz: T = T(30.0);
  dampingRatio: T = T(1.0);
): JointDef[T] {.inline.} =
  JointDef[T](
    kind: jkBallSocket,
    bodyA: bodyA,
    bodyB: bodyB,
    localAnchorA: localAnchorA,
    localAnchorB: localAnchorB,
    localAxisA: vec3(T(1), T(0), T(0)),
    localAxisB: vec3(T(1), T(0), T(0)),
    hertz: hertz,
    dampingRatio: dampingRatio,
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
  motorSpeed: T = T(0);
  maxMotorTorque: T = T(0);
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
    hertz: hertz,
    dampingRatio: dampingRatio,
    enableLimit: enableLimit,
    lowerAngle: lowerAngle,
    upperAngle: upperAngle,
    enableMotor: enableMotor,
    motorSpeed: motorSpeed,
    maxMotorTorque: maxMotorTorque,
  )

func currentBodyPose[T: SomeFloat](
  arena: BodyArena[T];
  idx: int32;
): tuple[pos: Vec3[T], rot: Quat[T]] {.inline.} =
  let p = arena.sims[idx].pos + arena.states[idx].deltaPos
  let dTheta = arena.states[idx].deltaRotVec
  let q =
    if lengthSq(dTheta) > T(0):
      normalize(quatFromRotationVector(dTheta) * arena.sims[idx].rot)
    else:
      arena.sims[idx].rot
  (p, q)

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

proc prepareJoints*[T: SomeFloat](
  arena: BodyArena[T];
  joints: var seq[JointState[T]];
) =
  ## Resolves live dense body indices for all joints at the start of a frame.
  for ji in 0 ..< joints.len:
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

proc warmStartJoints*[T: SomeFloat](
  arena: var BodyArena[T];
  joints: openArray[JointState[T]];
) =
  for ji in 0 ..< joints.len:
    if not joints[ji].alive or joints[ji].idxA < 0 or joints[ji].idxB < 0:
      continue
    let ia = joints[ji].idxA
    let ib = joints[ji].idxB
    if arena.sims[ia].kind != btDynamic and arena.sims[ib].kind != btDynamic:
      continue
    let imA = arena.states[ia].invMass
    let imB = arena.states[ib].invMass
    let iIA = arena.sims[ia].invInertiaWorld
    let iIB = arena.sims[ib].invInertiaWorld
    let dynA = arena.sims[ia].kind == btDynamic
    let dynB = arena.sims[ib].kind == btDynamic

    let (pA, qA) = currentBodyPose(arena, ia)
    let (pB, qB) = currentBodyPose(arena, ib)
    let rA = rotate(qA, joints[ji].def.localAnchorA)
    let rB = rotate(qB, joints[ji].def.localAnchorB)

    case joints[ji].def.kind
    of jkDistance:
      let d = (pB + rB) - (pA + rA)
      let (u, ok) = tryNormalize(d)
      if ok:
        let p = u * joints[ji].distImpulse
        if dynA:
          arena.states[ia].linVel = arena.states[ia].linVel - p * imA
          arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, p))
        if dynB:
          arena.states[ib].linVel = arena.states[ib].linVel + p * imB
          arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, p))
    of jkBallSocket, jkHinge:
      let p = joints[ji].linImpulse
      if dynA:
        arena.states[ia].linVel = arena.states[ia].linVel - p * imA
        arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, p))
      if dynB:
        arena.states[ib].linVel = arena.states[ib].linVel + p * imB
        arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, p))

      if joints[ji].def.kind == jkHinge:
        let axisA = normalize(rotate(qA, joints[ji].def.localAxisA))
        let axisB = normalize(rotate(qB, joints[ji].def.localAxisB))
        let (u1, u2) = duffOnb(axisA)
        let b1 = cross(axisB, u1)
        let b2 = cross(axisB, u2)
        let angP = b1 * joints[ji].angImpulse1 + b2 * joints[ji].angImpulse2 +
                   axisA * (joints[ji].motorImpulse + joints[ji].limitImpulse)
        if dynA:
          arena.states[ia].angVel = arena.states[ia].angVel - (iIA * angP)
        if dynB:
          arena.states[ib].angVel = arena.states[ib].angVel + (iIB * angP)

proc solveJoints*[T: SomeFloat](
  arena: var BodyArena[T];
  joints: var seq[JointState[T]];
  h: T;
  useBias: bool;
) =
  ## Solves all active joints for one velocity iteration inside a `TGS_Soft` substep.
  for ji in 0 ..< joints.len:
    if not joints[ji].alive or joints[ji].idxA < 0 or joints[ji].idxB < 0:
      continue
    let ia = joints[ji].idxA
    let ib = joints[ji].idxB
    let dynA = arena.sims[ia].kind == btDynamic
    let dynB = arena.sims[ib].kind == btDynamic
    if not dynA and not dynB:
      continue
    if (not dynA or arena.isSleeping(ia)) and (not dynB or arena.isSleeping(ib)):
      continue

    let imA = arena.states[ia].invMass
    let imB = arena.states[ib].invMass
    let iIA = arena.sims[ia].invInertiaWorld
    let iIB = arena.sims[ib].invInertiaWorld

    # Recompute world poses and lever arms per substep (prevents pendulum energy blow-up)
    let (pA, qA) = currentBodyPose(arena, ia)
    let (pB, qB) = currentBodyPose(arena, ib)
    let rA = rotate(qA, joints[ji].def.localAnchorA)
    let rB = rotate(qB, joints[ji].def.localAnchorB)

    let soft =
      if useBias:
        computeSoftCoeffs(joints[ji].def.hertz, joints[ji].def.dampingRatio, h)
      else:
        SoftCoeffs[T](biasRate: T(0), massCoeff: T(1), impulseCoeff: T(0))

    case joints[ji].def.kind
    of jkDistance:
      let d = (pB + rB) - (pA + rA)
      let curLen = length(d)
      let u = if curLen > eps[T](): d * (T(1) / curLen) else: vec3(T(0), T(1), T(0))
      let cErr = curLen - joints[ji].def.restLength
      let ruA = cross(rA, u)
      let ruB = cross(rB, u)
      let k = imA + imB + dot(ruA, iIA * ruA) + dot(ruB, iIB * ruB)
      if k > eps[T]() * eps[T]():
        let effMass = T(1) / k
        let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
        let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
        let vn = dot(vB - vA, u)
        let bias = if useBias: soft.biasRate * cErr else: T(0)
        let dLambda = -effMass * soft.massCoeff * (vn + bias) - soft.impulseCoeff * joints[ji].distImpulse
        joints[ji].distImpulse = joints[ji].distImpulse + dLambda
        let p = u * dLambda
        if dynA:
          arena.states[ia].linVel = arena.states[ia].linVel - p * imA
          arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, p))
        if dynB:
          arena.states[ib].linVel = arena.states[ib].linVel + p * imB
          arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, p))

    of jkBallSocket, jkHinge:
      # 1. Exact 3x3 block linear point-to-point solve
      let kMat = buildPointToPointMassMatrix(imA, imB, iIA, iIB, rA, rB)
      let det = determinant(kMat)
      if abs(det) > eps[T]() * eps[T]() * eps[T]():
        let kInv = inverse(kMat)
        let cErr = (pB + rB) - (pA + rA)
        let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
        let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
        let vRel = vB - vA
        let bias = if useBias: cErr * soft.biasRate else: zeroVec3[T]()
        let dP = -(kInv * ((vRel + bias) * soft.massCoeff)) - joints[ji].linImpulse * soft.impulseCoeff
        joints[ji].linImpulse = joints[ji].linImpulse + dP
        if dynA:
          arena.states[ia].linVel = arena.states[ia].linVel - dP * imA
          arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, dP))
        if dynB:
          arena.states[ib].linVel = arena.states[ib].linVel + dP * imB
          arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, dP))

      if joints[ji].def.kind == jkHinge:
        # 2. 2-DOF angular alignment (keep axisB aligned with axisA)
        let axisA = normalize(rotate(qA, joints[ji].def.localAxisA))
        let axisB = normalize(rotate(qB, joints[ji].def.localAxisB))
        let (u1, u2) = duffOnb(axisA)
        let b1 = cross(axisB, u1)
        let b2 = cross(axisB, u2)
        let c1 = dot(axisB, u1)
        let c2 = dot(axisB, u2)

        let k11 = dot(b1, iIA * b1) + dot(b1, iIB * b1)
        let k22 = dot(b2, iIA * b2) + dot(b2, iIB * b2)
        let k12 = dot(b1, iIA * b2) + dot(b1, iIB * b2)
        let detA = k11 * k22 - k12 * k12
        if detA > eps[T]() * eps[T]():
          let wRel = arena.states[ib].angVel - arena.states[ia].angVel
          let jv1 = dot(wRel, b1) + (if useBias: soft.biasRate * c1 else: T(0))
          let jv2 = dot(wRel, b2) + (if useBias: soft.biasRate * c2 else: T(0))
          let invDetA = T(1) / detA
          let dL1 = -soft.massCoeff * (k22 * jv1 - k12 * jv2) * invDetA - soft.impulseCoeff * joints[ji].angImpulse1
          let dL2 = -soft.massCoeff * (-k12 * jv1 + k11 * jv2) * invDetA - soft.impulseCoeff * joints[ji].angImpulse2
          joints[ji].angImpulse1 = joints[ji].angImpulse1 + dL1
          joints[ji].angImpulse2 = joints[ji].angImpulse2 + dL2
          let angP = b1 * dL1 + b2 * dL2
          if dynA:
            arena.states[ia].angVel = arena.states[ia].angVel - (iIA * angP)
          if dynB:
            arena.states[ib].angVel = arena.states[ib].angVel + (iIB * angP)

        # 3. Optional velocity motor about hinge axis
        if joints[ji].def.enableMotor:
          let kMot = dot(axisA, iIA * axisA) + dot(axisA, iIB * axisA)
          if kMot > eps[T]() * eps[T]():
            let wRel = dot(arena.states[ib].angVel - arena.states[ia].angVel, axisA)
            let dL = -(wRel - joints[ji].def.motorSpeed) / kMot
            let maxImp = joints[ji].def.maxMotorTorque * h
            let oldImp = joints[ji].motorImpulse
            let newImp = clamp(oldImp + dL, -maxImp, maxImp)
            let deltaImp = newImp - oldImp
            joints[ji].motorImpulse = newImp
            let motP = axisA * deltaImp
            if dynA:
              arena.states[ia].angVel = arena.states[ia].angVel - (iIA * motP)
            if dynB:
              arena.states[ib].angVel = arena.states[ib].angVel + (iIB * motP)

        # 4. Optional angular limits about hinge axis
        if joints[ji].def.enableLimit and useBias:
          let refA = normalize(rotate(qA, joints[ji].def.localRefA))
          let refB = normalize(rotate(qB, joints[ji].def.localRefB))
          let sinA = dot(cross(refA, refB), axisA)
          let cosA = dot(refA, refB)
          let angle = arctan2(sinA, cosA)
          let kLim = dot(axisA, iIA * axisA) + dot(axisA, iIB * axisA)
          if kLim > eps[T]() * eps[T]():
            let wRel = dot(arena.states[ib].angVel - arena.states[ia].angVel, axisA)
            if angle < joints[ji].def.lowerAngle:
              let cLim = angle - joints[ji].def.lowerAngle
              let dL = -(wRel + soft.biasRate * cLim) / kLim
              let oldImp = joints[ji].limitImpulse
              let newImp = max(oldImp + dL, T(0))
              let deltaImp = newImp - oldImp
              joints[ji].limitImpulse = newImp
              let limP = axisA * deltaImp
              if dynA: arena.states[ia].angVel = arena.states[ia].angVel - (iIA * limP)
              if dynB: arena.states[ib].angVel = arena.states[ib].angVel + (iIB * limP)
            elif angle > joints[ji].def.upperAngle:
              let cLim = angle - joints[ji].def.upperAngle
              let dL = -(wRel + soft.biasRate * cLim) / kLim
              let oldImp = joints[ji].limitImpulse
              let newImp = min(oldImp + dL, T(0))
              let deltaImp = newImp - oldImp
              joints[ji].limitImpulse = newImp
              let limP = axisA * deltaImp
              if dynA: arena.states[ia].angVel = arena.states[ia].angVel - (iIA * limP)
              if dynB: arena.states[ib].angVel = arena.states[ib].angVel + (iIB * limP)
            else:
              joints[ji].limitImpulse = T(0)
