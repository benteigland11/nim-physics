## TGS_Soft (Box2D v3 Soft Step) Contact Solver parameterized over `T: SomeFloat`.
##
## Implements:
## - Ross Nordby / Box2D v3 mass-independent soft constraint coefficients
##   (`dLambdaN = -normalMass * mCoeff * (vn + bias) - iCoeff * normalImpulse`)
## - Exact 2x2 block + isotropic 2D Coulomb disk friction
## - Midpoint contact lever arms (`mid = (worldA + worldB) * 0.5`)
## - Speculative contacts (warm-start skipped when `sep0 > 0`)
## - Post-substep single-shot rigid-mass restitution (`applyRestitution`)

import std/math
import ../math/[scalar, vec3, mat3]
import ../rotation_dynamics
import ../collision/manifold
import ./arena
import ./contact_cache

type
  SolveOrder* = enum
    soCanonical     ## Original pair-sorted contact order (default)
    soColoredScalar ## 24-color bucket order, scalar kernel
    soColoredSimd   ## 24-color bucket order, Wide-4 SIMD AoSoA kernel + scalar tail

  SoftCoeffs*[T: SomeFloat] = object
    biasRate*: T
    massCoeff*: T
    impulseCoeff*: T

  SolverConfig*[T: SomeFloat] = object
    gravity*: Vec3[T]
    substeps*: int
    velocityIterations*: int
    contactHertz*: T
    contactDampingRatio*: T
    maxPenetrationBias*: T
    restitutionThreshold*: T
    hitEventThreshold*: T
    speculativeMargin*: T
    enableWarmStarting*: bool
    enableRelaxation*: bool
    enableSleeping*: bool
    gyroMode*: GyroMode
    solveOrder*: SolveOrder

  SolverPoint*[T: SomeFloat] = object
    rA*, rB*: Vec3[T]
    sep0*: T
    normalImpulse*: T
    totalNormalImpulse*: T
    tImpulse1*, tImpulse2*: T
    normalMass*: T
    k11*, k12*, k22*: T
    restitutionBias*: T
    vn0*: T
    featureId*: uint64

  SolverContact*[T: SomeFloat] = object
    bodyA*, bodyB*: int32
    normal*, t1*, t2*: Vec3[T]
    friction*, restitution*: T
    count*: int
    points*: array[4, SolverPoint[T]]
    cacheIdx*: int
    frictionEnergyJ*: T

func defaultSolverConfig*[T: SomeFloat](): SolverConfig[T] {.inline.} =
  SolverConfig[T](
    gravity: vec3(T(0), T(-9.81), T(0)),
    substeps: 4,
    velocityIterations: 2,
    contactHertz: T(30.0),
    contactDampingRatio: T(1.0),
    maxPenetrationBias: T(4.0),
    restitutionThreshold: T(1.0),
    hitEventThreshold: T(1.0),
    speculativeMargin: T(0.02),
    enableWarmStarting: true,
    enableRelaxation: true,
    enableSleeping: false,
    gyroMode: gmImplicitEuler,
    solveOrder: soCanonical,
  )

func computeSoftCoeffs*[T: SomeFloat](hertz, zeta, h: T): SoftCoeffs[T] {.inline.} =
  ## Box2D v3 / Ross Nordby mass-independent soft constraint coefficients for
  ## substep duration `h`, frequency `hertz` (Hz), and damping ratio `zeta`.
  if hertz <= T(0):
    return SoftCoeffs[T](biasRate: T(0), massCoeff: T(1), impulseCoeff: T(0))
  let hClamped = min(hertz, T(0.25) / h)
  let omega = T(2.0 * PI) * hClamped
  let a1 = T(2) * zeta + h * omega
  let a2 = h * omega * a1
  let a3 = T(1) / (T(1) + a2)
  SoftCoeffs[T](
    biasRate: omega / a1,
    massCoeff: a2 * a3,
    impulseCoeff: a3,
  )

proc buildSolverContact*[T: SomeFloat](
  arena: BodyArena[T];
  ia, ib: int32;
  m: ContactManifold[T];
  cacheIdx: int;
  cfg: SolverConfig[T];
  frictionOverride: T = T(-1);
): SolverContact[T] =
  let (t1, t2) = duffOnb(m.normal)
  let simA = unsafeAddr arena.sims[ia]
  let simB = unsafeAddr arena.sims[ib]
  let stA = arena.states[ia]
  let stB = arena.states[ib]
  let effFriction =
    if frictionOverride >= T(0): frictionOverride
    else: sqrt(max(T(0), simA.friction * simB.friction))

  result = SolverContact[T](
    bodyA: ia,
    bodyB: ib,
    normal: m.normal,
    t1: t1,
    t2: t2,
    friction: effFriction,
    restitution: max(simA.restitution, simB.restitution),
    count: m.count,
    cacheIdx: cacheIdx,
  )

  let imA = stA.invMass
  let imB = stB.invMass
  let iIA = simA.invInertiaWorld
  let iIB = simB.invInertiaWorld

  for i in 0 ..< m.count:
    let pt = m.points[i]
    # Midpoint lever arm ensures (posA + rA) == (posB + rB)
    let mid = (pt.worldA + pt.worldB) * T(0.5)
    let rA = mid - simA.pos
    let rB = mid - simB.pos

    let rnA = cross(rA, m.normal)
    let rnB = cross(rB, m.normal)
    let kN = imA + imB + dot(rnA, iIA * rnA) + dot(rnB, iIB * rnB)
    let normalMass = if kN > T(0): T(1) / kN else: T(0)

    let rt1A = cross(rA, t1)
    let rt1B = cross(rB, t1)
    let rt2A = cross(rA, t2)
    let rt2B = cross(rB, t2)
    let k11 = imA + imB + dot(rt1A, iIA * rt1A) + dot(rt1B, iIB * rt1B)
    let k22 = imA + imB + dot(rt2A, iIA * rt2A) + dot(rt2B, iIB * rt2B)
    let k12 = dot(rt1A, iIA * rt2A) + dot(rt1B, iIB * rt2B)

    let vA = stA.linVel + cross(stA.angVel, rA)
    let vB = stB.linVel + cross(stB.angVel, rB)
    let vn0 = dot(vB - vA, m.normal)
    let restBias =
      if vn0 < -cfg.restitutionThreshold and result.restitution > T(0):
        -result.restitution * vn0
      else:
        T(0)

    result.points[i] = SolverPoint[T](
      rA: rA,
      rB: rB,
      sep0: -pt.penetration,
      normalImpulse: pt.normalImpulse,
      totalNormalImpulse: T(0),
      tImpulse1: pt.tangentImpulse1,
      tImpulse2: pt.tangentImpulse2,
      normalMass: normalMass,
      k11: k11,
      k12: k12,
      k22: k22,
      restitutionBias: restBias,
      vn0: vn0,
      featureId: pt.featureId,
    )

proc warmStartOneContact*[T: SomeFloat](
  arena: var BodyArena[T];
  c: var SolverContact[T];
) {.inline.} =
  let ia = c.bodyA
  let ib = c.bodyB
  let imA = arena.states[ia].invMass
  let imB = arena.states[ib].invMass
  let iIA = arena.sims[ia].invInertiaWorld
  let iIB = arena.sims[ib].invInertiaWorld
  let dynA = arena.sims[ia].kind == btDynamic
  let dynB = arena.sims[ib].kind == btDynamic
  let n = c.normal
  let t1 = c.t1
  let t2 = c.t2

  for pi in 0 ..< c.count:
    if c.points[pi].sep0 > T(0):
      c.points[pi].normalImpulse = T(0)
      c.points[pi].tImpulse1 = T(0)
      c.points[pi].tImpulse2 = T(0)
      continue
    let rA = c.points[pi].rA
    let rB = c.points[pi].rB
    let tI1 = c.points[pi].tImpulse1
    let tI2 = c.points[pi].tImpulse2
    let vAB = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
    let vBB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
    let vRelB = vBB - vAB
    let vt1B = dot(vRelB, t1)
    let vt2B = dot(vRelB, t2)
    let p = n * c.points[pi].normalImpulse +
            t1 * tI1 +
            t2 * tI2
    if dynA:
      arena.states[ia].linVel = arena.states[ia].linVel - p * imA
      arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, p))
    if dynB:
      arena.states[ib].linVel = arena.states[ib].linVel + p * imB
      arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, p))
    let vAA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
    let vBA = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
    let vRelA = vBA - vAA
    let vt1A = dot(vRelA, t1)
    let vt2A = dot(vRelA, t2)
    c.frictionEnergyJ -= T(0.5) * ((vt1B + vt1A) * tI1 + (vt2B + vt2A) * tI2)


proc warmStartContacts*[T: SomeFloat](
  arena: var BodyArena[T];
  contacts: var openArray[SolverContact[T]];
) =
  for ci in 0 ..< contacts.len:
    warmStartOneContact(arena, contacts[ci])

proc resetContactImpulsesOne*[T: SomeFloat](c: var SolverContact[T]) {.inline.} =
  for pi in 0 ..< c.count:
    c.points[pi].normalImpulse = T(0)
    c.points[pi].tImpulse1 = T(0)
    c.points[pi].tImpulse2 = T(0)

proc resetContactImpulses*[T: SomeFloat](contacts: var openArray[SolverContact[T]]) =
  for ci in 0 ..< contacts.len:
    resetContactImpulsesOne(contacts[ci])

proc solveOneContact*[T: SomeFloat](
  arena: var BodyArena[T];
  c: var SolverContact[T];
  soft: SoftCoeffs[T];
  h: T;
  maxPenetrationBias: T;
  useBias: bool;
) {.inline.} =
  let ia = c.bodyA
  let ib = c.bodyB
  let imA = arena.states[ia].invMass
  let imB = arena.states[ib].invMass
  let iIA = arena.sims[ia].invInertiaWorld
  let iIB = arena.sims[ib].invInertiaWorld
  let dynA = arena.sims[ia].kind == btDynamic
  let dynB = arena.sims[ib].kind == btDynamic
  let n = c.normal
  let t1 = c.t1
  let t2 = c.t2
  let mu = c.friction

  for pi in 0 ..< c.count:
    let rA = c.points[pi].rA
    let rB = c.points[pi].rB

    let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
    let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
    let vn = dot(vB - vA, n)

    var bias = T(0)
    var mCoeff = T(1)
    var iCoeff = T(0)

    let dA = arena.states[ia].deltaPos + cross(arena.states[ia].deltaRotVec, rA)
    let dB = arena.states[ib].deltaPos + cross(arena.states[ib].deltaRotVec, rB)
    let sep = c.points[pi].sep0 + dot(dB - dA, n)
    if sep > T(0):
      bias = sep / h
      mCoeff = T(1)
      iCoeff = T(0)
    elif useBias:
      bias = max(soft.biasRate * sep, -maxPenetrationBias)
      mCoeff = soft.massCoeff
      iCoeff = soft.impulseCoeff

    # Mandatory dimensionless impulse damping form (Trap 1, Note 015)
    let dLambdaN = -c.points[pi].normalMass * mCoeff * (vn + bias) -
                   iCoeff * c.points[pi].normalImpulse
    let oldN = c.points[pi].normalImpulse
    let newN = max(oldN + dLambdaN, T(0))
    let deltaN = newN - oldN
    c.points[pi].normalImpulse = newN
    c.points[pi].totalNormalImpulse = max(c.points[pi].totalNormalImpulse, newN)

    let pN = n * deltaN
    if dynA:
      arena.states[ia].linVel = arena.states[ia].linVel - pN * imA
      arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, pN))
    if dynB:
      arena.states[ib].linVel = arena.states[ib].linVel + pN * imB
      arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, pN))

    # Exact 2x2 block + isotropic 2D Coulomb disk friction
    let vA2 = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
    let vB2 = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
    let vRel2 = vB2 - vA2
    let vt1 = dot(vRel2, t1)
    let vt2 = dot(vRel2, t2)

    let k11 = c.points[pi].k11
    let k12 = c.points[pi].k12
    let k22 = c.points[pi].k22
    let det = k11 * k22 - k12 * k12
    var dJ1 = T(0)
    var dJ2 = T(0)
    if det > eps[T]() * eps[T]():
      let invDet = T(1) / det
      dJ1 = -(k22 * vt1 - k12 * vt2) * invDet
      dJ2 = -(-k12 * vt1 + k11 * vt2) * invDet

    let oldJ1 = c.points[pi].tImpulse1
    let oldJ2 = c.points[pi].tImpulse2
    var newJ1 = oldJ1 + dJ1
    var newJ2 = oldJ2 + dJ2

    let maxFriction = mu * c.points[pi].normalImpulse
    let magSq = newJ1 * newJ1 + newJ2 * newJ2
    if magSq > maxFriction * maxFriction:
      let mag = sqrt(magSq)
      if mag > T(0):
        let scale = maxFriction / mag
        newJ1 *= scale
        newJ2 *= scale
      else:
        newJ1 = T(0)
        newJ2 = T(0)

    let deltaJ1 = newJ1 - oldJ1
    let deltaJ2 = newJ2 - oldJ2
    c.points[pi].tImpulse1 = newJ1
    c.points[pi].tImpulse2 = newJ2
    c.frictionEnergyJ -= (vt1 * deltaJ1 + vt2 * deltaJ2) +
      T(0.5) * (k11 * deltaJ1 * deltaJ1 + T(2) * k12 * deltaJ1 * deltaJ2 + k22 * deltaJ2 * deltaJ2)

    let pT = t1 * deltaJ1 + t2 * deltaJ2
    if dynA:
      arena.states[ia].linVel = arena.states[ia].linVel - pT * imA
      arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, pT))
    if dynB:
      arena.states[ib].linVel = arena.states[ib].linVel + pT * imB
      arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, pT))


proc solveContacts*[T: SomeFloat](
  arena: var BodyArena[T];
  contacts: var seq[SolverContact[T]];
  soft: SoftCoeffs[T];
  h: T;
  maxPenetrationBias: T;
  useBias: bool;
) =
  for ci in 0 ..< contacts.len:
    solveOneContact(arena, contacts[ci], soft, h, maxPenetrationBias, useBias)

proc applyRestitutionOneContact*[T: SomeFloat](
  arena: var BodyArena[T];
  c: var SolverContact[T];
) {.inline.} =
  let ia = c.bodyA
  let ib = c.bodyB
  let imA = arena.states[ia].invMass
  let imB = arena.states[ib].invMass
  let iIA = arena.sims[ia].invInertiaWorld
  let iIB = arena.sims[ib].invInertiaWorld
  let dynA = arena.sims[ia].kind == btDynamic
  let dynB = arena.sims[ib].kind == btDynamic
  let n = c.normal

  for pi in 0 ..< c.count:
    let restBias = c.points[pi].restitutionBias
    if restBias > T(0) and c.points[pi].totalNormalImpulse > T(0):
      let pAcur = arena.sims[ia].pos + arena.states[ia].deltaPos
      let pBcur = arena.sims[ib].pos + arena.states[ib].deltaPos
      let midCur = (pAcur + c.points[pi].rA + pBcur + c.points[pi].rB) * T(0.5)
      let rA = midCur - pAcur
      let rB = midCur - pBcur
      let vA = arena.states[ia].linVel + cross(arena.states[ia].angVel, rA)
      let vB = arena.states[ib].linVel + cross(arena.states[ib].angVel, rB)
      let vn = dot(vB - vA, n)
      let dLambda = -c.points[pi].normalMass * (vn - restBias)
      if dLambda > T(0):
        c.points[pi].totalNormalImpulse += dLambda
        let pN = n * dLambda
        if dynA:
          arena.states[ia].linVel = arena.states[ia].linVel - pN * imA
          arena.states[ia].angVel = arena.states[ia].angVel - (iIA * cross(rA, pN))
        if dynB:
          arena.states[ib].linVel = arena.states[ib].linVel + pN * imB
          arena.states[ib].angVel = arena.states[ib].angVel + (iIB * cross(rB, pN))
      c.points[pi].restitutionBias = T(0)

proc applyRestitution*[T: SomeFloat](
  arena: var BodyArena[T];
  contacts: var seq[SolverContact[T]];
) =
  for ci in 0 ..< contacts.len:
    applyRestitutionOneContact(arena, contacts[ci])

