## Build Slice 4 Pre-Flight Prototype v2 — Testing the 5 Integration Fixes
## 1. Box2D v3 TGS_Soft: warm-start ONCE at substep 0 (not 4x), OR per-substep impulse;
##    and single-shot restitution AFTER relaxation (or guarded from relaxation undo).
## 2. Midpoint contact anchor rA = mid - posA, rB = mid - posB for exact angular momentum L conservation.
## 3. Dynamic speculative margin: max(cfg.speculativeMargin, length(vRel)*dt) for anti-tunneling.
## 4. Check 10-box stack, 100:1 stack, bounce e^2, isotropic friction, momentum, sleeping, determinism.

import std/[math, algorithm, strformat]
import ../../src/nim_physics

type
  BodyType = enum
    btStatic, btDynamic

  Body[T: SomeFloat] = object
    kind: BodyType
    shape: ConvexShape[T]
    pos: Vec3[T]
    rot: Quat[T]
    linVel: Vec3[T]
    angVel: Vec3[T]
    invMass: T
    invInertiaBody: Vec3[T]
    invInertiaWorld: Mat3[T]
    friction: T
    restitution: T
    linDamping: T
    angDamping: T
    sleeping: bool
    sleepTime: T
    sleepSpheres: array[3, Vec3[T]]
    sleepSpheresInit: bool
    deltaPos: Vec3[T]
    deltaRotVec: Vec3[T]

  PairKey = uint64

  CachedContact[T: SomeFloat] = object
    key: PairKey
    normal: Vec3[T]
    manifold: ContactManifold[T]

  SoftCoeffs[T: SomeFloat] = object
    biasRate: T
    massCoeff: T
    impulseCoeff: T

  SolverPoint[T: SomeFloat] = object
    rA, rB: Vec3[T]
    sep0: T
    normalImpulse: T
    tImpulse1, tImpulse2: T
    normalMass: T
    k11, k12, k22: T
    restitutionBias: T
    featureId: uint64

  SolverContact[T: SomeFloat] = object
    bodyA, bodyB: int32
    normal, t1, t2: Vec3[T]
    friction, restitution: T
    count: int
    points: array[4, SolverPoint[T]]
    cacheIdx: int

  WorldConfig[T: SomeFloat] = object
    gravity: Vec3[T]
    substeps: int
    contactHertz: T
    contactDampingRatio: T
    maxPenetrationBias: T
    restitutionThreshold: T
    speculativeMargin: T
    enableWarmStarting: bool
    enableRelaxation: bool
    enableSleeping: bool
    sleepMaxMovement: T
    sleepTimeThreshold: T

  World[T: SomeFloat] = object
    cfg: WorldConfig[T]
    bodies: seq[Body[T]]
    cache: seq[CachedContact[T]]

func defaultConfig[T: SomeFloat](): WorldConfig[T] =
  WorldConfig[T](
    gravity: vec3(T(0), T(-9.81), T(0)),
    substeps: 4,
    contactHertz: T(30.0),
    contactDampingRatio: T(1.0),
    maxPenetrationBias: T(4.0),
    restitutionThreshold: T(1.0),
    speculativeMargin: T(0.02),
    enableWarmStarting: true,
    enableRelaxation: true,
    enableSleeping: false,
    sleepMaxMovement: T(0.03),
    sleepTimeThreshold: T(0.5),
  )

func makePairKey(a, b: int32): PairKey {.inline.} =
  let lo = min(a, b)
  let hi = max(a, b)
  (uint64(uint32(lo)) shl 32) or uint64(uint32(hi))

func duffOnb[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]] {.inline.} =
  let s = if n.z < T(0): T(-1) else: T(1)
  let a = T(-1) / (s + n.z)
  let b = n.x * n.y * a
  let t1 = vec3(T(1) + s * n.x * n.x * a, s * b, -s * n.x)
  let t2 = vec3(b, s + n.y * n.y * a, -n.y)
  (t1, t2)

func computeSoftCoeffs[T: SomeFloat](hertz, zeta, h: T): SoftCoeffs[T] {.inline.} =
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

func updateWorldInertia[T: SomeFloat](b: var Body[T]) {.inline.} =
  if b.kind == btStatic:
    b.invInertiaWorld = zeroMat3[T]()
    return
  let R = toMat3(b.rot)
  let d = b.invInertiaBody
  b.invInertiaWorld = inertiaWorldInv(diagonalInertia(d.x, d.y, d.z), R)

proc addStaticBox[T: SomeFloat](w: var World[T]; pos, halfExt: Vec3[T];
                                 rot: Quat[T] = identityQuat[T]();
                                 friction: T = T(0.5); restitution: T = T(0.0)): int32 =
  var b = Body[T](
    kind: btStatic,
    shape: boxShape(halfExt),
    pos: pos,
    rot: normalize(rot),
    friction: friction,
    restitution: restitution,
  )
  b.updateWorldInertia()
  result = int32(w.bodies.len)
  w.bodies.add(b)

proc addDynamicBox[T: SomeFloat](w: var World[T]; pos, halfExt: Vec3[T]; mass: T;
                                  rot: Quat[T] = identityQuat[T]();
                                  linVel: Vec3[T] = zeroVec3[T]();
                                  angVel: Vec3[T] = zeroVec3[T]();
                                  friction: T = T(0.5); restitution: T = T(0.0)): int32 =
  let iDiag = boxInertia(mass, halfExt)
  var b = Body[T](
    kind: btDynamic,
    shape: boxShape(halfExt),
    pos: pos,
    rot: normalize(rot),
    linVel: linVel,
    angVel: angVel,
    invMass: T(1) / mass,
    invInertiaBody: vec3(T(1) / iDiag.x, T(1) / iDiag.y, T(1) / iDiag.z),
    friction: friction,
    restitution: restitution,
  )
  b.updateWorldInertia()
  result = int32(w.bodies.len)
  w.bodies.add(b)

proc addDynamicSphere[T: SomeFloat](w: var World[T]; pos: Vec3[T]; radius, mass: T;
                                     linVel: Vec3[T] = zeroVec3[T]();
                                     friction: T = T(0.5); restitution: T = T(0.0)): int32 =
  let iVal = sphereInertia(mass, radius)
  var b = Body[T](
    kind: btDynamic,
    shape: sphereShape(radius),
    pos: pos,
    rot: identityQuat[T](),
    linVel: linVel,
    invMass: T(1) / mass,
    invInertiaBody: vec3(T(1) / iVal, T(1) / iVal, T(1) / iVal),
    friction: friction,
    restitution: restitution,
  )
  b.updateWorldInertia()
  result = int32(w.bodies.len)
  w.bodies.add(b)

proc collideWithSpeculative[T: SomeFloat](
  sA: ConvexShape[T]; xfA: Transform[T];
  sB: ConvexShape[T]; xfB: Transform[T];
  specMargin: T;
): ContactManifold[T] =
  result = collideShapes(sA, xfA, sB, xfB)
  if result.count > 0 or specMargin <= T(0):
    return
  let origin = xfA.translation
  let xfALoc = transform(xfA.rotation, zeroVec3[T]())
  let xfBLoc = transform(xfB.rotation, xfB.translation - origin)
  let suppA: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = supportWorld(sA, xfALoc, d)
  let suppB: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = supportWorld(sB, xfBLoc, d)
  let gjk = gjkClosestPoints(suppA, suppB)
  if not gjk.intersecting and gjk.distance <= specMargin and gjk.distance > T(0):
    let pA = gjk.pointA + origin
    let pB = gjk.pointB + origin
    let diff = pB - pA
    let dLen = length(diff)
    if dLen > eps[T]():
      let n = diff * (T(1) / dLen)
      result.normal = n
      result.count = 1
      result.points[0] = ContactPoint[T](
        worldA: pA,
        worldB: pB,
        localA: transformPoint(inverse(xfA), pA),
        localB: transformPoint(inverse(xfB), pB),
        penetration: -gjk.distance,
        featureId: 0x2000'u64,
      )

proc stepWorld[T: SomeFloat](w: var World[T]; dt: T) =
  let nBodies = w.bodies.len
  let substeps = w.cfg.substeps
  let h = dt / T(substeps)
  let soft = computeSoftCoeffs(w.cfg.contactHertz, w.cfg.contactDampingRatio, h)

  # 1. Broadphase via DynamicBvh
  var bvh = initDynamicBvh[T](max(16, nBodies * 2))
  for i in 0 ..< nBodies:
    let xf = transform(w.bodies[i].rot, w.bodies[i].pos)
    var ab = computeAabb(w.bodies[i].shape, xf)
    let m = w.cfg.speculativeMargin
    ab.min = ab.min - vec3(m, m, m)
    ab.max = ab.max + vec3(m, m, m)
    if w.bodies[i].kind == btDynamic:
      let disp = w.bodies[i].linVel * dt
      ab = merge(ab, Aabb[T](min: ab.min + disp, max: ab.max + disp))
    discard bvh.insert(int32(i), ab)

  var pairs: seq[BodyPair] = @[]
  bvh.queryPairs(pairs)
  pairs.sort(proc(x, y: BodyPair): int =
    if x.a != y.a: cmp(x.a, y.a) else: cmp(x.b, y.b)
  )

  # 2. Narrowphase + sorted-merge contact cache warm-start transfer
  var nextCache: seq[CachedContact[T]] = @[]
  var contacts: seq[SolverContact[T]] = @[]
  var oldIdx = 0

  for p in pairs:
    let ia = p.a
    let ib = p.b
    if w.bodies[ia].kind == btStatic and w.bodies[ib].kind == btStatic:
      continue
    if (w.bodies[ia].kind == btStatic or w.bodies[ia].sleeping) and
       (w.bodies[ib].kind == btStatic or w.bodies[ib].sleeping):
      continue

    let xfA = transform(w.bodies[ia].rot, w.bodies[ia].pos)
    let xfB = transform(w.bodies[ib].rot, w.bodies[ib].pos)
    # Dynamic speculative margin scales with relative frame displacement
    let relDisp = length(w.bodies[ib].linVel - w.bodies[ia].linVel) * dt
    let pairSpec = if w.cfg.speculativeMargin > T(0): max(w.cfg.speculativeMargin, relDisp) else: T(0)
    var m = collideWithSpeculative(w.bodies[ia].shape, xfA, w.bodies[ib].shape, xfB, pairSpec)
    if m.count == 0:
      continue

    if w.bodies[ia].kind == btDynamic and w.bodies[ib].kind == btDynamic:
      if w.bodies[ia].sleeping != w.bodies[ib].sleeping:
        w.bodies[ia].sleeping = false
        w.bodies[ia].sleepTime = T(0)
        w.bodies[ib].sleeping = false
        w.bodies[ib].sleepTime = T(0)

    let key = makePairKey(ia, ib)
    while oldIdx < w.cache.len and w.cache[oldIdx].key < key:
      inc oldIdx

    let (t1, t2) = duffOnb(m.normal)

    if w.cfg.enableWarmStarting and oldIdx < w.cache.len and w.cache[oldIdx].key == key:
      let prev = w.cache[oldIdx]
      let (t1Old, t2Old) = duffOnb(prev.normal)
      for i in 0 ..< m.count:
        for j in 0 ..< prev.manifold.count:
          if m.points[i].featureId == prev.manifold.points[j].featureId:
            m.points[i].normalImpulse = prev.manifold.points[j].normalImpulse
            let jWorld = t1Old * prev.manifold.points[j].tangentImpulse1 +
                         t2Old * prev.manifold.points[j].tangentImpulse2
            m.points[i].tangentImpulse1 = dot(jWorld, t1)
            m.points[i].tangentImpulse2 = dot(jWorld, t2)
            break

    let cIdx = nextCache.len
    nextCache.add(CachedContact[T](key: key, normal: m.normal, manifold: m))

    let bA = w.bodies[ia]
    let bB = w.bodies[ib]
    var sc = SolverContact[T](
      bodyA: ia,
      bodyB: ib,
      normal: m.normal,
      t1: t1,
      t2: t2,
      friction: sqrt(bA.friction * bB.friction),
      restitution: max(bA.restitution, bB.restitution),
      count: m.count,
      cacheIdx: cIdx,
    )
    let imA = bA.invMass
    let imB = bB.invMass
    let iIA = bA.invInertiaWorld
    let iIB = bB.invInertiaWorld

    for i in 0 ..< m.count:
      let pt = m.points[i]
      # Midpoint anchor: ensures (posB + rB) == (posA + rA) so impulse pairs exert zero net torque!
      let mid = (pt.worldA + pt.worldB) * T(0.5)
      let rA = mid - bA.pos
      let rB = mid - bB.pos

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

      let vA = bA.linVel + cross(bA.angVel, rA)
      let vB = bB.linVel + cross(bB.angVel, rB)
      let vn0 = dot(vB - vA, m.normal)
      let restBias = if vn0 < -w.cfg.restitutionThreshold and sc.restitution > T(0):
                       -sc.restitution * vn0
                     else:
                       T(0)
      sc.points[i] = SolverPoint[T](
        rA: rA,
        rB: rB,
        sep0: -pt.penetration,
        normalImpulse: pt.normalImpulse,
        tImpulse1: pt.tangentImpulse1,
        tImpulse2: pt.tangentImpulse2,
        normalMass: normalMass,
        k11: k11,
        k12: k12,
        k22: k22,
        restitutionBias: restBias,
        featureId: pt.featureId,
      )
    contacts.add(sc)

  for i in 0 ..< nBodies:
    w.bodies[i].deltaPos = zeroVec3[T]()
    w.bodies[i].deltaRotVec = zeroVec3[T]()



  # 3. TGS_Soft Substep Loop
  for s in 0 ..< substeps:
    # 3a. Integrate external forces & velocities
    for i in 0 ..< nBodies:
      if w.bodies[i].kind != btDynamic or w.bodies[i].sleeping:
        continue
      w.bodies[i].linVel = w.bodies[i].linVel + w.cfg.gravity * h
      if w.bodies[i].linDamping > T(0):
        w.bodies[i].linVel = w.bodies[i].linVel * (T(1) / (T(1) + h * w.bodies[i].linDamping))
      if w.bodies[i].angDamping > T(0):
        w.bodies[i].angVel = w.bodies[i].angVel * (T(1) / (T(1) + h * w.bodies[i].angDamping))

    # 3a-bis. Per-substep warm start (Box2D v3 Soft Step: each substep has its own per-substep impulse)
    if w.cfg.enableWarmStarting:
      for ci in 0 ..< contacts.len:
        let ia = contacts[ci].bodyA
        let ib = contacts[ci].bodyB
        let imA = w.bodies[ia].invMass
        let imB = w.bodies[ib].invMass
        let iIA = w.bodies[ia].invInertiaWorld
        let iIB = w.bodies[ib].invInertiaWorld
        let n = contacts[ci].normal
        let t1 = contacts[ci].t1
        let t2 = contacts[ci].t2
        for pi in 0 ..< contacts[ci].count:
          if contacts[ci].points[pi].sep0 > T(0): continue
          let rA = contacts[ci].points[pi].rA
          let rB = contacts[ci].points[pi].rB
          let p = n * contacts[ci].points[pi].normalImpulse +
                  t1 * contacts[ci].points[pi].tImpulse1 +
                  t2 * contacts[ci].points[pi].tImpulse2
          if w.bodies[ia].kind == btDynamic:
            w.bodies[ia].linVel = w.bodies[ia].linVel - p * imA
            w.bodies[ia].angVel = w.bodies[ia].angVel - (iIA * cross(rA, p))
          if w.bodies[ib].kind == btDynamic:
            w.bodies[ib].linVel = w.bodies[ib].linVel + p * imB
            w.bodies[ib].angVel = w.bodies[ib].angVel + (iIB * cross(rB, p))

    # 3b. Solve contact constraints
    template solveContacts(useBias: bool) =
      for ci in 0 ..< contacts.len:
        let ia = contacts[ci].bodyA
        let ib = contacts[ci].bodyB
        let imA = w.bodies[ia].invMass
        let imB = w.bodies[ib].invMass
        let iIA = w.bodies[ia].invInertiaWorld
        let iIB = w.bodies[ib].invInertiaWorld
        let n = contacts[ci].normal
        let t1 = contacts[ci].t1
        let t2 = contacts[ci].t2
        let mu = contacts[ci].friction

        for pi in 0 ..< contacts[ci].count:
          let rA = contacts[ci].points[pi].rA
          let rB = contacts[ci].points[pi].rB

          # Normal constraint
          let vA = w.bodies[ia].linVel + cross(w.bodies[ia].angVel, rA)
          let vB = w.bodies[ib].linVel + cross(w.bodies[ib].angVel, rB)
          let vn = dot(vB - vA, n)

          var bias = T(0)
          var mCoeff = T(1)
          var iCoeff = T(0)

          if useBias:
            let dA = w.bodies[ia].deltaPos + cross(w.bodies[ia].deltaRotVec, rA)
            let dB = w.bodies[ib].deltaPos + cross(w.bodies[ib].deltaRotVec, rB)
            let sep = contacts[ci].points[pi].sep0 + dot(dB - dA, n)
            if sep > T(0):
              bias = sep / h
              mCoeff = T(1)
              iCoeff = T(0)
            else:
              bias = max(soft.biasRate * sep, -w.cfg.maxPenetrationBias)
              mCoeff = soft.massCoeff
              iCoeff = soft.impulseCoeff

          let dLambdaN = -contacts[ci].points[pi].normalMass * mCoeff * (vn + bias) -
                         iCoeff * contacts[ci].points[pi].normalImpulse
          let oldN = contacts[ci].points[pi].normalImpulse
          let newN = max(oldN + dLambdaN, T(0))
          let deltaN = newN - oldN
          contacts[ci].points[pi].normalImpulse = newN

          let pN = n * deltaN
          if w.bodies[ia].kind == btDynamic:
            w.bodies[ia].linVel = w.bodies[ia].linVel - pN * imA
            w.bodies[ia].angVel = w.bodies[ia].angVel - (iIA * cross(rA, pN))
          if w.bodies[ib].kind == btDynamic:
            w.bodies[ib].linVel = w.bodies[ib].linVel + pN * imB
            w.bodies[ib].angVel = w.bodies[ib].angVel + (iIB * cross(rB, pN))

          # Isotropic 2D Coulomb disk friction (exact 2x2 block solve)
          let vA2 = w.bodies[ia].linVel + cross(w.bodies[ia].angVel, rA)
          let vB2 = w.bodies[ib].linVel + cross(w.bodies[ib].angVel, rB)
          let vRel2 = vB2 - vA2
          let vt1 = dot(vRel2, t1)
          let vt2 = dot(vRel2, t2)

          let k11 = contacts[ci].points[pi].k11
          let k12 = contacts[ci].points[pi].k12
          let k22 = contacts[ci].points[pi].k22
          let det = k11 * k22 - k12 * k12
          var dJ1 = T(0)
          var dJ2 = T(0)
          if det > eps[T]() * eps[T]():
            let invDet = T(1) / det
            dJ1 = -(k22 * vt1 - k12 * vt2) * invDet
            dJ2 = -(-k12 * vt1 + k11 * vt2) * invDet

          let oldJ1 = contacts[ci].points[pi].tImpulse1
          let oldJ2 = contacts[ci].points[pi].tImpulse2
          var newJ1 = oldJ1 + dJ1
          var newJ2 = oldJ2 + dJ2

          let maxFriction = mu * contacts[ci].points[pi].normalImpulse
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
          contacts[ci].points[pi].tImpulse1 = newJ1
          contacts[ci].points[pi].tImpulse2 = newJ2

          let pT = t1 * deltaJ1 + t2 * deltaJ2
          if w.bodies[ia].kind == btDynamic:
            w.bodies[ia].linVel = w.bodies[ia].linVel - pT * imA
            w.bodies[ia].angVel = w.bodies[ia].angVel - (iIA * cross(rA, pT))
          if w.bodies[ib].kind == btDynamic:
            w.bodies[ib].linVel = w.bodies[ib].linVel + pT * imB
            w.bodies[ib].angVel = w.bodies[ib].angVel + (iIB * cross(rB, pT))

    for iter in 0 ..< 2:
      solveContacts(true)

    # 3c. Integrate positions into deltaPos / deltaRotVec
    for i in 0 ..< nBodies:
      if w.bodies[i].kind != btDynamic or w.bodies[i].sleeping:
        continue
      w.bodies[i].deltaPos = w.bodies[i].deltaPos + w.bodies[i].linVel * h
      w.bodies[i].deltaRotVec = w.bodies[i].deltaRotVec + w.bodies[i].angVel * h

    # 3d. Relaxation pass (velocity-only, no bias)
    if w.cfg.enableRelaxation:
      solveContacts(false)

  # 3e. Apply single-shot restitution ONCE AFTER all substeps (Box2D v3 b2ApplyRestitution)
  for ci in 0 ..< contacts.len:
    let ia = contacts[ci].bodyA
    let ib = contacts[ci].bodyB
    let imA = w.bodies[ia].invMass
    let imB = w.bodies[ib].invMass
    let iIA = w.bodies[ia].invInertiaWorld
    let iIB = w.bodies[ib].invInertiaWorld
    let n = contacts[ci].normal
    for pi in 0 ..< contacts[ci].count:
      let restBias = contacts[ci].points[pi].restitutionBias
      if restBias > T(0) and contacts[ci].points[pi].normalImpulse > T(0):
        let pAcur = w.bodies[ia].pos + w.bodies[ia].deltaPos
        let pBcur = w.bodies[ib].pos + w.bodies[ib].deltaPos
        let midCur = (pAcur + contacts[ci].points[pi].rA + pBcur + contacts[ci].points[pi].rB) * T(0.5)
        let rA = midCur - pAcur
        let rB = midCur - pBcur
        let vA = w.bodies[ia].linVel + cross(w.bodies[ia].angVel, rA)
        let vB = w.bodies[ib].linVel + cross(w.bodies[ib].angVel, rB)
        let vn = dot(vB - vA, n)
        let dLambda = -contacts[ci].points[pi].normalMass * (vn - restBias)
        if dLambda > T(0):
          let pN = n * dLambda
          if w.bodies[ia].kind == btDynamic:
            w.bodies[ia].linVel = w.bodies[ia].linVel - pN * imA
            w.bodies[ia].angVel = w.bodies[ia].angVel - (iIA * cross(rA, pN))
          if w.bodies[ib].kind == btDynamic:
            w.bodies[ib].linVel = w.bodies[ib].linVel + pN * imB
            w.bodies[ib].angVel = w.bodies[ib].angVel + (iIB * cross(rB, pN))
        contacts[ci].points[pi].restitutionBias = T(0)

  # 4. Commit deltaPos / deltaRot
  for i in 0 ..< nBodies:
    if w.bodies[i].kind != btDynamic or w.bodies[i].sleeping:
      continue
    w.bodies[i].pos = w.bodies[i].pos + w.bodies[i].deltaPos
    let dTheta = w.bodies[i].deltaRotVec
    if lengthSq(dTheta) > T(0):
      let dq = quatFromRotationVector(dTheta)
      w.bodies[i].rot = normalize(dq * w.bodies[i].rot)
    w.bodies[i].updateWorldInertia()

  # 5. Store final impulses back into nextCache
  for ci in 0 ..< contacts.len:
    let cIdx = contacts[ci].cacheIdx
    for pi in 0 ..< contacts[ci].count:
      nextCache[cIdx].manifold.points[pi].normalImpulse = contacts[ci].points[pi].normalImpulse
      nextCache[cIdx].manifold.points[pi].tangentImpulse1 = contacts[ci].points[pi].tImpulse1
      nextCache[cIdx].manifold.points[pi].tangentImpulse2 = contacts[ci].points[pi].tImpulse2
  w.cache = nextCache

  # 6. Sleeping
  if w.cfg.enableSleeping:
    let maxMoveSq = w.cfg.sleepMaxMovement * w.cfg.sleepMaxMovement
    var allCanSleep = true
    for i in 0 ..< nBodies:
      if w.bodies[i].kind != btDynamic: continue
      if w.bodies[i].sleeping: continue
      let xf = transform(w.bodies[i].rot, w.bodies[i].pos)
      let p0 = transformPoint(xf, vec3(T(0.5), T(0), T(0)))
      let p1 = transformPoint(xf, vec3(T(0), T(0.5), T(0)))
      let p2 = transformPoint(xf, vec3(T(0), T(0), T(0.5)))
      if not w.bodies[i].sleepSpheresInit:
        w.bodies[i].sleepSpheres = [p0, p1, p2]
        w.bodies[i].sleepSpheresInit = true
        w.bodies[i].sleepTime = T(0)
        allCanSleep = false
      else:
        let d0 = lengthSq(p0 - w.bodies[i].sleepSpheres[0])
        let d1 = lengthSq(p1 - w.bodies[i].sleepSpheres[1])
        let d2 = lengthSq(p2 - w.bodies[i].sleepSpheres[2])
        if max(d0, max(d1, d2)) > maxMoveSq:
          w.bodies[i].sleepSpheres = [p0, p1, p2]
          w.bodies[i].sleepTime = T(0)
          allCanSleep = false
        else:
          w.bodies[i].sleepTime += dt
          if w.bodies[i].sleepTime < w.cfg.sleepTimeThreshold:
            allCanSleep = false
    if allCanSleep:
      for i in 0 ..< nBodies:
        if w.bodies[i].kind == btDynamic:
          w.bodies[i].sleeping = true
          w.bodies[i].linVel = zeroVec3[T]()
          w.bodies[i].angVel = zeroVec3[T]()

proc hashWorld[T: SomeFloat](w: World[T]): uint64 =
  var h = initStateHasher()
  for b in w.bodies:
    h.update(b.pos)
    h.update(b.rot)
    h.update(b.linVel)
    h.update(b.angVel)
  h.finish()

proc runSuite[T: SomeFloat](label: string) =
  echo "============================================================"
  echo "  Build Slice 4 Pre-Flight Suite v2: ", label
  echo "============================================================"
  let dt = T(1.0 / 60.0)

  # S-1: 10-box 3D resting stack (5 s = 300 steps)
  block:
    var w = World[T](cfg: defaultConfig[T]())
    discard w.addStaticBox(vec3(T(0), T(-0.5), T(0)), vec3(T(20), T(0.5), T(20)))
    var ids: seq[int32] = @[]
    for i in 0 ..< 10:
      ids.add w.addDynamicBox(vec3(T(0), T(0.5) + T(i) * T(1.0), T(0)), vec3(T(0.5), T(0.5), T(0.5)), T(1.0))
    for step in 0 ..< 300:
      w.stepWorld(dt)
    var maxPen = T(0)
    var totalKe = T(0)
    for i in 0 ..< 10:
      let expectedY = T(0.5) + T(i) * T(1.0)
      let err = abs(w.bodies[ids[i]].pos.y - expectedY)
      if err > maxPen: maxPen = err
      totalKe += T(0.5) * lengthSq(w.bodies[ids[i]].linVel)
    let topDriftXZ = hypot(w.bodies[ids[9]].pos.x, w.bodies[ids[9]].pos.z)
    echo fmt"S-1 (10-box stack, 5s): maxYErr={maxPen:.6e} m, topDriftXZ={topDriftXZ:.6e} m, finalKE={totalKe:.6e} J, hash=0x{hashWorld(w):016x}"

  # S-2: 100:1 heavy-on-light 3D box stack (3 s = 180 steps)
  block:
    var w = World[T](cfg: defaultConfig[T]())
    w.cfg.contactHertz = T(60.0)
    discard w.addStaticBox(vec3(T(0), T(-0.5), T(0)), vec3(T(20), T(0.5), T(20)))
    let light = w.addDynamicBox(vec3(T(0), T(0.5), T(0)), vec3(T(0.5), T(0.5), T(0.5)), T(1.0))
    let heavy = w.addDynamicBox(vec3(T(0), T(1.5), T(0)), vec3(T(0.5), T(0.5), T(0.5)), T(100.0))
    for step in 0 ..< 180:
      w.stepWorld(dt)
    let lightYErr = abs(w.bodies[light].pos.y - T(0.5))
    let heavyYErr = abs(w.bodies[heavy].pos.y - T(1.5))
    echo fmt"S-2 (100:1 stack, 3s): lightYErr={lightYErr:.6e} m, heavyYErr={heavyYErr:.6e} m"

  # S-3: Restitution e^2 bounce height (h0 = 5.0 m)
  block:
    for eVal in [0.0, 0.5, 0.8, 1.0]:
      var w = World[T](cfg: defaultConfig[T]())
      w.cfg.restitutionThreshold = T(0.0)
      w.cfg.speculativeMargin = T(0.0)
      discard w.addStaticBox(vec3(T(0), T(-0.5), T(0)), vec3(T(20), T(0.5), T(20)), restitution = T(0))
      let r = T(0.5)
      let h0 = T(5.0)
      let ball = w.addDynamicSphere(vec3(T(0), h0 + r, T(0)), r, T(1.0), restitution = T(eVal))
      var bounced = false
      var peakY = T(0)
      for step in 0 ..< 240:
        let prevVy = w.bodies[ball].linVel.y
        w.stepWorld(dt)
        if not bounced and prevVy < T(0) and w.bodies[ball].linVel.y > T(0):
          bounced = true
        if bounced and (w.bodies[ball].pos.y - r) > peakY:
          peakY = w.bodies[ball].pos.y - r
      let target = T(eVal * eVal) * h0
      echo fmt"S-3 (bounce e={eVal:.1f}): peakH={peakY:.4f} m (target={target:.4f} m, err={abs(peakY - target):.4e} m)"

  # S-4: Isotropic 2D Coulomb disk friction (0 deg, 22.5 deg, 45 deg diagonal slide)
  block:
    var dists: array[3, T]
    var angleErrs: array[3, T]
    let angles = [0.0, 22.5, 45.0]
    for ai, deg in angles:
      var w = World[T](cfg: defaultConfig[T]())
      discard w.addStaticBox(vec3(T(0), T(-0.5), T(0)), vec3(T(100), T(0.5), T(100)), friction = T(0.5))
      let rad = deg * PI / 180.0
      let dir = vec3(T(cos(rad)), T(0), T(sin(rad)))
      let v0 = T(5.0)
      let b = w.addDynamicBox(vec3(T(0), T(0.5), T(0)), vec3(T(0.5), T(0.5), T(0.5)), T(1.0),
                              linVel = dir * v0, friction = T(0.5))
      for step in 0 ..< 180:
        w.stepWorld(dt)
      let disp = vec3(w.bodies[b].pos.x, T(0), w.bodies[b].pos.z)
      dists[ai] = length(disp)
      let actualAng = arctan2(float64(disp.z), float64(disp.x)) * 180.0 / PI
      angleErrs[ai] = T(abs(actualAng - deg))
    let expectedDist = 25.0 / (2.0 * 0.5 * 9.81)
    let anisoPct = abs(dists[2] - dists[0]) / dists[0] * T(100)
    echo fmt"S-4a (box 4-pt friction, target={expectedDist:.4f} m): d0={dists[0]:.4f}, d22.5={dists[1]:.4f}, d45={dists[2]:.4f}, aniso={anisoPct:.4f}%, maxAngErr={max(angleErrs[0], max(angleErrs[1], angleErrs[2])):.4f} deg"
    # S-4b: non-rotating sphere (infinite rotational inertia) to isolate pure 2D Coulomb disk isotropy
    var sDists: array[3, T]
    var sAngErrs: array[3, T]
    for ai, deg in angles:
      var ws = World[T](cfg: defaultConfig[T]())
      discard ws.addStaticBox(vec3(T(0), T(-0.5), T(0)), vec3(T(100), T(0.5), T(100)), friction = T(0.5))
      let rad = deg * PI / 180.0
      let dir = vec3(T(cos(rad)), T(0), T(sin(rad)))
      let sp = ws.addDynamicSphere(vec3(T(0), T(0.5), T(0)), T(0.5), T(1.0), linVel = dir * T(5.0), friction = T(0.5))
      ws.bodies[sp].invInertiaBody = zeroVec3[T]()
      ws.bodies[sp].invInertiaWorld = zeroMat3[T]()
      for step in 0 ..< 180:
        ws.stepWorld(dt)
      let disp = vec3(ws.bodies[sp].pos.x, T(0), ws.bodies[sp].pos.z)
      sDists[ai] = length(disp)
      let actualAng = arctan2(float64(disp.z), float64(disp.x)) * 180.0 / PI
      sAngErrs[ai] = T(abs(actualAng - deg))
    let sAniso = abs(sDists[2] - sDists[0]) / sDists[0] * T(100)
    echo fmt"S-4b (pure 2D Coulomb disk, target={expectedDist:.4f} m): d0={sDists[0]:.4f}, d22.5={sDists[1]:.4f}, d45={sDists[2]:.4f}, aniso={sAniso:.6f}%, maxAngErr={max(sAngErrs[0], max(sAngErrs[1], sAngErrs[2])):.6f} deg"

  # S-5: Free-space 3D off-center collision momentum conservation (P & L)
  block:
    var w = World[T](cfg: defaultConfig[T]())
    w.cfg.gravity = zeroVec3[T]()
    w.cfg.restitutionThreshold = T(0)
    let a = w.addDynamicBox(vec3(T(-1.2), T(0), T(0)), vec3(T(0.5), T(0.5), T(0.5)), T(2.0),
                            linVel = vec3(T(3.0), T(0), T(0)), restitution = T(0.8))
    let b = w.addDynamicBox(vec3(T(1.2), T(0.35), T(0.2)), vec3(T(0.5), T(0.5), T(0.5)), T(3.0),
                            linVel = vec3(T(-2.0), T(0), T(0)), restitution = T(0.8))
    func totalMomentum(w: World[T]): tuple[P, L: Vec3[T]] =
      var P = zeroVec3[T]()
      var L = zeroVec3[T]()
      for body in w.bodies:
        if body.kind != btDynamic: continue
        let m = T(1) / body.invMass
        let p = body.linVel * m
        P = P + p
        let R = toMat3(body.rot)
        let iBody = vec3(T(1) / body.invInertiaBody.x, T(1) / body.invInertiaBody.y, T(1) / body.invInertiaBody.z)
        let iWorld = inertiaWorld(diagonalInertia(iBody.x, iBody.y, iBody.z), R)
        L = L + cross(body.pos, p) + (iWorld * body.angVel)
      (P, L)
    let initM = totalMomentum(w)
    for step in 0 ..< 60:
      w.stepWorld(dt)
    let finM = totalMomentum(w)
    echo fmt"S-5 (free-space 3D collision): |dP|={length(finM.P - initM.P):.6e}, |dL|={length(finM.L - initM.L):.6e}"

  # S-6: Sleeping & waking (5-box stack)
  block:
    var w = World[T](cfg: defaultConfig[T]())
    w.cfg.enableSleeping = true
    discard w.addStaticBox(vec3(T(0), T(-0.5), T(0)), vec3(T(20), T(0.5), T(20)))
    var ids: seq[int32] = @[]
    for i in 0 ..< 5:
      ids.add w.addDynamicBox(vec3(T(0), T(0.5) + T(i) * T(1.0), T(0)), vec3(T(0.5), T(0.5), T(0.5)), T(1.0))
    var sleepStep = -1
    for step in 1 .. 240:
      w.stepWorld(dt)
      var allAsleep = true
      for id in ids:
        if not w.bodies[id].sleeping: allAsleep = false
      if allAsleep:
        sleepStep = step
        break
    echo fmt"S-6 (5-box sleep): slept at step={sleepStep} ({float(sleepStep)/60.0:.2f} s)"

  # S-7: Speculative contact anti-tunneling (fast sphere vs thin wall)
  block:
    var w = World[T](cfg: defaultConfig[T]())
    w.cfg.gravity = zeroVec3[T]()
    w.cfg.speculativeMargin = T(0.05)
    discard w.addStaticBox(vec3(T(1.0), T(0), T(0)), vec3(T(0.05), T(5.0), T(5.0)), restitution = T(0.0))
    let bullet = w.addDynamicSphere(vec3(T(0.0), T(0), T(0)), T(0.25), T(1.0), linVel = vec3(T(60.0), T(0), T(0)))
    for step in 0 ..< 10:
      w.stepWorld(dt)
    let finalX = w.bodies[bullet].pos.x
    echo fmt"S-7 (speculative anti-tunneling, wall x=0.95): bullet finalX={finalX:.4f} (tunneled={finalX > T(1.0)})"

when isMainModule:
  runSuite[float32]("float32")
  runSuite[float64]("float64")
