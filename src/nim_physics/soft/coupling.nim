## Layer 5: Analytic Soft-Vertex Narrowphase & Two-Way Rigid-Soft Coupling
## against Layer 3 `PhysicsWorld[T]` parameterized over `T: SomeFloat`.
##
## Features:
## - Analytic narrowphase for `skSphere`, `skBox`, `skCapsule` + Layer 2 GJK/EPA fallback for `skConvexHull`
## - Exact generalized-inverse-mass two-way impulse (`applyTwoWayVertexImpulse`) preserving linear & angular momentum
## - Interleaved elasticity + rigid contact projection + Mueller (2020) §3.5 positional Coulomb friction
## - Deterministic BVH broadphase + canonical body index sorting + rigid body wake on impulse

import std/[math, algorithm]
import ../math/[vec3, mat3, quat, transform]
import ../collision/[shapes, broadphase, gjk_epa]
import ../dynamics/[arena, world]
import ./soft_body
import ./xpbd

type
  SoftVertexContact*[T: SomeFloat] = object
    hit*: bool
    normal*: Vec3[T]   ## Unit outward normal pushing vertex OUT of rigid shape
    penetration*: T    ## Positive overlap depth
    point*: Vec3[T]    ## Closest point on rigid surface in world space

proc testVertexVsShape*[T: SomeFloat](
  vertexWorld: Vec3[T];
  vertexRadius: T;
  shape: ConvexShape[T];
  xf: Transform[T];
): SoftVertexContact[T] =
  ## Tests a soft-body vertex sphere `(vertexWorld, vertexRadius)` against a rigid `ConvexShape[T]`.
  let localP = rotate(inverse(xf.rotation), vertexWorld - xf.translation)
  case shape.kind
  of skSphere:
    let distSq = lengthSq(localP)
    let rSum = shape.radius + vertexRadius
    if distSq >= rSum * rSum:
      return SoftVertexContact[T](hit: false)
    let dist = sqrt(distSq)
    let localN = if dist > T(1e-12): localP * (T(1) / dist) else: vec3(T(0), T(1), T(0))
    let worldN = rotate(xf.rotation, localN)
    let worldPt = transformPoint(xf, localN * shape.radius)
    return SoftVertexContact[T](
      hit: true,
      normal: worldN,
      penetration: rSum - dist,
      point: worldPt,
    )

  of skBox:
    let he = shape.halfExtents
    let clamped = vec3(
      clamp(localP.x, -he.x, he.x),
      clamp(localP.y, -he.y, he.y),
      clamp(localP.z, -he.z, he.z),
    )
    let diff = localP - clamped
    let distSq = lengthSq(diff)
    if distSq > T(1e-24):
      if distSq >= vertexRadius * vertexRadius:
        return SoftVertexContact[T](hit: false)
      let dist = sqrt(distSq)
      let localN = diff * (T(1) / dist)
      let worldN = rotate(xf.rotation, localN)
      let worldPt = transformPoint(xf, clamped)
      return SoftVertexContact[T](
        hit: true,
        normal: worldN,
        penetration: vertexRadius - dist,
        point: worldPt,
      )
    else:
      # Vertex center is inside the box: push out along nearest face
      let dx = he.x - abs(localP.x)
      let dy = he.y - abs(localP.y)
      let dz = he.z - abs(localP.z)
      var localN = zeroVec3[T]()
      var localSurf = localP
      var pen = T(0)
      if dx <= dy and dx <= dz:
        let s = if localP.x >= T(0): T(1) else: T(-1)
        localN = vec3(s, T(0), T(0))
        localSurf.x = s * he.x
        pen = dx + vertexRadius
      elif dy <= dz:
        let s = if localP.y >= T(0): T(1) else: T(-1)
        localN = vec3(T(0), s, T(0))
        localSurf.y = s * he.y
        pen = dy + vertexRadius
      else:
        let s = if localP.z >= T(0): T(1) else: T(-1)
        localN = vec3(T(0), T(0), s)
        localSurf.z = s * he.z
        pen = dz + vertexRadius
      return SoftVertexContact[T](
        hit: true,
        normal: rotate(xf.rotation, localN),
        penetration: pen,
        point: transformPoint(xf, localSurf),
      )

  of skCapsule:
    let segY = clamp(localP.y, -shape.halfHeight, shape.halfHeight)
    let closestAxis = vec3(T(0), segY, T(0))
    let diff = localP - closestAxis
    let distSq = lengthSq(diff)
    let rSum = shape.capsuleRadius + vertexRadius
    if distSq >= rSum * rSum:
      return SoftVertexContact[T](hit: false)
    let dist = sqrt(distSq)
    let localN = if dist > T(1e-12): diff * (T(1) / dist) else: vec3(T(1), T(0), T(0))
    let worldN = rotate(xf.rotation, localN)
    let worldPt = transformPoint(xf, closestAxis + localN * shape.capsuleRadius)
    return SoftVertexContact[T](
      hit: true,
      normal: worldN,
      penetration: rSum - dist,
      point: worldPt,
    )

  of skConvexHull:
    let vertShape = sphereShape(max(vertexRadius, T(1e-6)))
    let vertXf = transform(identityQuat[T](), vertexWorld)
    let res = gjkEpaConvexMargin(shape, xf, vertShape, vertXf)
    if not res.hit or res.depth <= T(0):
      return SoftVertexContact[T](hit: false)
    # gjkEpaConvexMargin normal points from A (shape) to B (vertex)
    return SoftVertexContact[T](
      hit: true,
      normal: res.normal,
      penetration: res.depth,
      point: res.pointA,
    )

proc applyTwoWayVertexImpulse*[T: SomeFloat](
  vPosWorld: Vec3[T];
  vVel: var Vec3[T];
  vInvMass: T;
  rPos: Vec3[T];
  rLinVel: var Vec3[T];
  rAngVel: var Vec3[T];
  rInvMass: T;
  rInvInertiaWorld: Mat3[T];
  normal: Vec3[T];
  restitution: T;
  friction: T;
): bool =
  ## Applies a single exact generalized-inverse-mass normal + Coulomb friction impulse
  ## between a soft vertex and a rigid body.
  ## Normal points from rigid body OUT toward soft vertex.
  ## Conserves total linear momentum `P` and angular momentum `L` to machine precision.
  if vInvMass <= T(0) and rInvMass <= T(0):
    return false
  let r = vPosWorld - rPos
  let vRigidAtP = rLinVel + cross(rAngVel, r)
  let vRel = vVel - vRigidAtP
  let vn = dot(vRel, normal)
  if vn >= T(0):
    return false

  let rn = cross(r, normal)
  let kN = vInvMass + rInvMass + dot(rn, rInvInertiaWorld * rn)
  if kN <= T(1e-24):
    return false

  let jN = -(T(1) + max(T(0), restitution)) * vn / kN
  let impN = normal * jN

  vVel = vVel + impN * vInvMass
  if rInvMass > T(0):
    rLinVel = rLinVel - impN * rInvMass
    rAngVel = rAngVel - rInvInertiaWorld * cross(r, impN)

  # Tangential Coulomb friction impulse
  if friction > T(0):
    let vRigidAtP2 = rLinVel + cross(rAngVel, r)
    let vRel2 = vVel - vRigidAtP2
    let vT = vRel2 - normal * dot(vRel2, normal)
    let vTLen = length(vT)
    if vTLen > T(1e-12):
      let tHat = vT * (T(1) / vTLen)
      let rt = cross(r, tHat)
      let kT = vInvMass + rInvMass + dot(rt, rInvInertiaWorld * rt)
      if kT > T(1e-24):
        let jT = clamp(-vTLen / kT, -friction * jN, friction * jN)
        let impT = tHat * jT
        vVel = vVel + impT * vInvMass
        if rInvMass > T(0):
          rLinVel = rLinVel - impT * rInvMass
          rAngVel = rAngVel - rInvInertiaWorld * cross(r, impT)

  true

type
  RigidSnap[T: SomeFloat] = object
    denseIdx: int
    isDynamic: bool
    pos: Vec3[T]
    rot: Quat[T]
    linVel: Vec3[T]
    angVel: Vec3[T]
    invMass: T
    invInertiaWorld: Mat3[T]
    shape: ConvexShape[T]
    friction: T
    restitution: T
    dLinVel: Vec3[T]
    dAngVel: Vec3[T]

func defaultEarthGravity[T: SomeFloat](): Vec3[T] {.inline.} = vec3(T(0), T(-9.81), T(0))

proc stepSoftWithWorld*[T: SomeFloat](
  sb: var SoftBody[T];
  w: var PhysicsWorld[T];
  dt: T;
  gravity: Vec3[T] = defaultEarthGravity[T]();
  cfg: SoftSolverConfig[T] = defaultSoftSolverConfig[T]();
  restitution: T = T(0.1);
) =
  ## Advances `sb` by `dt` with two-way rigid-soft coupling against `PhysicsWorld[T]`.
  ## Uses `w.bvh.queryAabb` for broadphase, sorts candidate rigid body indices canonically,
  ## applies interleaved SNH/cloth + rigid projection + Mueller 2020 positional friction,
  ## exchanges two-way velocity impulses with dynamic rigid bodies, and wakes touched bodies.
  let n = sb.localPos.len
  if n == 0 or dt <= T(0):
    return

  # Broadphase query against PhysicsWorld BVH with generous sweep padding
  var maxSpeedSq = T(0)
  for v in sb.vel:
    let s2 = lengthSq(v)
    if s2 > maxSpeedSq:
      maxSpeedSq = s2
  let pad = sqrt(maxSpeedSq) * dt + length(gravity) * dt * dt + T(0.25)
  let sbAabb = computeWorldAabb(sb, pad)
  var candIds: seq[int32] = @[]
  w.bvh.queryAabb(sbAabb, candIds)
  candIds.sort()

  var rigids = newSeqOfCap[RigidSnap[T]](candIds.len)
  for id in candIds:
    let dIdx = int(id)
    if dIdx < 0 or dIdx >= w.arena.len:
      continue
    let sim = w.arena.sims[dIdx]
    let st = w.arena.states[dIdx]
    rigids.add RigidSnap[T](
      denseIdx: dIdx,
      isDynamic: sim.kind == btDynamic and sim.invMass > T(0),
      pos: sim.pos,
      rot: sim.rot,
      linVel: st.linVel,
      angVel: st.angVel,
      invMass: if sim.kind == btDynamic: sim.invMass else: T(0),
      invInertiaWorld: if sim.kind == btDynamic: sim.invInertiaWorld else: zeroMat3[T](),
      shape: sim.shape,
      friction: sim.friction,
      restitution: sim.restitution,
      dLinVel: zeroVec3[T](),
      dAngVel: zeroVec3[T](),
    )

  let substeps = max(1, cfg.substeps)
  let passes = max(1, cfg.contactPasses)
  let h = dt / T(substeps)
  let invH = T(1) / h

  var penAccum = newSeq[T](n)
  var penNormal = newSeq[Vec3[T]](n)
  var penMu = newSeq[T](n)
  var touchedRigid = newSeq[int32](n)

  for _ in 0 ..< substeps:
    # 1. Predict soft vertices
    for i in 0 ..< n:
      sb.prevLocalPos[i] = sb.localPos[i]
      if sb.invMass[i] > T(0):
        let acc = gravity + sb.extAccel[i]
        sb.vel[i] = sb.vel[i] + acc * h
        sb.localPos[i] = sb.localPos[i] + sb.vel[i] * h
      penAccum[i] = T(0)
      penNormal[i] = zeroVec3[T]()
      penMu[i] = T(0)
      touchedRigid[i] = -1'i32

    # 2. Interleaved elasticity + rigid contact projection
    for _ in 0 ..< passes:
      solveConstraintsOnce(sb, h, cfg.useDihedralBend)
      for ri in 0 ..< rigids.len:
        let xf = transform(rigids[ri].rot, rigids[ri].pos)
        let mu = min(cfg.friction, rigids[ri].friction)
        for i in 0 ..< n:
          if sb.invMass[i] <= T(0):
            continue
          let pw = sb.origin + sb.localPos[i]
          let c = testVertexVsShape(pw, sb.vertexRadius, rigids[ri].shape, xf)
          if c.hit and c.penetration > T(0):
            sb.localPos[i] = sb.localPos[i] + c.normal * c.penetration
            penAccum[i] += c.penetration
            penNormal[i] = c.normal
            penMu[i] = mu
            touchedRigid[i] = int32(ri)

    # 3. Positional Coulomb friction (for static/kinematic & resting dynamic contacts)
    for i in 0 ..< n:
      if sb.invMass[i] > T(0) and penAccum[i] > T(0):
        let ri = int(touchedRigid[i])
        if ri >= 0 and not rigids[ri].isDynamic:
          applyPositionalFriction(sb.localPos[i], sb.prevLocalPos[i], penNormal[i], penAccum[i], penMu[i])

    # 4. Derive soft velocity
    for i in 0 ..< n:
      if sb.invMass[i] > T(0):
        sb.vel[i] = (sb.localPos[i] - sb.prevLocalPos[i]) * invH
      else:
        sb.vel[i] = zeroVec3[T]()

    # 5. Two-way velocity impulse with dynamic rigid bodies
    for i in 0 ..< n:
      let ri = int(touchedRigid[i])
      if ri >= 0 and rigids[ri].isDynamic and sb.invMass[i] > T(0):
        let pw = sb.origin + sb.localPos[i]
        let rest = max(restitution, rigids[ri].restitution)
        let mu = min(cfg.friction, rigids[ri].friction)
        let oldLin = rigids[ri].linVel
        let oldAng = rigids[ri].angVel
        if applyTwoWayVertexImpulse(
          pw, sb.vel[i], sb.invMass[i],
          rigids[ri].pos, rigids[ri].linVel, rigids[ri].angVel,
          rigids[ri].invMass, rigids[ri].invInertiaWorld,
          penNormal[i], rest, mu,
        ):
          rigids[ri].dLinVel = rigids[ri].dLinVel + (rigids[ri].linVel - oldLin)
          rigids[ri].dAngVel = rigids[ri].dAngVel + (rigids[ri].angVel - oldAng)

    # 6. Linear velocity damping
    if cfg.velDamping > T(0):
      let dampFactor = max(T(0), T(1) - cfg.velDamping * h)
      for i in 0 ..< n:
        if sb.invMass[i] > T(0):
          sb.vel[i] = sb.vel[i] * dampFactor

  # Write back accumulated rigid impulses & wake touched dynamic rigid bodies
  for r in rigids:
    if r.isDynamic and (lengthSq(r.dLinVel) > T(0) or lengthSq(r.dAngVel) > T(0)):
      w.arena.states[r.denseIdx].linVel = w.arena.states[r.denseIdx].linVel + r.dLinVel
      w.arena.states[r.denseIdx].angVel = w.arena.states[r.denseIdx].angVel + r.dAngVel
      w.wakeBody(w.arena.sims[r.denseIdx].handle)
