## Reduced-Coordinate Articulated Multibody Dynamics (Featherstone O(n) ABA & RNEA).
##
## Unified fixed-base and floating-base tree articulations generic over `T: SomeFloat`:
## - O(n) Articulated Body Algorithm (ABA) with implicit joint PD servos & armature
## - O(n) Recursive Newton-Euler Algorithm (RNEA) for inverse dynamics & verification
## - Symplectic Euler and true 4-component Quaternion-ODE RK4 integrators
## - O(d)/O(n) Featherstone impulse propagation reusing Pass 2 cached factors
## - 1-DOF revolute/prismatic limits and 3-DOF spherical swing-twist limits
##   reusing Cartograph widget `universal-swing-twist3d-nim`.
##
## References:
## - Featherstone, R. (2008). *Rigid Body Dynamics Algorithms*. Springer. Ch. 5 & 7.
## - Mirtich, B. (1996). *Impulse-based Dynamic Simulation of Rigid Body Systems*. Ch. 4.

import std/math
import ../math/[scalar, vec3, mat3, quat, transform]
import ../determinism
import ../collision/shapes
import ./spatial
import ../../../cg/universal_swing_twist3d_nim/src/swing_twist3d_lib

type
  ArtJointKind* = enum
    ajFixed       ## 0 DOF
    ajRevolute    ## 1 DOF rotation about unit axis
    ajPrismatic   ## 1 DOF translation along unit axis
    ajSpherical   ## 3 DOF quaternion (zero gimbal lock; swing-twist limits)

  ArtHandle* = object
    index*: uint32
    gen*: uint32

  ArtLimitConfig*[T: SomeFloat] = object
    enabled*: bool
    lower*: T          ## 1-DOF lower bound (rad or m)
    upper*: T          ## 1-DOF upper bound (rad or m)
    swingLimitY*: T    ## 3-DOF spherical swing cone half-angle Y (rad)
    swingLimitZ*: T    ## 3-DOF spherical swing cone half-angle Z (rad)
    twistLower*: T     ## 3-DOF spherical twist lower bound (rad)
    twistUpper*: T     ## 3-DOF spherical twist upper bound (rad)
    baumgarte*: T      ## Positional error bias fraction (default 0.2)

  ArtLinkDef*[T: SomeFloat] = object
    parent*: int32            ## -1 for root link 0; strict topological order parent < idx
    jointKind*: ArtJointKind
    axis*: Vec3[T]            ## Unit axis in link frame for revolute/prismatic
    xTree*: SpatialTransform[T] ## Fixed transform from parent frame to joint frame
    mass*: T
    com*: Vec3[T]
    inertiaCom*: Mat3[T]
    armature*: T              ## Rotor inertia I_m >= 0
    damping*: T               ## Viscous damping d >= 0
    stiffness*: T             ## Implicit spring stiffness k >= 0
    targetPos*: T             ## 1-DOF PD target position
    limit*: ArtLimitConfig[T]
    hasCollider*: bool
    shape*: ConvexShape[T]
    colliderOffset*: Transform[T]
    friction*: T
    restitution*: T
    selfCollide*: bool        ## If false, skip self-collision; adjacent parent-child always skipped

  Articulation*[T: SomeFloat] = object
    handle*: ArtHandle
    alive*: bool
    floatingBase*: bool
    links*: seq[ArtLinkDef[T]]
    # Generalized coordinates & velocities
    basePos*: Vec3[T]
    baseRot*: Quat[T]         ## World orientation of root link 0
    baseVel*: SpatialVec[T]   ## Root spatial velocity in link-0 body frame [w0; v0]
    q*: seq[T]                ## Packed: 1 T (rev/pris), 4 T (sph quat xyzw)
    dq*: seq[T]               ## Packed: 1 T (rev/pris), 3 T (sph body omega)
    tau*: seq[T]              ## Applied generalized joint torques/forces
    qOffset*: seq[int32]
    vOffset*: seq[int32]
    nQ*, nV*: int
    # Cached ABA & impulse-propagation scratch (pre-allocated in finalizeArticulation)
    xParent*, xWorld*: seq[SpatialTransform[T]]
    qWorld*: seq[Quat[T]]
    v*, c*, pA*, a*, fExt*, fImp*, dV*: seq[SpatialVec[T]]
    IA*: seq[SpatialInertia[T]]
    U1*: seq[SpatialVec[T]]
    D1*, u1*: seq[T]
    U3*: seq[array[3, SpatialVec[T]]]
    D3inv*: seq[Mat3[T]]
    u3*: seq[Vec3[T]]
    cholBase*: Cholesky6[T]
    impVisited*: seq[bool]
    impPath*: seq[int32]
    # Precomputed per-link rigid spatial inertia & tree rotation quaternion
    linkInertia*: seq[SpatialInertia[T]]
    qTree*: seq[Quat[T]]
    # Internal impulse & solver scratch (zero steady-state allocs)
    impMu1*: seq[T]
    impMu3*: seq[Vec3[T]]
    impStamp*: seq[uint32]
    curStamp*: uint32
    ddqBuf*: seq[T]
    rneaF*: seq[SpatialVec[T]]

  ArtEnergyMomentum*[T: SomeFloat] = object
    ke*: T
    pe*: T
    linearMomentum*: Vec3[T]
    angularMomentum*: Vec3[T]

  ArtSphericalLimitEval*[T: SomeFloat] = object
    swingActive*: bool
    swingViolation*: T
    swingJBody*: Vec3[T]
    twistAngle*: T
    twistLowerActive*: bool
    twistUpperActive*: bool
    twistJBody*: Vec3[T]
    nearSingularity*: bool

const
  InvalidArtHandle* = ArtHandle(index: high(uint32), gen: 0'u32)

func defaultArtLimitConfig*[T: SomeFloat](): ArtLimitConfig[T] {.inline.} =
  ArtLimitConfig[T](
    enabled: false,
    lower: T(0),
    upper: T(0),
    swingLimitY: T(0),
    swingLimitZ: T(0),
    twistLower: T(0),
    twistUpper: T(0),
    baumgarte: T(0.2),
  )

func unitZVec3[T: SomeFloat](): Vec3[T] {.inline.} = vec3(T(0), T(0), T(1))

func defaultArtLinkDef*[T: SomeFloat](
  parent: int32;
  jointKind: ArtJointKind;
  mass: T;
  inertiaCom: Mat3[T];
  xTree: SpatialTransform[T] = identitySpatialTransform[T]();
  axis: Vec3[T] = unitZVec3[T]();
  com: Vec3[T] = zeroVec3[T]();
): ArtLinkDef[T] {.inline.} =
  ArtLinkDef[T](
    parent: parent,
    jointKind: jointKind,
    axis: axis,
    xTree: xTree,
    mass: mass,
    com: com,
    inertiaCom: inertiaCom,
    armature: T(0),
    damping: T(0),
    stiffness: T(0),
    targetPos: T(0),
    limit: defaultArtLimitConfig[T](),
    hasCollider: false,
    shape: sphereShape(T(0.1)),
    colliderOffset: identityTransform[T](),
    friction: T(0.5),
    restitution: T(0),
    selfCollide: false,
  )

proc initArticulation*[T: SomeFloat](
  floatingBase: bool = false;
  basePos: Vec3[T] = zeroVec3[T]();
  baseRot: Quat[T] = identityQuat[T]();
): Articulation[T] =
  result.handle = InvalidArtHandle
  result.alive = true
  result.floatingBase = floatingBase
  result.basePos = basePos
  result.baseRot = normalize(baseRot)
  result.baseVel = zeroSpatialVec[T]()

proc ensureScratch[T: SomeFloat](art: var Articulation[T]) =
  let n = art.links.len
  if art.xParent.len != n: art.xParent.setLen(n)
  if art.xWorld.len != n: art.xWorld.setLen(n)
  if art.qWorld.len != n: art.qWorld.setLen(n)
  if art.v.len != n: art.v.setLen(n)
  if art.c.len != n: art.c.setLen(n)
  if art.pA.len != n: art.pA.setLen(n)
  if art.a.len != n: art.a.setLen(n)
  if art.fExt.len != n: art.fExt.setLen(n)
  if art.fImp.len != n: art.fImp.setLen(n)
  if art.dV.len != n: art.dV.setLen(n)
  if art.IA.len != n: art.IA.setLen(n)
  if art.U1.len != n: art.U1.setLen(n)
  if art.D1.len != n: art.D1.setLen(n)
  if art.u1.len != n: art.u1.setLen(n)
  if art.U3.len != n: art.U3.setLen(n)
  if art.D3inv.len != n: art.D3inv.setLen(n)
  if art.u3.len != n: art.u3.setLen(n)
  if art.impVisited.len != n: art.impVisited.setLen(n)
  if art.impPath.len != n: art.impPath.setLen(n)
  if art.linkInertia.len != n: art.linkInertia.setLen(n)
  if art.qTree.len != n: art.qTree.setLen(n)
  if art.impMu1.len != n: art.impMu1.setLen(n)
  if art.impMu3.len != n: art.impMu3.setLen(n)
  if art.impStamp.len != n: art.impStamp.setLen(n)
  if art.rneaF.len != n: art.rneaF.setLen(n)
  if art.ddqBuf.len != art.nV: art.ddqBuf.setLen(art.nV)

proc addLink*[T: SomeFloat](art: var Articulation[T]; def: ArtLinkDef[T]): int32 =
  ## Appends a link in strict topological order (parent < idx; root link 0 has parent = -1).
  let idx = int32(art.links.len)
  assert def.parent < idx, "Articulation links must be added in topological order (parent < idx)"
  if idx == 0:
    assert def.parent == -1, "Root link 0 must have parent == -1"
  var d = def
  if d.jointKind in {ajRevolute, ajPrismatic}:
    let ax = normalizeSafe(d.axis)
    d.axis = if lengthSq(ax) > T(0): ax else: unitZVec3[T]()
  if d.limit.baumgarte <= T(0):
    d.limit.baumgarte = T(0.2)

  let qOff = int32(art.q.len)
  let vOff = int32(art.dq.len)
  art.qOffset.add(qOff)
  art.vOffset.add(vOff)

  if not (idx == 0 and art.floatingBase):
    case d.jointKind
    of ajFixed:
      discard
    of ajRevolute, ajPrismatic:
      art.q.add(T(0))
      art.dq.add(T(0))
      art.tau.add(T(0))
    of ajSpherical:
      art.q.add(T(0))
      art.q.add(T(0))
      art.q.add(T(0))
      art.q.add(T(1))
      art.dq.add(T(0))
      art.dq.add(T(0))
      art.dq.add(T(0))
      art.tau.add(T(0))
      art.tau.add(T(0))
      art.tau.add(T(0))

  art.nQ = art.q.len
  art.nV = art.dq.len
  art.links.add(d)
  art.ensureScratch()
  art.linkInertia[idx] = rigidBodySpatialInertia(d.mass, d.com, d.inertiaCom)
  art.qTree[idx] = toQuat(transpose(d.xTree.E))
  art.fExt[idx] = zeroSpatialVec[T]()
  idx

func jointSubspace1*[T: SomeFloat](link: ArtLinkDef[T]): SpatialVec[T] {.inline.} =
  case link.jointKind
  of ajRevolute: spatialVec(link.axis, zeroVec3[T]())
  of ajPrismatic: spatialVec(zeroVec3[T](), link.axis)
  else: zeroSpatialVec[T]()

func jointTransformAndQuat[T: SomeFloat](
  link: ArtLinkDef[T];
  q: openArray[T];
  qOff: int32;
): tuple[xJ: SpatialTransform[T], qJ: Quat[T]] {.inline.} =
  case link.jointKind
  of ajFixed:
    (identitySpatialTransform[T](), identityQuat[T]())
  of ajRevolute:
    let ang = q[qOff]
    let qJ = quatFromAxisAngle(link.axis, ang)
    (SpatialTransform[T](E: toMat3(conj(qJ)), r: zeroVec3[T]()), qJ)
  of ajPrismatic:
    (SpatialTransform[T](E: identity3[T](), r: link.axis * q[qOff]), identityQuat[T]())
  of ajSpherical:
    let qi = normalize(quat(q[qOff], q[qOff + 1], q[qOff + 2], q[qOff + 3]))
    (SpatialTransform[T](E: toMat3(conj(qi)), r: zeroVec3[T]()), qi)

proc forwardKinematics*[T: SomeFloat](art: var Articulation[T]) =
  ## Updates xParent, xWorld, qWorld, and spatial velocities v for all links.
  art.ensureScratch()
  let n = art.links.len
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let q0 = normalize(art.baseRot)
      art.baseRot = q0
      art.qWorld[0] = q0
      let e0W = toMat3(conj(q0))
      art.xParent[0] = SpatialTransform[T](E: e0W, r: art.basePos)
      art.xWorld[0] = art.xParent[0]
      art.v[0] = art.baseVel
      art.c[0] = zeroSpatialVec[T]()
    else:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let (xJ, qJ) = jointTransformAndQuat(link, art.q, qOff)
      art.xParent[i] = compose(xJ, link.xTree)
      if link.parent < 0:
        let qw = normalize(art.qTree[i] * qJ)
        art.qWorld[i] = qw
        art.xWorld[i] = SpatialTransform[T](E: toMat3(conj(qw)), r: art.xParent[i].r)
      else:
        let p = int(link.parent)
        let qw = normalize(art.qWorld[p] * art.qTree[i] * qJ)
        art.qWorld[i] = qw
        let posW = art.xWorld[p].r + rotate(art.qWorld[p], art.xParent[i].r)
        art.xWorld[i] = SpatialTransform[T](E: toMat3(conj(qw)), r: posW)

      var vJ = zeroSpatialVec[T]()
      case link.jointKind
      of ajFixed: discard
      of ajRevolute: vJ = spatialVec(link.axis * art.dq[vOff], zeroVec3[T]())
      of ajPrismatic: vJ = spatialVec(zeroVec3[T](), link.axis * art.dq[vOff])
      of ajSpherical:
        vJ = spatialVec(vec3(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2]), zeroVec3[T]())

      if link.parent < 0:
        art.v[i] = vJ
        art.c[i] = zeroSpatialVec[T]()
      else:
        let vParent = applyMotion(art.xParent[i], art.v[link.parent])
        art.v[i] = vParent + vJ
        art.c[i] = crossMotion(art.v[i], vJ)

proc finalizeArticulation*[T: SomeFloat](art: var Articulation[T]) =
  ## Pre-allocates all ABA & impulse scratch buffers, caches per-link rigid spatial
  ## inertias and tree quaternions, and runs initial forward kinematics.
  art.ensureScratch()
  for i in 0 ..< art.links.len:
    art.linkInertia[i] = rigidBodySpatialInertia(
      art.links[i].mass, art.links[i].com, art.links[i].inertiaCom
    )
    art.qTree[i] = toQuat(transpose(art.links[i].xTree.E))
  art.forwardKinematics()

func linkWorldTransform*[T: SomeFloat](art: Articulation[T]; linkIdx: int): Transform[T] {.inline.} =
  ## World Transform[T](rot, pos) of link `linkIdx` (avoids Mat3->Quat roundoff).
  transform(art.qWorld[linkIdx], art.xWorld[linkIdx].r)

func linkColliderTransform*[T: SomeFloat](art: Articulation[T]; linkIdx: int): Transform[T] {.inline.} =
  ## World Transform[T] of link `linkIdx`'s convex collider.
  linkWorldTransform(art, linkIdx) * art.links[linkIdx].colliderOffset

func linkWorldPointVel*[T: SomeFloat](
  art: Articulation[T];
  linkIdx: int;
  pointWorld: Vec3[T];
): Vec3[T] {.inline.} =
  ## World-space velocity of a material point `pointWorld` attached to `linkIdx`.
  let X = art.xWorld[linkIdx]
  let rLink = X.E * (pointWorld - X.r)
  let vPtLink = art.v[linkIdx].lin + cross(art.v[linkIdx].ang, rLink)
  transpose(X.E) * vPtLink

func worldPointWrenchInLink*[T: SomeFloat](
  art: Articulation[T];
  linkIdx: int;
  worldPoint: Vec3[T];
  worldForce: Vec3[T];
): SpatialVec[T] {.inline.} =
  ## Converts a world-space force/impulse vector applied at `worldPoint` into
  ## a 6D spatial wrench in link `linkIdx`'s body frame.
  let X = art.xWorld[linkIdx]
  let fLink = X.E * worldForce
  let rLink = X.E * (worldPoint - X.r)
  spatialVec(cross(rLink, fLink), fLink)

proc recomputeLinkVelocities*[T: SomeFloat](art: var Articulation[T]) =
  ## Updates link spatial velocities `v[i]` from current `baseVel` and `dq`
  ## without recomputing transforms.
  let n = art.links.len
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      art.v[0] = art.baseVel
    else:
      let vOff = art.vOffset[i]
      var vJ = zeroSpatialVec[T]()
      case link.jointKind
      of ajFixed: discard
      of ajRevolute: vJ = spatialVec(link.axis * art.dq[vOff], zeroVec3[T]())
      of ajPrismatic: vJ = spatialVec(zeroVec3[T](), link.axis * art.dq[vOff])
      of ajSpherical:
        vJ = spatialVec(vec3(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2]), zeroVec3[T]())
      if link.parent < 0:
        art.v[i] = vJ
      else:
        art.v[i] = applyMotion(art.xParent[i], art.v[link.parent]) + vJ

proc computeAba*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  outBaseAcc: var SpatialVec[T];
  outDdq: var seq[T];
  dtImplicit: T = T(0);
) =
  ## Featherstone O(n) Articulated Body Algorithm (forward dynamics).
  ## Caches U1/D1/U3/D3inv/cholBase in `art` for O(d)/O(n) impulse propagation.
  ## When `dtImplicit > 0`, incorporates implicit joint PD stiffness/damping into D.
  art.ensureScratch()
  if outDdq.len != art.nV:
    outDdq.setLen(art.nV)
  outBaseAcc = zeroSpatialVec[T]()
  let n = art.links.len
  if n == 0:
    return

  # Pass 1: Forward kinematics, spatial velocities, Coriolis terms, bias wrenches
  art.forwardKinematics()
  for i in 0 ..< n:
    let Ii = art.linkInertia[i]
    art.IA[i] = Ii
    art.pA[i] = crossForce(art.v[i], Ii * art.v[i]) - art.fExt[i]

  # Pass 2: Backward articulated-body inertia & bias-force sweep
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      art.cholBase = factorSpd6(art.IA[0])
      break

    var IaParent = art.IA[i]
    var paParent = art.pA[i]

    case link.jointKind
    of ajFixed:
      paParent = art.pA[i] + art.IA[i] * art.c[i]
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let S = jointSubspace1(link)
      let U = art.IA[i] * S
      let qv = art.q[qOff]
      let dqv = art.dq[vOff]
      var tauEff = art.tau[vOff] - link.damping * dqv - link.stiffness * (qv - link.targetPos)
      var D = dot(S, U) + link.armature
      if dtImplicit > T(0):
        tauEff -= link.stiffness * dtImplicit * dqv
        D += dtImplicit * link.damping + dtImplicit * dtImplicit * link.stiffness
      let u = tauEff - dot(S, art.pA[i])
      art.U1[i] = U
      art.D1[i] = D
      art.u1[i] = u

      if link.parent >= 0:
        let invD = T(1) / D
        let uOuterI = outer(U.ang, U.ang) * invD
        let uOuterH = outer(U.ang, U.lin) * invD
        let uOuterM = outer(U.lin, U.lin) * invD
        IaParent = art.IA[i] - SpatialInertia[T](I: uOuterI, H: uOuterH, M: uOuterM)
        paParent = art.pA[i] + IaParent * art.c[i] + U * (u * invD)
    of ajSpherical:
      let vOff = art.vOffset[i]
      let Ht = transpose(art.IA[i].H)
      let U0 = spatialVec(art.IA[i].I.cols[0], Ht.cols[0])
      let U1 = spatialVec(art.IA[i].I.cols[1], Ht.cols[1])
      let U2 = spatialVec(art.IA[i].I.cols[2], Ht.cols[2])
      art.U3[i] = [U0, U1, U2]
      let diagAdd = link.armature + (if dtImplicit > T(0): dtImplicit * link.damping else: T(0))
      let D3 = art.IA[i].I + mat3FromColumns(
        vec3(diagAdd, T(0), T(0)),
        vec3(T(0), diagAdd, T(0)),
        vec3(T(0), T(0), diagAdd),
      )
      let D3i = invSpd3(D3)
      art.D3inv[i] = D3i
      let dq3 = vec3(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2])
      let tau3 = vec3(art.tau[vOff], art.tau[vOff + 1], art.tau[vOff + 2]) - dq3 * link.damping
      let u3 = tau3 - art.pA[i].ang
      art.u3[i] = u3

      if link.parent >= 0:
        let idInv = art.IA[i].I * D3i
        let subI = idInv * art.IA[i].I
        let subH = idInv * art.IA[i].H
        let subM = Ht * D3i * art.IA[i].H
        IaParent = art.IA[i] - SpatialInertia[T](I: subI, H: subH, M: subM)
        let dInvU = D3i * u3
        let uTerm = U0 * dInvU.x + U1 * dInvU.y + U2 * dInvU.z
        paParent = art.pA[i] + IaParent * art.c[i] + uTerm

    if link.parent >= 0:
      let p = int(link.parent)
      art.IA[p] = art.IA[p] + transformInertiaToParent(art.xParent[i], IaParent)
      art.pA[p] = art.pA[p] + applyForceInv(art.xParent[i], paParent)

  # Pass 3: Forward spatial acceleration & generalized acceleration sweep
  let aGravBase = spatialVec(zeroVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let a0Eff = solveChol6(art.cholBase, -art.pA[0])
      art.a[0] = a0Eff
      let gIn0 = art.xWorld[0].E * gravity
      outBaseAcc = spatialVec(a0Eff.ang, a0Eff.lin + gIn0)
    else:
      let aParent = if link.parent < 0: aGravBase else: art.a[link.parent]
      let aPrime = applyMotion(art.xParent[i], aParent) + art.c[i]
      case link.jointKind
      of ajFixed:
        art.a[i] = aPrime
      of ajRevolute, ajPrismatic:
        let vOff = art.vOffset[i]
        let qdd = (art.u1[i] - dot(art.U1[i], aPrime)) / art.D1[i]
        outDdq[vOff] = qdd
        art.a[i] = aPrime + jointSubspace1(link) * qdd
      of ajSpherical:
        let vOff = art.vOffset[i]
        let uDotA = vec3(
          dot(art.U3[i][0], aPrime),
          dot(art.U3[i][1], aPrime),
          dot(art.U3[i][2], aPrime),
        )
        let qdd3 = art.D3inv[i] * (art.u3[i] - uDotA)
        outDdq[vOff] = qdd3.x
        outDdq[vOff + 1] = qdd3.y
        outDdq[vOff + 2] = qdd3.z
        art.a[i] = aPrime + spatialVec(qdd3, zeroVec3[T]())

proc computeRnea*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  baseAcc: SpatialVec[T];
  ddq: openArray[T];
  outBaseForce: var SpatialVec[T];
  outTau: var seq[T];
) =
  ## Featherstone O(n) Recursive Newton-Euler Algorithm (inverse dynamics).
  ## Exact inverse of `computeAba(..., dtImplicit = 0)`:
  ##   RNEA(q, dq, ABA(q, dq, tau)) == (0, tau).
  art.ensureScratch()
  if outTau.len != art.nV:
    outTau.setLen(art.nV)
  outBaseForce = zeroSpatialVec[T]()
  let n = art.links.len
  if n == 0:
    return

  art.forwardKinematics()
  let aGravBase = spatialVec(zeroVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let gIn0 = art.xWorld[0].E * gravity
      art.a[0] = spatialVec(baseAcc.ang, baseAcc.lin - gIn0)
    else:
      let vOff = art.vOffset[i]
      let aParent = if link.parent < 0: aGravBase else: art.a[link.parent]
      let aPrime = applyMotion(art.xParent[i], aParent) + art.c[i]
      case link.jointKind
      of ajFixed:
        art.a[i] = aPrime
      of ajRevolute, ajPrismatic:
        art.a[i] = aPrime + jointSubspace1(link) * ddq[vOff]
      of ajSpherical:
        let qdd3 = vec3(ddq[vOff], ddq[vOff + 1], ddq[vOff + 2])
        art.a[i] = aPrime + spatialVec(qdd3, zeroVec3[T]())
    let Ii = art.linkInertia[i]
    art.rneaF[i] = Ii * art.a[i] + crossForce(art.v[i], Ii * art.v[i]) - art.fExt[i]

  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      outBaseForce = art.rneaF[0]
      break
    case link.jointKind
    of ajFixed:
      discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let S = jointSubspace1(link)
      outTau[vOff] = dot(S, art.rneaF[i]) +
        link.armature * ddq[vOff] +
        link.damping * art.dq[vOff] +
        link.stiffness * (art.q[qOff] - link.targetPos)
    of ajSpherical:
      let vOff = art.vOffset[i]
      let fAng = art.rneaF[i].ang
      outTau[vOff] = fAng.x + link.armature * ddq[vOff] + link.damping * art.dq[vOff]
      outTau[vOff + 1] = fAng.y + link.armature * ddq[vOff + 1] + link.damping * art.dq[vOff + 1]
      outTau[vOff + 2] = fAng.z + link.armature * ddq[vOff + 2] + link.damping * art.dq[vOff + 2]

    if link.parent >= 0:
      let p = int(link.parent)
      art.rneaF[p] = art.rneaF[p] + applyForceInv(art.xParent[i], art.rneaF[i])

proc integrateArticulationPositions*[T: SomeFloat](art: var Articulation[T]; dt: T) =
  ## Advances generalized coordinates (basePos, baseRot, q) by `dt` using current
  ## generalized velocities (baseVel, dq), then updates forward kinematics.
  if art.floatingBase:
    art.basePos = art.basePos + rotate(art.baseRot, art.baseVel.lin) * dt
    art.baseRot = normalize(art.baseRot * quatFromRotationVector(art.baseVel.ang * dt))
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase:
      continue
    let link = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      art.q[art.qOffset[i]] += art.dq[art.vOffset[i]] * dt
    of ajSpherical:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let qi = quat(art.q[qOff], art.q[qOff + 1], art.q[qOff + 2], art.q[qOff + 3])
      let w = vec3(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2])
      let qn = normalize(qi * quatFromRotationVector(w * dt))
      art.q[qOff] = qn.x
      art.q[qOff + 1] = qn.y
      art.q[qOff + 2] = qn.z
      art.q[qOff + 3] = qn.w
  art.forwardKinematics()

proc stepArticulationSE*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  dt: T;
  useImplicitPd: bool = true;
) =
  ## Advances an articulation by `dt` using Symplectic Euler (velocity first, then position).
  ## Uses `baseVel += baseAcc * dt` directly (body-frame spatial acceleration).
  if dt <= T(0) or art.links.len == 0:
    return
  art.ensureScratch()
  var baseAcc = zeroSpatialVec[T]()
  let dtImp = if useImplicitPd: dt else: T(0)
  computeAba(art, gravity, baseAcc, art.ddqBuf, dtImplicit = dtImp)
  if art.floatingBase:
    art.baseVel = art.baseVel + baseAcc * dt
  for j in 0 ..< art.nV:
    art.dq[j] += art.ddqBuf[j] * dt
  art.integrateArticulationPositions(dt)

# ---------------------------------------------------------------------------
# True 4-Component Quaternion-ODE RK4 Integrator (4th-order on SO(3))
# ---------------------------------------------------------------------------

type
  Rk4State[T: SomeFloat] = object
    q: seq[T]
    dq: seq[T]
    basePos: Vec3[T]
    baseRot: Quat[T]
    baseVel: SpatialVec[T]

  Rk4Deriv[T: SomeFloat] = object
    qDot: seq[T]
    ddq: seq[T]
    basePosDot: Vec3[T]
    baseRotDot: Quat[T]
    baseAcc: SpatialVec[T]

func quatScale[T: SomeFloat](q: Quat[T]; s: T): Quat[T] {.inline.} =
  quat(q.x * s, q.y * s, q.z * s, q.w * s)

proc evalRk4Deriv[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]): Rk4Deriv[T] =
  result.ddq = newSeq[T](art.nV)
  result.qDot = newSeq[T](art.nQ)
  computeAba(art, gravity, result.baseAcc, result.ddq, dtImplicit = T(0))
  if art.floatingBase:
    result.basePosDot = rotate(art.baseRot, art.baseVel.lin)
    result.baseRotDot = quatScale(
      art.baseRot * quat(art.baseVel.ang.x, art.baseVel.ang.y, art.baseVel.ang.z, T(0)),
      T(0.5),
    )
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    let link = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      result.qDot[art.qOffset[i]] = art.dq[art.vOffset[i]]
    of ajSpherical:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let qi = quat(art.q[qOff], art.q[qOff + 1], art.q[qOff + 2], art.q[qOff + 3])
      let qd = quatScale(
        qi * quat(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2], T(0)),
        T(0.5),
      )
      result.qDot[qOff] = qd.x
      result.qDot[qOff + 1] = qd.y
      result.qDot[qOff + 2] = qd.z
      result.qDot[qOff + 3] = qd.w

proc applyRk4Stage[T: SomeFloat](
  art: var Articulation[T];
  s0: Rk4State[T];
  k: Rk4Deriv[T];
  h: T;
) =
  if art.floatingBase:
    art.basePos = s0.basePos + k.basePosDot * h
    art.baseRot = normalize(quat(
      s0.baseRot.x + k.baseRotDot.x * h,
      s0.baseRot.y + k.baseRotDot.y * h,
      s0.baseRot.z + k.baseRotDot.z * h,
      s0.baseRot.w + k.baseRotDot.w * h,
    ))
    art.baseVel = s0.baseVel + k.baseAcc * h
  for j in 0 ..< art.nV:
    art.dq[j] = s0.dq[j] + k.ddq[j] * h
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    let link = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = s0.q[qOff] + k.qDot[qOff] * h
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        s0.q[qOff] + k.qDot[qOff] * h,
        s0.q[qOff + 1] + k.qDot[qOff + 1] * h,
        s0.q[qOff + 2] + k.qDot[qOff + 2] * h,
        s0.q[qOff + 3] + k.qDot[qOff + 3] * h,
      ))
      art.q[qOff] = qn.x
      art.q[qOff + 1] = qn.y
      art.q[qOff + 2] = qn.z
      art.q[qOff + 3] = qn.w

proc stepArticulationRk4*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  dt: T;
) =
  ## True 4th-order Runge-Kutta integrator using the 4-component quaternion ODE
  ## dq/dt = 0.5 * q * (0, omega_body) with end-of-step normalization.
  if dt <= T(0) or art.links.len == 0:
    return
  art.ensureScratch()
  let s0 = Rk4State[T](
    q: art.q,
    dq: art.dq,
    basePos: art.basePos,
    baseRot: art.baseRot,
    baseVel: art.baseVel,
  )
  let k1 = evalRk4Deriv(art, gravity)
  applyRk4Stage(art, s0, k1, dt * T(0.5))
  let k2 = evalRk4Deriv(art, gravity)
  applyRk4Stage(art, s0, k2, dt * T(0.5))
  let k3 = evalRk4Deriv(art, gravity)
  applyRk4Stage(art, s0, k3, dt)
  let k4 = evalRk4Deriv(art, gravity)

  let dt6 = dt / T(6)
  if art.floatingBase:
    art.basePos = s0.basePos +
      (k1.basePosDot + k2.basePosDot * T(2) + k3.basePosDot * T(2) + k4.basePosDot) * dt6
    art.baseRot = normalize(quat(
      s0.baseRot.x + (k1.baseRotDot.x + T(2) * k2.baseRotDot.x + T(2) * k3.baseRotDot.x + k4.baseRotDot.x) * dt6,
      s0.baseRot.y + (k1.baseRotDot.y + T(2) * k2.baseRotDot.y + T(2) * k3.baseRotDot.y + k4.baseRotDot.y) * dt6,
      s0.baseRot.z + (k1.baseRotDot.z + T(2) * k2.baseRotDot.z + T(2) * k3.baseRotDot.z + k4.baseRotDot.z) * dt6,
      s0.baseRot.w + (k1.baseRotDot.w + T(2) * k2.baseRotDot.w + T(2) * k3.baseRotDot.w + k4.baseRotDot.w) * dt6,
    ))
    art.baseVel = s0.baseVel +
      (k1.baseAcc + k2.baseAcc * T(2) + k3.baseAcc * T(2) + k4.baseAcc) * dt6
  for j in 0 ..< art.nV:
    art.dq[j] = s0.dq[j] + (k1.ddq[j] + T(2) * k2.ddq[j] + T(2) * k3.ddq[j] + k4.ddq[j]) * dt6
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    let link = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = s0.q[qOff] +
        (k1.qDot[qOff] + T(2) * k2.qDot[qOff] + T(2) * k3.qDot[qOff] + k4.qDot[qOff]) * dt6
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        s0.q[qOff] + (k1.qDot[qOff] + T(2) * k2.qDot[qOff] + T(2) * k3.qDot[qOff] + k4.qDot[qOff]) * dt6,
        s0.q[qOff + 1] + (k1.qDot[qOff + 1] + T(2) * k2.qDot[qOff + 1] + T(2) * k3.qDot[qOff + 1] + k4.qDot[qOff + 1]) * dt6,
        s0.q[qOff + 2] + (k1.qDot[qOff + 2] + T(2) * k2.qDot[qOff + 2] + T(2) * k3.qDot[qOff + 2] + k4.qDot[qOff + 2]) * dt6,
        s0.q[qOff + 3] + (k1.qDot[qOff + 3] + T(2) * k2.qDot[qOff + 3] + T(2) * k3.qDot[qOff + 3] + k4.qDot[qOff + 3]) * dt6,
      ))
      art.q[qOff] = qn.x
      art.q[qOff + 1] = qn.y
      art.q[qOff + 2] = qn.z
      art.q[qOff + 3] = qn.w
  art.forwardKinematics()

type
  ArtRk4Scratch*[T: SomeFloat] = object
    ## Reusable pre-allocated scratch buffers for zero-allocation RK4 integration.
    q0*, dq0*: seq[T]
    k1q*, k1v*, k2q*, k2v*, k3q*, k3v*, k4q*, k4v*: seq[T]

proc ensureRk4Scratch*[T: SomeFloat](s: var ArtRk4Scratch[T]; nQ, nV: int) =
  ## Ensures all RK4 scratch sequences match `(nQ, nV)`. Allocates only on size change.
  if s.q0.len != nQ:
    s.q0.setLen(nQ); s.k1q.setLen(nQ); s.k2q.setLen(nQ); s.k3q.setLen(nQ); s.k4q.setLen(nQ)
  if s.dq0.len != nV:
    s.dq0.setLen(nV); s.k1v.setLen(nV); s.k2v.setLen(nV); s.k3v.setLen(nV); s.k4v.setLen(nV)

proc evalRk4DerivInPlace[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  qDot, ddq: var seq[T];
  basePosDot: var Vec3[T];
  baseRotDot: var Quat[T];
  baseAcc: var SpatialVec[T];
) =
  for j in 0 ..< ddq.len: ddq[j] = T(0)
  for j in 0 ..< qDot.len: qDot[j] = T(0)
  computeAba(art, gravity, baseAcc, ddq, dtImplicit = T(0))
  if art.floatingBase:
    basePosDot = rotate(art.baseRot, art.baseVel.lin)
    baseRotDot = quatScale(
      art.baseRot * quat(art.baseVel.ang.x, art.baseVel.ang.y, art.baseVel.ang.z, T(0)),
      T(0.5),
    )
  else:
    basePosDot = zeroVec3[T]()
    baseRotDot = quat(T(0), T(0), T(0), T(0))
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    template link(): untyped = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      qDot[art.qOffset[i]] = art.dq[art.vOffset[i]]
    of ajSpherical:
      let qOff = art.qOffset[i]
      let vOff = art.vOffset[i]
      let qi = quat(art.q[qOff], art.q[qOff + 1], art.q[qOff + 2], art.q[qOff + 3])
      let qd = quatScale(
        qi * quat(art.dq[vOff], art.dq[vOff + 1], art.dq[vOff + 2], T(0)),
        T(0.5),
      )
      qDot[qOff] = qd.x
      qDot[qOff + 1] = qd.y
      qDot[qOff + 2] = qd.z
      qDot[qOff + 3] = qd.w

proc applyRk4StageInPlace[T: SomeFloat](
  art: var Articulation[T];
  q0, dq0: seq[T];
  bp0: Vec3[T];
  br0: Quat[T];
  bv0: SpatialVec[T];
  qDot, ddq: seq[T];
  bpd: Vec3[T];
  brd: Quat[T];
  ba: SpatialVec[T];
  h: T;
) =
  if art.floatingBase:
    art.basePos = bp0 + bpd * h
    art.baseRot = normalize(quat(
      br0.x + brd.x * h,
      br0.y + brd.y * h,
      br0.z + brd.z * h,
      br0.w + brd.w * h,
    ))
    art.baseVel = bv0 + ba * h
  for j in 0 ..< art.nV:
    art.dq[j] = dq0[j] + ddq[j] * h
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    template link(): untyped = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = q0[qOff] + qDot[qOff] * h
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        q0[qOff] + qDot[qOff] * h,
        q0[qOff + 1] + qDot[qOff + 1] * h,
        q0[qOff + 2] + qDot[qOff + 2] * h,
        q0[qOff + 3] + qDot[qOff + 3] * h,
      ))
      art.q[qOff] = qn.x
      art.q[qOff + 1] = qn.y
      art.q[qOff + 2] = qn.z
      art.q[qOff + 3] = qn.w

proc stepArticulationRk4ZeroAlloc*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
  dt: T;
  scratch: var ArtRk4Scratch[T];
) =
  ## Zero-allocation 4th-order Runge-Kutta integrator using pre-allocated `ArtRk4Scratch[T]`.
  ## Bitwise-identical to `stepArticulationRk4` with 0.00 steady-state heap allocations/step.
  if dt <= T(0) or art.links.len == 0:
    return
  art.ensureScratch()
  scratch.ensureRk4Scratch(art.nQ, art.nV)
  for j in 0 ..< art.nQ: scratch.q0[j] = art.q[j]
  for j in 0 ..< art.nV: scratch.dq0[j] = art.dq[j]
  let bp0 = art.basePos
  let br0 = art.baseRot
  let bv0 = art.baseVel
  var bp1, bp2, bp3, bp4: Vec3[T]
  var br1, br2, br3, br4: Quat[T]
  var ba1, ba2, ba3, ba4: SpatialVec[T]
  evalRk4DerivInPlace(art, gravity, scratch.k1q, scratch.k1v, bp1, br1, ba1)
  applyRk4StageInPlace(art, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k1q, scratch.k1v, bp1, br1, ba1, dt * T(0.5))
  evalRk4DerivInPlace(art, gravity, scratch.k2q, scratch.k2v, bp2, br2, ba2)
  applyRk4StageInPlace(art, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k2q, scratch.k2v, bp2, br2, ba2, dt * T(0.5))
  evalRk4DerivInPlace(art, gravity, scratch.k3q, scratch.k3v, bp3, br3, ba3)
  applyRk4StageInPlace(art, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k3q, scratch.k3v, bp3, br3, ba3, dt)
  evalRk4DerivInPlace(art, gravity, scratch.k4q, scratch.k4v, bp4, br4, ba4)

  let dt6 = dt / T(6)
  if art.floatingBase:
    art.basePos = bp0 + (bp1 + bp2 * T(2) + bp3 * T(2) + bp4) * dt6
    art.baseRot = normalize(quat(
      br0.x + (br1.x + T(2) * br2.x + T(2) * br3.x + br4.x) * dt6,
      br0.y + (br1.y + T(2) * br2.y + T(2) * br3.y + br4.y) * dt6,
      br0.z + (br1.z + T(2) * br2.z + T(2) * br3.z + br4.z) * dt6,
      br0.w + (br1.w + T(2) * br2.w + T(2) * br3.w + br4.w) * dt6,
    ))
    art.baseVel = bv0 + (ba1 + ba2 * T(2) + ba3 * T(2) + ba4) * dt6
  for j in 0 ..< art.nV:
    art.dq[j] = scratch.dq0[j] +
      (scratch.k1v[j] + T(2) * scratch.k2v[j] + T(2) * scratch.k3v[j] + scratch.k4v[j]) * dt6
  for i in 0 ..< art.links.len:
    if i == 0 and art.floatingBase: continue
    template link(): untyped = art.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = art.qOffset[i]
      art.q[qOff] = scratch.q0[qOff] +
        (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6
    of ajSpherical:
      let qOff = art.qOffset[i]
      let qn = normalize(quat(
        scratch.q0[qOff] + (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6,
        scratch.q0[qOff + 1] + (scratch.k1q[qOff + 1] + T(2) * scratch.k2q[qOff + 1] + T(2) * scratch.k3q[qOff + 1] + scratch.k4q[qOff + 1]) * dt6,
        scratch.q0[qOff + 2] + (scratch.k1q[qOff + 2] + T(2) * scratch.k2q[qOff + 2] + T(2) * scratch.k3q[qOff + 2] + scratch.k4q[qOff + 2]) * dt6,
        scratch.q0[qOff + 3] + (scratch.k1q[qOff + 3] + T(2) * scratch.k2q[qOff + 3] + T(2) * scratch.k3q[qOff + 3] + scratch.k4q[qOff + 3]) * dt6,
      ))
      art.q[qOff] = qn.x
      art.q[qOff + 1] = qn.y
      art.q[qOff + 2] = qn.z
      art.q[qOff + 3] = qn.w
  art.forwardKinematics()

# ---------------------------------------------------------------------------
# O(d) / O(n) Featherstone Impulse Propagation
# ---------------------------------------------------------------------------

proc nextStamp[T: SomeFloat](art: var Articulation[T]): uint32 {.inline.} =
  inc art.curStamp
  if art.curStamp == 0'u32:
    for i in 0 ..< art.impStamp.len:
      art.impStamp[i] = 0'u32
    art.curStamp = 1'u32
  art.curStamp

proc propagateUpSingle[T: SomeFloat](
  art: var Articulation[T];
  linkIdx: int;
  fLink: SpatialVec[T];
  jointImp1: T = T(0);
  jointImp3: Vec3[T] = zeroVec3[T]();
): int =
  let stamp = nextStamp(art)
  var chainLen = 0
  var cur = linkIdx
  var first = true
  while cur >= 0:
    art.impPath[chainLen] = int32(cur)
    inc chainLen
    art.impStamp[cur] = stamp
    let link = art.links[cur]
    var Y = if first: -fLink else: art.fImp[cur]
    if first:
      art.fImp[cur] = Y
    let p = int(link.parent)
    if cur == 0 and art.floatingBase:
      break
    var Yparent = Y
    case link.jointKind
    of ajFixed:
      discard
    of ajRevolute, ajPrismatic:
      let S = jointSubspace1(link)
      let jImp = if first: jointImp1 else: T(0)
      let mu = jImp - dot(S, Y)
      art.impMu1[cur] = mu
      Yparent = Y + art.U1[cur] * (mu / art.D1[cur])
    of ajSpherical:
      let jImp = if first: jointImp3 else: zeroVec3[T]()
      let mu3 = jImp - Y.ang
      art.impMu3[cur] = mu3
      let dInvMu = art.D3inv[cur] * mu3
      Yparent = Y + art.U3[cur][0] * dInvMu.x + art.U3[cur][1] * dInvMu.y + art.U3[cur][2] * dInvMu.z

    if p >= 0:
      art.fImp[p] = applyForceInv(art.xParent[cur], Yparent)
    first = false
    cur = p
  chainLen

proc querySpatialImpulseResponse*[T: SomeFloat](
  art: var Articulation[T];
  linkIdx: int;
  fLink: SpatialVec[T];
): SpatialVec[T] =
  ## O(depth) query: returns spatial velocity delta `dV[linkIdx]` caused by
  ## spatial impulse `fLink` applied to `linkIdx` (reuses Pass 2 cached factors).
  let chainLen = propagateUpSingle(art, linkIdx, fLink)
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(art.impPath[k])
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      dvParent = solveChol6(art.cholBase, -art.fImp[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], dvParent)
      case link.jointKind
      of ajFixed:
        dvParent = dvPrime
      of ajRevolute, ajPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        dvParent = dvPrime + jointSubspace1(link) * dqDelta
      of ajSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        dvParent = dvPrime + spatialVec(dq3, zeroVec3[T]())
  dvParent

proc queryJointInvMass1*[T: SomeFloat](art: var Articulation[T]; linkIdx: int): T =
  ## O(depth) query: returns effective inverse mass `(M^{-1})_{jj}` for 1-DOF joint `linkIdx`.
  let chainLen = propagateUpSingle(art, linkIdx, zeroSpatialVec[T](), jointImp1 = T(1))
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(art.impPath[k])
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      dvParent = solveChol6(art.cholBase, -art.fImp[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], dvParent)
      case link.jointKind
      of ajFixed:
        dvParent = dvPrime
      of ajRevolute, ajPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        if i == linkIdx: return dqDelta
        dvParent = dvPrime + jointSubspace1(link) * dqDelta
      of ajSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        dvParent = dvPrime + spatialVec(dq3, zeroVec3[T]())
  T(0)

proc queryJointInvMass3*[T: SomeFloat](
  art: var Articulation[T];
  linkIdx: int;
  jBody: Vec3[T];
): T =
  ## O(depth) query: returns effective inverse mass `jBody^T (M^{-1})_{kk} jBody`
  ## for 3-DOF spherical joint `linkIdx`.
  let chainLen = propagateUpSingle(art, linkIdx, zeroSpatialVec[T](), jointImp3 = jBody)
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(art.impPath[k])
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      dvParent = solveChol6(art.cholBase, -art.fImp[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], dvParent)
      case link.jointKind
      of ajFixed:
        dvParent = dvPrime
      of ajRevolute, ajPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        dvParent = dvPrime + jointSubspace1(link) * dqDelta
      of ajSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        if i == linkIdx: return dot(jBody, dq3)
        dvParent = dvPrime + spatialVec(dq3, zeroVec3[T]())
  T(0)

proc queryPairSpatialInvMass*[T: SomeFloat](
  art: var Articulation[T];
  linkA: int; fA: SpatialVec[T];
  linkB: int; fB: SpatialVec[T];
): T =
  ## O(n) exact cross-branch effective inverse mass for self-collision between
  ## `linkA` (wrench -fA) and `linkB` (wrench +fB) on the same articulation.
  ## Returns `(fB . dV_B) - (fA . dV_A)` (equivalently `(J_B - J_A) M^{-1} (J_B - J_A)^T`).
  let n = art.links.len
  for i in 0 ..< n:
    art.fImp[i] = zeroSpatialVec[T]()
  art.fImp[linkA] = art.fImp[linkA] + fA
  art.fImp[linkB] = art.fImp[linkB] - fB
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase: break
    let Y = art.fImp[i]
    var Yp = Y
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let mu = -dot(jointSubspace1(link), Y)
      art.impMu1[i] = mu
      Yp = Y + art.U1[i] * (mu / art.D1[i])
    of ajSpherical:
      let mu3 = -Y.ang
      art.impMu3[i] = mu3
      let dInvMu = art.D3inv[i] * mu3
      Yp = Y + art.U3[i][0] * dInvMu.x + art.U3[i][1] * dInvMu.y + art.U3[i][2] * dInvMu.z
    if link.parent >= 0:
      let p = int(link.parent)
      art.fImp[p] = art.fImp[p] + applyForceInv(art.xParent[i], Yp)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      art.dV[0] = solveChol6(art.cholBase, -art.fImp[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], art.dV[link.parent])
      case link.jointKind
      of ajFixed: art.dV[i] = dvPrime
      of ajRevolute, ajPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        art.dV[i] = dvPrime + jointSubspace1(link) * dqDelta
      of ajSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        art.dV[i] = dvPrime + spatialVec(dq3, zeroVec3[T]())
  dot(fB, art.dV[linkB]) - dot(fA, art.dV[linkA])

proc applyImpulseInternal[T: SomeFloat](
  art: var Articulation[T];
  linkIdx: int;
  fLink: SpatialVec[T];
  jointImp1: T;
  jointImp3: Vec3[T];
) =
  discard propagateUpSingle(art, linkIdx, fLink, jointImp1, jointImp3)
  let stamp = art.curStamp
  let n = art.links.len
  for i in 0 ..< n:
    let link = art.links[i]
    let onChain = (art.impStamp[i] == stamp)
    if i == 0 and art.floatingBase:
      let dv0 = if onChain: solveChol6(art.cholBase, -art.fImp[0]) else: zeroSpatialVec[T]()
      art.dV[0] = dv0
      art.baseVel = art.baseVel + dv0
      art.v[0] = art.baseVel
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], art.dV[link.parent])
      case link.jointKind
      of ajFixed:
        art.dV[i] = dvPrime
        art.v[i] = art.v[i] + dvPrime
      of ajRevolute, ajPrismatic:
        let vOff = art.vOffset[i]
        let mu = if onChain: art.impMu1[i] else: T(0)
        let dqDelta = (mu - dot(art.U1[i], dvPrime)) / art.D1[i]
        art.dq[vOff] += dqDelta
        let dv = dvPrime + jointSubspace1(link) * dqDelta
        art.dV[i] = dv
        art.v[i] = art.v[i] + dv
      of ajSpherical:
        let vOff = art.vOffset[i]
        let mu3 = if onChain: art.impMu3[i] else: zeroVec3[T]()
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (mu3 - uDot)
        art.dq[vOff] += dq3.x
        art.dq[vOff + 1] += dq3.y
        art.dq[vOff + 2] += dq3.z
        let dv = dvPrime + spatialVec(dq3, zeroVec3[T]())
        art.dV[i] = dv
        art.v[i] = art.v[i] + dv

proc applyImpulseFullTree*[T: SomeFloat](
  art: var Articulation[T];
  linkIdx: int;
  fLink: SpatialVec[T];
) =
  ## O(n) exact impulse propagation updating `baseVel`, `dq`, and `v[0..<n]`
  ## for a spatial impulse `fLink` applied to `linkIdx`.
  applyImpulseInternal(art, linkIdx, fLink, T(0), zeroVec3[T]())

proc applyJointImpulse1*[T: SomeFloat](
  art: var Articulation[T];
  linkIdx: int;
  jScalar: T;
) =
  ## O(n) exact impulse propagation for a scalar generalized impulse on 1-DOF joint `linkIdx`.
  applyImpulseInternal(art, linkIdx, zeroSpatialVec[T](), jScalar, zeroVec3[T]())

proc applyJointImpulse3*[T: SomeFloat](
  art: var Articulation[T];
  linkIdx: int;
  jBody: Vec3[T];
) =
  ## O(n) exact impulse propagation for a 3D body-frame angular impulse on spherical joint `linkIdx`.
  applyImpulseInternal(art, linkIdx, zeroSpatialVec[T](), T(0), jBody)

# ---------------------------------------------------------------------------
# Thread-Safe Exact 6x6 Spatial Inverse Inertia K_L & Cross-Link K_{b,a}
# ---------------------------------------------------------------------------

type
  Mat6*[T: SomeFloat] = array[6, array[6, T]]

func spatialToArr[T: SomeFloat](v: SpatialVec[T]): array[6, T] {.inline.} =
  [v.ang.x, v.ang.y, v.ang.z, v.lin.x, v.lin.y, v.lin.z]

func arrToSpatial[T: SomeFloat](a: array[6, T]): SpatialVec[T] {.inline.} =
  spatialVec(vec3(a[0], a[1], a[2]), vec3(a[3], a[4], a[5]))

func basisSpatial[T: SomeFloat](axis: int): SpatialVec[T] {.inline.} =
  var a: array[6, T]
  a[axis] = T(1)
  arrToSpatial(a)

func mulMat6Vec*[T: SomeFloat](m: Mat6[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## Multiplies a 6x6 spatial matrix by a spatial vector `[ang, lin]`.
  let x = spatialToArr(v)
  var y: array[6, T]
  for r in 0 ..< 6:
    var s = T(0)
    for c in 0 ..< 6:
      s += m[r][c] * x[c]
    y[r] = s
  arrToSpatial(y)

func quadFormMat6*[T: SomeFloat](m: Mat6[T]; v: SpatialVec[T]): T {.inline.} =
  ## Evaluates the quadratic form `v^T * m * v`.
  let x = spatialToArr(v)
  var total = T(0)
  for r in 0 ..< 6:
    var s = T(0)
    for c in 0 ..< 6:
      s += m[r][c] * x[c]
    total += x[r] * s
  total

func crossQuadFormMat6*[T: SomeFloat](m: Mat6[T]; u, v: SpatialVec[T]): T {.inline.} =
  ## Evaluates the bilinear form `u^T * m * v`.
  let xu = spatialToArr(u)
  let xv = spatialToArr(v)
  var total = T(0)
  for r in 0 ..< 6:
    var s = T(0)
    for c in 0 ..< 6:
      s += m[r][c] * xv[c]
    total += xu[r] * s
  total

proc queryFullTreeImpulseResponse*[T: SomeFloat](
  art: var Articulation[T];
  srcLink: int;
  fLink: SpatialVec[T];
  outDv: var seq[SpatialVec[T]];
) =
  ## Exact O(n) single upward+downward sweep computing `outDv[0..<n]` for all links
  ## caused by spatial impulse `fLink` on `srcLink`, using cached ABA Pass 2 factors.
  ## Zero steady-state allocations when `outDv` is pre-sized to `art.links.len`.
  let n = art.links.len
  if outDv.len < n:
    outDv.setLen(n)
  for i in 0 ..< n:
    art.fImp[i] = zeroSpatialVec[T]()
    art.impMu1[i] = T(0)
    art.impMu3[i] = zeroVec3[T]()
  var cur = srcLink
  var first = true
  while cur >= 0:
    let link = art.links[cur]
    let Y = if first: -fLink else: art.fImp[cur]
    if first:
      art.fImp[cur] = Y
    let p = int(link.parent)
    if cur == 0 and art.floatingBase:
      break
    var Yparent = Y
    case link.jointKind
    of ajFixed:
      discard
    of ajRevolute, ajPrismatic:
      let S = jointSubspace1(link)
      let mu = -dot(S, Y)
      art.impMu1[cur] = mu
      Yparent = Y + art.U1[cur] * (mu / art.D1[cur])
    of ajSpherical:
      let mu3 = -Y.ang
      art.impMu3[cur] = mu3
      let dInvMu = art.D3inv[cur] * mu3
      Yparent = Y + art.U3[cur][0] * dInvMu.x + art.U3[cur][1] * dInvMu.y + art.U3[cur][2] * dInvMu.z
    if p >= 0:
      art.fImp[p] = applyForceInv(art.xParent[cur], Yparent)
    first = false
    cur = p

  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      outDv[0] = solveChol6(art.cholBase, -art.fImp[0])
    else:
      let p = int(link.parent)
      let dvPrime = if p < 0: zeroSpatialVec[T]() else: applyMotion(art.xParent[i], outDv[p])
      case link.jointKind
      of ajFixed:
        outDv[i] = dvPrime
      of ajRevolute, ajPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        outDv[i] = dvPrime + jointSubspace1(link) * dqDelta
      of ajSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        outDv[i] = dvPrime + spatialVec(dq3, zeroVec3[T]())

proc precomputeSpatialInvInertia*[T: SomeFloat](
  art: var Articulation[T];
  kDiag: var seq[Mat6[T]];
  kFull: var seq[Mat6[T]];
  dvBuf: var seq[SpatialVec[T]];
  computeCrossLinks: bool = true;
) =
  ## Precomputes exact 6x6 per-link spatial inverse inertia `kDiag[a]` (and optional
  ## full `L x L` cross-link block matrix `kFull[b * n + a]` where `dV[b] = K_{b,a} * f_a`)
  ## from cached ABA Pass 2 factors. Result is 100% read-only for thread-safe parallel
  ## Pass A fluid coupling. Zero steady-state allocations when buffers are pre-sized.
  let n = art.links.len
  if kDiag.len < n:
    kDiag.setLen(n)
  if dvBuf.len < n:
    dvBuf.setLen(n)
  if computeCrossLinks:
    if kFull.len < n * n:
      kFull.setLen(n * n)
    for a in 0 ..< n:
      for col in 0 ..< 6:
        queryFullTreeImpulseResponse(art, a, basisSpatial[T](col), dvBuf)
        for b in 0 ..< n:
          let vArr = spatialToArr(dvBuf[b])
          for r in 0 ..< 6:
            kFull[b * n + a][r][col] = vArr[r]
            if a == b:
              kDiag[a][r][col] = vArr[r]
  else:
    for a in 0 ..< n:
      for col in 0 ..< 6:
        let dv = querySpatialImpulseResponse(art, a, basisSpatial[T](col))
        let vArr = spatialToArr(dv)
        for r in 0 ..< 6:
          kDiag[a][r][col] = vArr[r]

# ---------------------------------------------------------------------------
# 3-DOF Spherical Swing-Twist Limit Evaluation (reusing Cartograph widget)
# ---------------------------------------------------------------------------

func evalSphericalLimits*[T: SomeFloat](
  qi: Quat[T];
  lim: ArtLimitConfig[T];
  margin: T = T(0.05);
): ArtSphericalLimitEval[T] =
  ## Evaluates elliptical swing-cone and axial twist limits for a spherical joint
  ## quaternion `qi` using Cartograph's `universal-swing-twist3d-nim` widget,
  ## returning exact child-body-frame angular Jacobians `jBody`.
  let qn = normalize(qi)
  let dec = swingTwistDecompose(stQuat(qn.x, qn.y, qn.z, qn.w))
  result.nearSingularity = dec.nearSingularity
  if dec.nearSingularity:
    return

  if lim.swingLimitY > T(0) and lim.swingLimitZ > T(0):
    let sw = swingEllipseLimit(dec.swing, lim.swingLimitY, lim.swingLimitZ)
    if not sw.nearSingularity and sw.scale > eps[T]() and sw.violation > -margin:
      let jA = vec3(sw.axisLocal.x, sw.axisLocal.y, sw.axisLocal.z) * sw.scale
      result.swingActive = true
      result.swingViolation = sw.violation
      # Positive violation means outside cone; jBody points inward (-dC/dw_body)
      result.swingJBody = -rotate(conj(qn), jA)

  if lim.twistUpper > lim.twistLower:
    let (_, twAng) = swingTwistAngles(dec.swing, dec.twist)
    result.twistAngle = twAng
    let tw = twistLimitJacobian(dec.swing)
    if tw.active and not tw.nearSingularity:
      let jA = vec3(tw.axisLocal.x, tw.axisLocal.y, tw.axisLocal.z) * tw.scale
      result.twistJBody = rotate(conj(qn), jA)
      if twAng < lim.twistLower + margin:
        result.twistLowerActive = true
      elif twAng > lim.twistUpper - margin:
        result.twistUpperActive = true

# ---------------------------------------------------------------------------
# Diagnostics & Canonical Deterministic Hashing
# ---------------------------------------------------------------------------

proc computeEnergyAndMomentum*[T: SomeFloat](
  art: var Articulation[T];
  gravity: Vec3[T];
): ArtEnergyMomentum[T] =
  ## Computes total kinetic energy, gravitational potential energy, world linear
  ## momentum, and world angular momentum about the world origin.
  art.forwardKinematics()
  for i in 0 ..< art.links.len:
    let Ii = art.linkInertia[i]
    let vi = art.v[i]
    let hBody = Ii * vi
    result.ke += T(0.5) * dot(vi, hBody)
    let X = art.xWorld[i]
    let comW = X.r + transpose(X.E) * art.links[i].com
    result.pe -= art.links[i].mass * dot(gravity, comW)
    let hWorld = applyForceInv(X, hBody)
    result.linearMomentum = result.linearMomentum + hWorld.lin
    result.angularMomentum = result.angularMomentum + hWorld.ang

proc hashArticulation*[T: SomeFloat](h: var StateHasher; art: Articulation[T]) =
  ## Canonical FNV-1a state hash of an articulation's generalized pose & velocities.
  h.updateUint64(if art.alive: 1'u64 else: 0'u64)
  h.updateUint64(if art.floatingBase: 1'u64 else: 0'u64)
  h.update(art.basePos)
  h.update(art.baseRot)
  h.update(art.baseVel.ang)
  h.update(art.baseVel.lin)
  h.updateUint64(uint64(art.q.len))
  for v in art.q:
    h.update(v)
  h.updateUint64(uint64(art.dq.len))
  for v in art.dq:
    h.update(v)
