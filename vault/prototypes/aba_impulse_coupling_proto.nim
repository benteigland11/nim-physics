## Cycle 45 (Slot 1) Prototype:
## O(d)/O(n) Featherstone Impulse Propagation, Spherical Swing-Twist Limits (Cartograph),
## and TGS_Soft Articulation <-> Static / Maximal-Rigid-Body Coupling.

import std/[math, times, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat]
import ../../cg/universal_swing_twist3d_nim/src/swing_twist3d_lib

# ---------------------------------------------------------------------------
# 1. 6D Plucker Spatial Algebra (from Cycle 44)
# ---------------------------------------------------------------------------

type
  SpatialVec*[T: SomeFloat] = object
    ang*: Vec3[T]
    lin*: Vec3[T]

  SpatialTransform*[T: SomeFloat] = object
    E*: Mat3[T]
    r*: Vec3[T]

  SpatialInertia*[T: SomeFloat] = object
    I*: Mat3[T]
    H*: Mat3[T]
    M*: Mat3[T]

func zeroSpatialVec*[T: SomeFloat](): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: zeroVec3[T](), lin: zeroVec3[T]())

func spatialVec*[T: SomeFloat](ang, lin: Vec3[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: ang, lin: lin)

func `+`*[T: SomeFloat](a, b: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: a.ang + b.ang, lin: a.lin + b.lin)

func `-`*[T: SomeFloat](a, b: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: a.ang - b.ang, lin: a.lin - b.lin)

func `-`*[T: SomeFloat](a: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: -a.ang, lin: -a.lin)

func `*`*[T: SomeFloat](a: SpatialVec[T]; s: T): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: a.ang * s, lin: a.lin * s)

func dot*[T: SomeFloat](a, b: SpatialVec[T]): T {.inline.} =
  dot(a.ang, b.ang) + dot(a.lin, b.lin)

func skew*[T: SomeFloat](v: Vec3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(
    vec3(T(0), v.z, -v.y),
    vec3(-v.z, T(0), v.x),
    vec3(v.y, -v.x, T(0)),
  )

func `+`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(a.cols[0] + b.cols[0], a.cols[1] + b.cols[1], a.cols[2] + b.cols[2])

func `-`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(a.cols[0] - b.cols[0], a.cols[1] - b.cols[1], a.cols[2] - b.cols[2])

func `*`*[T: SomeFloat](m: Mat3[T]; s: T): Mat3[T] {.inline.} =
  mat3FromColumns(m.cols[0] * s, m.cols[1] * s, m.cols[2] * s)

func outer*[T: SomeFloat](a, b: Vec3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(a * b.x, a * b.y, a * b.z)

func identitySpatialTransform*[T: SomeFloat](): SpatialTransform[T] {.inline.} =
  SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]())

func compose*[T: SomeFloat](xCB, xBA: SpatialTransform[T]): SpatialTransform[T] {.inline.} =
  SpatialTransform[T](
    E: xCB.E * xBA.E,
    r: xBA.r + transpose(xBA.E) * xCB.r,
  )

func applyMotion*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](
    ang: X.E * v.ang,
    lin: X.E * (v.lin - cross(X.r, v.ang)),
  )

func applyForceInv*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  let fA = transpose(X.E) * f.lin
  SpatialVec[T](
    ang: transpose(X.E) * f.ang + cross(X.r, fA),
    lin: fA,
  )

func crossMotion*[T: SomeFloat](v1, v2: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](
    ang: cross(v1.ang, v2.ang),
    lin: cross(v1.ang, v2.lin) + cross(v1.lin, v2.ang),
  )

func crossForce*[T: SomeFloat](v, f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](
    ang: cross(v.ang, f.ang) + cross(v.lin, f.lin),
    lin: cross(v.ang, f.lin),
  )

func rigidSpatialInertia*[T: SomeFloat](mass: T; com: Vec3[T]; inertiaAtCom: Mat3[T]): SpatialInertia[T] {.inline.} =
  let cx = skew(com)
  let h = cx * mass
  let io = inertiaAtCom + cx * transpose(cx) * mass
  let mMat = mat3FromColumns(
    vec3(mass, T(0), T(0)),
    vec3(T(0), mass, T(0)),
    vec3(T(0), T(0), mass),
  )
  SpatialInertia[T](I: io, H: h, M: mMat)

func `+`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.} =
  SpatialInertia[T](I: a.I + b.I, H: a.H + b.H, M: a.M + b.M)

func `-`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.} =
  SpatialInertia[T](I: a.I - b.I, H: a.H - b.H, M: a.M - b.M)

func `*`*[T: SomeFloat](Ia: SpatialInertia[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](
    ang: Ia.I * v.ang + Ia.H * v.lin,
    lin: transpose(Ia.H) * v.ang + Ia.M * v.lin,
  )

func transformInertiaToParent*[T: SomeFloat](X: SpatialTransform[T]; Ib: SpatialInertia[T]): SpatialInertia[T] {.inline.} =
  let Et = transpose(X.E)
  let Ma = Et * Ib.M * X.E
  let Ha = Et * Ib.H * X.E
  let Ia = Et * Ib.I * X.E
  let rx = skew(X.r)
  let rxMa = rx * Ma
  let Hp = Ha + rxMa
  let rxHat = rx * transpose(Ha)
  let Ip = Ia + rxHat + transpose(rxHat) - rxMa * rx
  SpatialInertia[T](I: Ip, H: Hp, M: Ma)

func solveSpd3*[T: SomeFloat](A: Mat3[T]; b: Vec3[T]): Vec3[T] {.inline.} =
  let a00 = A.cols[0].x; let a10 = A.cols[0].y; let a20 = A.cols[0].z
  let a11 = A.cols[1].y; let a21 = A.cols[1].z; let a22 = A.cols[2].z
  let l00 = sqrt(max(a00, eps[T]()))
  let l10 = a10 / l00
  let l20 = a20 / l00
  let l11 = sqrt(max(a11 - l10 * l10, eps[T]()))
  let l21 = (a21 - l20 * l10) / l11
  let l22 = sqrt(max(a22 - l20 * l20 - l21 * l21, eps[T]()))
  let y0 = b.x / l00
  let y1 = (b.y - l10 * y0) / l11
  let y2 = (b.z - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) / l11
  let x0 = (y0 - l10 * x1 - l20 * x2) / l00
  vec3(x0, x1, x2)

func invSpd3*[T: SomeFloat](A: Mat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(
    solveSpd3(A, vec3(T(1), T(0), T(0))),
    solveSpd3(A, vec3(T(0), T(1), T(0))),
    solveSpd3(A, vec3(T(0), T(0), T(1))),
  )

type
  Cholesky6*[T: SomeFloat] = object
    L*: array[6, array[6, T]]

func factorSpd6*[T: SomeFloat](Ia: SpatialInertia[T]): Cholesky6[T] =
  var a: array[6, array[6, T]]
  for j in 0 .. 2:
    a[0][j] = Ia.I.cols[j].x; a[1][j] = Ia.I.cols[j].y; a[2][j] = Ia.I.cols[j].z
    a[0][j+3] = Ia.H.cols[j].x; a[1][j+3] = Ia.H.cols[j].y; a[2][j+3] = Ia.H.cols[j].z
    a[3][j+3] = Ia.M.cols[j].x; a[4][j+3] = Ia.M.cols[j].y; a[5][j+3] = Ia.M.cols[j].z
  for i in 0 .. 2:
    for j in 0 .. 2:
      a[i+3][j] = a[j][i+3]
  for i in 0 .. 5:
    for j in 0 .. i:
      var s = a[i][j]
      for k in 0 ..< j:
        s -= result.L[i][k] * result.L[j][k]
      if i == j:
        result.L[i][j] = sqrt(max(s, eps[T]()))
      else:
        result.L[i][j] = s / result.L[j][j]

func solveChol6*[T: SomeFloat](c: Cholesky6[T]; b: SpatialVec[T]): SpatialVec[T] {.inline.} =
  let rhs = [b.ang.x, b.ang.y, b.ang.z, b.lin.x, b.lin.y, b.lin.z]
  var y: array[6, T]
  for i in 0 .. 5:
    var s = rhs[i]
    for k in 0 ..< i:
      s -= c.L[i][k] * y[k]
    y[i] = s / c.L[i][i]
  var x: array[6, T]
  for i in countdown(5, 0):
    var s = y[i]
    for k in i+1 .. 5:
      s -= c.L[k][i] * x[k]
    x[i] = s / c.L[i][i]
  SpatialVec[T](ang: vec3(x[0], x[1], x[2]), lin: vec3(x[3], x[4], x[5]))

func expQuat*[T: SomeFloat](omegaDt: Vec3[T]): Quat[T] {.inline.} =
  let theta = length(omegaDt)
  if theta < eps[T]():
    return normalize(quat(omegaDt.x * T(0.5), omegaDt.y * T(0.5), omegaDt.z * T(0.5), T(1)))
  let half = theta * T(0.5)
  let s = sin(half) / theta
  quat(omegaDt.x * s, omegaDt.y * s, omegaDt.z * s, cos(half))

# ---------------------------------------------------------------------------
# 2. Articulation Data Structures + Pre-Allocated Impulse Scratch
# ---------------------------------------------------------------------------

type
  ArtJointKind* = enum
    ajkFixed
    ajkRevolute
    ajkPrismatic
    ajkSpherical

  ArtLink*[T: SomeFloat] = object
    parent*: int
    jointKind*: ArtJointKind
    axis*: Vec3[T]
    xTree*: SpatialTransform[T]
    inertia*: SpatialInertia[T]
    mass*: T
    com*: Vec3[T]
    armature*: T
    damping*: T
    stiffness*: T
    qTarget*: T
    hasLimit*: bool
    qMin*, qMax*: T
    hasSwingLimit*: bool
    swingLimitY*, swingLimitZ*: T
    hasTwistLimit*: bool
    twistMin*, twistMax*: T
    qIdx*: int
    vIdx*: int
    dof*: int

  Articulation*[T: SomeFloat] = object
    floatingBase*: bool
    links*: seq[ArtLink[T]]
    q*: seq[T]
    dq*: seq[T]
    tau*: seq[T]
    basePos*: Vec3[T]
    baseRot*: Quat[T]
    baseVel*: SpatialVec[T]
    xUp*: seq[SpatialTransform[T]]
    xWorld*: seq[SpatialTransform[T]]
    v*: seq[SpatialVec[T]]
    c*: seq[SpatialVec[T]]
    a*: seq[SpatialVec[T]]
    IA*: seq[SpatialInertia[T]]
    pA*: seq[SpatialVec[T]]
    U1*: seq[SpatialVec[T]]
    D1*: seq[T]
    u1*: seq[T]
    U3*: seq[array[3, SpatialVec[T]]]
    D3inv*: seq[Mat3[T]]
    u3*: seq[Vec3[T]]
    cholBase*: Cholesky6[T]
    impY*: seq[SpatialVec[T]]
    impMu1*: seq[T]
    impMu3*: seq[Vec3[T]]
    impDv*: seq[SpatialVec[T]]
    impChain*: seq[int32]
    impStamp*: seq[uint32]
    curStamp*: uint32
    ddqScratch*: seq[T]

func initArticulation*[T: SomeFloat](floatingBase: bool): Articulation[T] =
  result.floatingBase = floatingBase
  result.basePos = zeroVec3[T]()
  result.baseRot = identityQuat[T]()
  result.baseVel = zeroSpatialVec[T]()

proc addLink*[T: SomeFloat](art: var Articulation[T]; parent: int; kind: ArtJointKind;
                             axis: Vec3[T]; xTree: SpatialTransform[T];
                             mass: T; com: Vec3[T]; inertiaAtCom: Mat3[T];
                             armature = T(0); damping = T(0); stiffness = T(0); qTarget = T(0)): int =
  let idx = art.links.len
  let dof = case kind
    of ajkFixed: 0
    of ajkRevolute, ajkPrismatic: 1
    of ajkSpherical: 3
  let qIdx = art.q.len
  let vIdx = art.dq.len
  case kind
  of ajkFixed: discard
  of ajkRevolute, ajkPrismatic:
    art.q.add(T(0)); art.dq.add(T(0)); art.tau.add(T(0))
  of ajkSpherical:
    art.q.add([T(0), T(0), T(0), T(1)])
    art.dq.add([T(0), T(0), T(0)])
    art.tau.add([T(0), T(0), T(0)])

  art.links.add(ArtLink[T](
    parent: parent, jointKind: kind,
    axis: if dof == 1: normalize(axis) else: vec3(T(0), T(0), T(1)),
    xTree: xTree, inertia: rigidSpatialInertia(mass, com, inertiaAtCom),
    mass: mass, com: com, armature: armature, damping: damping,
    stiffness: stiffness, qTarget: qTarget,
    qIdx: qIdx, vIdx: vIdx, dof: dof,
  ))
  let n = art.links.len
  art.xUp.setLen(n); art.xWorld.setLen(n)
  art.v.setLen(n); art.c.setLen(n); art.a.setLen(n)
  art.IA.setLen(n); art.pA.setLen(n)
  art.U1.setLen(n); art.D1.setLen(n); art.u1.setLen(n)
  art.U3.setLen(n); art.D3inv.setLen(n); art.u3.setLen(n)
  art.impY.setLen(n); art.impMu1.setLen(n); art.impMu3.setLen(n)
  art.impDv.setLen(n); art.impChain.setLen(n); art.impStamp.setLen(n)
  art.ddqScratch.setLen(art.dq.len)
  idx

func jointTransform*[T: SomeFloat](link: ArtLink[T]; q: openArray[T]): SpatialTransform[T] {.inline.} =
  case link.jointKind
  of ajkFixed: identitySpatialTransform[T]()
  of ajkRevolute:
    SpatialTransform[T](E: toMat3(quatFromAxisAngle(link.axis, -q[link.qIdx])), r: zeroVec3[T]())
  of ajkPrismatic:
    SpatialTransform[T](E: identity3[T](), r: link.axis * q[link.qIdx])
  of ajkSpherical:
    let qi = normalize(quat(q[link.qIdx], q[link.qIdx+1], q[link.qIdx+2], q[link.qIdx+3]))
    SpatialTransform[T](E: toMat3(conj(qi)), r: zeroVec3[T]())

func jointSubspace1*[T: SomeFloat](link: ArtLink[T]): SpatialVec[T] {.inline.} =
  case link.jointKind
  of ajkRevolute: spatialVec(link.axis, zeroVec3[T]())
  of ajkPrismatic: spatialVec(zeroVec3[T](), link.axis)
  else: zeroSpatialVec[T]()

proc computeAba*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T];
                                baseAcc: var SpatialVec[T];
                                dtImplicit = T(0)) =
  let n = art.links.len
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let e0W = toMat3(conj(art.baseRot))
      art.xUp[0] = SpatialTransform[T](E: e0W, r: art.basePos)
      art.xWorld[0] = art.xUp[0]
      art.v[0] = art.baseVel
      art.c[0] = zeroSpatialVec[T]()
    else:
      let xJ = jointTransform(link, art.q)
      art.xUp[i] = compose(xJ, link.xTree)
      if link.parent < 0: art.xWorld[i] = art.xUp[i]
      else: art.xWorld[i] = compose(art.xUp[i], art.xWorld[link.parent])

      var vJ = zeroSpatialVec[T]()
      case link.jointKind
      of ajkFixed: discard
      of ajkRevolute: vJ = spatialVec(link.axis * art.dq[link.vIdx], zeroVec3[T]())
      of ajkPrismatic: vJ = spatialVec(zeroVec3[T](), link.axis * art.dq[link.vIdx])
      of ajkSpherical:
        vJ = spatialVec(vec3(art.dq[link.vIdx], art.dq[link.vIdx+1], art.dq[link.vIdx+2]), zeroVec3[T]())

      if link.parent < 0:
        art.v[i] = vJ
        art.c[i] = zeroSpatialVec[T]()
      else:
        let vParent = applyMotion(art.xUp[i], art.v[link.parent])
        art.v[i] = vParent + vJ
        art.c[i] = crossMotion(art.v[i], vJ)

    art.IA[i] = link.inertia
    art.pA[i] = crossForce(art.v[i], link.inertia * art.v[i])

  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      art.cholBase = factorSpd6(art.IA[0])
      break

    var IaParent = art.IA[i]
    var paParent = art.pA[i]

    case link.jointKind
    of ajkFixed:
      paParent = art.pA[i] + art.IA[i] * art.c[i]
    of ajkRevolute, ajkPrismatic:
      let S = jointSubspace1(link)
      let U = art.IA[i] * S
      let qv = art.q[link.qIdx]
      let dqv = art.dq[link.vIdx]
      var tauEff = art.tau[link.vIdx] - link.damping * dqv - link.stiffness * (qv - link.qTarget)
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
    of ajkSpherical:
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
      let dq3 = vec3(art.dq[link.vIdx], art.dq[link.vIdx+1], art.dq[link.vIdx+2])
      let tau3 = vec3(art.tau[link.vIdx], art.tau[link.vIdx+1], art.tau[link.vIdx+2]) - dq3 * link.damping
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
      art.IA[link.parent] = art.IA[link.parent] + transformInertiaToParent(art.xUp[i], IaParent)
      art.pA[link.parent] = art.pA[link.parent] + applyForceInv(art.xUp[i], paParent)

  let aGravBase = spatialVec(zeroVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let a0Eff = solveChol6(art.cholBase, -art.pA[0])
      art.a[0] = a0Eff
      let gIn0 = art.xWorld[0].E * gravity
      baseAcc = spatialVec(a0Eff.ang, a0Eff.lin + gIn0)
    else:
      let aParent = if link.parent < 0: aGravBase else: art.a[link.parent]
      let aPrime = applyMotion(art.xUp[i], aParent) + art.c[i]
      case link.jointKind
      of ajkFixed:
        art.a[i] = aPrime
      of ajkRevolute, ajkPrismatic:
        let qdd = (art.u1[i] - dot(art.U1[i], aPrime)) / art.D1[i]
        art.ddqScratch[link.vIdx] = qdd
        art.a[i] = aPrime + jointSubspace1(link) * qdd
      of ajkSpherical:
        let uDotA = vec3(
          dot(art.U3[i][0], aPrime),
          dot(art.U3[i][1], aPrime),
          dot(art.U3[i][2], aPrime),
        )
        let qdd3 = art.D3inv[i] * (art.u3[i] - uDotA)
        art.ddqScratch[link.vIdx] = qdd3.x
        art.ddqScratch[link.vIdx+1] = qdd3.y
        art.ddqScratch[link.vIdx+2] = qdd3.z
        art.a[i] = aPrime + spatialVec(qdd3, zeroVec3[T]())

proc recomputeLinkVelocities*[T: SomeFloat](art: var Articulation[T]) =
  for i in 0 ..< art.links.len:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      art.v[0] = art.baseVel
    else:
      var vJ = zeroSpatialVec[T]()
      case link.jointKind
      of ajkFixed: discard
      of ajkRevolute: vJ = spatialVec(link.axis * art.dq[link.vIdx], zeroVec3[T]())
      of ajkPrismatic: vJ = spatialVec(zeroVec3[T](), link.axis * art.dq[link.vIdx])
      of ajkSpherical:
        vJ = spatialVec(vec3(art.dq[link.vIdx], art.dq[link.vIdx+1], art.dq[link.vIdx+2]), zeroVec3[T]())
      if link.parent < 0: art.v[i] = vJ
      else: art.v[i] = applyMotion(art.xUp[i], art.v[link.parent]) + vJ

# ---------------------------------------------------------------------------
# 3. O(d) / O(n) Featherstone Impulse Propagation (Mirtich 1996 / Bullet / PhysX)
# ---------------------------------------------------------------------------

proc nextStamp[T: SomeFloat](art: var Articulation[T]): uint32 {.inline.} =
  inc art.curStamp
  if art.curStamp == 0'u32:
    for i in 0 ..< art.impStamp.len: art.impStamp[i] = 0'u32
    art.curStamp = 1'u32
  art.curStamp

func worldPointWrenchInLink*[T: SomeFloat](art: Articulation[T]; linkIdx: int;
                                            worldPoint, worldDir: Vec3[T]): SpatialVec[T] {.inline.} =
  let X = art.xWorld[linkIdx]
  let fLink = X.E * worldDir
  let rLink = X.E * (worldPoint - X.r)
  spatialVec(cross(rLink, fLink), fLink)

func worldPointVelocity*[T: SomeFloat](art: Articulation[T]; linkIdx: int; worldPoint: Vec3[T]): Vec3[T] {.inline.} =
  let X = art.xWorld[linkIdx]
  let rLink = X.E * (worldPoint - X.r)
  let vPtLink = art.v[linkIdx].lin + cross(art.v[linkIdx].ang, rLink)
  transpose(X.E) * vPtLink

proc propagateUpSingle*[T: SomeFloat](art: var Articulation[T]; linkIdx: int;
                                       wrenchLink: SpatialVec[T];
                                       jointImp1: T = T(0);
                                       jointImp3: Vec3[T] = zeroVec3[T]()): int =
  let stamp = nextStamp(art)
  var chainLen = 0
  var cur = linkIdx
  var first = true
  while cur >= 0:
    art.impChain[chainLen] = int32(cur)
    inc chainLen
    art.impStamp[cur] = stamp
    let link = art.links[cur]
    var Y = if first: -wrenchLink else: art.impY[cur]
    if first:
      art.impY[cur] = Y
    let p = link.parent
    if cur == 0 and art.floatingBase:
      break
    var Yparent = Y
    case link.jointKind
    of ajkFixed:
      discard
    of ajkRevolute, ajkPrismatic:
      let S = jointSubspace1(link)
      let jImp = if first: jointImp1 else: T(0)
      let mu = jImp - dot(S, Y)
      art.impMu1[cur] = mu
      Yparent = Y + art.U1[cur] * (mu / art.D1[cur])
    of ajkSpherical:
      let jImp = if first: jointImp3 else: zeroVec3[T]()
      let mu3 = jImp - Y.ang
      art.impMu3[cur] = mu3
      let dInvMu = art.D3inv[cur] * mu3
      Yparent = Y + art.U3[cur][0] * dInvMu.x + art.U3[cur][1] * dInvMu.y + art.U3[cur][2] * dInvMu.z

    if p >= 0:
      art.impY[p] = applyForceInv(art.xUp[cur], Yparent)
    first = false
    cur = p
  chainLen

proc querySpatialImpulseResponse*[T: SomeFloat](art: var Articulation[T]; linkIdx: int;
                                                 wrenchLink: SpatialVec[T]): SpatialVec[T] =
  let chainLen = propagateUpSingle(art, linkIdx, wrenchLink)
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(art.impChain[k])
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      dvParent = solveChol6(art.cholBase, -art.impY[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xUp[i], dvParent)
      case link.jointKind
      of ajkFixed:
        dvParent = dvPrime
      of ajkRevolute, ajkPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        dvParent = dvPrime + jointSubspace1(link) * dqDelta
      of ajkSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        dvParent = dvPrime + spatialVec(dq3, zeroVec3[T]())
  dvParent

proc queryJointInvMass1*[T: SomeFloat](art: var Articulation[T]; linkIdx: int): T =
  let chainLen = propagateUpSingle(art, linkIdx, zeroSpatialVec[T](), jointImp1 = T(1))
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(art.impChain[k])
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      dvParent = solveChol6(art.cholBase, -art.impY[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xUp[i], dvParent)
      case link.jointKind
      of ajkFixed:
        dvParent = dvPrime
      of ajkRevolute, ajkPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        if i == linkIdx: return dqDelta
        dvParent = dvPrime + jointSubspace1(link) * dqDelta
      of ajkSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        dvParent = dvPrime + spatialVec(dq3, zeroVec3[T]())
  T(0)

proc queryJointInvMass3*[T: SomeFloat](art: var Articulation[T]; linkIdx: int; jBody: Vec3[T]): T =
  let chainLen = propagateUpSingle(art, linkIdx, zeroSpatialVec[T](), jointImp3 = jBody)
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(art.impChain[k])
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      dvParent = solveChol6(art.cholBase, -art.impY[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xUp[i], dvParent)
      case link.jointKind
      of ajkFixed:
        dvParent = dvPrime
      of ajkRevolute, ajkPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        dvParent = dvPrime + jointSubspace1(link) * dqDelta
      of ajkSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        if i == linkIdx: return dot(jBody, dq3)
        dvParent = dvPrime + spatialVec(dq3, zeroVec3[T]())
  T(0)

proc applyImpulseFullTree*[T: SomeFloat](art: var Articulation[T]; linkIdx: int;
                                          wrenchLink: SpatialVec[T];
                                          jointImp1: T = T(0);
                                          jointImp3: Vec3[T] = zeroVec3[T]()) =
  discard propagateUpSingle(art, linkIdx, wrenchLink, jointImp1, jointImp3)
  let stamp = art.curStamp
  let n = art.links.len
  for i in 0 ..< n:
    let link = art.links[i]
    let onChain = (art.impStamp[i] == stamp)
    if i == 0 and art.floatingBase:
      let dv0 = if onChain: solveChol6(art.cholBase, -art.impY[0]) else: zeroSpatialVec[T]()
      art.impDv[0] = dv0
      art.baseVel = art.baseVel + dv0
      art.v[0] = art.baseVel
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xUp[i], art.impDv[link.parent])
      case link.jointKind
      of ajkFixed:
        art.impDv[i] = dvPrime
        art.v[i] = art.v[i] + dvPrime
      of ajkRevolute, ajkPrismatic:
        let mu = if onChain: art.impMu1[i] else: T(0)
        let dqDelta = (mu - dot(art.U1[i], dvPrime)) / art.D1[i]
        art.dq[link.vIdx] += dqDelta
        let dv = dvPrime + jointSubspace1(link) * dqDelta
        art.impDv[i] = dv
        art.v[i] = art.v[i] + dv
      of ajkSpherical:
        let mu3 = if onChain: art.impMu3[i] else: zeroVec3[T]()
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (mu3 - uDot)
        art.dq[link.vIdx] += dq3.x
        art.dq[link.vIdx+1] += dq3.y
        art.dq[link.vIdx+2] += dq3.z
        let dv = dvPrime + spatialVec(dq3, zeroVec3[T]())
        art.impDv[i] = dv
        art.v[i] = art.v[i] + dv

proc queryPairSpatialInvMass*[T: SomeFloat](art: var Articulation[T];
                                             linkA: int; wA: SpatialVec[T];
                                             linkB: int; wB: SpatialVec[T]): T =
  let n = art.links.len
  for i in 0 ..< n:
    art.impY[i] = zeroSpatialVec[T]()
  art.impY[linkA] = art.impY[linkA] - wA
  art.impY[linkB] = art.impY[linkB] + wB
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase: break
    let Y = art.impY[i]
    var Yp = Y
    case link.jointKind
    of ajkFixed: discard
    of ajkRevolute, ajkPrismatic:
      let mu = -dot(jointSubspace1(link), Y)
      art.impMu1[i] = mu
      Yp = Y + art.U1[i] * (mu / art.D1[i])
    of ajkSpherical:
      let mu3 = -Y.ang
      art.impMu3[i] = mu3
      let dInvMu = art.D3inv[i] * mu3
      Yp = Y + art.U3[i][0] * dInvMu.x + art.U3[i][1] * dInvMu.y + art.U3[i][2] * dInvMu.z
    if link.parent >= 0:
      art.impY[link.parent] = art.impY[link.parent] + applyForceInv(art.xUp[i], Yp)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      art.impDv[0] = solveChol6(art.cholBase, -art.impY[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(art.xUp[i], art.impDv[link.parent])
      case link.jointKind
      of ajkFixed: art.impDv[i] = dvPrime
      of ajkRevolute, ajkPrismatic:
        let dqDelta = (art.impMu1[i] - dot(art.U1[i], dvPrime)) / art.D1[i]
        art.impDv[i] = dvPrime + jointSubspace1(link) * dqDelta
      of ajkSpherical:
        let uDot = vec3(
          dot(art.U3[i][0], dvPrime),
          dot(art.U3[i][1], dvPrime),
          dot(art.U3[i][2], dvPrime),
        )
        let dq3 = art.D3inv[i] * (art.impMu3[i] - uDot)
        art.impDv[i] = dvPrime + spatialVec(dq3, zeroVec3[T]())
  dot(wA, art.impDv[linkA]) - dot(wB, art.impDv[linkB])

# ---------------------------------------------------------------------------
# 4. Dense RNEA Mass Matrix M & Exact Verification (Test 1)
# ---------------------------------------------------------------------------

proc computeRneaZeroVel*[T: SomeFloat](art: var Articulation[T];
                                        ddq: openArray[T]; baseAcc: SpatialVec[T];
                                        tauOut: var seq[T]; baseForceOut: var SpatialVec[T]) =
  let n = art.links.len
  tauOut.setLen(art.dq.len)
  var f = newSeq[SpatialVec[T]](n)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      art.a[0] = baseAcc
    else:
      var aJ = zeroSpatialVec[T]()
      case link.jointKind
      of ajkFixed: discard
      of ajkRevolute: aJ = spatialVec(link.axis * ddq[link.vIdx], zeroVec3[T]())
      of ajkPrismatic: aJ = spatialVec(zeroVec3[T](), link.axis * ddq[link.vIdx])
      of ajkSpherical:
        aJ = spatialVec(vec3(ddq[link.vIdx], ddq[link.vIdx+1], ddq[link.vIdx+2]), zeroVec3[T]())
      if link.parent < 0: art.a[i] = aJ
      else: art.a[i] = applyMotion(art.xUp[i], art.a[link.parent]) + aJ
    f[i] = link.inertia * art.a[i]
  baseForceOut = zeroSpatialVec[T]()
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      baseForceOut = f[0]
      break
    case link.jointKind
    of ajkFixed: discard
    of ajkRevolute, ajkPrismatic:
      tauOut[link.vIdx] = dot(jointSubspace1(link), f[i]) + link.armature * ddq[link.vIdx]
    of ajkSpherical:
      tauOut[link.vIdx] = f[i].ang.x + link.armature * ddq[link.vIdx]
      tauOut[link.vIdx+1] = f[i].ang.y + link.armature * ddq[link.vIdx+1]
      tauOut[link.vIdx+2] = f[i].ang.z + link.armature * ddq[link.vIdx+2]
    if link.parent >= 0:
      f[link.parent] = f[link.parent] + applyForceInv(art.xUp[i], f[i])

proc invertDenseSpd[T: SomeFloat](M: seq[seq[T]]): seq[seq[T]] =
  let n = M.len
  var L = newSeq[seq[T]](n)
  for i in 0 ..< n: L[i] = newSeq[T](n)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = M[i][j]
      for k in 0 ..< j: s -= L[i][k] * L[j][k]
      if i == j: L[i][j] = sqrt(max(s, eps[T]()))
      else: L[i][j] = s / L[j][j]
  result = newSeq[seq[T]](n)
  for i in 0 ..< n: result[i] = newSeq[T](n)
  for col in 0 ..< n:
    var y = newSeq[T](n)
    for i in 0 ..< n:
      var s = if i == col: T(1) else: T(0)
      for k in 0 ..< i: s -= L[i][k] * y[k]
      y[i] = s / L[i][i]
    var x = newSeq[T](n)
    for i in countdown(n - 1, 0):
      var s = y[i]
      for k in i+1 ..< n: s -= L[k][i] * x[k]
      x[i] = s / L[i][i]
    for i in 0 ..< n: result[i][col] = x[i]

proc testExactImpulseVsDense[T: SomeFloat](floating: bool; label: string) =
  var art = initArticulation[T](floating)
  let boxI = mat3FromColumns(vec3(T(0.12), T(0), T(0)), vec3(T(0), T(0.18), T(0)), vec3(T(0), T(0), T(0.24)))
  let l0 = art.addLink(-1, if floating: ajkFixed else: ajkRevolute, vec3(T(0), T(0), T(1)),
                       identitySpatialTransform[T](), T(2.5), vec3(T(0.1), T(-0.05), T(0.02)), boxI, armature = T(0.01))
  let l1 = art.addLink(l0, ajkSpherical, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: toMat3(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(0.3))), r: vec3(T(0.5), T(0.1), T(-0.2))),
                       T(1.4), vec3(T(0.2), T(0), T(0)), boxI * T(0.6), armature = T(0.02))
  let l2 = art.addLink(l1, ajkPrismatic, vec3(T(0), T(1), T(0)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0.4), T(0.2), T(0.1))),
                       T(0.9), vec3(T(0), T(0.15), T(0)), boxI * T(0.4), armature = T(0.03))
  let l3 = art.addLink(l2, ajkRevolute, vec3(T(1), T(0), T(0)),
                       SpatialTransform[T](E: toMat3(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-0.4))), r: vec3(T(0.1), T(0.35), T(0))),
                       T(0.7), vec3(T(0), T(0), T(0.1)), boxI * T(0.3), armature = T(0.01))
  let l4 = art.addLink(l0, ajkFixed, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.3), T(0.2), T(0.15))),
                       T(1.1), vec3(T(-0.1), T(0), T(0)), boxI * T(0.5))
  let l5 = art.addLink(l4, ajkRevolute, vec3(T(0), T(1), T(0)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(-0.25), T(-0.1), T(0))),
                       T(0.8), vec3(T(-0.15), T(0), T(0)), boxI * T(0.35), armature = T(0.02))
  discard l3; discard l5

  art.basePos = vec3(T(0.3), T(1.2), T(-0.4))
  art.baseRot = normalize(quatFromAxisAngle(normalize(vec3(T(1), T(2), T(-1))), T(0.7)))
  for i in 0 ..< art.links.len:
    let lk = art.links[i]
    case lk.jointKind
    of ajkFixed: discard
    of ajkRevolute: art.q[lk.qIdx] = T(0.45) * T(i + 1)
    of ajkPrismatic: art.q[lk.qIdx] = T(0.18)
    of ajkSpherical:
      let q = normalize(quatFromAxisAngle(normalize(vec3(T(0.3), T(-0.7), T(0.5))), T(0.9)))
      art.q[lk.qIdx] = q.x; art.q[lk.qIdx+1] = q.y; art.q[lk.qIdx+2] = q.z; art.q[lk.qIdx+3] = q.w

  var baseAcc = zeroSpatialVec[T]()
  computeAba(art, vec3(T(0), T(-9.81), T(0)), baseAcc, dtImplicit = T(0))

  let baseDof = if floating: 6 else: 0
  let nv = baseDof + art.dq.len
  var M = newSeq[seq[T]](nv)
  for i in 0 ..< nv: M[i] = newSeq[T](nv)
  var ddq = newSeq[T](art.dq.len)
  var tau: seq[T]
  var bf: SpatialVec[T]
  for col in 0 ..< nv:
    for j in 0 ..< ddq.len: ddq[j] = T(0)
    var ba = zeroSpatialVec[T]()
    if col < baseDof:
      case col
      of 0: ba.ang.x = T(1)
      of 1: ba.ang.y = T(1)
      of 2: ba.ang.z = T(1)
      of 3: ba.lin.x = T(1)
      of 4: ba.lin.y = T(1)
      of 5: ba.lin.z = T(1)
      else: discard
    else:
      ddq[col - baseDof] = T(1)
    computeRneaZeroVel(art, ddq, ba, tau, bf)
    if floating:
      M[0][col] = bf.ang.x; M[1][col] = bf.ang.y; M[2][col] = bf.ang.z
      M[3][col] = bf.lin.x; M[4][col] = bf.lin.y; M[5][col] = bf.lin.z
    for j in 0 ..< tau.len: M[baseDof + j][col] = tau[j]

  let Minv = invertDenseSpd(M)

  var J = newSeq[seq[array[6, T]]](art.links.len)
  for li in 0 ..< art.links.len: J[li] = newSeq[array[6, T]](nv)
  for col in 0 ..< nv:
    art.baseVel = zeroSpatialVec[T]()
    for j in 0 ..< art.dq.len: art.dq[j] = T(0)
    if col < baseDof:
      case col
      of 0: art.baseVel.ang.x = T(1)
      of 1: art.baseVel.ang.y = T(1)
      of 2: art.baseVel.ang.z = T(1)
      of 3: art.baseVel.lin.x = T(1)
      of 4: art.baseVel.lin.y = T(1)
      of 5: art.baseVel.lin.z = T(1)
      else: discard
    else:
      art.dq[col - baseDof] = T(1)
    recomputeLinkVelocities(art)
    for li in 0 ..< art.links.len:
      J[li][col] = [art.v[li].ang.x, art.v[li].ang.y, art.v[li].ang.z,
                    art.v[li].lin.x, art.v[li].lin.y, art.v[li].lin.z]

  var maxJointErr = T(0)
  for li in 0 ..< art.links.len:
    let lk = art.links[li]
    case lk.jointKind
    of ajkFixed: discard
    of ajkRevolute, ajkPrismatic:
      let got = queryJointInvMass1(art, li)
      let exp = Minv[baseDof + lk.vIdx][baseDof + lk.vIdx]
      maxJointErr = max(maxJointErr, abs(got - exp))
    of ajkSpherical:
      let jVec = vec3(T(0.4), T(-0.7), T(0.5))
      let got = queryJointInvMass3(art, li, jVec)
      var exp = T(0)
      let jArr = [jVec.x, jVec.y, jVec.z]
      for a in 0 .. 2:
        for b in 0 .. 2:
          exp += jArr[a] * Minv[baseDof + lk.vIdx + a][baseDof + lk.vIdx + b] * jArr[b]
      maxJointErr = max(maxJointErr, abs(got - exp))

  var maxSpatialErr = T(0)
  var maxFullDqErr = T(0)
  let testW = spatialVec(vec3(T(0.3), T(-0.5), T(0.8)), vec3(T(-1.2), T(0.7), T(0.4)))
  let wArr = [testW.ang.x, testW.ang.y, testW.ang.z, testW.lin.x, testW.lin.y, testW.lin.z]
  for li in 0 ..< art.links.len:
    let dvGot = querySpatialImpulseResponse(art, li, testW)
    var genImp = newSeq[T](nv)
    for col in 0 ..< nv:
      var s = T(0)
      for r in 0 .. 5: s += J[li][col][r] * wArr[r]
      genImp[col] = s
    var expDq = newSeq[T](nv)
    for r in 0 ..< nv:
      var s = T(0)
      for c in 0 ..< nv: s += Minv[r][c] * genImp[c]
      expDq[r] = s
    var expDv: array[6, T]
    for r in 0 .. 5:
      var s = T(0)
      for c in 0 ..< nv: s += J[li][c][r] * expDq[c]
      expDv[r] = s
    let gotArr = [dvGot.ang.x, dvGot.ang.y, dvGot.ang.z, dvGot.lin.x, dvGot.lin.y, dvGot.lin.z]
    for r in 0 .. 5:
      maxSpatialErr = max(maxSpatialErr, abs(gotArr[r] - expDv[r]))

    art.baseVel = zeroSpatialVec[T]()
    for j in 0 ..< art.dq.len: art.dq[j] = T(0)
    recomputeLinkVelocities(art)
    applyImpulseFullTree(art, li, testW)
    if floating:
      let bv = [art.baseVel.ang.x, art.baseVel.ang.y, art.baseVel.ang.z,
                art.baseVel.lin.x, art.baseVel.lin.y, art.baseVel.lin.z]
      for r in 0 .. 5: maxFullDqErr = max(maxFullDqErr, abs(bv[r] - expDq[r]))
    for j in 0 ..< art.dq.len:
      maxFullDqErr = max(maxFullDqErr, abs(art.dq[j] - expDq[baseDof + j]))

  let wA = spatialVec(vec3(T(0.2), T(0.4), T(-0.3)), vec3(T(0.6), T(-0.8), T(0.0)))
  let wB = spatialVec(vec3(T(-0.5), T(0.1), T(0.2)), vec3(T(0.6), T(-0.8), T(0.0)))
  let pairGot = queryPairSpatialInvMass(art, 3, wA, 5, wB)
  let wAArr = [wA.ang.x, wA.ang.y, wA.ang.z, wA.lin.x, wA.lin.y, wA.lin.z]
  let wBArr = [wB.ang.x, wB.ang.y, wB.ang.z, wB.lin.x, wB.lin.y, wB.lin.z]
  var gPair = newSeq[T](nv)
  for col in 0 ..< nv:
    var s = T(0)
    for r in 0 .. 5: s += J[3][col][r] * wAArr[r] - J[5][col][r] * wBArr[r]
    gPair[col] = s
  var pairExp = T(0)
  for r in 0 ..< nv:
    for c in 0 ..< nv:
      pairExp += gPair[r] * Minv[r][c] * gPair[c]
  let pairErr = abs(pairGot - pairExp)

  echo fmt"[Test 1 - {label}] maxJointErr={maxJointErr:.3e}  maxSpatialErr={maxSpatialErr:.3e}  maxFullDqErr={maxFullDqErr:.3e}  selfPairErr={pairErr:.3e}"

# ---------------------------------------------------------------------------
# 5. Test 2: Spherical Swing-Twist Limit Jacobian Verification (Cartograph)
# ---------------------------------------------------------------------------

proc testSwingTwistJacobians[T: SomeFloat](label: string) =
  let hEps = when T is float32: T(1e-3) else: T(1e-6)
  let limY = T(0.7)
  let limZ = T(0.45)
  var maxSwingErr = T(0)
  var maxTwistErr = T(0)
  var nSwing = 0
  var nTwist = 0
  for k in 1 .. 50:
    let fk = T(k)
    let axis = normalize(vec3(sin(fk * T(1.3)), cos(fk * T(0.7)), sin(fk * T(2.1))))
    let ang = T(0.55) + T(0.8) * abs(sin(fk * T(0.9)))
    let qi = normalize(quatFromAxisAngle(axis, ang))
    let wBody = vec3(cos(fk * T(1.7)), sin(fk * T(2.3)), -cos(fk * T(0.5)))

    let stQ = stQuat(qi.x, qi.y, qi.z, qi.w)
    let dec = swingTwistDecompose(stQ)
    if dec.nearSingularity: continue

    let swLim = swingEllipseLimit(dec.swing, limY, limZ)
    if swLim.active and not swLim.nearSingularity:
      let jFrameA = vec3(swLim.axisLocal.x, swLim.axisLocal.y, swLim.axisLocal.z) * swLim.scale
      let jBody = rotate(conj(qi), jFrameA)
      let analytic = dot(jBody, wBody)
      let qp = normalize(qi * expQuat(wBody * hEps))
      let qm = normalize(qi * expQuat(wBody * (-hEps)))
      let vp = swingEllipseLimit(swingTwistDecompose(stQuat(qp.x, qp.y, qp.z, qp.w)).swing, limY, limZ).violation
      let vm = swingEllipseLimit(swingTwistDecompose(stQuat(qm.x, qm.y, qm.z, qm.w)).swing, limY, limZ).violation
      let fd = (vp - vm) / (T(2) * hEps)
      maxSwingErr = max(maxSwingErr, abs(analytic - fd))
      inc nSwing

    let twLim = twistLimitJacobian(dec.swing)
    if twLim.active and not twLim.nearSingularity:
      let jFrameA = vec3(twLim.axisLocal.x, twLim.axisLocal.y, twLim.axisLocal.z) * twLim.scale
      let jBody = rotate(conj(qi), jFrameA)
      let analytic = dot(jBody, wBody)
      let qp = normalize(qi * expQuat(wBody * hEps))
      let qm = normalize(qi * expQuat(wBody * (-hEps)))
      let dp = swingTwistDecompose(stQuat(qp.x, qp.y, qp.z, qp.w))
      let dm = swingTwistDecompose(stQuat(qm.x, qm.y, qm.z, qm.w))
      let (_, tp) = swingTwistAngles(dp.swing, dp.twist)
      let (_, tm) = swingTwistAngles(dm.swing, dm.twist)
      let fd = (tp - tm) / (T(2) * hEps)
      maxTwistErr = max(maxTwistErr, abs(analytic - fd))
      inc nTwist

  echo fmt"[Test 2 - {label}] swingJacMaxErr={maxSwingErr:.3e} (n={nSwing})  twistJacMaxErr={maxTwistErr:.3e} (n={nTwist})"

# ---------------------------------------------------------------------------
# 6. Test 3: Elastic Impact & Momentum Conservation (Floating Art <-> Rigid Body)
# ---------------------------------------------------------------------------

proc computeArtMomentumAndKE[T: SomeFloat](art: Articulation[T]): tuple[P, L: Vec3[T]; KE: T] =
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var KE = T(0)
  for i in 0 ..< art.links.len:
    let X = art.xWorld[i]
    let v = art.v[i]
    let hBody = art.links[i].inertia * v
    KE += T(0.5) * dot(v, hBody)
    let hWorld = applyForceInv(X, hBody)
    P = P + hWorld.lin
    L = L + hWorld.ang
  (P, L, KE)

proc testElasticArtRigidCollision[T: SomeFloat](label: string) =
  var art = initArticulation[T](floatingBase = true)
  let boxI = mat3FromColumns(vec3(T(0.1), T(0), T(0)), vec3(T(0), T(0.15), T(0)), vec3(T(0), T(0), T(0.2)))
  let l0 = art.addLink(-1, ajkFixed, vec3(T(0), T(0), T(1)),
                       identitySpatialTransform[T](), T(2.0), zeroVec3[T](), boxI)
  let l1 = art.addLink(l0, ajkRevolute, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
                       T(1.0), vec3(T(0.25), T(0), T(0)), boxI * T(0.5))
  let l2 = art.addLink(l1, ajkSpherical, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
                       T(0.8), vec3(T(0.2), T(0), T(0)), boxI * T(0.4))
  art.basePos = vec3(T(0), T(0), T(0))
  art.baseRot = normalize(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.25)))
  art.baseVel = spatialVec(vec3(T(0.1), T(-0.2), T(0.3)), vec3(T(1.5), T(0.2), T(-0.3)))
  art.q[art.links[l1].qIdx] = T(0.4)
  art.dq[art.links[l1].vIdx] = T(-0.8)

  var baseAcc = zeroSpatialVec[T]()
  computeAba(art, zeroVec3[T](), baseAcc, dtImplicit = T(0))

  let mB = T(1.5)
  let invMB = T(1) / mB
  let iB = mat3FromColumns(vec3(T(0.2), T(0), T(0)), vec3(T(0), T(0.25), T(0)), vec3(T(0), T(0), T(0.18)))
  let invIB = invSpd3(iB)
  let posB = vec3(T(1.4), T(0.35), T(-0.15))
  var vB = vec3(T(-2.0), T(0.4), T(0.1))
  var wB = vec3(T(0.2), T(-0.3), T(0.5))

  let pContact = vec3(T(1.1), T(0.25), T(-0.1))
  let normal = normalize(vec3(T(1), T(0.2), T(-0.15)))

  let (pArt0, lArt0, keArt0) = computeArtMomentumAndKE(art)
  let pB0 = vB * mB
  let lB0 = iB * wB + cross(posB, pB0)
  let keB0 = T(0.5) * (mB * dot(vB, vB) + dot(wB, iB * wB))
  let P0 = pArt0 + pB0
  let L0 = lArt0 + lB0
  let KE0 = keArt0 + keB0

  let rB = pContact - posB
  let vA0 = worldPointVelocity(art, l2, pContact)
  let vB0 = vB + cross(wB, rB)
  let vn0 = dot(vB0 - vA0, normal)

  let wA = worldPointWrenchInLink(art, l2, pContact, normal)
  let dvAUnit = querySpatialImpulseResponse(art, l2, wA)
  let kArt = dot(wA, dvAUnit)
  let rnB = cross(rB, normal)
  let kB = invMB + dot(rnB, invIB * rnB)
  let kN = kArt + kB

  let e = T(1.0)
  let jImp = -(T(1) + e) * vn0 / kN

  applyImpulseFullTree(art, l2, wA * (-jImp))
  vB = vB + normal * (jImp * invMB)
  wB = wB + (invIB * rnB) * jImp

  let vA1 = worldPointVelocity(art, l2, pContact)
  let vB1 = vB + cross(wB, rB)
  let vn1 = dot(vB1 - vA1, normal)

  let (pArt1, lArt1, keArt1) = computeArtMomentumAndKE(art)
  let pB1 = vB * mB
  let lB1 = iB * wB + cross(posB, pB1)
  let keB1 = T(0.5) * (mB * dot(vB, vB) + dot(wB, iB * wB))
  let dP = length((pArt1 + pB1) - P0) / max(length(P0), T(1))
  let dL = length((lArt1 + lB1) - L0) / max(length(L0), T(1))
  let dKE = abs((keArt1 + keB1) - KE0) / max(KE0, T(1))
  let vnErr = abs(vn1 + e * vn0) / max(abs(vn0), T(1))

  echo fmt"[Test 3 - {label}] vn0={vn0:.3f} vn1={vn1:.3f}  vnErr={vnErr:.3e}  dP={dP:.3e}  dL={dL:.3e}  dKE={dKE:.3e}"

# ---------------------------------------------------------------------------
# 7. Test 4: TGS_Soft 7-Link Ragdoll Drop (Floor Contacts + 1-DOF & 3-DOF Limits)
# ---------------------------------------------------------------------------

func computeSoftCoeffs[T: SomeFloat](hertz, zeta, h: T): tuple[biasRate, massCoeff, impulseCoeff: T] {.inline.} =
  if hertz <= T(0): return (T(0), T(1), T(0))
  let hc = min(hertz, T(0.25) / h)
  let omega = T(2.0 * PI) * hc
  let a1 = T(2) * zeta + h * omega
  let a2 = h * omega * a1
  let a3 = T(1) / (T(1) + a2)
  (omega / a1, a2 * a3, a3)

type
  ArtFloorContact[T: SomeFloat] = object
    linkIdx: int
    worldPt: Vec3[T]
    sep0: T
    wN, wT1, wT2: SpatialVec[T]
    normalMass: T
    k11, k12, k22: T
    nImp, tImp1, tImp2: T

  ArtLimitRow[T: SomeFloat] = object
    linkIdx: int
    isSpherical: bool
    sign: T
    jBody: Vec3[T]
    sep0: T
    effMass: T
    imp: T

proc buildRagdoll[T: SomeFloat](): tuple[art: Articulation[T]; radii: seq[T]] =
  var art = initArticulation[T](floatingBase = true)
  var radii: seq[T]
  let torsoI = mat3FromColumns(vec3(T(0.4), T(0), T(0)), vec3(T(0), T(0.25), T(0)), vec3(T(0), T(0), T(0.35)))
  let limbI = mat3FromColumns(vec3(T(0.05), T(0), T(0)), vec3(T(0), T(0.05), T(0)), vec3(T(0), T(0), T(0.02)))
  let torso = art.addLink(-1, ajkFixed, vec3(T(0), T(0), T(1)), identitySpatialTransform[T](), T(12.0), zeroVec3[T](), torsoI)
  radii.add(T(0.20))
  let lArm = art.addLink(torso, ajkSpherical, vec3(T(1), T(0), T(0)),
                         SpatialTransform[T](E: identity3[T](), r: vec3(T(0.25), T(0.25), T(0))),
                         T(2.5), vec3(T(0.2), T(0), T(0)), limbI, damping = T(0.2))
  art.links[lArm].hasSwingLimit = true; art.links[lArm].swingLimitY = T(1.1); art.links[lArm].swingLimitZ = T(0.8)
  art.links[lArm].hasTwistLimit = true; art.links[lArm].twistMin = T(-0.6); art.links[lArm].twistMax = T(0.6)
  radii.add(T(0.08))
  let lFore = art.addLink(lArm, ajkRevolute, vec3(T(0), T(0), T(1)),
                          SpatialTransform[T](E: identity3[T](), r: vec3(T(0.35), T(0), T(0))),
                          T(1.8), vec3(T(0.15), T(0), T(0)), limbI * T(0.7), damping = T(0.15))
  art.links[lFore].hasLimit = true; art.links[lFore].qMin = T(0.0); art.links[lFore].qMax = T(2.1)
  radii.add(T(0.07))
  let rArm = art.addLink(torso, ajkSpherical, vec3(T(1), T(0), T(0)),
                         SpatialTransform[T](E: toMat3(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI))), r: vec3(T(-0.25), T(0.25), T(0))),
                         T(2.5), vec3(T(0.2), T(0), T(0)), limbI, damping = T(0.2))
  art.links[rArm].hasSwingLimit = true; art.links[rArm].swingLimitY = T(1.1); art.links[rArm].swingLimitZ = T(0.8)
  art.links[rArm].hasTwistLimit = true; art.links[rArm].twistMin = T(-0.6); art.links[rArm].twistMax = T(0.6)
  radii.add(T(0.08))
  let rFore = art.addLink(rArm, ajkRevolute, vec3(T(0), T(0), T(1)),
                          SpatialTransform[T](E: identity3[T](), r: vec3(T(0.35), T(0), T(0))),
                          T(1.8), vec3(T(0.15), T(0), T(0)), limbI * T(0.7), damping = T(0.15))
  art.links[rFore].hasLimit = true; art.links[rFore].qMin = T(0.0); art.links[rFore].qMax = T(2.1)
  radii.add(T(0.07))
  let lLeg = art.addLink(torso, ajkSpherical, vec3(T(1), T(0), T(0)),
                         SpatialTransform[T](E: toMat3(quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(-0.5 * PI))), r: vec3(T(0.15), T(-0.3), T(0))),
                         T(4.5), vec3(T(0.25), T(0), T(0)), limbI * T(1.5), damping = T(0.3))
  art.links[lLeg].hasSwingLimit = true; art.links[lLeg].swingLimitY = T(0.9); art.links[lLeg].swingLimitZ = T(0.7)
  art.links[lLeg].hasTwistLimit = true; art.links[lLeg].twistMin = T(-0.5); art.links[lLeg].twistMax = T(0.5)
  radii.add(T(0.10))
  let lShin = art.addLink(lLeg, ajkRevolute, vec3(T(0), T(0), T(1)),
                          SpatialTransform[T](E: identity3[T](), r: vec3(T(0.45), T(0), T(0))),
                          T(3.0), vec3(T(0.2), T(0), T(0)), limbI, damping = T(0.2))
  art.links[lShin].hasLimit = true; art.links[lShin].qMin = T(-2.2); art.links[lShin].qMax = T(0.0)
  radii.add(T(0.09))
  discard lFore; discard rFore; discard lShin

  art.basePos = vec3(T(0), T(1.35), T(0))
  art.baseRot = normalize(quatFromAxisAngle(vec3(T(0.3), T(0.1), T(0.8)), T(0.35)))
  art.baseVel = spatialVec(vec3(T(0.5), T(-0.3), T(0.4)), vec3(T(0.6), T(0), T(-0.2)))
  (art, radii)

proc testRagdollDrop[T: SomeFloat](label: string) =
  var (art, radii) = buildRagdoll[T]()
  let dt = T(1.0 / 60.0)
  let substeps = 4
  let h = dt / T(substeps)
  let velIters = 4
  let gravity = vec3(T(0), T(-9.81), T(0))
  let mu = T(0.6)
  let softC = computeSoftCoeffs(T(30.0), T(1.0), h)
  let softL = computeSoftCoeffs(T(30.0), T(1.0), h)
  let normal = vec3(T(0), T(1), T(0))
  let t1 = vec3(T(1), T(0), T(0))
  let t2 = vec3(T(0), T(0), T(1))

  var contacts = newSeqOfCap[ArtFloorContact[T]](16)
  var limits = newSeqOfCap[ArtLimitRow[T]](16)
  var maxPen = T(0)
  var maxLim1Viol = T(0)
  var maxSwingViol = T(0)
  var maxTwistViol = T(0)

  var baseAcc = zeroSpatialVec[T]()
  let t0 = cpuTime()
  for frame in 0 ..< 180:
    for sub in 0 ..< substeps:
      computeAba(art, gravity, baseAcc, dtImplicit = h)

      art.baseVel.ang = art.baseVel.ang + baseAcc.ang * h
      art.baseVel.lin = art.baseVel.lin + baseAcc.lin * h
      for j in 0 ..< art.dq.len:
        art.dq[j] += art.ddqScratch[j] * h
      recomputeLinkVelocities(art)

      contacts.setLen(0)
      for i in 0 ..< art.links.len:
        let X = art.xWorld[i]
        let comW = X.r + transpose(X.E) * art.links[i].com
        let sep = comW.y - radii[i]
        if sep < T(0.02):
          if sep < T(0): maxPen = max(maxPen, -sep)
          let pt = vec3(comW.x, comW.y - radii[i], comW.z)
          let wN = worldPointWrenchInLink(art, i, pt, normal)
          let wT1 = worldPointWrenchInLink(art, i, pt, t1)
          let wT2 = worldPointWrenchInLink(art, i, pt, t2)
          let kN = dot(wN, querySpatialImpulseResponse(art, i, wN))
          let dvT1 = querySpatialImpulseResponse(art, i, wT1)
          let dvT2 = querySpatialImpulseResponse(art, i, wT2)
          let k11 = dot(wT1, dvT1)
          let k22 = dot(wT2, dvT2)
          let k12 = dot(wT1, dvT2)
          contacts.add(ArtFloorContact[T](
            linkIdx: i, worldPt: pt, sep0: sep,
            wN: wN, wT1: wT1, wT2: wT2,
            normalMass: if kN > T(0): T(1) / kN else: T(0),
            k11: k11, k12: k12, k22: k22,
          ))

      limits.setLen(0)
      for i in 0 ..< art.links.len:
        let lk = art.links[i]
        if lk.dof == 1 and lk.hasLimit:
          let qv = art.q[lk.qIdx]
          if qv < lk.qMin + T(0.05):
            if qv < lk.qMin: maxLim1Viol = max(maxLim1Viol, lk.qMin - qv)
            let kL = queryJointInvMass1(art, i)
            limits.add(ArtLimitRow[T](linkIdx: i, isSpherical: false, sign: T(1), sep0: qv - lk.qMin, effMass: if kL > T(0): T(1) / kL else: T(0)))
          elif qv > lk.qMax - T(0.05):
            if qv > lk.qMax: maxLim1Viol = max(maxLim1Viol, qv - lk.qMax)
            let kL = queryJointInvMass1(art, i)
            limits.add(ArtLimitRow[T](linkIdx: i, isSpherical: false, sign: T(-1), sep0: lk.qMax - qv, effMass: if kL > T(0): T(1) / kL else: T(0)))
        elif lk.jointKind == ajkSpherical:
          let qi = normalize(quat(art.q[lk.qIdx], art.q[lk.qIdx+1], art.q[lk.qIdx+2], art.q[lk.qIdx+3]))
          let dec = swingTwistDecompose(stQuat(qi.x, qi.y, qi.z, qi.w))
          if lk.hasSwingLimit and not dec.nearSingularity:
            let sw = swingEllipseLimit(dec.swing, lk.swingLimitY, lk.swingLimitZ)
            if sw.active and sw.violation > T(-0.05):
              if sw.violation > T(0): maxSwingViol = max(maxSwingViol, sw.violation)
              let jA = vec3(sw.axisLocal.x, sw.axisLocal.y, sw.axisLocal.z) * sw.scale
              let jBody = -rotate(conj(qi), jA)
              let kL = queryJointInvMass3(art, i, jBody)
              limits.add(ArtLimitRow[T](linkIdx: i, isSpherical: true, sign: T(1), jBody: jBody, sep0: -sw.violation, effMass: if kL > T(0): T(1) / kL else: T(0)))
          if lk.hasTwistLimit and not dec.nearSingularity:
            let (_, twAng) = swingTwistAngles(dec.swing, dec.twist)
            let twJ = twistLimitJacobian(dec.swing)
            if twJ.active:
              let jA = vec3(twJ.axisLocal.x, twJ.axisLocal.y, twJ.axisLocal.z) * twJ.scale
              let jBody = rotate(conj(qi), jA)
              if twAng < lk.twistMin + T(0.05):
                if twAng < lk.twistMin: maxTwistViol = max(maxTwistViol, lk.twistMin - twAng)
                let kL = queryJointInvMass3(art, i, jBody)
                limits.add(ArtLimitRow[T](linkIdx: i, isSpherical: true, sign: T(1), jBody: jBody, sep0: twAng - lk.twistMin, effMass: if kL > T(0): T(1) / kL else: T(0)))
              elif twAng > lk.twistMax - T(0.05):
                if twAng > lk.twistMax: maxTwistViol = max(maxTwistViol, twAng - lk.twistMax)
                let kL = queryJointInvMass3(art, i, -jBody)
                limits.add(ArtLimitRow[T](linkIdx: i, isSpherical: true, sign: T(1), jBody: -jBody, sep0: lk.twistMax - twAng, effMass: if kL > T(0): T(1) / kL else: T(0)))

      for iter in 0 ..< velIters:
        for li in 0 ..< limits.len:
          var row = limits[li]
          if row.effMass <= T(0): continue
          let lk = art.links[row.linkIdx]
          let vRel =
            if not row.isSpherical:
              row.sign * art.dq[lk.vIdx]
            else:
              let dq3 = vec3(art.dq[lk.vIdx], art.dq[lk.vIdx+1], art.dq[lk.vIdx+2])
              dot(row.jBody, dq3)
          var bias = T(0)
          var mC = T(1); var iC = T(0)
          if row.sep0 < T(0):
            bias = max(row.sep0 * softL.biasRate, T(-6.0))
            mC = softL.massCoeff; iC = softL.impulseCoeff
          else:
            bias = row.sep0 / h
          var dImp = -row.effMass * mC * (vRel + bias) - iC * row.imp
          let newImp = max(row.imp + dImp, T(0))
          dImp = newImp - row.imp
          row.imp = newImp
          limits[li] = row
          if dImp != T(0):
            if not row.isSpherical:
              applyImpulseFullTree(art, row.linkIdx, zeroSpatialVec[T](), jointImp1 = row.sign * dImp)
            else:
              applyImpulseFullTree(art, row.linkIdx, zeroSpatialVec[T](), jointImp3 = row.jBody * dImp)

        for ci in 0 ..< contacts.len:
          var c = contacts[ci]
          if c.normalMass <= T(0): continue
          let vPt = worldPointVelocity(art, c.linkIdx, c.worldPt)
          let vn = dot(vPt, normal)
          var bias = T(0)
          var mC = T(1); var iC = T(0)
          if c.sep0 < T(0):
            bias = max(c.sep0 * softC.biasRate, T(-4.0))
            mC = softC.massCoeff; iC = softC.impulseCoeff
          else:
            bias = c.sep0 / h
          var dN = -c.normalMass * mC * (vn + bias) - iC * c.nImp
          let newN = max(c.nImp + dN, T(0))
          dN = newN - c.nImp
          c.nImp = newN
          if dN != T(0):
            applyImpulseFullTree(art, c.linkIdx, c.wN * dN)

          let maxF = mu * c.nImp
          if maxF > T(0):
            let vPt2 = worldPointVelocity(art, c.linkIdx, c.worldPt)
            let vt1 = dot(vPt2, t1)
            let vt2 = dot(vPt2, t2)
            let det = c.k11 * c.k22 - c.k12 * c.k12
            var dT1, dT2: T
            if det > eps[T]() * eps[T]():
              let invDet = T(1) / det
              dT1 = -(c.k22 * vt1 - c.k12 * vt2) * invDet
              dT2 = -(-c.k12 * vt1 + c.k11 * vt2) * invDet
            else:
              dT1 = if c.k11 > T(0): -vt1 / c.k11 else: T(0)
              dT2 = if c.k22 > T(0): -vt2 / c.k22 else: T(0)
            var nT1 = c.tImp1 + dT1
            var nT2 = c.tImp2 + dT2
            let magSq = nT1 * nT1 + nT2 * nT2
            if magSq > maxF * maxF:
              let s = maxF / sqrt(magSq)
              nT1 *= s; nT2 *= s
            dT1 = nT1 - c.tImp1; dT2 = nT2 - c.tImp2
            c.tImp1 = nT1; c.tImp2 = nT2
            if dT1 != T(0) or dT2 != T(0):
              applyImpulseFullTree(art, c.linkIdx, c.wT1 * dT1 + c.wT2 * dT2)
          contacts[ci] = c

      art.basePos = art.basePos + rotate(art.baseRot, art.baseVel.lin) * h
      art.baseRot = normalize(art.baseRot * expQuat(art.baseVel.ang * h))
      for i in 0 ..< art.links.len:
        let lk = art.links[i]
        case lk.jointKind
        of ajkFixed: discard
        of ajkRevolute, ajkPrismatic:
          art.q[lk.qIdx] += art.dq[lk.vIdx] * h
        of ajkSpherical:
          let wDt = vec3(art.dq[lk.vIdx], art.dq[lk.vIdx+1], art.dq[lk.vIdx+2]) * h
          let qi = quat(art.q[lk.qIdx], art.q[lk.qIdx+1], art.q[lk.qIdx+2], art.q[lk.qIdx+3])
          let qn = normalize(qi * expQuat(wDt))
          art.q[lk.qIdx] = qn.x; art.q[lk.qIdx+1] = qn.y; art.q[lk.qIdx+2] = qn.z; art.q[lk.qIdx+3] = qn.w

  let elapsedMs = (cpuTime() - t0) * 1000.0
  let finalSpeed = length(art.baseVel.lin) + length(art.baseVel.ang)
  echo fmt"[Test 4 - {label}] 180 frames ({elapsedMs:.2f} ms, {elapsedMs/180.0:.3f} ms/frame): maxPen={maxPen*1000:.2f}mm  maxLim1={maxLim1Viol*180/PI:.2f}deg  maxSwing={maxSwingViol*180/PI:.2f}deg  maxTwist={maxTwistViol*180/PI:.2f}deg  finalSpeed={finalSpeed:.4f}"

# ---------------------------------------------------------------------------
# 8. Test 5: Stiff PD-Driven Robot Arm on Floor (Bare M^-1 vs Implicit M~^-1)
# ---------------------------------------------------------------------------

proc testStiffPdContact[T: SomeFloat](useImplicitInImpulse: bool; label: string) =
  var art = initArticulation[T](floatingBase = false)
  let linkI = mat3FromColumns(vec3(T(0.05), T(0), T(0)), vec3(T(0), T(0.05), T(0)), vec3(T(0), T(0), T(0.05)))
  let l0 = art.addLink(-1, ajkRevolute, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(0.8), T(0))),
                       T(2.0), vec3(T(0.25), T(0), T(0)), linkI, damping = T(40.0), stiffness = T(4000.0), qTarget = T(-1.2))
  let l1 = art.addLink(l0, ajkRevolute, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
                       T(1.5), vec3(T(0.25), T(0), T(0)), linkI, damping = T(30.0), stiffness = T(3000.0), qTarget = T(-0.6))
  let l2 = art.addLink(l1, ajkRevolute, vec3(T(0), T(0), T(1)),
                       SpatialTransform[T](E: identity3[T](), r: vec3(T(0.5), T(0), T(0))),
                       T(1.0), vec3(T(0.25), T(0), T(0)), linkI, damping = T(20.0), stiffness = T(2000.0), qTarget = T(-0.3))
  art.q[0] = T(-0.3); art.q[1] = T(-0.2); art.q[2] = T(-0.1)

  let dt = T(1.0 / 60.0)
  let substeps = 4
  let h = dt / T(substeps)
  let gravity = vec3(T(0), T(-9.81), T(0))
  let softC = computeSoftCoeffs(T(30.0), T(1.0), h)
  let normal = vec3(T(0), T(1), T(0))
  var baseAcc = zeroSpatialVec[T]()
  var maxPen = T(0)
  var maxSpeed = T(0)
  var stable = true

  for frame in 0 ..< 120:
    for sub in 0 ..< substeps:
      computeAba(art, gravity, baseAcc, dtImplicit = h)
      for j in 0 ..< art.dq.len: art.dq[j] += art.ddqScratch[j] * h
      recomputeLinkVelocities(art)

      if not useImplicitInImpulse:
        var dummy = zeroSpatialVec[T]()
        computeAba(art, gravity, dummy, dtImplicit = T(0))

      let X = art.xWorld[l2]
      let tipW = X.r + transpose(X.E) * vec3(T(0.5), T(0), T(0))
      let sep = tipW.y
      if sep < T(0.02):
        if sep < T(0): maxPen = max(maxPen, -sep)
        let wN = worldPointWrenchInLink(art, l2, tipW, normal)
        let kN = dot(wN, querySpatialImpulseResponse(art, l2, wN))
        let nMass = if kN > T(0): T(1) / kN else: T(0)
        var nImp = T(0)
        for iter in 0 ..< 4:
          let vn = dot(worldPointVelocity(art, l2, tipW), normal)
          var bias = if sep < T(0): max(sep * softC.biasRate, T(-4.0)) else: sep / h
          let mC = if sep < T(0): softC.massCoeff else: T(1)
          let iC = if sep < T(0): softC.impulseCoeff else: T(0)
          var dN = -nMass * mC * (vn + bias) - iC * nImp
          let newN = max(nImp + dN, T(0))
          dN = newN - nImp; nImp = newN
          if dN != T(0): applyImpulseFullTree(art, l2, wN * dN)

      for j in 0 ..< art.q.len:
        art.q[j] += art.dq[j] * h
        let sp = abs(art.dq[j])
        if sp > maxSpeed: maxSpeed = sp
        if isNaN(sp) or sp > T(1e4): stable = false

  let endTip = art.xWorld[l2].r + transpose(art.xWorld[l2].E) * vec3(T(0.5), T(0), T(0))
  echo fmt"[Test 5 - {label}] stable={stable}  maxPen={maxPen*1000:.2f}mm  endTipY={endTip.y*1000:.2f}mm  maxDq={maxSpeed:.2f}  endDq=({art.dq[0]:.4f},{art.dq[1]:.4f},{art.dq[2]:.4f})"

# ---------------------------------------------------------------------------
# 9. Test 6: Micro-Benchmarks & Zero-Allocation Check
# ---------------------------------------------------------------------------

proc testBenchAndAllocs[T: SomeFloat](label: string) =
  var (art, _) = buildRagdoll[T]()
  var baseAcc = zeroSpatialVec[T]()
  computeAba(art, vec3(T(0), T(-9.81), T(0)), baseAcc, dtImplicit = T(1.0 / 240.0))
  let wN = worldPointWrenchInLink(art, 6, vec3(T(0.1), T(0.5), T(0)), vec3(T(0), T(1), T(0)))

  let N = 100_000
  var sink = T(0)

  let t0 = cpuTime()
  for _ in 0 ..< N:
    let dv = querySpatialImpulseResponse(art, 6, wN)
    sink += dv.lin.y
  let qSpatialNs = (cpuTime() - t0) * 1e9 / float(N)

  let t1 = cpuTime()
  for _ in 0 ..< N:
    sink += queryJointInvMass1(art, 6)
  let qJointNs = (cpuTime() - t1) * 1e9 / float(N)

  let t2 = cpuTime()
  for _ in 0 ..< N:
    applyImpulseFullTree(art, 6, wN * T(1e-6))
  let applyNs = (cpuTime() - t2) * 1e9 / float(N)

  let memBefore = getOccupiedMem()
  for _ in 0 ..< 1000:
    computeAba(art, vec3(T(0), T(-9.81), T(0)), baseAcc, dtImplicit = T(1.0 / 240.0))
    discard querySpatialImpulseResponse(art, 6, wN)
    applyImpulseFullTree(art, 6, wN * T(1e-6))
  let memAfter = getOccupiedMem()

  echo fmt"[Test 6 - {label}] querySpatial(d=3)={qSpatialNs:.1f} ns  queryJoint1(d=3)={qJointNs:.1f} ns  applyFull(n=7)={applyNs:.1f} ns  heapDelta(1000 steps)={memAfter - memBefore} B  sink={sink:.2e}"

when isMainModule:
  echo "=== Cycle 45 Impulse Coupling & Joint Limits Prototype ==="
  testExactImpulseVsDense[float64](false, "f64 fixed-base")
  testExactImpulseVsDense[float64](true,  "f64 floating-base")
  testExactImpulseVsDense[float32](false, "f32 fixed-base")
  testExactImpulseVsDense[float32](true,  "f32 floating-base")
  echo ""
  testSwingTwistJacobians[float64]("f64")
  testSwingTwistJacobians[float32]("f32")
  echo ""
  testElasticArtRigidCollision[float64]("f64")
  testElasticArtRigidCollision[float32]("f32")
  echo ""
  testRagdollDrop[float64]("f64")
  testRagdollDrop[float32]("f32")
  echo ""
  testStiffPdContact[float64](true,  "f64 implicit-M~^-1")
  testStiffPdContact[float64](false, "f64 bare-M^-1")
  testStiffPdContact[float32](true,  "f32 implicit-M~^-1")
  testStiffPdContact[float32](false, "f32 bare-M^-1")
  echo ""
  testBenchAndAllocs[float64]("f64")
  testBenchAndAllocs[float32]("f32")
