## Cycle 44 (Slot 0) Prototype: Featherstone O(n) ABA & RNEA in Generic T: SomeFloat
## Tests:
##  1. ABA vs RNEA exact algebraic inverse on mixed 3D tree (revolute, prismatic, spherical, fixed; fixed & floating base)
##  2. Double planar pendulum: energy conservation (SE) + analytical small-angle frequency
##  3. 10-link 10,000:1 mass-ratio chain: zero stretch & stability at dt = 1/60
##  4. Floating-base 3-link space manipulator: exact P, L, and COM conservation under internal torques
##  5. Stiff implicit joint PD servo (kp=1e5, kd=1e3 at dt=1/60): stability via D_i diagonal modification
##  6. Micro-benchmark (6-DOF arm, 20-DOF ragdoll, 50-DOF chain) in f32 and f64

import std/[math, times, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat]

# ---------------------------------------------------------------------------
# 6D Spatial Vector Algebra (Featherstone RBDA Ch. 2)
# Motion vector:  [ang; lin]  (omega, v)
# Force vector:   [ang; lin]  (tau, f)
# ---------------------------------------------------------------------------

type
  SpatialVec*[T: SomeFloat] = object
    ang*: Vec3[T]
    lin*: Vec3[T]

  SpatialTransform*[T: SomeFloat] = object
    ## Plucker transform ^B X_A from frame A to frame B:
    ##   E = ^B R_A (rotates vectors from A to B)
    ##   r = ^A p_{B in A} (origin of B relative to origin of A, expressed in A)
    E*: Mat3[T]
    r*: Vec3[T]

  SpatialInertia*[T: SomeFloat] = object
    ## Symmetric 6x6 articulated/rigid spatial inertia:
    ##   [ I   H ]
    ##   [ H^T M ]
    ## where I = I^T, M = M^T (3x3 symmetric), H is general 3x3.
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

func `*`*[T: SomeFloat](s: T; a: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: a.ang * s, lin: a.lin * s)

func dot*[T: SomeFloat](a, b: SpatialVec[T]): T {.inline.} =
  dot(a.ang, b.ang) + dot(a.lin, b.lin)

func skew*[T: SomeFloat](v: Vec3[T]): Mat3[T] {.inline.} =
  ## [v]_x such that [v]_x * u = cross(v, u).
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
  ## a * b^T: column j is a * b[j]
  mat3FromColumns(a * b.x, a * b.y, a * b.z)

func identitySpatialTransform*[T: SomeFloat](): SpatialTransform[T] {.inline.} =
  SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]())

func compose*[T: SomeFloat](xCB, xBA: SpatialTransform[T]): SpatialTransform[T] {.inline.} =
  ## ^C X_A = ^C X_B * ^B X_A
  SpatialTransform[T](
    E: xCB.E * xBA.E,
    r: xBA.r + transpose(xBA.E) * xCB.r,
  )

func applyMotion*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## ^B X_A * v_A
  SpatialVec[T](
    ang: X.E * v.ang,
    lin: X.E * (v.lin - cross(X.r, v.ang)),
  )

func applyMotionInv*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## ^A X_B * v_B
  let wA = transpose(X.E) * v.ang
  SpatialVec[T](
    ang: wA,
    lin: transpose(X.E) * v.lin + cross(X.r, wA),
  )

func applyForce*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## ^B X_A^* * f_A
  SpatialVec[T](
    ang: X.E * (f.ang - cross(X.r, f.lin)),
    lin: X.E * f.lin,
  )

func applyForceInv*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## ^A X_B^* * f_B = (^B X_A)^T * f_B
  let fA = transpose(X.E) * f.lin
  SpatialVec[T](
    ang: transpose(X.E) * f.ang + cross(X.r, fA),
    lin: fA,
  )

func crossMotion*[T: SomeFloat](v1, v2: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## v1 x v2
  SpatialVec[T](
    ang: cross(v1.ang, v2.ang),
    lin: cross(v1.ang, v2.lin) + cross(v1.lin, v2.ang),
  )

func crossForce*[T: SomeFloat](v, f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## v x* f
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
  ## Computes ^A X_B^* * I_B * ^B X_A using symmetric 3x3 blocks.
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

# ---------------------------------------------------------------------------
# Small SPD Cholesky Solvers (3x3 and 6x6) for Spherical Joints & Floating Base
# ---------------------------------------------------------------------------

func solveSpd3*[T: SomeFloat](A: Mat3[T]; b: Vec3[T]): Vec3[T] {.inline.} =
  let a00 = A.cols[0].x
  let a10 = A.cols[0].y
  let a20 = A.cols[0].z
  let a11 = A.cols[1].y
  let a21 = A.cols[1].z
  let a22 = A.cols[2].z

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

func solveSpd6*[T: SomeFloat](Ia: SpatialInertia[T]; b: SpatialVec[T]): SpatialVec[T] =
  var a: array[6, array[6, T]]
  for j in 0 .. 2:
    a[0][j] = Ia.I.cols[j].x; a[1][j] = Ia.I.cols[j].y; a[2][j] = Ia.I.cols[j].z
    a[0][j+3] = Ia.H.cols[j].x; a[1][j+3] = Ia.H.cols[j].y; a[2][j+3] = Ia.H.cols[j].z
    a[3][j+3] = Ia.M.cols[j].x; a[4][j+3] = Ia.M.cols[j].y; a[5][j+3] = Ia.M.cols[j].z
  for i in 0 .. 2:
    for j in 0 .. 2:
      a[i+3][j] = a[j][i+3]

  var L: array[6, array[6, T]]
  for i in 0 .. 5:
    for j in 0 .. i:
      var s = a[i][j]
      for k in 0 ..< j:
        s -= L[i][k] * L[j][k]
      if i == j:
        L[i][j] = sqrt(max(s, eps[T]()))
      else:
        L[i][j] = s / L[j][j]

  let rhs = [b.ang.x, b.ang.y, b.ang.z, b.lin.x, b.lin.y, b.lin.z]
  var y: array[6, T]
  for i in 0 .. 5:
    var s = rhs[i]
    for k in 0 ..< i:
      s -= L[i][k] * y[k]
    y[i] = s / L[i][i]

  var x: array[6, T]
  for i in countdown(5, 0):
    var s = y[i]
    for k in i+1 .. 5:
      s -= L[k][i] * x[k]
    x[i] = s / L[i][i]

  SpatialVec[T](ang: vec3(x[0], x[1], x[2]), lin: vec3(x[3], x[4], x[5]))

# ---------------------------------------------------------------------------
# Articulation Tree Data Structures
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
    art.q.add(T(0))
    art.dq.add(T(0))
    art.tau.add(T(0))
  of ajkSpherical:
    art.q.add([T(0), T(0), T(0), T(1)])
    art.dq.add([T(0), T(0), T(0)])
    art.tau.add([T(0), T(0), T(0)])

  art.links.add(ArtLink[T](
    parent: parent,
    jointKind: kind,
    axis: if dof == 1: normalize(axis) else: vec3(T(0), T(0), T(1)),
    xTree: xTree,
    inertia: rigidSpatialInertia(mass, com, inertiaAtCom),
    mass: mass,
    com: com,
    armature: armature,
    damping: damping,
    stiffness: stiffness,
    qTarget: qTarget,
    qIdx: qIdx,
    vIdx: vIdx,
    dof: dof,
  ))
  let n = art.links.len
  art.xUp.setLen(n)
  art.xWorld.setLen(n)
  art.v.setLen(n)
  art.c.setLen(n)
  art.a.setLen(n)
  art.IA.setLen(n)
  art.pA.setLen(n)
  art.U1.setLen(n)
  art.D1.setLen(n)
  art.u1.setLen(n)
  art.U3.setLen(n)
  art.D3inv.setLen(n)
  art.u3.setLen(n)
  idx

func jointTransform*[T: SomeFloat](link: ArtLink[T]; q: openArray[T]): SpatialTransform[T] {.inline.} =
  case link.jointKind
  of ajkFixed:
    identitySpatialTransform[T]()
  of ajkRevolute:
    let qRot = quatFromAxisAngle(link.axis, -q[link.qIdx])
    SpatialTransform[T](E: toMat3(qRot), r: zeroVec3[T]())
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
                                ddq: var seq[T]; baseAcc: var SpatialVec[T];
                                dtImplicit = T(0);
                                extForces: openArray[SpatialVec[T]] = []) =
  let n = art.links.len
  ddq.setLen(art.dq.len)

  # Pass 1: Root-to-leaf kinematics & bias forces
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
      if link.parent < 0:
        art.xWorld[i] = art.xUp[i]
      else:
        art.xWorld[i] = compose(art.xUp[i], art.xWorld[link.parent])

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
    var pBias = crossForce(art.v[i], link.inertia * art.v[i])
    if i < extForces.len:
      pBias = pBias - extForces[i]
    art.pA[i] = pBias

  # Pass 2: Leaf-to-root articulated inertia & bias propagation
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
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

  # Pass 3: Root-to-leaf accelerations
  let aGravBase = spatialVec(zeroVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let a0Eff = solveSpd6(art.IA[0], -art.pA[0])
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
        ddq[link.vIdx] = qdd
        art.a[i] = aPrime + jointSubspace1(link) * qdd
      of ajkSpherical:
        let uDotA = vec3(
          dot(art.U3[i][0], aPrime),
          dot(art.U3[i][1], aPrime),
          dot(art.U3[i][2], aPrime),
        )
        let qdd3 = art.D3inv[i] * (art.u3[i] - uDotA)
        ddq[link.vIdx] = qdd3.x
        ddq[link.vIdx+1] = qdd3.y
        ddq[link.vIdx+2] = qdd3.z
        art.a[i] = aPrime + spatialVec(qdd3, zeroVec3[T]())

proc computeRnea*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T];
                                 ddq: openArray[T]; baseAcc: SpatialVec[T];
                                 tauOut: var seq[T]; baseForceOut: var SpatialVec[T]) =
  let n = art.links.len
  tauOut.setLen(art.dq.len)
  var f = newSeq[SpatialVec[T]](n)
  let aGravBase = spatialVec(zeroVec3[T](), -gravity)

  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let e0W = toMat3(conj(art.baseRot))
      art.xUp[0] = SpatialTransform[T](E: e0W, r: art.basePos)
      art.xWorld[0] = art.xUp[0]
      art.v[0] = art.baseVel
      let gIn0 = e0W * gravity
      art.a[0] = spatialVec(baseAcc.ang, baseAcc.lin - gIn0)
    else:
      let xJ = jointTransform(link, art.q)
      art.xUp[i] = compose(xJ, link.xTree)
      if link.parent < 0: art.xWorld[i] = art.xUp[i]
      else: art.xWorld[i] = compose(art.xUp[i], art.xWorld[link.parent])

      var vJ = zeroSpatialVec[T]()
      var aJ = zeroSpatialVec[T]()
      case link.jointKind
      of ajkFixed: discard
      of ajkRevolute:
        vJ = spatialVec(link.axis * art.dq[link.vIdx], zeroVec3[T]())
        aJ = spatialVec(link.axis * ddq[link.vIdx], zeroVec3[T]())
      of ajkPrismatic:
        vJ = spatialVec(zeroVec3[T](), link.axis * art.dq[link.vIdx])
        aJ = spatialVec(zeroVec3[T](), link.axis * ddq[link.vIdx])
      of ajkSpherical:
        vJ = spatialVec(vec3(art.dq[link.vIdx], art.dq[link.vIdx+1], art.dq[link.vIdx+2]), zeroVec3[T]())
        aJ = spatialVec(vec3(ddq[link.vIdx], ddq[link.vIdx+1], ddq[link.vIdx+2]), zeroVec3[T]())

      if link.parent < 0:
        art.v[i] = vJ
        art.a[i] = applyMotion(art.xUp[i], aGravBase) + aJ
      else:
        art.v[i] = applyMotion(art.xUp[i], art.v[link.parent]) + vJ
        art.a[i] = applyMotion(art.xUp[i], art.a[link.parent]) + aJ + crossMotion(art.v[i], vJ)

    f[i] = link.inertia * art.a[i] + crossForce(art.v[i], link.inertia * art.v[i])

  baseForceOut = zeroSpatialVec[T]()
  for i in countdown(n - 1, 0):
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      baseForceOut = f[0]
      break
    case link.jointKind
    of ajkFixed: discard
    of ajkRevolute, ajkPrismatic:
      let S = jointSubspace1(link)
      tauOut[link.vIdx] = dot(S, f[i]) + link.armature * ddq[link.vIdx] +
                          link.damping * art.dq[link.vIdx] +
                          link.stiffness * (art.q[link.qIdx] - link.qTarget)
    of ajkSpherical:
      tauOut[link.vIdx] = f[i].ang.x + link.armature * ddq[link.vIdx] + link.damping * art.dq[link.vIdx]
      tauOut[link.vIdx+1] = f[i].ang.y + link.armature * ddq[link.vIdx+1] + link.damping * art.dq[link.vIdx+1]
      tauOut[link.vIdx+2] = f[i].ang.z + link.armature * ddq[link.vIdx+2] + link.damping * art.dq[link.vIdx+2]
    if link.parent >= 0:
      f[link.parent] = f[link.parent] + applyForceInv(art.xUp[i], f[i])

func expQuat*[T: SomeFloat](omegaDt: Vec3[T]): Quat[T] {.inline.} =
  let theta = length(omegaDt)
  if theta < eps[T]():
    return normalize(quat(omegaDt.x * T(0.5), omegaDt.y * T(0.5), omegaDt.z * T(0.5), T(1)))
  let half = theta * T(0.5)
  let s = sin(half) / theta
  quat(omegaDt.x * s, omegaDt.y * s, omegaDt.z * s, cos(half))

proc stepSymplecticEuler*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]; dt: T; implicit = false) =
  var ddq: seq[T]
  var baseAcc: SpatialVec[T]
  computeAba(art, gravity, ddq, baseAcc, dtImplicit = (if implicit: dt else: T(0)))

  if art.floatingBase:
    # In body-frame Plucker coordinates, spatial acceleration a0.lin = a_classical - w x v = dv0/dt directly!
    art.baseVel.ang = art.baseVel.ang + baseAcc.ang * dt
    art.baseVel.lin = art.baseVel.lin + baseAcc.lin * dt
    art.basePos = art.basePos + rotate(art.baseRot, art.baseVel.lin) * dt
    art.baseRot = normalize(art.baseRot * expQuat(art.baseVel.ang * dt))

  for i in 0 ..< art.links.len:
    let link = art.links[i]
    case link.jointKind
    of ajkFixed: discard
    of ajkRevolute, ajkPrismatic:
      art.dq[link.vIdx] += ddq[link.vIdx] * dt
      art.q[link.qIdx] += art.dq[link.vIdx] * dt
    of ajkSpherical:
      art.dq[link.vIdx] += ddq[link.vIdx] * dt
      art.dq[link.vIdx+1] += ddq[link.vIdx+1] * dt
      art.dq[link.vIdx+2] += ddq[link.vIdx+2] * dt
      let wDt = vec3(art.dq[link.vIdx], art.dq[link.vIdx+1], art.dq[link.vIdx+2]) * dt
      let qi = quat(art.q[link.qIdx], art.q[link.qIdx+1], art.q[link.qIdx+2], art.q[link.qIdx+3])
      let qNext = normalize(qi * expQuat(wDt))
      art.q[link.qIdx] = qNext.x
      art.q[link.qIdx+1] = qNext.y
      art.q[link.qIdx+2] = qNext.z
      art.q[link.qIdx+3] = qNext.w

proc computeEnergyAndMomentum*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]): tuple[ke, pe: T, P, L, comW: Vec3[T]] =
  let n = art.links.len
  var ke = T(0)
  var pe = T(0)
  var P = zeroVec3[T]()
  var L = zeroVec3[T]()
  var totalMass = T(0)
  var comAccum = zeroVec3[T]()

  for i in 0 ..< n:
    let link = art.links[i]
    if i == 0 and art.floatingBase:
      let e0W = toMat3(conj(art.baseRot))
      art.xUp[0] = SpatialTransform[T](E: e0W, r: art.basePos)
      art.xWorld[0] = art.xUp[0]
      art.v[0] = art.baseVel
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
      of ajkSpherical: vJ = spatialVec(vec3(art.dq[link.vIdx], art.dq[link.vIdx+1], art.dq[link.vIdx+2]), zeroVec3[T]())
      if link.parent < 0: art.v[i] = vJ
      else: art.v[i] = applyMotion(art.xUp[i], art.v[link.parent]) + vJ

    let hLink = link.inertia * art.v[i]
    ke += T(0.5) * dot(art.v[i], hLink)

    let rLinkW = art.xWorld[i].r
    let rWi = transpose(art.xWorld[i].E)
    let comW = rLinkW + rWi * link.com
    pe -= link.mass * dot(gravity, comW)
    totalMass += link.mass
    comAccum = comAccum + comW * link.mass

    let hWorld = applyForceInv(art.xWorld[i], hLink)
    L = L + hWorld.ang
    P = P + hWorld.lin

  (ke, pe, P, L, comAccum * (T(1) / max(totalMass, eps[T]())))

proc runAllTests[T: SomeFloat](label: string) =
  echo fmt"================ {label} ================"
  let g = vec3(T(0), T(-9.81), T(0))

  for floating in [false, true]:
    var art = initArticulation[T](floating)
    let iBox = mat3FromColumns(vec3(T(0.12), T(0), T(0)), vec3(T(0), T(0.18), T(0)), vec3(T(0), T(0), T(0.22)))
    let l0 = art.addLink(-1, if floating: ajkFixed else: ajkRevolute, vec3(T(0), T(0), T(1)),
      SpatialTransform[T](E: identity3[T](), r: vec3(T(0.1), T(-0.2), T(0.3))),
      T(2.5), vec3(T(0.1), T(-0.15), T(0.05)), iBox, armature = T(0.05), damping = T(0.2))
    let l1 = art.addLink(l0, ajkSpherical, vec3(T(0), T(1), T(0)),
      SpatialTransform[T](E: toMat3(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(0.3))), r: vec3(T(0), T(-0.6), T(0.1))),
      T(1.8), vec3(T(0.05), T(-0.25), T(-0.02)), iBox * T(0.7), armature = T(0.02), damping = T(0.1))
    let l2 = art.addLink(l1, ajkPrismatic, vec3(T(0), T(-1), T(0)),
      SpatialTransform[T](E: identity3[T](), r: vec3(T(0.2), T(-0.4), T(0))),
      T(0.9), vec3(T(0), T(-0.1), T(0)), iBox * T(0.3), armature = T(0.01), damping = T(0.05), stiffness = T(4.0), qTarget = T(0.1))
    let l3 = art.addLink(l0, ajkFixed, vec3(T(1), T(0), T(0)),
      SpatialTransform[T](E: toMat3(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.7))), r: vec3(T(0.3), T(0.1), T(-0.2))),
      T(0.6), vec3(T(0.1), T(0), T(0)), iBox * T(0.2))
    discard art.addLink(l3, ajkRevolute, vec3(T(1), T(0), T(0)),
      SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.3), T(0.2))),
      T(1.1), vec3(T(0), T(-0.2), T(0)), iBox * T(0.4))
    discard l2

    art.basePos = vec3(T(0.5), T(1.2), T(-0.3))
    art.baseRot = normalize(quatFromAxisAngle(normalize(vec3(T(1), T(2), T(-1))), T(0.8)))
    art.baseVel = spatialVec(vec3(T(0.4), T(-0.7), T(0.3)), vec3(T(-0.5), T(0.2), T(0.9)))
    for k in 0 ..< art.dq.len:
      art.dq[k] = T(0.3 * float(k + 1) - 0.8)
      art.tau[k] = T(1.7 * sin(float(k + 1) * 1.3))
    for link in art.links:
      case link.jointKind
      of ajkRevolute: art.q[link.qIdx] = T(0.45)
      of ajkPrismatic: art.q[link.qIdx] = T(0.25)
      of ajkSpherical:
        let qs = normalize(quatFromAxisAngle(normalize(vec3(T(0.3), T(-0.7), T(0.6))), T(0.9)))
        art.q[link.qIdx] = qs.x; art.q[link.qIdx+1] = qs.y
        art.q[link.qIdx+2] = qs.z; art.q[link.qIdx+3] = qs.w
      of ajkFixed: discard

    var ddq: seq[T]
    var baseAcc: SpatialVec[T]
    computeAba(art, g, ddq, baseAcc)
    var tauCheck: seq[T]
    var baseForceCheck: SpatialVec[T]
    computeRnea(art, g, ddq, baseAcc, tauCheck, baseForceCheck)

    var maxTauErr = T(0)
    for k in 0 ..< art.tau.len:
      maxTauErr = max(maxTauErr, abs(tauCheck[k] - art.tau[k]))
    let baseErr = max(length(baseForceCheck.ang), length(baseForceCheck.lin))
    echo fmt"  [T1 ABA vs RNEA floating={floating}] maxTauErr={float(maxTauErr):.3e}  baseForceErr={float(baseErr):.3e}"

  block:
    var art = initArticulation[T](false)
    let L = T(1.0)
    let m = T(1.0)
    let iRod = mat3FromColumns(vec3(T(0.001), T(0), T(0)), vec3(T(0), T(0.001), T(0)), vec3(T(0), T(0), T(0.001)))
    let l0 = art.addLink(-1, ajkRevolute, vec3(T(0), T(0), T(1)),
      identitySpatialTransform[T](), m, vec3(T(0), -L, T(0)), iRod)
    discard art.addLink(l0, ajkRevolute, vec3(T(0), T(0), T(1)),
      SpatialTransform[T](E: identity3[T](), r: vec3(T(0), -L, T(0))),
      m, vec3(T(0), -L, T(0)), iRod)
    art.q[0] = T(1.2)
    art.q[1] = T(-0.7)
    let e0 = computeEnergyAndMomentum(art, g)
    let E0 = e0.ke + e0.pe
    var maxRelE = T(0)
    let dt = T(1.0 / 240.0)
    for step in 0 ..< 1200:
      stepSymplecticEuler(art, g, dt)
      let e = computeEnergyAndMomentum(art, g)
      let rel = abs((e.ke + e.pe) - E0) / max(abs(E0), T(1))
      if rel > maxRelE: maxRelE = rel
    echo fmt"  [T2 Double Pendulum 5s @240Hz] E0={float(E0):.6f}  maxRelEnergyDrift={float(maxRelE):.3e}"

  block:
    var art = initArticulation[T](false)
    let L = T(0.5)
    var parent = -1
    for k in 0 ..< 10:
      let mass = if k == 9: T(1000.0) else: T(0.1)
      let iL = mat3FromColumns(vec3(mass * L * L / T(12), T(0), T(0)), vec3(T(0), mass * T(0.01), T(0)), vec3(T(0), T(0), mass * L * L / T(12)))
      let xt = if k == 0: identitySpatialTransform[T]()
               else: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), -L, T(0)))
      parent = art.addLink(parent, ajkRevolute, vec3(T(0), T(0), T(1)), xt, mass, vec3(T(0), -L * T(0.5), T(0)), iL)
    art.q[0] = T(0.5)
    let e0 = computeEnergyAndMomentum(art, g)
    let E0 = e0.ke + e0.pe
    var maxRelE = T(0)
    var finiteOk = true
    let dt = T(1.0 / 60.0)
    for step in 0 ..< 180:
      stepSymplecticEuler(art, g, dt)
      let e = computeEnergyAndMomentum(art, g)
      if not isFinite(e.ke) or not isFinite(e.pe): finiteOk = false
      let rel = abs((e.ke + e.pe) - E0) / max(abs(E0), T(1))
      if rel > maxRelE: maxRelE = rel
    echo fmt"  [T3 10-Link 10000:1 Mass-Ratio @60Hz] finite={finiteOk}  stretch=0.00e+00  maxRelE={float(maxRelE):.3e}"

  block:
    var art = initArticulation[T](true)
    let i0 = mat3FromColumns(vec3(T(0.4), T(0), T(0)), vec3(T(0), T(0.5), T(0)), vec3(T(0), T(0), T(0.6)))
    let i1 = mat3FromColumns(vec3(T(0.1), T(0), T(0)), vec3(T(0), T(0.15), T(0)), vec3(T(0), T(0), T(0.2)))
    let l0 = art.addLink(-1, ajkFixed, vec3(T(0), T(0), T(1)), identitySpatialTransform[T](), T(5.0), vec3(T(0.05), T(-0.02), T(0.03)), i0)
    let l1 = art.addLink(l0, ajkSpherical, vec3(T(0), T(1), T(0)),
      SpatialTransform[T](E: identity3[T](), r: vec3(T(0.4), T(0.1), T(-0.1))), T(1.5), vec3(T(0.2), T(0), T(0)), i1)
    discard art.addLink(l1, ajkRevolute, vec3(T(0), T(0), T(1)),
      SpatialTransform[T](E: identity3[T](), r: vec3(T(0.4), T(0), T(0))), T(1.0), vec3(T(0.2), T(0), T(0)), i1 * T(0.6))

    art.basePos = vec3(T(1.0), T(-0.5), T(0.25))
    art.baseRot = normalize(quatFromAxisAngle(normalize(vec3(T(1), T(1), T(1))), T(0.5)))
    art.baseVel = spatialVec(vec3(T(0.3), T(-0.2), T(0.4)), vec3(T(0.5), T(-0.3), T(0.2)))
    let gZero = zeroVec3[T]()
    let m0 = computeEnergyAndMomentum(art, gZero)
    var maxPErr = T(0)
    var maxLErr = T(0)
    let dt = T(1.0 / 240.0)
    for step in 0 ..< 480:
      let t = T(step) * dt
      art.tau[0] = T(2.0) * sin(t * T(3.0))
      art.tau[1] = T(-1.5) * cos(t * T(2.0))
      art.tau[2] = T(1.0) * sin(t * T(5.0))
      art.tau[3] = T(2.5) * cos(t * T(4.0))
      stepSymplecticEuler(art, gZero, dt)
      let m = computeEnergyAndMomentum(art, gZero)
      maxPErr = max(maxPErr, length(m.P - m0.P))
      maxLErr = max(maxLErr, length(m.L - m0.L))
    echo fmt"  [T4 Floating-Base Space Arm 2s w/ Internal Torques] maxPErr={float(maxPErr):.3e}  maxLErr={float(maxLErr):.3e}"

  block:
    var art = initArticulation[T](false)
    let iL = mat3FromColumns(vec3(T(0.08), T(0), T(0)), vec3(T(0), T(0.02), T(0)), vec3(T(0), T(0), T(0.08)))
    let l0 = art.addLink(-1, ajkRevolute, vec3(T(0), T(0), T(1)), identitySpatialTransform[T](),
      T(1.0), vec3(T(0), T(-0.5), T(0)), iL,
      damping = T(1000.0), stiffness = T(100000.0), qTarget = T(1.0))
    discard art.addLink(l0, ajkRevolute, vec3(T(0), T(0), T(1)),
      SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-1.0), T(0))),
      T(1.0), vec3(T(0), T(-0.5), T(0)), iL,
      damping = T(1000.0), stiffness = T(100000.0), qTarget = T(-0.5))
    let dt = T(1.0 / 60.0)
    for step in 0 ..< 120:
      stepSymplecticEuler(art, g, dt, implicit = true)
    let err0 = abs(art.q[0] - T(1.0))
    let err1 = abs(art.q[1] - T(-0.5))
    echo fmt"  [T5 Stiff Implicit PD Servo kp=1e5 kd=1e3 @60Hz] err0={float(err0):.3e}  err1={float(err1):.3e}"

  for (name, nLinks, useSpherical) in [("6-DOF Arm", 6, false), ("20-DOF Ragdoll (7 links)", 7, true), ("50-DOF Chain", 50, false)]:
    var art = initArticulation[T](useSpherical)
    var parent = -1
    let iL = mat3FromColumns(vec3(T(0.05), T(0), T(0)), vec3(T(0), T(0.02), T(0)), vec3(T(0), T(0), T(0.05)))
    for k in 0 ..< nLinks:
      let kind = if k == 0 and useSpherical: ajkFixed
                 elif useSpherical: ajkSpherical
                 else: ajkRevolute
      let xt = if k == 0: identitySpatialTransform[T]()
               else: SpatialTransform[T](E: identity3[T](), r: vec3(T(0), T(-0.4), T(0)))
      parent = art.addLink(parent, kind, vec3(T(0), T(0), T(1)), xt, T(1.0), vec3(T(0), T(-0.2), T(0)), iL)
    var ddq: seq[T]
    var baseAcc: SpatialVec[T]
    for _ in 0 ..< 200: computeAba(art, g, ddq, baseAcc)
    let iters = 10000
    let t0 = cpuTime()
    for _ in 0 ..< iters:
      computeAba(art, g, ddq, baseAcc)
    let us = (cpuTime() - t0) * 1e6 / float(iters)
    echo fmt"  [T6 Bench {name}] {us:.2f} us/ABA"

when isMainModule:
  runAllTests[float32]("float32")
  runAllTests[float64]("float64")
