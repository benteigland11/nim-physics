## Pure-Nim Generic 6D Plucker Spatial Algebra & Featherstone O(n) ABA / RNEA Library.
##
## Parameterized over `T: SomeFloat` (float32 and float64) with zero external dependencies:
## - 3D vectors, 3x3 matrices, unit quaternions, and 6D Plucker spatial vectors/transforms/inertias
## - Unified fixed-base and floating-base O(n) Articulated Body Algorithm (ABA) with implicit PD servos
## - O(n) Recursive Newton-Euler Algorithm (RNEA) inverse dynamics
## - O(d)/O(n) Featherstone impulse propagation reusing Pass 2 cached factors
## - Symplectic Euler and true 4-component Quaternion-ODE RK4 integrators

import std/math

type
  FVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  FMat3*[T: SomeFloat] = object
    cols*: array[3, FVec3[T]]

  FQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  SpatialVec*[T: SomeFloat] = object
    ang*: FVec3[T]
    lin*: FVec3[T]

  SpatialTransform*[T: SomeFloat] = object
    E*: FMat3[T]   ## R_{BA}: rotates 3D vectors from frame A to frame B
    r*: FVec3[T]   ## O_B - O_A expressed in frame A

  SpatialInertia*[T: SomeFloat] = object
    I*: FMat3[T]   ## Rotational inertia about link origin
    H*: FMat3[T]   ## Coupling block (m * [c]_x for rigid bodies)
    M*: FMat3[T]   ## Translational mass block (m * I_3 for rigid bodies)

  Cholesky6*[T: SomeFloat] = object
    L*: array[6, array[6, T]]

  AbaJointKind* = enum
    ajFixed
    ajRevolute
    ajPrismatic
    ajSpherical

  AbaLinkDef*[T: SomeFloat] = object
    parent*: int32
    jointKind*: AbaJointKind
    axis*: FVec3[T]
    xTree*: SpatialTransform[T]
    mass*: T
    com*: FVec3[T]
    inertiaCom*: FMat3[T]
    armature*: T
    damping*: T
    stiffness*: T
    targetPos*: T

  AbaTree*[T: SomeFloat] = object
    floatingBase*: bool
    links*: seq[AbaLinkDef[T]]
    basePos*: FVec3[T]
    baseRot*: FQuat[T]
    baseVel*: SpatialVec[T]
    q*: seq[T]
    dq*: seq[T]
    tau*: seq[T]
    qOffset*: seq[int32]
    vOffset*: seq[int32]
    nQ*, nV*: int
    xParent*, xWorld*: seq[SpatialTransform[T]]
    qWorld*: seq[FQuat[T]]
    v*, c*, pA*, a*, fExt*, fImp*, dV*: seq[SpatialVec[T]]
    IA*: seq[SpatialInertia[T]]
    U1*: seq[SpatialVec[T]]
    D1*, u1*: seq[T]
    U3*: seq[array[3, SpatialVec[T]]]
    D3inv*: seq[FMat3[T]]
    u3*: seq[FVec3[T]]
    cholBase*: Cholesky6[T]
    impPath*: seq[int32]
    impStamp*: seq[uint32]
    curStamp*: uint32
    impMu1*: seq[T]
    impMu3*: seq[FVec3[T]]
    linkInertia*: seq[SpatialInertia[T]]
    qTree*: seq[FQuat[T]]
    ddqBuf*: seq[T]
    rneaF*: seq[SpatialVec[T]]

  AbaEnergyMomentum*[T: SomeFloat] = object
    ke*: T
    pe*: T
    linearMomentum*: FVec3[T]
    angularMomentum*: FVec3[T]

func abaEps*[T: SomeFloat](): T {.inline.} =
  when T is float32:
    T(1.1920929e-7)
  else:
    T(2.220446049250313e-16)

# --- 3D Vector, Matrix, Quaternion Math ---

func fVec3*[T: SomeFloat](x, y, z: T): FVec3[T] {.inline.} =
  FVec3[T](x: x, y: y, z: z)

func zeroFVec3*[T: SomeFloat](): FVec3[T] {.inline.} =
  FVec3[T](x: T(0), y: T(0), z: T(0))

func unitZFVec3*[T: SomeFloat](): FVec3[T] {.inline.} =
  FVec3[T](x: T(0), y: T(0), z: T(1))

func `+`*[T: SomeFloat](a, b: FVec3[T]): FVec3[T] {.inline.} =
  FVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: FVec3[T]): FVec3[T] {.inline.} =
  FVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](a: FVec3[T]): FVec3[T] {.inline.} =
  FVec3[T](x: -a.x, y: -a.y, z: -a.z)

func `*`*[T: SomeFloat](a: FVec3[T]; s: T): FVec3[T] {.inline.} =
  FVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func dot*[T: SomeFloat](a, b: FVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: FVec3[T]): FVec3[T] {.inline.} =
  FVec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func lengthSq*[T: SomeFloat](v: FVec3[T]): T {.inline.} =
  dot(v, v)

func length*[T: SomeFloat](v: FVec3[T]): T {.inline.} =
  sqrt(lengthSq(v))

func normalizeSafe*[T: SomeFloat](v: FVec3[T]): FVec3[T] {.inline.} =
  let l2 = lengthSq(v)
  if l2 <= abaEps[T]() * abaEps[T]():
    return zeroFVec3[T]()
  v * (T(1) / sqrt(l2))

func fMat3FromCols*[T: SomeFloat](c0, c1, c2: FVec3[T]): FMat3[T] {.inline.} =
  FMat3[T](cols: [c0, c1, c2])

func identityFMat3*[T: SomeFloat](): FMat3[T] {.inline.} =
  FMat3[T](cols: [
    fVec3(T(1), T(0), T(0)),
    fVec3(T(0), T(1), T(0)),
    fVec3(T(0), T(0), T(1)),
  ])

func `+`*[T: SomeFloat](a, b: FMat3[T]): FMat3[T] {.inline.} =
  FMat3[T](cols: [a.cols[0] + b.cols[0], a.cols[1] + b.cols[1], a.cols[2] + b.cols[2]])

func `-`*[T: SomeFloat](a, b: FMat3[T]): FMat3[T] {.inline.} =
  FMat3[T](cols: [a.cols[0] - b.cols[0], a.cols[1] - b.cols[1], a.cols[2] - b.cols[2]])

func `*`*[T: SomeFloat](m: FMat3[T]; s: T): FMat3[T] {.inline.} =
  FMat3[T](cols: [m.cols[0] * s, m.cols[1] * s, m.cols[2] * s])

func `*`*[T: SomeFloat](m: FMat3[T]; v: FVec3[T]): FVec3[T] {.inline.} =
  m.cols[0] * v.x + m.cols[1] * v.y + m.cols[2] * v.z

func `*`*[T: SomeFloat](a, b: FMat3[T]): FMat3[T] {.inline.} =
  FMat3[T](cols: [a * b.cols[0], a * b.cols[1], a * b.cols[2]])

func transpose*[T: SomeFloat](m: FMat3[T]): FMat3[T] {.inline.} =
  FMat3[T](cols: [
    fVec3(m.cols[0].x, m.cols[1].x, m.cols[2].x),
    fVec3(m.cols[0].y, m.cols[1].y, m.cols[2].y),
    fVec3(m.cols[0].z, m.cols[1].z, m.cols[2].z),
  ])

func skew*[T: SomeFloat](v: FVec3[T]): FMat3[T] {.inline.} =
  FMat3[T](cols: [
    fVec3(T(0), v.z, -v.y),
    fVec3(-v.z, T(0), v.x),
    fVec3(v.y, -v.x, T(0)),
  ])

func outer*[T: SomeFloat](a, b: FVec3[T]): FMat3[T] {.inline.} =
  FMat3[T](cols: [a * b.x, a * b.y, a * b.z])

func fQuat*[T: SomeFloat](x, y, z, w: T): FQuat[T] {.inline.} =
  FQuat[T](x: x, y: y, z: z, w: w)

func identityFQuat*[T: SomeFloat](): FQuat[T] {.inline.} =
  FQuat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func conj*[T: SomeFloat](q: FQuat[T]): FQuat[T] {.inline.} =
  FQuat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)

func `*`*[T: SomeFloat](a, b: FQuat[T]): FQuat[T] {.inline.} =
  FQuat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  )

func normalize*[T: SomeFloat](q: FQuat[T]): FQuat[T] {.inline.} =
  let n2 = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if n2 <= abaEps[T]() * abaEps[T]():
    return identityFQuat[T]()
  let invN = T(1) / sqrt(n2)
  FQuat[T](x: q.x * invN, y: q.y * invN, z: q.z * invN, w: q.w * invN)

func rotate*[T: SomeFloat](q: FQuat[T]; v: FVec3[T]): FVec3[T] {.inline.} =
  let u = fVec3(q.x, q.y, q.z)
  let t = cross(u, v) * T(2)
  v + t * q.w + cross(u, t)

func quatFromAxisAngle*[T: SomeFloat](axis: FVec3[T]; angle: T): FQuat[T] {.inline.} =
  let a = normalizeSafe(axis)
  if lengthSq(a) == T(0):
    return identityFQuat[T]()
  let half = angle * T(0.5)
  let s = sin(half)
  FQuat[T](x: a.x * s, y: a.y * s, z: a.z * s, w: cos(half))

func quatFromRotVec*[T: SomeFloat](r: FVec3[T]): FQuat[T] {.inline.} =
  let theta = length(r)
  if theta <= abaEps[T]():
    return normalize(fQuat(r.x * T(0.5), r.y * T(0.5), r.z * T(0.5), T(1)))
  let half = theta * T(0.5)
  let s = sin(half) / theta
  fQuat(r.x * s, r.y * s, r.z * s, cos(half))

func toFMat3*[T: SomeFloat](q: FQuat[T]): FMat3[T] {.inline.} =
  let xx = q.x * q.x; let yy = q.y * q.y; let zz = q.z * q.z
  let xy = q.x * q.y; let xz = q.x * q.z; let yz = q.y * q.z
  let wx = q.w * q.x; let wy = q.w * q.y; let wz = q.w * q.z
  FMat3[T](cols: [
    fVec3(T(1) - T(2) * (yy + zz), T(2) * (xy + wz), T(2) * (xz - wy)),
    fVec3(T(2) * (xy - wz), T(1) - T(2) * (xx + zz), T(2) * (yz + wx)),
    fVec3(T(2) * (xz + wy), T(2) * (yz - wx), T(1) - T(2) * (xx + yy)),
  ])

func mat3ToQuat*[T: SomeFloat](m: FMat3[T]): FQuat[T] =
  let m00 = m.cols[0].x; let m10 = m.cols[0].y; let m20 = m.cols[0].z
  let m01 = m.cols[1].x; let m11 = m.cols[1].y; let m21 = m.cols[1].z
  let m02 = m.cols[2].x; let m12 = m.cols[2].y; let m22 = m.cols[2].z
  let tr = m00 + m11 + m22
  if tr > T(0):
    let s = sqrt(tr + T(1)) * T(2)
    normalize(fQuat((m21 - m12) / s, (m02 - m20) / s, (m10 - m01) / s, T(0.25) * s))
  elif m00 > m11 and m00 > m22:
    let s = sqrt(T(1) + m00 - m11 - m22) * T(2)
    normalize(fQuat(T(0.25) * s, (m01 + m10) / s, (m02 + m20) / s, (m21 - m12) / s))
  elif m11 > m22:
    let s = sqrt(T(1) + m11 - m00 - m22) * T(2)
    normalize(fQuat((m01 + m10) / s, T(0.25) * s, (m12 + m21) / s, (m02 - m20) / s))
  else:
    let s = sqrt(T(1) + m22 - m00 - m11) * T(2)
    normalize(fQuat((m02 + m20) / s, (m12 + m21) / s, T(0.25) * s, (m10 - m01) / s))

# --- 6D Plucker Spatial Algebra ---

func zeroSpatialVec*[T: SomeFloat](): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: zeroFVec3[T](), lin: zeroFVec3[T]())

func spatialVec*[T: SomeFloat](ang, lin: FVec3[T]): SpatialVec[T] {.inline.} =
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

func identitySpatialTransform*[T: SomeFloat](): SpatialTransform[T] {.inline.} =
  SpatialTransform[T](E: identityFMat3[T](), r: zeroFVec3[T]())

func compose*[T: SomeFloat](xCB, xBA: SpatialTransform[T]): SpatialTransform[T] {.inline.} =
  SpatialTransform[T](E: xCB.E * xBA.E, r: xBA.r + transpose(xBA.E) * xCB.r)

func applyMotion*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: X.E * v.ang, lin: X.E * (v.lin - cross(X.r, v.ang)))

func applyMotionInv*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  let Et = transpose(X.E)
  let wA = Et * v.ang
  SpatialVec[T](ang: wA, lin: Et * v.lin + cross(X.r, wA))

func applyForce*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: X.E * (f.ang - cross(X.r, f.lin)), lin: X.E * f.lin)

func applyForceInv*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  let Et = transpose(X.E)
  let fA = Et * f.lin
  SpatialVec[T](ang: Et * f.ang + cross(X.r, fA), lin: fA)

func crossMotion*[T: SomeFloat](v1, v2: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: cross(v1.ang, v2.ang), lin: cross(v1.ang, v2.lin) + cross(v1.lin, v2.ang))

func crossForce*[T: SomeFloat](v, f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: cross(v.ang, f.ang) + cross(v.lin, f.lin), lin: cross(v.ang, f.lin))

func rigidBodySpatialInertia*[T: SomeFloat](mass: T; com: FVec3[T]; inertiaCom: FMat3[T]): SpatialInertia[T] {.inline.} =
  let cx = skew(com)
  let h = cx * mass
  let io = inertiaCom + cx * transpose(cx) * mass
  let mMat = fMat3FromCols(fVec3(mass, T(0), T(0)), fVec3(T(0), mass, T(0)), fVec3(T(0), T(0), mass))
  SpatialInertia[T](I: io, H: h, M: mMat)

func `+`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.} =
  SpatialInertia[T](I: a.I + b.I, H: a.H + b.H, M: a.M + b.M)

func `-`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.} =
  SpatialInertia[T](I: a.I - b.I, H: a.H - b.H, M: a.M - b.M)

func `*`*[T: SomeFloat](Ia: SpatialInertia[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  SpatialVec[T](ang: Ia.I * v.ang + Ia.H * v.lin, lin: transpose(Ia.H) * v.ang + Ia.M * v.lin)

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

func solveSpd3*[T: SomeFloat](A: FMat3[T]; b: FVec3[T]): FVec3[T] {.inline.} =
  let a00 = A.cols[0].x; let a10 = A.cols[0].y; let a20 = A.cols[0].z
  let a11 = A.cols[1].y; let a21 = A.cols[1].z; let a22 = A.cols[2].z
  let l00 = sqrt(max(a00, abaEps[T]()))
  let l10 = a10 / l00
  let l20 = a20 / l00
  let l11 = sqrt(max(a11 - l10 * l10, abaEps[T]()))
  let l21 = (a21 - l20 * l10) / l11
  let l22 = sqrt(max(a22 - l20 * l20 - l21 * l21, abaEps[T]()))
  let y0 = b.x / l00
  let y1 = (b.y - l10 * y0) / l11
  let y2 = (b.z - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) / l11
  let x0 = (y0 - l10 * x1 - l20 * x2) / l00
  fVec3(x0, x1, x2)

func invSpd3*[T: SomeFloat](A: FMat3[T]): FMat3[T] {.inline.} =
  fMat3FromCols(
    solveSpd3(A, fVec3(T(1), T(0), T(0))),
    solveSpd3(A, fVec3(T(0), T(1), T(0))),
    solveSpd3(A, fVec3(T(0), T(0), T(1))),
  )

func factorSpd6*[T: SomeFloat](Ia: SpatialInertia[T]): Cholesky6[T] =
  var a: array[6, array[6, T]]
  for j in 0 .. 2:
    a[0][j] = Ia.I.cols[j].x; a[1][j] = Ia.I.cols[j].y; a[2][j] = Ia.I.cols[j].z
    a[0][j + 3] = Ia.H.cols[j].x; a[1][j + 3] = Ia.H.cols[j].y; a[2][j + 3] = Ia.H.cols[j].z
    a[3][j + 3] = Ia.M.cols[j].x; a[4][j + 3] = Ia.M.cols[j].y; a[5][j + 3] = Ia.M.cols[j].z
  for i in 0 .. 2:
    for j in 0 .. 2:
      a[i + 3][j] = a[j][i + 3]
  for i in 0 .. 5:
    for j in 0 .. i:
      var s = a[i][j]
      for k in 0 ..< j:
        s -= result.L[i][k] * result.L[j][k]
      if i == j:
        result.L[i][j] = sqrt(max(s, abaEps[T]()))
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
    for k in i + 1 .. 5:
      s -= c.L[k][i] * x[k]
    x[i] = s / c.L[i][i]
  SpatialVec[T](ang: fVec3(x[0], x[1], x[2]), lin: fVec3(x[3], x[4], x[5]))

# --- Tree Construction & Kinematics ---

func defaultAbaLinkDef*[T: SomeFloat](
  parent: int32;
  jointKind: AbaJointKind;
  mass: T;
  inertiaCom: FMat3[T];
  xTree: SpatialTransform[T] = identitySpatialTransform[T]();
  axis: FVec3[T] = unitZFVec3[T]();
  com: FVec3[T] = zeroFVec3[T]();
): AbaLinkDef[T] {.inline.} =
  AbaLinkDef[T](
    parent: parent, jointKind: jointKind, axis: axis, xTree: xTree,
    mass: mass, com: com, inertiaCom: inertiaCom,
    armature: T(0), damping: T(0), stiffness: T(0), targetPos: T(0),
  )

func initAbaTree*[T: SomeFloat](
  floatingBase: bool = false;
  basePos: FVec3[T] = zeroFVec3[T]();
  baseRot: FQuat[T] = identityFQuat[T]();
): AbaTree[T] =
  result.floatingBase = floatingBase
  result.basePos = basePos
  result.baseRot = normalize(baseRot)
  result.baseVel = zeroSpatialVec[T]()

proc ensureScratch[T: SomeFloat](tree: var AbaTree[T]) =
  let n = tree.links.len
  if tree.xParent.len != n: tree.xParent.setLen(n)
  if tree.xWorld.len != n: tree.xWorld.setLen(n)
  if tree.qWorld.len != n: tree.qWorld.setLen(n)
  if tree.v.len != n: tree.v.setLen(n)
  if tree.c.len != n: tree.c.setLen(n)
  if tree.pA.len != n: tree.pA.setLen(n)
  if tree.a.len != n: tree.a.setLen(n)
  if tree.fExt.len != n: tree.fExt.setLen(n)
  if tree.fImp.len != n: tree.fImp.setLen(n)
  if tree.dV.len != n: tree.dV.setLen(n)
  if tree.IA.len != n: tree.IA.setLen(n)
  if tree.U1.len != n: tree.U1.setLen(n)
  if tree.D1.len != n: tree.D1.setLen(n)
  if tree.u1.len != n: tree.u1.setLen(n)
  if tree.U3.len != n: tree.U3.setLen(n)
  if tree.D3inv.len != n: tree.D3inv.setLen(n)
  if tree.u3.len != n: tree.u3.setLen(n)
  if tree.impPath.len != n: tree.impPath.setLen(n)
  if tree.impStamp.len != n: tree.impStamp.setLen(n)
  if tree.impMu1.len != n: tree.impMu1.setLen(n)
  if tree.impMu3.len != n: tree.impMu3.setLen(n)
  if tree.linkInertia.len != n: tree.linkInertia.setLen(n)
  if tree.qTree.len != n: tree.qTree.setLen(n)
  if tree.rneaF.len != n: tree.rneaF.setLen(n)
  if tree.ddqBuf.len != tree.nV: tree.ddqBuf.setLen(tree.nV)

proc addLink*[T: SomeFloat](tree: var AbaTree[T]; def: AbaLinkDef[T]): int32 =
  let idx = int32(tree.links.len)
  assert def.parent < idx, "Links must be added in topological order (parent < idx)"
  var d = def
  if d.jointKind in {ajRevolute, ajPrismatic}:
    let ax = normalizeSafe(d.axis)
    d.axis = if lengthSq(ax) > T(0): ax else: unitZFVec3[T]()
  tree.qOffset.add(int32(tree.q.len))
  tree.vOffset.add(int32(tree.dq.len))
  if not (idx == 0 and tree.floatingBase):
    case d.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      tree.q.add(T(0)); tree.dq.add(T(0)); tree.tau.add(T(0))
    of ajSpherical:
      tree.q.add([T(0), T(0), T(0), T(1)])
      tree.dq.add([T(0), T(0), T(0)])
      tree.tau.add([T(0), T(0), T(0)])
  tree.nQ = tree.q.len
  tree.nV = tree.dq.len
  tree.links.add(d)
  tree.ensureScratch()
  tree.linkInertia[idx] = rigidBodySpatialInertia(d.mass, d.com, d.inertiaCom)
  tree.qTree[idx] = mat3ToQuat(transpose(d.xTree.E))
  tree.fExt[idx] = zeroSpatialVec[T]()
  idx

func jointSubspace1*[T: SomeFloat](link: AbaLinkDef[T]): SpatialVec[T] {.inline.} =
  case link.jointKind
  of ajRevolute: spatialVec(link.axis, zeroFVec3[T]())
  of ajPrismatic: spatialVec(zeroFVec3[T](), link.axis)
  else: zeroSpatialVec[T]()

proc forwardKinematics*[T: SomeFloat](tree: var AbaTree[T]) =
  tree.ensureScratch()
  let n = tree.links.len
  for i in 0 ..< n:
    let link = tree.links[i]
    if i == 0 and tree.floatingBase:
      let q0 = normalize(tree.baseRot)
      tree.baseRot = q0
      tree.qWorld[0] = q0
      tree.xParent[0] = SpatialTransform[T](E: toFMat3(conj(q0)), r: tree.basePos)
      tree.xWorld[0] = tree.xParent[0]
      tree.v[0] = tree.baseVel
      tree.c[0] = zeroSpatialVec[T]()
    else:
      let qOff = tree.qOffset[i]
      let vOff = tree.vOffset[i]
      var xJ = identitySpatialTransform[T]()
      var qJ = identityFQuat[T]()
      case link.jointKind
      of ajFixed: discard
      of ajRevolute:
        qJ = quatFromAxisAngle(link.axis, tree.q[qOff])
        xJ = SpatialTransform[T](E: toFMat3(conj(qJ)), r: zeroFVec3[T]())
      of ajPrismatic:
        xJ = SpatialTransform[T](E: identityFMat3[T](), r: link.axis * tree.q[qOff])
      of ajSpherical:
        qJ = normalize(fQuat(tree.q[qOff], tree.q[qOff + 1], tree.q[qOff + 2], tree.q[qOff + 3]))
        xJ = SpatialTransform[T](E: toFMat3(conj(qJ)), r: zeroFVec3[T]())
      tree.xParent[i] = compose(xJ, link.xTree)
      if link.parent < 0:
        let qw = normalize(tree.qTree[i] * qJ)
        tree.qWorld[i] = qw
        tree.xWorld[i] = SpatialTransform[T](E: toFMat3(conj(qw)), r: tree.xParent[i].r)
      else:
        let p = int(link.parent)
        let qw = normalize(tree.qWorld[p] * tree.qTree[i] * qJ)
        tree.qWorld[i] = qw
        let posW = tree.xWorld[p].r + rotate(tree.qWorld[p], tree.xParent[i].r)
        tree.xWorld[i] = SpatialTransform[T](E: toFMat3(conj(qw)), r: posW)
      var vJ = zeroSpatialVec[T]()
      case link.jointKind
      of ajFixed: discard
      of ajRevolute: vJ = spatialVec(link.axis * tree.dq[vOff], zeroFVec3[T]())
      of ajPrismatic: vJ = spatialVec(zeroFVec3[T](), link.axis * tree.dq[vOff])
      of ajSpherical: vJ = spatialVec(fVec3(tree.dq[vOff], tree.dq[vOff + 1], tree.dq[vOff + 2]), zeroFVec3[T]())
      if link.parent < 0:
        tree.v[i] = vJ
        tree.c[i] = zeroSpatialVec[T]()
      else:
        let vParent = applyMotion(tree.xParent[i], tree.v[link.parent])
        tree.v[i] = vParent + vJ
        tree.c[i] = crossMotion(tree.v[i], vJ)

proc finalizeTree*[T: SomeFloat](tree: var AbaTree[T]) =
  tree.ensureScratch()
  for i in 0 ..< tree.links.len:
    tree.linkInertia[i] = rigidBodySpatialInertia(tree.links[i].mass, tree.links[i].com, tree.links[i].inertiaCom)
    tree.qTree[i] = mat3ToQuat(transpose(tree.links[i].xTree.E))
  tree.forwardKinematics()

# --- O(n) ABA & O(n) RNEA ---

proc computeAba*[T: SomeFloat](
  tree: var AbaTree[T];
  gravity: FVec3[T];
  outBaseAcc: var SpatialVec[T];
  outDdq: var seq[T];
  dtImplicit: T = T(0);
) =
  tree.ensureScratch()
  if outDdq.len != tree.nV: outDdq.setLen(tree.nV)
  outBaseAcc = zeroSpatialVec[T]()
  let n = tree.links.len
  if n == 0: return
  tree.forwardKinematics()
  for i in 0 ..< n:
    let Ii = tree.linkInertia[i]
    tree.IA[i] = Ii
    tree.pA[i] = crossForce(tree.v[i], Ii * tree.v[i]) - tree.fExt[i]

  for i in countdown(n - 1, 0):
    let link = tree.links[i]
    if i == 0 and tree.floatingBase:
      tree.cholBase = factorSpd6(tree.IA[0])
      break
    var IaParent = tree.IA[i]
    var paParent = tree.pA[i]
    case link.jointKind
    of ajFixed:
      paParent = tree.pA[i] + tree.IA[i] * tree.c[i]
    of ajRevolute, ajPrismatic:
      let qOff = tree.qOffset[i]; let vOff = tree.vOffset[i]
      let S = jointSubspace1(link)
      let U = tree.IA[i] * S
      let qv = tree.q[qOff]; let dqv = tree.dq[vOff]
      var tauEff = tree.tau[vOff] - link.damping * dqv - link.stiffness * (qv - link.targetPos)
      var D = dot(S, U) + link.armature
      if dtImplicit > T(0):
        tauEff -= link.stiffness * dtImplicit * dqv
        D += dtImplicit * link.damping + dtImplicit * dtImplicit * link.stiffness
      let u = tauEff - dot(S, tree.pA[i])
      tree.U1[i] = U; tree.D1[i] = D; tree.u1[i] = u
      if link.parent >= 0:
        let invD = T(1) / D
        IaParent = tree.IA[i] - SpatialInertia[T](
          I: outer(U.ang, U.ang) * invD,
          H: outer(U.ang, U.lin) * invD,
          M: outer(U.lin, U.lin) * invD,
        )
        paParent = tree.pA[i] + IaParent * tree.c[i] + U * (u * invD)
    of ajSpherical:
      let vOff = tree.vOffset[i]
      let Ht = transpose(tree.IA[i].H)
      let U0 = spatialVec(tree.IA[i].I.cols[0], Ht.cols[0])
      let U1 = spatialVec(tree.IA[i].I.cols[1], Ht.cols[1])
      let U2 = spatialVec(tree.IA[i].I.cols[2], Ht.cols[2])
      tree.U3[i] = [U0, U1, U2]
      let diagAdd = link.armature + (if dtImplicit > T(0): dtImplicit * link.damping else: T(0))
      let D3 = tree.IA[i].I + fMat3FromCols(fVec3(diagAdd, T(0), T(0)), fVec3(T(0), diagAdd, T(0)), fVec3(T(0), T(0), diagAdd))
      let D3i = invSpd3(D3)
      tree.D3inv[i] = D3i
      let dq3 = fVec3(tree.dq[vOff], tree.dq[vOff + 1], tree.dq[vOff + 2])
      let tau3 = fVec3(tree.tau[vOff], tree.tau[vOff + 1], tree.tau[vOff + 2]) - dq3 * link.damping
      let u3 = tau3 - tree.pA[i].ang
      tree.u3[i] = u3
      if link.parent >= 0:
        let idInv = tree.IA[i].I * D3i
        IaParent = tree.IA[i] - SpatialInertia[T](I: idInv * tree.IA[i].I, H: idInv * tree.IA[i].H, M: Ht * D3i * tree.IA[i].H)
        let dInvU = D3i * u3
        paParent = tree.pA[i] + IaParent * tree.c[i] + (U0 * dInvU.x + U1 * dInvU.y + U2 * dInvU.z)
    if link.parent >= 0:
      let p = int(link.parent)
      tree.IA[p] = tree.IA[p] + transformInertiaToParent(tree.xParent[i], IaParent)
      tree.pA[p] = tree.pA[p] + applyForceInv(tree.xParent[i], paParent)

  let aGravBase = spatialVec(zeroFVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = tree.links[i]
    if i == 0 and tree.floatingBase:
      let a0Eff = solveChol6(tree.cholBase, -tree.pA[0])
      tree.a[0] = a0Eff
      outBaseAcc = spatialVec(a0Eff.ang, a0Eff.lin + tree.xWorld[0].E * gravity)
    else:
      let aParent = if link.parent < 0: aGravBase else: tree.a[link.parent]
      let aPrime = applyMotion(tree.xParent[i], aParent) + tree.c[i]
      case link.jointKind
      of ajFixed: tree.a[i] = aPrime
      of ajRevolute, ajPrismatic:
        let vOff = tree.vOffset[i]
        let qdd = (tree.u1[i] - dot(tree.U1[i], aPrime)) / tree.D1[i]
        outDdq[vOff] = qdd
        tree.a[i] = aPrime + jointSubspace1(link) * qdd
      of ajSpherical:
        let vOff = tree.vOffset[i]
        let uDotA = fVec3(dot(tree.U3[i][0], aPrime), dot(tree.U3[i][1], aPrime), dot(tree.U3[i][2], aPrime))
        let qdd3 = tree.D3inv[i] * (tree.u3[i] - uDotA)
        outDdq[vOff] = qdd3.x; outDdq[vOff + 1] = qdd3.y; outDdq[vOff + 2] = qdd3.z
        tree.a[i] = aPrime + spatialVec(qdd3, zeroFVec3[T]())

proc computeRnea*[T: SomeFloat](
  tree: var AbaTree[T];
  gravity: FVec3[T];
  baseAcc: SpatialVec[T];
  ddq: openArray[T];
  outBaseForce: var SpatialVec[T];
  outTau: var seq[T];
) =
  tree.ensureScratch()
  if outTau.len != tree.nV: outTau.setLen(tree.nV)
  outBaseForce = zeroSpatialVec[T]()
  let n = tree.links.len
  if n == 0: return
  tree.forwardKinematics()
  let aGravBase = spatialVec(zeroFVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = tree.links[i]
    if i == 0 and tree.floatingBase:
      tree.a[0] = spatialVec(baseAcc.ang, baseAcc.lin - tree.xWorld[0].E * gravity)
    else:
      let vOff = tree.vOffset[i]
      let aParent = if link.parent < 0: aGravBase else: tree.a[link.parent]
      let aPrime = applyMotion(tree.xParent[i], aParent) + tree.c[i]
      case link.jointKind
      of ajFixed: tree.a[i] = aPrime
      of ajRevolute, ajPrismatic: tree.a[i] = aPrime + jointSubspace1(link) * ddq[vOff]
      of ajSpherical: tree.a[i] = aPrime + spatialVec(fVec3(ddq[vOff], ddq[vOff + 1], ddq[vOff + 2]), zeroFVec3[T]())
    let Ii = tree.linkInertia[i]
    tree.rneaF[i] = Ii * tree.a[i] + crossForce(tree.v[i], Ii * tree.v[i]) - tree.fExt[i]

  for i in countdown(n - 1, 0):
    let link = tree.links[i]
    if i == 0 and tree.floatingBase:
      outBaseForce = tree.rneaF[0]
      break
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = tree.qOffset[i]; let vOff = tree.vOffset[i]
      outTau[vOff] = dot(jointSubspace1(link), tree.rneaF[i]) +
        link.armature * ddq[vOff] + link.damping * tree.dq[vOff] +
        link.stiffness * (tree.q[qOff] - link.targetPos)
    of ajSpherical:
      let vOff = tree.vOffset[i]
      let fAng = tree.rneaF[i].ang
      outTau[vOff] = fAng.x + link.armature * ddq[vOff] + link.damping * tree.dq[vOff]
      outTau[vOff + 1] = fAng.y + link.armature * ddq[vOff + 1] + link.damping * tree.dq[vOff + 1]
      outTau[vOff + 2] = fAng.z + link.armature * ddq[vOff + 2] + link.damping * tree.dq[vOff + 2]
    if link.parent >= 0:
      let p = int(link.parent)
      tree.rneaF[p] = tree.rneaF[p] + applyForceInv(tree.xParent[i], tree.rneaF[i])

# --- Integrators (Symplectic Euler & True 4-Component Quaternion-ODE RK4) ---

proc integratePositions*[T: SomeFloat](tree: var AbaTree[T]; dt: T) =
  if tree.floatingBase:
    tree.basePos = tree.basePos + rotate(tree.baseRot, tree.baseVel.lin) * dt
    tree.baseRot = normalize(tree.baseRot * quatFromRotVec(tree.baseVel.ang * dt))
  for i in 0 ..< tree.links.len:
    if i == 0 and tree.floatingBase: continue
    let link = tree.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      tree.q[tree.qOffset[i]] += tree.dq[tree.vOffset[i]] * dt
    of ajSpherical:
      let qOff = tree.qOffset[i]; let vOff = tree.vOffset[i]
      let qi = fQuat(tree.q[qOff], tree.q[qOff + 1], tree.q[qOff + 2], tree.q[qOff + 3])
      let w = fVec3(tree.dq[vOff], tree.dq[vOff + 1], tree.dq[vOff + 2])
      let qn = normalize(qi * quatFromRotVec(w * dt))
      tree.q[qOff] = qn.x; tree.q[qOff + 1] = qn.y; tree.q[qOff + 2] = qn.z; tree.q[qOff + 3] = qn.w
  tree.forwardKinematics()

proc stepSymplecticEuler*[T: SomeFloat](tree: var AbaTree[T]; gravity: FVec3[T]; dt: T; useImplicitPd: bool = true) =
  if dt <= T(0) or tree.links.len == 0: return
  tree.ensureScratch()
  var baseAcc = zeroSpatialVec[T]()
  computeAba(tree, gravity, baseAcc, tree.ddqBuf, dtImplicit = if useImplicitPd: dt else: T(0))
  if tree.floatingBase:
    tree.baseVel = tree.baseVel + baseAcc * dt
  for j in 0 ..< tree.nV:
    tree.dq[j] += tree.ddqBuf[j] * dt
  tree.integratePositions(dt)

type
  Rk4State[T: SomeFloat] = object
    q, dq: seq[T]
    basePos: FVec3[T]
    baseRot: FQuat[T]
    baseVel: SpatialVec[T]

  Rk4Deriv[T: SomeFloat] = object
    qDot, ddq: seq[T]
    basePosDot: FVec3[T]
    baseRotDot: FQuat[T]
    baseAcc: SpatialVec[T]

func qScale[T: SomeFloat](q: FQuat[T]; s: T): FQuat[T] {.inline.} =
  fQuat(q.x * s, q.y * s, q.z * s, q.w * s)

proc evalRk4[T: SomeFloat](tree: var AbaTree[T]; gravity: FVec3[T]): Rk4Deriv[T] =
  result.ddq = newSeq[T](tree.nV)
  result.qDot = newSeq[T](tree.nQ)
  computeAba(tree, gravity, result.baseAcc, result.ddq, dtImplicit = T(0))
  if tree.floatingBase:
    result.basePosDot = rotate(tree.baseRot, tree.baseVel.lin)
    result.baseRotDot = qScale(tree.baseRot * fQuat(tree.baseVel.ang.x, tree.baseVel.ang.y, tree.baseVel.ang.z, T(0)), T(0.5))
  for i in 0 ..< tree.links.len:
    if i == 0 and tree.floatingBase: continue
    let link = tree.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic: result.qDot[tree.qOffset[i]] = tree.dq[tree.vOffset[i]]
    of ajSpherical:
      let qOff = tree.qOffset[i]; let vOff = tree.vOffset[i]
      let qi = fQuat(tree.q[qOff], tree.q[qOff + 1], tree.q[qOff + 2], tree.q[qOff + 3])
      let qd = qScale(qi * fQuat(tree.dq[vOff], tree.dq[vOff + 1], tree.dq[vOff + 2], T(0)), T(0.5))
      result.qDot[qOff] = qd.x; result.qDot[qOff + 1] = qd.y; result.qDot[qOff + 2] = qd.z; result.qDot[qOff + 3] = qd.w

proc applyRk4Stage[T: SomeFloat](tree: var AbaTree[T]; s0: Rk4State[T]; k: Rk4Deriv[T]; h: T) =
  if tree.floatingBase:
    tree.basePos = s0.basePos + k.basePosDot * h
    tree.baseRot = normalize(fQuat(
      s0.baseRot.x + k.baseRotDot.x * h, s0.baseRot.y + k.baseRotDot.y * h,
      s0.baseRot.z + k.baseRotDot.z * h, s0.baseRot.w + k.baseRotDot.w * h,
    ))
    tree.baseVel = s0.baseVel + k.baseAcc * h
  for j in 0 ..< tree.nV: tree.dq[j] = s0.dq[j] + k.ddq[j] * h
  for i in 0 ..< tree.links.len:
    if i == 0 and tree.floatingBase: continue
    let link = tree.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = tree.qOffset[i]
      tree.q[qOff] = s0.q[qOff] + k.qDot[qOff] * h
    of ajSpherical:
      let qOff = tree.qOffset[i]
      let qn = normalize(fQuat(
        s0.q[qOff] + k.qDot[qOff] * h, s0.q[qOff + 1] + k.qDot[qOff + 1] * h,
        s0.q[qOff + 2] + k.qDot[qOff + 2] * h, s0.q[qOff + 3] + k.qDot[qOff + 3] * h,
      ))
      tree.q[qOff] = qn.x; tree.q[qOff + 1] = qn.y; tree.q[qOff + 2] = qn.z; tree.q[qOff + 3] = qn.w

proc stepRk4*[T: SomeFloat](tree: var AbaTree[T]; gravity: FVec3[T]; dt: T) =
  if dt <= T(0) or tree.links.len == 0: return
  tree.ensureScratch()
  let s0 = Rk4State[T](q: tree.q, dq: tree.dq, basePos: tree.basePos, baseRot: tree.baseRot, baseVel: tree.baseVel)
  let k1 = evalRk4(tree, gravity)
  applyRk4Stage(tree, s0, k1, dt * T(0.5))
  let k2 = evalRk4(tree, gravity)
  applyRk4Stage(tree, s0, k2, dt * T(0.5))
  let k3 = evalRk4(tree, gravity)
  applyRk4Stage(tree, s0, k3, dt)
  let k4 = evalRk4(tree, gravity)
  let dt6 = dt / T(6)
  if tree.floatingBase:
    tree.basePos = s0.basePos + (k1.basePosDot + k2.basePosDot * T(2) + k3.basePosDot * T(2) + k4.basePosDot) * dt6
    tree.baseRot = normalize(fQuat(
      s0.baseRot.x + (k1.baseRotDot.x + T(2) * k2.baseRotDot.x + T(2) * k3.baseRotDot.x + k4.baseRotDot.x) * dt6,
      s0.baseRot.y + (k1.baseRotDot.y + T(2) * k2.baseRotDot.y + T(2) * k3.baseRotDot.y + k4.baseRotDot.y) * dt6,
      s0.baseRot.z + (k1.baseRotDot.z + T(2) * k2.baseRotDot.z + T(2) * k3.baseRotDot.z + k4.baseRotDot.z) * dt6,
      s0.baseRot.w + (k1.baseRotDot.w + T(2) * k2.baseRotDot.w + T(2) * k3.baseRotDot.w + k4.baseRotDot.w) * dt6,
    ))
    tree.baseVel = s0.baseVel + (k1.baseAcc + k2.baseAcc * T(2) + k3.baseAcc * T(2) + k4.baseAcc) * dt6
  for j in 0 ..< tree.nV:
    tree.dq[j] = s0.dq[j] + (k1.ddq[j] + T(2) * k2.ddq[j] + T(2) * k3.ddq[j] + k4.ddq[j]) * dt6
  for i in 0 ..< tree.links.len:
    if i == 0 and tree.floatingBase: continue
    let link = tree.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = tree.qOffset[i]
      tree.q[qOff] = s0.q[qOff] + (k1.qDot[qOff] + T(2) * k2.qDot[qOff] + T(2) * k3.qDot[qOff] + k4.qDot[qOff]) * dt6
    of ajSpherical:
      let qOff = tree.qOffset[i]
      let qn = normalize(fQuat(
        s0.q[qOff] + (k1.qDot[qOff] + T(2) * k2.qDot[qOff] + T(2) * k3.qDot[qOff] + k4.qDot[qOff]) * dt6,
        s0.q[qOff + 1] + (k1.qDot[qOff + 1] + T(2) * k2.qDot[qOff + 1] + T(2) * k3.qDot[qOff + 1] + k4.qDot[qOff + 1]) * dt6,
        s0.q[qOff + 2] + (k1.qDot[qOff + 2] + T(2) * k2.qDot[qOff + 2] + T(2) * k3.qDot[qOff + 2] + k4.qDot[qOff + 2]) * dt6,
        s0.q[qOff + 3] + (k1.qDot[qOff + 3] + T(2) * k2.qDot[qOff + 3] + T(2) * k3.qDot[qOff + 3] + k4.qDot[qOff + 3]) * dt6,
      ))
      tree.q[qOff] = qn.x; tree.q[qOff + 1] = qn.y; tree.q[qOff + 2] = qn.z; tree.q[qOff + 3] = qn.w
  tree.forwardKinematics()

# --- O(d) / O(n) Featherstone Impulse Propagation ---

proc nextStamp[T: SomeFloat](tree: var AbaTree[T]): uint32 {.inline.} =
  inc tree.curStamp
  if tree.curStamp == 0'u32:
    for i in 0 ..< tree.impStamp.len: tree.impStamp[i] = 0'u32
    tree.curStamp = 1'u32
  tree.curStamp

proc propagateUpSingle[T: SomeFloat](
  tree: var AbaTree[T];
  linkIdx: int;
  fLink: SpatialVec[T];
  jointImp1: T = T(0);
  jointImp3: FVec3[T] = zeroFVec3[T]();
): int =
  let stamp = nextStamp(tree)
  var chainLen = 0
  var cur = linkIdx
  var first = true
  while cur >= 0:
    tree.impPath[chainLen] = int32(cur)
    inc chainLen
    tree.impStamp[cur] = stamp
    let link = tree.links[cur]
    var Y = if first: -fLink else: tree.fImp[cur]
    if first: tree.fImp[cur] = Y
    let p = int(link.parent)
    if cur == 0 and tree.floatingBase: break
    var Yp = Y
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let S = jointSubspace1(link)
      let mu = (if first: jointImp1 else: T(0)) - dot(S, Y)
      tree.impMu1[cur] = mu
      Yp = Y + tree.U1[cur] * (mu / tree.D1[cur])
    of ajSpherical:
      let mu3 = (if first: jointImp3 else: zeroFVec3[T]()) - Y.ang
      tree.impMu3[cur] = mu3
      let dInvMu = tree.D3inv[cur] * mu3
      Yp = Y + tree.U3[cur][0] * dInvMu.x + tree.U3[cur][1] * dInvMu.y + tree.U3[cur][2] * dInvMu.z
    if p >= 0:
      tree.fImp[p] = applyForceInv(tree.xParent[cur], Yp)
    first = false
    cur = p
  chainLen

proc querySpatialImpulseResponse*[T: SomeFloat](tree: var AbaTree[T]; linkIdx: int; fLink: SpatialVec[T]): SpatialVec[T] =
  let chainLen = propagateUpSingle(tree, linkIdx, fLink)
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(tree.impPath[k])
    let link = tree.links[i]
    if i == 0 and tree.floatingBase:
      dvParent = solveChol6(tree.cholBase, -tree.fImp[0])
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(tree.xParent[i], dvParent)
      case link.jointKind
      of ajFixed: dvParent = dvPrime
      of ajRevolute, ajPrismatic:
        let dqD = (tree.impMu1[i] - dot(tree.U1[i], dvPrime)) / tree.D1[i]
        dvParent = dvPrime + jointSubspace1(link) * dqD
      of ajSpherical:
        let uDot = fVec3(dot(tree.U3[i][0], dvPrime), dot(tree.U3[i][1], dvPrime), dot(tree.U3[i][2], dvPrime))
        let dq3 = tree.D3inv[i] * (tree.impMu3[i] - uDot)
        dvParent = dvPrime + spatialVec(dq3, zeroFVec3[T]())
  dvParent

proc applyImpulseFullTree*[T: SomeFloat](tree: var AbaTree[T]; linkIdx: int; fLink: SpatialVec[T]) =
  discard propagateUpSingle(tree, linkIdx, fLink)
  let stamp = tree.curStamp
  let n = tree.links.len
  for i in 0 ..< n:
    let link = tree.links[i]
    let onChain = (tree.impStamp[i] == stamp)
    if i == 0 and tree.floatingBase:
      let dv0 = if onChain: solveChol6(tree.cholBase, -tree.fImp[0]) else: zeroSpatialVec[T]()
      tree.dV[0] = dv0
      tree.baseVel = tree.baseVel + dv0
      tree.v[0] = tree.baseVel
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(tree.xParent[i], tree.dV[link.parent])
      case link.jointKind
      of ajFixed:
        tree.dV[i] = dvPrime; tree.v[i] = tree.v[i] + dvPrime
      of ajRevolute, ajPrismatic:
        let vOff = tree.vOffset[i]
        let mu = if onChain: tree.impMu1[i] else: T(0)
        let dqD = (mu - dot(tree.U1[i], dvPrime)) / tree.D1[i]
        tree.dq[vOff] += dqD
        let dv = dvPrime + jointSubspace1(link) * dqD
        tree.dV[i] = dv; tree.v[i] = tree.v[i] + dv
      of ajSpherical:
        let vOff = tree.vOffset[i]
        let mu3 = if onChain: tree.impMu3[i] else: zeroFVec3[T]()
        let uDot = fVec3(dot(tree.U3[i][0], dvPrime), dot(tree.U3[i][1], dvPrime), dot(tree.U3[i][2], dvPrime))
        let dq3 = tree.D3inv[i] * (mu3 - uDot)
        tree.dq[vOff] += dq3.x; tree.dq[vOff + 1] += dq3.y; tree.dq[vOff + 2] += dq3.z
        let dv = dvPrime + spatialVec(dq3, zeroFVec3[T]())
        tree.dV[i] = dv; tree.v[i] = tree.v[i] + dv

proc computeEnergyAndMomentum*[T: SomeFloat](tree: var AbaTree[T]; gravity: FVec3[T]): AbaEnergyMomentum[T] =
  tree.forwardKinematics()
  for i in 0 ..< tree.links.len:
    let Ii = tree.linkInertia[i]
    let vi = tree.v[i]
    let hBody = Ii * vi
    result.ke += T(0.5) * dot(vi, hBody)
    let X = tree.xWorld[i]
    let comW = X.r + transpose(X.E) * tree.links[i].com
    result.pe -= tree.links[i].mass * dot(gravity, comW)
    let hWorld = applyForceInv(X, hBody)
    result.linearMomentum = result.linearMomentum + hWorld.lin
    result.angularMomentum = result.angularMomentum + hWorld.ang

type
  AbaRk4Scratch*[T: SomeFloat] = object
    ## Reusable pre-allocated scratch buffers for zero-allocation RK4 integration.
    q0*, dq0*: seq[T]
    k1q*, k1v*, k2q*, k2v*, k3q*, k3v*, k4q*, k4v*: seq[T]

proc ensureRk4Scratch*[T: SomeFloat](s: var AbaRk4Scratch[T]; nQ, nV: int) =
  if s.q0.len != nQ:
    s.q0.setLen(nQ); s.k1q.setLen(nQ); s.k2q.setLen(nQ); s.k3q.setLen(nQ); s.k4q.setLen(nQ)
  if s.dq0.len != nV:
    s.dq0.setLen(nV); s.k1v.setLen(nV); s.k2v.setLen(nV); s.k3v.setLen(nV); s.k4v.setLen(nV)

proc evalRk4InPlace[T: SomeFloat](
  tree: var AbaTree[T];
  gravity: FVec3[T];
  qDot, ddq: var seq[T];
  basePosDot: var FVec3[T];
  baseRotDot: var FQuat[T];
  baseAcc: var SpatialVec[T];
) =
  for j in 0 ..< ddq.len: ddq[j] = T(0)
  for j in 0 ..< qDot.len: qDot[j] = T(0)
  computeAba(tree, gravity, baseAcc, ddq, dtImplicit = T(0))
  if tree.floatingBase:
    basePosDot = rotate(tree.baseRot, tree.baseVel.lin)
    let qd = tree.baseRot * fQuat(tree.baseVel.ang.x, tree.baseVel.ang.y, tree.baseVel.ang.z, T(0))
    baseRotDot = fQuat(qd.x * T(0.5), qd.y * T(0.5), qd.z * T(0.5), qd.w * T(0.5))
  else:
    basePosDot = zeroFVec3[T]()
    baseRotDot = fQuat(T(0), T(0), T(0), T(0))
  for i in 0 ..< tree.links.len:
    if i == 0 and tree.floatingBase: continue
    template link(): untyped = tree.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      qDot[tree.qOffset[i]] = tree.dq[tree.vOffset[i]]
    of ajSpherical:
      let qOff = tree.qOffset[i]
      let vOff = tree.vOffset[i]
      let qi = fQuat(tree.q[qOff], tree.q[qOff + 1], tree.q[qOff + 2], tree.q[qOff + 3])
      let qd = qi * fQuat(tree.dq[vOff], tree.dq[vOff + 1], tree.dq[vOff + 2], T(0))
      qDot[qOff] = qd.x * T(0.5); qDot[qOff + 1] = qd.y * T(0.5)
      qDot[qOff + 2] = qd.z * T(0.5); qDot[qOff + 3] = qd.w * T(0.5)

proc applyRk4StageInPlace[T: SomeFloat](
  tree: var AbaTree[T];
  q0, dq0: seq[T]; bp0: FVec3[T]; br0: FQuat[T]; bv0: SpatialVec[T];
  qDot, ddq: seq[T]; bpd: FVec3[T]; brd: FQuat[T]; ba: SpatialVec[T]; h: T;
) =
  if tree.floatingBase:
    tree.basePos = bp0 + bpd * h
    tree.baseRot = normalize(fQuat(
      br0.x + brd.x * h, br0.y + brd.y * h, br0.z + brd.z * h, br0.w + brd.w * h,
    ))
    tree.baseVel = bv0 + ba * h
  for j in 0 ..< tree.nV: tree.dq[j] = dq0[j] + ddq[j] * h
  for i in 0 ..< tree.links.len:
    if i == 0 and tree.floatingBase: continue
    template link(): untyped = tree.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = tree.qOffset[i]
      tree.q[qOff] = q0[qOff] + qDot[qOff] * h
    of ajSpherical:
      let qOff = tree.qOffset[i]
      let qn = normalize(fQuat(
        q0[qOff] + qDot[qOff] * h, q0[qOff + 1] + qDot[qOff + 1] * h,
        q0[qOff + 2] + qDot[qOff + 2] * h, q0[qOff + 3] + qDot[qOff + 3] * h,
      ))
      tree.q[qOff] = qn.x; tree.q[qOff + 1] = qn.y; tree.q[qOff + 2] = qn.z; tree.q[qOff + 3] = qn.w

proc stepRk4ZeroAlloc*[T: SomeFloat](
  tree: var AbaTree[T];
  gravity: FVec3[T];
  dt: T;
  scratch: var AbaRk4Scratch[T];
) =
  ## Zero-allocation 4-component quaternion-ODE RK4 integrator using pre-allocated `AbaRk4Scratch[T]`.
  ## Bitwise-identical to `stepRk4` with zero steady-state heap allocations per step.
  if dt <= T(0) or tree.links.len == 0: return
  tree.ensureScratch()
  scratch.ensureRk4Scratch(tree.nQ, tree.nV)
  for j in 0 ..< tree.nQ: scratch.q0[j] = tree.q[j]
  for j in 0 ..< tree.nV: scratch.dq0[j] = tree.dq[j]
  let bp0 = tree.basePos; let br0 = tree.baseRot; let bv0 = tree.baseVel
  var bp1, bp2, bp3, bp4: FVec3[T]
  var br1, br2, br3, br4: FQuat[T]
  var ba1, ba2, ba3, ba4: SpatialVec[T]
  evalRk4InPlace(tree, gravity, scratch.k1q, scratch.k1v, bp1, br1, ba1)
  applyRk4StageInPlace(tree, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k1q, scratch.k1v, bp1, br1, ba1, dt * T(0.5))
  evalRk4InPlace(tree, gravity, scratch.k2q, scratch.k2v, bp2, br2, ba2)
  applyRk4StageInPlace(tree, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k2q, scratch.k2v, bp2, br2, ba2, dt * T(0.5))
  evalRk4InPlace(tree, gravity, scratch.k3q, scratch.k3v, bp3, br3, ba3)
  applyRk4StageInPlace(tree, scratch.q0, scratch.dq0, bp0, br0, bv0, scratch.k3q, scratch.k3v, bp3, br3, ba3, dt)
  evalRk4InPlace(tree, gravity, scratch.k4q, scratch.k4v, bp4, br4, ba4)
  let dt6 = dt / T(6)
  if tree.floatingBase:
    tree.basePos = bp0 + (bp1 + bp2 * T(2) + bp3 * T(2) + bp4) * dt6
    tree.baseRot = normalize(fQuat(
      br0.x + (br1.x + T(2) * br2.x + T(2) * br3.x + br4.x) * dt6,
      br0.y + (br1.y + T(2) * br2.y + T(2) * br3.y + br4.y) * dt6,
      br0.z + (br1.z + T(2) * br2.z + T(2) * br3.z + br4.z) * dt6,
      br0.w + (br1.w + T(2) * br2.w + T(2) * br3.w + br4.w) * dt6,
    ))
    tree.baseVel = bv0 + (ba1 + ba2 * T(2) + ba3 * T(2) + ba4) * dt6
  for j in 0 ..< tree.nV:
    tree.dq[j] = scratch.dq0[j] +
      (scratch.k1v[j] + T(2) * scratch.k2v[j] + T(2) * scratch.k3v[j] + scratch.k4v[j]) * dt6
  for i in 0 ..< tree.links.len:
    if i == 0 and tree.floatingBase: continue
    template link(): untyped = tree.links[i]
    case link.jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      let qOff = tree.qOffset[i]
      tree.q[qOff] = scratch.q0[qOff] +
        (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6
    of ajSpherical:
      let qOff = tree.qOffset[i]
      let qn = normalize(fQuat(
        scratch.q0[qOff] + (scratch.k1q[qOff] + T(2) * scratch.k2q[qOff] + T(2) * scratch.k3q[qOff] + scratch.k4q[qOff]) * dt6,
        scratch.q0[qOff + 1] + (scratch.k1q[qOff + 1] + T(2) * scratch.k2q[qOff + 1] + T(2) * scratch.k3q[qOff + 1] + scratch.k4q[qOff + 1]) * dt6,
        scratch.q0[qOff + 2] + (scratch.k1q[qOff + 2] + T(2) * scratch.k2q[qOff + 2] + T(2) * scratch.k3q[qOff + 2] + scratch.k4q[qOff + 2]) * dt6,
        scratch.q0[qOff + 3] + (scratch.k1q[qOff + 3] + T(2) * scratch.k2q[qOff + 3] + T(2) * scratch.k3q[qOff + 3] + scratch.k4q[qOff + 3]) * dt6,
      ))
      tree.q[qOff] = qn.x; tree.q[qOff + 1] = qn.y; tree.q[qOff + 2] = qn.z; tree.q[qOff + 3] = qn.w
  tree.forwardKinematics()

# ---------------------------------------------------------------------------
# v1.2.0 generic tree bridge.
#
# `bridgeComputeAba`, `bridgeComputeRnea`, `bridgePropagateUpSingle` and
# `bridgeQuerySpatialImpulseResponse` accept any tree object (e.g. the engine's
# `Articulation[T]`) that exposes the common fields:
#   floatingBase, links[i].{parent, jointKind (enum with the same ordinals
#   0=fixed,1=revolute,2=prismatic,3=spherical), axis, xTree}, q, dq, tau,
#   qOffset, vOffset, nV, xParent, xWorld, v, c, pA, a, fExt, fImp, IA, U1, D1,
#   u1, U3, D3inv, u3, cholBase, linkInertia, impPath, impStamp, curStamp,
#   impMu1, impMu3, rneaF
# and a `forwardKinematics` / `jointSubspace1` resolved via `mixin` at the
# instantiation site. Engine-only fields (handle, alive, limit, collider, ...)
# are never touched. All spatial values are converted field-by-field to the
# widget's nominal types (value copies, no allocation) so the widget's own
# spatial algebra is what executes.
# ---------------------------------------------------------------------------

template tbV[T](v: untyped): FVec3[T] = cast[FVec3[T]](v)
template tbM[T](m: untyped): FMat3[T] = cast[FMat3[T]](m)
template tbSV[T](v: untyped): SpatialVec[T] = cast[SpatialVec[T]](v)
template tbX[T](x: untyped): SpatialTransform[T] = cast[SpatialTransform[T]](x)
template tbI[T](a: untyped): SpatialInertia[T] = cast[SpatialInertia[T]](a)

template tbPutV(dst: untyped; v: untyped) =
  dst = cast[typeof(dst)](v)
template tbPutM(dst: untyped; m: untyped) =
  dst = cast[typeof(dst)](m)
template tbPutSV(dst: untyped; v: untyped) =
  dst = cast[typeof(dst)](v)
template tbPutI(dst: untyped; a: untyped) =
  dst = cast[typeof(dst)](a)

template tbChol[T](c: untyped): Cholesky6[T] =
  block:
    var r: Cholesky6[T]
    for i in 0 .. 5:
      for j in 0 .. 5:
        r.L[i][j] = c.L[i][j]
    r

const
  tbFixed = 0
  tbRevolute = 1
  tbPrismatic = 2
  tbSpherical = 3

proc bridgeComputeAba*[T: SomeFloat; Tree](
  tree: var Tree;
  gravity: FVec3[T];
  outBaseAcc: var SpatialVec[T];
  outDdq: var seq[T];
  dtImplicit: T = T(0);
) =
  mixin forwardKinematics, jointSubspace1
  tree.forwardKinematics()
  if outDdq.len != tree.nV: outDdq.setLen(tree.nV)
  outBaseAcc = zeroSpatialVec[T]()
  let n = tree.links.len
  if n == 0: return
  for i in 0 ..< n:
    let Ii = tbI[T](tree.linkInertia[i])
    tbPutI(tree.IA[i], Ii)
    tbPutSV(tree.pA[i], crossForce(tbSV[T](tree.v[i]), Ii * tbSV[T](tree.v[i])) - tbSV[T](tree.fExt[i]))

  for i in countdown(n - 1, 0):
    let link = unsafeAddr tree.links[i]
    let jk = ord(link.jointKind)
    if i == 0 and tree.floatingBase:
      let cb = factorSpd6(tbI[T](tree.IA[0]))
      for ci in 0 .. 5:
        for cj in 0 .. 5:
          tree.cholBase.L[ci][cj] = cb.L[ci][cj]
      break
    var IaParent = tbI[T](tree.IA[i])
    var paParent = tbSV[T](tree.pA[i])
    case jk
    of tbFixed:
      paParent = tbSV[T](tree.pA[i]) + tbI[T](tree.IA[i]) * tbSV[T](tree.c[i])
    of tbRevolute, tbPrismatic:
      let qOff = tree.qOffset[i]; let vOff = tree.vOffset[i]
      let S = tbSV[T](jointSubspace1(link[]))
      let U = tbI[T](tree.IA[i]) * S
      let qv = tree.q[qOff]; let dqv = tree.dq[vOff]
      var tauEff = tree.tau[vOff] - link.damping * dqv - link.stiffness * (qv - link.targetPos)
      var D = dot(S, U) + link.armature
      if dtImplicit > T(0):
        tauEff -= link.stiffness * dtImplicit * dqv
        D += dtImplicit * link.damping + dtImplicit * dtImplicit * link.stiffness
      let u = tauEff - dot(S, tbSV[T](tree.pA[i]))
      tbPutSV(tree.U1[i], U); tree.D1[i] = D; tree.u1[i] = u
      if link.parent >= 0:
        let invD = T(1) / D
        IaParent = tbI[T](tree.IA[i]) - SpatialInertia[T](
          I: outer(U.ang, U.ang) * invD,
          H: outer(U.ang, U.lin) * invD,
          M: outer(U.lin, U.lin) * invD,
        )
        paParent = tbSV[T](tree.pA[i]) + IaParent * tbSV[T](tree.c[i]) + U * (u * invD)
    of tbSpherical:
      let vOff = tree.vOffset[i]
      let IAi = tbI[T](tree.IA[i])
      let Ht = transpose(IAi.H)
      let U0 = spatialVec(IAi.I.cols[0], Ht.cols[0])
      let U1 = spatialVec(IAi.I.cols[1], Ht.cols[1])
      let U2 = spatialVec(IAi.I.cols[2], Ht.cols[2])
      tbPutSV(tree.U3[i][0], U0); tbPutSV(tree.U3[i][1], U1); tbPutSV(tree.U3[i][2], U2)
      let diagAdd = link.armature + (if dtImplicit > T(0): dtImplicit * link.damping else: T(0))
      let D3 = IAi.I + fMat3FromCols(fVec3(diagAdd, T(0), T(0)), fVec3(T(0), diagAdd, T(0)), fVec3(T(0), T(0), diagAdd))
      let D3i = invSpd3(D3)
      tbPutM(tree.D3inv[i], D3i)
      let dq3 = fVec3(tree.dq[vOff], tree.dq[vOff + 1], tree.dq[vOff + 2])
      let tau3 = fVec3(tree.tau[vOff], tree.tau[vOff + 1], tree.tau[vOff + 2]) - dq3 * link.damping
      let u3 = tau3 - tbSV[T](tree.pA[i]).ang
      tbPutV(tree.u3[i], u3)
      if link.parent >= 0:
        let idInv = IAi.I * D3i
        IaParent = IAi - SpatialInertia[T](I: idInv * IAi.I, H: idInv * IAi.H, M: Ht * D3i * IAi.H)
        let dInvU = D3i * u3
        paParent = tbSV[T](tree.pA[i]) + IaParent * tbSV[T](tree.c[i]) + (U0 * dInvU.x + U1 * dInvU.y + U2 * dInvU.z)
    else: discard
    if link.parent >= 0:
      let p = int(link.parent)
      tbPutI(tree.IA[p], tbI[T](tree.IA[p]) + transformInertiaToParent(tbX[T](tree.xParent[i]), IaParent))
      tbPutSV(tree.pA[p], tbSV[T](tree.pA[p]) + applyForceInv(tbX[T](tree.xParent[i]), paParent))

  let aGravBase = spatialVec(zeroFVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = unsafeAddr tree.links[i]
    let jk = ord(link.jointKind)
    if i == 0 and tree.floatingBase:
      let a0Eff = solveChol6(tbChol[T](tree.cholBase), -tbSV[T](tree.pA[0]))
      tbPutSV(tree.a[0], a0Eff)
      outBaseAcc = spatialVec(a0Eff.ang, a0Eff.lin + tbM[T](tree.xWorld[0].E) * gravity)
    else:
      let aParent = if link.parent < 0: aGravBase else: tbSV[T](tree.a[link.parent])
      let aPrime = applyMotion(tbX[T](tree.xParent[i]), aParent) + tbSV[T](tree.c[i])
      case jk
      of tbFixed: tbPutSV(tree.a[i], aPrime)
      of tbRevolute, tbPrismatic:
        let vOff = tree.vOffset[i]
        let qdd = (tree.u1[i] - dot(tbSV[T](tree.U1[i]), aPrime)) / tree.D1[i]
        outDdq[vOff] = qdd
        tbPutSV(tree.a[i], aPrime + tbSV[T](jointSubspace1(link[])) * qdd)
      of tbSpherical:
        let vOff = tree.vOffset[i]
        let uDotA = fVec3(dot(tbSV[T](tree.U3[i][0]), aPrime), dot(tbSV[T](tree.U3[i][1]), aPrime), dot(tbSV[T](tree.U3[i][2]), aPrime))
        let qdd3 = tbM[T](tree.D3inv[i]) * (tbV[T](tree.u3[i]) - uDotA)
        outDdq[vOff] = qdd3.x; outDdq[vOff + 1] = qdd3.y; outDdq[vOff + 2] = qdd3.z
        tbPutSV(tree.a[i], aPrime + spatialVec(qdd3, zeroFVec3[T]()))
      else: discard

proc bridgeComputeRnea*[T: SomeFloat; Tree](
  tree: var Tree;
  gravity: FVec3[T];
  baseAcc: SpatialVec[T];
  ddq: openArray[T];
  outBaseForce: var SpatialVec[T];
  outTau: var seq[T];
) =
  mixin forwardKinematics, jointSubspace1
  tree.forwardKinematics()
  if outTau.len != tree.nV: outTau.setLen(tree.nV)
  outBaseForce = zeroSpatialVec[T]()
  let n = tree.links.len
  if n == 0: return
  let aGravBase = spatialVec(zeroFVec3[T](), -gravity)
  for i in 0 ..< n:
    let link = unsafeAddr tree.links[i]
    let jk = ord(link.jointKind)
    if i == 0 and tree.floatingBase:
      tbPutSV(tree.a[0], spatialVec(baseAcc.ang, baseAcc.lin - tbM[T](tree.xWorld[0].E) * gravity))
    else:
      let vOff = tree.vOffset[i]
      let aParent = if link.parent < 0: aGravBase else: tbSV[T](tree.a[link.parent])
      let aPrime = applyMotion(tbX[T](tree.xParent[i]), aParent) + tbSV[T](tree.c[i])
      case jk
      of tbFixed: tbPutSV(tree.a[i], aPrime)
      of tbRevolute, tbPrismatic: tbPutSV(tree.a[i], aPrime + tbSV[T](jointSubspace1(link[])) * ddq[vOff])
      of tbSpherical:
        tbPutSV(tree.a[i], aPrime + spatialVec(fVec3(ddq[vOff], ddq[vOff + 1], ddq[vOff + 2]), zeroFVec3[T]()))
      else: discard
    let Ii = tbI[T](tree.linkInertia[i])
    tbPutSV(tree.rneaF[i], Ii * tbSV[T](tree.a[i]) + crossForce(tbSV[T](tree.v[i]), Ii * tbSV[T](tree.v[i])) - tbSV[T](tree.fExt[i]))

  for i in countdown(n - 1, 0):
    let link = unsafeAddr tree.links[i]
    let jk = ord(link.jointKind)
    if i == 0 and tree.floatingBase:
      outBaseForce = tbSV[T](tree.rneaF[0])
      break
    case jk
    of tbFixed: discard
    of tbRevolute, tbPrismatic:
      let qOff = tree.qOffset[i]; let vOff = tree.vOffset[i]
      outTau[vOff] = dot(tbSV[T](jointSubspace1(link[])), tbSV[T](tree.rneaF[i])) +
        link.armature * ddq[vOff] + link.damping * tree.dq[vOff] +
        link.stiffness * (tree.q[qOff] - link.targetPos)
    of tbSpherical:
      let vOff = tree.vOffset[i]
      let fAng = tbSV[T](tree.rneaF[i]).ang
      outTau[vOff] = fAng.x + link.armature * ddq[vOff] + link.damping * tree.dq[vOff]
      outTau[vOff + 1] = fAng.y + link.armature * ddq[vOff + 1] + link.damping * tree.dq[vOff + 1]
      outTau[vOff + 2] = fAng.z + link.armature * ddq[vOff + 2] + link.damping * tree.dq[vOff + 2]
    else: discard
    if link.parent >= 0:
      let p = int(link.parent)
      tbPutSV(tree.rneaF[p], tbSV[T](tree.rneaF[p]) + applyForceInv(tbX[T](tree.xParent[i]), tbSV[T](tree.rneaF[i])))

proc bridgeNextStamp[Tree](tree: var Tree): uint32 {.inline.} =
  inc tree.curStamp
  if tree.curStamp == 0'u32:
    for i in 0 ..< tree.impStamp.len: tree.impStamp[i] = 0'u32
    tree.curStamp = 1'u32
  tree.curStamp

proc bridgePropagateUpSingle*[T: SomeFloat; Tree](
  tree: var Tree;
  linkIdx: int;
  fLink: SpatialVec[T];
  jointImp1: T = T(0);
  jointImp3: FVec3[T] = zeroFVec3[T]();
): int =
  mixin jointSubspace1
  let stamp = bridgeNextStamp(tree)
  var chainLen = 0
  var cur = linkIdx
  var first = true
  while cur >= 0:
    tree.impPath[chainLen] = int32(cur)
    inc chainLen
    tree.impStamp[cur] = stamp
    let link = unsafeAddr tree.links[cur]
    let jk = ord(link.jointKind)
    var Y = if first: -fLink else: tbSV[T](tree.fImp[cur])
    if first: tbPutSV(tree.fImp[cur], Y)
    let p = int(link.parent)
    if cur == 0 and tree.floatingBase: break
    var Yp = Y
    case jk
    of tbFixed: discard
    of tbRevolute, tbPrismatic:
      let S = tbSV[T](jointSubspace1(link[]))
      let mu = (if first: jointImp1 else: T(0)) - dot(S, Y)
      tree.impMu1[cur] = mu
      Yp = Y + tbSV[T](tree.U1[cur]) * (mu / tree.D1[cur])
    of tbSpherical:
      let mu3 = (if first: jointImp3 else: zeroFVec3[T]()) - Y.ang
      tbPutV(tree.impMu3[cur], mu3)
      let dInvMu = tbM[T](tree.D3inv[cur]) * mu3
      Yp = Y + tbSV[T](tree.U3[cur][0]) * dInvMu.x + tbSV[T](tree.U3[cur][1]) * dInvMu.y + tbSV[T](tree.U3[cur][2]) * dInvMu.z
    else: discard
    if p >= 0:
      tbPutSV(tree.fImp[p], applyForceInv(tbX[T](tree.xParent[cur]), Yp))
    first = false
    cur = p
  chainLen

proc bridgeQuerySpatialImpulseResponse*[T: SomeFloat; Tree](tree: var Tree; linkIdx: int; fLink: SpatialVec[T]): SpatialVec[T] =
  mixin jointSubspace1
  let chainLen = bridgePropagateUpSingle(tree, linkIdx, fLink)
  var dvParent = zeroSpatialVec[T]()
  for k in countdown(chainLen - 1, 0):
    let i = int(tree.impPath[k])
    let link = unsafeAddr tree.links[i]
    let jk = ord(link.jointKind)
    if i == 0 and tree.floatingBase:
      dvParent = solveChol6(tbChol[T](tree.cholBase), -tbSV[T](tree.fImp[0]))
    else:
      let dvPrime = if link.parent < 0: zeroSpatialVec[T]() else: applyMotion(tbX[T](tree.xParent[i]), dvParent)
      case jk
      of tbFixed: dvParent = dvPrime
      of tbRevolute, tbPrismatic:
        let dqD = (tree.impMu1[i] - dot(tbSV[T](tree.U1[i]), dvPrime)) / tree.D1[i]
        dvParent = dvPrime + tbSV[T](jointSubspace1(link[])) * dqD
      of tbSpherical:
        let uDot = fVec3(dot(tbSV[T](tree.U3[i][0]), dvPrime), dot(tbSV[T](tree.U3[i][1]), dvPrime), dot(tbSV[T](tree.U3[i][2]), dvPrime))
        let dq3 = tbM[T](tree.D3inv[i]) * (tbV[T](tree.impMu3[i]) - uDot)
        dvParent = dvPrime + spatialVec(dq3, zeroFVec3[T]())
      else: discard
  dvParent
