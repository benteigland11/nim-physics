## 6D Plucker Spatial Vector Algebra for Reduced-Coordinate Articulations.
##
## Follows Featherstone (2008), *Rigid Body Dynamics Algorithms*, Chapters 2 & 7:
## - Motion vectors:  v = [ang; lin]  (angular velocity, linear velocity of origin)
## - Force vectors:   f = [ang; lin]  (torque about origin, linear force)
## - SpatialTransform X = (E, r) = ^B X_A:
##   E = R_{BA} rotates 3D vectors from frame A to frame B;
##   r = O_B - O_A expressed in frame A.
## - SpatialInertia Ia = [[I, H], [H^T, M]] with symmetric 3x3 blocks I, M
##   and general 3x3 coupling block H (for rigid bodies H = m * [c]_x, M = m * I_3).

import std/math
import ../math/[scalar, vec3, mat3]

type
  SpatialVec*[T: SomeFloat] = object
    ang*: Vec3[T]
    lin*: Vec3[T]

  SpatialTransform*[T: SomeFloat] = object
    E*: Mat3[T]   ## R_{BA}: rotates vectors from frame A to frame B
    r*: Vec3[T]   ## O_B - O_A expressed in frame A

  SpatialInertia*[T: SomeFloat] = object
    I*: Mat3[T]   ## Rotational inertia about link origin
    H*: Mat3[T]   ## m * [c]_x (general 3x3 coupling for articulated inertia)
    M*: Mat3[T]   ## m * I_3 (generalized symmetric 3x3 for articulated inertia)

  Cholesky6*[T: SomeFloat] = object
    L*: array[6, array[6, T]]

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

func identitySpatialTransform*[T: SomeFloat](): SpatialTransform[T] {.inline.} =
  SpatialTransform[T](E: identity3[T](), r: zeroVec3[T]())

func compose*[T: SomeFloat](xCB, xBA: SpatialTransform[T]): SpatialTransform[T] {.inline.} =
  ## Composes ^C X_B * ^B X_A = ^C X_A.
  SpatialTransform[T](
    E: xCB.E * xBA.E,
    r: xBA.r + transpose(xBA.E) * xCB.r,
  )

func applyMotion*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## Transforms a spatial motion vector from frame A to frame B: v_B = ^B X_A v_A.
  SpatialVec[T](
    ang: X.E * v.ang,
    lin: X.E * (v.lin - cross(X.r, v.ang)),
  )

func applyMotionInv*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## Transforms a spatial motion vector from frame B to frame A: v_A = (^B X_A)^{-1} v_B.
  let Et = transpose(X.E)
  let wA = Et * v.ang
  SpatialVec[T](
    ang: wA,
    lin: Et * v.lin + cross(X.r, wA),
  )

func applyForce*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## Transforms a spatial force vector from frame A to frame B: f_B = ^B X_A^* f_A.
  SpatialVec[T](
    ang: X.E * (f.ang - cross(X.r, f.lin)),
    lin: X.E * f.lin,
  )

func applyForceInv*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## Transforms a spatial force vector from frame B to frame A: f_A = (^B X_A)^T f_B.
  let Et = transpose(X.E)
  let fA = Et * f.lin
  SpatialVec[T](
    ang: Et * f.ang + cross(X.r, fA),
    lin: fA,
  )

func crossMotion*[T: SomeFloat](v1, v2: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## Spatial motion cross product: v1 x v2.
  SpatialVec[T](
    ang: cross(v1.ang, v2.ang),
    lin: cross(v1.ang, v2.lin) + cross(v1.lin, v2.ang),
  )

func crossForce*[T: SomeFloat](v, f: SpatialVec[T]): SpatialVec[T] {.inline.} =
  ## Spatial force cross product: v x* f = -v^T x f.
  SpatialVec[T](
    ang: cross(v.ang, f.ang) + cross(v.lin, f.lin),
    lin: cross(v.ang, f.lin),
  )

func rigidBodySpatialInertia*[T: SomeFloat](
  mass: T;
  com: Vec3[T];
  inertiaCom: Mat3[T];
): SpatialInertia[T] {.inline.} =
  ## Builds a 6x6 rigid-body spatial inertia matrix about the link origin from
  ## mass, center of mass in link frame, and 3x3 rotational inertia about COM.
  let cx = skew(com)
  let h = cx * mass
  let io = inertiaCom + cx * transpose(cx) * mass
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

func transformInertiaToParent*[T: SomeFloat](
  X: SpatialTransform[T];
  Ib: SpatialInertia[T];
): SpatialInertia[T] {.inline.} =
  ## Congruence transform I_A = (^B X_A)^T * I_B * (^B X_A) preserving exact 3x3 block symmetry.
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
  ## Exact 3x3 SPD Cholesky solve A * x = b (uses lower triangle of A).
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
  ## Exact 3x3 SPD inverse via Cholesky factorization.
  mat3FromColumns(
    solveSpd3(A, vec3(T(1), T(0), T(0))),
    solveSpd3(A, vec3(T(0), T(1), T(0))),
    solveSpd3(A, vec3(T(0), T(0), T(1))),
  )

func factorSpd6*[T: SomeFloat](Ia: SpatialInertia[T]): Cholesky6[T] =
  ## Exact 6x6 SPD Cholesky factorization of a SpatialInertia [[I, H], [H^T, M]].
  var a: array[6, array[6, T]]
  for j in 0 .. 2:
    a[0][j] = Ia.I.cols[j].x
    a[1][j] = Ia.I.cols[j].y
    a[2][j] = Ia.I.cols[j].z
    a[0][j + 3] = Ia.H.cols[j].x
    a[1][j + 3] = Ia.H.cols[j].y
    a[2][j + 3] = Ia.H.cols[j].z
    a[3][j + 3] = Ia.M.cols[j].x
    a[4][j + 3] = Ia.M.cols[j].y
    a[5][j + 3] = Ia.M.cols[j].z
  for i in 0 .. 2:
    for j in 0 .. 2:
      a[i + 3][j] = a[j][i + 3]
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
  ## Solves (L * L^T) * x = b using a pre-factored Cholesky6.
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
  SpatialVec[T](ang: vec3(x[0], x[1], x[2]), lin: vec3(x[3], x[4], x[5]))
