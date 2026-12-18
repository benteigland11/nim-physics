## Generic 3D rigid-body rotational dynamics parameterized over `T: SomeFloat`.
##
## Implements three gyroscopic integration modes:
## - `gmNone`: drop the gyroscopic term (fastest, legacy)
## - `gmImplicitEuler`: Catto (GDC 2015) / Bullet body-frame implicit Euler with
##   configurable Newton iterations (default 1; `|L|`-non-increasing, unconditionally stable)
## - `gmSplitting`: McLachlan (1993) symmetric 2nd-order Lie-Poisson splitting
##   (symplectic, time-reversible, conserves `|L|` and world-frame `L` to rounding)

import std/math
import ./math/[vec3, mat3, quat]

type
  GyroMode* = enum
    gmNone
    gmImplicitEuler
    gmSplitting

func eulerRhsBody*[T: SomeFloat](wBody, iBody, torqueBody: Vec3[T]): Vec3[T] {.inline.} =
  ## Evaluates `wDot = I_b^{-1} * (torqueBody - wBody x (I_b * wBody))`
  ## in the body principal frame with diagonal inertia `iBody`.
  let lBody = vec3(iBody.x * wBody.x, iBody.y * wBody.y, iBody.z * wBody.z)
  let rhs = torqueBody - cross(wBody, lBody)
  vec3(
    if iBody.x > T(0): rhs.x / iBody.x else: T(0),
    if iBody.y > T(0): rhs.y / iBody.y else: T(0),
    if iBody.z > T(0): rhs.z / iBody.z else: T(0),
  )

func gyroImplicitEulerBody*[T: SomeFloat](
  wBody, iBody: Vec3[T];
  h: T;
  iterations: int = 1
): Vec3[T] =
  ## Catto (2015) / Bullet body-frame implicit Euler for torque-free gyroscopic motion:
  ## solves `f(w) = I_b * (w - w1) + h * (w x (I_b * w)) = 0` via Newton's method.
  ## For `iterations >= 1`, returns updated body-frame angular velocity.
  if iterations <= 0 or h == T(0):
    return wBody

  var w = wBody
  let nIter = iterations
  for _ in 0 ..< nIter:
    let l = vec3(iBody.x * w.x, iBody.y * w.y, iBody.z * w.z)
    let dw = w - wBody
    let gyro = cross(w, l)
    let f = vec3(
      iBody.x * dw.x + h * gyro.x,
      iBody.y * dw.y + h * gyro.y,
      iBody.z * dw.z + h * gyro.z,
    )
    # Exact analytical Jacobian J = I_b + h * ([w]_x I_b - [I_b w]_x)
    let c0 = vec3(
      iBody.x,
      h * (iBody.x - iBody.z) * w.z,
      h * (iBody.y - iBody.x) * w.y,
    )
    let c1 = vec3(
      h * (iBody.z - iBody.y) * w.z,
      iBody.y,
      h * (iBody.y - iBody.x) * w.x,
    )
    let c2 = vec3(
      h * (iBody.z - iBody.y) * w.y,
      h * (iBody.x - iBody.z) * w.x,
      iBody.z,
    )
    let J = mat3FromColumns(c0, c1, c2)
    let invJ = inverse(J)
    let step = invJ * f
    w = w - step
  w

func splitAxisX[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; ix: T; dt: T) {.inline.} =
  if ix <= T(0): return
  let phi = dt * lBody.x / ix
  if phi == T(0): return
  let c = cos(phi)
  let s = sin(phi)
  let ly = lBody.y
  let lz = lBody.z
  lBody.y = c * ly + s * lz
  lBody.z = -s * ly + c * lz
  let half = phi * T(0.5)
  let dq = quat(sin(half), T(0), T(0), cos(half))
  q = q * dq

func splitAxisY[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; iy: T; dt: T) {.inline.} =
  if iy <= T(0): return
  let phi = dt * lBody.y / iy
  if phi == T(0): return
  let c = cos(phi)
  let s = sin(phi)
  let lx = lBody.x
  let lz = lBody.z
  lBody.x = c * lx - s * lz
  lBody.z = s * lx + c * lz
  let half = phi * T(0.5)
  let dq = quat(T(0), sin(half), T(0), cos(half))
  q = q * dq

func splitAxisZ[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; iz: T; dt: T) {.inline.} =
  if iz <= T(0): return
  let phi = dt * lBody.z / iz
  if phi == T(0): return
  let c = cos(phi)
  let s = sin(phi)
  let lx = lBody.x
  let ly = lBody.y
  lBody.x = c * lx + s * ly
  lBody.y = -s * lx + c * ly
  let half = phi * T(0.5)
  let dq = quat(T(0), T(0), sin(half), cos(half))
  q = q * dq

func freeRigidSplitStep*[T: SomeFloat](
  q: var Quat[T];
  lBody: var Vec3[T];
  iBody: Vec3[T];
  h: T
) =
  ## McLachlan (1993) symmetric 2nd-order Lie-Poisson splitting:
  ## 1(h/2) -> 2(h/2) -> 3(h) -> 2(h/2) -> 1(h/2).
  ## Symplectic, time-reversible, and conserves `|lBody|` and `R(q) * lBody` to rounding.
  let halfH = h * T(0.5)
  splitAxisX(q, lBody, iBody.x, halfH)
  splitAxisY(q, lBody, iBody.y, halfH)
  splitAxisZ(q, lBody, iBody.z, h)
  splitAxisY(q, lBody, iBody.y, halfH)
  splitAxisX(q, lBody, iBody.x, halfH)
  q = normalize(q)

func stepRigidRotation*[T: SomeFloat](
  q: var Quat[T];
  wWorld: var Vec3[T];
  iBody: Vec3[T];
  torqueWorld: Vec3[T];
  h: T;
  mode: GyroMode = gmImplicitEuler;
  implicitIterations: int = 1
) =
  ## Advances world-frame orientation `q` and angular velocity `wWorld` by step `h`
  ## for a rigid body with principal diagonal inertia `iBody` under `torqueWorld`.
  let invIx = if iBody.x > T(0): T(1) / iBody.x else: T(0)
  let invIy = if iBody.y > T(0): T(1) / iBody.y else: T(0)
  let invIz = if iBody.z > T(0): T(1) / iBody.z else: T(0)

  case mode
  of gmNone:
    let qInv = conj(q)
    let tauB = rotate(qInv, torqueWorld)
    let dwB = vec3(tauB.x * invIx * h, tauB.y * invIy * h, tauB.z * invIz * h)
    wWorld = wWorld + rotate(q, dwB)
    q = integrateWorldOmega(q, wWorld, h)

  of gmImplicitEuler:
    let qInv = conj(q)
    var wB = rotate(qInv, wWorld)
    let tauB = rotate(qInv, torqueWorld)
    wB = vec3(
      wB.x + tauB.x * invIx * h,
      wB.y + tauB.y * invIy * h,
      wB.z + tauB.z * invIz * h,
    )
    wB = gyroImplicitEulerBody(wB, iBody, h, implicitIterations)
    wWorld = rotate(q, wB)
    q = integrateWorldOmega(q, wWorld, h)

  of gmSplitting:
    # Strang splitting: half-kick external torque -> free Lie-Poisson split -> half-kick
    let halfH = h * T(0.5)
    let qInv0 = conj(q)
    let wB0 = rotate(qInv0, wWorld)
    let tauB0 = rotate(qInv0, torqueWorld)
    var lB = vec3(
      iBody.x * wB0.x + tauB0.x * halfH,
      iBody.y * wB0.y + tauB0.y * halfH,
      iBody.z * wB0.z + tauB0.z * halfH,
    )
    freeRigidSplitStep(q, lB, iBody, h)
    let tauB1 = rotate(conj(q), torqueWorld)
    lB = lB + tauB1 * halfH
    let wB1 = vec3(lB.x * invIx, lB.y * invIy, lB.z * invIz)
    wWorld = rotate(q, wB1)
