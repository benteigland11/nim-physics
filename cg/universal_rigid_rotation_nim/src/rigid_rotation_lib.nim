## Generic 3D rigid-body rotational dynamics parameterized over T: SomeFloat.
## Self-contained implementation of:
## - Catto (2015) / Bullet body-frame implicit Euler gyroscopic solver
## - McLachlan (1993) symmetric 2nd-order Lie-Poisson splitting

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Quat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  GyroMode* = enum
    gmNone
    gmImplicitEuler
    gmSplitting

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func quat*[T: SomeFloat](x, y, z, w: T): Quat[T] {.inline.} =
  Quat[T](x: x, y: y, z: z, w: w)

func identityQuat*[T: SomeFloat](): Quat[T] {.inline.} =
  Quat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `*`*[T: SomeFloat](v: Vec3[T]; s: T): Vec3[T] {.inline.} =
  Vec3[T](x: v.x * s, y: v.y * s, z: v.z * s)

func dot*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func length*[T: SomeFloat](v: Vec3[T]): T {.inline.} =
  sqrt(dot(v, v))

func conj*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  Quat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)

func `*`*[T: SomeFloat](a, b: Quat[T]): Quat[T] {.inline.} =
  Quat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  )

func isFiniteFloat[T: SomeFloat](x: T): bool {.inline.} =
  classify(x) notin {fcNan, fcInf, fcNegInf}

func isFinite*[T: SomeFloat](q: Quat[T]): bool {.inline.} =
  isFiniteFloat(q.x) and isFiniteFloat(q.y) and isFiniteFloat(q.z) and isFiniteFloat(q.w)

func normalize*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  ## Scaled normalization avoiding overflow/underflow; returns identity if zero or non-finite.
  if not isFinite(q):
    return identityQuat[T]()
  let maxAbs = max(max(abs(q.x), abs(q.y)), max(abs(q.z), abs(q.w)))
  if maxAbs == T(0):
    return identityQuat[T]()
  let invMax = T(1) / maxAbs
  let sx = q.x * invMax
  let sy = q.y * invMax
  let sz = q.z * invMax
  let sw = q.w * invMax
  let invLen = T(1) / sqrt(sx * sx + sy * sy + sz * sz + sw * sw)
  Quat[T](x: sx * invLen, y: sy * invLen, z: sz * invLen, w: sw * invLen)

func rotate*[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let qv = Vec3[T](x: q.x, y: q.y, z: q.z)
  let t = cross(qv, v) * T(2)
  v + t * q.w + cross(qv, t)

func integrateWorldOmega*[T: SomeFloat](q: Quat[T]; omegaWorld: Vec3[T]; dt: T): Quat[T] {.inline.} =
  let rv = omegaWorld * dt
  let angle = length(rv)
  let halfAngle = angle * T(0.5)
  let s =
    if angle < T(1e-4):
      T(0.5) - (angle * angle) / T(48)
    else:
      sin(halfAngle) / angle
  let dq = Quat[T](x: rv.x * s, y: rv.y * s, z: rv.z * s, w: cos(halfAngle))
  normalize(dq * q)

func solve3x3[T: SomeFloat](c0, c1, c2, rhs: Vec3[T]): Vec3[T] {.inline.} =
  let r0 = cross(c1, c2)
  let r1 = cross(c2, c0)
  let r2 = cross(c0, c1)
  let det = dot(c0, r0)
  if abs(det) <= T(1e-30) or classify(det) in {fcNan, fcInf, fcNegInf}:
    return Vec3[T](x: T(0), y: T(0), z: T(0))
  let invDet = T(1) / det
  Vec3[T](
    x: dot(r0, rhs) * invDet,
    y: dot(r1, rhs) * invDet,
    z: dot(r2, rhs) * invDet,
  )

func eulerRhsBody*[T: SomeFloat](wBody, iBody, torqueBody: Vec3[T]): Vec3[T] {.inline.} =
  ## Evaluates wDot = I_b^{-1} * (torqueBody - wBody x (I_b * wBody)).
  let lBody = Vec3[T](x: iBody.x * wBody.x, y: iBody.y * wBody.y, z: iBody.z * wBody.z)
  let rhs = torqueBody - cross(wBody, lBody)
  Vec3[T](
    x: if iBody.x > T(0): rhs.x / iBody.x else: T(0),
    y: if iBody.y > T(0): rhs.y / iBody.y else: T(0),
    z: if iBody.z > T(0): rhs.z / iBody.z else: T(0),
  )

func gyroImplicitEulerBody*[T: SomeFloat](
  wBody, iBody: Vec3[T];
  dt: T;
  iterations: int = 1
): Vec3[T] =
  ## Body-frame implicit Euler gyroscopic update with configurable Newton iterations.
  if iterations <= 0 or dt == T(0):
    return wBody
  var w = wBody
  for _ in 0 ..< iterations:
    let l = Vec3[T](x: iBody.x * w.x, y: iBody.y * w.y, z: iBody.z * w.z)
    let dw = w - wBody
    let gyro = cross(w, l)
    let f = Vec3[T](
      x: iBody.x * dw.x + dt * gyro.x,
      y: iBody.y * dw.y + dt * gyro.y,
      z: iBody.z * dw.z + dt * gyro.z,
    )
    let c0 = Vec3[T](x: iBody.x, y: dt * (iBody.x - iBody.z) * w.z, z: dt * (iBody.y - iBody.x) * w.y)
    let c1 = Vec3[T](x: dt * (iBody.z - iBody.y) * w.z, y: iBody.y, z: dt * (iBody.y - iBody.x) * w.x)
    let c2 = Vec3[T](x: dt * (iBody.z - iBody.y) * w.y, y: dt * (iBody.x - iBody.z) * w.x, z: iBody.z)
    w = w - solve3x3(c0, c1, c2, f)
  w

func splitAxisX[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; ix, dt: T) {.inline.} =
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
  q = q * Quat[T](x: sin(half), y: T(0), z: T(0), w: cos(half))

func splitAxisY[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; iy, dt: T) {.inline.} =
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
  q = q * Quat[T](x: T(0), y: sin(half), z: T(0), w: cos(half))

func splitAxisZ[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; iz, dt: T) {.inline.} =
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
  q = q * Quat[T](x: T(0), y: T(0), z: sin(half), w: cos(half))

func freeRigidSplitStep*[T: SomeFloat](q: var Quat[T]; lBody: var Vec3[T]; iBody: Vec3[T]; dt: T) =
  ## McLachlan (1993) symmetric 2nd-order Lie-Poisson splitting for a free rigid body.
  let halfDt = dt * T(0.5)
  splitAxisX(q, lBody, iBody.x, halfDt)
  splitAxisY(q, lBody, iBody.y, halfDt)
  splitAxisZ(q, lBody, iBody.z, dt)
  splitAxisY(q, lBody, iBody.y, halfDt)
  splitAxisX(q, lBody, iBody.x, halfDt)
  q = normalize(q)

func stepRigidRotation*[T: SomeFloat](
  q: var Quat[T];
  wWorld: var Vec3[T];
  iBody: Vec3[T];
  torqueWorld: Vec3[T];
  dt: T;
  mode: GyroMode = gmImplicitEuler;
  implicitIterations: int = 1
) =
  ## Advances world-frame orientation q and angular velocity wWorld.
  let invIx = if iBody.x > T(0): T(1) / iBody.x else: T(0)
  let invIy = if iBody.y > T(0): T(1) / iBody.y else: T(0)
  let invIz = if iBody.z > T(0): T(1) / iBody.z else: T(0)

  case mode
  of gmNone:
    let tauB = rotate(conj(q), torqueWorld)
    let dwB = Vec3[T](x: tauB.x * invIx * dt, y: tauB.y * invIy * dt, z: tauB.z * invIz * dt)
    wWorld = wWorld + rotate(q, dwB)
    q = integrateWorldOmega(q, wWorld, dt)
  of gmImplicitEuler:
    let qInv = conj(q)
    var wB = rotate(qInv, wWorld)
    let tauB = rotate(qInv, torqueWorld)
    wB = Vec3[T](x: wB.x + tauB.x * invIx * dt, y: wB.y + tauB.y * invIy * dt, z: wB.z + tauB.z * invIz * dt)
    wB = gyroImplicitEulerBody(wB, iBody, dt, implicitIterations)
    wWorld = rotate(q, wB)
    q = integrateWorldOmega(q, wWorld, dt)
  of gmSplitting:
    let halfDt = dt * T(0.5)
    let qInv0 = conj(q)
    let wB0 = rotate(qInv0, wWorld)
    let tauB0 = rotate(qInv0, torqueWorld)
    var lB = Vec3[T](
      x: iBody.x * wB0.x + tauB0.x * halfDt,
      y: iBody.y * wB0.y + tauB0.y * halfDt,
      z: iBody.z * wB0.z + tauB0.z * halfDt,
    )
    freeRigidSplitStep(q, lB, iBody, dt)
    let tauB1 = rotate(conj(q), torqueWorld)
    lB = lB + tauB1 * halfDt
    let wB1 = Vec3[T](x: lB.x * invIx, y: lB.y * invIy, z: lB.z * invIz)
    wWorld = rotate(q, wB1)
