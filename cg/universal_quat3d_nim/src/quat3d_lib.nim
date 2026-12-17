## Generic 3D Hamilton quaternion library parameterized over `T: SomeFloat`.
##
## Conventions:
## - Hamilton algebra, right-handed, stored as `(x, y, z, w)` with `w` scalar.
## - Column-major 3x3 rotation matrices (`cols[0]` is the image of the x-axis).
## - Scaled normalization to prevent overflow/underflow at extreme magnitudes.
## - Branch-stable Shepperd (1978) matrix-to-quaternion conversion.
## - Exponential map with precision-scaled Taylor branch for small angles.

import std/[fenv, math]

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Mat3*[T: SomeFloat] = object
    cols*: array[3, Vec3[T]]

  Quat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

func isFiniteVal[T: SomeFloat](x: T): bool {.inline.} =
  classify(x) notin {fcNan, fcInf, fcNegInf}

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func quat*[T: SomeFloat](x, y, z, w: T): Quat[T] {.inline.} =
  Quat[T](x: x, y: y, z: z, w: w)

func identityQuat*[T: SomeFloat](): Quat[T] {.inline.} =
  Quat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func `-`*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  Quat[T](x: -q.x, y: -q.y, z: -q.z, w: -q.w)

func `*`*[T: SomeFloat](a, b: Quat[T]): Quat[T] {.inline.} =
  ## Hamilton product. `(a * b)` applies rotation `b` then `a`.
  Quat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  )

func conj*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  Quat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)

func dot*[T: SomeFloat](a, b: Quat[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w

func normSq*[T: SomeFloat](q: Quat[T]): T {.inline.} =
  dot(q, q)

func norm*[T: SomeFloat](q: Quat[T]): T {.inline.} =
  sqrt(normSq(q))

func normalize*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  ## Scaled normalization avoiding overflow/underflow; returns identity if zero or non-finite.
  if not (isFiniteVal(q.x) and isFiniteVal(q.y) and isFiniteVal(q.z) and isFiniteVal(q.w)):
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

func inverse*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  let nSq = normSq(q)
  if nSq == T(0) or not isFiniteVal(nSq):
    return identityQuat[T]()
  let invN = T(1) / nSq
  Quat[T](x: -q.x * invN, y: -q.y * invN, z: -q.z * invN, w: q.w * invN)

func crossVec[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func rotate*[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  ## Rotates `v` by unit quaternion `q`.
  let qv = Vec3[T](x: q.x, y: q.y, z: q.z)
  let c1 = crossVec(qv, v)
  let t = Vec3[T](x: T(2) * c1.x, y: T(2) * c1.y, z: T(2) * c1.z)
  let c2 = crossVec(qv, t)
  Vec3[T](
    x: v.x + q.w * t.x + c2.x,
    y: v.y + q.w * t.y + c2.y,
    z: v.z + q.w * t.z + c2.z,
  )

func quatFromAxisAngle*[T: SomeFloat](axis: Vec3[T]; angle: T): Quat[T] {.inline.} =
  if not (isFiniteVal(axis.x) and isFiniteVal(axis.y) and isFiniteVal(axis.z)):
    return identityQuat[T]()
  let maxAbs = max(abs(axis.x), max(abs(axis.y), abs(axis.z)))
  if maxAbs == T(0):
    return identityQuat[T]()
  let invMax = T(1) / maxAbs
  let sx = axis.x * invMax
  let sy = axis.y * invMax
  let sz = axis.z * invMax
  let invLen = T(1) / sqrt(sx * sx + sy * sy + sz * sz)
  let half = angle * T(0.5)
  let s = sin(half) * invLen
  let c = cos(half)
  Quat[T](x: sx * s, y: sy * s, z: sz * s, w: c)

func quatFromRotationVector*[T: SomeFloat](r: Vec3[T]): Quat[T] {.inline.} =
  ## Exponential map from rotation vector `r = omega * dt` to unit quaternion.
  let thetaSq = r.x * r.x + r.y * r.y + r.z * r.z
  let thresh = sqrt(epsilon(T))
  if thetaSq < thresh:
    let s = T(0.5) - thetaSq / T(48)
    let c = T(1) - thetaSq / T(8)
    return normalize(Quat[T](x: r.x * s, y: r.y * s, z: r.z * s, w: c))
  let theta = sqrt(thetaSq)
  let half = theta * T(0.5)
  let s = sin(half) / theta
  let c = cos(half)
  Quat[T](x: r.x * s, y: r.y * s, z: r.z * s, w: c)

func integrateWorldOmega*[T: SomeFloat](q: Quat[T]; omegaWorld: Vec3[T]; dt: T; renormalize: bool = true): Quat[T] {.inline.} =
  let r = Vec3[T](x: omegaWorld.x * dt, y: omegaWorld.y * dt, z: omegaWorld.z * dt)
  let next = quatFromRotationVector(r) * q
  if renormalize:
    normalize(next)
  else:
    next

func toMat3*[T: SomeFloat](q: Quat[T]): Mat3[T] {.inline.} =
  let xx = q.x * q.x
  let yy = q.y * q.y
  let zz = q.z * q.z
  let xy = q.x * q.y
  let xz = q.x * q.z
  let yz = q.y * q.z
  let wx = q.w * q.x
  let wy = q.w * q.y
  let wz = q.w * q.z
  Mat3[T](cols: [
    Vec3[T](x: T(1) - T(2) * (yy + zz), y: T(2) * (xy + wz), z: T(2) * (xz - wy)),
    Vec3[T](x: T(2) * (xy - wz), y: T(1) - T(2) * (xx + zz), z: T(2) * (yz + wx)),
    Vec3[T](x: T(2) * (xz + wy), y: T(2) * (yz - wx), z: T(1) - T(2) * (xx + yy)),
  ])

func toQuat*[T: SomeFloat](m: Mat3[T]): Quat[T] {.inline.} =
  ## Shepperd's (1978) branch-stable rotation matrix to unit quaternion conversion.
  let m00 = m.cols[0].x
  let m10 = m.cols[0].y
  let m20 = m.cols[0].z
  let m01 = m.cols[1].x
  let m11 = m.cols[1].y
  let m21 = m.cols[1].z
  let m02 = m.cols[2].x
  let m12 = m.cols[2].y
  let m22 = m.cols[2].z
  let tr = m00 + m11 + m22
  var q: Quat[T]
  if tr > T(0):
    let s = sqrt(tr + T(1)) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: (m21 - m12) * invS, y: (m02 - m20) * invS, z: (m10 - m01) * invS, w: T(0.25) * s)
  elif m00 > m11 and m00 > m22:
    let s = sqrt(T(1) + m00 - m11 - m22) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: T(0.25) * s, y: (m01 + m10) * invS, z: (m02 + m20) * invS, w: (m21 - m12) * invS)
  elif m11 > m22:
    let s = sqrt(T(1) + m11 - m00 - m22) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: (m01 + m10) * invS, y: T(0.25) * s, z: (m12 + m21) * invS, w: (m02 - m20) * invS)
  else:
    let s = sqrt(T(1) + m22 - m00 - m11) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: (m02 + m20) * invS, y: (m12 + m21) * invS, z: T(0.25) * s, w: (m10 - m01) * invS)
  normalize(q)

func nlerp*[T: SomeFloat](a, b: Quat[T]; t: T): Quat[T] {.inline.} =
  var b2 = b
  if dot(a, b) < T(0):
    b2 = -b
  let u = T(1) - t
  normalize(Quat[T](
    x: u * a.x + t * b2.x,
    y: u * a.y + t * b2.y,
    z: u * a.z + t * b2.z,
    w: u * a.w + t * b2.w,
  ))

func slerp*[T: SomeFloat](a, b: Quat[T]; t: T): Quat[T] {.inline.} =
  var b2 = b
  var d = dot(a, b)
  if d < T(0):
    b2 = -b
    d = -d
  if d > T(1):
    d = T(1)
  if d > T(1) - sqrt(epsilon(T)):
    return nlerp(a, b2, t)
  let theta = arccos(d)
  let invSin = T(1) / sin(theta)
  let w0 = sin((T(1) - t) * theta) * invSin
  let w1 = sin(t * theta) * invSin
  normalize(Quat[T](
    x: w0 * a.x + w1 * b2.x,
    y: w0 * a.y + w1 * b2.y,
    z: w0 * a.z + w1 * b2.z,
    w: w0 * a.w + w1 * b2.w,
  ))
