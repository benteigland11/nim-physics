## Generic 3D Lie-theoretic XPBD Cosserat rod core library.
##
## Implements stretch, shear, bending, and torsion constraints on SE(3) with:
## - Exact SO(3) exponential/logarithm maps and nonsingular right Jacobians
## - Steiner transverse rotary inertia
## - J^{-1}-preconditioned 1-step implicit gyroscopic update
## - Coupled 3x3 SPD block (Cholesky) and scalar Gauss-Seidel XPBD element solves
## - Zero-allocation Ericson segment-segment and piecewise-quadratic segment-box narrowphase
## - Plane contact and closed/open rod self-contact with positional Coulomb friction

import std/math

type
  RodVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  RodMat3*[T: SomeFloat] = object
    c0*, c1*, c2*: RodVec3[T]

  RodQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  RodSolveMode* = enum
    rsmBlock3x3
    rsmScalarGS

  RodPlane*[T: SomeFloat] = object
    normal*: RodVec3[T]
    offset*: T
    friction*: T

  CosseratRodCore*[T: SomeFloat] = object
    nNodes*, nElems*: int
    closed*: bool
    radius*: T
    solveMode*: RodSolveMode
    iterations*: int
    selfCollision*: bool
    friction*: T
    damping*: T
    pos*, prevPos*, vel*: seq[RodVec3[T]]
    rot*, prevRot*: seq[RodQuat[T]]
    angVel*: seq[RodVec3[T]]
    invMass*: seq[T]
    invInertia*: seq[RodVec3[T]]
    extForce*, extTorque*: seq[RodVec3[T]]
    restLen*: seq[T]
    restCurv*: seq[RodVec3[T]]
    kv*, ku*: seq[RodVec3[T]]
    lambdaV*, lambdaU*: seq[RodVec3[T]]
    planes*: seq[RodPlane[T]]

# ---------------------------------------------------------------------------
# Basic 3D Math Primitives (self-contained, generic T: SomeFloat)
# ---------------------------------------------------------------------------

func rodVec3*[T: SomeFloat](x, y, z: T): RodVec3[T] {.inline.} =
  RodVec3[T](x: x, y: y, z: z)

func zeroRodVec3*[T: SomeFloat](): RodVec3[T] {.inline.} =
  RodVec3[T](x: T(0), y: T(0), z: T(0))

func rodQuat*[T: SomeFloat](x, y, z, w: T): RodQuat[T] {.inline.} =
  RodQuat[T](x: x, y: y, z: z, w: w)

func identityRodQuat*[T: SomeFloat](): RodQuat[T] {.inline.} =
  RodQuat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func rodMat3Cols*[T: SomeFloat](c0, c1, c2: RodVec3[T]): RodMat3[T] {.inline.} =
  RodMat3[T](c0: c0, c1: c1, c2: c2)

func identityRodMat3*[T: SomeFloat](): RodMat3[T] {.inline.} =
  RodMat3[T](
    c0: rodVec3(T(1), T(0), T(0)),
    c1: rodVec3(T(0), T(1), T(0)),
    c2: rodVec3(T(0), T(0), T(1)),
  )

func `+`*[T: SomeFloat](a, b: RodVec3[T]): RodVec3[T] {.inline.} =
  rodVec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: RodVec3[T]): RodVec3[T] {.inline.} =
  rodVec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `-`*[T: SomeFloat](a: RodVec3[T]): RodVec3[T] {.inline.} =
  rodVec3(-a.x, -a.y, -a.z)

func `*`*[T: SomeFloat](a: RodVec3[T]; s: T): RodVec3[T] {.inline.} =
  rodVec3(a.x * s, a.y * s, a.z * s)

func `*`*[T: SomeFloat](s: T; a: RodVec3[T]): RodVec3[T] {.inline.} =
  rodVec3(a.x * s, a.y * s, a.z * s)

func dot*[T: SomeFloat](a, b: RodVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: RodVec3[T]): RodVec3[T] {.inline.} =
  rodVec3(
    a.y * b.z - a.z * b.y,
    a.z * b.x - a.x * b.z,
    a.x * b.y - a.y * b.x,
  )

func lengthSq*[T: SomeFloat](a: RodVec3[T]): T {.inline.} =
  dot(a, a)

func length*[T: SomeFloat](a: RodVec3[T]): T {.inline.} =
  sqrt(lengthSq(a))

func normalize*[T: SomeFloat](a: RodVec3[T]): RodVec3[T] {.inline.} =
  let l = length(a)
  if l > T(0): a * (T(1) / l) else: zeroRodVec3[T]()

func `+`*[T: SomeFloat](a, b: RodMat3[T]): RodMat3[T] {.inline.} =
  rodMat3Cols(a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2)

func `-`*[T: SomeFloat](a, b: RodMat3[T]): RodMat3[T] {.inline.} =
  rodMat3Cols(a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2)

func `*`*[T: SomeFloat](a: RodMat3[T]; s: T): RodMat3[T] {.inline.} =
  rodMat3Cols(a.c0 * s, a.c1 * s, a.c2 * s)

func `*`*[T: SomeFloat](m: RodMat3[T]; v: RodVec3[T]): RodVec3[T] {.inline.} =
  rodVec3(
    m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
    m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
    m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
  )

func `*`*[T: SomeFloat](a, b: RodMat3[T]): RodMat3[T] {.inline.} =
  rodMat3Cols(a * b.c0, a * b.c1, a * b.c2)

func transpose*[T: SomeFloat](m: RodMat3[T]): RodMat3[T] {.inline.} =
  rodMat3Cols(
    rodVec3(m.c0.x, m.c1.x, m.c2.x),
    rodVec3(m.c0.y, m.c1.y, m.c2.y),
    rodVec3(m.c0.z, m.c1.z, m.c2.z),
  )

func skew*[T: SomeFloat](v: RodVec3[T]): RodMat3[T] {.inline.} =
  rodMat3Cols(
    rodVec3(T(0), v.z, -v.y),
    rodVec3(-v.z, T(0), v.x),
    rodVec3(v.y, -v.x, T(0)),
  )

func quatConj*[T: SomeFloat](q: RodQuat[T]): RodQuat[T] {.inline.} =
  rodQuat(-q.x, -q.y, -q.z, q.w)

func quatMul*[T: SomeFloat](a, b: RodQuat[T]): RodQuat[T] {.inline.} =
  rodQuat(
    a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  )

func quatNormalize*[T: SomeFloat](q: RodQuat[T]): RodQuat[T] {.inline.} =
  let n2 = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if n2 > T(0):
    let invN = T(1) / sqrt(n2)
    rodQuat(q.x * invN, q.y * invN, q.z * invN, q.w * invN)
  else:
    identityRodQuat[T]()

func quatToMat3*[T: SomeFloat](q: RodQuat[T]): RodMat3[T] {.inline.} =
  let xx = q.x * q.x; let yy = q.y * q.y; let zz = q.z * q.z
  let xy = q.x * q.y; let xz = q.x * q.z; let yz = q.y * q.z
  let wx = q.w * q.x; let wy = q.w * q.y; let wz = q.w * q.z
  rodMat3Cols(
    rodVec3(T(1) - T(2) * (yy + zz), T(2) * (xy + wz), T(2) * (xz - wy)),
    rodVec3(T(2) * (xy - wz), T(1) - T(2) * (xx + zz), T(2) * (yz + wx)),
    rodVec3(T(2) * (xz + wy), T(2) * (yz - wx), T(1) - T(2) * (xx + yy)),
  )

func mat3ToQuat*[T: SomeFloat](m: RodMat3[T]): RodQuat[T] {.inline.} =
  let d1 = m.c0; let d2 = m.c1; let d3 = m.c2
  let tr = d1.x + d2.y + d3.z
  var q: RodQuat[T]
  if tr > T(0):
    let s = sqrt(tr + T(1)) * T(2)
    q = rodQuat((d2.z - d3.y) / s, (d3.x - d1.z) / s, (d1.y - d2.x) / s, T(0.25) * s)
  elif d1.x > d2.y and d1.x > d3.z:
    let s = sqrt(T(1) + d1.x - d2.y - d3.z) * T(2)
    q = rodQuat(T(0.25) * s, (d2.x + d1.y) / s, (d3.x + d1.z) / s, (d2.z - d3.y) / s)
  elif d2.y > d3.z:
    let s = sqrt(T(1) + d2.y - d1.x - d3.z) * T(2)
    q = rodQuat((d2.x + d1.y) / s, T(0.25) * s, (d3.y + d2.z) / s, (d3.x - d1.z) / s)
  else:
    let s = sqrt(T(1) + d3.z - d1.x - d2.y) * T(2)
    q = rodQuat((d3.x + d1.z) / s, (d3.y + d2.z) / s, T(0.25) * s, (d1.y - d2.x) / s)
  quatNormalize(q)

func matMulDiagMatT*[T: SomeFloat](j: RodMat3[T]; d: RodVec3[T]): RodMat3[T] {.inline.} =
  let c0 = j.c0; let c1 = j.c1; let c2 = j.c2
  let jc0 = c0 * d.x; let jc1 = c1 * d.y; let jc2 = c2 * d.z
  let r00 = jc0.x * c0.x + jc1.x * c1.x + jc2.x * c2.x
  let r10 = jc0.y * c0.x + jc1.y * c1.x + jc2.y * c2.x
  let r20 = jc0.z * c0.x + jc1.z * c1.x + jc2.z * c2.x
  let r11 = jc0.y * c0.y + jc1.y * c1.y + jc2.y * c2.y
  let r21 = jc0.z * c0.y + jc1.z * c1.y + jc2.z * c2.y
  let r22 = jc0.z * c0.z + jc1.z * c1.z + jc2.z * c2.z
  rodMat3Cols(
    rodVec3(r00, r10, r20),
    rodVec3(r10, r11, r21),
    rodVec3(r20, r21, r22),
  )

func addDiag*[T: SomeFloat](m: RodMat3[T]; d: RodVec3[T]): RodMat3[T] {.inline.} =
  rodMat3Cols(
    rodVec3(m.c0.x + d.x, m.c0.y, m.c0.z),
    rodVec3(m.c1.x, m.c1.y + d.y, m.c1.z),
    rodVec3(m.c2.x, m.c2.y, m.c2.z + d.z),
  )

# ---------------------------------------------------------------------------
# Exact SO(3) Lie Group & J^{-1}-Preconditioned Implicit Gyro
# ---------------------------------------------------------------------------

func expMapQuat*[T: SomeFloat](phi: RodVec3[T]): RodQuat[T] {.inline.} =
  let th2 = lengthSq(phi)
  let thresh = when T is float32: T(1e-4) else: T(1e-8)
  if th2 < thresh:
    let s = T(0.5) - th2 * (T(1.0 / 48.0) - th2 * T(1.0 / 3840.0))
    let c = T(1) - th2 * (T(0.125) - th2 * T(1.0 / 384.0))
    return quatNormalize(rodQuat(phi.x * s, phi.y * s, phi.z * s, c))
  let th = sqrt(th2)
  let halfTh = T(0.5) * th
  let s = sin(halfTh) / th
  let c = cos(halfTh)
  rodQuat(phi.x * s, phi.y * s, phi.z * s, c)

func logMapQuat*[T: SomeFloat](qIn: RodQuat[T]): RodVec3[T] {.inline.} =
  var q = qIn
  if q.w < T(0):
    q = rodQuat(-q.x, -q.y, -q.z, -q.w)
  let v = rodVec3(q.x, q.y, q.z)
  let vLenSq = lengthSq(v)
  let thresh = when T is float32: T(1e-8) else: T(1e-16)
  if vLenSq < thresh:
    let invW = if q.w > T(1e-12): T(1) / q.w else: T(1)
    let fac = T(2) * invW * (T(1) - vLenSq * invW * invW * T(1.0 / 3.0))
    return v * fac
  let vLen = sqrt(vLenSq)
  let ang = T(2) * arctan2(vLen, q.w)
  v * (ang / vLen)

func boxplus*[T: SomeFloat](q: RodQuat[T]; phi: RodVec3[T]): RodQuat[T] {.inline.} =
  quatNormalize(quatMul(q, expMapQuat(phi)))

func boxminus*[T: SomeFloat](q2, q1: RodQuat[T]): RodVec3[T] {.inline.} =
  logMapQuat(quatMul(quatConj(q1), q2))

func rightJacobian*[T: SomeFloat](theta: RodVec3[T]): RodMat3[T] {.inline.} =
  let th2 = lengthSq(theta)
  let k = skew(theta)
  let k2 = k * k
  let thresh = when T is float32: T(1e-4) else: T(1e-8)
  var c1, c2: T
  if th2 < thresh:
    c1 = T(0.5) - th2 * (T(1.0 / 24.0) - th2 * T(1.0 / 720.0))
    c2 = T(1.0 / 6.0) - th2 * (T(1.0 / 120.0) - th2 * T(1.0 / 5040.0))
  else:
    let th = sqrt(th2)
    c1 = (T(1) - cos(th)) / th2
    c2 = (th - sin(th)) / (th2 * th)
  identityRodMat3[T]() - k * c1 + k2 * c2

func rightJacobianInv*[T: SomeFloat](theta: RodVec3[T]): RodMat3[T] {.inline.} =
  ## Nonsingular half-angle formulation of J_r^{-1}(theta) on [0, pi).
  let th2 = lengthSq(theta)
  let k = skew(theta)
  let k2 = k * k
  let thresh = when T is float32: T(1e-4) else: T(1e-8)
  var d2: T
  if th2 < thresh:
    d2 = T(1.0 / 12.0) + th2 * (T(1.0 / 720.0) + th2 * T(1.0 / 30240.0))
  else:
    let th = sqrt(th2)
    let halfTh = T(0.5) * th
    d2 = T(1) / th2 - cos(halfTh) / (T(2) * th * sin(halfTh))
  identityRodMat3[T]() + k * T(0.5) + k2 * d2

func solveSpd3*[T: SomeFloat](a: RodMat3[T]; b: RodVec3[T]): RodVec3[T] {.inline.} =
  ## Exact 3x3 symmetric positive-definite Cholesky solve.
  let a00 = a.c0.x; let a10 = a.c0.y; let a20 = a.c0.z
  let a11 = a.c1.y; let a21 = a.c1.z; let a22 = a.c2.z
  let eps = when T is float32: T(1e-12) else: T(1e-24)
  if a00 <= eps: return zeroRodVec3[T]()
  let l00 = sqrt(a00); let invL00 = T(1) / l00
  let l10 = a10 * invL00; let l20 = a20 * invL00
  let d11 = a11 - l10 * l10
  if d11 <= eps: return zeroRodVec3[T]()
  let l11 = sqrt(d11); let invL11 = T(1) / l11
  let l21 = (a21 - l20 * l10) * invL11
  let d22 = a22 - l20 * l20 - l21 * l21
  if d22 <= eps: return zeroRodVec3[T]()
  let l22 = sqrt(d22)
  let y0 = b.x * invL00
  let y1 = (b.y - l10 * y0) * invL11
  let y2 = (b.z - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) * invL11
  let x0 = (y0 - l10 * x1 - l20 * x2) * invL00
  rodVec3(x0, x1, x2)

func solveImplicitGyroPrecond*[T: SomeFloat](
  w0, invI, extTorque: RodVec3[T]; h: T
): RodVec3[T] {.inline.} =
  ## Dimensionless J^{-1}-preconditioned 1-step implicit Euler gyroscopic update.
  if invI.x <= T(0) and invI.y <= T(0) and invI.z <= T(0):
    return zeroRodVec3[T]()
  let ix = if invI.x > T(0): T(1) / invI.x else: T(0)
  let iy = if invI.y > T(0): T(1) / invI.y else: T(0)
  let iz = if invI.z > T(0): T(1) / invI.z else: T(0)
  let jw = rodVec3(ix * w0.x, iy * w0.y, iz * w0.z)
  let rhsT = cross(w0, jw) - extTorque
  let rhs = rodVec3(rhsT.x * invI.x, rhsT.y * invI.y, rhsT.z * invI.z) * h
  let wxJ = rodMat3Cols(
    rodVec3(T(0), w0.z * ix, -w0.y * ix),
    rodVec3(-w0.z * iy, T(0), w0.x * iy),
    rodVec3(w0.y * iz, -w0.x * iz, T(0)),
  )
  let m = wxJ - skew(jw)
  let mc0 = m.c0; let mc1 = m.c1; let mc2 = m.c2
  let ac0 = rodVec3(T(1) + h * mc0.x * invI.x, h * mc0.y * invI.y, h * mc0.z * invI.z)
  let ac1 = rodVec3(h * mc1.x * invI.x, T(1) + h * mc1.y * invI.y, h * mc1.z * invI.z)
  let ac2 = rodVec3(h * mc2.x * invI.x, h * mc2.y * invI.y, T(1) + h * mc2.z * invI.z)
  let det = ac0.x * (ac1.y * ac2.z - ac2.y * ac1.z) -
            ac1.x * (ac0.y * ac2.z - ac2.y * ac0.z) +
            ac2.x * (ac0.y * ac1.z - ac1.y * ac0.z)
  let detEps = when T is float32: T(1e-12) else: T(1e-24)
  if abs(det) < detEps:
    return w0 + rodVec3(extTorque.x * invI.x, extTorque.y * invI.y, extTorque.z * invI.z) * h
  let invDet = T(1) / det
  let dwx = (rhs.x * (ac1.y * ac2.z - ac2.y * ac1.z) -
             ac1.x * (rhs.y * ac2.z - ac2.y * rhs.z) +
             ac2.x * (rhs.y * ac1.z - ac1.y * rhs.z)) * invDet
  let dwy = (ac0.x * (rhs.y * ac2.z - ac2.y * rhs.z) -
             rhs.x * (ac0.y * ac2.z - ac2.y * ac0.z) +
             ac2.x * (ac0.y * rhs.z - rhs.y * ac0.z)) * invDet
  let dwz = (ac0.x * (ac1.y * rhs.z - rhs.y * ac1.z) -
             ac1.x * (ac0.y * rhs.z - rhs.y * ac0.z) +
             rhs.x * (ac0.y * ac1.z - ac1.y * ac0.z)) * invDet
  w0 - rodVec3(dwx, dwy, dwz)

# ---------------------------------------------------------------------------
# Exact Analytic Narrowphase (zero heap allocation)
# ---------------------------------------------------------------------------

func closestSegmentSegment*[T: SomeFloat](
  p1, q1, p2, q2: RodVec3[T]
): tuple[s, t: T, c1, c2: RodVec3[T]] {.inline.} =
  ## Ericson (2004) §5.1.9 exact closest points between two 3D line segments.
  let d1 = q1 - p1; let d2 = q2 - p2; let r = p1 - p2
  let a = dot(d1, d1); let e = dot(d2, d2); let f = dot(d2, r)
  let eps = when T is float32: T(1e-12) else: T(1e-24)
  var s, t: T
  if a <= eps and e <= eps:
    return (T(0), T(0), p1, p2)
  if a <= eps:
    s = T(0); t = clamp(f / e, T(0), T(1))
  else:
    let c = dot(d1, r)
    if e <= eps:
      t = T(0); s = clamp(-c / a, T(0), T(1))
    else:
      let b = dot(d1, d2)
      let denom = a * e - b * b
      s = if denom != T(0): clamp((b * f - c * e) / denom, T(0), T(1)) else: T(0)
      t = (b * s + f) / e
      if t < T(0):
        t = T(0); s = clamp(-c / a, T(0), T(1))
      elif t > T(1):
        t = T(1); s = clamp((b - c) / a, T(0), T(1))
  (s, t, p1 + d1 * s, p2 + d2 * t)

func closestSegmentBoxLocal*[T: SomeFloat](
  p0, p1, halfExtents: RodVec3[T]
): tuple[s: T, segPt, boxPt: RodVec3[T]] {.inline.} =
  ## Exact zero-allocation piecewise-quadratic closest point between a 3D segment
  ## and an origin-centered axis-aligned box [-he, +he].
  let d = p1 - p0
  var ts: array[10, T]
  ts[0] = T(0); ts[1] = T(1)
  var nT = 2
  let epsCross = when T is float32: T(1e-7) else: T(1e-12)
  template addCross(p0c, dc, hc: T) =
    if abs(dc) > epsCross:
      let tA = (hc - p0c) / dc
      if tA > T(0) and tA < T(1) and nT < 10:
        ts[nT] = tA; inc nT
      let tB = (-hc - p0c) / dc
      if tB > T(0) and tB < T(1) and nT < 10:
        ts[nT] = tB; inc nT
  addCross(p0.x, d.x, halfExtents.x)
  addCross(p0.y, d.y, halfExtents.y)
  addCross(p0.z, d.z, halfExtents.z)
  for i in 1 ..< nT:
    let key = ts[i]; var j = i - 1
    while j >= 0 and ts[j] > key:
      ts[j + 1] = ts[j]; dec j
    ts[j + 1] = key
  var bestS = T(0)
  var bestSeg = p0
  var bestBox = rodVec3(
    clamp(p0.x, -halfExtents.x, halfExtents.x),
    clamp(p0.y, -halfExtents.y, halfExtents.y),
    clamp(p0.z, -halfExtents.z, halfExtents.z),
  )
  var bestDistSq = lengthSq(bestSeg - bestBox)
  let epsDen = when T is float32: T(1e-14) else: T(1e-24)
  for i in 0 ..< nT - 1:
    let t0 = ts[i]; let t1 = ts[i + 1]
    if t1 - t0 <= epsCross: continue
    let tm = T(0.5) * (t0 + t1)
    let pm = p0 + d * tm
    var num = T(0); var den = T(0)
    if pm.x > halfExtents.x: num += (p0.x - halfExtents.x) * d.x; den += d.x * d.x
    elif pm.x < -halfExtents.x: num += (p0.x + halfExtents.x) * d.x; den += d.x * d.x
    if pm.y > halfExtents.y: num += (p0.y - halfExtents.y) * d.y; den += d.y * d.y
    elif pm.y < -halfExtents.y: num += (p0.y + halfExtents.y) * d.y; den += d.y * d.y
    if pm.z > halfExtents.z: num += (p0.z - halfExtents.z) * d.z; den += d.z * d.z
    elif pm.z < -halfExtents.z: num += (p0.z + halfExtents.z) * d.z; den += d.z * d.z
    let cand = if den > epsDen: clamp(-num / den, t0, t1) else: t0
    for sTry in [t0, cand, t1]:
      let sp = p0 + d * sTry
      let bp = rodVec3(
        clamp(sp.x, -halfExtents.x, halfExtents.x),
        clamp(sp.y, -halfExtents.y, halfExtents.y),
        clamp(sp.z, -halfExtents.z, halfExtents.z),
      )
      let dSq = lengthSq(sp - bp)
      if dSq < bestDistSq:
        bestDistSq = dSq; bestS = sTry; bestSeg = sp; bestBox = bp
  (bestS, bestSeg, bestBox)

# ---------------------------------------------------------------------------
# Cosserat Rod Constructors
# ---------------------------------------------------------------------------

func allocRodCore[T: SomeFloat](
  nNodes, nElems: int; closed: bool; radius: T;
  iterations: int; solveMode: RodSolveMode; friction, damping: T; selfCollision: bool
): CosseratRodCore[T] =
  result.nNodes = nNodes
  result.nElems = nElems
  result.closed = closed
  result.radius = radius
  result.solveMode = solveMode
  result.iterations = iterations
  result.selfCollision = selfCollision
  result.friction = friction
  result.damping = damping
  result.pos = newSeq[RodVec3[T]](nNodes)
  result.prevPos = newSeq[RodVec3[T]](nNodes)
  result.vel = newSeq[RodVec3[T]](nNodes)
  result.rot = newSeq[RodQuat[T]](nNodes)
  result.prevRot = newSeq[RodQuat[T]](nNodes)
  result.angVel = newSeq[RodVec3[T]](nNodes)
  result.invMass = newSeq[T](nNodes)
  result.invInertia = newSeq[RodVec3[T]](nNodes)
  result.extForce = newSeq[RodVec3[T]](nNodes)
  result.extTorque = newSeq[RodVec3[T]](nNodes)
  result.restLen = newSeq[T](nElems)
  result.restCurv = newSeq[RodVec3[T]](nElems)
  result.kv = newSeq[RodVec3[T]](nElems)
  result.ku = newSeq[RodVec3[T]](nElems)
  result.lambdaV = newSeq[RodVec3[T]](nElems)
  result.lambdaU = newSeq[RodVec3[T]](nElems)
  result.planes = @[]

func frameFromTangent[T: SomeFloat](tangent: RodVec3[T]): RodQuat[T] {.inline.} =
  let d3 = normalize(tangent)
  let upCand = if abs(d3.y) < T(0.9): rodVec3(T(0), T(1), T(0)) else: rodVec3(T(1), T(0), T(0))
  let d1 = normalize(cross(upCand, d3))
  let d2 = cross(d3, d1)
  mat3ToQuat(rodMat3Cols(d1, d2, d3))

func initStraightRodCore*[T: SomeFloat](
  nElems: int; length, radius, density, youngsE, poissonNu: T;
  dir: RodVec3[T] = default(RodVec3[T]);
  origin: RodVec3[T] = default(RodVec3[T]);
  initRot: RodQuat[T] = default(RodQuat[T]);
  iterations: int = 8;
  solveMode: RodSolveMode = rsmBlock3x3;
  friction: T = T(0.4);
  damping: T = T(0);
  selfCollision: bool = false;
  i1Scale: T = T(1);
  i2Scale: T = T(1);
): CosseratRodCore[T] =
  let dirEff = if lengthSq(dir) > T(0): normalize(dir) else: rodVec3(T(0), T(0), T(1))
  let hasRot = initRot.w != T(0) or initRot.x != T(0) or initRot.y != T(0) or initRot.z != T(0)
  let rotEff = if hasRot: quatNormalize(initRot) else: frameFromTangent(dirEff)
  let nNodes = nElems + 1
  let ell = length / T(nElems)
  let gMod = youngsE / (T(2) * (T(1) + poissonNu))
  let kShear = T(6) * (T(1) + poissonNu) / (T(7) + T(6) * poissonNu)
  let area = T(PI) * radius * radius
  let iCirc = T(0.25) * T(PI) * radius * radius * radius * radius
  let i1 = iCirc * i1Scale
  let i2 = iCirc * i2Scale
  let jTor = i1 + i2
  result = allocRodCore[T](nNodes, nElems, false, radius, iterations, solveMode, friction, damping, selfCollision)
  for k in 0 ..< nNodes:
    result.pos[k] = origin + dirEff * (T(k) * ell)
    result.prevPos[k] = result.pos[k]
    result.rot[k] = rotEff
    result.prevRot[k] = rotEff
    let segW = if k == 0 or k == nNodes - 1: T(0.5) * ell else: ell
    let mk = density * area * segW
    result.invMass[k] = T(1) / mk
    let jSteiner = T(1.0 / 12.0) * mk * ell * ell
    result.invInertia[k] = rodVec3(
      T(1) / (density * i1 * segW + jSteiner),
      T(1) / (density * i2 * segW + jSteiner),
      T(1) / (density * jTor * segW),
    )
  for e in 0 ..< nElems:
    result.restLen[e] = ell
    result.restCurv[e] = zeroRodVec3[T]()
    result.kv[e] = rodVec3(kShear * gMod * area, kShear * gMod * area, youngsE * area)
    result.ku[e] = rodVec3(youngsE * i1, youngsE * i2, gMod * jTor)

func initHelicalRodCore*[T: SomeFloat](
  nElems: int; helixRadius, pitch, turns, rodRadius, density, youngsE, poissonNu: T;
  origin: RodVec3[T] = default(RodVec3[T]);
  iterations: int = 8;
  solveMode: RodSolveMode = rsmBlock3x3;
  friction: T = T(0.4);
  damping: T = T(0);
  selfCollision: bool = false;
): CosseratRodCore[T] =
  let nNodes = nElems + 1
  let totalAngle = T(2) * T(PI) * turns
  let bPitch = pitch / (T(2) * T(PI))
  let totalLen = totalAngle * sqrt(helixRadius * helixRadius + bPitch * bPitch)
  let ell = totalLen / T(nElems)
  let gMod = youngsE / (T(2) * (T(1) + poissonNu))
  let kShear = T(6) * (T(1) + poissonNu) / (T(7) + T(6) * poissonNu)
  let area = T(PI) * rodRadius * rodRadius
  let iCirc = T(0.25) * T(PI) * rodRadius * rodRadius * rodRadius * rodRadius
  let jTor = T(2) * iCirc
  result = allocRodCore[T](nNodes, nElems, false, rodRadius, iterations, solveMode, friction, damping, selfCollision)
  for k in 0 ..< nNodes:
    let theta = totalAngle * (T(k) / T(nElems))
    let cT = cos(theta); let sT = sin(theta)
    result.pos[k] = origin + rodVec3(helixRadius * cT, helixRadius * sT, bPitch * theta)
    result.prevPos[k] = result.pos[k]
    let d3 = normalize(rodVec3(-helixRadius * sT, helixRadius * cT, bPitch))
    let d1 = rodVec3(cT, sT, T(0))
    let d2 = cross(d3, d1)
    result.rot[k] = mat3ToQuat(rodMat3Cols(d1, d2, d3))
    result.prevRot[k] = result.rot[k]
    let segW = if k == 0 or k == nNodes - 1: T(0.5) * ell else: ell
    let mk = density * area * segW
    result.invMass[k] = T(1) / mk
    let jSteiner = T(1.0 / 12.0) * mk * ell * ell
    result.invInertia[k] = rodVec3(
      T(1) / (density * iCirc * segW + jSteiner),
      T(1) / (density * iCirc * segW + jSteiner),
      T(1) / (density * jTor * segW),
    )
  for e in 0 ..< nElems:
    let segLen = length(result.pos[e + 1] - result.pos[e])
    result.restLen[e] = segLen
    result.restCurv[e] = boxminus(result.rot[e + 1], result.rot[e]) * (T(1) / segLen)
    result.kv[e] = rodVec3(kShear * gMod * area, kShear * gMod * area, youngsE * area)
    result.ku[e] = rodVec3(youngsE * iCirc, youngsE * iCirc, gMod * jTor)

func initCircularRingRodCore*[T: SomeFloat](
  nElems: int; ringRadius, rodRadius, density, youngsE, poissonNu: T;
  twistTurns: T = T(0);
  zPerturb: T = T(0);
  origin: RodVec3[T] = default(RodVec3[T]);
  iterations: int = 8;
  solveMode: RodSolveMode = rsmBlock3x3;
  friction: T = T(0.2);
  damping: T = T(0);
  selfCollision: bool = true;
): CosseratRodCore[T] =
  let nNodes = nElems
  let ell = T(2) * T(PI) * ringRadius / T(nElems)
  let gMod = youngsE / (T(2) * (T(1) + poissonNu))
  let kShear = T(6) * (T(1) + poissonNu) / (T(7) + T(6) * poissonNu)
  let area = T(PI) * rodRadius * rodRadius
  let iCirc = T(0.25) * T(PI) * rodRadius * rodRadius * rodRadius * rodRadius
  let jTor = T(2) * iCirc
  result = allocRodCore[T](nNodes, nElems, true, rodRadius, iterations, solveMode, friction, damping, selfCollision)
  for k in 0 ..< nNodes:
    let phi = T(2) * T(PI) * T(k) / T(nElems)
    let pz = zPerturb * sin(T(2) * phi)
    result.pos[k] = origin + rodVec3(ringRadius * cos(phi), ringRadius * sin(phi), pz)
    result.prevPos[k] = result.pos[k]
    let tw = twistTurns * phi
    let cT = cos(tw); let sT = sin(tw)
    let d3 = rodVec3(-sin(phi), cos(phi), T(0))
    let d1Base = rodVec3(-cos(phi), -sin(phi), T(0))
    let d2Base = rodVec3(T(0), T(0), T(1))
    let d1 = d1Base * cT + d2Base * sT
    let d2 = d2Base * cT - d1Base * sT
    result.rot[k] = mat3ToQuat(rodMat3Cols(d1, d2, d3))
    result.prevRot[k] = result.rot[k]
    let mk = density * area * ell
    result.invMass[k] = T(1) / mk
    result.invInertia[k] = rodVec3(
      T(1) / (density * iCirc * ell),
      T(1) / (density * iCirc * ell),
      T(1) / (density * jTor * ell),
    )
  for e in 0 ..< nElems:
    result.restLen[e] = ell
    result.restCurv[e] = zeroRodVec3[T]()
    result.kv[e] = rodVec3(kShear * gMod * area, kShear * gMod * area, youngsE * area)
    result.ku[e] = rodVec3(youngsE * iCirc, youngsE * iCirc, gMod * jTor)

func setNodeFixed*[T: SomeFloat](
  rod: var CosseratRodCore[T]; nodeIdx: int; fixPos: bool = true; fixRot: bool = true
) {.inline.} =
  if nodeIdx < 0 or nodeIdx >= rod.nNodes: return
  if fixPos:
    rod.invMass[nodeIdx] = T(0)
    rod.vel[nodeIdx] = zeroRodVec3[T]()
  if fixRot:
    rod.invInertia[nodeIdx] = zeroRodVec3[T]()
    rod.angVel[nodeIdx] = zeroRodVec3[T]()

# ---------------------------------------------------------------------------
# XPBD Element, Plane, Self-Contact, and Substep Solvers
# ---------------------------------------------------------------------------

func solveRodElement*[T: SomeFloat](rod: var CosseratRodCore[T]; e: int; invH2: T) {.inline.} =
  let a = e
  let b = if rod.closed: (e + 1) mod rod.nNodes else: e + 1
  let ell = rod.restLen[e]; let invEll = T(1) / ell; let invEll2 = invEll * invEll
  let wPa = rod.invMass[a]; let wPb = rod.invMass[b]
  let wQa = rod.invInertia[a]; let wQb = rod.invInertia[b]
  let diagEps = when T is float32: T(1e-12) else: T(1e-24)

  # 1. Stretch-Shear C_v
  block:
    let th = boxminus(rod.rot[b], rod.rot[a])
    let qm = boxplus(rod.rot[a], th * T(0.5))
    let rMid = quatToMat3(qm); let rMidT = transpose(rMid)
    let vLocal = (rMidT * (rod.pos[b] - rod.pos[a])) * invEll
    let cv = vLocal - rodVec3(T(0), T(0), T(1))
    let jrInv = rightJacobianInv(th)
    let mb = rightJacobian(th * T(0.5)) * jrInv * T(0.5)
    let ma = transpose(mb)
    let jva = skew(vLocal) * ma; let jvb = skew(vLocal) * mb
    let kv = rod.kv[e]
    let alphaV = rodVec3(invH2 / (ell * kv.x), invH2 / (ell * kv.y), invH2 / (ell * kv.z))
    let tDiag = (wPa + wPb) * invEll2
    var sMat = matMulDiagMatT(jva, wQa) + matMulDiagMatT(jvb, wQb)
    sMat = addDiag(sMat, rodVec3(tDiag + alphaV.x, tDiag + alphaV.y, tDiag + alphaV.z))
    let rhs = -(cv + rodVec3(alphaV.x * rod.lambdaV[e].x, alphaV.y * rod.lambdaV[e].y, alphaV.z * rod.lambdaV[e].z))
    let dLam =
      if rod.solveMode == rsmBlock3x3:
        solveSpd3(sMat, rhs)
      else:
        rodVec3(
          if sMat.c0.x > diagEps: rhs.x / sMat.c0.x else: T(0),
          if sMat.c1.y > diagEps: rhs.y / sMat.c1.y else: T(0),
          if sMat.c2.z > diagEps: rhs.z / sMat.c2.z else: T(0),
        )
    rod.lambdaV[e] = rod.lambdaV[e] + dLam
    let fWorld = rMid * (dLam * invEll)
    if wPa > T(0): rod.pos[a] = rod.pos[a] - fWorld * wPa
    if wPb > T(0): rod.pos[b] = rod.pos[b] + fWorld * wPb
    let gQa = transpose(jva) * dLam; let gQb = transpose(jvb) * dLam
    if wQa.x > T(0) or wQa.y > T(0) or wQa.z > T(0):
      rod.rot[a] = boxplus(rod.rot[a], rodVec3(wQa.x * gQa.x, wQa.y * gQa.y, wQa.z * gQa.z))
    if wQb.x > T(0) or wQb.y > T(0) or wQb.z > T(0):
      rod.rot[b] = boxplus(rod.rot[b], rodVec3(wQb.x * gQb.x, wQb.y * gQb.y, wQb.z * gQb.z))

  # 2. Bend-Twist C_u
  block:
    let th = boxminus(rod.rot[b], rod.rot[a])
    let cu = th * invEll - rod.restCurv[e]
    let jrInv = rightJacobianInv(th)
    let jua = transpose(jrInv) * (-invEll)
    let jub = jrInv * invEll
    let ku = rod.ku[e]
    let alphaU = rodVec3(invH2 / (ell * ku.x), invH2 / (ell * ku.y), invH2 / (ell * ku.z))
    var sMat = matMulDiagMatT(jua, wQa) + matMulDiagMatT(jub, wQb)
    sMat = addDiag(sMat, alphaU)
    let rhs = -(cu + rodVec3(alphaU.x * rod.lambdaU[e].x, alphaU.y * rod.lambdaU[e].y, alphaU.z * rod.lambdaU[e].z))
    let dLam =
      if rod.solveMode == rsmBlock3x3:
        solveSpd3(sMat, rhs)
      else:
        rodVec3(
          if sMat.c0.x > diagEps: rhs.x / sMat.c0.x else: T(0),
          if sMat.c1.y > diagEps: rhs.y / sMat.c1.y else: T(0),
          if sMat.c2.z > diagEps: rhs.z / sMat.c2.z else: T(0),
        )
    rod.lambdaU[e] = rod.lambdaU[e] + dLam
    let gQa = transpose(jua) * dLam; let gQb = transpose(jub) * dLam
    if wQa.x > T(0) or wQa.y > T(0) or wQa.z > T(0):
      rod.rot[a] = boxplus(rod.rot[a], rodVec3(wQa.x * gQa.x, wQa.y * gQa.y, wQa.z * gQa.z))
    if wQb.x > T(0) or wQb.y > T(0) or wQb.z > T(0):
      rod.rot[b] = boxplus(rod.rot[b], rodVec3(wQb.x * gQb.x, wQb.y * gQb.y, wQb.z * gQb.z))

func solveRodPlanes*[T: SomeFloat](rod: var CosseratRodCore[T]) =
  if rod.planes.len == 0: return
  let epsT = when T is float32: T(1e-7) else: T(1e-12)
  for pIdx in 0 ..< rod.planes.len:
    let pl = rod.planes[pIdx]
    let mu = sqrt(max(T(0), rod.friction * pl.friction))
    for k in 0 ..< rod.nNodes:
      if rod.invMass[k] <= T(0): continue
      let sd = dot(rod.pos[k], pl.normal) - pl.offset
      let pen = rod.radius - sd
      if pen > T(0):
        rod.pos[k] = rod.pos[k] + pl.normal * pen
        if mu > T(0):
          let dp = rod.pos[k] - rod.prevPos[k]
          let dpT = dp - pl.normal * dot(dp, pl.normal)
          let dpTLen = length(dpT)
          if dpTLen > epsT:
            let scale = min(T(1), mu * pen / dpTLen)
            rod.pos[k] = rod.pos[k] - dpT * scale

func solveRodSelfContacts*[T: SomeFloat](rod: var CosseratRodCore[T]) =
  if not rod.selfCollision: return
  let dMin = T(2) * rod.radius
  let dMinSq = dMin * dMin
  let nE = rod.nElems
  let epsSq = when T is float32: T(1e-12) else: T(1e-24)
  let epsT = when T is float32: T(1e-7) else: T(1e-12)
  for i in 0 ..< nE:
    let ia = i
    let ib = if rod.closed: (i + 1) mod rod.nNodes else: i + 1
    for j in (i + 2) ..< nE:
      if rod.closed and i == 0 and j == nE - 1: continue
      let ja = j
      let jb = if rod.closed: (j + 1) mod rod.nNodes else: j + 1
      let (s, t, c1, c2) = closestSegmentSegment(rod.pos[ia], rod.pos[ib], rod.pos[ja], rod.pos[jb])
      let diff = c1 - c2
      let distSq = lengthSq(diff)
      if distSq >= dMinSq or distSq <= epsSq: continue
      let dist = sqrt(distSq)
      let n = diff * (T(1) / dist)
      let pen = dMin - dist
      let b0 = T(1) - s; let b1 = s; let b2 = T(1) - t; let b3 = t
      let wEff = b0 * b0 * rod.invMass[ia] + b1 * b1 * rod.invMass[ib] +
                 b2 * b2 * rod.invMass[ja] + b3 * b3 * rod.invMass[jb]
      if wEff <= T(0): continue
      let corr = n * (pen / wEff)
      if rod.invMass[ia] > T(0): rod.pos[ia] = rod.pos[ia] + corr * (b0 * rod.invMass[ia])
      if rod.invMass[ib] > T(0): rod.pos[ib] = rod.pos[ib] + corr * (b1 * rod.invMass[ib])
      if rod.invMass[ja] > T(0): rod.pos[ja] = rod.pos[ja] - corr * (b2 * rod.invMass[ja])
      if rod.invMass[jb] > T(0): rod.pos[jb] = rod.pos[jb] - corr * (b3 * rod.invMass[jb])
      if rod.friction > T(0):
        let dp1 = (rod.pos[ia] - rod.prevPos[ia]) * b0 + (rod.pos[ib] - rod.prevPos[ib]) * b1
        let dp2 = (rod.pos[ja] - rod.prevPos[ja]) * b2 + (rod.pos[jb] - rod.prevPos[jb]) * b3
        let dpRel = dp1 - dp2
        let dpT = dpRel - n * dot(dpRel, n)
        let dpTLen = length(dpT)
        if dpTLen > epsT:
          let fCorr = dpT * (min(T(1), rod.friction * pen / dpTLen) / wEff)
          if rod.invMass[ia] > T(0): rod.pos[ia] = rod.pos[ia] - fCorr * (b0 * rod.invMass[ia])
          if rod.invMass[ib] > T(0): rod.pos[ib] = rod.pos[ib] - fCorr * (b1 * rod.invMass[ib])
          if rod.invMass[ja] > T(0): rod.pos[ja] = rod.pos[ja] + fCorr * (b2 * rod.invMass[ja])
          if rod.invMass[jb] > T(0): rod.pos[jb] = rod.pos[jb] + fCorr * (b3 * rod.invMass[jb])

func predictRodNodes*[T: SomeFloat](
  rod: var CosseratRodCore[T]; h: T; gravity: RodVec3[T]
) =
  let damp = if rod.damping > T(0): exp(-rod.damping * h) else: T(1)
  for k in 0 ..< rod.nNodes:
    rod.prevPos[k] = rod.pos[k]
    rod.prevRot[k] = rod.rot[k]
    if rod.invMass[k] > T(0):
      rod.vel[k] = rod.vel[k] * damp + (gravity + rod.extForce[k] * rod.invMass[k]) * h
      rod.pos[k] = rod.pos[k] + rod.vel[k] * h
    if rod.invInertia[k].x > T(0) or rod.invInertia[k].y > T(0) or rod.invInertia[k].z > T(0):
      rod.angVel[k] = solveImplicitGyroPrecond(rod.angVel[k] * damp, rod.invInertia[k], rod.extTorque[k], h)
      rod.rot[k] = boxplus(rod.rot[k], rod.angVel[k] * h)

func updateRodVelocities*[T: SomeFloat](rod: var CosseratRodCore[T]; invH: T) =
  for k in 0 ..< rod.nNodes:
    if rod.invMass[k] > T(0):
      rod.vel[k] = (rod.pos[k] - rod.prevPos[k]) * invH
    else:
      rod.vel[k] = zeroRodVec3[T]()
    if rod.invInertia[k].x > T(0) or rod.invInertia[k].y > T(0) or rod.invInertia[k].z > T(0):
      rod.angVel[k] = boxminus(rod.rot[k], rod.prevRot[k]) * invH
    else:
      rod.angVel[k] = zeroRodVec3[T]()

func stepRodCoreSubstep*[T: SomeFloat](
  rod: var CosseratRodCore[T]; h: T; gravity: RodVec3[T]
) =
  let invH = T(1) / h
  let invH2 = invH * invH
  predictRodNodes(rod, h, gravity)
  for e in 0 ..< rod.nElems:
    rod.lambdaV[e] = zeroRodVec3[T]()
    rod.lambdaU[e] = zeroRodVec3[T]()
  for _ in 0 ..< rod.iterations:
    var e = 0
    while e < rod.nElems:
      solveRodElement(rod, e, invH2)
      e += 2
    e = 1
    while e < rod.nElems:
      solveRodElement(rod, e, invH2)
      e += 2
    solveRodPlanes(rod)
    solveRodSelfContacts(rod)
  updateRodVelocities(rod, invH)
