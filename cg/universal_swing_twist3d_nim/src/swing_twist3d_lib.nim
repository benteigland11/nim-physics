## Pure generic 3D quaternion swing-twist decomposition and exact analytical
## limit Jacobians for elliptical swing cones and axial twist limits.
##
## Convention:
## - Twist axis is local +X.
## - Swing quaternion lies in the YZ plane: q_sw = (0, s_y, s_z, s_w) with s_w >= 0.
## - Twist quaternion lies along +X: q_tw = (t_x, 0, 0, t_w).
## - Decomposition satisfies q = q_sw * q_tw (up to double-cover canonicalization).
## - Relative angular velocity wLocal is expressed in frame A:
##   dq/dt = 0.5 * (0, wLocal) * q.

import std/math

type
  StVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  StQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  SwingTwistDecomp*[T: SomeFloat] = object
    swing*, twist*: StQuat[T]
    nearSingularity*: bool

  SwingTwistJac*[T: SomeFloat] = object
    axisLocal*: StVec3[T]
    scale*: T
    violation*: T
    active*: bool
    nearSingularity*: bool

func stEps[T: SomeFloat](): T {.inline.} =
  when T is float32:
    T(1e-6)
  else:
    T(1e-12)

func stVec3*[T: SomeFloat](x, y, z: T): StVec3[T] {.inline.} =
  StVec3[T](x: x, y: y, z: z)

func stQuat*[T: SomeFloat](x, y, z, w: T): StQuat[T] {.inline.} =
  StQuat[T](x: x, y: y, z: z, w: w)

func stIdentityQuat*[T: SomeFloat](): StQuat[T] {.inline.} =
  StQuat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func stDot*[T: SomeFloat](a, b: StVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func stLen*[T: SomeFloat](v: StVec3[T]): T {.inline.} =
  sqrt(v.x * v.x + v.y * v.y + v.z * v.z)

func stConj*[T: SomeFloat](q: StQuat[T]): StQuat[T] {.inline.} =
  StQuat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)

func stMul*[T: SomeFloat](a, b: StQuat[T]): StQuat[T] {.inline.} =
  StQuat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z
  )

func stNormalize*[T: SomeFloat](q: StQuat[T]): StQuat[T] {.inline.} =
  let n2 = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if n2 <= stEps[T]() * stEps[T]():
    return stIdentityQuat[T]()
  let invN = T(1) / sqrt(n2)
  StQuat[T](x: q.x * invN, y: q.y * invN, z: q.z * invN, w: q.w * invN)

func stRotate*[T: SomeFloat](q: StQuat[T]; v: StVec3[T]): StVec3[T] {.inline.} =
  let tx = T(2) * (q.y * v.z - q.z * v.y)
  let ty = T(2) * (q.z * v.x - q.x * v.z)
  let tz = T(2) * (q.x * v.y - q.y * v.x)
  StVec3[T](
    x: v.x + q.w * tx + (q.y * tz - q.z * ty),
    y: v.y + q.w * ty + (q.z * tx - q.x * tz),
    z: v.z + q.w * tz + (q.x * ty - q.y * tx)
  )

func rotVec*[T: SomeFloat](q: StQuat[T]): StVec3[T] =
  ## Exact canonicalized quaternion logarithm: returns axis * angle in [-pi, pi].
  var u = stNormalize(q)
  if u.w < T(0):
    u = StQuat[T](x: -u.x, y: -u.y, z: -u.z, w: -u.w)
  let vLen = sqrt(u.x * u.x + u.y * u.y + u.z * u.z)
  if vLen <= stEps[T]():
    let scale = T(2) / max(u.w, stEps[T]())
    return StVec3[T](x: u.x * scale, y: u.y * scale, z: u.z * scale)
  let scale = T(2) * arctan2(vLen, u.w) / vLen
  StVec3[T](x: u.x * scale, y: u.y * scale, z: u.z * scale)

func swingTwistDecompose*[T: SomeFloat](q: StQuat[T]; singTol: T = T(0.05)): SwingTwistDecomp[T] =
  ## Decomposes unit quaternion q into swing * twist with twist about local +X.
  ## Canonicalizes double cover (q.w >= 0) and uses minimal-twist fallback at 180 deg.
  var u = stNormalize(q)
  if u.w < T(0):
    u = StQuat[T](x: -u.x, y: -u.y, z: -u.z, w: -u.w)
  let s = sqrt(u.w * u.w + u.x * u.x)
  if s <= stEps[T]():
    let yzLen = sqrt(u.y * u.y + u.z * u.z)
    let sw =
      if yzLen > stEps[T]():
        StQuat[T](x: T(0), y: u.y / yzLen, z: u.z / yzLen, w: T(0))
      else:
        StQuat[T](x: T(0), y: T(1), z: T(0), w: T(0))
    return SwingTwistDecomp[T](
      swing: sw,
      twist: stIdentityQuat[T](),
      nearSingularity: true
    )
  let invS = T(1) / s
  let tw = StQuat[T](x: u.x * invS, y: T(0), z: T(0), w: u.w * invS)
  var sw = stMul(u, stConj(tw))
  sw.x = T(0)
  sw = stNormalize(sw)
  if sw.w < T(0):
    sw = StQuat[T](x: T(0), y: -sw.y, z: -sw.z, w: -sw.w)
  SwingTwistDecomp[T](
    swing: sw,
    twist: tw,
    nearSingularity: sw.w < singTol
  )

func swingTwistAngles*[T: SomeFloat](sw, tw: StQuat[T]): tuple[swing, twist: T] =
  ## Returns swing angle in [0, pi] and signed twist angle in [-pi, pi].
  let swV = sqrt(sw.y * sw.y + sw.z * sw.z)
  let swingAng = T(2) * arctan2(swV, abs(sw.w))
  var t = tw
  if t.w < T(0):
    t = StQuat[T](x: -t.x, y: -t.y, z: -t.z, w: -t.w)
  let twistAng = T(2) * arctan2(t.x, t.w)
  (swingAng, twistAng)

func twistLimitJacobian*[T: SomeFloat](sw: StQuat[T]; singTol: T = T(0.05)): SwingTwistJac[T] =
  ## Exact analytical Jacobian of twist angle tau(q) with respect to frame-A
  ## relative angular velocity: d(tau)/dt = (scale * axisLocal) . wLocal.
  var s = sw
  if s.w < T(0):
    s = StQuat[T](x: T(0), y: -s.y, z: -s.z, w: -s.w)
  let nearSing = s.w < singTol
  let swW = max(s.w, singTol)
  let jx = T(1)
  let jy = s.z / swW
  let jz = -s.y / swW
  let scale = sqrt(jx * jx + jy * jy + jz * jz)
  let invScale = T(1) / scale
  SwingTwistJac[T](
    axisLocal: StVec3[T](x: jx * invScale, y: jy * invScale, z: jz * invScale),
    scale: scale,
    violation: T(0),
    active: not nearSing,
    nearSingularity: nearSing
  )

func swingEllipseLimit*[T: SomeFloat](
  sw: StQuat[T];
  swingLimitY, swingLimitZ: T;
  singTol: T = T(0.05)
): SwingTwistJac[T] =
  ## Exact quaternion swing-ellipse constraint C_sw = (s_y/a_y)^2 + (s_z/a_z)^2 - 1 <= 0
  ## and its analytical Jacobian d(C_sw)/dt = (scale * axisLocal) . wLocal.
  var s = sw
  if s.w < T(0):
    s = StQuat[T](x: T(0), y: -s.y, z: -s.z, w: -s.w)
  let nearSing = s.w < singTol
  let swW = max(s.w, singTol)
  let ay = max(sin(swingLimitY * T(0.5)), T(1e-6))
  let az = max(sin(swingLimitZ * T(0.5)), T(1e-6))
  let invAy2 = T(1) / (ay * ay)
  let invAz2 = T(1) / (az * az)
  let cSw = s.y * s.y * invAy2 + s.z * s.z * invAz2 - T(1)
  let ky = T(2) * s.y * invAy2
  let kz = T(2) * s.z * invAz2
  let invSwW = T(1) / swW
  let dsyX = -s.z
  let dsyY = T(0.5) * (swW - s.z * s.z * invSwW)
  let dsyZ = T(0.5) * (s.y * s.z * invSwW)
  let dszX = s.y
  let dszY = T(0.5) * (s.y * s.z * invSwW)
  let dszZ = T(0.5) * (swW - s.y * s.y * invSwW)
  let jx = ky * dsyX + kz * dszX
  let jy = ky * dsyY + kz * dszY
  let jz = ky * dsyZ + kz * dszZ
  let scale = sqrt(jx * jx + jy * jy + jz * jz)
  let eps = stEps[T]()
  let axis =
    if scale > eps:
      let invScale = T(1) / scale
      StVec3[T](x: jx * invScale, y: jy * invScale, z: jz * invScale)
    else:
      StVec3[T](x: T(0), y: T(1), z: T(0))
  SwingTwistJac[T](
    axisLocal: axis,
    scale: scale,
    violation: cSw,
    active: (cSw > T(0)) and (scale > eps),
    nearSingularity: nearSing
  )
