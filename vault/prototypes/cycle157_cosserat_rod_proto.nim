## Cycle 157 (Slot 1) Prototype: 3D Lie-Theoretic XPBD Cosserat Rods
## Tests:
##  1. Exact SO(3) Lie-group Jacobians (C_v, C_u, R_mid) vs central finite differences
##  2. 3x3 SPD Block XPBD vs Scalar Component-Wise XPBD (stiff E=1e9 cantilever & I1/I2=100 ribbon)
##  3. Timoshenko cantilever slenderness sweep L/r in {10, 50, 200, 1000} (zero shear locking)
##  4. Saint-Venant torsion bar through theta = pi, 2pi, 4pi
##  5. Exact gravity catenary equilibrium
##  6. Michell twisted ring instability (1-turn planar vs 2-turn 3D figure-8 with self-contact)
##  7. Two-way rigid-rod coupling: zero-g momentum conservation, torsional pendulum, sphere-on-cable impact
##  8. Zero steady-state heap allocations & deterministic FNV-1a hash (f64 & f32)

import std/[math, strformat, times]

type
  Vec3[T: SomeFloat] = object
    x*, y*, z*: T

  Mat3[T: SomeFloat] = object
    ## Column-major 3x3 matrix: c0, c1, c2 are columns
    c0*, c1*, c2*: Vec3[T]

  Quat[T: SomeFloat] = object
    x*, y*, z*, w*: T

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func zeroV3[T: SomeFloat](): Vec3[T] {.inline.} = Vec3[T](x: T(0), y: T(0), z: T(0))
func `+`[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `-`[T: SomeFloat](a: Vec3[T]): Vec3[T] {.inline.} = v3(-a.x, -a.y, -a.z)
func `*`[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func `*`[T: SomeFloat](s: T; a: Vec3[T]): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: Vec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lenSq[T: SomeFloat](a: Vec3[T]): T {.inline.} = dot(a, a)
func len[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(lenSq(a))
func compMul[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x * b.x, a.y * b.y, a.z * b.z)

func identityM3[T: SomeFloat](): Mat3[T] {.inline.} =
  Mat3[T](c0: v3(T(1), T(0), T(0)), c1: v3(T(0), T(1), T(0)), c2: v3(T(0), T(0), T(1)))

func skew[T: SomeFloat](v: Vec3[T]): Mat3[T] {.inline.} =
  ## [v]_x such that [v]_x * u = v x u
  Mat3[T](
    c0: v3(T(0), v.z, -v.y),
    c1: v3(-v.z, T(0), v.x),
    c2: v3(v.y, -v.x, T(0)),
  )

func transpose[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](
    c0: v3(m.c0.x, m.c1.x, m.c2.x),
    c1: v3(m.c0.y, m.c1.y, m.c2.y),
    c2: v3(m.c0.z, m.c1.z, m.c2.z),
  )

func `*`[T: SomeFloat](m: Mat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  m.c0 * v.x + m.c1 * v.y + m.c2 * v.z

func `*`[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](c0: a * b.c0, c1: a * b.c1, c2: a * b.c2)

func `+`[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](c0: a.c0 + b.c0, c1: a.c1 + b.c1, c2: a.c2 + b.c2)

func `-`[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](c0: a.c0 - b.c0, c1: a.c1 - b.c1, c2: a.c2 - b.c2)

func `*`[T: SomeFloat](m: Mat3[T]; s: T): Mat3[T] {.inline.} =
  Mat3[T](c0: m.c0 * s, c1: m.c1 * s, c2: m.c2 * s)

func matMulDiagMatT[T: SomeFloat](j: Mat3[T]; d: Vec3[T]): Mat3[T] {.inline.} =
  ## Computes J * diag(d) * J^T (symmetric 3x3)
  let jc0 = j.c0 * d.x
  let jc1 = j.c1 * d.y
  let jc2 = j.c2 * d.z
  let r00 = jc0.x * j.c0.x + jc1.x * j.c1.x + jc2.x * j.c2.x
  let r10 = jc0.y * j.c0.x + jc1.y * j.c1.x + jc2.y * j.c2.x
  let r20 = jc0.z * j.c0.x + jc1.z * j.c1.x + jc2.z * j.c2.x
  let r11 = jc0.y * j.c0.y + jc1.y * j.c1.y + jc2.y * j.c2.y
  let r21 = jc0.z * j.c0.y + jc1.z * j.c1.y + jc2.z * j.c2.y
  let r22 = jc0.z * j.c0.z + jc1.z * j.c1.z + jc2.z * j.c2.z
  Mat3[T](
    c0: v3(r00, r10, r20),
    c1: v3(r10, r11, r21),
    c2: v3(r20, r21, r22),
  )

func solveSpd3[T: SomeFloat](a: Mat3[T]; b: Vec3[T]): Vec3[T] {.inline.} =
  ## Exact 3x3 Cholesky (LL^T) solve for symmetric positive definite A * x = b
  let a00 = a.c0.x
  let a10 = a.c0.y
  let a20 = a.c0.z
  let a11 = a.c1.y
  let a21 = a.c1.z
  let a22 = a.c2.z
  let eps = when T is float32: T(1e-12) else: T(1e-24)
  if a00 <= eps:
    return zeroV3[T]()
  let l00 = sqrt(a00)
  let invL00 = T(1) / l00
  let l10 = a10 * invL00
  let l20 = a20 * invL00
  let d11 = a11 - l10 * l10
  if d11 <= eps:
    return zeroV3[T]()
  let l11 = sqrt(d11)
  let invL11 = T(1) / l11
  let l21 = (a21 - l20 * l10) * invL11
  let d22 = a22 - l20 * l20 - l21 * l21
  if d22 <= eps:
    return zeroV3[T]()
  let l22 = sqrt(d22)
  let y0 = b.x * invL00
  let y1 = (b.y - l10 * y0) * invL11
  let y2 = (b.z - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) * invL11
  let x0 = (y0 - l10 * x1 - l20 * x2) * invL00
  v3(x0, x1, x2)

# --- SO(3) Quaternion & Lie Group Operations ---
func qIdentity[T: SomeFloat](): Quat[T] {.inline.} = Quat[T](x: T(0), y: T(0), z: T(0), w: T(1))
func qConj[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} = Quat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)
func qMul[T: SomeFloat](a, b: Quat[T]): Quat[T] {.inline.} =
  Quat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  )
func qNorm[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  let l2 = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if l2 <= T(0): return qIdentity[T]()
  let invL = T(1) / sqrt(l2)
  Quat[T](x: q.x * invL, y: q.y * invL, z: q.z * invL, w: q.w * invL)

func qToMat3[T: SomeFloat](q: Quat[T]): Mat3[T] {.inline.} =
  let xx = q.x * q.x; let yy = q.y * q.y; let zz = q.z * q.z
  let xy = q.x * q.y; let xz = q.x * q.z; let yz = q.y * q.z
  let wx = q.w * q.x; let wy = q.w * q.y; let wz = q.w * q.z
  Mat3[T](
    c0: v3(T(1) - T(2) * (yy + zz), T(2) * (xy + wz), T(2) * (xz - wy)),
    c1: v3(T(2) * (xy - wz), T(1) - T(2) * (xx + zz), T(2) * (yz + wx)),
    c2: v3(T(2) * (xz + wy), T(2) * (yz - wx), T(1) - T(2) * (xx + yy)),
  )

func qRotate[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let u = v3(q.x, q.y, q.z)
  let t = cross(u, v) * T(2)
  v + t * q.w + cross(u, t)

func qRotateInv[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  qRotate(qConj(q), v)

func expMapQuat[T: SomeFloat](phi: Vec3[T]): Quat[T] {.inline.} =
  let th2 = lenSq(phi)
  let thresh = when T is float32: T(1e-4) else: T(1e-8)
  if th2 < thresh:
    let s = T(0.5) - th2 * (T(1.0 / 48.0) - th2 * T(1.0 / 3840.0))
    let c = T(1) - th2 * (T(0.125) - th2 * T(1.0 / 384.0))
    return qNorm(Quat[T](x: phi.x * s, y: phi.y * s, z: phi.z * s, w: c))
  let th = sqrt(th2)
  let halfTh = T(0.5) * th
  let s = sin(halfTh) / th
  let c = cos(halfTh)
  Quat[T](x: phi.x * s, y: phi.y * s, z: phi.z * s, w: c)

func logMapQuat[T: SomeFloat](qIn: Quat[T]): Vec3[T] {.inline.} =
  var q = qIn
  if q.w < T(0): q = Quat[T](x: -q.x, y: -q.y, z: -q.z, w: -q.w)
  let v = v3(q.x, q.y, q.z)
  let vLenSq = lenSq(v)
  let thresh = when T is float32: T(1e-8) else: T(1e-16)
  if vLenSq < thresh:
    let invW = if q.w > T(1e-12): T(1) / q.w else: T(1)
    let fac = T(2) * invW * (T(1) - vLenSq * invW * invW * T(1.0 / 3.0))
    return v * fac
  let vLen = sqrt(vLenSq)
  let ang = T(2) * arctan2(vLen, q.w)
  v * (ang / vLen)

func boxplus[T: SomeFloat](q: Quat[T]; phi: Vec3[T]): Quat[T] {.inline.} =
  qNorm(qMul(q, expMapQuat(phi)))

func boxminus[T: SomeFloat](q2, q1: Quat[T]): Vec3[T] {.inline.} =
  logMapQuat(qMul(qConj(q1), q2))

func rightJacobian[T: SomeFloat](theta: Vec3[T]): Mat3[T] {.inline.} =
  let th2 = lenSq(theta)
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
  identityM3[T]() - k * c1 + k2 * c2

func rightJacobianInv[T: SomeFloat](theta: Vec3[T]): Mat3[T] {.inline.} =
  let th2 = lenSq(theta)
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
  identityM3[T]() + k * T(0.5) + k2 * d2

# --- Test 1: Exact Lie-Group Jacobian Verification ---
proc testJacobians[T: SomeFloat](label: string) =
  let eps = when T is float32: T(1e-3) else: T(1e-6)
  let angles = [T(1e-7), T(0.7), T(2.5), T(3.13)]
  let pa = v3(T(0.3), T(-0.5), T(1.1))
  let pb = v3(T(0.45), T(-0.1), T(1.85))
  let ell = T(0.75)
  let qa = qNorm(Quat[T](x: T(0.2), y: T(-0.3), z: T(0.1), w: T(0.92)))
  let axis = v3(T(0.36), T(-0.48), T(0.8))
  let uStar = v3(T(0.1), T(-0.2), T(0.05))
  var maxErrCv = T(0); var maxErrCu = T(0)
  var maxRotInvExact = T(0); var maxRotInvNaive = T(0)
  for ang in angles:
    let qb = boxplus(qa, axis * ang)
    proc evalCv(pa0, pb0: Vec3[T]; qa0, qb0: Quat[T]): Vec3[T] =
      let th = boxminus(qb0, qa0)
      let qm = boxplus(qa0, th * T(0.5))
      qRotateInv(qm, pb0 - pa0) * (T(1) / ell) - v3(T(0), T(0), T(1))
    proc evalCu(qa0, qb0: Quat[T]): Vec3[T] =
      boxminus(qb0, qa0) * (T(1) / ell) - uStar
    let th = boxminus(qb, qa)
    let qm = boxplus(qa, th * T(0.5))
    let rMid = qToMat3(qm); let rMidT = transpose(rMid)
    let vLocal = (rMidT * (pb - pa)) * (T(1) / ell)
    let jrInv = rightJacobianInv(th)
    let jlInv = transpose(jrInv)
    let mb = rightJacobian(th * T(0.5)) * jrInv * T(0.5)
    let ma = transpose(mb)
    let dCv_dpa = rMidT * (T(-1) / ell)
    let dCv_dpb = rMidT * (T(1) / ell)
    let dCv_dphia = skew(vLocal) * ma
    let dCv_dphib = skew(vLocal) * mb
    let dCu_dphia = jlInv * (T(-1) / ell)
    let dCu_dphib = jrInv * (T(1) / ell)
    let raT = transpose(qToMat3(qa)); let rbT = transpose(qToMat3(qb))
    let invExact = (ma * raT + mb * rbT) - rMidT
    let invNaive = (raT * T(0.5) + rbT * T(0.5)) - rMidT
    for mcol in [invExact.c0, invExact.c1, invExact.c2]: maxRotInvExact = max(maxRotInvExact, len(mcol))
    for mcol in [invNaive.c0, invNaive.c1, invNaive.c2]: maxRotInvNaive = max(maxRotInvNaive, len(mcol))
    let basis = [v3(T(1), T(0), T(0)), v3(T(0), T(1), T(0)), v3(T(0), T(0), T(1))]
    for j in 0 ..< 3:
      let e = basis[j] * eps
      let fd_pa = (evalCv(pa + e, pb, qa, qb) - evalCv(pa - e, pb, qa, qb)) * (T(0.5) / eps)
      let fd_pb = (evalCv(pa, pb + e, qa, qb) - evalCv(pa, pb - e, qa, qb)) * (T(0.5) / eps)
      let fd_va = (evalCv(pa, pb, boxplus(qa, e), qb) - evalCv(pa, pb, boxplus(qa, -e), qb)) * (T(0.5) / eps)
      let fd_vb = (evalCv(pa, pb, qa, boxplus(qb, e)) - evalCv(pa, pb, qa, boxplus(qb, -e))) * (T(0.5) / eps)
      let fd_ua = (evalCu(boxplus(qa, e), qb) - evalCu(boxplus(qa, -e), qb)) * (T(0.5) / eps)
      let fd_ub = (evalCu(qa, boxplus(qb, e)) - evalCu(qa, boxplus(qb, -e))) * (T(0.5) / eps)
      maxErrCv = max(maxErrCv, len(fd_pa - dCv_dpa * basis[j]))
      maxErrCv = max(maxErrCv, len(fd_pb - dCv_dpb * basis[j]))
      maxErrCv = max(maxErrCv, len(fd_va - dCv_dphia * basis[j]))
      maxErrCv = max(maxErrCv, len(fd_vb - dCv_dphib * basis[j]))
      maxErrCu = max(maxErrCu, len(fd_ua - dCu_dphia * basis[j]))
      maxErrCu = max(maxErrCu, len(fd_ub - dCu_dphib * basis[j]))
  echo fmt"[T1 Jacobians {label}] maxErrCv={maxErrCv:.3e}  maxErrCu={maxErrCu:.3e}  rotInvExact={maxRotInvExact:.3e}  rotInvNaiveHalfI={maxRotInvNaive:.3e}"

# --- Cosserat Rod Solver ---
type
  RodSolveMode = enum
    rsmBlock3x3
    rsmScalarGS

  Rod[T: SomeFloat] = object
    nNodes*, nElems*: int
    closed*: bool
    radius*: T
    pos*, prevPos*, vel*: seq[Vec3[T]]
    rot*, prevRot*: seq[Quat[T]]
    angVel*: seq[Vec3[T]]
    invMass*: seq[T]
    invInertia*: seq[Vec3[T]]
    extForce*, extTorque*: seq[Vec3[T]]
    restLen*: seq[T]
    restCurv*: seq[Vec3[T]]
    kv*, ku*: seq[Vec3[T]]
    lambdaV*, lambdaU*: seq[Vec3[T]]
    damping*: T

proc initStraightRod[T: SomeFloat](
  nElems: int; length, radius, density, youngsE, poissonNu: T;
  kappa: T = T(-1); i1Scale: T = T(1); i2Scale: T = T(1); jScale: T = T(1);
  dir: Vec3[T] = default(Vec3[T]);
  origin: Vec3[T] = default(Vec3[T]);
  initRot: Quat[T] = default(Quat[T]);
): Rod[T] =
  let dirEff = if lenSq(dir) > T(0): dir else: v3(T(0), T(0), T(1))
  let rotEff = if initRot.w != T(0) or initRot.x != T(0) or initRot.y != T(0) or initRot.z != T(0): initRot else: qIdentity[T]()
  let nNodes = nElems + 1
  let ell = length / T(nElems)
  let G = youngsE / (T(2) * (T(1) + poissonNu))
  let kShear = if kappa > T(0): kappa else: T(6) * (T(1) + poissonNu) / (T(7) + T(6) * poissonNu)
  let area = T(PI) * radius * radius
  let iCirc = T(0.25) * T(PI) * radius * radius * radius * radius
  let i1 = iCirc * i1Scale; let i2 = iCirc * i2Scale; let jTor = (i1 + i2) * jScale
  result.nNodes = nNodes; result.nElems = nElems; result.closed = false; result.radius = radius
  result.pos = newSeq[Vec3[T]](nNodes); result.prevPos = newSeq[Vec3[T]](nNodes); result.vel = newSeq[Vec3[T]](nNodes)
  result.rot = newSeq[Quat[T]](nNodes); result.prevRot = newSeq[Quat[T]](nNodes); result.angVel = newSeq[Vec3[T]](nNodes)
  result.invMass = newSeq[T](nNodes); result.invInertia = newSeq[Vec3[T]](nNodes)
  result.extForce = newSeq[Vec3[T]](nNodes); result.extTorque = newSeq[Vec3[T]](nNodes)
  result.restLen = newSeq[T](nElems); result.restCurv = newSeq[Vec3[T]](nElems)
  result.kv = newSeq[Vec3[T]](nElems); result.ku = newSeq[Vec3[T]](nElems)
  result.lambdaV = newSeq[Vec3[T]](nElems); result.lambdaU = newSeq[Vec3[T]](nElems)
  for k in 0 ..< nNodes:
    result.pos[k] = origin + dirEff * (T(k) * ell)
    result.prevPos[k] = result.pos[k]
    result.rot[k] = rotEff; result.prevRot[k] = rotEff
    let segW = if k == 0 or k == nNodes - 1: T(0.5) * ell else: ell
    let mk = density * area * segW
    result.invMass[k] = T(1) / mk
    let jSteiner = T(1.0 / 12.0) * mk * ell * ell
    result.invInertia[k] = v3(T(1) / (density * i1 * segW + jSteiner), T(1) / (density * i2 * segW + jSteiner), T(1) / (density * jTor * segW))
  for e in 0 ..< nElems:
    result.restLen[e] = ell; result.restCurv[e] = zeroV3[T]()
    result.kv[e] = v3(kShear * G * area, kShear * G * area, youngsE * area)
    result.ku[e] = v3(youngsE * i1, youngsE * i2, G * jTor)

proc solveElement[T: SomeFloat](rod: var Rod[T]; e: int; invH2: T; mode: RodSolveMode; exactMidJac: bool = true) {.inline.} =
  let a = e
  let b = if rod.closed: (e + 1) mod rod.nNodes else: e + 1
  let ell = rod.restLen[e]; let invEll = T(1) / ell; let invEll2 = invEll * invEll
  let wPa = rod.invMass[a]; let wPb = rod.invMass[b]
  let wQa = rod.invInertia[a]; let wQb = rod.invInertia[b]
  block:
    let th = boxminus(rod.rot[b], rod.rot[a])
    let qm = boxplus(rod.rot[a], th * T(0.5))
    let rMid = qToMat3(qm); let rMidT = transpose(rMid)
    let vLocal = (rMidT * (rod.pos[b] - rod.pos[a])) * invEll
    let cv = vLocal - v3(T(0), T(0), T(1))
    var ma, mb: Mat3[T]
    if exactMidJac:
      let jrInv = rightJacobianInv(th)
      mb = rightJacobian(th * T(0.5)) * jrInv * T(0.5)
      ma = transpose(mb)
    else:
      ma = identityM3[T]() * T(0.5); mb = identityM3[T]() * T(0.5)
    let jva = skew(vLocal) * ma; let jvb = skew(vLocal) * mb
    let kv = rod.kv[e]
    let alphaV = v3(invH2 / (ell * kv.x), invH2 / (ell * kv.y), invH2 / (ell * kv.z))
    var dLam: Vec3[T]
    if mode == rsmBlock3x3:
      let tDiag = (wPa + wPb) * invEll2
      var sMat = matMulDiagMatT(jva, wQa) + matMulDiagMatT(jvb, wQb)
      sMat.c0.x += tDiag + alphaV.x; sMat.c1.y += tDiag + alphaV.y; sMat.c2.z += tDiag + alphaV.z
      dLam = solveSpd3(sMat, -(cv + compMul(alphaV, rod.lambdaV[e])))
    else:
      let tDiag = (wPa + wPb) * invEll2
      let jvaT = transpose(jva); let jvbT = transpose(jvb)
      let d0 = tDiag + dot(compMul(jvaT.c0, jvaT.c0), wQa) + dot(compMul(jvbT.c0, jvbT.c0), wQb) + alphaV.x
      let d1 = tDiag + dot(compMul(jvaT.c1, jvaT.c1), wQa) + dot(compMul(jvbT.c1, jvbT.c1), wQb) + alphaV.y
      let d2 = tDiag + dot(compMul(jvaT.c2, jvaT.c2), wQa) + dot(compMul(jvbT.c2, jvbT.c2), wQb) + alphaV.z
      dLam = v3(-(cv.x + alphaV.x * rod.lambdaV[e].x) / d0, -(cv.y + alphaV.y * rod.lambdaV[e].y) / d1, -(cv.z + alphaV.z * rod.lambdaV[e].z) / d2)
    rod.lambdaV[e] = rod.lambdaV[e] + dLam
    let dWorld = rMid * (dLam * invEll)
    if wPa > T(0): rod.pos[a] = rod.pos[a] - dWorld * wPa
    if wPb > T(0): rod.pos[b] = rod.pos[b] + dWorld * wPb
    if wQa.x > T(0) or wQa.y > T(0) or wQa.z > T(0): rod.rot[a] = boxplus(rod.rot[a], compMul(wQa, transpose(jva) * dLam))
    if wQb.x > T(0) or wQb.y > T(0) or wQb.z > T(0): rod.rot[b] = boxplus(rod.rot[b], compMul(wQb, transpose(jvb) * dLam))
  block:
    let th = boxminus(rod.rot[b], rod.rot[a])
    let cu = th * invEll - rod.restCurv[e]
    let jrInv = rightJacobianInv(th)
    let jua = transpose(jrInv) * (-invEll)
    let jub = jrInv * invEll
    let ku = rod.ku[e]
    let alphaU = v3(invH2 / (ell * ku.x), invH2 / (ell * ku.y), invH2 / (ell * ku.z))
    var dLam: Vec3[T]
    if mode == rsmBlock3x3:
      var sMat = matMulDiagMatT(jua, wQa) + matMulDiagMatT(jub, wQb)
      sMat.c0.x += alphaU.x; sMat.c1.y += alphaU.y; sMat.c2.z += alphaU.z
      dLam = solveSpd3(sMat, -(cu + compMul(alphaU, rod.lambdaU[e])))
    else:
      let juaT = transpose(jua); let jubT = transpose(jub)
      let d0 = dot(compMul(juaT.c0, juaT.c0), wQa) + dot(compMul(jubT.c0, jubT.c0), wQb) + alphaU.x
      let d1 = dot(compMul(juaT.c1, juaT.c1), wQa) + dot(compMul(jubT.c1, jubT.c1), wQb) + alphaU.y
      let d2 = dot(compMul(juaT.c2, juaT.c2), wQa) + dot(compMul(jubT.c2, jubT.c2), wQb) + alphaU.z
      dLam = v3(-(cu.x + alphaU.x * rod.lambdaU[e].x) / d0, -(cu.y + alphaU.y * rod.lambdaU[e].y) / d1, -(cu.z + alphaU.z * rod.lambdaU[e].z) / d2)
    rod.lambdaU[e] = rod.lambdaU[e] + dLam
    if wQa.x > T(0) or wQa.y > T(0) or wQa.z > T(0): rod.rot[a] = boxplus(rod.rot[a], compMul(wQa, transpose(jua) * dLam))
    if wQb.x > T(0) or wQb.y > T(0) or wQb.z > T(0): rod.rot[b] = boxplus(rod.rot[b], compMul(wQb, transpose(jub) * dLam))

proc closestSegmentSegment[T: SomeFloat](p1, q1, p2, q2: Vec3[T]; sOut, tOut: var T; c1Out, c2Out: var Vec3[T]) {.inline.} =
  let d1 = q1 - p1; let d2 = q2 - p2; let r = p1 - p2
  let a = dot(d1, d1); let e = dot(d2, d2); let f = dot(d2, r)
  let eps = when T is float32: T(1e-10) else: T(1e-20)
  var s, t: T
  if a <= eps and e <= eps: s = T(0); t = T(0)
  elif a <= eps: s = T(0); t = clamp(f / e, T(0), T(1))
  else:
    let c = dot(d1, r)
    if e <= eps: t = T(0); s = clamp(-c / a, T(0), T(1))
    else:
      let b = dot(d1, d2); let denom = a * e - b * b
      s = if denom > eps: clamp((b * f - c * e) / denom, T(0), T(1)) else: T(0)
      t = (b * s + f) / e
      if t < T(0): t = T(0); s = clamp(-c / a, T(0), T(1))
      elif t > T(1): t = T(1); s = clamp((b - c) / a, T(0), T(1))
  sOut = s; tOut = t; c1Out = p1 + d1 * s; c2Out = p2 + d2 * t

proc solveSelfContact[T: SomeFloat](rod: var Rod[T]; mu: T) =
  let dMin = T(2) * rod.radius; let dMinSq = dMin * dMin; let nE = rod.nElems
  for i in 0 ..< nE:
    let ia = i; let ib = if rod.closed: (i + 1) mod rod.nNodes else: i + 1
    for j in (i + 2) ..< nE:
      if rod.closed and i == 0 and j == nE - 1: continue
      let ja = j; let jb = if rod.closed: (j + 1) mod rod.nNodes else: j + 1
      var s, t: T; var c1, c2: Vec3[T]
      closestSegmentSegment(rod.pos[ia], rod.pos[ib], rod.pos[ja], rod.pos[jb], s, t, c1, c2)
      let diff = c1 - c2; let distSq = lenSq(diff)
      if distSq >= dMinSq or distSq <= T(1e-24): continue
      let dist = sqrt(distSq); let n = diff * (T(1) / dist); let pen = dMin - dist
      let b0 = T(1) - s; let b1 = s; let b2 = T(1) - t; let b3 = t
      let wEff = b0*b0*rod.invMass[ia] + b1*b1*rod.invMass[ib] + b2*b2*rod.invMass[ja] + b3*b3*rod.invMass[jb]
      if wEff <= T(0): continue
      let corr = n * (pen / wEff)
      rod.pos[ia] = rod.pos[ia] + corr * (b0 * rod.invMass[ia])
      rod.pos[ib] = rod.pos[ib] + corr * (b1 * rod.invMass[ib])
      rod.pos[ja] = rod.pos[ja] - corr * (b2 * rod.invMass[ja])
      rod.pos[jb] = rod.pos[jb] - corr * (b3 * rod.invMass[jb])
      if mu > T(0):
        let dp1 = (rod.pos[ia] - rod.prevPos[ia]) * b0 + (rod.pos[ib] - rod.prevPos[ib]) * b1
        let dp2 = (rod.pos[ja] - rod.prevPos[ja]) * b2 + (rod.pos[jb] - rod.prevPos[jb]) * b3
        let dpRel = dp1 - dp2; let dpT = dpRel - n * dot(dpRel, n); let dpTLen = len(dpT)
        if dpTLen > T(1e-12):
          let fCorr = dpT * (min(T(1), mu * pen / dpTLen) / wEff)
          rod.pos[ia] = rod.pos[ia] - fCorr * (b0 * rod.invMass[ia])
          rod.pos[ib] = rod.pos[ib] - fCorr * (b1 * rod.invMass[ib])
          rod.pos[ja] = rod.pos[ja] + fCorr * (b2 * rod.invMass[ja])
          rod.pos[jb] = rod.pos[jb] + fCorr * (b3 * rod.invMass[jb])

func solveMat3[T: SomeFloat](m: Mat3[T]; b: Vec3[T]): Vec3[T] {.inline.} =
  ## General 3x3 Cramer/LU solve for non-symmetric matrix (used for 1-step implicit gyroscopic update)
  let c0 = m.c0; let c1 = m.c1; let c2 = m.c2
  let det = dot(c0, cross(c1, c2))
  let eps = when T is float32: T(1e-12) else: T(1e-24)
  if abs(det) <= eps: return zeroV3[T]()
  let invDet = T(1) / det
  v3(dot(b, cross(c1, c2)) * invDet, dot(c0, cross(b, c2)) * invDet, dot(c0, cross(c1, b)) * invDet)

func stepGyroImplicit[T: SomeFloat](w0, jDiag, invJ, extTorque: Vec3[T]; h: T): Vec3[T] {.inline.} =
  ## Dimensionless J^{-1}-preconditioned Catto (GDC 2015) 1-step implicit Euler gyroscopic update:
  ## det(A_tilde) ~ 1.0 for any rod radius in float32 & float64!
  let jw0 = compMul(jDiag, w0)
  let rhs = -compMul(invJ, cross(w0, jw0) - extTorque) * h
  let sw = skew(w0)
  let sjw = skew(jw0)
  let c0 = v3(T(1), T(0), T(0)) + compMul(invJ, sw.c0 * jDiag.x - sjw.c0) * h
  let c1 = v3(T(0), T(1), T(0)) + compMul(invJ, sw.c1 * jDiag.y - sjw.c1) * h
  let c2 = v3(T(0), T(0), T(1)) + compMul(invJ, sw.c2 * jDiag.z - sjw.c2) * h
  w0 + solveMat3(Mat3[T](c0: c0, c1: c1, c2: c2), rhs)

proc stepRodSubstep[T: SomeFloat](
  rod: var Rod[T]; h: T; gravity: Vec3[T]; iters: int;
  mode: RodSolveMode = rsmBlock3x3; exactMidJac: bool = true;
  enableSelfContact: bool = false; selfMu: T = T(0.2);
) =
  let invH = T(1) / h; let invH2 = invH * invH
  for k in 0 ..< rod.nNodes:
    rod.prevPos[k] = rod.pos[k]; rod.prevRot[k] = rod.rot[k]
    if rod.invMass[k] > T(0):
      rod.vel[k] = rod.vel[k] + (gravity + rod.extForce[k] * rod.invMass[k]) * h
      rod.pos[k] = rod.pos[k] + rod.vel[k] * h
    if rod.invInertia[k].x > T(0) or rod.invInertia[k].y > T(0) or rod.invInertia[k].z > T(0):
      let jDiag = v3(if rod.invInertia[k].x > T(0): T(1)/rod.invInertia[k].x else: T(0), if rod.invInertia[k].y > T(0): T(1)/rod.invInertia[k].y else: T(0), if rod.invInertia[k].z > T(0): T(1)/rod.invInertia[k].z else: T(0))
      rod.angVel[k] = stepGyroImplicit(rod.angVel[k], jDiag, rod.invInertia[k], rod.extTorque[k], h)
      rod.rot[k] = boxplus(rod.rot[k], rod.angVel[k] * h)
  for e in 0 ..< rod.nElems: rod.lambdaV[e] = zeroV3[T](); rod.lambdaU[e] = zeroV3[T]()
  for it in 0 ..< iters:
    var e = 0
    while e < rod.nElems: solveElement(rod, e, invH2, mode, exactMidJac); e += 2
    e = 1
    while e < rod.nElems: solveElement(rod, e, invH2, mode, exactMidJac); e += 2
    if enableSelfContact: solveSelfContact(rod, selfMu)
  let dampFac = if rod.damping > T(0): exp(-rod.damping * h) else: T(1)
  for k in 0 ..< rod.nNodes:
    rod.vel[k] = if rod.invMass[k] > T(0): (rod.pos[k] - rod.prevPos[k]) * (invH * dampFac) else: zeroV3[T]()
    rod.angVel[k] = if rod.invInertia[k].x > T(0) or rod.invInertia[k].y > T(0) or rod.invInertia[k].z > T(0): boxminus(rod.rot[k], rod.prevRot[k]) * (invH * dampFac) else: zeroV3[T]()

proc testBlockVsScalar[T: SomeFloat](label: string) =
  let L = T(1.0); let r = T(0.02); let E = T(1e9); let nu = T(0.3)
  let G = E / (T(2) * (T(1) + nu))
  let kappa = T(6) * (T(1) + nu) / (T(7) + T(6) * nu)
  let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
  let F = T(-50.0)
  let exactDefl = (F * L * L * L) / (T(3) * E * I) + (F * L) / (kappa * G * A)
  for mode in [rsmBlock3x3, rsmScalarGS]:
    var rod = initStraightRod[T](10, L, r, T(7800), E, nu)
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
    rod.extForce[10] = v3(T(0), F, T(0)); rod.damping = T(40.0)
    let dt = T(1.0 / 240.0)
    for step in 0 ..< 600:
      for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 8, mode)
    let yTip = rod.pos[10].y; let relErr = abs(yTip - exactDefl) / abs(exactDefl)
    echo fmt"[T2a Stiff Cantilever E=1e9 {label} {mode}] yTip={yTip:.6e} exact={exactDefl:.6e} relErr={relErr*100:.3f}%"
  let Frib = T(-2.0); let Erib = T(1e7); let q45 = expMapQuat(v3(T(0), T(0), T(PI / 4.0)))
  let Grib = Erib / (T(2) * (T(1) + nu))
  let I1 = I * T(10.0); let I2 = I * T(0.1)
  let exactRibY = T(0.5) * (Frib * L * L * L / (T(3) * Erib * I1) + Frib * L * L * L / (T(3) * Erib * I2)) + Frib * L / (kappa * Grib * A)
  for mode in [rsmBlock3x3, rsmScalarGS]:
    var rod = initStraightRod[T](10, L, r, T(1200), Erib, nu, i1Scale = T(10.0), i2Scale = T(0.1), initRot = q45)
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
    rod.extForce[10] = v3(T(0), Frib, T(0)); rod.damping = T(15.0)
    let dt = T(1.0 / 120.0)
    for step in 0 ..< 480:
      for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 8, mode)
    let yTip = rod.pos[10].y; let relErr = abs(yTip - exactRibY) / abs(exactRibY)
    echo fmt"[T2b Aniso Ribbon I1/I2=100 {label} {mode}] yTip={yTip:.6e} exact={exactRibY:.6e} relErr={relErr*100:.3f}%"

proc testTimoshenkoSweep[T: SomeFloat](label: string) =
  let L = T(1.0); let E = T(1e7); let nu = T(0.3); let G = E / (T(2) * (T(1) + nu))
  let kappa = T(6) * (T(1) + nu) / (T(7) + T(6) * nu)
  for slend in [T(10), T(50), T(200), T(1000)]:
    let r = L / slend; let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
    let F = -(T(0.02) * T(3) * E * I) / (L * L * L)
    let exactDefl = (F * L * L * L) / (T(3) * E * I) + (F * L) / (kappa * G * A)
    let shearFrac = ((F * L) / (kappa * G * A)) / exactDefl
    var rod = initStraightRod[T](12, L, r, T(1000), E, nu)
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
    rod.extForce[12] = v3(T(0), F, T(0)); rod.damping = T(12.0)
    let dt = T(1.0 / 120.0)
    for step in 0 ..< 600:
      for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 8, rsmBlock3x3)
    let yTip = rod.pos[12].y; let relErr = abs(yTip - exactDefl) / abs(exactDefl)
    echo fmt"[T3 Timoshenko {label} L/r={slend:.0f}] yTip={yTip:.6e} exact={exactDefl:.6e} shearFrac={shearFrac*100:.2f}% relErr={relErr*100:.3f}%"

proc testSaintVenantTorsion[T: SomeFloat](label: string) =
  let L = T(1.0); let r = T(0.02); let E = T(1e6); let nu = T(0.3)
  let G = E / (T(2) * (T(1) + nu)); let J = T(0.5) * T(PI) * r * r * r * r
  for mult in [T(1.0), T(2.0), T(4.0)]:
    let targetTheta = mult * T(PI); let torque = targetTheta * G * J / L
    var rod = initStraightRod[T](24, L, r, T(1000), E, nu)
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
    rod.extTorque[24] = v3(T(0), T(0), torque); rod.damping = T(20.0)
    let dt = T(1.0 / 120.0)
    for step in 0 ..< 480:
      for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 8, rsmBlock3x3)
    var totalTwist = T(0)
    for e in 0 ..< rod.nElems: totalTwist += boxminus(rod.rot[e + 1], rod.rot[e]).z
    let relErr = abs(totalTwist - targetTheta) / targetTheta
    echo fmt"[T4 Torsion {label} target={mult:.0f}pi] measured={totalTwist:.6f} exact={targetTheta:.6f} relErr={relErr*100:.4f}%"

proc testGravityCatenary[T: SomeFloat](label: string) =
  let d = T(0.5); let L = T(1.4); let nE = 28
  var a = 0.4
  for _ in 0 ..< 50:
    let f = 2.0 * a * sinh(0.5 / a) - 1.4
    let df = 2.0 * sinh(0.5 / a) - (1.0 / a) * cosh(0.5 / a)
    a -= f / df
  let yMidExact = T(a * (1.0 - cosh(0.5 / a)))
  var rod = initStraightRod[T](nE, L, T(0.004), T(1500), T(5e6), T(0.3), dir = v3(T(1), T(0), T(0)), origin = v3(-d, T(0), T(0)))
  for k in 0 .. nE:
    let s = T(k) / T(nE)
    rod.pos[k] = v3(-d + T(2) * d * s, -T(0.45) * sin(T(PI) * s), T(0))
    rod.prevPos[k] = rod.pos[k]
    rod.rot[k] = expMapQuat(v3(T(0), T(PI / 2.0), T(0))); rod.prevRot[k] = rod.rot[k]
  rod.invMass[0] = T(0); rod.invMass[nE] = T(0); rod.damping = T(4.0)
  let dt = T(1.0 / 120.0)
  for step in 0 ..< 720:
    for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), v3(T(0), T(-9.81), T(0)), 12, rsmBlock3x3)
  var maxVertErr = T(0)
  for k in 0 .. nE:
    let x = float64(rod.pos[k].x)
    let yExact = T(a * (cosh(x / a) - cosh(0.5 / a)))
    maxVertErr = max(maxVertErr, abs(rod.pos[k].y - yExact))
  echo fmt"[T5 Catenary {label}] yMid={rod.pos[nE div 2].y:.5f} exact={yMidExact:.5f} maxNodeErr={maxVertErr:.4e} ({maxVertErr/abs(yMidExact)*100:.2f}%)"

proc buildTwistedRing[T: SomeFloat](nE: int; R, radius, E, nu, turns, zPerturb: T): Rod[T] =
  let circ = T(2) * T(PI) * R; let ell = circ / T(nE)
  result = initStraightRod[T](nE, circ, radius, T(1200), E, nu)
  result.closed = true; result.nNodes = nE
  result.pos.setLen(nE); result.prevPos.setLen(nE); result.vel.setLen(nE)
  result.rot.setLen(nE); result.prevRot.setLen(nE); result.angVel.setLen(nE)
  result.invMass.setLen(nE); result.invInertia.setLen(nE)
  result.extForce.setLen(nE); result.extTorque.setLen(nE)
  let area = T(PI) * radius * radius; let iCirc = T(0.25) * T(PI) * radius * radius * radius * radius
  let mk = T(1200) * area * ell; let j1 = T(1200) * iCirc * ell; let j3 = T(2) * j1
  for k in 0 ..< nE:
    let phi = T(2) * T(PI) * T(k) / T(nE)
    result.pos[k] = v3(R * cos(phi), R * sin(phi), zPerturb * cos(T(2) * phi))
    result.prevPos[k] = result.pos[k]
    let tw = turns * phi; let cT = cos(tw); let sT = sin(tw)
    let d3 = v3(-sin(phi), cos(phi), T(0))
    let d1Base = v3(cos(phi), sin(phi), T(0)); let d2Base = v3(T(0), T(0), T(1))
    let d1 = d1Base * cT + d2Base * sT; let d2 = d2Base * cT - d1Base * sT
    let tr = d1.x + d2.y + d3.z
    var q: Quat[T]
    if tr > T(0):
      let s = sqrt(tr + T(1)) * T(2)
      q = Quat[T](x: (d2.z - d3.y) / s, y: (d3.x - d1.z) / s, z: (d1.y - d2.x) / s, w: T(0.25) * s)
    elif d1.x > d2.y and d1.x > d3.z:
      let s = sqrt(T(1) + d1.x - d2.y - d3.z) * T(2)
      q = Quat[T](x: T(0.25) * s, y: (d2.x + d1.y) / s, z: (d3.x + d1.z) / s, w: (d2.z - d3.y) / s)
    elif d2.y > d3.z:
      let s = sqrt(T(1) + d2.y - d1.x - d3.z) * T(2)
      q = Quat[T](x: (d2.x + d1.y) / s, y: T(0.25) * s, z: (d3.y + d2.z) / s, w: (d3.x - d1.z) / s)
    else:
      let s = sqrt(T(1) + d3.z - d1.x - d2.y) * T(2)
      q = Quat[T](x: (d3.x + d1.z) / s, y: (d3.y + d2.z) / s, z: T(0.25) * s, w: (d1.y - d2.x) / s)
    result.rot[k] = qNorm(q); result.prevRot[k] = result.rot[k]
    result.invMass[k] = T(1) / mk; result.invInertia[k] = v3(T(1) / j1, T(1) / j1, T(1) / j3)
  for e in 0 ..< nE: result.restLen[e] = ell; result.restCurv[e] = zeroV3[T]()

proc testMichellRing[T: SomeFloat](label: string) =
  for turns in [T(1.0), T(2.0)]:
    var rod = buildTwistedRing[T](32, T(0.25), T(0.006), T(2e6), T(0.0), turns, T(1e-3))
    rod.damping = T(3.0)
    let dt = T(1.0 / 240.0)
    for step in 0 ..< 600:
      for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 8, rsmBlock3x3, true, true, T(0.2))
    var maxZ = T(0); var minZ = T(0)
    for k in 0 ..< rod.nNodes: maxZ = max(maxZ, rod.pos[k].z); minZ = min(minZ, rod.pos[k].z)
    echo fmt"[T6 Michell Ring {label} turns={turns:.0f} (crit=1.732)] spanZ={maxZ-minZ:.5f} m (maxZ={maxZ:.5f}, minZ={minZ:.5f})"

type
  SimpleRigid[T: SomeFloat] = object
    pos*, vel*, angVel*, invInertiaLocal*: Vec3[T]
    rot*: Quat[T]
    invMass*: T

func worldInvInertia[T: SomeFloat](b: SimpleRigid[T]): Mat3[T] {.inline.} =
  matMulDiagMatT(qToMat3(b.rot), b.invInertiaLocal)

proc solveWeldRodToRigid[T: SomeFloat](rod: var Rod[T]; nodeIdx: int; b: var SimpleRigid[T]; localOffset: Vec3[T]; localRot: Quat[T]; h: T) =
  let invH = T(1) / h; let rWorld = qRotate(b.rot, localOffset); let pAttach = b.pos + rWorld; let invIb = worldInvInertia(b)
  block:
    let cp = rod.pos[nodeIdx] - pAttach; let rSkew = skew(rWorld)
    var sMat = rSkew * invIb * transpose(rSkew)
    let wLin = rod.invMass[nodeIdx] + b.invMass
    sMat.c0.x += wLin; sMat.c1.y += wLin; sMat.c2.z += wLin
    let dLam = solveSpd3(sMat, -cp)
    if rod.invMass[nodeIdx] > T(0): rod.pos[nodeIdx] = rod.pos[nodeIdx] + dLam * rod.invMass[nodeIdx]
    if b.invMass > T(0):
      let dpB = -dLam * b.invMass; let dPhiB = invIb * cross(rWorld, -dLam)
      b.pos = b.pos + dpB; b.rot = qNorm(qMul(expMapQuat(dPhiB), b.rot))
      b.vel = b.vel + dpB * invH; b.angVel = b.angVel + dPhiB * invH
  block:
    let qTarget = qNorm(qMul(b.rot, localRot))
    let thW = logMapQuat(qMul(rod.rot[nodeIdx], qConj(qTarget)))
    let invIrWorld = matMulDiagMatT(qToMat3(rod.rot[nodeIdx]), rod.invInertia[nodeIdx])
    let dLam = solveSpd3(invIrWorld + invIb, -thW)
    rod.rot[nodeIdx] = boxplus(rod.rot[nodeIdx], qRotateInv(rod.rot[nodeIdx], invIrWorld * dLam))
    if b.invMass > T(0):
      let dPhiBW = invIb * (-dLam)
      b.rot = qNorm(qMul(expMapQuat(dPhiBW), b.rot)); b.angVel = b.angVel + dPhiBW * invH

proc totalMomentum[T: SomeFloat](rod: Rod[T]; b: SimpleRigid[T]): (Vec3[T], Vec3[T]) =
  var P = zeroV3[T](); var L = zeroV3[T]()
  for k in 0 ..< rod.nNodes:
    if rod.invMass[k] > T(0):
      let m = T(1) / rod.invMass[k]; let pk = rod.vel[k] * m
      P = P + pk; L = L + cross(rod.pos[k], pk)
      let jLocal = v3(T(1)/rod.invInertia[k].x, T(1)/rod.invInertia[k].y, T(1)/rod.invInertia[k].z)
      L = L + qRotate(rod.rot[k], compMul(jLocal, rod.angVel[k]))
  if b.invMass > T(0):
    let pb = b.vel * (T(1) / b.invMass)
    P = P + pb; L = L + cross(b.pos, pb)
    let jB = v3(T(1)/b.invInertiaLocal.x, T(1)/b.invInertiaLocal.y, T(1)/b.invInertiaLocal.z)
    L = L + qRotate(b.rot, compMul(jB, qRotateInv(b.rot, b.angVel)))
  (P, L)

proc testTwoWayCoupling[T: SomeFloat](label: string) =
  for exactJac in [true, false]:
    var rod = initStraightRod[T](8, T(0.8), T(0.015), T(1200), T(1e6), T(0.3))
    var box = SimpleRigid[T](pos: v3(T(0), T(0), T(0.9)), rot: qIdentity[T](), vel: v3(T(0.8), T(-0.5), T(0.3)), angVel: v3(T(4.0), T(-6.0), T(5.0)), invMass: T(2.0), invInertiaLocal: v3(T(500.0), T(500.0), T(500.0)))
    let (p0, l0) = totalMomentum(rod, box)
    let dt = T(1.0 / 240.0); var maxDP = T(0); var maxDL = T(0)
    for step in 0 ..< 240:
      let h = dt / T(4)
      for sub in 0 ..< 4:
        box.pos = box.pos + box.vel * h; box.rot = qNorm(qMul(expMapQuat(box.angVel * h), box.rot))
        let invH = T(1) / h; let invH2 = invH * invH
        for k in 0 ..< rod.nNodes:
          rod.prevPos[k] = rod.pos[k]; rod.prevRot[k] = rod.rot[k]
          rod.pos[k] = rod.pos[k] + rod.vel[k] * h; rod.rot[k] = boxplus(rod.rot[k], rod.angVel[k] * h)
        for e in 0 ..< rod.nElems: rod.lambdaV[e] = zeroV3[T](); rod.lambdaU[e] = zeroV3[T]()
        for it in 0 ..< 8:
          var e = 0
          while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, exactJac); e += 2
          e = 1
          while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, exactJac); e += 2
          solveWeldRodToRigid(rod, 8, box, v3(T(0), T(0), T(-0.1)), qIdentity[T](), h)
        for k in 0 ..< rod.nNodes:
          rod.vel[k] = (rod.pos[k] - rod.prevPos[k]) * invH
          rod.angVel[k] = boxminus(rod.rot[k], rod.prevRot[k]) * invH
      let (p1, l1) = totalMomentum(rod, box)
      maxDP = max(maxDP, len(p1 - p0)); maxDL = max(maxDL, len(l1 - l0))
    let jacTag = if exactJac: "exactLieJac" else: "naiveHalfI"
    echo fmt"[T7a Zero-G Momentum {label} {jacTag}] max|dP|={maxDP:.3e} max|dL|={maxDL:.3e}"
  let L = T(1.0); let r = T(0.01); let E = T(5e6); let nu = T(0.3)
  let G = E / (T(2) * (T(1) + nu)); let J = T(0.5) * T(PI) * r * r * r * r; let Iz = T(0.01)
  let exactPeriod = T(2) * T(PI) * sqrt(Iz * L / (G * J))
  var rod = initStraightRod[T](10, L, r, T(1000), E, nu)
  rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
  var box = SimpleRigid[T](pos: v3(T(0), T(0), L), rot: qIdentity[T](), vel: zeroV3[T](), angVel: v3(T(0), T(0), T(1.0)), invMass: T(1.0), invInertiaLocal: v3(T(100.0), T(100.0), T(1.0) / Iz))
  let dt = T(1.0 / 240.0); var prevWz = box.angVel.z; var crossings: seq[T] = @[]; var tNow = T(0)
  for step in 0 ..< 1200:
    let h = dt / T(4)
    for sub in 0 ..< 4:
      box.pos = box.pos + box.vel * h; box.rot = qNorm(qMul(expMapQuat(box.angVel * h), box.rot))
      let invH = T(1) / h; let invH2 = invH * invH
      for k in 0 ..< rod.nNodes:
        rod.prevPos[k] = rod.pos[k]; rod.prevRot[k] = rod.rot[k]
        if rod.invMass[k] > T(0): rod.pos[k] = rod.pos[k] + rod.vel[k] * h
        if rod.invInertia[k].x > T(0): rod.rot[k] = boxplus(rod.rot[k], rod.angVel[k] * h)
      for e in 0 ..< rod.nElems: rod.lambdaV[e] = zeroV3[T](); rod.lambdaU[e] = zeroV3[T]()
      for it in 0 ..< 8:
        var e = 0
        while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, true); e += 2
        e = 1
        while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, true); e += 2
        solveWeldRodToRigid(rod, 10, box, zeroV3[T](), qIdentity[T](), h)
      for k in 0 ..< rod.nNodes:
        if rod.invMass[k] > T(0): rod.vel[k] = (rod.pos[k] - rod.prevPos[k]) * invH
        if rod.invInertia[k].x > T(0): rod.angVel[k] = boxminus(rod.rot[k], rod.prevRot[k]) * invH
      tNow += h
      if prevWz > T(0) and box.angVel.z <= T(0):
        crossings.add(tNow - h + (prevWz / (prevWz - box.angVel.z)) * h)
      prevWz = box.angVel.z
  if crossings.len >= 2:
    let measPeriod = crossings[1] - crossings[0]
    echo fmt"[T7b Torsional Pendulum {label}] T_meas={measPeriod:.5f} s  T_exact={exactPeriod:.5f} s  relErr={abs(measPeriod-exactPeriod)/exactPeriod*100:.3f}%"
  else:
    echo fmt"[T7b Torsional Pendulum {label}] insufficient crossings ({crossings.len}), T_exact={exactPeriod:.5f} s"

func fnvMix64(h: uint64; v: uint64): uint64 {.inline.} =
  var x = h
  for shift in 0 ..< 8: x = (x xor ((v shr (shift * 8)) and 0xff'u64)) * 1099511628211'u64
  x

func hashRod[T: SomeFloat](rod: Rod[T]): uint64 =
  result = 14695981039346656037'u64
  for k in 0 ..< rod.nNodes:
    for f in [rod.pos[k].x, rod.pos[k].y, rod.pos[k].z, rod.rot[k].x, rod.rot[k].y, rod.rot[k].z, rod.rot[k].w]:
      let c = if f == T(0): T(0) else: f
      when T is float64: result = fnvMix64(result, cast[uint64](c))
      else: result = fnvMix64(result, uint64(cast[uint32](c)))

proc testDeterminismAndAllocs[T: SomeFloat](label: string) =
  var rod = initStraightRod[T](20, T(1.0), T(0.01), T(1200), T(1e7), T(0.3))
  rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T](); rod.damping = T(1.0)
  let dt = T(1.0 / 120.0)
  for _ in 0 ..< 10: stepRodSubstep(rod, dt / T(4), v3(T(0), T(-9.81), T(0)), 8, rsmBlock3x3)
  let beforeMem = getOccupiedMem()
  let t0 = cpuTime()
  for _ in 0 ..< 200: stepRodSubstep(rod, dt / T(4), v3(T(0), T(-9.81), T(0)), 8, rsmBlock3x3)
  let elapsedMs = (cpuTime() - t0) * 1000.0
  let afterMem = getOccupiedMem()
  echo fmt"[T8 Det&Alloc {label}] hash=0x{hashRod(rod):016x} deltaMem={afterMem - beforeMem} B  200_substeps={elapsedMs:.2f} ms"


proc closestPointOnSegment[T: SomeFloat](p, a, b: Vec3[T]): (T, Vec3[T]) {.inline.} =
  let ab = b - a
  let lenSqAb = lenSq(ab)
  if lenSqAb <= T(1e-24): return (T(0), a)
  let s = clamp(dot(p - a, ab) / lenSqAb, T(0), T(1))
  (s, a + ab * s)

proc testSphereOnCable[T: SomeFloat](label: string) =
  ## Drop a 0.5 kg rigid sphere (r=0.08m) from y=0.25m onto a pinned horizontal rod along x in [-0.5, 0.5]
  let nE = 20; let L = T(1.0); let rRod = T(0.008)
  var rod = initStraightRod[T](nE, L, rRod, T(1200), T(5e6), T(0.3), dir = v3(T(1), T(0), T(0)), origin = v3(T(-0.5), T(0), T(0)), initRot = expMapQuat(v3(T(0), T(PI / 2.0), T(0))))
  rod.invMass[0] = T(0); rod.invMass[nE] = T(0)
  rod.damping = T(0.5)
  let rSph = T(0.08); let mSph = T(0.5)
  var sph = SimpleRigid[T](
    pos: v3(T(0), T(0.25), T(0)), rot: qIdentity[T](),
    vel: v3(T(0.5), T(-1.0), T(0)), angVel: zeroV3[T](),
    invMass: T(1) / mSph,
    invInertiaLocal: v3(T(1)/(T(0.4)*mSph*rSph*rSph), T(1)/(T(0.4)*mSph*rSph*rSph), T(1)/(T(0.4)*mSph*rSph*rSph)),
  )
  let g = v3(T(0), T(-9.81), T(0))
  let dt = T(1.0 / 240.0); let mu = T(0.4)
  var minClearance = T(1e9); var maxPen = T(0)
  for step in 0 ..< 240:
    let h = dt / T(4); let invH = T(1) / h; let invH2 = invH * invH
    for sub in 0 ..< 4:
      sph.vel = sph.vel + g * h
      sph.pos = sph.pos + sph.vel * h
      sph.rot = qNorm(qMul(expMapQuat(sph.angVel * h), sph.rot))
      for k in 0 ..< rod.nNodes:
        rod.prevPos[k] = rod.pos[k]; rod.prevRot[k] = rod.rot[k]
        if rod.invMass[k] > T(0):
          rod.vel[k] = rod.vel[k] + g * h
          rod.pos[k] = rod.pos[k] + rod.vel[k] * h
        if rod.invInertia[k].x > T(0):
          rod.rot[k] = boxplus(rod.rot[k], rod.angVel[k] * h)
      for e in 0 ..< rod.nElems: rod.lambdaV[e] = zeroV3[T](); rod.lambdaU[e] = zeroV3[T]()
      for it in 0 ..< 8:
        var e = 0
        while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, true); e += 2
        e = 1
        while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, true); e += 2
        # Analytic segment vs sphere contact + Mueller §3.5 friction
        let rSum = rSph + rRod
        for seg in 0 ..< rod.nElems:
          let (s, cSeg) = closestPointOnSegment(sph.pos, rod.pos[seg], rod.pos[seg + 1])
          let diff = cSeg - sph.pos
          let d2 = lenSq(diff)
          if d2 >= rSum * rSum or d2 <= T(1e-24): continue
          let d = sqrt(d2); let n = diff * (T(1) / d); let pen = rSum - d
          let b0 = T(1) - s; let b1 = s
          let wRod = b0*b0*rod.invMass[seg] + b1*b1*rod.invMass[seg + 1]
          let wEff = wRod + sph.invMass
          if wEff <= T(0): continue
          let lamN = pen / wEff
          let corr = n * lamN
          if rod.invMass[seg] > T(0): rod.pos[seg] = rod.pos[seg] + corr * (b0 * rod.invMass[seg])
          if rod.invMass[seg + 1] > T(0): rod.pos[seg + 1] = rod.pos[seg + 1] + corr * (b1 * rod.invMass[seg + 1])
          let dpSph = -corr * sph.invMass
          sph.pos = sph.pos + dpSph; sph.vel = sph.vel + dpSph * invH
          # Positional Coulomb friction
          let rContact = n * rSph
          let dpRod = (rod.pos[seg] - rod.prevPos[seg]) * b0 + (rod.pos[seg + 1] - rod.prevPos[seg + 1]) * b1
          let dpSphPt = sph.vel * h + cross(sph.angVel * h, rContact)
          let dpRel = dpRod - dpSphPt
          let dpT = dpRel - n * dot(dpRel, n)
          let dpTLen = len(dpT)
          if dpTLen > T(1e-12):
            let tHat = dpT * (T(1) / dpTLen)
            let rxt = cross(rContact, tHat)
            let invIs = worldInvInertia(sph)
            let wT = wRod + sph.invMass + dot(rxt, invIs * rxt)
            let jT = min(dpTLen / wT, mu * lamN)
            let impT = tHat * jT
            if rod.invMass[seg] > T(0): rod.pos[seg] = rod.pos[seg] - impT * (b0 * rod.invMass[seg])
            if rod.invMass[seg + 1] > T(0): rod.pos[seg + 1] = rod.pos[seg + 1] - impT * (b1 * rod.invMass[seg + 1])
            let dpSphT = impT * sph.invMass
            let dPhiSphT = invIs * cross(rContact, impT)
            sph.pos = sph.pos + dpSphT; sph.vel = sph.vel + dpSphT * invH
            sph.rot = qNorm(qMul(expMapQuat(dPhiSphT), sph.rot)); sph.angVel = sph.angVel + dPhiSphT * invH
      let dampFac = exp(-rod.damping * h)
      for k in 0 ..< rod.nNodes:
        if rod.invMass[k] > T(0): rod.vel[k] = (rod.pos[k] - rod.prevPos[k]) * (invH * dampFac)
        if rod.invInertia[k].x > T(0): rod.angVel[k] = boxminus(rod.rot[k], rod.prevRot[k]) * (invH * dampFac)
    # Check sphere stayed above rod (no tunneling)
    for seg in 0 ..< rod.nElems:
      let (_, cSeg) = closestPointOnSegment(sph.pos, rod.pos[seg], rod.pos[seg + 1])
      let d = len(sph.pos - cSeg) - (rSph + rRod)
      minClearance = min(minClearance, d)
      if d < T(0): maxPen = max(maxPen, -d)
  echo fmt"[T7c Sphere-on-Cable {label}] sphY={sph.pos.y:.4f} rodMidY={rod.pos[10].y:.4f} sphWz={sph.angVel.z:.3f} maxPen={maxPen:.3e} m (tunneled={sph.pos.y < rod.pos[10].y})"


# Additional diagnostic tests for Discoveries A, B, C
proc testTimoshenkoAndBlockClean[T: SomeFloat](label: string) =
  let L = T(1.0); let E = T(1e7); let nu = T(0.3); let G = E / (T(2) * (T(1) + nu))
  let kappa = T(6) * (T(1) + nu) / (T(7) + T(6) * nu)
  let rho = T(1000.0)
  for slend in [T(10), T(50), T(200), T(1000)]:
    let r = L / slend; let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
    let F = -(T(0.02) * T(3) * E * I) / (L * L * L)
    let exactDefl = (F * L * L * L) / (T(3) * E * I) + (F * L) / (kappa * G * A)
    let shearFrac = ((F * L) / (kappa * G * A)) / exactDefl
    # Fundamental bending frequency omega1 = 3.516 * sqrt(E I / (rho A L^4))
    let omega1 = T(3.516) * sqrt(E * I / (rho * A * L * L * L * L))
    # Simulate for ~3 periods with near-critical damping (1.6 * omega1) so it settles cleanly
    let simTime = T(12.0) / omega1
    let nSteps = 600
    let dt = simTime / T(nSteps)
    var rod = initStraightRod[T](12, L, r, rho, E, nu)
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
    rod.extForce[12] = v3(T(0), F, T(0))
    rod.damping = T(1.6) * omega1
    for step in 0 ..< nSteps:
      for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 24, rsmBlock3x3)
    let yTip = rod.pos[12].y; let relErr = abs(yTip - exactDefl) / abs(exactDefl)
    echo fmt"[T3-clean Timoshenko {label} L/r={slend:.0f}] yTip={yTip:.6e} exact={exactDefl:.6e} shearFrac={shearFrac*100:.2f}% relErr={relErr*100:.3f}%"

  # Compare Block3x3 vs ScalarGS on stiff E=1e9 cantilever (small deflection ~0.013m) & 45-deg anisotropic ribbon (I1/I2=100, defl ~0.02m)
  block:
    let r = T(0.02); let Estiff = T(1e9); let Gstiff = Estiff / (T(2) * (T(1) + nu))
    let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
    let F = T(-5.0)
    let exactDefl = (F * L * L * L) / (T(3) * Estiff * I) + (F * L) / (kappa * Gstiff * A)
    let omega1 = T(3.516) * sqrt(Estiff * I / (T(7800.0) * A * L * L * L * L))
    let dt = (T(12.0) / omega1) / T(400)
    for mode in [rsmBlock3x3, rsmScalarGS]:
      var rod = initStraightRod[T](10, L, r, T(7800.0), Estiff, nu)
      rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
      rod.extForce[10] = v3(T(0), F, T(0)); rod.damping = T(1.6) * omega1
      for step in 0 ..< 400:
        for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 32, mode)
      let yTip = rod.pos[10].y; let relErr = abs(yTip - exactDefl) / abs(exactDefl)
      echo fmt"[T2a-clean Stiff E=1e9 {label} {mode}] yTip={yTip:.6e} exact={exactDefl:.6e} relErr={relErr*100:.3f}%"

  block:
    let r = T(0.02); let Erib = T(1e7); let Grib = Erib / (T(2) * (T(1) + nu))
    let A = T(PI) * r * r; let I = T(0.25) * T(PI) * r * r * r * r
    let I1 = I * T(10.0); let I2 = I * T(0.1) # I1/I2 = 100
    let Frib = T(-0.015) # keeps deflection ~ 0.02 m (linear regime!)
    let exactRibY = T(0.5) * (Frib * L * L * L / (T(3) * Erib * I1) + Frib * L * L * L / (T(3) * Erib * I2)) + Frib * L / (kappa * Grib * A)
    let exactRibX = T(0.5) * (Frib * L * L * L / (T(3) * Erib * I2) - Frib * L * L * L / (T(3) * Erib * I1)) # off-axis coupling!
    let omega1 = T(3.516) * sqrt(Erib * I2 / (T(1200.0) * A * L * L * L * L))
    let dt = (T(12.0) / omega1) / T(400)
    let q45 = expMapQuat(v3(T(0), T(0), T(PI / 4.0)))
    for mode in [rsmBlock3x3, rsmScalarGS]:
      var rod = initStraightRod[T](10, L, r, T(1200.0), Erib, nu, i1Scale = T(10.0), i2Scale = T(0.1), initRot = q45)
      rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
      rod.extForce[10] = v3(T(0), Frib, T(0)); rod.damping = T(1.6) * omega1
      for step in 0 ..< 400:
        for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 24, mode)
      let yTip = rod.pos[10].y; let xTip = rod.pos[10].x
      let relErrY = abs(yTip - exactRibY) / abs(exactRibY)
      let relErrX = abs(abs(xTip) - abs(exactRibX)) / abs(exactRibX)
      echo fmt"[T2b-clean Ribbon I1/I2=100 {label} {mode}] yTip={yTip:.5e} (ex {exactRibY:.5e}, {relErrY*100:.2f}%) |xTip|={abs(xTip):.5e} (ex {abs(exactRibX):.5e}, {relErrX*100:.2f}%)"

proc testMichellRingClean[T: SomeFloat](label: string) =
  ## Fix right-handedness: d1Base = (-cos phi, -sin phi, 0), d2Base = (0, 0, 1), d3 = (-sin phi, cos phi, 0)
  ## Verify d1Base x d2Base = (-sin phi, cos phi, 0) = +d3!
  let nE = 32; let R = T(0.25); let radius = T(0.006); let E = T(2e6); let nu = T(0.0)
  let circ = T(2) * T(PI) * R; let ell = circ / T(nE)
  for turns in [T(1.0), T(2.0)]:
    var rod = initStraightRod[T](nE, circ, radius, T(1200), E, nu)
    rod.closed = true; rod.nNodes = nE
    rod.pos.setLen(nE); rod.prevPos.setLen(nE); rod.vel.setLen(nE)
    rod.rot.setLen(nE); rod.prevRot.setLen(nE); rod.angVel.setLen(nE)
    rod.invMass.setLen(nE); rod.invInertia.setLen(nE)
    rod.extForce.setLen(nE); rod.extTorque.setLen(nE)
    let area = T(PI) * radius * radius; let iCirc = T(0.25) * T(PI) * radius * radius * radius * radius
    let mk = T(1200) * area * ell; let j1 = T(1200) * iCirc * ell; let j3 = T(2) * j1
    for k in 0 ..< nE:
      let phi = T(2) * T(PI) * T(k) / T(nE)
      rod.pos[k] = v3(R * cos(phi), R * sin(phi), T(1e-3) * cos(T(2) * phi))
      rod.prevPos[k] = rod.pos[k]
      let tw = turns * phi; let cT = cos(tw); let sT = sin(tw)
      let d3 = v3(-sin(phi), cos(phi), T(0))
      let d1Base = v3(-cos(phi), -sin(phi), T(0))
      let d2Base = v3(T(0), T(0), T(1))
      let d1 = d1Base * cT + d2Base * sT
      let d2 = d2Base * cT - d1Base * sT
      # Column-major [d1, d2, d3] -> quaternion (m_ij = d_j.coord_i)
      let m00 = d1.x; let m01 = d2.x; let m02 = d3.x
      let m10 = d1.y; let m11 = d2.y; let m12 = d3.y
      let m20 = d1.z; let m21 = d2.z; let m22 = d3.z
      let tr = m00 + m11 + m22
      var q: Quat[T]
      if tr > T(0):
        let s = sqrt(tr + T(1)) * T(2)
        q = Quat[T](x: (m21 - m12) / s, y: (m02 - m20) / s, z: (m10 - m01) / s, w: T(0.25) * s)
      elif m00 > m11 and m00 > m22:
        let s = sqrt(T(1) + m00 - m11 - m22) * T(2)
        q = Quat[T](x: T(0.25) * s, y: (m01 + m10) / s, z: (m02 + m20) / s, w: (m21 - m12) / s)
      elif m11 > m22:
        let s = sqrt(T(1) + m11 - m00 - m22) * T(2)
        q = Quat[T](x: (m01 + m10) / s, y: T(0.25) * s, z: (m12 + m21) / s, w: (m02 - m20) / s)
      else:
        let s = sqrt(T(1) + m22 - m00 - m11) * T(2)
        q = Quat[T](x: (m02 + m20) / s, y: (m12 + m21) / s, z: T(0.25) * s, w: (m10 - m01) / s)
      rod.rot[k] = qNorm(q); rod.prevRot[k] = rod.rot[k]
      rod.invMass[k] = T(1) / mk; rod.invInertia[k] = v3(T(1) / j1, T(1) / j1, T(1) / j3)
    for e in 0 ..< nE: rod.restLen[e] = ell; rod.restCurv[e] = zeroV3[T]()
    var initTwist = T(0)
    for e in 0 ..< nE:
      let b = (e + 1) mod nE
      initTwist += boxminus(rod.rot[b], rod.rot[e]).z
    rod.damping = T(3.0)
    let dt = T(1.0 / 240.0)
    for step in 0 ..< 720:
      for sub in 0 ..< 4: stepRodSubstep(rod, dt / T(4), zeroV3[T](), 8, rsmBlock3x3, true, true, T(0.2))
    var maxZ = T(0); var minZ = T(0)
    for k in 0 ..< rod.nNodes: maxZ = max(maxZ, rod.pos[k].z); minZ = min(minZ, rod.pos[k].z)
    echo fmt"[T6-clean Michell {label} turns={turns:.0f} initTwist={initTwist/(T(2)*T(PI)):.3f} turns] spanZ={maxZ-minZ:.5f} m"

proc testRodOnlyAngularMomentum[T: SomeFloat](label: string) =
  ## Free-floating bent/twisted rod in zero-g (large initial bend & spin) comparing exactLieJac vs naiveHalfI
  for exactJac in [true, false]:
    var rod = initStraightRod[T](6, T(0.6), T(0.02), T(1200), T(5e5), T(0.3))
    # Give rod a large initial bend (~45 deg per element) and spin
    for k in 0 ..< rod.nNodes:
      let ang = T(k) * T(0.5)
      rod.pos[k] = v3(T(0.1) * sin(ang), T(0.05) * cos(ang), T(k) * T(0.09))
      rod.rot[k] = expMapQuat(v3(T(0.4) * T(k), T(-0.3) * T(k), T(0.5) * T(k)))
      rod.vel[k] = v3(T(0.3) * T(k - 3), T(-0.2) * T(k - 3), T(0.1))
      rod.angVel[k] = v3(T(2.0), T(-3.0), T(1.5))
    let dummyBox = SimpleRigid[T](invMass: T(0))
    let (p0, l0) = totalMomentum(rod, dummyBox)
    let h = T(1.0 / 2400.0)
    var maxDP = T(0); var maxDL = T(0)
    for _ in 0 ..< 400:
      stepRodSubstep(rod, h, zeroV3[T](), 8, rsmBlock3x3, exactJac)
      let (p1, l1) = totalMomentum(rod, dummyBox)
      maxDP = max(maxDP, len(p1 - p0))
      maxDL = max(maxDL, len(l1 - l0))
    let tag = if exactJac: "exactLieJac" else: "naiveHalfI"
    echo fmt"[T7d Rod-Only Large-Bend Momentum {label} {tag}] max|dP|={maxDP:.3e} max|dL|={maxDL:.3e} (|L0|={len(l0):.3e})"



proc testImplicitGyroAndSubstepSync[T: SomeFloat](label: string) =
  ## Test T7d with Catto implicit gyroscopic update + Steiner inertia: exactLieJac vs naiveHalfI
  for exactJac in [true, false]:
    var rod = initStraightRod[T](6, T(0.6), T(0.02), T(1200), T(5e5), T(0.3))
    for k in 0 ..< rod.nNodes:
      let ang = T(k) * T(0.5)
      rod.pos[k] = v3(T(0.1) * sin(ang), T(0.05) * cos(ang), T(k) * T(0.09))
      rod.rot[k] = expMapQuat(v3(T(0.4) * T(k), T(-0.3) * T(k), T(0.5) * T(k)))
      rod.vel[k] = v3(T(0.3) * T(k - 3), T(-0.2) * T(k - 3), T(0.1))
      rod.angVel[k] = v3(T(2.0), T(-3.0), T(1.5))
    let dummyBox = SimpleRigid[T](invMass: T(0))
    let (p0, l0) = totalMomentum(rod, dummyBox)
    let h = T(1.0 / 2400.0); let invH = T(1) / h; let invH2 = invH * invH
    var maxDP = T(0); var maxDL = T(0)
    for _ in 0 ..< 400:
      for k in 0 ..< rod.nNodes:
        rod.prevPos[k] = rod.pos[k]; rod.prevRot[k] = rod.rot[k]
        rod.pos[k] = rod.pos[k] + rod.vel[k] * h
        let jDiag = v3(T(1)/rod.invInertia[k].x, T(1)/rod.invInertia[k].y, T(1)/rod.invInertia[k].z)
        rod.angVel[k] = stepGyroImplicit(rod.angVel[k], jDiag, rod.invInertia[k], rod.extTorque[k], h)
        rod.rot[k] = boxplus(rod.rot[k], rod.angVel[k] * h)
      for e in 0 ..< rod.nElems: rod.lambdaV[e] = zeroV3[T](); rod.lambdaU[e] = zeroV3[T]()
      for it in 0 ..< 8:
        var e = 0
        while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, exactJac); e += 2
        e = 1
        while e < rod.nElems: solveElement(rod, e, invH2, rsmBlock3x3, exactJac); e += 2
      for k in 0 ..< rod.nNodes:
        rod.vel[k] = (rod.pos[k] - rod.prevPos[k]) * invH
        rod.angVel[k] = boxminus(rod.rot[k], rod.prevRot[k]) * invH
      let (p1, l1) = totalMomentum(rod, dummyBox)
      maxDP = max(maxDP, len(p1 - p0)); maxDL = max(maxDL, len(l1 - l0))
    let tag = if exactJac: "exactLieJac" else: "naiveHalfI"
    echo fmt"[T7d-ImplicitGyro {label} {tag}] max|dP|={maxDP:.3e} max|dL|={maxDL:.3e} (|L0|={len(l0):.3e})"

proc testBlockVsScalarStress[T: SomeFloat](label: string) =
  ## Stress test: 20-element anisotropic ribbon (I1/I2=100) bent 90 deg + twisted 2pi at low iters=4
  for mode in [rsmBlock3x3, rsmScalarGS]:
    var rod = initStraightRod[T](20, T(1.0), T(0.015), T(1200), T(1e7), T(0.3), i1Scale = T(10.0), i2Scale = T(0.1))
    rod.invMass[0] = T(0); rod.invInertia[0] = zeroV3[T]()
    rod.extForce[20] = v3(T(1.5), T(-1.5), T(0))
    rod.extTorque[20] = v3(T(0), T(0), T(0.5))
    rod.damping = T(5.0)
    let h = T(1.0 / 480.0)
    let t0 = cpuTime()
    var maxStrain = T(0)
    for _ in 0 ..< 200:
      stepRodSubstep(rod, h, v3(T(0), T(-9.81), T(0)), 4, mode, true)
    let ms = (cpuTime() - t0) * 1000.0
    for e in 0 ..< rod.nElems:
      let d = len(rod.pos[e + 1] - rod.pos[e]) / rod.restLen[e] - T(1)
      maxStrain = max(maxStrain, abs(d))
    echo fmt"[T2c Low-Iter Stress {label} {mode}] 200_sub={ms:.2f} ms  maxAxialStrain={maxStrain:.4e}  tipPos=({rod.pos[20].x:.3f},{rod.pos[20].y:.3f},{rod.pos[20].z:.3f})"

proc closestSegmentBox[T: SomeFloat](
  a, b, boxCenter, halfExtents: Vec3[T]; boxRot: Quat[T];
): (T, Vec3[T], Vec3[T]) =
  ## Exact segment-vs-OBB closest points via local-frame 1D Golden-Section / exact face-edge sampling
  let la = qRotateInv(boxRot, a - boxCenter)
  let lb = qRotateInv(boxRot, b - boxCenter)
  let d = lb - la
  # Evaluate candidate s values: endpoints 0, 1, and every plane-crossing s where coord hits +/-he
  var cands: array[10, T]
  var nC = 2
  cands[0] = T(0); cands[1] = T(1)
  for axis in 0 ..< 3:
    let da = if axis == 0: d.x elif axis == 1: d.y else: d.z
    let a0 = if axis == 0: la.x elif axis == 1: la.y else: la.z
    let he = if axis == 0: halfExtents.x elif axis == 1: halfExtents.y else: halfExtents.z
    if abs(da) > T(1e-12):
      let s1 = (he - a0) / da
      if s1 > T(0) and s1 < T(1) and nC < 10: cands[nC] = s1; inc nC
      let s2 = (-he - a0) / da
      if s2 > T(0) and s2 < T(1) and nC < 10: cands[nC] = s2; inc nC
  # Sort candidates ascending (tiny insertion sort, 0 allocs)
  for i in 1 ..< nC:
    let key = cands[i]; var j = i - 1
    while j >= 0 and cands[j] > key: cands[j + 1] = cands[j]; dec j
    cands[j + 1] = key
  # On each sub-interval [cands[k], cands[k+1]], clamp(p(s), -he, he) is affine in s!
  # So ||p(s) - clamp(p(s))||^2 is a pure quadratic in s -> exact closed-form minimum!
  var bestS = T(0); var bestDistSq = T(1e30); var bestBoxPt = zeroV3[T]()
  for k in 0 ..< nC - 1:
    let sMid = T(0.5) * (cands[k] + cands[k + 1])
    let pMid = la + d * sMid
    # Determine which axes are outside the box on this interval
    var num = T(0); var den = T(0)
    if pMid.x > halfExtents.x: num += (la.x - halfExtents.x) * d.x; den += d.x * d.x
    elif pMid.x < -halfExtents.x: num += (la.x + halfExtents.x) * d.x; den += d.x * d.x
    if pMid.y > halfExtents.y: num += (la.y - halfExtents.y) * d.y; den += d.y * d.y
    elif pMid.y < -halfExtents.y: num += (la.y + halfExtents.y) * d.y; den += d.y * d.y
    if pMid.z > halfExtents.z: num += (la.z - halfExtents.z) * d.z; den += d.z * d.z
    elif pMid.z < -halfExtents.z: num += (la.z + halfExtents.z) * d.z; den += d.z * d.z
    let sOpt = if den > T(1e-24): clamp(-num / den, cands[k], cands[k + 1]) else: sMid
    let ps = la + d * sOpt
    let cl = v3(clamp(ps.x, -halfExtents.x, halfExtents.x), clamp(ps.y, -halfExtents.y, halfExtents.y), clamp(ps.z, -halfExtents.z, halfExtents.z))
    let d2 = lenSq(ps - cl)
    if d2 < bestDistSq:
      bestDistSq = d2; bestS = sOpt; bestBoxPt = cl
  (bestS, a + (b - a) * bestS, boxCenter + qRotate(boxRot, bestBoxPt))

proc testSegmentBoxCapsuleNarrowphase[T: SomeFloat](label: string) =
  # Verify exact segment-vs-OBB closest point against brute-force 10,000-sample scan
  let boxC = v3(T(0.1), T(-0.2), T(0.3))
  let he = v3(T(0.25), T(0.15), T(0.35))
  let boxR = expMapQuat(v3(T(0.4), T(-0.6), T(0.2)))
  let a = v3(T(-0.5), T(0.3), T(-0.2))
  let b = v3(T(0.6), T(0.05), T(0.7))
  let (sEx, cSeg, cBox) = closestSegmentBox(a, b, boxC, he, boxR)
  let dEx = len(cSeg - cBox)
  var dBrute = T(1e30)
  for i in 0 .. 10000:
    let s = T(i) / T(10000)
    let p = a + (b - a) * s
    let lp = qRotateInv(boxR, p - boxC)
    let cl = v3(clamp(lp.x, -he.x, he.x), clamp(lp.y, -he.y, he.y), clamp(lp.z, -he.z, he.z))
    dBrute = min(dBrute, len(lp - cl))
  echo fmt"[T9 Seg-vs-OBB {label}] s={sEx:.6f} dExact={dEx:.8f} dBrute={dBrute:.8f} diff={abs(dEx-dBrute):.3e}"

when isMainModule:
  echo "=== Cycle 157 Slot 1 Canonical Cosserat Rod Prototype ==="
  testJacobians[float64]("f64")
  testJacobians[float32]("f32")
  testTimoshenkoAndBlockClean[float64]("f64")
  testTimoshenkoAndBlockClean[float32]("f32")
  testBlockVsScalarStress[float64]("f64")
  testBlockVsScalarStress[float32]("f32")
  testSaintVenantTorsion[float64]("f64")
  testSaintVenantTorsion[float32]("f32")
  testGravityCatenary[float64]("f64")
  testGravityCatenary[float32]("f32")
  testMichellRingClean[float64]("f64")
  testMichellRingClean[float32]("f32")
  testTwoWayCoupling[float64]("f64")
  testTwoWayCoupling[float32]("f32")
  testImplicitGyroAndSubstepSync[float64]("f64")
  testImplicitGyroAndSubstepSync[float32]("f32")
  testSphereOnCable[float64]("f64")
  testSphereOnCable[float32]("f32")
  testSegmentBoxCapsuleNarrowphase[float64]("f64")
  testSegmentBoxCapsuleNarrowphase[float32]("f32")
  testDeterminismAndAllocs[float64]("f64")
  testDeterminismAndAllocs[float32]("f32")