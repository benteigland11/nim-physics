## Pure-Nim, zero-dependency generic 3D electromagnetics & magneto-mechanics library.
##
## Features:
## - Gauss AGM complete elliptic integrals K(m), E(m)
## - Exact analytical magnetic field B and field Jacobian J_B = grad(B) for:
##     * Magnetic dipoles (with optional Plummer softening)
##     * Hanson-Hirshman (2002) current filament segments
##     * Circular current loops (exact elliptic off-axis + O(rho^2) near-axis Laplace blend)
## - Coil builders: solenoidLoops, helmholtzPair, maxwellGradientPair
## - Symmetric Yung-Landecker-Villani (1998) dipole-dipole force, torque, and energy
## - Closed-form 3D Reitz-Saslow thin conducting sheet eddy-current braking & levitation
## - Unconditionally stable Landau-Lifshitz (sec. 59) conducting sphere exponential-Euler spin-down
## - Volume-preserving Boris and relativistic Higuera-Cary (2017) charged-particle pushers

import std/math

const
  EmMu0* = 4.0e-7 * PI
  EmMu0Over4Pi* = 1.0e-7
  EmSpeedOfLight* = 299792458.0

type
  EmVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  EmMat3*[T: SomeFloat] = object
    ## Column-major 3x3 matrix: c0 = col 0 (dB/dx), c1 = col 1 (dB/dy), c2 = col 2 (dB/dz).
    c0*, c1*, c2*: EmVec3[T]

  EmDipolePairResult*[T: SomeFloat] = object
    forceOnA*, torqueOnA*: EmVec3[T]
    forceOnB*, torqueOnB*: EmVec3[T]
    potentialEnergy*: T

  EmEddySheetResult*[T: SomeFloat] = object
    inducedB*, force*, torque*: EmVec3[T]

  EmCoilLoopSpec*[T: SomeFloat] = object
    center*, axis*: EmVec3[T]
    radius*, current*: T

func emVec3*[T: SomeFloat](x, y, z: T): EmVec3[T] {.inline.} =
  EmVec3[T](x: x, y: y, z: z)

func zeroEmVec3*[T: SomeFloat](): EmVec3[T] {.inline.} =
  EmVec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: EmVec3[T]): EmVec3[T] {.inline.} =
  emVec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: EmVec3[T]): EmVec3[T] {.inline.} =
  emVec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `-`*[T: SomeFloat](a: EmVec3[T]): EmVec3[T] {.inline.} =
  emVec3(-a.x, -a.y, -a.z)

func `*`*[T: SomeFloat](a: EmVec3[T]; s: T): EmVec3[T] {.inline.} =
  emVec3(a.x * s, a.y * s, a.z * s)

func `*`*[T: SomeFloat](s: T; a: EmVec3[T]): EmVec3[T] {.inline.} =
  emVec3(a.x * s, a.y * s, a.z * s)

func emDot*[T: SomeFloat](a, b: EmVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func emCross*[T: SomeFloat](a, b: EmVec3[T]): EmVec3[T] {.inline.} =
  emVec3(
    a.y * b.z - a.z * b.y,
    a.z * b.x - a.x * b.z,
    a.x * b.y - a.y * b.x,
  )

func emLenSq*[T: SomeFloat](a: EmVec3[T]): T {.inline.} =
  emDot(a, a)

func emLen*[T: SomeFloat](a: EmVec3[T]): T {.inline.} =
  sqrt(emLenSq(a))

func emNorm*[T: SomeFloat](a: EmVec3[T]): EmVec3[T] {.inline.} =
  let l = emLen(a)
  if l > T(0): a * (T(1) / l) else: zeroEmVec3[T]()

func zeroEmMat3*[T: SomeFloat](): EmMat3[T] {.inline.} =
  EmMat3[T](c0: zeroEmVec3[T](), c1: zeroEmVec3[T](), c2: zeroEmVec3[T]())

func `+`*[T: SomeFloat](a, b: EmMat3[T]): EmMat3[T] {.inline.} =
  EmMat3[T](c0: a.c0 + b.c0, c1: a.c1 + b.c1, c2: a.c2 + b.c2)

func emMat3TransposeMul*[T: SomeFloat](J: EmMat3[T]; m: EmVec3[T]): EmVec3[T] {.inline.} =
  ## Computes J^T * m, giving Kelvin force F_j = m . (dB/dr_j).
  emVec3(emDot(m, J.c0), emDot(m, J.c1), emDot(m, J.c2))

# ---------------------------------------------------------------------------
# 1. Gauss AGM Complete Elliptic Integrals K(m), E(m)
# ---------------------------------------------------------------------------
func ellipticKE*[T: SomeFloat](m: T): tuple[K, E: T] {.inline.} =
  ## Complete elliptic integrals of the first and second kind in parameter m = k^2 in [0, 1).
  let epsM = when T is float64: T(1e-15) else: T(1e-7)
  let mc = clamp(m, T(0), T(1) - epsM)
  var a = T(1)
  var b = sqrt(T(1) - mc)
  var pow2 = T(0.5)
  var acc = pow2 * mc
  let tol = when T is float64: T(1e-16) else: T(1e-7)
  for _ in 0 ..< 12:
    let an = T(0.5) * (a + b)
    let bn = sqrt(a * b)
    let cn = T(0.5) * (a - b)
    pow2 *= T(2)
    acc += pow2 * cn * cn
    a = an
    b = bn
    if abs(cn) <= tol * a:
      break
  let K = T(PI) / (T(2) * a)
  let E = K * (T(1) - acc)
  (K: K, E: E)

# ---------------------------------------------------------------------------
# 2. Magnetic Dipole Field, Analytical Jacobian & Symmetric Pair Interaction
# ---------------------------------------------------------------------------
func dipoleFieldAndJacobian*[T: SomeFloat](
  r, rSrc, mSrc: EmVec3[T];
  softening: T = T(0)
): tuple[B: EmVec3[T], J: EmMat3[T]] {.inline.} =
  let d = r - rSrc
  let s2 = emLenSq(d) + softening * softening
  if s2 <= T(1e-30):
    return (B: zeroEmVec3[T](), J: zeroEmMat3[T]())
  let invS2 = T(1) / s2
  let invS = sqrt(invS2)
  let invS3 = invS2 * invS
  let invS5 = invS3 * invS2
  let md = emDot(mSrc, d)
  let c0 = T(EmMu0Over4Pi)
  let B = (d * (T(3) * md * invS5) - mSrc * invS3) * c0
  let pref = T(3) * c0 * invS5
  let f5 = T(5) * md * invS2
  let j0 = emVec3(
    pref * (md + T(2) * d.x * mSrc.x - f5 * d.x * d.x),
    pref * (d.y * mSrc.x + mSrc.y * d.x - f5 * d.y * d.x),
    pref * (d.z * mSrc.x + mSrc.z * d.x - f5 * d.z * d.x),
  )
  let j1 = emVec3(
    pref * (d.x * mSrc.y + mSrc.x * d.y - f5 * d.x * d.y),
    pref * (md + T(2) * d.y * mSrc.y - f5 * d.y * d.y),
    pref * (d.z * mSrc.y + mSrc.z * d.y - f5 * d.z * d.y),
  )
  let j2 = emVec3(
    pref * (d.x * mSrc.z + mSrc.x * d.z - f5 * d.x * d.z),
    pref * (d.y * mSrc.z + mSrc.y * d.z - f5 * d.y * d.z),
    pref * (md + T(2) * d.z * mSrc.z - f5 * d.z * d.z),
  )
  (B: B, J: EmMat3[T](c0: j0, c1: j1, c2: j2))

func dipolePairInteract*[T: SomeFloat](
  rA, mA, rB, mB: EmVec3[T];
  softening: T = T(0)
): EmDipolePairResult[T] {.inline.} =
  ## Exact symmetric Yung-Landecker-Villani (1998) interaction with optional Plummer softening.
  let d = rA - rB
  let s2 = emLenSq(d) + softening * softening
  if s2 <= T(1e-30):
    return EmDipolePairResult[T]()
  let invS2 = T(1) / s2
  let invS = sqrt(invS2)
  let invS3 = invS2 * invS
  let invS5 = invS3 * invS2
  let c0 = T(EmMu0Over4Pi)
  let mAd = emDot(mA, d)
  let mBd = emDot(mB, d)
  let mAmB = emDot(mA, mB)

  let BfromB = (d * (T(3) * mBd * invS5) - mB * invS3) * c0
  let BfromA = (d * (T(3) * mAd * invS5) - mA * invS3) * c0
  let forceOnA = (d * (mAmB - T(5) * mAd * mBd * invS2) + mA * mBd + mB * mAd) * (T(3) * c0 * invS5)
  let tauA = emCross(mA, BfromB)
  let tauB = emCross(mB, BfromA)
  let U = -emDot(mA, BfromB)
  EmDipolePairResult[T](
    forceOnA: forceOnA,
    torqueOnA: tauA,
    forceOnB: -forceOnA,
    torqueOnB: tauB,
    potentialEnergy: U,
  )

# ---------------------------------------------------------------------------
# 3. Hanson-Hirshman (2002) Filament Segment + Analytical Jacobian
# ---------------------------------------------------------------------------
func biotSavartSegmentAndJacobian*[T: SomeFloat](
  r, p0, p1: EmVec3[T];
  current: T;
  coreRadius: T = T(0)
): tuple[B: EmVec3[T], J: EmMat3[T]] =
  let seg = p1 - p0
  let segLen = emLen(seg)
  if segLen <= T(1e-15) or current == T(0):
    return (B: zeroEmVec3[T](), J: zeroEmMat3[T]())
  let eHat = seg * (T(1) / segLen)
  let riVec = r - p0
  let rfVec = r - p1
  let ri = emLen(riVec)
  let rf = emLen(rfVec)
  if ri <= T(1e-15) or rf <= T(1e-15):
    return (B: zeroEmVec3[T](), J: zeroEmMat3[T]())
  let S = ri + rf
  let P = ri * rf
  let Q = S * S - segLen * segLen + T(4) * coreRadius * coreRadius
  let D = P * Q
  if D <= T(1e-30):
    return (B: zeroEmVec3[T](), J: zeroEmMat3[T]())
  let f = T(EmMu0Over4Pi) * current * (T(2) * segLen * S) / D
  let cVec = emCross(eHat, riVec)
  let B = cVec * f

  let rHatI = riVec * (T(1) / ri)
  let rHatF = rfVec * (T(1) / rf)
  let gradS = rHatI + rHatF
  let gradP = rHatI * rf + rHatF * ri
  let gradF = (gradS * (T(1) / S - T(2) * S / Q) - gradP * (T(1) / P)) * f

  let j0 = emCross(eHat, emVec3(T(1), T(0), T(0))) * f + cVec * gradF.x
  let j1 = emCross(eHat, emVec3(T(0), T(1), T(0))) * f + cVec * gradF.y
  let j2 = emCross(eHat, emVec3(T(0), T(0), T(1))) * f + cVec * gradF.z
  (B: B, J: EmMat3[T](c0: j0, c1: j1, c2: j2))

# ---------------------------------------------------------------------------
# 4. Circular Current Loop + Analytical Jacobian (AGM + O(rho^2) Near-Axis)
# ---------------------------------------------------------------------------
func biotSavartCircularLoopAndJacobian*[T: SomeFloat](
  r, center, axis: EmVec3[T];
  radius, current: T
): tuple[B: EmVec3[T], J: EmMat3[T]] =
  if radius <= T(0) or current == T(0):
    return (B: zeroEmVec3[T](), J: zeroEmMat3[T]())
  let zHat = emNorm(axis)
  if emLenSq(zHat) <= T(1e-30):
    return (B: zeroEmVec3[T](), J: zeroEmMat3[T]())
  let rel = r - center
  let z = emDot(rel, zHat)
  let rhoVec = rel - zHat * z
  let rho2 = emLenSq(rhoVec)
  let rho = sqrt(rho2)
  let a = radius
  let a2 = a * a
  let z2 = z * z
  let rhoThresh = when T is float64: T(1e-5) * a else: T(2e-3) * a

  var bRho, bZ: T
  var dBrhoDrho, dBrhoDz, dBzDrho, dBzDz: T
  var bRhoOverRho: T

  if rho <= rhoThresh:
    # Exact O(rho^2) axisymmetric Laplace expansion
    let q = a2 + z2
    let invQ = T(1) / q
    let invQ15 = invQ * sqrt(invQ)
    let C = T(0.5) * T(EmMu0) * current * a2
    let b0 = C * invQ15
    let b0p = -T(3) * z * invQ * b0
    let b0pp = T(3) * (T(4) * z2 - a2) * invQ * invQ * b0
    let b0ppp = -T(15) * z * (T(4) * z2 - T(3) * a2) * invQ * invQ * invQ * b0

    bZ = b0 - T(0.25) * rho2 * b0pp
    bRhoOverRho = -T(0.5) * b0p + T(0.0625) * rho2 * b0ppp
    bRho = rho * bRhoOverRho
    dBzDz = b0p - T(0.25) * rho2 * b0ppp
    dBzDrho = -T(0.5) * rho * b0pp
    dBrhoDz = dBzDrho
    dBrhoDrho = -T(0.5) * b0p + T(0.1875) * rho2 * b0ppp
  else:
    let alpha2 = (a - rho) * (a - rho) + z2
    let beta2 = (a + rho) * (a + rho) + z2
    let epsWire = (when T is float64: T(1e-12) else: T(1e-6)) * a2
    if alpha2 <= epsWire:
      return (B: zeroEmVec3[T](), J: zeroEmMat3[T]())
    let beta = sqrt(beta2)
    let m = (T(4) * a * rho) / beta2
    let (K, E) = ellipticKE(m)
    let invAlpha2 = T(1) / alpha2
    let invBeta = T(1) / beta
    let invBeta2 = T(1) / beta2
    let invRho = T(1) / rho
    let cLoop = T(EmMu0) * current / (T(2) * T(PI))
    let q0 = a2 + rho2 + z2
    let p0 = a2 - rho2 - z2

    bRho = cLoop * (z * invRho * invBeta) * (q0 * invAlpha2 * E - K)
    bZ = cLoop * invBeta * (p0 * invAlpha2 * E + K)
    bRhoOverRho = bRho * invRho

    let oneMinusM = alpha2 * invBeta2
    let dKdm = (E - oneMinusM * K) / (T(2) * m * oneMinusM)
    let dEdm = (E - K) / (T(2) * m)

    let dBetaDrho = (a + rho) * invBeta
    let dBetaDz = z * invBeta
    let dAlpha2Drho = T(2) * (rho - a)
    let dAlpha2Dz = T(2) * z
    let dmDrho = m * (invRho - T(2) * (a + rho) * invBeta2)
    let dmDz = -T(2) * m * z * invBeta2

    let dKDrho = dKdm * dmDrho
    let dKDz = dKdm * dmDz
    let dEDrho = dEdm * dmDrho
    let dEDz = dEdm * dmDz

    let termZ = p0 * invAlpha2 * E + K
    let dTermZDrho = (-T(2) * rho * invAlpha2 - p0 * invAlpha2 * invAlpha2 * dAlpha2Drho) * E +
                     p0 * invAlpha2 * dEDrho + dKDrho
    let dTermZDz = (-T(2) * z * invAlpha2 - p0 * invAlpha2 * invAlpha2 * dAlpha2Dz) * E +
                   p0 * invAlpha2 * dEDz + dKDz

    dBzDrho = cLoop * (-invBeta2 * dBetaDrho * termZ + invBeta * dTermZDrho)
    dBzDz = cLoop * (-invBeta2 * dBetaDz * termZ + invBeta * dTermZDz)
    dBrhoDz = dBzDrho
    dBrhoDrho = -dBzDz - bRhoOverRho

  var rHat: EmVec3[T]
  if rho > T(1e-30):
    rHat = rhoVec * (T(1) / rho)
  else:
    let refAx = if abs(zHat.x) < T(0.9): emVec3(T(1), T(0), T(0)) else: emVec3(T(0), T(1), T(0))
    rHat = emNorm(emCross(zHat, refAx))
  let phiHat = emCross(zHat, rHat)

  let B = rHat * bRho + zHat * bZ

  let c0 =
    rHat * (dBrhoDrho * rHat.x + dBrhoDz * zHat.x) +
    phiHat * (bRhoOverRho * phiHat.x) +
    zHat * (dBzDrho * rHat.x + dBzDz * zHat.x)
  let c1 =
    rHat * (dBrhoDrho * rHat.y + dBrhoDz * zHat.y) +
    phiHat * (bRhoOverRho * phiHat.y) +
    zHat * (dBzDrho * rHat.y + dBzDz * zHat.y)
  let c2 =
    rHat * (dBrhoDrho * rHat.z + dBrhoDz * zHat.z) +
    phiHat * (bRhoOverRho * phiHat.z) +
    zHat * (dBzDrho * rHat.z + dBzDz * zHat.z)

  let J = EmMat3[T](c0: c0, c1: c1, c2: c2)
  (B: B, J: J)

# ---------------------------------------------------------------------------
# 5. Standard Coil Builders: Solenoid, Helmholtz Pair, Maxwell Gradient Pair
# ---------------------------------------------------------------------------
func solenoidLoops*[T: SomeFloat](
  center, axis: EmVec3[T];
  radius, length, current: T;
  turns: int
): seq[EmCoilLoopSpec[T]] =
  ## Builds midpoint-spaced circular loops representing a finite solenoid of given length and turns.
  if turns <= 0 or radius <= T(0):
    return @[]
  let aHat = emNorm(axis)
  if emLenSq(aHat) <= T(1e-30):
    return @[]
  result = newSeq[EmCoilLoopSpec[T]](turns)
  for i in 0 ..< turns:
    let frac = (T(i) + T(0.5)) / T(turns) - T(0.5)
    result[i] = EmCoilLoopSpec[T](
      center: center + aHat * (frac * length),
      axis: aHat,
      radius: radius,
      current: current,
    )

func helmholtzPair*[T: SomeFloat](
  center, axis: EmVec3[T];
  radius, current: T
): array[2, EmCoilLoopSpec[T]] =
  ## Coaxial Helmholtz pair (separation = radius, co-flowing current) for uniform central field.
  let aHat = emNorm(axis)
  let halfSep = T(0.5) * radius
  [
    EmCoilLoopSpec[T](center: center - aHat * halfSep, axis: aHat, radius: radius, current: current),
    EmCoilLoopSpec[T](center: center + aHat * halfSep, axis: aHat, radius: radius, current: current),
  ]

func maxwellGradientPair*[T: SomeFloat](
  center, axis: EmVec3[T];
  radius, current: T
): array[2, EmCoilLoopSpec[T]] =
  ## Coaxial Maxwell anti-Helmholtz pair (separation = sqrt(3)*radius, opposing currents)
  ## producing maximal uniform axial field gradient dB_axis/d(axis) > 0 at center.
  let aHat = emNorm(axis)
  let halfSep = T(0.5) * sqrt(T(3)) * radius
  [
    EmCoilLoopSpec[T](center: center - aHat * halfSep, axis: aHat, radius: radius, current: -current),
    EmCoilLoopSpec[T](center: center + aHat * halfSep, axis: aHat, radius: radius, current: current),
  ]

# ---------------------------------------------------------------------------
# 6. Closed-Form 3D Reitz-Saslow Thin Conducting Sheet Eddy Currents
# ---------------------------------------------------------------------------
func eddyThinSheetClosedForm*[T: SomeFloat](
  m: EmVec3[T];
  z: T;
  v, nHat: EmVec3[T];
  v0: T;
  softening: T = T(0)
): EmEddySheetResult[T] =
  ## Exact closed-form 3D Reitz-Saslow receding-image induced field, force, and torque
  ## on a dipole m at height z > 0 moving with velocity v relative to a thin sheet with normal nHat
  ## and characteristic diffusion velocity v0 = 2 / (mu0 * sigma * d).
  let zEff = if softening > T(0): sqrt(z * z + softening * softening) else: z
  if z <= T(0) or zEff <= T(1e-9) or v0 <= T(0):
    return EmEddySheetResult[T]()
  let vnRaw = emDot(v, nHat)
  let vParVec = v - nHat * vnRaw
  let vPar = emLen(vParVec)
  let vn = min(vnRaw, T(0.5) * v0)
  let un = v0 - vn
  let u = sqrt(vPar * vPar + un * un)
  if u <= T(1e-30):
    return EmEddySheetResult[T]()
  var e1: EmVec3[T]
  if vPar > T(1e-15) * u:
    e1 = vParVec * (T(1) / vPar)
  else:
    let refAxis = if abs(nHat.x) < T(0.9): emVec3(T(1), T(0), T(0)) else: emVec3(T(0), T(1), T(0))
    e1 = emNorm(emCross(nHat, refAxis))
  let e2 = emCross(nHat, e1)

  let m1 = emDot(m, e1)
  let m2 = emDot(m, e2)
  let mn = emDot(m, nHat)
  let s = vPar / u
  let c = un / u
  let r0 = v0 / u
  let p = T(1) + c
  let invP = T(1) / p
  let invP2 = invP * invP

  let r0m1 = (T(2) * v0 * vn - vPar * vPar - vn * vn) / (u * (v0 + u))
  let k2 = (r0m1 + vn / u) * invP
  let k1 = (T(2) * c * r0m1 - s * s * invP) * invP

  let Z = T(2) * zEff
  let Z2 = Z * Z
  let invZ3 = T(1) / (Z2 * Z)
  let invZ4 = invZ3 / Z
  let cB = T(EmMu0Over4Pi) * invZ3
  let cF = T(EmMu0Over4Pi) * invZ4

  let b1 = cB * (m1 * k1 + mn * (T(2) * r0 * s * invP))
  let b2 = cB * (m2 * k2)
  let bn = cB * T(2) * (mn * r0m1 - m1 * (r0 * s * invP))
  let bWorld = e1 * b1 + e2 * b2 + nHat * bn
  let tau = emCross(m, bWorld)

  let fPref = -cF * T(3) * r0 * s * invP2
  let f1 = fPref * ((T(2) * c + T(1)) * m1 * m1 + m2 * m2 + T(2) * p * mn * mn)
  let f2 = fPref * (T(2) * m1 * m2)
  let fn = -T(3) * cF * (m1 * m1 * k1 + m2 * m2 * k2 + T(2) * mn * mn * r0m1)
  let fWorld = e1 * f1 + e2 * f2 + nHat * fn

  EmEddySheetResult[T](inducedB: bWorld, force: fWorld, torque: tau)

# ---------------------------------------------------------------------------
# 7. Landau-Lifshitz (sec. 59) Conducting Sphere Exponential-Euler Spin-Down
# ---------------------------------------------------------------------------
func eddySphereExpEuler*[T: SomeFloat](
  omega, B: EmVec3[T];
  sigma, radius, inertia, dt: T
): EmVec3[T] {.inline.} =
  ## Exact exponential-Euler spin-down of a conducting sphere (conductivity sigma, radius, inertia)
  ## rotating at angular velocity omega in a magnetic field B over step dt.
  let b2 = emLenSq(B)
  if b2 <= T(1e-30) or sigma <= T(0) or radius <= T(0) or inertia <= T(0) or dt <= T(0):
    return omega
  let r2 = radius * radius
  let r5 = r2 * r2 * radius
  let kB = T(PI) * sigma * r5 * b2 / T(15)
  let rate = kB / inertia
  let decay = exp(-rate * dt)
  let bHat = B * (T(1) / sqrt(b2))
  let wPar = bHat * emDot(omega, bHat)
  let wPerp = omega - wPar
  wPar + wPerp * decay

# ---------------------------------------------------------------------------
# 8. Volume-Preserving Boris & Relativistic Higuera-Cary Particle Pushers
# ---------------------------------------------------------------------------
func stepBoris*[T: SomeFloat](
  x, v: var EmVec3[T];
  qOverM: T;
  E, B: EmVec3[T];
  dt: T
) {.inline.} =
  ## Non-relativistic volume-preserving Boris pusher.
  let halfQdt = T(0.5) * qOverM * dt
  let vMinus = v + E * halfQdt
  let t = B * halfQdt
  let s = t * (T(2) / (T(1) + emLenSq(t)))
  let vPrime = vMinus + emCross(vMinus, t)
  let vPlus = vMinus + emCross(vPrime, s)
  v = vPlus + E * halfQdt
  x = x + v * dt

func stepHigueraCary*[T: SomeFloat](
  x, u: var EmVec3[T];
  qOverM: T;
  E, B: EmVec3[T];
  dt: T;
  c: T = T(EmSpeedOfLight)
): T {.inline.} =
  ## Higuera & Cary (2017) volume-preserving relativistic pusher (u = gamma * v).
  ## Returns updated Lorentz factor gamma.
  let invC2 = T(1) / (c * c)
  let halfQdt = T(0.5) * qOverM * dt
  let uMinus = u + E * halfQdt
  let tau = B * halfQdt
  let gammaMinus = sqrt(T(1) + emLenSq(uMinus) * invC2)
  let tau2 = emLenSq(tau)
  let uStar = emDot(uMinus, tau) / c
  let sigma = gammaMinus * gammaMinus - tau2
  let gammaNew = sqrt(T(0.5) * (sigma + sqrt(sigma * sigma + T(4) * (tau2 + uStar * uStar))))
  let t = tau * (T(1) / gammaNew)
  let s = T(1) / (T(1) + emLenSq(t))
  let uPlus = (uMinus + t * emDot(uMinus, t) + emCross(uMinus, t)) * s
  u = uPlus + E * halfQdt + emCross(uPlus, t)
  let gammaEnd = sqrt(T(1) + emLenSq(u) * invC2)
  x = x + u * (dt / gammaEnd)
  gammaEnd
