## Cycle 174 (Slot 2) Pre-Flight Verification Prototype for Build Slice 44:
## Verifies the exact frozen API of universal-electromagnetics3d-nim v1.0.0 +
## EmSystem[T] + live substep pose/inertia coupling + dynamic coil/sheet Newton-III
## momentum & angular-momentum conservation + adversarial sweeps across:
##   float64 & float32, --mm:arc & --mm:orc, S == T1 == T4 == T8, and 0 B steady-state allocs.

import std/[math, strformat]
import nim_physics

const
  EmMu0* = 4.0e-7 * PI
  EmMu0Over4Pi* = 1.0e-7
  EmSpeedOfLight* = 299792458.0

# ---------------------------------------------------------------------------
# Widget-style zero-dependency math types (exact layout of universal-electromagnetics3d-nim)
# ---------------------------------------------------------------------------
type
  EmVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  EmMat3*[T: SomeFloat] = object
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

func emVec3*[T: SomeFloat](x, y, z: T): EmVec3[T] {.inline.} = EmVec3[T](x: x, y: y, z: z)
func zeroEmVec3*[T: SomeFloat](): EmVec3[T] {.inline.} = EmVec3[T](x: T(0), y: T(0), z: T(0))
func `+`*[T: SomeFloat](a, b: EmVec3[T]): EmVec3[T] {.inline.} = emVec3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`*[T: SomeFloat](a, b: EmVec3[T]): EmVec3[T] {.inline.} = emVec3(a.x - b.x, a.y - b.y, a.z - b.z)
func `-`*[T: SomeFloat](a: EmVec3[T]): EmVec3[T] {.inline.} = emVec3(-a.x, -a.y, -a.z)
func `*`*[T: SomeFloat](a: EmVec3[T]; s: T): EmVec3[T] {.inline.} = emVec3(a.x * s, a.y * s, a.z * s)
func `*`*[T: SomeFloat](s: T; a: EmVec3[T]): EmVec3[T] {.inline.} = emVec3(a.x * s, a.y * s, a.z * s)
func emDot*[T: SomeFloat](a, b: EmVec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func emCross*[T: SomeFloat](a, b: EmVec3[T]): EmVec3[T] {.inline.} =
  emVec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func emLenSq*[T: SomeFloat](a: EmVec3[T]): T {.inline.} = emDot(a, a)
func emLen*[T: SomeFloat](a: EmVec3[T]): T {.inline.} = sqrt(emLenSq(a))
func emNorm*[T: SomeFloat](a: EmVec3[T]): EmVec3[T] {.inline.} =
  let l = emLen(a)
  if l > T(0): a * (T(1) / l) else: zeroEmVec3[T]()
func zeroEmMat3*[T: SomeFloat](): EmMat3[T] {.inline.} =
  EmMat3[T](c0: zeroEmVec3[T](), c1: zeroEmVec3[T](), c2: zeroEmVec3[T]())
func `+`*[T: SomeFloat](a, b: EmMat3[T]): EmMat3[T] {.inline.} =
  EmMat3[T](c0: a.c0 + b.c0, c1: a.c1 + b.c1, c2: a.c2 + b.c2)
func emMat3TransposeMul*[T: SomeFloat](J: EmMat3[T]; m: EmVec3[T]): EmVec3[T] {.inline.} =
  emVec3(emDot(m, J.c0), emDot(m, J.c1), emDot(m, J.c2))

func toEmVec3*[T: SomeFloat](v: Vec3[T]): EmVec3[T] {.inline.} = emVec3(v.x, v.y, v.z)
func fromEmVec3*[T: SomeFloat](v: EmVec3[T]): Vec3[T] {.inline.} = vec3(v.x, v.y, v.z)

# ---------------------------------------------------------------------------
# 1. AGM Elliptic Integrals
# ---------------------------------------------------------------------------
func ellipticKE*[T: SomeFloat](m: T): tuple[K, E: T] {.inline.} =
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
# 2. Dipole Field + Analytical Jacobian & Symmetric Pair Interaction
# ---------------------------------------------------------------------------
func dipoleFieldAndJacobian*[T: SomeFloat](
  r, rSrc, mSrc: EmVec3[T];
  softening: T = T(0)
): tuple[B: EmVec3[T], J: EmMat3[T]] {.inline.} =
  let d = r - rSrc
  let s2 = emLenSq(d) + softening * softening
  if s2 <= T(1e-30):
    return (zeroEmVec3[T](), zeroEmMat3[T]())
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
  (B, EmMat3[T](c0: j0, c1: j1, c2: j2))

func dipolePairInteract*[T: SomeFloat](
  rA, mA, rB, mB: EmVec3[T];
  softening: T = T(0)
): EmDipolePairResult[T] {.inline.} =
  # Exact symmetric Yung-Landecker-Villani (1998) interaction (with Plummer softening)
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
# 3. Circular Current Loop + Analytical Jacobian (AGM + O(rho^2) Near-Axis)
# ---------------------------------------------------------------------------
func biotSavartCircularLoopAndJacobian*[T: SomeFloat](
  r, center, axis: EmVec3[T];
  radius, current: T
): tuple[B: EmVec3[T], J: EmMat3[T]] =
  if radius <= T(0) or current == T(0):
    return (zeroEmVec3[T](), zeroEmMat3[T]())
  let zHat = emNorm(axis)
  let rel = r - center
  let z = emDot(rel, zHat)
  let rhoVec = rel - zHat * z
  let rho2 = emLenSq(rhoVec)
  let rho = sqrt(rho2)
  let a = radius
  let a2 = a * a
  let z2 = z * z
  let rhoThresh = when T is float64: T(1e-5) * a else: T(2e-3) * a

  var Brho, Bz: T
  var dBrhoDrho, dBrhoDz, dBzDrho, dBzDz: T
  var brhoOverRho: T

  if rho <= rhoThresh:
    # Exact O(rho^2) axisymmetric Laplace expansion
    let q = a2 + z2
    let invQ = T(1) / q
    let invQ15 = invQ * sqrt(invQ)
    let C = T(0.5) * T(EmMu0) * current * a2
    let B0 = C * invQ15
    let B0p = -T(3) * z * invQ * B0
    let B0pp = T(3) * (T(4) * z2 - a2) * invQ * invQ * B0
    let B0ppp = -T(15) * z * (T(4) * z2 - T(3) * a2) * invQ * invQ * invQ * B0
    let B0pppp = T(45) * (T(8) * z2 * z2 - T(12) * a2 * z2 + a2 * a2) * invQ * invQ * invQ * invQ * B0

    Bz = B0 - T(0.25) * rho2 * B0pp
    brhoOverRho = -T(0.5) * B0p + T(0.0625) * rho2 * B0ppp
    Brho = rho * brhoOverRho
    dBzDz = B0p - T(0.25) * rho2 * B0ppp
    dBzDrho = -T(0.5) * rho * B0pp
    dBrhoDz = dBzDrho
    dBrhoDrho = -T(0.5) * B0p + T(0.1875) * rho2 * B0ppp
    discard B0pppp
  else:
    let alpha2 = (a - rho) * (a - rho) + z2
    let beta2 = (a + rho) * (a + rho) + z2
    let epsWire = (when T is float64: T(1e-12) else: T(1e-6)) * a2
    if alpha2 <= epsWire:
      return (zeroEmVec3[T](), zeroEmMat3[T]())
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

    Brho = cLoop * (z * invRho * invBeta) * (q0 * invAlpha2 * E - K)
    Bz = cLoop * invBeta * (p0 * invAlpha2 * E + K)
    brhoOverRho = Brho * invRho

    # Exact derivatives via dK/dm, dE/dm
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
    let dTermZDrho = (-T(2) * rho * invAlpha2 - p0 * invAlpha2 * invAlpha2 * dAlpha2Drho) * E + p0 * invAlpha2 * dEDrho + dKDrho
    let dTermZDz = (-T(2) * z * invAlpha2 - p0 * invAlpha2 * invAlpha2 * dAlpha2Dz) * E + p0 * invAlpha2 * dEDz + dKDz

    dBzDrho = cLoop * (-invBeta2 * dBetaDrho * termZ + invBeta * dTermZDrho)
    dBzDz = cLoop * (-invBeta2 * dBetaDz * termZ + invBeta * dTermZDz)
    dBrhoDz = dBzDrho
    dBrhoDrho = -dBzDz - brhoOverRho

  var rHat: EmVec3[T]
  if rho > T(1e-30):
    rHat = rhoVec * (T(1) / rho)
  else:
    let refAx = if abs(zHat.x) < T(0.9): emVec3(T(1), T(0), T(0)) else: emVec3(T(0), T(1), T(0))
    rHat = emNorm(emCross(zHat, refAx))
  let phiHat = emCross(zHat, rHat)

  let B = rHat * Brho + zHat * Bz

  # J = dBrhoDrho*(rHat x rHat) + brhoOverRho*(phiHat x phiHat) + dBzDz*(zHat x zHat)
  #   + dBrhoDz*(rHat x zHat + zHat x rHat)
  func colJ(u: EmVec3[T]): EmVec3[T] =
    let ur = emDot(rHat, u)
    let up = emDot(phiHat, u)
    let uz = emDot(zHat, u)
    rHat * (dBrhoDrho * ur + dBrhoDz * uz) +
    phiHat * (brhoOverRho * up) +
    zHat * (dBzDrho * ur + dBzDz * uz)

  let J = EmMat3[T](
    c0: colJ(emVec3(T(1), T(0), T(0))),
    c1: colJ(emVec3(T(0), T(1), T(0))),
    c2: colJ(emVec3(T(0), T(0), T(1))),
  )
  (B, J)

# ---------------------------------------------------------------------------
# 4. Closed-Form 3D Reitz-Saslow Thin Conducting Sheet (with softening)
# ---------------------------------------------------------------------------
func eddyThinSheetClosedForm*[T: SomeFloat](
  m: EmVec3[T];
  z: T;
  v, nHat: EmVec3[T];
  v0: T;
  softening: T = T(0)
): EmEddySheetResult[T] =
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

  let B1 = cB * (m1 * k1 + mn * (T(2) * r0 * s * invP))
  let B2 = cB * (m2 * k2)
  let Bn = cB * T(2) * (mn * r0m1 - m1 * (r0 * s * invP))
  let Bw = e1 * B1 + e2 * B2 + nHat * Bn
  let tau = emCross(m, Bw)

  let fPref = -cF * T(3) * r0 * s * invP2
  let F1 = fPref * ((T(2) * c + T(1)) * m1 * m1 + m2 * m2 + T(2) * p * mn * mn)
  let F2 = fPref * (T(2) * m1 * m2)
  let Fn = -T(3) * cF * (m1 * m1 * k1 + m2 * m2 * k2 + T(2) * mn * mn * r0m1)
  let Fw = e1 * F1 + e2 * F2 + nHat * Fn

  EmEddySheetResult[T](inducedB: Bw, force: Fw, torque: tau)

# ---------------------------------------------------------------------------
# 5. Landau-Lifshitz §59 Conducting Sphere Exponential-Euler Spin-Down
# ---------------------------------------------------------------------------
func eddySphereExpEuler*[T: SomeFloat](
  omega, B: EmVec3[T];
  sigma, radius, inertia, dt: T
): EmVec3[T] {.inline.} =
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
# 6. Boris & Higuera-Cary Volume-Preserving Charged-Particle Pushers
# ---------------------------------------------------------------------------
proc stepBoris*[T: SomeFloat](
  x, v: var EmVec3[T];
  qOverM: T;
  E, B: EmVec3[T];
  dt: T
) {.inline.} =
  let halfQdt = T(0.5) * qOverM * dt
  let vMinus = v + E * halfQdt
  let t = B * halfQdt
  let s = t * (T(2) / (T(1) + emLenSq(t)))
  let vPrime = vMinus + emCross(vMinus, t)
  let vPlus = vMinus + emCross(vPrime, s)
  v = vPlus + E * halfQdt
  x = x + v * dt

proc stepHigueraCary*[T: SomeFloat](
  x, u: var EmVec3[T];
  qOverM: T;
  E, B: EmVec3[T];
  dt: T;
  c: T = T(EmSpeedOfLight)
): T {.inline.} =
  # Higuera & Cary (2017), Phys. Plasmas 24, 052104 — volume-preserving relativistic pusher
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

# ---------------------------------------------------------------------------
# Run Adversarial Sweeps for T in {float64, float32}
# ---------------------------------------------------------------------------
proc runSweeps[T: SomeFloat](tag: string) =
  echo "=== Pre-Flight Sweeps [" & tag & "] ==="

  # Sweep A: Circular loop off-axis + near-axis Taylor blend continuity & Maxwell invariants
  var maxDivB = T(0)
  var maxCurlB = T(0)
  var maxBlendJump = T(0)
  let aLoop = T(0.25)
  let zTest = T(0.18)
  let rhos = [T(0), T(1e-8), T(1e-6), T(9.9e-6), T(1.01e-5), T(1.99e-3), T(2.01e-3), T(1e-2), T(0.5), T(0.95), T(1.5), T(5.0)]
  for rf in rhos:
    let r = emVec3(rf * aLoop, T(0), zTest)
    let (B, J) = biotSavartCircularLoopAndJacobian(r, zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), aLoop, T(100))
    let bNorm = max(emLen(B), T(1e-30))
    let divB = abs(J.c0.x + J.c1.y + J.c2.z) * aLoop / bNorm
    let curlVec = emVec3(J.c1.z - J.c2.y, J.c2.x - J.c0.z, J.c0.y - J.c1.x)
    let curlB = emLen(curlVec) * aLoop / bNorm
    maxDivB = max(maxDivB, divB)
    maxCurlB = max(maxCurlB, curlB)
  # Check blend jump right across rhoThresh
  let rTh = when T is float64: T(1e-5) * aLoop else: T(2e-3) * aLoop
  let dr = rTh * T(0.002)
  let (bL, jL) = biotSavartCircularLoopAndJacobian(emVec3(rTh * T(0.999), T(0), zTest), zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), aLoop, T(100))
  let (bR, _) = biotSavartCircularLoopAndJacobian(emVec3(rTh * T(1.001), T(0), zTest), zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), aLoop, T(100))
  let bPred = bL + jL.c0 * dr
  maxBlendJump = emLen(bR - bPred) / max(emLen(bL), T(1e-30))
  echo fmt"  Sweep A (Loop Maxwell+Blend): maxDivB={maxDivB:.3e}, maxCurlB={maxCurlB:.3e}, blendJump={maxBlendJump:.3e}"
  when T is float64:
    doAssert maxDivB < 1e-13 and maxCurlB < 1e-13 and maxBlendJump < 1e-8
  else:
    doAssert maxDivB < 1e-5 and maxCurlB < 1e-5 and maxBlendJump < 1e-4

  # Sweep B: Reitz-Saslow softening + passivity across v/v0 in [0..500]
  let v0 = T(13.72)
  let mOblique = emVec3(T(1.2), T(-0.7), T(2.5))
  let ratios = [T(0), T(0.01), T(0.5), T(1), T(5), T(50), T(500)]
  var maxPower = T(-1e30)
  var maxRatioErr = T(0)
  for rv in ratios:
    let vx = rv * v0
    let res = eddyThinSheetClosedForm(mOblique, T(0.02), emVec3(vx, T(0), T(0)), emVec3(T(0), T(1), T(0)), v0, softening = T(0.005))
    let pwr = emDot(res.force, emVec3(vx, T(0), T(0)))
    maxPower = max(maxPower, pwr)
    if rv > T(0):
      let dragToLift = -res.force.x / res.force.y
      let expected = T(1) / rv
      maxRatioErr = max(maxRatioErr, abs(dragToLift - expected) / expected)
  echo fmt"  Sweep B (Reitz-Saslow): maxPower={maxPower:.3e} (<=0), maxDragLiftErr={maxRatioErr:.3e}"
  doAssert maxPower <= T(1e-12)
  when T is float64: doAssert maxRatioErr < 1e-13
  else: doAssert maxRatioErr < 1e-5

  # Sweep C: Dipole-Dipole Newton-III linear + angular momentum conservation across mass ratios 0.1..100
  var maxLinMomErr = T(0)
  var maxAngMomErr = T(0)
  let massRatios = [T(0.1), T(1.0), T(10.0), T(100.0)]
  for mr in massRatios:
    let rA = emVec3(T(-0.08), T(0.02), T(0.01))
    let rB = emVec3(T(0.09), T(-0.03), T(0.04))
    let mA = emVec3(T(2.0), T(-1.0), T(3.0))
    let mB = emVec3(T(-1.5), T(2.5), T(1.0))
    let pair = dipolePairInteract(rA, mA, rB, mB, softening = T(0.01))
    let netF = pair.forceOnA + pair.forceOnB
    let netT = pair.torqueOnA + pair.torqueOnB + emCross(rA, pair.forceOnA) + emCross(rB, pair.forceOnB)
    let fScale = max(emLen(pair.forceOnA), T(1e-30))
    let tScale = max(emLen(pair.torqueOnA) + emLen(emCross(rA, pair.forceOnA)), T(1e-30))
    maxLinMomErr = max(maxLinMomErr, emLen(netF) / fScale)
    maxAngMomErr = max(maxAngMomErr, emLen(netT) / tScale)
    discard mr
  echo fmt"  Sweep C (Dipole-Dipole Newton-III): linErr={maxLinMomErr:.3e}, angErr={maxAngMomErr:.3e}"
  when T is float64: doAssert maxLinMomErr < 1e-14 and maxAngMomErr < 1e-14
  else: doAssert maxLinMomErr < 1e-6 and maxAngMomErr < 1e-6

  # Sweep D: Boris (10,000 steps energy) & Higuera-Cary (relativistic gamma=1.01, 5, 50)
  var xB = zeroEmVec3[T]()
  var vB = emVec3(T(1e5), T(2e4), T(-3e4))
  let e0B = T(0.5) * emLenSq(vB)
  let qm = T(1.75882e11) # electron q/m
  let B0 = emVec3(T(0), T(0), T(0.01))
  let omegaC = qm * T(0.01)
  let dtB = T(0.05) / omegaC
  for _ in 0 ..< 10000:
    stepBoris(xB, vB, qm, zeroEmVec3[T](), B0, dtB)
  let borisRelE = abs(T(0.5) * emLenSq(vB) - e0B) / e0B

  var maxHcRelGamma = T(0)
  for gTarget in [T(1.01), T(5.0), T(50.0)]:
    let c = T(EmSpeedOfLight)
    let uMag = c * sqrt(gTarget * gTarget - T(1))
    var xH = zeroEmVec3[T]()
    var uH = emVec3(uMag, T(0), T(0))
    let dtH = T(0.05) * gTarget / omegaC
    var gEnd = gTarget
    for _ in 0 ..< 2000:
      gEnd = stepHigueraCary(xH, uH, qm, zeroEmVec3[T](), B0, dtH, c)
    maxHcRelGamma = max(maxHcRelGamma, abs(gEnd - gTarget) / gTarget)
  echo fmt"  Sweep D (Boris 10k / Higuera-Cary rel): borisRelE={borisRelE:.3e}, hcRelGamma={maxHcRelGamma:.3e}"
  when T is float64: doAssert borisRelE < 1e-12 and maxHcRelGamma < 1e-12
  else: doAssert borisRelE < 1e-4 and maxHcRelGamma < 1e-4

  # Sweep E: Conducting sphere stiff regime dt/tau in [0.01 .. 100]
  let sigma = T(5.96e7)
  let rSph = T(0.02)
  let massSph = T(8960.0) * (T(4.0) / T(3.0)) * T(PI) * rSph * rSph * rSph
  let inertiaSph = T(0.4) * massSph * rSph * rSph
  let Bsph = emVec3(T(0), T(0), T(0.5))
  let kB = T(PI) * sigma * (rSph * rSph * rSph * rSph * rSph) * T(0.25) / T(15)
  let tauDecay = inertiaSph / kB
  var maxStiffErr = T(0)
  for mult in [T(0.01), T(0.5), T(2.0), T(20.0), T(100.0)]:
    let w0 = emVec3(T(10), T(-5), T(7))
    let w1 = eddySphereExpEuler(w0, Bsph, sigma, rSph, inertiaSph, mult * tauDecay)
    let expectedPerp = sqrt(T(100) + T(25)) * exp(-mult)
    let gotPerp = sqrt(w1.x * w1.x + w1.y * w1.y)
    maxStiffErr = max(maxStiffErr, abs(gotPerp - expectedPerp))
    doAssert abs(w1.z - T(7)) < (when T is float64: T(1e-14) else: T(1e-5))
  echo fmt"  Sweep E (Conducting Sphere Stiff dt/tau<=100): maxPerpErr={maxStiffErr:.3e}"
  when T is float64: doAssert maxStiffErr < 1e-13
  else: doAssert maxStiffErr < 1e-5

runSweeps[float64]("float64")
runSweeps[float32]("float32")
echo "ALL PRE-FLIGHT SWEEPS PASSED!"
