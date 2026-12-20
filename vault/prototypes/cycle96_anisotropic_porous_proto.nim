## Cycle 96 (Slot 0) Research Prototype:
## Anisotropic Porous Media (SPD Tensor Permeability K) & Deformable Porosity Feedback K(J)

import std/[math, strformat]

type
  Vec3[T: SomeFloat] = object
    x, y, z: T

  Mat3[T: SomeFloat] = object
    c0, c1, c2: Vec3[T]

  SymMat3[T: SomeFloat] = object
    xx, xy, xz, yy, yz, zz: T

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `-`[T: SomeFloat](a: Vec3[T]): Vec3[T] {.inline.} = v3(-a.x, -a.y, -a.z)
func `*`[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func `*`[T: SomeFloat](s: T; a: Vec3[T]): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: Vec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func lengthSq[T: SomeFloat](a: Vec3[T]): T {.inline.} = dot(a, a)
func length[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(lengthSq(a))

func symDiag[T: SomeFloat](d0, d1, d2: T): SymMat3[T] {.inline.} =
  SymMat3[T](xx: d0, xy: T(0), xz: T(0), yy: d1, yz: T(0), zz: d2)

func symIdentity[T: SomeFloat](s: T = T(1)): SymMat3[T] {.inline.} = symDiag(s, s, s)

func `+`[T: SomeFloat](a, b: SymMat3[T]): SymMat3[T] {.inline.} =
  SymMat3[T](xx: a.xx + b.xx, xy: a.xy + b.xy, xz: a.xz + b.xz,
             yy: a.yy + b.yy, yz: a.yz + b.yz, zz: a.zz + b.zz)

func `*`[T: SomeFloat](a: SymMat3[T]; s: T): SymMat3[T] {.inline.} =
  SymMat3[T](xx: a.xx * s, xy: a.xy * s, xz: a.xz * s,
             yy: a.yy * s, yz: a.yz * s, zz: a.zz * s)

func `*`[T: SomeFloat](a: SymMat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  v3(a.xx * v.x + a.xy * v.y + a.xz * v.z,
     a.xy * v.x + a.yy * v.y + a.yz * v.z,
     a.xz * v.x + a.yz * v.y + a.zz * v.z)

func symOuter[T: SomeFloat](v: Vec3[T]; s: T = T(1)): SymMat3[T] {.inline.} =
  SymMat3[T](xx: s * v.x * v.x, xy: s * v.x * v.y, xz: s * v.x * v.z,
             yy: s * v.y * v.y, yz: s * v.y * v.z, zz: s * v.z * v.z)

func quadForm[T: SomeFloat](a: SymMat3[T]; v: Vec3[T]): T {.inline.} =
  dot(v, a * v)

func `*`[T: SomeFloat](m: Mat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  m.c0 * v.x + m.c1 * v.y + m.c2 * v.z

func det[T: SomeFloat](m: Mat3[T]): T {.inline.} =
  dot(m.c0, cross(m.c1, m.c2))

func transpose[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](
    c0: v3(m.c0.x, m.c1.x, m.c2.x),
    c1: v3(m.c0.y, m.c1.y, m.c2.y),
    c2: v3(m.c0.z, m.c1.z, m.c2.z),
  )

func invMat3[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  let a0 = cross(m.c1, m.c2)
  let a1 = cross(m.c2, m.c0)
  let a2 = cross(m.c0, m.c1)
  let d = dot(m.c0, a0)
  let invD = T(1) / d
  transpose(Mat3[T](c0: a0 * invD, c1: a1 * invD, c2: a2 * invD))

func rotZ[T: SomeFloat](ang: T): Mat3[T] =
  let c = cos(ang); let s = sin(ang)
  Mat3[T](c0: v3(c, s, T(0)), c1: v3(-s, c, T(0)), c2: v3(T(0), T(0), T(1)))

func rotY[T: SomeFloat](ang: T): Mat3[T] =
  let c = cos(ang); let s = sin(ang)
  Mat3[T](c0: v3(c, T(0), -s), c1: v3(T(0), T(1), T(0)), c2: v3(s, T(0), c))

func rotX[T: SomeFloat](ang: T): Mat3[T] =
  let c = cos(ang); let s = sin(ang)
  Mat3[T](c0: v3(T(1), T(0), T(0)), c1: v3(T(0), c, s), c2: v3(T(0), -s, c))

func `*`[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](c0: a * b.c0, c1: a * b.c1, c2: a * b.c2)

func congruenceDiag[T: SomeFloat](q: Mat3[T]; d0, d1, d2: T): SymMat3[T] {.inline.} =
  symOuter(q.c0, d0) + symOuter(q.c1, d1) + symOuter(q.c2, d2)

func congruenceSym[T: SomeFloat](a: Mat3[T]; s: SymMat3[T]): SymMat3[T] {.inline.} =
  let r0 = v3(a.c0.x, a.c1.x, a.c2.x)
  let r1 = v3(a.c0.y, a.c1.y, a.c2.y)
  let r2 = v3(a.c0.z, a.c1.z, a.c2.z)
  let sr0 = s * r0
  let sr1 = s * r1
  let sr2 = s * r2
  SymMat3[T](
    xx: dot(r0, sr0), xy: dot(r0, sr1), xz: dot(r0, sr2),
    yy: dot(r1, sr1), yz: dot(r1, sr2), zz: dot(r2, sr2),
  )

func solveSpd3[T: SomeFloat](a: SymMat3[T]; b: Vec3[T]): Vec3[T] {.inline.} =
  let l00 = sqrt(max(a.xx, T(1e-30)))
  let inv00 = T(1) / l00
  let l10 = a.xy * inv00
  let l20 = a.xz * inv00
  let l11 = sqrt(max(a.yy - l10 * l10, T(1e-30)))
  let inv11 = T(1) / l11
  let l21 = (a.yz - l20 * l10) * inv11
  let l22 = sqrt(max(a.zz - l20 * l20 - l21 * l21, T(1e-30)))
  let y0 = b.x * inv00
  let y1 = (b.y - l10 * y0) * inv11
  let y2 = (b.z - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) * inv11
  let x0 = (y0 - l10 * x1 - l20 * x2) * inv00
  v3(x0, x1, x2)

func invSpd3[T: SomeFloat](a: SymMat3[T]): SymMat3[T] {.inline.} =
  let c0 = solveSpd3(a, v3(T(1), T(0), T(0)))
  let c1 = solveSpd3(a, v3(T(0), T(1), T(0)))
  let c2 = solveSpd3(a, v3(T(0), T(0), T(1)))
  SymMat3[T](
    xx: c0.x, xy: T(0.5) * (c0.y + c1.x), xz: T(0.5) * (c0.z + c2.x),
    yy: c1.y, yz: T(0.5) * (c1.z + c2.y), zz: c2.z,
  )

func rigidEffInvMassTensor[T: SomeFloat](
  invMi, scaleN, invMB: T; invIB: SymMat3[T]; r: Vec3[T]
): SymMat3[T] {.inline.} =
  let c0 = cross(v3(T(1), T(0), T(0)), r)
  let c1 = cross(v3(T(0), T(1), T(0)), r)
  let c2 = cross(v3(T(0), T(0), T(1)), r)
  let ic0 = invIB * c0
  let ic1 = invIB * c1
  let ic2 = invIB * c2
  let d = invMi + scaleN * invMB
  SymMat3[T](
    xx: d + scaleN * dot(c0, ic0),
    xy: scaleN * dot(c0, ic1),
    xz: scaleN * dot(c0, ic2),
    yy: d + scaleN * dot(c1, ic1),
    yz: scaleN * dot(c1, ic2),
    zz: d + scaleN * dot(c2, ic2),
  )

func solveAnisoDarcyForchheimerCoupled64(
  u0: Vec3[float64];
  wEff: SymMat3[float64];
  mFluid, dt: float64;
  alphaD: SymMat3[float64];
  gForch: SymMat3[float64];
  cF: float64;
  maxIter: int = 16;
): tuple[u1: Vec3[float64], impFluid: Vec3[float64], iters: int, resNorm: float64] =
  if lengthSq(u0) <= 1e-40 or dt <= 0.0:
    return (u0, v3(0.0, 0.0, 0.0), 0, 0.0)
  let mEff = invSpd3(wEff)
  let rhs = mEff * u0
  let aLin = mEff + alphaD * (dt * mFluid)
  var u = solveSpd3(aLin, rhs)
  if cF <= 0.0:
    return (u, mEff * (u - u0), 0, 0.0)
  let dtMcF = dt * mFluid * cF
  # Exact 1D Citardauq ray minimization along linear Darcy direction u_lin:
  let pRay = dot(u, rhs)
  let qG = max(quadForm(gForch, u), 0.0)
  let qRay = dtMcF * qG * sqrt(qG)
  if pRay > 1e-30 and qRay > 0.0:
    let tStar = 2.0 / (1.0 + sqrt(1.0 + 4.0 * (qRay / pRay)))
    u = u * tStar
  let rhsNorm = max(length(rhs), 1e-30)
  const tol = 1e-13
  var iters = 0
  var relRes = 0.0
  for it in 1 .. maxIter:
    iters = it
    let gu = gForch * u
    let q = max(dot(u, gu), 0.0)
    let sG = sqrt(q)
    let grad = aLin * u + gu * (dtMcF * sG) - rhs
    relRes = length(grad) / rhsNorm
    if relRes <= tol:
      break
    var hMat = aLin + gForch * (dtMcF * sG)
    if sG > 1e-24:
      hMat = hMat + symOuter(gu, dtMcF / sG)
    let step = solveSpd3(hMat, grad)
    let phi0 = 0.5 * quadForm(aLin, u) + (dtMcF / 3.0) * q * sG - dot(u, rhs)
    var alpha = 1.0
    var accepted = false
    for _ in 0 ..< 8:
      let uCand = u - step * alpha
      let qC = max(quadForm(gForch, uCand), 0.0)
      let phiC = 0.5 * quadForm(aLin, uCand) + (dtMcF / 3.0) * qC * sqrt(qC) - dot(uCand, rhs)
      if phiC <= phi0 + 1e-15 * abs(phi0):
        u = uCand
        accepted = true
        break
      alpha = alpha * 0.5
    if not accepted:
      break
  (u, mEff * (u - u0), iters, relRes)

func toV64[T: SomeFloat](v: Vec3[T]): Vec3[float64] {.inline.} =
  v3(float64(v.x), float64(v.y), float64(v.z))
func toS64[T: SomeFloat](s: SymMat3[T]): SymMat3[float64] {.inline.} =
  SymMat3[float64](xx: float64(s.xx), xy: float64(s.xy), xz: float64(s.xz),
                   yy: float64(s.yy), yz: float64(s.yz), zz: float64(s.zz))

func solveAnisoDarcyForchheimerCoupled[T: SomeFloat](
  u0: Vec3[T];
  wEff: SymMat3[T];
  mFluid, dt: T;
  alphaD: SymMat3[T];
  gForch: SymMat3[T];
  cF: T;
  maxIter: int = 16;
): tuple[u1: Vec3[T], impFluid: Vec3[T], iters: int, resNorm: T] =
  let (u1d, impd, iters, resd) = solveAnisoDarcyForchheimerCoupled64(
    toV64(u0), toS64(wEff), float64(mFluid), float64(dt), toS64(alphaD), toS64(gForch), float64(cF), maxIter)
  (v3(T(u1d.x), T(u1d.y), T(u1d.z)), v3(T(impd.x), T(impd.y), T(impd.z)), iters, T(resd))

func solveIsotropicCitardauq[T: SomeFloat](u: Vec3[T]; dt, alphaD, betaF, sWeight: T): Vec3[T] =
  let s0 = length(u)
  if s0 <= T(1e-24) or dt <= T(0): return u
  let a = T(1) + dt * alphaD * sWeight
  let b = dt * betaF * sWeight
  if b <= T(0): return u * (T(1) / a)
  let s1 = (T(2) * s0) / (a + sqrt(a * a + T(4) * b * s0))
  u * (s1 / s0)

func kozenyCarmanRatio[T: SomeFloat](jRaw, phi0: T; phiMin: T = T(1e-2)): tuple[phi, kRatio: T, clamped: bool] =
  let jMinPhys = (T(1) - phi0) / (T(1) - phiMin)
  let clamped = jRaw <= jMinPhys
  let jEff = max(jRaw, jMinPhys)
  let phi = clamp(T(1) - (T(1) - phi0) / jEff, phiMin, T(0.9999))
  let rPhi = phi / phi0
  let rSol = (T(1) - phi0) / (T(1) - phi)
  let kRatio = rPhi * rPhi * rPhi * rSol * rSol
  (phi, kRatio, clamped)

func holmesMowRatio[T: SomeFloat](jRaw, phi0, kappa, mExp: T; phiMin: T = T(1e-2)): tuple[phi, kRatio: T, clamped: bool] =
  let jMinPhys = (T(1) - phi0) / (T(1) - phiMin)
  let clamped = jRaw <= jMinPhys
  let jEff = max(jRaw, jMinPhys)
  let phi = clamp(T(1) - (T(1) - phi0) / jEff, phiMin, T(0.9999))
  let base = max((jEff - (T(1) - phi0)) / phi0, T(1e-12))
  let kRatio = pow(base, kappa) * exp(T(0.5) * mExp * (jEff * jEff - T(1)))
  (phi, kRatio, clamped)

proc jacobiSymEigen3[T: SomeFloat](aIn: SymMat3[T]): tuple[vals: array[3, T], vecs: Mat3[T]] =
  var a: array[3, array[3, T]] = [
    [aIn.xx, aIn.xy, aIn.xz],
    [aIn.xy, aIn.yy, aIn.yz],
    [aIn.xz, aIn.yz, aIn.zz],
  ]
  var v: array[3, array[3, T]] = [
    [T(1), T(0), T(0)],
    [T(0), T(1), T(0)],
    [T(0), T(0), T(1)],
  ]
  const pairs = [(0, 1), (0, 2), (1, 2)]
  for _ in 0 ..< 12:
    for (p, q) in pairs:
      let apq = a[p][q]
      if abs(apq) <= T(1e-30): continue
      let tau = (a[q][q] - a[p][p]) / (T(2) * apq)
      let t = if tau >= T(0): T(1) / (tau + sqrt(T(1) + tau * tau))
              else: -T(1) / (-tau + sqrt(T(1) + tau * tau))
      let c = T(1) / sqrt(T(1) + t * t)
      let s = t * c
      let app = a[p][p] - t * apq
      let aqq = a[q][q] + t * apq
      a[p][p] = app; a[q][q] = aqq; a[p][q] = T(0); a[q][p] = T(0)
      let r = 3 - p - q
      let arp = a[r][p]; let arq = a[r][q]
      a[r][p] = c * arp - s * arq; a[p][r] = a[r][p]
      a[r][q] = s * arp + c * arq; a[q][r] = a[r][q]
      for k in 0 ..< 3:
        let vkp = v[k][p]; let vkq = v[k][q]
        v[k][p] = c * vkp - s * vkq
        v[k][q] = s * vkp + c * vkq
  ([a[0][0], a[1][1], a[2][2]],
   Mat3[T](c0: v3(v[0][0], v[1][0], v[2][0]),
           c1: v3(v[0][1], v[1][1], v[2][1]),
           c2: v3(v[0][2], v[1][2], v[2][2])))

proc runAll[T: SomeFloat](label: string) =
  echo "============================================================"
  echo &"Precision: {label}"
  echo "============================================================"

  # --- E1: Anisotropic Darcy Channeling / Refraction & SO(3) Invariance ---
  block:
    let mu = T(1e-3)
    let rho0 = T(1000)
    let gradP = v3(T(-1000), T(0), T(0))
    let theta = T(PI) / T(6)
    let qZ = rotZ(theta)
    let k1 = T(1e-6)
    echo "[E1] Anisotropic Darcy Channeling (theta=30 deg):"
    for ratio in [1.0, 10.0, 100.0, 1000.0]:
      let k2 = k1 / T(ratio)
      let k3 = k2
      let kMat = congruenceDiag(qZ, k1, k2, k3)
      let alphaD = congruenceDiag(qZ, mu / (rho0 * k1), mu / (rho0 * k2), mu / (rho0 * k3))
      let uExact = kMat * (gradP * (-T(1) / mu))
      let alphaExact = arctan2(uExact.y, uExact.x) * T(180) / T(PI)
      var u = v3(T(0), T(0), T(0))
      let dt = T(0.1)
      let fAccel = gradP * (-T(1) / rho0)
      let wStatic = symIdentity(T(1))
      let zeroSym = symDiag(T(0), T(0), T(0))
      for _ in 0 ..< 400:
        let uPred = u + fAccel * dt
        let (uNew, _, _, _) = solveAnisoDarcyForchheimerCoupled(uPred, wStatic, T(1), dt, alphaD, zeroSym, T(0))
        u = uNew
      let relErr = length(u - uExact) / max(length(uExact), T(1e-30))
      let rArb = rotX(T(0.7)) * rotY(T(1.1)) * rotZ(T(0.4))
      let qRot = rArb * qZ
      let alphaRot = congruenceDiag(qRot, mu / (rho0 * k1), mu / (rho0 * k2), mu / (rho0 * k3))
      let u0Base = v3(T(2.5), T(-1.3), T(0.8))
      let (uBase1, _, _, _) = solveAnisoDarcyForchheimerCoupled(u0Base, wStatic, T(1), T(0.01), alphaD, zeroSym, T(0))
      let (uRot1, _, _, _) = solveAnisoDarcyForchheimerCoupled(rArb * u0Base, wStatic, T(1), T(0.01), alphaRot, zeroSym, T(0))
      let invErr = length(uRot1 - rArb * uBase1) / length(uBase1)
      echo &"  k1/k2={ratio:6.1f}  defl={alphaExact:6.2f} deg  steadyRelErr={relErr:.3e}  SO3_invErr={invErr:.3e}"

  # --- E2: Coupled 3x3 Newton-Cholesky Knupp-Lage Darcy-Forchheimer ---
  block:
    echo "[E2] Coupled 3x3 Newton-Cholesky (Knupp-Lage 1995) Stress & Parity:"
    let mi = T(0.25)
    let invMi = T(1) / mi
    let mB = T(1.5)
    let invMB = T(1) / mB
    let invIB = symDiag(T(1)/T(0.4), T(1)/T(0.9), T(1)/T(1.7))
    let rArm = v3(T(0.3), T(-0.2), T(0.5))
    let wEff = rigidEffInvMassTensor(invMi, T(1), invMB, invIB, rArm)

    let kIso = T(2e-7)
    let mu = T(1e-3); let rho0 = T(1000); let cF = T(0.55); let dt = T(1.0/60.0)
    let u0 = v3(T(3.2), T(-1.7), T(2.1))
    let alphaIso = mu / (rho0 * kIso)
    let betaIso = cF / sqrt(kIso)
    let wScalar = symIdentity(invMi + invMB)
    let uCit = solveIsotropicCitardauq(u0, dt, alphaIso, betaIso, mi * (invMi + invMB))
    let (uNewt, _, itIso, resIso) = solveAnisoDarcyForchheimerCoupled(
      u0, wScalar, mi, dt, symIdentity(alphaIso), symIdentity(pow(kIso, -T(1)/T(3))), cF)
    let isoParityErr = length(uNewt - uCit) / length(uCit)
    echo &"  Isotropic parity vs Citardauq: relErr={isoParityErr:.3e}  iters={itIso}  res={resIso:.3e}"

    var maxIters = 0
    var maxRes = T(0)
    var maxMomErr = T(0)
    var maxAngErr = T(0)
    var maxDeltaE = T(-1e30)
    var nCases = 0
    let qMix = rotX(T(0.41)) * rotY(T(-0.73)) * rotZ(T(0.55))
    for k1 in [1e-4, 1e-7, 1e-10]:
      for aniso in [1.0, 10.0, 1e3, 1e6]:
        for cFv in [0.0, 0.55, 5.0]:
          for uMag in [1e-3, 1.0, 100.0]:
            inc nCases
            let k1T = T(k1); let k2T = T(k1 / aniso); let k3T = T(k1 / sqrt(aniso))
            let aD = congruenceDiag(qMix, mu / (rho0 * k1T), mu / (rho0 * k2T), mu / (rho0 * k3T))
            let gF = congruenceDiag(qMix, pow(k1T, -T(1)/T(3)), pow(k2T, -T(1)/T(3)), pow(k3T, -T(1)/T(3)))
            let vF0 = v3(T(0.6), T(-0.5), T(0.62)) * T(uMag)
            let vB0 = v3(T(-0.2), T(0.3), T(-0.1)) * T(uMag)
            let omB0 = v3(T(0.4), T(-0.3), T(0.2))
            let uInit = vF0 - (vB0 + cross(omB0, rArm))
            let (_, impF, it, res) = solveAnisoDarcyForchheimerCoupled(uInit, wEff, mi, dt, aD, gF, T(cFv))
            if it > maxIters: maxIters = it
            if res > maxRes: maxRes = res
            let impS = -impF
            let vF1 = vF0 + impF * invMi
            let vB1 = vB0 + impS * invMB
            let omB1 = omB0 + invIB * cross(rArm, impS)
            let p0 = vF0 * mi + vB0 * mB
            let p1 = vF1 * mi + vB1 * mB
            let momErr = length(p1 - p0) / max(length(p0), T(1))
            if momErr > maxMomErr: maxMomErr = momErr
            let iB = invSpd3(invIB)
            let l0 = cross(rArm, vF0 * mi) + iB * omB0
            let l1 = cross(rArm, vF1 * mi) + iB * omB1
            let angErr = length(l1 - l0) / max(length(l0), T(1))
            if angErr > maxAngErr: maxAngErr = angErr
            let e0 = T(0.5) * mi * lengthSq(vF0) + T(0.5) * mB * lengthSq(vB0) + T(0.5) * quadForm(iB, omB0)
            let e1 = T(0.5) * mi * lengthSq(vF1) + T(0.5) * mB * lengthSq(vB1) + T(0.5) * quadForm(iB, omB1)
            let dE = (e1 - e0) / max(e0, T(1e-30))
            if dE > maxDeltaE: maxDeltaE = dE
    echo &"  Stress ({nCases} cases): maxIters={maxIters} maxRes={maxRes:.3e} maxMomErr={maxMomErr:.3e} maxAngErr={maxAngErr:.3e} maxRelDeltaE={maxDeltaE:.3e}"

    echo "  Form A (Knupp-Lage) vs Form B (|u|*K^(-1/2)*u) at k1/k2=100, cF=0.55:"
    let kA1 = T(1e-6); let kA2 = T(1e-8)
    let gA = symDiag(pow(kA1, -T(1)/T(3)), pow(kA2, -T(1)/T(3)), pow(kA2, -T(1)/T(3)))
    let kHalfInv = symDiag(T(1)/sqrt(kA1), T(1)/sqrt(kA2), T(1)/sqrt(kA2))
    for deg in [0, 30, 45, 60, 90]:
      let rad = T(deg) * T(PI) / T(180)
      let uT = v3(cos(rad), sin(rad), T(0))
      let fA = (gA * uT) * (cF * sqrt(quadForm(gA, uT)))
      let fB = (kHalfInv * uT) * (cF * length(uT))
      let angA = arctan2(fA.y, fA.x) * T(180) / T(PI)
      let angB = arctan2(fB.y, fB.x) * T(180) / T(PI)
      echo &"    u_ang={deg:2d} deg: |fA|={length(fA):8.2f} (ang={angA:5.1f}d) vs |fB|={length(fB):8.2f} (ang={angB:5.1f}d)"

  # --- E3: Deformable Porosity Feedback K(J) & Push-Forward Comparison ---
  block:
    echo "[E3] Deformable Porosity Feedback K(J) (phi0=0.40, J_min_collapse=0.60):"
    let phi0 = T(0.40)
    for jv in [1.5, 1.0, 0.8, 0.65, 0.605, 0.55, -0.1]:
      let (phiKC, kKC, cKC) = kozenyCarmanRatio(T(jv), phi0, T(0.01))
      let (_, kHM, cHM) = holmesMowRatio(T(jv), phi0, T(2.0), T(1.5), T(0.01))
      echo &"  J={jv:6.3f} -> phi={phiKC:.4f}  K_KC/K0={kKC:.4e} (clamp={cKC})  K_HM/K0={kHM:.4e} (clamp={cHM})"

    let fUni = Mat3[T](c0: v3(T(1), T(0), T(0)), c1: v3(T(0), T(1), T(0)), c2: v3(T(0), T(0), T(0.7)))
    let jUni = det(fUni)
    let (_, kRatioUni, _) = kozenyCarmanRatio(jUni, T(0.50))
    let fHat = Mat3[T](c0: fUni.c0 * pow(jUni, -T(1)/T(3)),
                       c1: fUni.c1 * pow(jUni, -T(1)/T(3)),
                       c2: fUni.c2 * pow(jUni, -T(1)/T(3)))
    let kSpatial = congruenceSym(fHat, symIdentity(T(1))) * kRatioUni
    let kInvExact = congruenceSym(transpose(invMat3(fHat)), symIdentity(T(1))) * (T(1) / kRatioUni)
    let prod0 = kSpatial * (kInvExact * v3(T(1), T(0), T(0)))
    let prod2 = kSpatial * (kInvExact * v3(T(0), T(0), T(1)))
    echo &"  Uniaxial F=diag(1,1,0.7), phi0=0.50: J={jUni:.3f} f_KC={kRatioUni:.4f}"
    echo &"    K_spatial/K0 diag = ({kSpatial.xx:.4f}, {kSpatial.yy:.4f}, {kSpatial.zz:.4f})  (aniso ratio={kSpatial.xx/kSpatial.zz:.3f})"
    echo &"    |K*K^-1*e0 - e0|={length(prod0 - v3(T(1),T(0),T(0))):.3e}  |K*K^-1*e2 - e2|={length(prod2 - v3(T(0),T(0),T(1))):.3e}"

    let fShear = Mat3[T](c0: v3(T(1), T(0.35), T(0)), c1: v3(T(0.1), T(0.95), T(0.2)), c2: v3(T(-0.15), T(0), T(0.85)))
    let jSh = det(fShear)
    let fHatSh = Mat3[T](c0: fShear.c0 * pow(jSh, -T(1)/T(3)),
                         c1: fShear.c1 * pow(jSh, -T(1)/T(3)),
                         c2: fShear.c2 * pow(jSh, -T(1)/T(3)))
    let k0Sh = symDiag(T(1e-6), T(2e-7), T(5e-8))
    let kSh = congruenceSym(fHatSh, k0Sh)
    let (ev, evec) = jacobiSymEigen3(kSh)
    let kRec = congruenceDiag(evec, ev[0], ev[1], ev[2])
    let recErr = sqrt((kRec.xx - kSh.xx)*(kRec.xx - kSh.xx) + (kRec.xy - kSh.xy)*(kRec.xy - kSh.xy) +
                      (kRec.xz - kSh.xz)*(kRec.xz - kSh.xz) + (kRec.yy - kSh.yy)*(kRec.yy - kSh.yy) +
                      (kRec.yz - kSh.yz)*(kRec.yz - kSh.yz) + (kRec.zz - kSh.zz)*(kRec.zz - kSh.zz)) /
                 sqrt(kSh.xx*kSh.xx + kSh.yy*kSh.yy + kSh.zz*kSh.zz)
    echo &"  Jacobi 3x3 eigen on sheared K: relReconErr={recErr:.3e}  eigs=({ev[0]:.3e}, {ev[1]:.3e}, {ev[2]:.3e})"

  # --- E4: Monolithic Anisotropic Darcy-Brinkman 3x3 Block-Jacobi PCG ---
  block:
    echo "[E4] Monolithic 3x3 Anisotropic Darcy-Brinkman PCG (N=64 chain, k1/k2=1000):"
    const N = 64
    let dt = T(1e-2); let mi = T(1.0); let mu = T(1e-2); let rho0 = T(1000.0)
    let qB = rotZ(T(0.6)) * rotY(T(-0.4))
    let aD = congruenceDiag(qB, mu / (rho0 * T(1e-6)), mu / (rho0 * T(1e-9)), mu / (rho0 * T(1e-8)))
    let kVisc = T(50.0)
    var diagB: array[N, SymMat3[T]]
    var invDiagB: array[N, SymMat3[T]]
    var bRhs, x, r, z, p, ap: array[N, Vec3[T]]
    for i in 0 ..< N:
      let deg = (if i > 0: T(1) else: T(0)) + (if i < N - 1: T(1) else: T(0))
      diagB[i] = symIdentity(mi + dt * deg * kVisc) + aD * (mi * dt)
      invDiagB[i] = invSpd3(diagB[i])
      bRhs[i] = v3(sin(T(i) * T(0.3)), cos(T(i) * T(0.5)), T(0.2) * T(i) / T(N))
      x[i] = v3(T(0), T(0), T(0))
    proc applyA(vIn: array[N, Vec3[T]]; vOut: var array[N, Vec3[T]]) =
      for i in 0 ..< N:
        var acc = diagB[i] * vIn[i]
        if i > 0: acc = acc - vIn[i - 1] * (dt * kVisc)
        if i < N - 1: acc = acc - vIn[i + 1] * (dt * kVisc)
        vOut[i] = acc
    var uSym, vSym, auSym, avSym: array[N, Vec3[T]]
    for i in 0 ..< N:
      uSym[i] = v3(sin(T(i+1)), cos(T(2*i+1)), sin(T(3*i+2)))
      vSym[i] = v3(cos(T(i+3)), sin(T(i+5)), cos(T(2*i+7)))
    applyA(uSym, auSym); applyA(vSym, avSym)
    var s1 = T(0); var s2 = T(0)
    for i in 0 ..< N:
      s1 += dot(uSym[i], avSym[i]); s2 += dot(vSym[i], auSym[i])
    let symErr = abs(s1 - s2) / max(abs(s1), T(1e-30))
    var rDotZ = T(0); var bNorm2 = T(0)
    for i in 0 ..< N:
      r[i] = bRhs[i]
      z[i] = invDiagB[i] * r[i]
      p[i] = z[i]
      rDotZ += dot(r[i], z[i])
      bNorm2 += lengthSq(bRhs[i])
    let tol = when T is float64: T(1e-12) else: T(1e-6)
    var pcgIters = 0
    var relRes = T(1)
    for it in 1 .. 100:
      pcgIters = it
      applyA(p, ap)
      var pAp = T(0)
      for i in 0 ..< N: pAp += dot(p[i], ap[i])
      let alpha = rDotZ / pAp
      var rNorm2 = T(0); var rDotZNew = T(0)
      for i in 0 ..< N:
        x[i] = x[i] + p[i] * alpha
        r[i] = r[i] - ap[i] * alpha
        rNorm2 += lengthSq(r[i])
        z[i] = invDiagB[i] * r[i]
        rDotZNew += dot(r[i], z[i])
      relRes = sqrt(rNorm2 / bNorm2)
      if relRes <= tol: break
      let beta = rDotZNew / rDotZ
      for i in 0 ..< N: p[i] = z[i] + p[i] * beta
      rDotZ = rDotZNew
    echo &"  Symmetry relErr={symErr:.3e}  PCG iters={pcgIters}  finalRelRes={relRes:.3e}"

  # --- E5: Two-Way Coupled Rigid Anisotropic Vane & Deformable Sponge ---
  block:
    echo "[E5] Two-Way Coupled Rigid Anisotropic Vane & Deformable Tet Sponge:"
    let mi = T(0.1); let mB = T(2.0); let invMi = T(1)/mi; let invMB = T(1)/mB
    let invIB = symIdentity(T(1)/T(0.5))
    let qVane = rotZ(T(PI)/T(4))
    let mu = T(1e-3); let rho0 = T(1000.0); let dt = T(1.0/60.0)
    let aVane = congruenceDiag(qVane, mu/(rho0*T(1e-5)), mu/(rho0*T(1e-8)), mu/(rho0*T(1e-8)))
    let gVane = congruenceDiag(qVane, pow(T(1e-5), -T(1)/T(3)), pow(T(1e-8), -T(1)/T(3)), pow(T(1e-8), -T(1)/T(3)))
    var vF = v3(T(2.0), T(0), T(0))
    var vB = v3(T(0), T(0), T(0))
    let wVane = rigidEffInvMassTensor(invMi, T(1), invMB, invIB, v3(T(0), T(0), T(0)))
    let (_, impF, itV, _) = solveAnisoDarcyForchheimerCoupled(vF - vB, wVane, mi, dt, aVane, gVane, T(0.55))
    vF = vF + impF * invMi
    vB = vB - impF * invMB
    echo &"  Rigid 45-deg vane: vF_after=({vF.x:.4f}, {vF.y:.4f}) vB_after=({vB.x:.4f}, {vB.y:.4f}) crossLift={vB.y:.4f} iters={itV}"

    let kBase = T(1e-6)
    let wSoft = symIdentity(invMi + T(0.25))
    let uIn = v3(T(1.0), T(0), T(0))
    let (_, kR1, _) = kozenyCarmanRatio(T(1.0), T(0.50))
    let (_, kR07, _) = kozenyCarmanRatio(T(0.70), T(0.50))
    let (_, imp1, _, _) = solveAnisoDarcyForchheimerCoupled(
      uIn, wSoft, mi, dt, symIdentity(mu/(rho0*kBase*kR1)), symIdentity(T(0)), T(0))
    let (_, imp07, _, _) = solveAnisoDarcyForchheimerCoupled(
      uIn, wSoft, mi, dt, symIdentity(mu/(rho0*kBase*kR07)), symIdentity(T(0)), T(0))
    echo &"  Deformable sponge (phi0=0.50): |imp(J=1.0)|={length(imp1):.5f}  |imp(J=0.7)|={length(imp07):.5f}  ratio={length(imp07)/length(imp1):.3f}x (K0/K={T(1)/kR07:.3f}x)"

runAll[float64]("float64")
runAll[float32]("float32")
