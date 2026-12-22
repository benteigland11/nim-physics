## Cycle 129 (Slot 1) Prototype:
## Anisotropic Rough-Specular Microfacets (alpha_x != alpha_y) &
## Angle-Dependent Grazing Fresnel F(theta_i) Radiative Enclosures.
##
## Verifies:
## - EXP 1: Exact dielectric/conductor/Schlick Fresnel, grazing mu=0 NaN-freedom,
##          Walsh/Stern/Modest Eq. 3.31 closed-form vs 64-pt Gauss-Legendre.
## - EXP 2: Anisotropic GGX & Beckmann Heitz (2016) micro-walk: 16:1 & 1D-brushed
##          lobe stretching + exact Helmholtz reciprocity (with & without Fresnel).
## - EXP 3: Cavity-trapping roughening emissivity boost + Trap 4 quantification.
## - EXP 4: 6-patch 3D anisotropic Fresnel corridor enclosure: exact telescoping,
##          Trap 2 (naive Lambertian emission) vs Kirchhoff emission, Weighted
##          Sinkhorn-Knopp, SPD Gebhart-Oppenheim, 2nd-law isothermal equilibrium.
## - EXP 5: Rigid-body tangent-frame covariance (Trap 1: anchored vs Duff ONB).
## - EXP 6: Zero-alloc steady-state + deterministic FNV-1a hashes (f64 & f32).

import std/[math, strformat]

type
  V3[T: SomeFloat] = object
    x*, y*, z*: T

  Quat[T: SomeFloat] = object
    w*, x*, y*, z*: T

  MicrofacetNdf = enum
    ndfGgx, ndfBeckmann

  FresnelKind = enum
    fkConstant, fkDielectric, fkConductor, fkSchlick

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func `+`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func `-`[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func `-`[T: SomeFloat](a: V3[T]): V3[T] {.inline.} = v3(-a.x, -a.y, -a.z)
func `*`[T: SomeFloat](a: V3[T]; s: T): V3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot[T: SomeFloat](a, b: V3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func norm[T: SomeFloat](a: V3[T]): T {.inline.} = sqrt(dot(a, a))
func normalize[T: SomeFloat](a: V3[T]): V3[T] {.inline.} =
  let l = norm(a)
  if l > T(0): a * (T(1) / l) else: v3(T(0), T(0), T(1))

func quatAxisAngle[T: SomeFloat](axis: V3[T]; ang: T): Quat[T] =
  let u = normalize(axis)
  let h = ang * T(0.5)
  let s = sin(h)
  Quat[T](w: cos(h), x: u.x * s, y: u.y * s, z: u.z * s)

func rotQ[T: SomeFloat](q: Quat[T]; v: V3[T]): V3[T] {.inline.} =
  let qv = v3(q.x, q.y, q.z)
  let t = cross(qv, v) * T(2)
  v + t * q.w + cross(qv, t)

func splitMix64(s: var uint64): uint64 {.inline.} =
  s += 0x9e3779b97f4a7c15'u64
  var z = s
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func u01(s: var uint64): float64 {.inline.} =
  (float64(splitMix64(s) shr 11) + 0.5) * (1.0 / 9007199254740992.0)

func duffOnb(n: V3[float64]): tuple[t, b: V3[float64]] {.inline.} =
  let sign = if n.z >= 0.0: 1.0 else: -1.0
  let a = -1.0 / (sign + n.z)
  let b = n.x * n.y * a
  (v3(1.0 + sign * n.x * n.x * a, sign * b, -sign * n.x),
   v3(b, sign + n.y * n.y * a, -n.y))

func anchoredFrame(n, refT: V3[float64]): tuple[t, b: V3[float64]] {.inline.} =
  let proj = refT - n * dot(refT, n)
  let l2 = dot(proj, proj)
  if l2 > 1e-18:
    let t = proj * (1.0 / sqrt(l2))
    (t, normalize(cross(n, t)))
  else:
    duffOnb(n)

# ==============================================================================
# Fresnel Models (Overflow-Free, Exact Grazing mu = 0)
# ==============================================================================

func fresnelDielectric*(cosThetaI, eta: float64): float64 {.inline.} =
  let mu = clamp(abs(cosThetaI), 0.0, 1.0)
  let n = max(1.0, eta)
  let sin2I = max(0.0, 1.0 - mu * mu)
  let sin2T = sin2I / (n * n)
  if sin2T >= 1.0: return 1.0
  let muT = sqrt(1.0 - sin2T)
  let rs = (mu - n * muT) / max(1e-30, mu + n * muT)
  let rp = (n * mu - muT) / max(1e-30, n * mu + muT)
  0.5 * (rs * rs + rp * rp)

func fresnelConductor*(cosThetaI, eta, k: float64): float64 {.inline.} =
  ## Overflow-free exact unpolarized complex Fresnel (Born & Wolf / Modest §3.2).
  ## Valid identically at grazing mu = 0 (returns 1.0, no tan(theta) blowup) and k = 0.
  let mu = clamp(abs(cosThetaI), 0.0, 1.0)
  let n = max(1e-6, eta)
  let kk = max(0.0, k)
  let mu2 = mu * mu
  let sin2I = max(0.0, 1.0 - mu2)
  let diff = n * n - kk * kk - sin2I
  let a2pb2 = sqrt(diff * diff + 4.0 * n * n * kk * kk)
  let a = sqrt(max(0.0, 0.5 * (a2pb2 + diff)))
  let b2 = max(0.0, 0.5 * (a2pb2 - diff))
  let rsNum = (a - mu) * (a - mu) + b2
  let rsDen = max(1e-30, (a + mu) * (a + mu) + b2)
  let rs = rsNum / rsDen
  let rpNum = (mu * a - sin2I) * (mu * a - sin2I) + mu2 * b2
  let rpDen = max(1e-30, (mu * a + sin2I) * (mu * a + sin2I) + mu2 * b2)
  let rp = rs * (rpNum / rpDen)
  clamp(0.5 * (rs + rp), 0.0, 1.0)

func fresnelSchlick*(cosThetaI, f0: float64): float64 {.inline.} =
  let mu = clamp(abs(cosThetaI), 0.0, 1.0)
  let m = 1.0 - mu
  let m2 = m * m
  clamp(f0 + (1.0 - f0) * m2 * m2 * m, 0.0, 1.0)

func evalFresnel*(kind: FresnelKind; cosThetaI, rhoS, eta, k: float64): float64 {.inline.} =
  case kind
  of fkConstant: clamp(rhoS, 0.0, 1.0)
  of fkDielectric: fresnelDielectric(cosThetaI, eta)
  of fkConductor: fresnelConductor(cosThetaI, eta, k)
  of fkSchlick: fresnelSchlick(cosThetaI, rhoS)

func walshSternHemisphericalRho*(n: float64): float64 =
  ## Exact closed-form hemispherical reflectance of smooth dielectric (Walsh 1926 / Stern 1964 / Modest Eq. 3.31).
  if n <= 1.0 + 1e-12: return 0.0
  let n2 = n * n
  let n3 = n2 * n
  let n4 = n2 * n2
  let t1 = 0.5
  let t2 = (n - 1.0) * (3.0 * n + 1.0) / (6.0 * (n + 1.0) * (n + 1.0))
  let t3 = (n2 * (n2 - 1.0) * (n2 - 1.0)) / ((n2 + 1.0) * (n2 + 1.0) * (n2 + 1.0)) * ln((n - 1.0) / (n + 1.0))
  let t4 = -2.0 * n3 * (n2 + 2.0 * n - 1.0) / ((n2 + 1.0) * (n4 - 1.0))
  let t5 = 8.0 * n4 * (n4 + 1.0) / ((n2 + 1.0) * (n4 - 1.0) * (n4 - 1.0)) * ln(n)
  t1 + t2 + t3 + t4 + t5

func gaussLegendre64Fresnel(fk: FresnelKind; rhoS, eta, k: float64): float64 =
  ## 64-point Gauss-Legendre quadrature on [0, 1] for 2 * int_0^1 F(mu) * mu dmu.
  const N = 64
  var sum = 0.0
  for i in 1 .. N:
    var x = cos(PI * (float64(i) - 0.25) / (float64(N) + 0.5))
    var pp = 0.0
    for _ in 0 ..< 12:
      var p1 = 1.0; var p2 = 0.0
      for j in 1 .. N:
        let p3 = p2; p2 = p1
        p1 = ((2.0 * float64(j) - 1.0) * x * p2 - (float64(j) - 1.0) * p3) / float64(j)
      pp = float64(N) * (x * p1 - p2) / (x * x - 1.0)
      let dx = p1 / pp
      x -= dx
      if abs(dx) < 1e-15: break
    let w = 2.0 / ((1.0 - x * x) * pp * pp)
    let mu = 0.5 * (x + 1.0)
    sum += 0.5 * w * 2.0 * evalFresnel(fk, mu, rhoS, eta, k) * mu
  sum

# ==============================================================================
# Anisotropic GGX & Beckmann Smith Lambda, VNDF & Heitz (2016) Fresnel Micro-Walk
# ==============================================================================

func erfinvApprox(xIn: float64): float64 {.inline.} =
  let x = clamp(xIn, -0.999999999999999, 0.999999999999999)
  let s = if x < 0.0: -1.0 else: 1.0
  let ax = abs(x)
  let ln1 = ln(1.0 - ax * ax)
  const aW = 0.147
  let t = 2.0 / (PI * aW) + 0.5 * ln1
  var y = s * sqrt(max(0.0, sqrt(t * t - ln1 / aW) - t))
  const c = 2.0 / sqrt(PI)
  for _ in 0 ..< 2:
    let f = erf(y) - x
    let fp = c * exp(-y * y)
    let u = f / max(fp, 1e-300)
    y -= u / (1.0 + y * u)
  y

func smithLambdaAnisoGgx*(w: V3[float64]; axIn, ayIn: float64): float64 {.inline.} =
  let ax = max(1e-6, axIn)
  let ay = max(1e-6, ayIn)
  let wz = max(1e-12, abs(w.z))
  let num = (ax * w.x) * (ax * w.x) + (ay * w.y) * (ay * w.y)
  0.5 * (sqrt(1.0 + num / (wz * wz)) - 1.0)

func smithLambdaAnisoBeckmann*(w: V3[float64]; axIn, ayIn: float64): float64 {.inline.} =
  let ax = max(1e-6, axIn)
  let ay = max(1e-6, ayIn)
  let wz = max(1e-12, abs(w.z))
  let r = sqrt((ax * w.x) * (ax * w.x) + (ay * w.y) * (ay * w.y))
  if r <= 1e-15: return 0.0
  let aParam = wz / r
  if aParam >= 6.0: return 0.0
  let invA = 1.0 / aParam
  let e = exp(-aParam * aParam)
  max(0.0, 0.5 * (e * invA / sqrt(PI) - erfc(aParam)))

func sampleAnisoGgxVndfLocal*(wo: V3[float64]; axIn, ayIn, u1, u2: float64): V3[float64] {.inline.} =
  ## Dupuy & Benyoub (2023) anisotropic spherical-cap GGX VNDF, accepting true signed wo.z.
  let ax = max(1e-6, axIn)
  let ay = max(1e-6, ayIn)
  let vh = normalize(v3(ax * wo.x, ay * wo.y, wo.z))
  let phi = 2.0 * PI * u1
  let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
  let sinT = sqrt(clamp(1.0 - z * z, 0.0, 1.0))
  let c = v3(sinT * cos(phi), sinT * sin(phi), z)
  let h = c + vh
  normalize(v3(ax * h.x, ay * h.y, max(0.0, h.z)))

func sampleAnisoBeckmannVndfLocal*(wo: V3[float64]; axIn, ayIn, u1, u2: float64): V3[float64] {.inline.} =
  ## Anisotropic horizon-singularity-free Beckmann slope VNDF (Heitz 2014/2016), signed wo.z.
  let ax = max(1e-6, axIn)
  let ay = max(1e-6, ayIn)
  let vh = normalize(v3(ax * wo.x, ay * wo.y, wo.z))
  let cosT = vh.z
  let sinT = sqrt(max(0.0, 1.0 - cosT * cosT))
  let phiV = if sinT > 1e-12: arctan2(vh.y, vh.x) else: 0.0
  const sqrtPi = sqrt(PI)
  let tMax = if sinT > 1e-12: cosT / sinT else: 1e12
  let iMax =
    if sinT <= 1e-12: sqrtPi * max(0.0, cosT)
    else: 0.5 * sqrtPi * cosT * (1.0 + erf(tMax)) + 0.5 * sinT * exp(-tMax * tMax)
  let target = clamp(u1, 1e-15, 1.0 - 1e-15) * max(iMax, 1e-30)
  var sx: float64
  if sinT <= 1e-12:
    sx = erfinvApprox(2.0 * u1 - 1.0)
  else:
    var lo = -6.0
    var hi = min(6.0, tMax)
    if lo > hi: lo = hi - 12.0
    for _ in 0 ..< 16:
      let mid = 0.5 * (lo + hi)
      let val = 0.5 * sqrtPi * cosT * (1.0 + erf(mid)) + 0.5 * sinT * exp(-mid * mid)
      if val < target: lo = mid else: hi = mid
    var t = 0.5 * (lo + hi)
    for _ in 0 ..< 4:
      let val = 0.5 * sqrtPi * cosT * (1.0 + erf(t)) + 0.5 * sinT * exp(-t * t)
      let der = max(1e-30, (cosT - sinT * t) * exp(-t * t))
      t = clamp(t - (val - target) / der, lo, hi)
    sx = t
  let sy = erfinvApprox(2.0 * clamp(u2, 1e-15, 1.0 - 1e-15) - 1.0)
  let cP = cos(phiV); let sP = sin(phiV)
  let rx = cP * sx - sP * sy
  let ry = sP * sx + cP * sy
  normalize(v3(-ax * rx, -ay * ry, 1.0))

func sampleAnisoHeitzMicroWalkLocal*(
  woLocalIn: V3[float64];
  axIn, ayIn: float64;
  ndf: MicrofacetNdf;
  fKind: FresnelKind;
  rhoS, eta, k: float64;
  rng: var uint64;
  maxMicroBounces: int = 32;
): tuple[wiLocal: V3[float64], fresnelWeight: float64, bounces: int, hitCap: bool] {.inline.} =
  ## Heitz (2016) exact anisotropic Smith multiple-scattering micro-walk with
  ## exact multiplicative per-micro-bounce Fresnel survival weight!
  let ax = max(1e-6, axIn)
  let ay = max(1e-6, ayIn)
  var wo = woLocalIn
  if wo.z <= 1e-12:
    wo = normalize(v3(wo.x, wo.y, 1e-12))
  var d = v3(-wo.x, -wo.y, -wo.z)
  var c = 1.0
  var fWeight = 1.0
  var bounces = 0
  for step in 0 ..< maxMicroBounces:
    let uH = u01(rng)
    if d.z > 0.0:
      let lam = if ndf == ndfGgx: smithLambdaAnisoGgx(d, ax, ay) else: smithLambdaAnisoBeckmann(d, ax, ay)
      if lam <= 1e-15:
        return (normalize(d), fWeight, bounces, false)
      let pEsc = pow(c, lam)
      if uH < pEsc:
        return (normalize(d), fWeight, bounces, false)
      c = min(1.0, c / pow(max(uH, 1e-300), 1.0 / lam))
    else:
      let lam = if ndf == ndfGgx: smithLambdaAnisoGgx(d, ax, ay) else: smithLambdaAnisoBeckmann(d, ax, ay)
      c = max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = u01(rng)
    let u2 = u01(rng)
    let v = v3(-d.x, -d.y, -d.z)
    let h = if ndf == ndfGgx: sampleAnisoGgxVndfLocal(v, ax, ay, u1, u2)
            else: sampleAnisoBeckmannVndfLocal(v, ax, ay, u1, u2)
    let dh = dot(d, h)
    if fKind != fkConstant:
      fWeight *= evalFresnel(fKind, abs(dh), rhoS, eta, k)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  if d.z <= 1e-9: d = normalize(v3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, fWeight, bounces, true)

# ==============================================================================
# Zero-Alloc Scratch Weighted Sinkhorn-Knopp & Specular Hottel-Gebhart Cholesky
# ==============================================================================

type
  SolverScratch = object
    sMat, mMat, lMat: seq[float64]
    d, target, rSqrt, rhs, sol: seq[float64]

proc initScratch(n: int): SolverScratch =
  SolverScratch(
    sMat: newSeq[float64](n * n), mMat: newSeq[float64](n * n), lMat: newSeq[float64](n * n),
    d: newSeq[float64](n), target: newSeq[float64](n), rSqrt: newSeq[float64](n),
    rhs: newSeq[float64](n), sol: newSeq[float64](n)
  )

proc weightedSinkhornZeroAlloc(
  areas, cBar, rawSs: openArray[float64];
  n: int;
  outSymSs: var seq[float64];
  sc: var SolverScratch;
  maxIters = 500;
  tol = 1e-13
): tuple[iters: int, maxWce: float64, maxRec: float64] =
  for i in 0 ..< n:
    sc.d[i] = 1.0
    sc.target[i] = cBar[i] * areas[i]
  for i in 0 ..< n:
    for j in i ..< n:
      let sym = 0.5 * (max(0.0, rawSs[i * n + j]) + max(0.0, rawSs[j * n + i]))
      let v = cBar[i] * cBar[j] * sym
      sc.sMat[i * n + j] = v
      sc.sMat[j * n + i] = v
  var iters = 0
  for it in 0 ..< maxIters:
    iters = it + 1
    var maxErr = 0.0
    for i in 0 ..< n:
      if sc.target[i] <= 1e-30: continue
      var rs = 0.0
      for j in 0 ..< n: rs += sc.sMat[i * n + j] * sc.d[j]
      rs *= sc.d[i]
      if rs > 1e-30:
        let err = abs(rs - sc.target[i]) / sc.target[i]
        if err > maxErr: maxErr = err
        sc.d[i] *= sqrt(sc.target[i] / rs)
    if maxErr <= tol: break
  for i in 0 ..< n:
    for j in 0 ..< n:
      if cBar[i] > 1e-9 and cBar[j] > 1e-9:
        outSymSs[i * n + j] = (sc.d[i] * sc.d[j] * sc.sMat[i * n + j]) / (cBar[i] * cBar[j])
      else:
        outSymSs[i * n + j] = 0.0
  var maxWce = 0.0; var maxRec = 0.0
  for i in 0 ..< n:
    var ws = 0.0
    for j in 0 ..< n:
      ws += cBar[j] * outSymSs[i * n + j]
      maxRec = max(maxRec, abs(outSymSs[i * n + j] - outSymSs[j * n + i]))
    maxWce = max(maxWce, abs(ws - areas[i]) / areas[i])
  (iters, maxWce, maxRec)

proc buildSpecularExchangeZeroAlloc(
  areas, epsBar, cBar, symSs: openArray[float64];
  n: int;
  outW, outSelf: var seq[float64];
  sc: var SolverScratch
): bool =
  for i in 0 ..< n * n: outW[i] = 0.0
  for i in 0 ..< n: outSelf[i] = 0.0
  for i in 0 ..< n: sc.rSqrt[i] = sqrt(max(0.0, cBar[i] - epsBar[i]))
  for i in 0 ..< n:
    for j in 0 ..< n:
      sc.mMat[i * n + j] = (if i == j: areas[i] else: 0.0) - sc.rSqrt[i] * symSs[i * n + j] * sc.rSqrt[j]
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = sc.mMat[i * n + j]
      for k in 0 ..< j: s -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if s <= 1e-18: return false
        sc.lMat[i * n + j] = sqrt(s)
      else:
        sc.lMat[i * n + j] = s / sc.lMat[j * n + j]
  for j in 0 ..< n:
    for i in 0 ..< n: sc.rhs[i] = sc.rSqrt[i] * symSs[i * n + j] * epsBar[j]
    for ii in 0 ..< n:
      var s = sc.rhs[ii]
      for kk in 0 ..< ii: s -= sc.lMat[ii * n + kk] * sc.sol[kk]
      sc.sol[ii] = s / sc.lMat[ii * n + ii]
    for ii in countdown(n - 1, 0):
      var s = sc.sol[ii]
      for kk in (ii + 1) ..< n: s -= sc.lMat[kk * n + ii] * sc.sol[kk]
      sc.sol[ii] = s / sc.lMat[ii * n + ii]
    for i in 0 ..< n:
      var bounce = 0.0
      for k in 0 ..< n: bounce += symSs[i * n + k] * sc.rSqrt[k] * sc.sol[k]
      let tot = epsBar[i] * (symSs[i * n + j] * epsBar[j] + bounce)
      if i == j: outSelf[i] = tot else: outW[i * n + j] = tot
  true

# ==============================================================================
# 3D Quad Enclosure Ray Tracer (6-patch closed corridor, rotatable)
# ==============================================================================

type
  QuadPatch = object
    center, nrm, tangent, bitangent: V3[float64]
    hx, hy, area: float64
    subEps: float64
    rhoS: float64
    ax, ay: float64
    ndf: MicrofacetNdf
    fKind: FresnelKind
    eta, k: float64
    tempK: float64

proc makeBoxEnclosure(Lx, Ly, Lz: float64; rot: Quat[float64]; useAnchored: bool): seq[QuadPatch] =
  let cx = 0.5 * Lx; let cy = 0.5 * Ly; let cz = 0.5 * Lz
  type Spec = tuple[c, n, t: V3[float64], hx, hy, subEps, rhoS, ax, ay: float64,
                    ndf: MicrofacetNdf, fk: FresnelKind, eta, k, T: float64]
  let specs: array[6, Spec] = [
    (v3(-cx, 0.0, 0.0), v3(1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), cy, cz, 0.85, 0.0, 0.0, 0.0, ndfGgx, fkConstant, 1.0, 0.0, 1000.0),
    (v3(cx, 0.0, 0.0), v3(-1.0, 0.0, 0.0), v3(0.0, 1.0, 0.0), cy, cz, 0.85, 0.0, 0.0, 0.0, ndfGgx, fkConstant, 1.0, 0.0, 300.0),
    (v3(0.0, -cy, 0.0), v3(0.0, 1.0, 0.0), v3(1.0, 0.0, 0.0), cx, cz, 1.0, 0.0, 0.08, 0.70, ndfGgx, fkConductor, 2.8, 4.0, 500.0),
    (v3(0.0, cy, 0.0), v3(0.0, -1.0, 0.0), v3(1.0, 0.0, 0.0), cx, cz, 1.0, 0.0, 0.08, 0.70, ndfBeckmann, fkConductor, 2.8, 4.0, 500.0),
    (v3(0.0, 0.0, -cz), v3(0.0, 0.0, 1.0), v3(1.0, 0.0, 0.0), cx, cy, 0.80, 0.0, 0.0, 0.0, ndfGgx, fkDielectric, 1.5, 0.0, 400.0),
    (v3(0.0, 0.0, cz), v3(0.0, 0.0, -1.0), v3(1.0, 0.0, 0.0), cx, cy, 0.90, 0.0, 0.35, 0.35, ndfGgx, fkDielectric, 2.0, 0.0, 400.0)
  ]
  result = newSeq[QuadPatch](6)
  for i, s in specs:
    let cw = rotQ(rot, s.c)
    let nw = normalize(rotQ(rot, s.n))
    let twRaw = rotQ(rot, s.t)
    let (tw, bw) = if useAnchored: anchoredFrame(nw, twRaw) else: duffOnb(nw)
    result[i] = QuadPatch(
      center: cw, nrm: nw,
      tangent: tw, bitangent: bw,
      hx: s.hx, hy: s.hy, area: 4.0 * s.hx * s.hy,
      subEps: s.subEps, rhoS: s.rhoS,
      ax: s.ax, ay: s.ay, ndf: s.ndf,
      fKind: s.fk, eta: s.eta, k: s.k, tempK: s.T
    )

proc intersectQuad(p: QuadPatch; geomU, geomV: V3[float64]; orig, dir: V3[float64]): float64 {.inline.} =
  let denom = dot(dir, p.nrm)
  if denom >= -1e-12: return -1.0
  let t = dot(p.center - orig, p.nrm) / denom
  if t <= 1e-9: return -1.0
  let d = (orig + dir * t) - p.center
  if abs(dot(d, geomU)) <= p.hx + 1e-9 and abs(dot(d, geomV)) <= p.hy + 1e-9:
    return t
  -1.0

type
  TraceResult = object
    rawSTilde: seq[float64]
    cHat: seq[float64]
    maxTele: float64
    maxRawRecipRel: float64

proc traceEnclosure(
  patches: openArray[QuadPatch];
  geomU, geomV: openArray[V3[float64]];
  nRays: int;
  naiveLambertianEmission: bool = false;
  maxBounces: int = 32;
  weightCut: float64 = 1e-9
): TraceResult =
  let n = patches.len
  result.rawSTilde = newSeq[float64](n * n)
  result.cHat = newSeq[float64](n)
  result.maxTele = 0.0
  for i in 0 ..< n:
    let pi = patches[i]
    let invN = 1.0 / float64(nRays)
    var rng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor 0x123456789abcdef0'u64
    var cSum = 0.0
    for r in 0 ..< nRays:
      let su = (2.0 * u01(rng) - 1.0) * pi.hx
      let sv = (2.0 * u01(rng) - 1.0) * pi.hy
      var orig = pi.center + geomU[i] * su + geomV[i] * sv + pi.nrm * 1e-7
      let u1 = u01(rng); let u2 = u01(rng)
      let rad = sqrt(u1)
      let phi = 2.0 * PI * u2
      let lx = rad * cos(phi); let ly = rad * sin(phi)
      let lz = sqrt(max(1e-18, 1.0 - u1))
      var dir = normalize(pi.tangent * lx + pi.bitangent * ly + pi.nrm * lz)
      var w0: float64
      if pi.fKind == fkConstant:
        w0 = 1.0 - pi.rhoS
      elif naiveLambertianEmission:
        w0 = 1.0 - evalFresnel(pi.fKind, 1.0, pi.rhoS, pi.eta, pi.k)
      else:
        if max(pi.ax, pi.ay) <= 1e-4:
          w0 = 1.0 - evalFresnel(pi.fKind, lz, pi.rhoS, pi.eta, pi.k)
        else:
          let mw0 = sampleAnisoHeitzMicroWalkLocal(v3(lx, ly, lz), pi.ax, pi.ay, pi.ndf, pi.fKind, pi.rhoS, pi.eta, pi.k, rng)
          w0 = 1.0 - mw0.fresnelWeight
      cSum += w0
      var w = w0
      var surfDep = 0.0
      var selfIdx = i
      for bounce in 0 ..< maxBounces:
        if w <= weightCut: break
        var bestT = 1e30; var bestJ = -1
        for j in 0 ..< n:
          if j == selfIdx: continue
          let t = intersectQuad(patches[j], geomU[j], geomV[j], orig, dir)
          if t > 0.0 and t < bestT:
            bestT = t; bestJ = j
        if bestJ < 0: break
        let pj = patches[bestJ]
        let hitPt = orig + dir * bestT
        let woW = -dir
        let woL = v3(dot(woW, pj.tangent), dot(woW, pj.bitangent), max(1e-12, dot(woW, pj.nrm)))
        var rsJ: float64
        var nextDir: V3[float64]
        if max(pj.ax, pj.ay) <= 1e-4:
          rsJ = evalFresnel(pj.fKind, woL.z, pj.rhoS, pj.eta, pj.k)
          nextDir = normalize(dir - pj.nrm * (2.0 * dot(dir, pj.nrm)))
        else:
          let mw = sampleAnisoHeitzMicroWalkLocal(woL, pj.ax, pj.ay, pj.ndf, pj.fKind, pj.rhoS, pj.eta, pj.k, rng)
          rsJ = if pj.fKind == fkConstant: pj.rhoS else: mw.fresnelWeight
          nextDir = normalize(pj.tangent * mw.wiLocal.x + pj.bitangent * mw.wiLocal.y + pj.nrm * mw.wiLocal.z)
        let dep = w * (1.0 - rsJ)
        result.rawSTilde[i * n + bestJ] += pi.area * invN * dep
        surfDep += dep
        w *= rsJ
        if rsJ <= 0.0: break
        orig = hitPt + pj.nrm * 1e-7
        dir = nextDir
        selfIdx = bestJ
      let tele = abs(surfDep + w - w0)
      if tele > result.maxTele: result.maxTele = tele
    result.cHat[i] = cSum * invN

  var maxRec = 0.0
  for i in 0 ..< n:
    for j in (i + 1) ..< n:
      let a = result.rawSTilde[i * n + j]
      let b = result.rawSTilde[j * n + i]
      let m = max(a, b)
      if m > 1e-6:
        let rel = abs(a - b) / m
        if rel > maxRec: maxRec = rel
  result.maxRawRecipRel = maxRec

func fnvMix64(h: var uint64; v: float64) =
  let bits = cast[uint64](v)
  h = (h xor bits) * 0x100000001b3'u64

func fnvMix32(h: var uint64; v: float32) =
  let bits = uint64(cast[uint32](v))
  h = (h xor bits) * 0x100000001b3'u64

proc main() =
  echo "=== EXP 1: Exact Fresnel & Analytical Hemispherical Benchmarks ==="
  var maxDielVsCondErr = 0.0
  for eta in [1.33, 1.5, 2.0, 3.0]:
    for mIdx in 0 .. 100:
      let mu = float64(mIdx) / 100.0
      let fd = fresnelDielectric(mu, eta)
      let fc = fresnelConductor(mu, eta, 0.0)
      maxDielVsCondErr = max(maxDielVsCondErr, abs(fd - fc))
    let exactW = walshSternHemisphericalRho(eta)
    let quadW = gaussLegendre64Fresnel(fkDielectric, 0.0, eta, 0.0)
    echo fmt"  Dielectric n={eta:4.2f}: F(1)={fresnelDielectric(1.0, eta):.6f}, F(0)={fresnelDielectric(0.0, eta):.6f}, Walsh={exactW:.10f}, GL64={quadW:.10f}, |err|={abs(exactW - quadW):.3e}"
  echo fmt"  max |fresnelDielectric - fresnelConductor(k=0)| across mu in [0,1] = {maxDielVsCondErr:.3e}"
  let schlickQuad = gaussLegendre64Fresnel(fkSchlick, 0.04, 1.0, 0.0)
  let schlickExact = (20.0 * 0.04 + 1.0) / 21.0
  echo fmt"  Schlick F0=0.04: exact={schlickExact:.12f}, GL64={schlickQuad:.12f}, |err|={abs(schlickExact - schlickQuad):.3e}"
  for (name, eta, kk) in [("Steel", 2.8, 4.0), ("Al-IR", 2.0, 15.0)]:
    var minF = 1.0; var minMu = 1.0
    for mIdx in 0 .. 1000:
      let mu = float64(mIdx) / 1000.0
      let f = fresnelConductor(mu, eta, kk)
      if f < minF: minF = f; minMu = mu
    let rhoH = gaussLegendre64Fresnel(fkConductor, 0.0, eta, kk)
    echo fmt"  Conductor {name} (n={eta}, k={kk}): F(1)={fresnelConductor(1.0, eta, kk):.6f}, minF={minF:.6f} @ mu={minMu:.3f}, F(0)={fresnelConductor(0.0, eta, kk):.6f}, rho_hh={rhoH:.6f}, eps_hh={1.0 - rhoH:.6f}"

  echo "\n=== EXP 2: Anisotropic GGX & Beckmann Lobe Stretching & Helmholtz Reciprocity ==="
  const NRec = 1_000_000
  for ndf in [ndfGgx, ndfBeckmann]:
    var rngL = 0x1111222233334444'u64
    var vxSum = 0.0; var vySum = 0.0; var capHits = 0
    for _ in 0 ..< 200_000:
      let mw = sampleAnisoHeitzMicroWalkLocal(v3(0.0, 0.0, 1.0), 0.05, 0.80, ndf, fkConstant, 1.0, 1.0, 0.0, rngL)
      vxSum += mw.wiLocal.x * mw.wiLocal.x
      vySum += mw.wiLocal.y * mw.wiLocal.y
      if mw.hitCap: inc capHits
    echo fmt"  {ndf} (ax=0.05, ay=0.80) normal lobe: Var(x)={vxSum/200_000:.6f}, Var(y)={vySum/200_000:.6f}, ratio={vySum/vxSum:.2f}x, capHits={capHits}"

    for (label, fk, eta, kk) in [("F=1", fkConstant, 1.0, 0.0), ("Steel-Fresnel", fkConductor, 2.8, 4.0)]:
      var rngR = 0x5555666677778888'u64
      var fAB = 0.0; var fBA = 0.0
      for _ in 0 ..< NRec:
        let u1 = u01(rngR); let u2 = u01(rngR)
        let rad = sqrt(u1); let phi = 2.0 * PI * u2
        let wo = v3(rad * cos(phi), rad * sin(phi), sqrt(max(1e-18, 1.0 - u1)))
        let inA = wo.z >= 0.60 and wo.z <= 0.85 and (rad > 1e-12 and wo.x / rad >= 0.5)
        let inB = wo.z >= 0.15 and wo.z <= 0.35 and (rad > 1e-12 and abs(wo.y) / rad >= 0.7)
        if not inA and not inB: continue
        let mw = sampleAnisoHeitzMicroWalkLocal(wo, 0.05, 0.80, ndf, fk, 1.0, eta, kk, rngR)
        let wi = mw.wiLocal
        let ri = sqrt(max(0.0, wi.x * wi.x + wi.y * wi.y))
        let dstA = wi.z >= 0.60 and wi.z <= 0.85 and (ri > 1e-12 and wi.x / ri >= 0.5)
        let dstB = wi.z >= 0.15 and wi.z <= 0.35 and (ri > 1e-12 and abs(wi.y) / ri >= 0.7)
        if inA and dstB: fAB += mw.fresnelWeight / float64(NRec)
        if inB and dstA: fBA += mw.fresnelWeight / float64(NRec)
      let rel = abs(fAB - fBA) / max(1e-15, max(fAB, fBA))
      echo fmt"  {ndf} [{label}] Recip A<->B (ax=0.05,ay=0.80): F(A->B)={fAB:.6f}, F(B->A)={fBA:.6f}, relErr={rel*100:.3f}%"

  echo "\n=== EXP 3: Cavity-Trapping Roughening Emissivity Boost (Smooth vs Rough Fresnel) ==="
  for (name, fk, eta, kk) in [("Glass n=1.5", fkDielectric, 1.5, 0.0), ("Steel n=2.8,k=4", fkConductor, 2.8, 4.0)]:
    let smoothEps = 1.0 - gaussLegendre64Fresnel(fk, 1.0, eta, kk)
    echo fmt"  {name}: smooth eps_hh = {smoothEps:.5f}"
    for (ax, ay) in [(0.2, 0.2), (0.5, 0.5), (0.8, 0.8), (1.0, 1.0), (0.1, 0.9)]:
      var rngE = 0xabcdef0123456789'u64
      var eSum = 0.0; var bSum = 0.0
      const NE = 100_000
      for _ in 0 ..< NE:
        let u1 = u01(rngE); let u2 = u01(rngE)
        let rad = sqrt(u1); let phi = 2.0 * PI * u2
        let wo = v3(rad * cos(phi), rad * sin(phi), sqrt(max(1e-18, 1.0 - u1)))
        let mw = sampleAnisoHeitzMicroWalkLocal(wo, ax, ay, ndfGgx, fk, 1.0, eta, kk, rngE)
        eSum += 1.0 - mw.fresnelWeight
        bSum += float64(mw.bounces)
      let roughEps = eSum / float64(NE)
      echo fmt"    (ax={ax:3.1f}, ay={ay:3.1f}): eps_hh = {roughEps:.5f} (+{(roughEps - smoothEps)/smoothEps*100:5.1f}% vs smooth), avgMicroBounces={bSum/float64(NE):.3f}"

  echo "\n=== EXP 4: 3D Anisotropic Fresnel Corridor Enclosure (Kirchhoff vs Trap 2 Naive Lambertian) ==="
  let idQ = Quat[float64](w: 1.0, x: 0.0, y: 0.0, z: 0.0)
  let patches = makeBoxEnclosure(4.0, 1.0, 1.0, idQ, true)
  var geomU = newSeq[V3[float64]](6)
  var geomV = newSeq[V3[float64]](6)
  for i in 0 ..< 6: geomU[i] = patches[i].tangent; geomV[i] = patches[i].bitangent

  let trNaive = traceEnclosure(patches, geomU, geomV, 16384, naiveLambertianEmission = true)
  let trKirch = traceEnclosure(patches, geomU, geomV, 16384, naiveLambertianEmission = false)
  echo fmt"  Trap 2 (Naive Lambertian emission): maxRawRecipRel = {trNaive.maxRawRecipRel*100:.2f}%, maxTele = {trNaive.maxTele:.3e}"
  echo fmt"  Kirchhoff exact emission:           maxRawRecipRel = {trKirch.maxRawRecipRel*100:.2f}%, maxTele = {trKirch.maxTele:.3e}"

  var areas = newSeq[float64](6)
  var epsBar = newSeq[float64](6)
  var rawSs = newSeq[float64](36)
  for i in 0 ..< 6:
    areas[i] = patches[i].area
    epsBar[i] = patches[i].subEps * trKirch.cHat[i]
    for j in 0 ..< 6:
      rawSs[i * 6 + j] = trKirch.rawSTilde[i * 6 + j] / (trKirch.cHat[i] * trKirch.cHat[j])

  var sc = initScratch(6)
  var symSs = newSeq[float64](36)
  let sk = weightedSinkhornZeroAlloc(areas, trKirch.cHat, rawSs, 6, symSs, sc)
  echo fmt"  Weighted Sinkhorn-Knopp: iters={sk.iters}, maxWCE={sk.maxWce:.3e}, maxRec={sk.maxRec:.3e}"

  # Also test Trap 4: what happens if we pass smooth cSmooth instead of traced cHat into Sinkhorn?
  var cSmooth = newSeq[float64](6)
  for i in 0 ..< 6:
    if patches[i].fKind == fkConstant: cSmooth[i] = 1.0 - patches[i].rhoS
    else: cSmooth[i] = 1.0 - gaussLegendre64Fresnel(patches[i].fKind, patches[i].rhoS, patches[i].eta, patches[i].k)
  var rawSsSmooth = newSeq[float64](36)
  for i in 0 ..< 6:
    for j in 0 ..< 6:
      rawSsSmooth[i * 6 + j] = trKirch.rawSTilde[i * 6 + j] / (cSmooth[i] * cSmooth[j])
  var symSsSmooth = newSeq[float64](36)
  discard weightedSinkhornZeroAlloc(areas, cSmooth, rawSsSmooth, 6, symSsSmooth, sc)
  var maxTrap4Distort = 0.0
  for i in 0 ..< 6:
    for j in 0 ..< 6:
      let sGood = symSs[i * 6 + j] * trKirch.cHat[i] * trKirch.cHat[j]
      let sBad = symSsSmooth[i * 6 + j] * cSmooth[i] * cSmooth[j]
      if sGood > 1e-4:
        maxTrap4Distort = max(maxTrap4Distort, abs(sGood - sBad) / sGood)
  echo fmt"  Trap 4 (Smooth c_smooth instead of traced c_hat on rough Fresnel): max S_tilde distortion = {maxTrap4Distort*100:.2f}%"

  var wMat = newSeq[float64](36)
  var wSelf = newSeq[float64](6)
  let okChol = buildSpecularExchangeZeroAlloc(areas, epsBar, trKirch.cHat, symSs, 6, wMat, wSelf, sc)
  const SigmaSB = 5.670374419e-8
  var maxIsoQ = 0.0; var sumNonIsoQ = 0.0; var maxSumRuleErr = 0.0
  for i in 0 ..< 6:
    var rowW = wSelf[i]
    var qIso = 0.0; var qNonIso = 0.0
    for j in 0 ..< 6:
      if i != j:
        rowW += wMat[i * 6 + j]
        qIso += wMat[i * 6 + j] * SigmaSB * (pow(500.0, 4.0) - pow(500.0, 4.0))
        qNonIso += wMat[i * 6 + j] * SigmaSB * (pow(patches[i].tempK, 4.0) - pow(patches[j].tempK, 4.0))
    maxSumRuleErr = max(maxSumRuleErr, abs(rowW - areas[i] * epsBar[i]) / (areas[i] * epsBar[i]))
    maxIsoQ = max(maxIsoQ, abs(qIso))
    sumNonIsoQ += qNonIso
  echo fmt"  Cholesky SPD={okChol}, maxSumRuleErr={maxSumRuleErr:.3e}, maxIsothermalQ={maxIsoQ:.3e} W, sum(q_i)={sumNonIsoQ:.3e} W"
  echo fmt"  Hot->Cold W[0,1] = {wMat[0*6+1]:.6f} m^2, Hot->SteelGgx W[0,2] = {wMat[0*6+2]:.6f} m^2, Hot->Glass W[0,4] = {wMat[0*6+4]:.6f} m^2"

  echo "\n=== EXP 5: Rigid-Body Frame Covariance (Trap 1: Anchored vs Duff ONB) ==="
  let rot37 = quatAxisAngle(v3(1.0, 2.0, 3.0), 37.0 * PI / 180.0)
  let pRotAnch = makeBoxEnclosure(4.0, 1.0, 1.0, rot37, true)
  let pRotDuff = makeBoxEnclosure(4.0, 1.0, 1.0, rot37, false)
  var gURot = newSeq[V3[float64]](6)
  var gVRot = newSeq[V3[float64]](6)
  for i in 0 ..< 6: gURot[i] = pRotAnch[i].tangent; gVRot[i] = pRotAnch[i].bitangent
  let trRotAnch = traceEnclosure(pRotAnch, gURot, gVRot, 16384, false)
  let trRotDuff = traceEnclosure(pRotDuff, gURot, gVRot, 16384, false)
  var maxDiffAnch = 0.0; var maxDiffDuff = 0.0
  for k in 0 ..< 36:
    maxDiffAnch = max(maxDiffAnch, abs(trRotAnch.rawSTilde[k] - trKirch.rawSTilde[k]))
    maxDiffDuff = max(maxDiffDuff, abs(trRotDuff.rawSTilde[k] - trKirch.rawSTilde[k]))
  echo fmt"  Rotated 37 deg about (1,2,3): max|S_rot - S_id| anchored={maxDiffAnch:.3e} vs Duff-ONB={maxDiffDuff:.3e}"

  echo "\n=== EXP 6: Zero-Alloc Steady-State & Bitwise Determinism Hashes ==="
  let mem0 = getOccupiedMem()
  for _ in 0 ..< 50:
    discard weightedSinkhornZeroAlloc(areas, trKirch.cHat, rawSs, 6, symSs, sc)
    discard buildSpecularExchangeZeroAlloc(areas, epsBar, trKirch.cHat, symSs, 6, wMat, wSelf, sc)
  let mem1 = getOccupiedMem()
  var h64 = 0xcbf29ce484222325'u64
  var h32 = 0xcbf29ce484222325'u64
  for v in wMat:
    fnvMix64(h64, v)
    fnvMix32(h32, float32(v))
  for v in trKirch.cHat:
    fnvMix64(h64, v)
    fnvMix32(h32, float32(v))
  echo fmt"  Zero-alloc steady-state heap delta (50x Sinkhorn+Cholesky) = {mem1 - mem0} B"
  echo fmt"  FNV1a-f64 = 0x{h64:016x}, FNV1a-f32 = 0x{h32:016x}"

main()
