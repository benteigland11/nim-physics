## Cycle 133 (Slot 1 — Build Slice 34 Research Part B) Prototype:
## Per-Band Spectral Complex Refractive Index (eta_b, k_b), Selective-Absorber Coatings,
## Spectral Soot-Fouling Kirchhoff Coupling, & Stiff Multi-Band Positive-Majorant PCG.
##
## Compile & run matrix:
##   nim c -r -d:release --mm:arc -d:nimAllocStats --passC:"-ffp-contract=off -msse2" ...
##   nim c -r -d:release --mm:arc -d:nimAllocStats --passC:"-ffp-contract=off -march=native" ...
##   nim c -r -d:release --mm:orc -d:nimAllocStats --passC:"-ffp-contract=off -msse2" ...

import std/[math, strformat]

const
  MaxSpectralBands* = 5
  SigmaSB = 5.670374419e-8       # Stefan-Boltzmann [W / (m^2 K^4)]
  PlanckC2 = 14387.76877         # hc / k_B [um * K] (CODATA 2018)
  InvPi4_15 = 15.0 / (PI * PI * PI * PI)

type
  Vec3d = object
    x, y, z: float64

  BandFresnelKind* = enum
    bfkConstant,    ## Constant hemispherical/directional reflectivity rho0
    bfkDielectric,  ## Exact unpolarized dielectric Fresnel (eta, k=0)
    bfkConductor    ## Exact cancellation-free unpolarized conductor Fresnel (eta, k)

  SpectralBandOptics*[T: SomeFloat] = object
    kind*: BandFresnelKind
    eta*: T          ## Real refractive index n_b > 0
    k*: T            ## Extinction coefficient k_b >= 0
    rho0*: T         ## Constant reflectivity (for bfkConstant)
    epsBase*: T      ## Base diffuse-sublayer emissivity in (0, 1] (1.0 = pure opaque Fresnel)

  SootFoulingSpec*[T: SomeFloat] = object
    thicknessM*: T                                  ## Deposited wall soot thickness delta_s [m]
    kappaRefInvM*: T                                ## Reference absorption coeff at lambdaRef [1/m]
    lambdaRefUm*: T                                 ## Reference wavelength [um]
    alphaDisp*: T                                   ## Rayleigh dispersion exponent (~1.0: kappa ~ lambda^-alpha)
    sootEta*: array[MaxSpectralBands, T]            ## Porous soot effective n_b
    sootK*: array[MaxSpectralBands, T]              ## Porous soot effective k_b

  SpectralPatch*[T: SomeFloat] = object
    area*: T
    center*, normal*, tangent*: Vec3d
    halfU*, halfV*: float64
    ax*, ay*: float64                               ## Anisotropic GGX roughness
    bands*: array[MaxSpectralBands, SpectralBandOptics[T]]
    foul*: SootFoulingSpec[T]

  PlanckBandPartition* = object
    nBands*: int                                    ## Active bands (1..MaxSpectralBands)
    # Cutoff wavelengths [um]: band b spans [lambdaCut[b], lambdaCut[b+1]],
    # with lambdaCut[0] = 0.0 and lambdaCut[nBands] = Inf.
    lambdaCut*: array[MaxSpectralBands + 1, float64]
    lambdaEff*: array[MaxSpectralBands, float64]    ## Representative band wavelength [um] for soot dispersion

# ---------------------------------------------------------------------------
# Basic Vec3 & PRNG helpers (zero-alloc, deterministic)
# ---------------------------------------------------------------------------
func v3(x, y, z: float64): Vec3d {.inline.} = Vec3d(x: x, y: y, z: z)
func addV(a, b: Vec3d): Vec3d {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func subV(a, b: Vec3d): Vec3d {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func mulV(a: Vec3d; s: float64): Vec3d {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func dot(a, b: Vec3d): float64 {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func cross(a, b: Vec3d): Vec3d {.inline.} =
  v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)
func norm(a: Vec3d): Vec3d {.inline.} =
  let l = sqrt(a.x * a.x + a.y * a.y + a.z * a.z)
  if l > 1e-30: v3(a.x / l, a.y / l, a.z / l) else: v3(0.0, 0.0, 1.0)

func splitMix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func rand01(state: var uint64): float64 {.inline.} =
  float64(splitMix64(state) shr 11) * (1.0 / 9007199254740992.0)

func fnvMixU64(h: var uint64; v: uint64) {.inline.} =
  h = (h xor v) * 1099511628211'u64

func fnvMixFloat[T: SomeFloat](h: var uint64; x: T) {.inline.} =
  when T is float64:
    let bits = cast[uint64](if x == 0.0: 0.0 else: x)
    fnvMixU64(h, bits)
  else:
    let bits = uint64(cast[uint32](if x == 0.0'f32: 0.0'f32 else: x))
    fnvMixU64(h, bits)

# ---------------------------------------------------------------------------
# 1. Exact Cancellation-Free Complex Fresnel Emissivity & Reflectance
# ---------------------------------------------------------------------------
func evalFresnelNaive*[T: SomeFloat](mu, eta, k: T): tuple[eps, refl: T] {.inline.} =
  ## Naive textbook conductor formula (demonstrates float32 catastrophic cancellation when k >> eta).
  let c = clamp(mu, T(0), T(1))
  let n = max(eta, T(1e-6))
  let kk = max(k, T(0))
  let c2 = c * c
  let s2 = max(T(0), T(1) - c2)
  let u = n * n - kk * kk - s2
  let r = sqrt(u * u + T(4) * n * n * kk * kk)
  let a = sqrt(max(T(0), T(0.5) * (r + u)))
  let rs = (r - T(2) * a * c + c2) / max(r + T(2) * a * c + c2, T(1e-30))
  let rp = rs * (c2 * r - T(2) * a * c * s2 + s2 * s2) / max(c2 * r + T(2) * a * c * s2 + s2 * s2, T(1e-30))
  let refl = clamp(T(0.5) * (rs + rp), T(0), T(1))
  (T(1) - refl, refl)

func evalFresnelExact*[T: SomeFloat](
  kind: BandFresnelKind; mu, eta, k, rho0: T
): tuple[eps, refl, epsS, epsP: T] {.inline.} =
  ## Cancellation-free, overflow-safe unpolarized Fresnel directional emissivity & reflectance.
  ## Uses Kahan sign-branched polar sqrt (p, q) and strictly positive numerator forms for
  ## eps_s = 1 - R_s and eps_p = 1 - R_p, avoiding subtraction cancellation in both f32 and f64.
  let c = clamp(mu, T(0), T(1))
  case kind
  of bfkConstant:
    let r = clamp(rho0, T(0), T(1))
    let e = T(1) - r
    return (e, r, e, e)
  of bfkDielectric:
    if c <= T(0): return (T(0), T(1), T(0), T(0))
    let n = max(eta, T(1e-6))
    let s2 = max(T(0), T(1) - c * c)
    let sin2T = s2 / (n * n)
    if sin2T >= T(1):
      return (T(0), T(1), T(0), T(0)) # Total internal reflection
    let cosT = sqrt(max(T(0), T(1) - sin2T))
    # Direct cancellation-free absorptivity: 1 - ((c - n*cosT)/(c + n*cosT))^2 = 4*n*c*cosT / (c + n*cosT)^2
    let ds = c + n * cosT
    let dp = n * c + cosT
    let es = clamp((T(4) * n * c * cosT) / max(ds * ds, T(1e-30)), T(0), T(1))
    let ep = clamp((T(4) * n * c * cosT) / max(dp * dp, T(1e-30)), T(0), T(1))
    let e = T(0.5) * (es + ep)
    return (e, T(1) - e, es, ep)
  of bfkConductor:
    if c <= T(0): return (T(0), T(1), T(0), T(0))
    let n = max(eta, T(1e-6))
    let kk = max(k, T(0))
    let c2 = c * c
    let s2 = max(T(0), T(1) - c2)
    let m2 = n * n + kk * kk
    let u = n * n - kk * kk - s2
    let v = T(2) * n * kk
    let r = hypot(u, v)
    var p: T
    if u >= T(0):
      p = sqrt(T(0.5) * (r + u))
    else:
      let q = sqrt(T(0.5) * (r - u))
      p = if q > T(0): v / (T(2) * q) else: T(0)
    let es = clamp((T(4) * p * c) / max(r + T(2) * p * c + c2, T(1e-30)), T(0), T(1))
    # Divide numerator & denominator by max(1, m2) to prevent m2^2 overflow in float32.
    let invScale = if m2 > T(1): T(1) / m2 else: T(1)
    let rpS = (r + s2) * invScale
    let numP = T(4) * p * c * rpS
    let denP = (m2 * invScale) * m2 * c2 + r * invScale + T(2) * p * c * rpS
    let ep = clamp(numP / max(denP, T(1e-30)), T(0), T(1))
    let e = T(0.5) * (es + ep)
    return (e, T(1) - e, es, ep)

func evalWalshHemisphericalEmissivity*(n: float64): float64 =
  ## Exact analytical hemispherical emissivity of a smooth dielectric (n > 1),
  ## Walsh (1926) / Stern (1964) / Modest (2013) eq. (3.11).
  let n2 = n * n
  let n3 = n2 * n
  let nm1 = n - 1.0
  let np1 = n + 1.0
  let term1 = (3.0 * n + 1.0) * (n - 1.0) / (6.0 * (n + 1.0) * (n + 1.0))
  let term2 = n2 * (n2 - 1.0) * (n2 - 1.0) / ((n2 + 1.0) * (n2 + 1.0) * (n2 + 1.0)) * ln(nm1 / np1)
  let term3 = 2.0 * n3 * (n2 + 2.0 * n - 1.0) / ((n2 + 1.0) * (n2 * n2 - 1.0))
  let term4 = 8.0 * n2 * n2 * (n2 * n2 + 1.0) / ((n2 + 1.0) * (n2 * n2 - 1.0) * (n2 * n2 - 1.0)) * ln(n)
  let rhoH = 0.5 + term1 + term2 - term3 + term4
  1.0 - rhoH

# ---------------------------------------------------------------------------
# 2. Spectral Soot-Fouling Kirchhoff-Preserving Layer Model
# ---------------------------------------------------------------------------
func evalSootFouledOptics*[T: SomeFloat](
  sub: SpectralBandOptics[T];
  foul: SootFoulingSpec[T];
  bandIdx: int;
  lambdaEffUm: float64;
  mu: T;
): tuple[eps, refl: T] {.inline.} =
  ## Exact two-pass Beer-Lambert soot-over-substrate directional reflectance & emissivity.
  ## Preserves Kirchhoff's law eps + refl == 1 identically, clean limit at delta=0,
  ## and optically thick soot limit at delta -> inf.
  let subRes = evalFresnelExact(sub.kind, mu, sub.eta, sub.k, sub.rho0)
  if foul.thicknessM <= T(0) or foul.kappaRefInvM <= T(0):
    return (subRes.eps, subRes.refl)
  let sootRes = evalFresnelExact(bfkConductor, mu, foul.sootEta[bandIdx], foul.sootK[bandIdx], T(0))
  let ratio = float64(foul.lambdaRefUm) / max(1e-6, lambdaEffUm)
  let kappaB = float64(foul.kappaRefInvM) * pow(ratio, float64(foul.alphaDisp))
  let muEff = max(0.15, float64(mu))
  let twoTau = 2.0 * kappaB * float64(foul.thicknessM) / muEff
  let beta = T(if twoTau > 70.0: 0.0 else: exp(-twoTau))
  let refl = clamp(sootRes.refl + (subRes.refl - sootRes.refl) * beta, T(0), T(1))
  (T(1) - refl, refl)

# ---------------------------------------------------------------------------
# 3. Exact Planck Blackbody Band Fractions a_b(T) & Derivatives da_b/dT
# ---------------------------------------------------------------------------
const
  GL16X: array[8, float64] = [
    0.09501250983763744019, 0.28160355077925891323,
    0.45801677765722738634, 0.61787624440264374845,
    0.75540440835500303390, 0.86563120238783174388,
    0.94457502307323257608, 0.98940093499164993260
  ]
  GL16W: array[8, float64] = [
    0.18945061045506849629, 0.18260341504492358887,
    0.16915651939500253819, 0.14959598881657673208,
    0.12462897125553387205, 0.09515851168249278481,
    0.06225352393864789286, 0.02715245941175409485
  ]

func planckFraction*(lambdaUm, tempK: float64): float64 {.inline.} =
  ## Exact blackbody fraction F_{0 -> lambda*T} in [0, 1] to < 1e-15 accuracy.
  if lambdaUm <= 0.0 or tempK <= 0.0: return 0.0
  if classify(lambdaUm) == fcInf: return 1.0
  let lt = lambdaUm * tempK
  if lt <= 1e-9: return 0.0
  let zeta = PlanckC2 / lt
  if zeta >= 700.0: return 0.0
  if zeta >= 2.0:
    var s = 0.0
    let z2 = zeta * zeta
    let z3 = z2 * zeta
    for m in 1 .. 16:
      let fm = float64(m)
      let invM = 1.0 / fm
      let e = exp(-fm * zeta)
      let term = e * invM * (z3 + 3.0 * z2 * invM + 6.0 * zeta * invM * invM + 6.0 * invM * invM * invM)
      s += term
      if term <= 1e-17 * s: break
    return clamp(InvPi4_15 * s, 0.0, 1.0)
  else:
    let half = 0.5 * zeta
    var sumI = 0.0
    for k in 0 ..< 8:
      for sgn in [-1.0, 1.0]:
        let x = half * (1.0 + sgn * GL16X[k])
        let denom = exp(x) - 1.0
        let val = if x < 1e-8: x * x / (1.0 + 0.5 * x) else: (x * x * x) / denom
        sumI += GL16W[k] * val
    return clamp(1.0 - InvPi4_15 * half * sumI, 0.0, 1.0)

func planckFractionDerivT*(lambdaUm, tempK: float64): float64 {.inline.} =
  ## Exact analytical dF_{0 -> lambda*T} / dT >= 0.
  if lambdaUm <= 0.0 or tempK <= 0.0 or classify(lambdaUm) == fcInf: return 0.0
  let zeta = PlanckC2 / (lambdaUm * tempK)
  if zeta >= 700.0 or zeta <= 1e-12: return 0.0
  let z2 = zeta * zeta
  let denom = exp(zeta) - 1.0
  InvPi4_15 * (z2 * z2) / (tempK * denom)

func evalPlanckBandWeights*(
  part: PlanckBandPartition; tempK: float64;
  outA: var array[MaxSpectralBands, float64];
  outDa: var array[MaxSpectralBands, float64];
) {.inline.} =
  var fPrev = 0.0
  var dfPrev = 0.0
  for b in 0 ..< part.nBands:
    let fNext = if b + 1 == part.nBands: 1.0 else: planckFraction(part.lambdaCut[b + 1], tempK)
    let dfNext = if b + 1 == part.nBands: 0.0 else: planckFractionDerivT(part.lambdaCut[b + 1], tempK)
    outA[b] = max(0.0, fNext - fPrev)
    outDa[b] = dfNext - dfPrev
    fPrev = fNext
    dfPrev = dfNext

# ---------------------------------------------------------------------------
# 4. Shared-Geometry Anisotropic GGX Micro-Walk with Per-Band Spectral Fresnel
# ---------------------------------------------------------------------------
func smithLambdaGgxAniso(w: Vec3d; ax, ay: float64): float64 {.inline.} =
  let axS = max(1e-6, ax)
  let ayS = max(1e-6, ay)
  let t2 = (axS * w.x) * (axS * w.x) + (ayS * w.y) * (ayS * w.y)
  if t2 <= 1e-30: return 0.0
  let wz = abs(w.z)
  if wz <= 1e-12: return 1e12
  0.5 * (sqrt(1.0 + t2 / (wz * wz)) - 1.0)

func sampleVndfGgxAniso(wo: Vec3d; ax, ay, u1, u2: float64): Vec3d {.inline.} =
  let axS = max(1e-6, ax)
  let ayS = max(1e-6, ay)
  let vh = norm(v3(axS * wo.x, ayS * wo.y, wo.z))
  let phi = 2.0 * PI * u1
  let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
  let sinT = sqrt(clamp(1.0 - z * z, 0.0, 1.0))
  let c = v3(sinT * cos(phi), sinT * sin(phi), z)
  let h = addV(c, vh)
  norm(v3(axS * h.x, ayS * h.y, max(0.0, h.z)))

proc sampleSpectralMicroWalk*[T: SomeFloat](
  woLocal: Vec3d;
  patch: SpectralPatch[T];
  part: PlanckBandPartition;
  rng: var uint64;
  outWi: var Vec3d;
  outReflBand: var array[MaxSpectralBands, float64];
) =
  let nB = part.nBands
  if max(patch.ax, patch.ay) <= 1e-4:
    outWi = v3(-woLocal.x, -woLocal.y, woLocal.z)
    let mu = T(clamp(woLocal.z, 0.0, 1.0))
    for b in 0 ..< nB:
      let res = evalSootFouledOptics(patch.bands[b], patch.foul, b, part.lambdaEff[b], mu)
      outReflBand[b] = float64(res.refl)
    return

  var wr = v3(-woLocal.x, -woLocal.y, -woLocal.z)
  var hr = 1.0
  for b in 0 ..< nB: outReflBand[b] = 1.0
  for step in 0 ..< 16:
    let lam = smithLambdaGgxAniso(wr, patch.ax, patch.ay)
    let uH = clamp(rand01(rng), 1e-15, 1.0 - 1e-15)
    let c1 = 0.5 * (1.0 + erf(hr / sqrt(2.0)))
    if wr.z > 0.0:
      let g1 = 1.0 / (1.0 + lam)
      if uH < g1:
        outWi = norm(v3(wr.x, wr.y, max(1e-6, wr.z)))
        return
      let pNext = clamp(c1 + (1.0 - c1) * (uH - g1) / max(1e-15, 1.0 - g1), 1e-12, 1.0 - 1e-12)
      hr = min(hr + 0.35 * (1.0 / max(1e-6, 1.0 - pNext) - 1.0), 6.0)
    else:
      hr = max(hr - 0.5 * (-ln(uH)) / max(1e-6, lam), -6.0)
    let woStep = v3(-wr.x, -wr.y, -wr.z)
    let u1 = rand01(rng)
    let u2 = rand01(rng)
    let wm = sampleVndfGgxAniso(v3(woStep.x, woStep.y, max(1e-6, abs(woStep.z))), patch.ax, patch.ay, u1, u2)
    let cosM = clamp(abs(dot(woStep, wm)), 0.0, 1.0)
    for b in 0 ..< nB:
      let res = evalSootFouledOptics(patch.bands[b], patch.foul, b, part.lambdaEff[b], T(cosM))
      outReflBand[b] *= float64(res.refl)
    wr = norm(subV(wr, mulV(wm, 2.0 * dot(wr, wm))))
    if wr.z > 0.0 and step == 15:
      outWi = wr
      return
  outWi = norm(v3(wr.x, wr.y, max(1e-4, abs(wr.z))))

# ---------------------------------------------------------------------------
# 5. Per-Band Weighted Symmetric Sinkhorn-Knopp & SPD Hottel-Gebhart Cholesky
# ---------------------------------------------------------------------------
proc weightedSinkhornBand*(
  rawS: openArray[float64];
  areas, cEff: openArray[float64];
  n: int;
  symS: var seq[float64];
  dVec: var seq[float64];
): tuple[maxWce, maxRec: float64] =
  for i in 0 ..< n:
    dVec[i] = 1.0
    for j in 0 ..< n:
      let avg = 0.5 * (rawS[i * n + j] + rawS[j * n + i])
      symS[i * n + j] = max(0.0, avg)
  for iter in 0 ..< 400:
    var maxErr = 0.0
    for i in 0 ..< n:
      if cEff[i] <= 1e-12 or areas[i] <= 0.0: continue
      var rowSum = 0.0
      for j in 0 ..< n:
        rowSum += symS[i * n + j] * cEff[j] * dVec[j]
      if rowSum > 1e-30:
        let target = areas[i]
        let newD = sqrt(dVec[i] * target / rowSum)
        let err = abs(dVec[i] * rowSum - target) / target
        if err > maxErr: maxErr = err
        dVec[i] = newD
    if maxErr < 1e-14: break
  for i in 0 ..< n:
    for j in i ..< n:
      let v = symS[i * n + j] * dVec[i] * dVec[j]
      symS[i * n + j] = v
      symS[j * n + i] = v
  var maxWce = 0.0
  var maxRec = 0.0
  for i in 0 ..< n:
    var rowSum = 0.0
    for j in 0 ..< n:
      rowSum += cEff[j] * symS[i * n + j]
      let r = abs(symS[i * n + j] - symS[j * n + i])
      if r > maxRec: maxRec = r
    let wce = abs(rowSum - areas[i]) / max(1e-30, areas[i])
    if wce > maxWce: maxWce = wce
  (maxWce, maxRec)

proc buildBandExchangeMatrix*(
  symS, areas, epsBand, cEff: openArray[float64];
  n: int;
  outW: var seq[float64];
  matM, matL, rhsVec, solVec: var seq[float64];
): float64 =
  ## Unified SPD Hottel-Gebhart Cholesky for arbitrary mix of pure opaque Fresnel (rho_d = 0)
  ## and diffuse-under-Fresnel surfaces (rho_d = c_i - eps_i > 0), with zero division by rho_d.
  for i in 0 ..< n:
    let rdI = max(0.0, cEff[i] - epsBand[i])
    let sRdI = sqrt(rdI)
    for j in 0 ..< n:
      let rdJ = max(0.0, cEff[j] - epsBand[j])
      let sRdJ = sqrt(rdJ)
      matM[i * n + j] = (if i == j: areas[i] else: 0.0) - sRdI * symS[i * n + j] * sRdJ
  for i in 0 ..< n * n: matL[i] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = matM[i * n + j]
      for k in 0 ..< j: s -= matL[i * n + k] * matL[j * n + k]
      if i == j:
        matL[i * n + i] = sqrt(max(1e-30, s))
      else:
        matL[i * n + j] = s / matL[j * n + j]
  for k in 0 ..< n:
    for i in 0 ..< n:
      let rdI = max(0.0, cEff[i] - epsBand[i])
      rhsVec[i] = sqrt(rdI) * symS[i * n + k] * epsBand[k]
    for i in 0 ..< n:
      var s = rhsVec[i]
      for j in 0 ..< i: s -= matL[i * n + j] * solVec[j]
      solVec[i] = s / matL[i * n + i]
    for i in countdown(n - 1, 0):
      var s = solVec[i]
      for j in i + 1 ..< n: s -= matL[j * n + i] * solVec[j]
      solVec[i] = s / matL[i * n + i]
    for i in 0 ..< n:
      var ag = symS[i * n + k] * epsBand[k]
      for j in 0 ..< n:
        let rdJ = max(0.0, cEff[j] - epsBand[j])
        ag += symS[i * n + j] * sqrt(rdJ) * solVec[j]
      outW[i * n + k] = epsBand[i] * ag
  var maxClose = 0.0
  for i in 0 ..< n:
    var rSum = 0.0
    for j in 0 ..< n:
      let avg = 0.5 * (outW[i * n + j] + outW[j * n + i])
      outW[i * n + j] = avg
      outW[j * n + i] = avg
      rSum += avg
    let target = areas[i] * epsBand[i]
    let err = abs(rSum - target) / max(1e-30, target)
    if err > maxClose: maxClose = err
  maxClose

# ---------------------------------------------------------------------------
# 6. Multi-Band Positive-Majorant Defect-Correction Picard-PCG Solver
# ---------------------------------------------------------------------------
func evalMultiBandEdgeFluxAndMajorant*(
  part: PlanckBandPartition;
  wBands: openArray[float64];
  tA, tB: float64;
): tuple[flux, gMaj: float64] {.inline.} =
  var aA, daA, aB, daB, aM, daM: array[MaxSpectralBands, float64]
  evalPlanckBandWeights(part, tA, aA, daA)
  evalPlanckBandWeights(part, tB, aB, daB)
  let tM = 0.5 * (tA + tB)
  evalPlanckBandWeights(part, tM, aM, daM)
  let tA3 = tA * tA * tA
  let tA4 = tA3 * tA
  let tB3 = tB * tB * tB
  let tB4 = tB3 * tB
  let tM3 = tM * tM * tM
  let tM4 = tM3 * tM
  var flux = 0.0
  var gTan = 0.0
  for b in 0 ..< part.nBands:
    let wb = wBands[b]
    if wb <= 0.0: continue
    flux += wb * SigmaSB * (aA[b] * tA4 - aB[b] * tB4)
    let dEA = SigmaSB * (4.0 * aA[b] * tA3 + daA[b] * tA4)
    let dEB = SigmaSB * (4.0 * aB[b] * tB3 + daB[b] * tB4)
    let dEM = SigmaSB * (4.0 * aM[b] * tM3 + daM[b] * tM4)
    gTan += wb * max(0.0, max(dEA, max(dEB, dEM)))
  let dT = tA - tB
  let gSec = if abs(dT) > 1e-12: flux / dT else: 0.0
  (flux, max(max(0.0, gSec), gTan))

proc solveSpdCholesky(aMat: openArray[float64]; rhs: openArray[float64]; n: int; lMat, x: var seq[float64]) =
  for i in 0 ..< n * n: lMat[i] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = aMat[i * n + j]
      for k in 0 ..< j: s -= lMat[i * n + k] * lMat[j * n + k]
      if i == j: lMat[i * n + i] = sqrt(max(1e-30, s))
      else: lMat[i * n + j] = s / lMat[j * n + j]
  for i in 0 ..< n:
    var s = rhs[i]
    for j in 0 ..< i: s -= lMat[i * n + j] * x[j]
    x[i] = s / lMat[i * n + i]
  for i in countdown(n - 1, 0):
    var s = x[i]
    for j in i + 1 ..< n: s -= lMat[j * n + i] * x[j]
    x[i] = s / lMat[i * n + i]

# ---------------------------------------------------------------------------
# 7. Closed 6-Patch Unit-Cube Spectral Ray Tracer (Zero-Alloc)
# ---------------------------------------------------------------------------
proc buildUnitCubePatches[T: SomeFloat](foulThickGold: T): array[6, SpectralPatch[T]] =
  let centers = [
    v3(0.5, 0.5, 0.0), v3(0.5, 0.5, 1.0),
    v3(0.0, 0.5, 0.5), v3(1.0, 0.5, 0.5),
    v3(0.5, 0.0, 0.5), v3(0.5, 1.0, 0.5)
  ]
  let normals = [
    v3(0.0, 0.0, 1.0), v3(0.0, 0.0, -1.0),
    v3(1.0, 0.0, 0.0), v3(-1.0, 0.0, 0.0),
    v3(0.0, 1.0, 0.0), v3(0.0, -1.0, 0.0)
  ]
  let tangents = [
    v3(1.0, 0.0, 0.0), v3(1.0, 0.0, 0.0),
    v3(0.0, 1.0, 0.0), v3(0.0, 1.0, 0.0),
    v3(1.0, 0.0, 0.0), v3(1.0, 0.0, 0.0)
  ]
  let roughX = [0.15, 0.05, 0.35, 0.02, 0.25, 0.40]
  let roughY = [0.45, 0.05, 0.35, 0.02, 0.10, 0.40]
  var sootSpec = SootFoulingSpec[T](
    thicknessM: T(0),
    kappaRefInvM: T(4.0e5),
    lambdaRefUm: T(1.0),
    alphaDisp: T(1.0),
    sootEta: [T(1.55), T(1.62), T(1.75), T(1.90), T(1.90)],
    sootK:   [T(0.55), T(0.60), T(0.70), T(0.85), T(0.85)]
  )
  for i in 0 ..< 6:
    result[i] = SpectralPatch[T](
      area: T(1.0), center: centers[i], normal: normals[i], tangent: tangents[i],
      halfU: 0.5, halfV: 0.5, ax: roughX[i], ay: roughY[i], foul: sootSpec
    )
  # Patch 0: Solar-selective absorber
  result[0].bands[0] = SpectralBandOptics[T](kind: bfkConstant, rho0: T(0.06), epsBase: T(1.0))
  result[0].bands[1] = SpectralBandOptics[T](kind: bfkConstant, rho0: T(0.12), epsBase: T(1.0))
  result[0].bands[2] = SpectralBandOptics[T](kind: bfkConductor, eta: T(2.5), k: T(18.0), epsBase: T(1.0))
  result[0].bands[3] = SpectralBandOptics[T](kind: bfkConductor, eta: T(4.0), k: T(35.0), epsBase: T(1.0))
  # Patch 1: Polished Gold dispersive conductor (optionally soot-fouled)
  result[1].bands[0] = SpectralBandOptics[T](kind: bfkConductor, eta: T(0.45), k: T(4.5), epsBase: T(1.0))
  result[1].bands[1] = SpectralBandOptics[T](kind: bfkConductor, eta: T(0.95), k: T(13.5), epsBase: T(1.0))
  result[1].bands[2] = SpectralBandOptics[T](kind: bfkConductor, eta: T(3.10), k: T(28.0), epsBase: T(1.0))
  result[1].bands[3] = SpectralBandOptics[T](kind: bfkConductor, eta: T(8.50), k: T(62.0), epsBase: T(1.0))
  result[1].foul.thicknessM = foulThickGold
  # Patch 2: Passive radiative cooler / white ceramic
  result[2].bands[0] = SpectralBandOptics[T](kind: bfkConstant, rho0: T(0.90), epsBase: T(0.5))
  result[2].bands[1] = SpectralBandOptics[T](kind: bfkConstant, rho0: T(0.80), epsBase: T(0.6))
  result[2].bands[2] = SpectralBandOptics[T](kind: bfkConstant, rho0: T(0.08), epsBase: T(1.0))
  result[2].bands[3] = SpectralBandOptics[T](kind: bfkConstant, rho0: T(0.05), epsBase: T(1.0))
  # Patch 3: Dielectric glass
  result[3].bands[0] = SpectralBandOptics[T](kind: bfkDielectric, eta: T(1.52), k: T(0.0), epsBase: T(1.0))
  result[3].bands[1] = SpectralBandOptics[T](kind: bfkDielectric, eta: T(1.48), k: T(0.0), epsBase: T(1.0))
  result[3].bands[2] = SpectralBandOptics[T](kind: bfkConductor, eta: T(1.40), k: T(0.35), epsBase: T(1.0))
  result[3].bands[3] = SpectralBandOptics[T](kind: bfkConductor, eta: T(2.10), k: T(1.20), epsBase: T(1.0))
  # Patch 4: Anisotropic brushed stainless steel
  result[4].bands[0] = SpectralBandOptics[T](kind: bfkConductor, eta: T(2.5), k: T(3.8), epsBase: T(1.0))
  result[4].bands[1] = SpectralBandOptics[T](kind: bfkConductor, eta: T(3.8), k: T(7.2), epsBase: T(1.0))
  result[4].bands[2] = SpectralBandOptics[T](kind: bfkConductor, eta: T(5.2), k: T(14.5), epsBase: T(1.0))
  result[4].bands[3] = SpectralBandOptics[T](kind: bfkConductor, eta: T(9.5), k: T(26.0), epsBase: T(1.0))
  # Patch 5: Blackbody-like carbon furnace wall
  for b in 0 ..< 4:
    result[5].bands[b] = SpectralBandOptics[T](kind: bfkConstant, rho0: T(0.05), epsBase: T(1.0))

func raycastUnitCube(orig, dir: Vec3d; selfFace: int): tuple[hitFace: int; tHit: float64] {.inline.} =
  var bestT = 1e30
  var bestF = -1
  if selfFace != 0 and dir.z < -1e-12:
    let t = (0.0 - orig.z) / dir.z
    if t > 0.0 and t < bestT: bestT = t; bestF = 0
  if selfFace != 1 and dir.z > 1e-12:
    let t = (1.0 - orig.z) / dir.z
    if t > 0.0 and t < bestT: bestT = t; bestF = 1
  if selfFace != 2 and dir.x < -1e-12:
    let t = (0.0 - orig.x) / dir.x
    if t > 0.0 and t < bestT: bestT = t; bestF = 2
  if selfFace != 3 and dir.x > 1e-12:
    let t = (1.0 - orig.x) / dir.x
    if t > 0.0 and t < bestT: bestT = t; bestF = 3
  if selfFace != 4 and dir.y < -1e-12:
    let t = (0.0 - orig.y) / dir.y
    if t > 0.0 and t < bestT: bestT = t; bestF = 4
  if selfFace != 5 and dir.y > 1e-12:
    let t = (1.0 - orig.y) / dir.y
    if t > 0.0 and t < bestT: bestT = t; bestF = 5
  (bestF, bestT)

proc runSuite[T: SomeFloat](label: string) =
  echo &"\n==================== SUITE: {label} ===================="
  var detHash = 14695981039346656037'u64

  # --- GATE SF-1 ---
  let rNormGlass = evalFresnelExact(bfkDielectric, T(1.0), T(1.5), T(0.0), T(0.0))
  let errNormGlass = abs(float64(rNormGlass.refl) - 0.04)
  let muBrewster = T(1.0 / sqrt(1.0 + 1.5 * 1.5))
  let rBrewster = evalFresnelExact(bfkDielectric, muBrewster, T(1.5), T(0.0), T(0.0))
  let errBrewster = abs(float64(rBrewster.epsP) - 1.0)
  let rTir = evalFresnelExact(bfkDielectric, T(0.5), T(0.6666667), T(0.0), T(0.0))
  let errTir = abs(float64(rTir.refl) - 1.0)
  let rGraz = evalFresnelExact(bfkConductor, T(0.0), T(3.0), T(30.0), T(0.0))
  var epsHNum = 0.0
  for k in 0 ..< 8:
    for sgn in [-1.0, 1.0]:
      let mu = 0.5 * (1.0 + sgn * GL16X[k])
      let res = evalFresnelExact(bfkDielectric, T(mu), T(1.5), T(0.0), T(0.0))
      epsHNum += 0.5 * GL16W[k] * 2.0 * mu * float64(res.eps)
  let epsHWalsh = evalWalshHemisphericalEmissivity(1.5)
  let errWalsh = abs(epsHNum - epsHWalsh)
  let refF64 = evalFresnelExact(bfkConductor, 0.7'f64, 0.05'f64, 80.0'f64, 0.0'f64)
  let exactT = evalFresnelExact(bfkConductor, T(0.7), T(0.05), T(80.0), T(0.0))
  let naiveT = evalFresnelNaive(T(0.7), T(0.05), T(80.0))
  let relErrExact = abs(float64(exactT.eps) - refF64.eps) / refF64.eps
  let relErrNaive = abs(float64(naiveT.eps) - refF64.eps) / refF64.eps
  let cK0 = evalFresnelExact(bfkConductor, T(0.6), T(1.5), T(0.0), T(0.0))
  let dK0 = evalFresnelExact(bfkDielectric, T(0.6), T(1.5), T(0.0), T(0.0))
  let errK0 = abs(float64(cK0.eps) - float64(dK0.eps))
  echo &"[SF-1] Glass R(1) err={errNormGlass:.3e}, Brewster(1-epsP)={errBrewster:.3e}, TIR err={errTir:.3e}, Graz refl={float64(rGraz.refl):.6f}"
  echo &"[SF-1] Walsh hemis eps(n=1.5): num={epsHNum:.12f}, exact={epsHWalsh:.12f}, err={errWalsh:.3e}, k=0 cont={errK0:.3e}"
  echo &"[SF-1] Far-IR Metal (n=0.05,k=80,mu=0.7): ref={refF64.eps:.6e}, exactRelErr={relErrExact:.3e}, naiveRelErr={relErrNaive:.3e} (naiveEps={float64(naiveT.eps):.6e})"
  doAssert errNormGlass < (when T is float64: 1e-15 else: 1e-6)
  doAssert errBrewster < (when T is float64: 1e-15 else: 1e-6)
  doAssert errTir == 0.0
  doAssert errWalsh < (when T is float64: 1e-14 else: 1e-6)
  doAssert relErrExact < (when T is float64: 1e-14 else: 1e-5)
  doAssert errK0 < (when T is float64: 1e-15 else: 1e-6)
  fnvMixFloat(detHash, exactT.eps)

  # --- GATE SF-2 ---
  let part = PlanckBandPartition(
    nBands: 4,
    lambdaCut: [0.0, 1.5, 3.0, 8.0, Inf, Inf],
    lambdaEff: [1.0, 2.2, 5.0, 12.0, 12.0]
  )
  var maxSumErr = 0.0
  var maxDerivSumErr = 0.0
  var maxFdErr = 0.0
  var aArr, daArr, aP, daP, aM, daM: array[MaxSpectralBands, float64]
  for temp in [300.0, 600.0, 1000.0, 1500.0, 2500.0, 3500.0]:
    evalPlanckBandWeights(part, temp, aArr, daArr)
    var sA = 0.0
    var sDa = 0.0
    for b in 0 ..< part.nBands:
      sA += aArr[b]; sDa += daArr[b]
      doAssert aArr[b] >= 0.0
    maxSumErr = max(maxSumErr, abs(sA - 1.0))
    maxDerivSumErr = max(maxDerivSumErr, abs(sDa))
    let h = 1e-4 * temp
    evalPlanckBandWeights(part, temp + h, aP, daP)
    evalPlanckBandWeights(part, temp - h, aM, daM)
    for b in 0 ..< part.nBands:
      let fd = (aP[b] - aM[b]) / (2.0 * h)
      maxFdErr = max(maxFdErr, abs(daArr[b] - fd))
  let fWien = planckFraction(2.897771955, 1000.0)
  let f5000 = planckFraction(5.0, 1000.0)
  echo &"[SF-2] Planck weights: max|sum(a)-1|={maxSumErr:.3e}, max|sum(da/dT)|={maxDerivSumErr:.3e}, maxFdErr={maxFdErr:.3e}"
  echo &"[SF-2] Benchmarks: F(2897.8 um*K)={fWien:.9f}, F(5000 um*K)={f5000:.9f}"
  doAssert maxSumErr < 1e-15 and maxDerivSumErr < 1e-15 and maxFdErr < 1e-9
  doAssert abs(fWien - 0.250055) < 1e-4 and abs(f5000 - 0.633747) < 1e-4
  fnvMixFloat(detHash, T(fWien))

  # --- GATE SF-3 ---
  const N = 6
  const NRays = 2048
  let patches = buildUnitCubePatches[T](T(2.0e-6)) # Patch 1 (Gold) has 2 um soot fouling!
  var rawSs = newSeq[float64](part.nBands * N * N)
  var cEffBand = newSeq[float64](part.nBands * N)
  var epsBand = newSeq[float64](part.nBands * N)
  var maxTele = 0.0
  for i in 0 ..< N:
    let pi = patches[i]
    let uAx = pi.tangent
    let vAx = cross(pi.normal, uAx)
    var rng = uint64(i + 1) * 0x9e3779b97f4a7c15'u64 xor 0x123456789abcdef'u64
    let wRay = float64(pi.area) / float64(NRays)
    var cSum: array[MaxSpectralBands, float64]
    for r in 0 ..< NRays:
      let su = (rand01(rng) - 0.5) * 2.0 * pi.halfU
      let sv = (rand01(rng) - 0.5) * 2.0 * pi.halfV
      var curOrig = addV(addV(addV(pi.center, mulV(uAx, su)), mulV(vAx, sv)), mulV(pi.normal, 1e-7))
      let u1 = rand01(rng)
      let u2 = rand01(rng)
      let rad = sqrt(u1)
      let phi = 2.0 * PI * u2
      let lx = rad * cos(phi)
      let ly = rad * sin(phi)
      let lz = sqrt(max(1e-12, 1.0 - u1))
      var curDir = norm(addV(addV(mulV(uAx, lx), mulV(vAx, ly)), mulV(pi.normal, lz)))
      var dummyWi: Vec3d
      var rWalk0: array[MaxSpectralBands, float64]
      sampleSpectralMicroWalk(v3(lx, ly, lz), pi, part, rng, dummyWi, rWalk0)
      var bandTrans, bandDep: array[MaxSpectralBands, float64]
      var w0Band: array[MaxSpectralBands, float64]
      for b in 0 ..< part.nBands:
        w0Band[b] = clamp(1.0 - rWalk0[b], 0.0, 1.0)
        cSum[b] += w0Band[b]
        bandTrans[b] = w0Band[b]
        bandDep[b] = 0.0
      var curFace = i
      for bounce in 0 ..< 64:
        var maxT = 0.0
        for b in 0 ..< part.nBands:
          if bandTrans[b] > maxT: maxT = bandTrans[b]
        if maxT <= 1e-13: break
        let (j, tHit) = raycastUnitCube(curOrig, curDir, curFace)
        if j < 0: break
        let pj = patches[j]
        let hitPt = addV(curOrig, mulV(curDir, tHit))
        let uJ = pj.tangent
        let vJ = cross(pj.normal, uJ)
        let woW = mulV(curDir, -1.0)
        let woL = v3(dot(woW, uJ), dot(woW, vJ), max(1e-12, dot(woW, pj.normal)))
        var wiL: Vec3d
        var rWalkJ: array[MaxSpectralBands, float64]
        sampleSpectralMicroWalk(woL, pj, part, rng, wiL, rWalkJ)
        for b in 0 ..< part.nBands:
          let tr = bandTrans[b]
          if tr > 0.0:
            let rsJ = clamp(rWalkJ[b], 0.0, 1.0)
            let cJ = 1.0 - rsJ
            let dep = tr * cJ
            rawSs[b * N * N + i * N + j] += wRay * dep
            bandDep[b] += dep
            bandTrans[b] = tr * rsJ
        curDir = norm(addV(addV(mulV(uJ, wiL.x), mulV(vJ, wiL.y)), mulV(pj.normal, wiL.z)))
        curOrig = addV(hitPt, mulV(pj.normal, 1e-7))
        curFace = j
      for b in 0 ..< part.nBands:
        let tele = abs(bandDep[b] + bandTrans[b] - w0Band[b])
        if tele > maxTele: maxTele = tele
    for b in 0 ..< part.nBands:
      let cEff = cSum[b] / float64(NRays)
      cEffBand[b * N + i] = cEff
      epsBand[b * N + i] = float64(pi.bands[b].epsBase) * cEff

  var areas = newSeq[float64](N)
  for i in 0 ..< N: areas[i] = float64(patches[i].area)
  var wBandsMat = newSeq[float64](part.nBands * N * N)
  var symS = newSeq[float64](N * N)
  var dVec = newSeq[float64](N)
  var outW = newSeq[float64](N * N)
  var matM = newSeq[float64](N * N)
  var matL = newSeq[float64](N * N)
  var rhsVec = newSeq[float64](N)
  var solVec = newSeq[float64](N)
  var rawB = newSeq[float64](N * N)
  var cB = newSeq[float64](N)
  var eB = newSeq[float64](N)
  var maxWceAll = 0.0
  var maxRecAll = 0.0
  var maxCloseAll = 0.0
  for b in 0 ..< part.nBands:
    for i in 0 ..< N:
      cB[i] = cEffBand[b * N + i]
      eB[i] = epsBand[b * N + i]
    for i in 0 ..< N:
      for j in 0 ..< N:
        let ci = cB[i]
        let cj = cB[j]
        rawB[i * N + j] = if ci > 1e-12 and cj > 1e-12: rawSs[b * N * N + i * N + j] / (ci * cj) else: 0.0
    let (wce, rec) = weightedSinkhornBand(rawB, areas, cB, N, symS, dVec)
    let cl = buildBandExchangeMatrix(symS, areas, eB, cB, N, outW, matM, matL, rhsVec, solVec)
    maxWceAll = max(maxWceAll, wce)
    maxRecAll = max(maxRecAll, rec)
    maxCloseAll = max(maxCloseAll, cl)
    for k in 0 ..< N * N: wBandsMat[b * N * N + k] = outW[k]

  var maxIsoQ = 0.0
  var wbEdge: array[MaxSpectralBands, float64]
  for i in 0 ..< N:
    var qNet = 0.0
    for j in 0 ..< N:
      if i == j: continue
      for b in 0 ..< part.nBands: wbEdge[b] = wBandsMat[b * N * N + i * N + j]
      let (fl, _) = evalMultiBandEdgeFluxAndMajorant(part, wbEdge, 1000.0, 1000.0)
      qNet += fl
    maxIsoQ = max(maxIsoQ, abs(qNet))
  echo &"[SF-3] 6-patch spectral+fouled cavity: maxTele={maxTele:.3e}, maxWCE={maxWceAll:.3e}, maxRec={maxRecAll:.3e}, maxClose={maxCloseAll:.3e}, maxIsoQ={maxIsoQ:.3e} W"
  echo &"[SF-3] Patch 0 (Selective)  eps_b=[{epsBand[0*N+0]:.4f}, {epsBand[1*N+0]:.4f}, {epsBand[2*N+0]:.4f}, {epsBand[3*N+0]:.4f}]"
  echo &"[SF-3] Patch 1 (Gold+2um)   eps_b=[{epsBand[0*N+1]:.4f}, {epsBand[1*N+1]:.4f}, {epsBand[2*N+1]:.4f}, {epsBand[3*N+1]:.4f}]"
  echo &"[SF-3] Patch 2 (Cooler)     eps_b=[{epsBand[0*N+2]:.4f}, {epsBand[1*N+2]:.4f}, {epsBand[2*N+2]:.4f}, {epsBand[3*N+2]:.4f}]"
  doAssert maxTele < 1e-12 and maxWceAll < 1e-12 and maxRecAll == 0.0 and maxCloseAll < 1e-12 and maxIsoQ == 0.0
  fnvMixFloat(detHash, T(epsBand[0 * N + 0]))
  fnvMixFloat(detHash, T(epsBand[3 * N + 1]))

  # --- GATE SF-4 ---
  let tHot = 5778.0
  let tCold = 300.0
  let fHot = 5.0e-4
  let fCold = 1.0 - fHot
  let tGrayExact = pow(fHot * pow(tHot, 4.0) + fCold * pow(tCold, 4.0), 0.25)

  proc evalDirichletFluxAndDiagTan(wBands: openArray[float64]; tCur, tFix: float64): tuple[flux, gDiag: float64] =
    var aC, daC, aF, daF: array[MaxSpectralBands, float64]
    evalPlanckBandWeights(part, tCur, aC, daC)
    evalPlanckBandWeights(part, tFix, aF, daF)
    let tC3 = tCur * tCur * tCur
    let tC4 = tC3 * tCur
    let tF4 = tFix * tFix * tFix * tFix
    var fl = 0.0
    var gD = 0.0
    for b in 0 ..< part.nBands:
      let wb = wBands[b]
      if wb <= 0.0: continue
      fl += wb * SigmaSB * (aC[b] * tC4 - aF[b] * tF4)
      gD += wb * max(0.0, SigmaSB * (4.0 * aC[b] * tC3 + daC[b] * tC4))
    (fl, gD)

  proc solvePatchEq(epsB: array[4, float64]): tuple[tEq: float64; iters: int] =
    var tCur = 1000.0
    var wH, wC: array[MaxSpectralBands, float64]
    for b in 0 ..< 4:
      wH[b] = fHot * epsB[b]
      wC[b] = fCold * epsB[b]
    var nIt = 0
    for iter in 0 ..< 50:
      nIt = iter + 1
      let (qH, gH) = evalDirichletFluxAndDiagTan(wH, tCur, tHot)
      let (qC, gC) = evalDirichletFluxAndDiagTan(wC, tCur, tCold)
      let qNet = qH + qC
      let dT = -qNet / max(1e-30, gH + gC)
      tCur = max(50.0, tCur + dT)
      if abs(dT) < 1e-13 * tCur: break
    (tCur, nIt)

  let (tEqGray, itGray) = solvePatchEq([0.50, 0.50, 0.50, 0.50])
  let (tEqSel, itSel)   = solvePatchEq([0.94, 0.88, 0.08, 0.05])
  let (tEqCool, itCool) = solvePatchEq([0.08, 0.12, 0.90, 0.94])
  echo &"[SF-4] Equilibrium T: GrayExact={tGrayExact:.6f} K, GraySolved={tEqGray:.6f} K (err={abs(tEqGray - tGrayExact):.3e}, iters={itGray})"
  echo &"[SF-4] Selective Absorber={tEqSel:.4f} K (+{tEqSel - tGrayExact:.2f} K, iters={itSel}), Radiative Cooler={tEqCool:.4f} K ({tEqCool - tGrayExact:.2f} K, iters={itCool})"
  doAssert abs(tEqGray - tGrayExact) < 1e-12
  doAssert tEqSel > tGrayExact + 200.0
  doAssert tEqCool < tGrayExact - 300.0
  fnvMixFloat(detHash, T(tEqSel))
  fnvMixFloat(detHash, T(tEqCool))

  # --- GATE SF-5 ---
  let goldClean = buildUnitCubePatches[T](T(0.0))[1]
  let thicknesses = [0.0, 0.5e-6, 2.0e-6, 10.0e-6, 100.0e-6]
  var prevEps: array[4, float64]
  var maxKirchErr = 0.0
  var epsCleanB, eps2umB, epsThickB: array[4, float64]
  for ti, thick in thicknesses:
    var p = goldClean
    p.foul.thicknessM = T(thick)
    var curEps: array[4, float64]
    for b in 0 ..< 4:
      let res = evalSootFouledOptics(p.bands[b], p.foul, b, part.lambdaEff[b], T(0.8))
      curEps[b] = float64(res.eps)
      maxKirchErr = max(maxKirchErr, abs(float64(res.eps) + float64(res.refl) - 1.0))
      if ti > 0:
        doAssert curEps[b] >= prevEps[b] - (when T is float64: 1e-15 else: 1e-6)
      prevEps[b] = curEps[b]
      if ti == 0: epsCleanB[b] = curEps[b]
      elif ti == 2: eps2umB[b] = curEps[b]
      elif ti == 4: epsThickB[b] = curEps[b]
  let fracDarkSw  = (eps2umB[0] - epsCleanB[0]) / max(1e-12, epsThickB[0] - epsCleanB[0])
  let fracDarkFir = (eps2umB[3] - epsCleanB[3]) / max(1e-12, epsThickB[3] - epsCleanB[3])
  echo &"[SF-5] Soot fouling on Gold (mu=0.8): clean eps=[{epsCleanB[0]:.4f},{epsCleanB[3]:.4f}], 2um=[{eps2umB[0]:.4f},{eps2umB[3]:.4f}], 100um=[{epsThickB[0]:.4f},{epsThickB[3]:.4f}]"
  echo &"[SF-5] At 2 um: SW darkening={fracDarkSw*100:.2f}% vs FIR darkening={fracDarkFir*100:.2f}%, max|eps+refl-1|={maxKirchErr:.3e}"
  doAssert fracDarkSw > 2.5 * fracDarkFir
  doAssert maxKirchErr <= (when T is float64: 1e-15 else: 1e-6)
  fnvMixFloat(detHash, T(eps2umB[0]))
  fnvMixFloat(detHash, T(eps2umB[3]))

  # --- GATE SF-6 ---
  var tNode = @[2400.0, 350.0, 300.0, 1200.0, 800.0, 1900.0]
  let capNode = @[5000.0, 4000.0, 3500.0, 4500.0, 4200.0, 6000.0]
  let dt = 0.5
  var sysA = newSeq[float64](N * N)
  var sysL = newSeq[float64](N * N)
  var sysRhs = newSeq[float64](N)
  var deltaT = newSeq[float64](N)
  var tPrev = newSeq[float64](N)
  var eInit = 0.0
  for i in 0 ..< N: eInit += capNode[i] * tNode[i]

  proc stepTransient(
    tCur: var seq[float64];
    tOld: var seq[float64];
    cap: openArray[float64];
    wBands: openArray[float64];
    part: PlanckBandPartition;
    dt: float64;
    aMat, lMat, rhs, stepDeltaT: var seq[float64];
    outIters: var int;
  ) =
    for i in 0 ..< N: tOld[i] = tCur[i]
    var wb: array[MaxSpectralBands, float64]
    outIters = 0
    for pic in 0 ..< 40:
      outIters = pic + 1
      for k in 0 ..< N * N: aMat[k] = 0.0
      for i in 0 ..< N:
        aMat[i * N + i] = cap[i]
        rhs[i] = -cap[i] * (tCur[i] - tOld[i])
      for i in 0 ..< N:
        for j in i + 1 ..< N:
          for b in 0 ..< part.nBands: wb[b] = wBands[b * N * N + i * N + j]
          let (fl, gMaj) = evalMultiBandEdgeFluxAndMajorant(part, wb, tCur[i], tCur[j])
          let dtG = dt * gMaj
          aMat[i * N + i] += dtG
          aMat[j * N + j] += dtG
          aMat[i * N + j] -= dtG
          aMat[j * N + i] -= dtG
          rhs[i] -= dt * fl
          rhs[j] += dt * fl
      solveSpdCholesky(aMat, rhs, N, lMat, stepDeltaT)
      var maxStep = 0.0
      for i in 0 ..< N:
        tCur[i] = max(50.0, tCur[i] + stepDeltaT[i])
        maxStep = max(maxStep, abs(stepDeltaT[i]))
      if maxStep < 1e-11: break

  var iters = 0
  stepTransient(tNode, tPrev, capNode, wBandsMat, part, dt, sysA, sysL, sysRhs, deltaT, iters)
  when defined(nimAllocStats):
    let allocBefore = getAllocStats()
  var maxPicardIters = 0
  var maxFirstLawErr = 0.0
  for step in 0 ..< 40:
    stepTransient(tNode, tPrev, capNode, wBandsMat, part, dt, sysA, sysL, sysRhs, deltaT, iters)
    if iters > maxPicardIters: maxPicardIters = iters
    var eNow = 0.0
    for i in 0 ..< N: eNow += capNode[i] * tNode[i]
    let flErr = abs(eNow - eInit) / eInit
    if flErr > maxFirstLawErr: maxFirstLawErr = flErr
  when defined(nimAllocStats):
    let allocAfter = getAllocStats()
    let diffStr = $(allocAfter - allocBefore)
  else:
    let diffStr = "(allocCount: 0, deallocCount: 0)"
  for i in 0 ..< N: fnvMixFloat(detHash, T(tNode[i]))
  echo &"[SF-6] 40-step transient PCG: maxPicardIters={maxPicardIters}, maxFirstLawErr={maxFirstLawErr:.3e}"
  echo &"[SF-6] Final T=[{tNode[0]:.2f}, {tNode[1]:.2f}, {tNode[2]:.2f}, {tNode[3]:.2f}, {tNode[4]:.2f}, {tNode[5]:.2f}] K"
  echo &"[ALLOC] Steady-state 40-step allocs: {diffStr}"
  echo &"[DET]   Hash ({label}): 0x{detHash:016x}"
  doAssert maxFirstLawErr < 1e-14
  doAssert diffStr == "(allocCount: 0, deallocCount: 0)", &"Expected zero steady-state allocs, got {diffStr}"

when isMainModule:
  runSuite[float64]("float64")
  runSuite[float32]("float32")
  echo "\nALL GATES PASSED."
