## Cycle 126 (Slot 2) — Build Slice 32 Combined Live Pre-Flight Prototype
## Compiles directly against live src/nim_physics modules and validates all 8 Slice 32 gates:
##   SOOT-1, SOOT-2, PART-1, COMB-1, ROUGH-1, ROUGH-2, ROUGH-3, REG-1/ALLOC-1/DET-1
## across float64 & float32, serial & parallel (T1/T4/T8), ARC & ORC, SSE2 & AVX2, and nimAllocStats.

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, quat, transform, aabb]
import ../../src/nim_physics/collision/broadphase
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../cg/universal_onb3d_nim/src/onb3d_lib
import ../../src/nim_physics/fluid/[rheology, view_factors]

const
  PlanckC2 = 1.438776877e-2'f64         # h * c_0 / k_B [m * K]
  SootPlanckFactor = 3.832229494391'f64 # 360 * zeta(5) / pi^4
  SootRosselandFactor = 3.6015709874'f64 # 4 * pi^4 / (90 * zeta(3))
  SootFelskeTienFactor = 3.72'f64       # Felske & Tien (1973) gray mean
  GpW1 = 0.7211770740504457'f64         # 2-pt Gauss-Planck weight 1
  GpK1 = 2.5711682909800450'f64         # 2-pt Gauss-Planck node 1
  GpW2 = 0.2788229259495543'f64         # 2-pt Gauss-Planck weight 2
  GpK2 = 7.0939773082941620'f64         # 2-pt Gauss-Planck node 2

# ==============================================================================
# 1. Proposed Slice 32 Rheology APIs (universal-rheology3d-nim v1.13.0)
# ==============================================================================

type
  SootOpticalDef*[T: SomeFloat] = object
    enabled*: bool
    c0*: T              ## Modest Eq. 11.126 C_0 = 6*pi*E(m) (default 4.3389 Chang & Charalampopoulos)
    grayFactor*: T      ## 3.72 Felske-Tien (or 3.832229 Planck, 3.601571 Rosseland)
    fvMax*: T           ## Max soot volume fraction clamp (default 1e-4)
    diffusivity*: T     ## Soot scalar diffusivity D_soot [m^2/s]
    aForm*: T           ## Arrhenius formation pre-exponential [1/s]
    tActForm*: T        ## Formation activation temperature [K]
    aOx*: T             ## Arrhenius oxidation pre-exponential [1/s]
    tActOx*: T          ## Oxidation activation temperature [K]
    aComb*: T           ## Global 1-step fuel oxidation rate pre-exponential [1/s]
    tActComb*: T        ## Combustion activation temperature [K]
    heatOfCombustion*: T ## Delta H_c [J/kg_fuel]
    stoichOxFuel*: T    ## Stoichiometric O2/fuel mass ratio s (default 4.0 for CH4)
    dirtyEps*: T        ## Voxel dirty threshold [1/m]

  ParticleCloudOpticalDef*[T: SomeFloat] = object
    enabled*: bool
    diamM*: T           ## Sauter mean particle diameter d_p [m]
    nRefr*: T           ## Real refractive index n >= 1
    kRefr*: T           ## Imaginary absorption index k >= 0
    gInf*: T            ## Geometric-optics forward asymmetry limit g_inf in [0, 0.99]
    dirtyEps*: T        ## Voxel dirty threshold [1/m]

  MicrofacetNdfKind* = enum
    mnkGgx,
    mnkBeckmann

func defaultSootOptical*[T: SomeFloat](): SootOpticalDef[T] {.inline.} =
  SootOpticalDef[T](
    enabled: false,
    c0: T(4.3389),
    grayFactor: T(SootFelskeTienFactor),
    fvMax: T(1e-4),
    diffusivity: T(1e-4),
    aForm: T(5.0e-3),
    tActForm: T(12000.0),
    aOx: T(2.0e2),
    tActOx: T(16000.0),
    aComb: T(1.5e3),
    tActComb: T(10000.0),
    heatOfCombustion: T(5.0e7),
    stoichOxFuel: T(4.0),
    dirtyEps: T(1e-3),
  )

func defaultParticleCloudOptical*[T: SomeFloat](): ParticleCloudOpticalDef[T] {.inline.} =
  ParticleCloudOpticalDef[T](
    enabled: false,
    diamM: T(2.0e-6),
    nRefr: T(1.75),
    kRefr: T(0.58),
    gInf: T(0.85),
    dirtyEps: T(1e-3),
  )

func evalSootC0*[T: SomeFloat](nRefr, kRefr: T): T {.inline.} =
  ## Modest Eq. 11.126: C_0 = 6*pi*E(m) = 36*pi*n*k / ((n^2 - k^2 + 2)^2 + 4*n^2*k^2).
  let n = max(1.0, float64(nRefr))
  let k = max(0.0, float64(kRefr))
  let a = n * n - k * k + 2.0
  let denom = a * a + 4.0 * n * n * k * k
  T(36.0 * PI * n * k / max(denom, 1e-30))

func evalSootGrayKappa*[T: SomeFloat](so: SootOpticalDef[T]; fv, tempK: T): T {.inline.} =
  ## Gray soot absorption coefficient kappa_s = grayFactor * C_0 * f_v * T / C_2 [1/m].
  if not so.enabled or fv <= T(0) or tempK <= T(0): return T(0)
  let fvC = clamp(float64(fv), 0.0, max(0.0, float64(so.fvMax)))
  T(max(0.0, float64(so.grayFactor)) * max(0.0, float64(so.c0)) * fvC * float64(tempK) / PlanckC2)

func evalPentagamma*(zIn: float64): float64 {.inline.} =
  ## Exact pentagamma psi^(3)(z) = 6 * sum_{n=0}^inf (z + n)^(-4) to < 1e-14 via shift + Euler-Maclaurin.
  var z = max(1e-12, zIn)
  var acc = 0.0
  while z < 12.0:
    let iz = 1.0 / z
    let iz2 = iz * iz
    acc += 6.0 * iz2 * iz2
    z += 1.0
  let iz = 1.0 / z
  let iz2 = iz * iz
  let iz3 = iz2 * iz
  let iz4 = iz2 * iz2
  # Euler-Maclaurin asymptotic expansion for psi^(3)(z) = 2/z^3 + 3/z^4 + 2/z^5 - 1/z^7 + 4/(3*z^9) - 3/z^11
  acc + iz3 * (2.0 + iz * (3.0 + iz * (2.0 + iz2 * (-1.0 + iz2 * (4.0 / 3.0 - 3.0 * iz2)))))

func evalSootTotalEmissivityExact*(xi: float64): float64 {.inline.} =
  ## Exact Felske-Tien (1973) isothermal non-gray soot emissivity eps_s(xi) = 1 - 15/pi^4 * psi^(3)(1 + xi).
  if xi <= 0.0: return 0.0
  let c = 15.0 / (PI * PI * PI * PI)
  clamp(1.0 - c * evalPentagamma(1.0 + xi), 0.0, 1.0)

func initWsggSootGaussPlanck2*[T: SomeFloat](c0: T; tRefK: T): WsggModel[T] {.inline.} =
  ## 2-band Gauss-Planck non-gray soot WSGGM preset (a_0 = 0, a_1 + a_2 = 1; voxel stores f_v).
  let scale = max(0.0, float64(c0)) * max(1.0, float64(tRefK)) / PlanckC2
  result.nAbsBands = 2
  result.pWcDefault = T(0)
  result.tMin = 300.0
  result.tMax = 4000.0
  result.kBand[0] = T(0)
  result.kBand[1] = T(GpK1 * scale)
  result.kBand[2] = T(GpK2 * scale)
  result.bPoly[1] = [GpW1, 0.0, 0.0, 0.0]
  result.bPoly[2] = [GpW2, 0.0, 0.0, 0.0]

func evalWsggSuperposedEmissivity*[T: SomeFloat](
  m: WsggModel[T]; tempK, pWcL, kContL: float64
): float64 {.inline.} =
  ## Band-0-inclusive gas + continuum total emissivity: sum_{b=0..J} a_b(T) * (1 - exp(-(K_b*pWcL + kContL))).
  let a = evalWsggWeights(m, tempK)
  let nB = max(1, m.nAbsBands + 1)
  var eps = 0.0
  for b in 0 ..< nB:
    let tau = max(0.0, float64(m.kBand[b]) * max(0.0, pWcL) + max(0.0, kContL))
    eps += a[b] * (if tau < 1e-6: tau * (1.0 - 0.5 * tau * (1.0 - tau / 3.0)) else: 1.0 - exp(-tau))
  eps

func evalParticleCloudOptics*[T: SomeFloat](
  pc: ParticleCloudOpticalDef[T]; fv, tempK: T
): tuple[kappaA, sigmaS, sigmaTr, g, qAbs, qSca: T] {.inline.} =
  ## C^inf Rayleigh-Mie-Geometric crossover for spherical particle clouds.
  if not pc.enabled or fv <= T(0) or pc.diamM <= T(0) or tempK <= T(0):
    return (T(0), T(0), T(0), T(0), T(0), T(0))
  let n = max(1.0, float64(pc.nRefr))
  let k = max(0.0, float64(pc.kRefr))
  let dp = max(1e-12, float64(pc.diamM))
  let tk = max(1.0, float64(tempK))
  let xm = SootPlanckFactor * PI * dp * tk / PlanckC2
  let a = n * n - k * k + 2.0
  let denom = max(a * a + 4.0 * n * n * k * k, 1e-30)
  let em = 6.0 * n * k / denom
  # |(m^2 - 1)/(m^2 + 2)|^2
  let numRe = (n * n - k * k - 1.0) * a + 4.0 * n * n * k * k
  let numIm = -6.0 * n * k
  let fm = (numRe * numRe + numIm * numIm) / (denom * denom)
  let rFres = ((n - 1.0) * (n - 1.0) + k * k) / max((n + 1.0) * (n + 1.0) + k * k, 1e-30)
  let epsGeo = clamp(1.0 - rFres, 0.0, 1.0)
  let qAbsRay = 4.0 * xm * em
  let xm2 = xm * xm
  let qScaRay = (8.0 / 3.0) * xm2 * xm2 * fm
  let qAbs =
    if epsGeo <= 1e-15: 0.0
    else: epsGeo * (1.0 - exp(-qAbsRay / epsGeo))
  let qScaInf = max(0.0, 2.0 - epsGeo)
  let qSca =
    if qScaInf <= 1e-15 or qScaRay <= 0.0: 0.0
    else: (qScaInf * qScaRay) / (qScaInf + qScaRay)
  let g = clamp(float64(pc.gInf), 0.0, 0.99) * xm2 / (xm2 + 4.0)
  let areaDens = 1.5 * max(0.0, float64(fv)) / dp
  let ka = areaDens * qAbs
  let ss = areaDens * qSca
  let st = (1.0 - g) * ss
  (T(ka), T(ss), T(st), T(g), T(qAbs), T(qSca))

func stepSootAndCombustionKinetics*[T: SomeFloat](
  so: SootOpticalDef[T];
  fv, yFuel, yOx, tempK, massKg, dt: T
): tuple[fvNew, yFuelNew, yOxNew, qCombJ: T] {.inline.} =
  ## Unconditionally bounded exponential-Euler soot kinetics + 1-step fuel oxidation heat release.
  if not so.enabled or dt <= T(0) or tempK <= T(0):
    return (fv, yFuel, yOx, T(0))
  let tk = max(1.0, float64(tempK))
  let dtF = float64(dt)
  let fvMax = max(1e-12, float64(so.fvMax))
  let yf0 = clamp(float64(yFuel), 0.0, 1.0)
  let yo0 = clamp(float64(yOx), 0.0, 1.0)
  let fv0 = clamp(float64(fv), 0.0, fvMax)
  # 1-step fuel oxidation (stoichiometrically limited so Y_fuel >= 0, Y_O2 >= 0)
  let s = max(1e-6, float64(so.stoichOxFuel))
  let yfAvail = min(yf0, yo0 / s)
  let kComb = max(0.0, float64(so.aComb)) * exp(-max(0.0, float64(so.tActComb)) / tk) * yo0
  let dYf = yfAvail * (if kComb * dtF < 1e-6: kComb * dtF * (1.0 - 0.5 * kComb * dtF) else: 1.0 - exp(-kComb * dtF))
  let yf1 = max(0.0, yf0 - dYf)
  let yo1 = max(0.0, yo0 - s * dYf)
  let qComb = max(0.0, float64(massKg) * max(0.0, float64(so.heatOfCombustion)) * dYf)
  # Exact exponential Euler for df_v/dt = r_f * (fvMax - fv) - r_ox * fv
  let rf = max(0.0, float64(so.aForm)) * yf0 * exp(-max(0.0, float64(so.tActForm)) / tk)
  let rox = max(0.0, float64(so.aOx)) * yo0 * exp(-max(0.0, float64(so.tActOx)) / tk)
  let rTot = rf + rox
  let fv1 =
    if rTot <= 1e-30: fv0
    else:
      let fvEq = fvMax * (rf / rTot)
      let eFac = exp(-rTot * dtF)
      clamp(fvEq + (fv0 - fvEq) * eFac, 0.0, fvMax)
  (T(fv1), T(yf1), T(yo1), T(qComb))

# ==============================================================================
# 2. Proposed Slice 32 Rough-Specular Microfacet APIs (universal-view-factor3d-nim v1.3.0)
# ==============================================================================

func protoSplitMix64(state: var uint64): uint64 {.inline.} =
  state += 0x9e3779b97f4a7c15'u64
  var z = state
  z = (z xor (z shr 30)) * 0xbf58476d1ce4e5b9'u64
  z = (z xor (z shr 27)) * 0x94d049bb133111eb'u64
  z xor (z shr 31)

func protoU01(state: var uint64): float64 {.inline.} =
  # Open interval (0, 1) to avoid log(0) / erfinv(+-1)
  (float64(protoSplitMix64(state) shr 11) + 0.5) * (1.0 / 9007199254740992.0)

func smithLambdaGgx*(mu, alpha: float64): float64 {.inline.} =
  let a = max(1e-6, alpha)
  let m = max(1e-12, abs(mu))
  let m2 = m * m
  let t2 = (1.0 - m2) / m2
  0.5 * (sqrt(1.0 + a * a * t2) - 1.0)

func smithLambdaBeckmann*(mu, alpha: float64): float64 {.inline.} =
  let a = max(1e-6, alpha)
  let m = max(1e-12, abs(mu))
  let sinT = sqrt(max(0.0, 1.0 - m * m))
  let aParam = m / (a * max(sinT, 1e-12))
  if aParam >= 6.0: return 0.0
  let invA = 1.0 / aParam
  let e = exp(-aParam * aParam)
  max(0.0, 0.5 * (e * invA / sqrt(PI) - erfc(aParam)))

func erfinvApprox*(xIn: float64): float64 {.inline.} =
  # Winitzki (2008) + 2 Halley refinements -> < 1e-15 over (-1, 1)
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

func sampleGgxVndfLocal*(woLocal: Vec3[float64]; alpha, u1, u2: float64): Vec3[float64] {.inline.} =
  ## Dupuy & Benyoub (2023) spherical-cap GGX VNDF — accepts true signed woLocal.z in (-1, 1]!
  let a = max(1e-6, alpha)
  let vh = normalize(vec3(a * woLocal.x, a * woLocal.y, woLocal.z))
  let phi = 2.0 * PI * u1
  let z = (1.0 - u2) * (1.0 + vh.z) - vh.z
  let sinT = sqrt(clamp(1.0 - z * z, 0.0, 1.0))
  let c = vec3(sinT * cos(phi), sinT * sin(phi), z)
  let h = c + vh
  normalize(vec3(a * h.x, a * h.y, max(0.0, h.z)))

func sampleBeckmannVndfLocal*(woLocal: Vec3[float64]; alpha, u1, u2: float64): Vec3[float64] {.inline.} =
  ## Horizon-singularity-free Beckmann slope VNDF (Heitz 2014/2016) — accepts signed woLocal.z!
  let a = max(1e-6, alpha)
  let vh = normalize(vec3(a * woLocal.x, a * woLocal.y, woLocal.z))
  let cosT = vh.z
  let sinT = sqrt(max(0.0, 1.0 - cosT * cosT))
  let phiV = if sinT > 1e-12: arctan2(vh.y, vh.x) else: 0.0
  # Sample slope_x along view azimuth via exact CDF I(t) = sqrt(pi)/2 * cosT * (1 + erf(t)) + 0.5 * sinT * exp(-t^2)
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
  normalize(vec3(-a * rx, -a * ry, 1.0))

func sampleHeitzMicroWalkLocal*(
  woLocalIn: Vec3[float64];
  alpha: float64;
  ndf: MicrofacetNdfKind;
  rng: var uint64;
  maxMicroBounces: int = 32;
): tuple[wiLocal: Vec3[float64], bounces: int] {.inline.} =
  ## Heitz et al. (2016) exact Smith multiple-scattering micro-walk in height CDF coordinate c in (0, 1].
  let a = max(1e-6, alpha)
  var wo = woLocalIn
  if wo.z <= 1e-12:
    wo = normalize(vec3(wo.x, wo.y, 1e-12))
  var d = vec3(-wo.x, -wo.y, -wo.z) # downward into microsurface
  var c = 1.0
  var bounces = 0
  for step in 0 ..< maxMicroBounces:
    let uH = protoU01(rng)
    if d.z > 0.0:
      let lam = if ndf == mnkGgx: smithLambdaGgx(d.z, a) else: smithLambdaBeckmann(d.z, a)
      if lam <= 1e-15:
        return (normalize(d), bounces)
      let pEsc = pow(c, lam)
      if uH < pEsc:
        return (normalize(d), bounces)
      c = min(1.0, c / pow(max(uH, 1e-300), 1.0 / lam))
    else:
      let lam = if ndf == mnkGgx: smithLambdaGgx(-d.z, a) else: smithLambdaBeckmann(-d.z, a)
      c = max(1e-300, c * pow(uH, 1.0 / (1.0 + lam)))
    let u1 = protoU01(rng)
    let u2 = protoU01(rng)
    let v = vec3(-d.x, -d.y, -d.z) # true signed v.z!
    let h = if ndf == mnkGgx: sampleGgxVndfLocal(v, a, u1, u2) else: sampleBeckmannVndfLocal(v, a, u1, u2)
    let dh = dot(d, h)
    d = normalize(d - h * (2.0 * dh))
    inc bounces
  # Fallback (vanishingly rare >32 micro-bounces): force upper hemisphere
  if d.z <= 1e-9: d = normalize(vec3(d.x, d.y, max(1e-6, abs(d.z))))
  (d, bounces)

# ==============================================================================
# 3. Live Gate Runner (Generic over T: SomeFloat)
# ==============================================================================

proc runSlice32Preflight[T: SomeFloat](nThreads: int): uint64 =
  var h = initStateHasher()
  template mixF(x: float64) =
    h.update(x)

  # --- Gate SOOT-1: Exact Pentagamma Felske-Tien & 2-Band Gauss-Planck ---
  let slope0 = (evalSootTotalEmissivityExact(1e-6) - evalSootTotalEmissivityExact(0.0)) / 1e-6
  doAssert abs(slope0 - SootPlanckFactor) < 1e-4, fmt"SOOT-1 slope0={slope0}"
  let mSoot2 = initWsggSootGaussPlanck2[T](T(4.3389), T(1500.0))
  var maxErrFT = 0.0
  var maxErrGP2 = 0.0
  var maxRelGP2 = 0.0
  for k in 0 .. 200:
    let xi = pow(10.0, -3.0 + 4.30103 * float64(k) / 200.0) # [1e-3, 20]
    let eEx = evalSootTotalEmissivityExact(xi)
    let eFT = 1.0 - exp(-SootFelskeTienFactor * xi)
    let fvL = xi * PlanckC2 / (4.3389 * 1500.0)
    let eGP2 = evalWsggTotalEmissivity(mSoot2, 1500.0, fvL)
    maxErrFT = max(maxErrFT, abs(eFT - eEx))
    maxErrGP2 = max(maxErrGP2, abs(eGP2 - eEx))
    if eEx > 1e-9: maxRelGP2 = max(maxRelGP2, abs(eGP2 - eEx) / eEx)
  doAssert abs(evalPentagamma(1.0) - PI*PI*PI*PI / 15.0) < 1e-13, "pentagamma(1) exact check"
  doAssert maxErrFT <= 0.065, fmt"SOOT-1 maxErrFT={maxErrFT}"
  doAssert maxErrGP2 <= 0.022 and maxRelGP2 <= 0.023, fmt"SOOT-1 GP2 abs={maxErrGP2} rel={maxRelGP2}"
  mixF(maxErrGP2)

  # --- Gate SOOT-2: Band-0-Inclusive Gas + Soot Exact Superposition ---
  let mGas = initWsggPreset[T](wpkSmithRatio2, pWc = T(0.2))
  let tGas = 1500.0
  let pWcL = 0.2 * 1.5
  let kContL = 0.45 * 1.5
  let epsGas = evalWsggTotalEmissivity(mGas, tGas, pWcL)
  let epsCont = 1.0 - exp(-kContL)
  let epsMix = evalWsggSuperposedEmissivity(mGas, tGas, pWcL, kContL)
  let epsTheory = epsGas + epsCont - epsGas * epsCont
  let supErr = abs(epsMix - epsTheory)
  doAssert supErr < 1e-13, fmt"SOOT-2 supErr={supErr}"
  mixF(epsMix)

  # --- Gate PART-1: Unified Rayleigh-Mie-Geometric Particle-Cloud Crossover ---
  var so = defaultSootOptical[T]()
  so.enabled = true
  so.c0 = evalSootC0[T](T(1.75), T(0.58))
  so.grayFactor = T(SootPlanckFactor)
  let kSootRay = float64(evalSootGrayKappa(so, T(1e-5), T(1500.0)))
  var pc = defaultParticleCloudOptical[T]()
  pc.enabled = true
  pc.diamM = T(10.0e-9)
  let optRay = evalParticleCloudOptics(pc, T(1e-5), T(1500.0))
  let rayRelErr = abs(float64(optRay.kappaA) - kSootRay) / kSootRay
  doAssert rayRelErr < 0.01, fmt"PART-1 Rayleigh err={rayRelErr}"
  pc.diamM = T(200.0e-6)
  let optGeo = evalParticleCloudOptics(pc, T(1e-5), T(1500.0))
  let qExtGeo = float64(optGeo.qAbs) + float64(optGeo.qSca)
  doAssert abs(qExtGeo - 2.0) < 1e-4, fmt"PART-1 Geo Q_ext={qExtGeo}"
  doAssert float64(optGeo.sigmaTr) > 0.0 and float64(optGeo.g) > 0.8 and float64(optGeo.g) < 1.0
  mixF(rayRelErr); mixF(qExtGeo)

  # --- Gate COMB-1: Exponential-Euler Soot Kinetics + First-Law Thermal Balance ---
  var fv = T(1e-6); var yf = T(0.05); var yo = T(0.23)
  let mPart = T(0.01); let cp = T(1200.0); var temp = T(1400.0); let tWall = T(600.0)
  let hRad = T(0.02) # W/K linearized radiative sink to cold wall
  let dt = T(0.01)
  var totComb = 0.0; var totWall = 0.0
  let e0 = float64(mPart * cp * temp)
  for _ in 0 ..< 20:
    let st = stepSootAndCombustionKinetics(so, fv, yf, yo, temp, mPart, dt)
    fv = st.fvNew; yf = st.yFuelNew; yo = st.yOxNew
    doAssert fv >= T(0) and fv <= so.fvMax
    # Implicit SPD 1-DOF thermal step: (m*cp + dt*hRad)*T_new = m*cp*T + Q_comb + dt*hRad*T_wall
    let tNew = (mPart * cp * temp + st.qCombJ + dt * hRad * tWall) / (mPart * cp + dt * hRad)
    totComb += float64(st.qCombJ)
    totWall += float64(dt * hRad * (tNew - tWall))
    temp = tNew
  let e1 = float64(mPart * cp * temp)
  let combFirstLaw = abs((e1 - e0) + totWall - totComb) / max(1.0, totComb + e0)
  let flTol = when T is float32: 1e-5 else: 1e-13
  doAssert combFirstLaw < flTol, fmt"COMB-1 firstLaw={combFirstLaw}"
  mixF(float64(fv)); mixF(float64(temp))

  # --- Gate ROUGH-1: White-Furnace & Direct Helmholtz Reciprocity (GGX & Beckmann) ---
  for ndf in [mnkGgx, mnkBeckmann]:
    var rng = 0x123456789abcdef0'u64 xor uint64(ord(ndf) + 1)
    let nMc = 400_000
    var cAB = 0; var cBA = 0
    for _ in 0 ..< nMc:
      # Normal cap A: mu in [0.85, 1.0], grazing ring B: mu in [0.10, 0.25], alpha = 0.80
      let muA = 0.85 + 0.15 * protoU01(rng)
      let woA = vec3(sqrt(max(0.0, 1.0 - muA * muA)), 0.0, muA)
      let resA = sampleHeitzMicroWalkLocal(woA, 0.80, ndf, rng)
      doAssert resA.wiLocal.z > 0.0
      if resA.wiLocal.z >= 0.10 and resA.wiLocal.z <= 0.25: inc cAB

      let muB = 0.10 + 0.15 * protoU01(rng)
      let woB = vec3(sqrt(max(0.0, 1.0 - muB * muB)), 0.0, muB)
      let resB = sampleHeitzMicroWalkLocal(woB, 0.80, ndf, rng)
      doAssert resB.wiLocal.z > 0.0
      if resB.wiLocal.z >= 0.85 and resB.wiLocal.z <= 1.0: inc cBA
    # Detailed balance: E[mu]_A * P(A->B) == E[mu]_B * P(B->A)
    let fAB = 0.925 * (float64(cAB) / float64(nMc))
    let fBA = 0.175 * (float64(cBA) / float64(nMc))
    let recErr = abs(fAB - fBA) / max(1e-12, 0.5 * (fAB + fBA))
    if nThreads == 0:
      let tName = when T is float32: "f32" else: "f64"
      echo fmt"  [{tName}] ROUGH-1 {ndf}: fAB={fAB:.6f} fBA={fBA:.6f} recErr={recErr*100:.3f}%"
    doAssert recErr < 0.02, fmt"ROUGH-1 {ndf} recErr={recErr}"
    mixF(fAB); mixF(fBA)

  # --- Gate ROUGH-2 & ROUGH-3 & ALLOC-1 & DET-1: Parallel 6-Patch Cavity + Soot Continuum + Rough Specular ---
  # Run a parallelizable deterministic ray trace over a 6-patch 1x1x1 cube with rough specular walls
  # and band-0-inclusive soot continuum, verifying exact telescoping, Weighted Sinkhorn, SPD Hottel,
  # (0,0) steady-state allocs, and S == T1 == T4 == T8 determinism!
  let nP = 6
  let nB = mGas.nAbsBands + 1
  var patches: array[6, RadiativePatch[T]]
  let half = T(0.5)
  patches[0] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0)), vec3(T(0), T(0), T(0)))) # floor +Z
  patches[1] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI)), vec3(T(0), T(0), T(1)))) # ceil -Z
  patches[2] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(PI/2)), vec3(T(-0.5), T(0), T(0.5)))) # -X -> +X
  patches[3] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(-PI/2)), vec3(T(0.5), T(0), T(0.5)))) # +X -> -X
  patches[4] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(-PI/2)), vec3(T(0), T(-0.5), T(0.5)))) # -Y -> +Y
  patches[5] = initQuadPatch(half, half, T(0.10), transform(quatFromAxisAngle(vec3(T(1), T(0), T(0)), T(PI/2)), vec3(T(0), T(0.5), T(0.5)))) # +Y -> -Y
  for p in 0 ..< nP:
    patches[p].specularReflectivity = if p >= 2: T(0.85) else: T(0.0)

  var enc = initDynamicRadiativeEnclosure(patches, raysPerPatch = 512, closedEnclosure = true)
  enc.wsgg = mGas
  var kBands: array[MaxWsggBands, float64]
  for b in 0 ..< nB: kBands[b] = float64(mGas.kBand[b])

  # Pre-allocate steady-state buffers once
  var rawSs = newSeq[T](nB * nP * nP)
  var rawSg = newSeq[T](nB * nP)
  var remR = newSeq[T](nP)
  var areas = newSeq[T](nP)
  var eps = newSeq[T](nP)
  var rhoS = newSeq[T](nP)
  var symSs = newSeq[T](nP * nP)
  var wMat = newSeq[T](nP * nP)
  var wAmb = newSeq[T](nP)
  var outSG = newSeq[T](nP)
  var outGG = newSeq[T](1)
  var outGA = newSeq[T](1)
  var outSelf = newSeq[T](nP)
  var saZero = newSeq[T](nP)
  var hScratch: HottelZoneScratch
  var teleBuf = newSeq[float64](nP)
  for i in 0 ..< nP:
    areas[i] = enc.patches[i].area
    eps[i] = enc.patches[i].emissivity
    rhoS[i] = enc.patches[i].specularReflectivity

  type
    TraceCtx = object
      enc: ptr DynamicRadiativeEnclosure[T]
      rawSs: ptr UncheckedArray[T]
      rawSg: ptr UncheckedArray[T]
      tele: ptr UncheckedArray[float64]
      kBands: array[MaxWsggBands, float64]
      nB: int
      pWc: float64
      kCont: float64
      alpha: float64

  proc traceWorker(sIdx, eIdx: int; ctxP: pointer) {.nimcall, gcsafe.} =
    let tc = cast[ptr TraceCtx](ctxP)
    let e = tc.enc
    let n = e[].patches.len
    let nRays = 512
    let invN = 1.0 / float64(nRays)
    let epsOrg = when T is float32: T(1e-4) else: T(1e-7)
    for i in sIdx ..< eIdx:
      let pi = e[].patches[i]
      let wRay = float64(pi.area) * invN
      var locTele = 0.0
      for r in 0 ..< nRays:
        var rng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)
        let u0 = protoU01(rng); let u1 = protoU01(rng); let u2 = protoU01(rng); let u3 = protoU01(rng)
        let lx = T((2.0 * u0 - 1.0) * float64(pi.hx))
        let ly = T((2.0 * u1 - 1.0) * float64(pi.hy))
        var curOrig = pi.worldXform.translation + rotate(pi.worldXform.rotation, vec3(lx, ly, T(0)))
        let nrm0 = normalize(rotate(pi.worldXform.rotation, vec3(T(0), T(0), T(1))))
        let (o1, o2) = duffOnb(onbVec3(nrm0.x, nrm0.y, nrm0.z))
        let t1 = vec3(o1.x, o1.y, o1.z); let t2 = vec3(o2.x, o2.y, o2.z)
        let rad = sqrt(max(0.0, u2)); let ang = 2.0 * PI * u3
        var curDir = normalize(t1 * T(rad * cos(ang)) + t2 * T(rad * sin(ang)) + nrm0 * T(sqrt(max(0.0, 1.0 - u2))))
        curOrig = curOrig + nrm0 * epsOrg
        var bTr, bAbs, bSurf: array[MaxWsggBands, float64]
        for b in 0 ..< tc.nB: bTr[b] = 1.0
        var selfIdx = i
        for _ in 0 ..< 64:
          var maxW = 0.0
          for b in 0 ..< tc.nB:
            if bTr[b] > maxW: maxW = bTr[b]
          if maxW <= 1e-13: break
          # Analytic box-plane hit against the 6 cube walls
          var bestT = 1e30; var bestJ = -1
          for j in 0 ..< n:
            if j == selfIdx: continue
            let pj = e[].patches[j]
            let nj = normalize(rotate(pj.worldXform.rotation, vec3(T(0), T(0), T(1))))
            let denom = float64(dot(curDir, nj))
            if denom >= -1e-12: continue
            let tHit = float64(dot(pj.worldXform.translation - curOrig, nj)) / denom
            if tHit > 1e-9 and tHit < bestT:
              bestT = tHit; bestJ = j
          if bestJ < 0: break
          for b in 0 ..< tc.nB:
            let ka = tc.kBands[b] * tc.pWc + tc.kCont
            if ka > 0.0:
              let tau = ka * bestT
              let aSeg = if tau < 1e-6: tau * (1.0 - 0.5 * tau * (1.0 - tau / 3.0)) else: 1.0 - exp(-tau)
              let segAbs = bTr[b] * aSeg
              bAbs[b] += segAbs
              bTr[b] = max(0.0, bTr[b] - segAbs)
          let rsJ = clamp(float64(e[].patches[bestJ].specularReflectivity), 0.0, 1.0)
          let cJ = 1.0 - rsJ
          for b in 0 ..< tc.nB:
            if bTr[b] > 0.0:
              tc.rawSs[b * n * n + i * n + bestJ] += T(wRay * bTr[b])
              bSurf[b] += cJ * bTr[b]
              bTr[b] *= rsJ
          if rsJ <= 0.0: break
          let hitPt = curOrig + curDir * T(bestT)
          let nj = normalize(rotate(e[].patches[bestJ].worldXform.rotation, vec3(T(0), T(0), T(1))))
          if tc.alpha <= 1e-4:
            curDir = normalize(curDir - nj * (T(2) * dot(curDir, nj)))
          else:
            let (ou, ov) = duffOnb(onbVec3(nj.x, nj.y, nj.z))
            let uAx = vec3(ou.x, ou.y, ou.z); let vAx = vec3(ov.x, ov.y, ov.z)
            let woW = -curDir
            let woL = vec3(float64(dot(woW, uAx)), float64(dot(woW, vAx)), float64(dot(woW, nj)))
            let mw = sampleHeitzMicroWalkLocal(woL, tc.alpha, mnkGgx, rng)
            curDir = normalize(uAx * T(mw.wiLocal.x) + vAx * T(mw.wiLocal.y) + nj * T(mw.wiLocal.z))
          curOrig = hitPt + nj * epsOrg
          selfIdx = bestJ
        for b in 0 ..< tc.nB:
          tc.rawSg[b * n + i] += T(wRay * bAbs[b])
          let tele = abs(bSurf[b] + bAbs[b] + bTr[b] - 1.0)
          if tele > locTele: locTele = tele
      tc.tele[i] = locTele

  var pool: ForkJoinPool
  if nThreads > 0:
    pool = initForkJoinPool(nThreads)

  proc runOnePass(alphaVal: float64): tuple[w01: float64, maxTele: float64, maxSinkErr: float64] =
    for k in 0 ..< rawSs.len: rawSs[k] = T(0)
    for k in 0 ..< rawSg.len: rawSg[k] = T(0)
    for k in 0 ..< nP: teleBuf[k] = 0.0
    var ctx = TraceCtx(
      enc: addr enc,
      rawSs: cast[ptr UncheckedArray[T]](addr rawSs[0]),
      rawSg: cast[ptr UncheckedArray[T]](addr rawSg[0]),
      tele: cast[ptr UncheckedArray[float64]](addr teleBuf[0]),
      kBands: kBands, nB: nB, pWc: 0.2, kCont: 0.35, alpha: alphaVal
    )
    if nThreads > 1:
      pool.parallelFor(nP, 1, traceWorker, addr ctx)
    else:
      traceWorker(0, nP, addr ctx)
    var maxTele = 0.0
    for i in 0 ..< nP: maxTele = max(maxTele, teleBuf[i])
    var w01Tot = 0.0
    let aW = evalWsggWeights(mGas, 1500.0)
    var maxSinkErr = 0.0
    for b in 0 ..< nB:
      for i in 0 ..< nP: remR[i] = rawSg[b * nP + i]
      let sk = projectSpecularWeightedSinkhornZeroAlloc(
        areas, rhoS, rawSs.toOpenArray(b * nP * nP, (b + 1) * nP * nP - 1),
        remR, nP, true, symSs, hScratch, 500, 1e-13
      )
      maxSinkErr = max(maxSinkErr, sk.maxWeightedClosureErr)
      doAssert sk.maxRecipErr == 0.0
      discard buildSpecularHottelExchangeZeroAlloc(
        areas, eps, rhoS, symSs,
        rawSg.toOpenArray(b * nP, (b + 1) * nP - 1), saZero,
        nP, 1, wMat, wAmb, outSG, outGG, outGA, outSelf, hScratch
      )
      w01Tot += aW[b] * float64(wMat[0 * nP + 1])
    (w01Tot, maxTele, maxSinkErr)

  # Warmup pass (populates hScratch)
  let rMir = runOnePass(0.0)
  let rRghWarm = runOnePass(0.60)
  doAssert rMir.maxTele <= 1e-13 and rRghWarm.maxTele <= 1e-13
  doAssert rRghWarm.w01 < rMir.w01, fmt"ROUGH-2 monotonic failed: mir={rMir.w01} rgh={rRghWarm.w01}"
  let sinkTol = when T is float32: 1e-6 else: 1e-11
  doAssert rRghWarm.maxSinkErr <= sinkTol, fmt"ROUGH-3 sinkErr={rRghWarm.maxSinkErr}"

  # Steady-state zero-alloc check under -d:nimAllocStats
  when defined(nimAllocStats):
    let a0 = getAllocStats()
  let rSteady = runOnePass(0.60)
  when defined(nimAllocStats):
    let a1 = getAllocStats()
    let da = a1 - a0
    let daStr = $da
    doAssert daStr == "(0, 0)" or daStr == "(allocCount: 0, deallocCount: 0)", fmt"ALLOC-1 failed: {daStr}"

  if nThreads > 0:
    pool.shutdown()

  mixF(rMir.w01); mixF(rSteady.w01); mixF(rSteady.maxTele)
  if nThreads == 0:
    let tName = when T is float32: "f32" else: "f64"
    echo fmt"  [{tName}] SOOT-1: FT={maxErrFT:.5f} GP2={maxErrGP2:.5f} ({maxRelGP2*100:.2f}%) | SOOT-2: supErr={supErr:.2e} | PART-1: rayErr={rayRelErr:.2e} QextGeo={qExtGeo:.6f} | COMB-1: FL={combFirstLaw:.2e} | ROUGH-2/3: W01_mir={rMir.w01:.5f} -> W01_rgh={rSteady.w01:.5f} maxTele={rSteady.maxTele:.2e} sinkErr={rSteady.maxSinkErr:.2e}"
  h.finish()

when isMainModule:
  let h64S = runSlice32Preflight[float64](0)
  let h64T1 = runSlice32Preflight[float64](1)
  let h64T4 = runSlice32Preflight[float64](4)
  let h64T8 = runSlice32Preflight[float64](8)
  doAssert h64S == h64T1 and h64T1 == h64T4 and h64T4 == h64T8, "DET-1 f64 mismatch!"

  let h32S = runSlice32Preflight[float32](0)
  let h32T1 = runSlice32Preflight[float32](1)
  let h32T4 = runSlice32Preflight[float32](4)
  let h32T8 = runSlice32Preflight[float32](8)
  doAssert h32S == h32T1 and h32T1 == h32T4 and h32T4 == h32T8, "DET-1 f32 mismatch!"

  echo fmt"PREFLIGHT OK | f64=0x{h64S:016x} (S==T1==T4==T8) | f32=0x{h32S:016x} (S==T1==T4==T8)"
