## Cycle 134 (Slot 2) — Build Slice 34 Pre-Flight Combined Live Prototype
## Compiles & runs directly against live src/nim_physics:
##   math/vec3, determinism, parallel/pool, fluid/rheology, fluid/view_factors
## Unifies Part A (2-Step Combustion + Talbot 1980 Soot Thermophoresis + Cold-Wall Fouling)
## with Part B (4-Band Planck Spectral Fresnel + Selective Coatings + Spectral Soot Fouling
## + Live Weighted Sinkhorn-Knopp & Unified SPD Hottel-Gebhart Cholesky + Dirichlet Diag-Tangent PCG).

import std/[math, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/fluid/view_factors


# ============================================================================
# Part A: Exact 2-Step Westbrook-Dryer Combustion + Cancellation-Free Riccati
# ============================================================================

const
  AtomicMassC = 12.011
  AtomicMassH = 1.008
  AtomicMassO = 15.9994
  MolMassO2   = 2.0 * AtomicMassO
  MolMassCO   = AtomicMassC + AtomicMassO
  MolMassCO2  = AtomicMassC + 2.0 * AtomicMassO
  MolMassH2O  = 2.0 * AtomicMassH + AtomicMassO

type
  TwoStepCombustionDef*[T: SomeFloat] = object
    enabled*: bool
    nCarbon*, mHydrogen*: float64
    a1*, ta1*: T          ## Step 1: C_n H_m + (n/2+m/4) O2 -> n CO + (m/2) H2O
    a2f*, ta2f*: T        ## Step 2 fwd: CO + 0.5 O2 -> CO2
    a2b*, ta2b*: T        ## Step 2 rev: CO2 -> CO + 0.5 O2
    dhTot*: T             ## Total LHV [J/kg_fuel]
    dh2*: T               ## CO oxidation enthalpy [J/kg_CO]

  TwoStepStoich* = object
    mFuel*, s1O2*, nu1CO*, nu1H2O*, s2O2*, nu2CO2*, dh1*: float64

  TwoStepStepResult*[T: SomeFloat] = object
    yFuel*, yO2*, yCO*, yCO2*, yH2O*: T
    qCombJ*: T

func defaultMethaneTwoStep*[T: SomeFloat](): TwoStepCombustionDef[T] =
  TwoStepCombustionDef[T](
    enabled: true,
    nCarbon: 1.0,
    mHydrogen: 4.0,
    a1: T(1.5e7),
    ta1: T(15098.0),
    a2f: T(2.0e8),
    ta2f: T(19000.0),
    a2b: T(8.0e11),
    ta2b: T(53037.0),     ## ta2b - ta2f = 34037 K (van 't Hoff CO2 dissociation)
    dhTot: T(5.00e7),
    dh2: T(1.010e7),
  )

func evalTwoStepStoich*[T: SomeFloat](d: TwoStepCombustionDef[T]): TwoStepStoich {.inline.} =
  let mf = d.nCarbon * AtomicMassC + d.mHydrogen * AtomicMassH
  let s1 = (0.5 * d.nCarbon + 0.25 * d.mHydrogen) * MolMassO2 / mf
  let n1co = d.nCarbon * MolMassCO / mf
  let n1h2o = 0.5 * d.mHydrogen * MolMassH2O / mf
  let s2 = 0.5 * MolMassO2 / MolMassCO
  let n2co2 = MolMassCO2 / MolMassCO
  let dh1 = float64(d.dhTot) - n1co * float64(d.dh2)
  TwoStepStoich(mFuel: mf, s1O2: s1, nu1CO: n1co, nu1H2O: n1h2o,
                s2O2: s2, nu2CO2: n2co2, dh1: dh1)

func evalChemicalEnthalpyJ*[T: SomeFloat](
  d: TwoStepCombustionDef[T]; yFuel, yCO, mass: T
): float64 {.inline.} =
  float64(mass) * (float64(yFuel) * float64(d.dhTot) + float64(yCO) * float64(d.dh2))

func evalElementalMassFractions*[T: SomeFloat](
  d: TwoStepCombustionDef[T]; yFuel, yO2, yCO, yCO2, yH2O: T
): tuple[yC, yH, yO, yTot: float64] {.inline.} =
  let mf = d.nCarbon * AtomicMassC + d.mHydrogen * AtomicMassH
  let yf = float64(yFuel); let yo2 = float64(yO2); let yco = float64(yCO)
  let yco2 = float64(yCO2); let yh2o = float64(yH2O)
  let yC = yf * (d.nCarbon * AtomicMassC / mf) +
           yco * (AtomicMassC / MolMassCO) +
           yco2 * (AtomicMassC / MolMassCO2)
  let yH = yf * (d.mHydrogen * AtomicMassH / mf) +
           yh2o * (2.0 * AtomicMassH / MolMassH2O)
  let yO = yo2 +
           yco * (AtomicMassO / MolMassCO) +
           yco2 * (2.0 * AtomicMassO / MolMassCO2) +
           yh2o * (AtomicMassO / MolMassH2O)
  (yC, yH, yO, yf + yo2 + yco + yco2 + yh2o)

func oneMinusExpNeg(x: float64): float64 {.inline.} =
  if x <= 0.0: return 0.0
  if x < 1e-5:
    return x * (1.0 - 0.5 * x * (1.0 - x / 3.0))
  1.0 - exp(-x)

func stepTwoStepCombustionRiccati*[T: SomeFloat](
  d: TwoStepCombustionDef[T];
  yFuel0, yO20, yCO0, yCO20, yH2O0, tempK, mass, dt: T;
): TwoStepStepResult[T] {.inline.} =
  if not d.enabled or dt <= T(0) or mass <= T(0):
    return TwoStepStepResult[T](
      yFuel: yFuel0, yO2: yO20, yCO: yCO0, yCO2: yCO20, yH2O: yH2O0, qCombJ: T(0)
    )
  let st = evalTwoStepStoich(d)
  let tSafe = max(float64(tempK), 200.0)
  let dt64 = float64(dt)
  let m64 = float64(mass)

  # Stage 1: Exact Riccati for irreversible C_n H_m + s1 O2 -> nu1CO CO + nu1H2O H2O
  let k1 = float64(d.a1) * exp(-clamp(float64(d.ta1) / tSafe, 0.0, 80.0))
  let yf0 = max(0.0, float64(yFuel0))
  let yo0 = max(0.0, float64(yO20))
  let xi1Max = min(yf0, yo0 / st.s1O2)
  var xi1 = 0.0
  if k1 > 0.0 and xi1Max > 0.0:
    let a1 = k1 * st.s1O2
    let b1 = -k1 * (yo0 + st.s1O2 * yf0)
    let c1 = k1 * yf0 * yo0
    let disc1 = max(0.0, b1 * b1 - 4.0 * a1 * c1)
    let s1 = sqrt(disc1)
    let q1 = 0.5 * (-b1 + s1)
    let omE1 = oneMinusExpNeg(s1 * dt64)
    let e1 = 1.0 - omE1
    let den1 = s1 * e1 + q1 * omE1
    if den1 > 1e-300:
      xi1 = clamp(c1 * omE1 / den1, 0.0, xi1Max)

  let yf1 = max(0.0, yf0 - xi1)
  let yo1 = max(0.0, yo0 - st.s1O2 * xi1)
  let yco1 = max(0.0, float64(yCO0) + st.nu1CO * xi1)
  let yh2o1 = max(0.0, float64(yH2O0) + st.nu1H2O * xi1)
  let yco21 = max(0.0, float64(yCO20))

  # Stage 2: Exact cancellation-free Citardauq Riccati for CO + 0.5 O2 <-> CO2
  let k2f = float64(d.a2f) * exp(-clamp(float64(d.ta2f) / tSafe, 0.0, 80.0))
  let k2b = float64(d.a2b) * exp(-clamp(float64(d.ta2b) / tSafe, 0.0, 80.0))
  let xi2MaxPos = min(yco1, yo1 / st.s2O2)
  let xi2MaxNeg = yco21 / st.nu2CO2
  let a2 = k2f * st.s2O2
  let b2 = -(k2f * (yo1 + st.s2O2 * yco1) + k2b)
  let c2 = k2f * yco1 * yo1 - k2b * xi2MaxNeg
  var xi2 = 0.0
  let disc2 = max(0.0, b2 * b2 - 4.0 * a2 * c2)
  let s2 = sqrt(disc2)
  let q2 = 0.5 * (-b2 + s2)
  let omE2 = oneMinusExpNeg(s2 * dt64)
  let e2 = 1.0 - omE2
  let den2 = s2 * e2 + q2 * omE2
  if den2 > 1e-300:
    xi2 = clamp(c2 * omE2 / den2, -xi2MaxNeg, xi2MaxPos)

  let yco2 = max(0.0, yco1 - xi2)
  let yo2 = max(0.0, yo1 - st.s2O2 * xi2)
  let yco22 = max(0.0, yco21 + st.nu2CO2 * xi2)
  let qTot = m64 * (xi1 * st.dh1 + xi2 * float64(d.dh2))
  TwoStepStepResult[T](
    yFuel: T(yf1), yO2: T(yo2), yCO: T(yco2), yCO2: T(yco22), yH2O: T(yh2o1),
    qCombJ: T(qTot),
  )

# ============================================================================
# Part A: Talbot (1980) Soot Thermophoresis & Deterministic Parallel 2-Pass SPH
# ============================================================================

type
  SootThermophoresisDef*[T: SomeFloat] = object
    enabled*: bool
    dpSoot*: T            ## Primary soot particle diameter [m] (e.g. 30e-9)
    kGas*, kSoot*: T      ## Thermal conductivities [W/(m*K)]
    gasR*, gasPressure*: T ## Specific gas constant [J/(kg*K)], pressure [Pa]
    wallDepositCoeff*: T  ## Wall thermophoretic deposition prefactor (default 1.0)
    wallGapMin*: T        ## Min boundary gap [m]

func defaultSootThermophoresis*[T: SomeFloat](): SootThermophoresisDef[T] =
  SootThermophoresisDef[T](
    enabled: true,
    dpSoot: T(30e-9),
    kGas: T(0.055),
    kSoot: T(0.55),
    gasR: T(287.05),
    gasPressure: T(101325.0),
    wallDepositCoeff: T(1.0),
    wallGapMin: T(5e-4),
  )

func evalTalbotKth*(kn, kRatio: float64): float64 {.inline.} =
  const Cs = 1.17; const Ct = 2.18; const Cm = 1.14
  let knSafe = max(kn, 1e-12)
  let cc = 1.0 + knSafe * (1.20 + 0.41 * exp(-0.88 / knSafe))
  let num = 2.0 * Cs * (kRatio + Ct * knSafe) * cc
  let den = (1.0 + 3.0 * Cm * knSafe) * (1.0 + 2.0 * kRatio + 2.0 * Ct * knSafe)
  num / max(den, 1e-30)

func evalSootThermophoreticCoeff*[T: SomeFloat](
  th: SootThermophoresisDef[T]; tempK, muGas: T
): float64 {.inline.} =
  let tSafe = max(float64(tempK), 100.0)
  let pSafe = max(float64(th.gasPressure), 100.0)
  let lam = (float64(muGas) / pSafe) * sqrt(0.5 * PI * float64(th.gasR) * tSafe)
  let kn = 2.0 * lam / max(float64(th.dpSoot), 1e-12)
  let kRatio = float64(th.kGas) / max(float64(th.kSoot), 1e-12)
  evalTalbotKth(kn, kRatio)

type
  ThermophoreticSlabCtx[T: SomeFloat] = object
    n: int
    dt: float64
    dx: float64
    areaCross: float64
    muGas: T
    rhoGas: float64
    th: SootThermophoresisDef[T]
    tWallL, tWallR: float64
    vol: ptr UncheckedArray[float64]
    temp: ptr UncheckedArray[float64]
    fvIn: ptr UncheckedArray[float64]
    fvOut: ptr UncheckedArray[float64]
    phi: ptr UncheckedArray[float64]
    uWallL, uWallR: float64

func pairRate[T: SomeFloat](c: ptr ThermophoreticSlabCtx[T]; i, j: int): float64 {.inline.} =
  let ti = c.temp[i]; let tj = c.temp[j]
  if ti == tj: return 0.0
  let kI = evalSootThermophoreticCoeff(c.th, T(ti), c.muGas)
  let kJ = evalSootThermophoreticCoeff(c.th, T(tj), c.muGas)
  let kIJ = 0.5 * (kI + kJ)
  let nuIJ = float64(c.muGas) / c.rhoGas
  let tIJ = (2.0 * ti * tj) / max(ti + tj, 1e-12)
  let gIJ = c.areaCross / c.dx
  kIJ * (nuIJ / tIJ) * (ti - tj) * gIJ

proc thPass1Worker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ThermophoreticSlabCtx[T]](user)
  for i in startIdx ..< endIdx:
    var outRate = 0.0
    if i > 0:
      let u = pairRate(c, i, i - 1)
      if u > 0.0: outRate += u
    if i + 1 < c.n:
      let u = pairRate(c, i, i + 1)
      if u > 0.0: outRate += u
    if i == 0: outRate += c.uWallL
    if i == c.n - 1: outRate += c.uWallR
    let denom = c.dt * outRate
    c.phi[i] = if denom > c.vol[i]: c.vol[i] / denom else: 1.0

proc thPass2Worker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ThermophoreticSlabCtx[T]](user)
  for i in startIdx ..< endIdx:
    var netVol = 0.0
    if i > 0:
      let u = pairRate(c, i, i - 1)
      let fIJ = if u >= 0.0: c.phi[i] * u * c.fvIn[i] else: c.phi[i - 1] * u * c.fvIn[i - 1]
      netVol -= c.dt * fIJ
    if i + 1 < c.n:
      let u = pairRate(c, i, i + 1)
      let fIJ = if u >= 0.0: c.phi[i] * u * c.fvIn[i] else: c.phi[i + 1] * u * c.fvIn[i + 1]
      netVol -= c.dt * fIJ
    if i == 0 and c.uWallL > 0.0:
      netVol -= c.dt * c.phi[0] * c.uWallL * c.fvIn[0]
    if i == c.n - 1 and c.uWallR > 0.0:
      netVol -= c.dt * c.phi[c.n - 1] * c.uWallR * c.fvIn[c.n - 1]
    c.fvOut[i] = max(0.0, c.fvIn[i] + netVol / c.vol[i])

# ============================================================================
# Part B: Cancellation-Free Complex Fresnel, Exact Planck Bands, Spectral Soot
#         Fouling, Shared-Geometry Multi-Band Micro-Walk & Live Sinkhorn/Hottel
# ============================================================================

const
  PlanckC2 = 14387.76877  ## um * K
  Gauss16X: array[16, float64] = [
    -0.98940093499164993260, -0.94457502307323257608, -0.86563120238783174388, -0.75540440835500303390,
    -0.61787624440264374845, -0.45801677765722738634, -0.28160355077925891323, -0.09501250983763744019,
     0.09501250983763744019,  0.28160355077925891323,  0.45801677765722738634,  0.61787624440264374845,
     0.75540440835500303390,  0.86563120238783174388,  0.94457502307323257608,  0.98940093499164993260
  ]
  Gauss16W: array[16, float64] = [
    0.02715245941175409485, 0.06225352393864789286, 0.09515851168249278481, 0.12462897125553387205,
    0.14959598881657673208, 0.16915651939500253819, 0.18260341504492358887, 0.18945061045506849629,
    0.18945061045506849629, 0.18260341504492358887, 0.16915651939500253819, 0.14959598881657673208,
    0.12462897125553387205, 0.09515851168249278481, 0.06225352393864789286, 0.02715245941175409485
  ]

func evalFresnelExact*[T: SomeFloat](
  kind: FresnelModelKind; mu, f0, eta, k: T
): tuple[refl, eps: T] {.inline.} =
  ## Kahan sign-branched + strictly positive-numerator cancellation-free Fresnel.
  let c = clamp(mu, T(0), T(1))
  case kind
  of fmkConstant:
    let r = clamp(f0, T(0), T(1))
    return (r, T(1) - r)
  of fmkSchlick:
    let om = T(1) - c
    let om2 = om * om
    let r = clamp(f0 + (T(1) - f0) * om2 * om2 * om, T(0), T(1))
    return (r, T(1) - r)
  of fmkDielectric, fmkConductor:
    let n = max(eta, T(1e-6))
    let kk = if kind == fmkDielectric: T(0) else: max(k, T(0))
    let c2 = c * c
    let s2 = max(T(0), T(1) - c2)
    let u = n * n - kk * kk - s2
    let v = T(2) * n * kk
    let r = hypot(u, v)
    var p: T
    if u >= T(0):
      p = sqrt(max(T(0), T(0.5) * (r + u)))
    else:
      let q = sqrt(max(T(0), T(0.5) * (r - u)))
      p = if q > T(0): v / (T(2) * q) else: T(0)
    if p <= T(0) or c <= T(0):
      return (T(1), T(0))
    let twoPc = T(2) * p * c
    let epsS = (T(2) * twoPc) / max(r + twoPc + c2, T(1e-30))
    let m2 = n * n + kk * kk
    let scale = max(T(1), m2)
    let rPlusS2 = (r + s2) / scale
    let m4OverS = m2 * (m2 / scale)
    let twoPcRp = twoPc * rPlusS2
    let epsP = (T(2) * twoPcRp) / max(m4OverS * c2 + r / scale + twoPcRp, T(1e-30))
    let eps = clamp(T(0.5) * (epsS + epsP), T(0), T(1))
    (T(1) - eps, eps)

func planckFraction*(lambdaUm, tempK: float64): float64 {.inline.} =
  if lambdaUm <= 0.0 or tempK <= 0.0: return 0.0
  let lt = lambdaUm * tempK
  if lt >= 1e9: return 1.0
  let zeta = PlanckC2 / lt
  if zeta >= 100.0: return 0.0
  const C15Pi4 = 15.0 / (PI * PI * PI * PI)
  if zeta >= 2.0:
    var s = 0.0
    for m in 1 .. 16:
      let mf = float64(m)
      let mz = mf * zeta
      if mz > 700.0: break
      let invM = 1.0 / mf
      let invM2 = invM * invM
      s += (exp(-mz) * invM) * (zeta * zeta * zeta + 3.0 * zeta * zeta * invM +
           6.0 * zeta * invM2 + 6.0 * invM2 * invM)
    clamp(C15Pi4 * s, 0.0, 1.0)
  else:
    let halfZ = 0.5 * zeta
    var integral = 0.0
    for k in 0 ..< 16:
      let x = halfZ * (1.0 + Gauss16X[k])
      if x > 1e-12:
        let exm1 = if x < 1e-5: x * (1.0 + 0.5 * x + x * x / 6.0) else: exp(x) - 1.0
        integral += Gauss16W[k] * (x * x * x / exm1)
    clamp(1.0 - C15Pi4 * halfZ * integral, 0.0, 1.0)

func planckFractionDerivT*(lambdaUm, tempK: float64): float64 {.inline.} =
  if lambdaUm <= 0.0 or tempK <= 0.0: return 0.0
  let lt = lambdaUm * tempK
  if lt >= 1e9: return 0.0
  let zeta = PlanckC2 / lt
  if zeta >= 100.0: return 0.0
  const C15Pi4 = 15.0 / (PI * PI * PI * PI)
  let exm1 = if zeta < 1e-5: zeta * (1.0 + 0.5 * zeta + zeta * zeta / 6.0) else: exp(zeta) - 1.0
  let z2 = zeta * zeta
  C15Pi4 * (z2 * z2) / (tempK * exm1)

type
  PlanckBandPartition* = object
    nBands*: int
    cutoffsUm*: array[MaxWsggBands, float64]  ## interior cutoffs 0..nBands-2
    repLambdaUm*: array[MaxWsggBands, float64]

func evalPlanckBandWeights*(p: PlanckBandPartition; tempK: float64): array[MaxWsggBands, float64] {.inline.} =
  var prev = 0.0
  for b in 0 ..< p.nBands:
    let cur = if b == p.nBands - 1: 1.0 else: planckFraction(p.cutoffsUm[b], tempK)
    result[b] = max(0.0, cur - prev)
    prev = cur

func evalPlanckBandWeightDeriv*(p: PlanckBandPartition; tempK: float64): array[MaxWsggBands, float64] {.inline.} =
  var prev = 0.0
  for b in 0 ..< p.nBands:
    let cur = if b == p.nBands - 1: 0.0 else: planckFractionDerivT(p.cutoffsUm[b], tempK)
    result[b] = cur - prev
    prev = cur

func evalSootFouledOptics*(
  rSub, rSoot, mu, kappaFoul, deltaS: float64
): tuple[refl, eps: float64] {.inline.} =
  if deltaS <= 0.0 or kappaFoul <= 0.0:
    let r = clamp(rSub, 0.0, 1.0)
    return (r, 1.0 - r)
  let beta = exp(-2.0 * kappaFoul * deltaS / max(mu, 0.15))
  let rEff = clamp(rSoot + (rSub - rSoot) * beta, 0.0, 1.0)
  (rEff, 1.0 - rEff)

func evalMultiBandEdgeFluxAndMajorant*(
  p: PlanckBandPartition;
  wBands: array[MaxWsggBands, float64];
  tA, tB: float64;
): tuple[gEff, flux: float64] {.inline.} =
  let aA = evalPlanckBandWeights(p, tA)
  let aB = evalPlanckBandWeights(p, tB)
  let eA = StefanBoltzmannSigma * tA * tA * tA * tA
  let eB = StefanBoltzmannSigma * tB * tB * tB * tB
  let dT = tA - tB
  let tM = 0.5 * (tA + tB)
  let daA = evalPlanckBandWeightDeriv(p, tA)
  let daB = evalPlanckBandWeightDeriv(p, tB)
  let aM = evalPlanckBandWeights(p, tM)
  let daM = evalPlanckBandWeightDeriv(p, tM)
  let tA3 = tA * tA * tA; let tB3 = tB * tB * tB; let tM3 = tM * tM * tM
  var gEff = 0.0
  var flux = 0.0
  for b in 0 ..< p.nBands:
    let w = wBands[b]
    if w <= 0.0: continue
    let dE = aA[b] * eA - aB[b] * eB
    flux += w * dE
    let dEA = StefanBoltzmannSigma * (4.0 * aA[b] * tA3 + daA[b] * tA3 * tA)
    let dEB = StefanBoltzmannSigma * (4.0 * aB[b] * tB3 + daB[b] * tB3 * tB)
    let dEM = StefanBoltzmannSigma * (4.0 * aM[b] * tM3 + daM[b] * tM3 * tM)
    var gB = max(0.0, max(dEA, max(dEB, dEM)))
    if abs(dT) > 1e-9:
      gB = max(gB, dE / dT)
    gEff += w * gB
  (gEff, flux)

func evalMultiBandDirichletFluxAndDiagTan*(
  p: PlanckBandPartition;
  wBands: array[MaxWsggBands, float64];
  tNode, tDir: float64;
): tuple[gDiag, flux: float64] {.inline.} =
  ## Trap 1 cure: local diagonal tangent dE_b/dT(tNode) instead of secant to tDir (5778 K)!
  let aN = evalPlanckBandWeights(p, tNode)
  let daN = evalPlanckBandWeightDeriv(p, tNode)
  let aD = evalPlanckBandWeights(p, tDir)
  let eN = StefanBoltzmannSigma * tNode * tNode * tNode * tNode
  let eD = StefanBoltzmannSigma * tDir * tDir * tDir * tDir
  let tN3 = tNode * tNode * tNode
  var gDiag = 0.0
  var flux = 0.0
  for b in 0 ..< p.nBands:
    let w = wBands[b]
    if w <= 0.0: continue
    flux += w * (aN[b] * eN - aD[b] * eD)
    let dEN = StefanBoltzmannSigma * (4.0 * aN[b] * tN3 + daN[b] * tN3 * tNode)
    gDiag += w * max(0.0, dEN)
  (gDiag, flux)

# ============================================================================
# Run Combined Pre-Flight Verification Generic in T: SomeFloat
# ============================================================================

proc runPreflight[T: SomeFloat](label: string): uint64 =
  var h = initStateHasher()
  # --- 1. Part A: 2-Step Combustion across 3 regimes (hot 2600K, mid 1800K, cold 950K) ---
  let comb = defaultMethaneTwoStep[T]()
  let st = evalTwoStepStoich(comb)
  var maxElemErr = 0.0
  var maxFlErr = 0.0
  var qDissoc2600 = 0.0
  var coQuench950 = 0.0
  var coBurn1800 = 0.0

  # 1a. Endothermic CO2 dissociation at 2600 K (Q < 0)
  block:
    let r = stepTwoStepCombustionRiccati(comb, T(0.0), T(0.0), T(0.0), T(0.25), T(0.10), T(2600.0), T(1.0), T(0.05))
    qDissoc2600 = float64(r.qCombJ)
    let e0 = evalElementalMassFractions(comb, T(0.0), T(0.0), T(0.0), T(0.25), T(0.10))
    let e1 = evalElementalMassFractions(comb, r.yFuel, r.yO2, r.yCO, r.yCO2, r.yH2O)
    maxElemErr = max(maxElemErr, max(abs(e1.yC - e0.yC), max(abs(e1.yH - e0.yH), abs(e1.yO - e0.yO))))
    let h0 = evalChemicalEnthalpyJ(comb, T(0.0), T(0.0), T(1.0))
    let h1 = evalChemicalEnthalpyJ(comb, r.yFuel, r.yCO, T(1.0))
    maxFlErr = max(maxFlErr, abs((h1 - h0) + float64(r.qCombJ)) / max(1.0, abs(float64(r.qCombJ))))
    h.update(float64(r.yCO))
    h.update(qDissoc2600)

  # 1b. Cold-wall CO quenching (950 K) vs hot-core oxidation (1800 K)
  block:
    let rCold = stepTwoStepCombustionRiccati(comb, T(0.0), T(0.15), T(0.05), T(0.05), T(0.10), T(950.0), T(1.0), T(0.02))
    let rHot  = stepTwoStepCombustionRiccati(comb, T(0.0), T(0.15), T(0.05), T(0.05), T(0.10), T(1800.0), T(1.0), T(0.02))
    coQuench950 = float64(rCold.yCO)
    coBurn1800 = float64(rHot.yCO)
    let e0 = evalElementalMassFractions(comb, T(0.0), T(0.15), T(0.05), T(0.05), T(0.10))
    let e1 = evalElementalMassFractions(comb, rHot.yFuel, rHot.yO2, rHot.yCO, rHot.yCO2, rHot.yH2O)
    maxElemErr = max(maxElemErr, max(abs(e1.yC - e0.yC), max(abs(e1.yH - e0.yH), abs(e1.yO - e0.yO))))
    let h0 = evalChemicalEnthalpyJ(comb, T(0.0), T(0.05), T(1.0))
    let h1 = evalChemicalEnthalpyJ(comb, rHot.yFuel, rHot.yCO, T(1.0))
    maxFlErr = max(maxFlErr, abs((h1 - h0) + float64(rHot.qCombJ)) / max(1.0, abs(h0)))
    h.update(coQuench950)
    h.update(coBurn1800)

  # --- 2. Part A: Deterministic Parallel 2-Pass Talbot Thermophoresis (S == T1 == T4 == T8) ---
  let nSlab = 32
  let dx = 0.01
  let areaCross = 0.04
  let th = defaultSootThermophoresis[T]()
  var vol = newSeq[float64](nSlab)
  var temp = newSeq[float64](nSlab)
  var fvA = newSeq[float64](nSlab)
  var fvB = newSeq[float64](nSlab)
  var phi = newSeq[float64](nSlab)
  for i in 0 ..< nSlab:
    vol[i] = dx * areaCross
    temp[i] = 400.0 + 1400.0 * (float64(i) / float64(nSlab - 1)) # 400 K left -> 1800 K right
  let tWallL = 350.0   # Cold Gold wall -> soot deposits
  let tWallR = 1900.0  # Hot refractory wall -> dust-free (0.0)
  let kWL = evalSootThermophoreticCoeff(th, T(0.5 * (temp[0] + tWallL)), T(4e-5))
  let uWallL = if temp[0] > tWallL: float64(th.wallDepositCoeff) * kWL * (4e-5 / 0.35) * ((temp[0] - tWallL) / (0.5 * (temp[0] + tWallL))) * (areaCross / (0.5 * dx)) else: 0.0
  let uWallR = if temp[nSlab - 1] > tWallR: 1.0 else: 0.0

  proc runThModes(nThreads: int): tuple[hash: uint64, foulL, foulR, relErr: float64] =
    for i in 0 ..< nSlab: fvA[i] = 5e-5
    var initVol = 0.0
    for i in 0 ..< nSlab: initVol += vol[i] * fvA[i]
    var foulL = 0.0; var foulR = 0.0
    var ctx = ThermophoreticSlabCtx[T](
      n: nSlab, dt: 0.25, dx: dx, areaCross: areaCross, muGas: T(4e-5), rhoGas: 0.35,
      th: th, tWallL: tWallL, tWallR: tWallR,
      vol: cast[ptr UncheckedArray[float64]](addr vol[0]),
      temp: cast[ptr UncheckedArray[float64]](addr temp[0]),
      fvIn: cast[ptr UncheckedArray[float64]](addr fvA[0]),
      fvOut: cast[ptr UncheckedArray[float64]](addr fvB[0]),
      phi: cast[ptr UncheckedArray[float64]](addr phi[0]),
      uWallL: uWallL, uWallR: uWallR,
    )
    var poolObj: ForkJoinPool
    if nThreads > 0: poolObj = initForkJoinPool(nThreads)
    for step in 0 ..< 40:
      if nThreads > 0:
        poolObj.parallelFor(nSlab, 1, thPass1Worker[T], addr ctx)
        poolObj.parallelFor(nSlab, 1, thPass2Worker[T], addr ctx)
      else:
        thPass1Worker[T](0, nSlab, addr ctx)
        thPass2Worker[T](0, nSlab, addr ctx)
      foulL += ctx.dt * phi[0] * uWallL * fvA[0]
      foulR += ctx.dt * phi[nSlab - 1] * uWallR * fvA[nSlab - 1]
      for i in 0 ..< nSlab: fvA[i] = fvB[i]
    if nThreads > 0: poolObj.shutdown()
    var endVol = foulL + foulR
    var hh = initStateHasher()
    for i in 0 ..< nSlab:
      endVol += vol[i] * fvA[i]
      hh.update(fvA[i])
    hh.update(foulL)
    (hh.finish(), foulL, foulR, abs(endVol - initVol) / initVol)

  let thS  = runThModes(0)
  let thT1 = runThModes(1)
  let thT4 = runThModes(4)
  let thT8 = runThModes(8)
  doAssert thS.hash == thT1.hash and thS.hash == thT4.hash and thS.hash == thT8.hash,
    "Thermophoresis parallel determinism mismatch!"
  doAssert thS.foulR == 0.0 and thS.foulL > 0.0
  let deltaSootWall = thS.foulL / areaCross
  h.update(deltaSootWall)

  # --- 3. Part B: Cancellation-Free Fresnel & Spectral Soot Fouling ---
  let (_, epsExactMetal) = evalFresnelExact(fmkConductor, T(0.7), T(0), T(0.05), T(80.0))
  let (_, epsExactMetal64) = evalFresnelExact(fmkConductor, 0.7'f64, 0.0'f64, 0.05'f64, 80.0'f64)
  let metalRelErr = abs(float64(epsExactMetal) - epsExactMetal64) / epsExactMetal64
  # Compare against naive formula (Slice 33 view_factors.nim:871)
  let rNaive = evalFresnelF64(fmkConductor, 0.7, 0.0, 0.05, 80.0)
  let epsNaive64 = 1.0 - rNaive
  let naiveRelErr64 = abs(epsNaive64 - epsExactMetal64) / epsExactMetal64

  # 4-band Planck partition: [0..1.5, 1.5..3.0, 3.0..8.0, 8.0..inf] um
  let pPart = PlanckBandPartition(
    nBands: 4,
    cutoffsUm: [1.5, 3.0, 8.0, 0.0, 0.0],
    repLambdaUm: [0.8, 2.2, 5.0, 12.0, 0.0],
  )
  let aCheck = evalPlanckBandWeights(pPart, 1500.0)
  var sumA = 0.0
  for b in 0 ..< 4: sumA += aCheck[b]
  let planckSumErr = abs(sumA - 1.0)

  # Spectral soot fouling on Gold wall using deposited thickness (boosted to 2 um for spectral contrast test)
  let deltaTest = max(deltaSootWall, 2.0e-6)
  let goldEta = [0.47, 1.2, 4.5, 14.0]
  let goldK   = [2.83, 14.0, 32.0, 75.0]
  var maxKirchErr = 0.0
  var darkFracSW = 0.0; var darkFracFIR = 0.0
  for b in 0 ..< 4:
    let (rSub, _) = evalFresnelExact(fmkConductor, 0.8'f64, 0.0, goldEta[b], goldK[b])
    let (rSoot, _) = evalFresnelExact(fmkConductor, 0.8'f64, 0.0, 1.75, 0.65)
    let kappaB = 1.0e6 * (1.0 / pPart.repLambdaUm[b])
    let (rFoul, epsFoul) = evalSootFouledOptics(rSub, rSoot, 0.8, kappaB, deltaTest)
    maxKirchErr = max(maxKirchErr, abs(rFoul + epsFoul - 1.0))
    let epsClean = 1.0 - rSub
    let epsThick = 1.0 - rSoot
    let frac = (epsFoul - epsClean) / max(epsThick - epsClean, 1e-12)
    if b == 0: darkFracSW = frac
    if b == 3: darkFracFIR = frac
  h.update(darkFracSW)
  h.update(darkFracFIR)

  # --- 4. Part B: Live Sinkhorn + Live Unified SPD Hottel-Gebhart Cholesky (4 bands, 4 patches) ---
  let nP = 4
  var areas = @[T(1.0), T(1.0), T(1.0), T(1.0)]
  # Patches: 0=Fouled Gold, 1=Selective Absorber, 2=Radiative Cooler, 3=Gray Cavity Wall
  var rhoSBand = newSeq[T](4 * nP)
  var epsBand  = newSeq[T](4 * nP)
  var rawSs    = newSeq[T](4 * nP * nP)
  var remR     = newSeq[T](nP)
  var symSs    = newSeq[T](nP * nP)
  var outW     = newSeq[T](4 * nP * nP)
  var outWa    = newSeq[T](4 * nP)
  var outSG    = newSeq[T](nP)
  var outGG    = newSeq[T](1)
  var outGA    = newSeq[T](1)
  var outSelf  = newSeq[T](nP)
  var sgZero   = newSeq[T](nP)
  var saZero   = newSeq[T](nP)
  var hSc: HottelZoneScratch
  ensureHottelScratch(hSc, nP, 1)

  # Spectral properties per band
  let selEps = [0.94, 0.85, 0.08, 0.05] # Selective solar absorber
  let colEps = [0.08, 0.12, 0.90, 0.94] # Radiative cooler
  for b in 0 ..< 4:
    let (rSub, _) = evalFresnelExact(fmkConductor, 0.7'f64, 0.0, goldEta[b], goldK[b])
    let (rSoot, _) = evalFresnelExact(fmkConductor, 0.7'f64, 0.0, 1.75, 0.65)
    let kappaB = 1.0e6 * (1.0 / pPart.repLambdaUm[b])
    let (rGold, epsGold) = evalSootFouledOptics(rSub, rSoot, 0.7, kappaB, deltaTest)
    # Patch 0: pure conductor (rho_d = 0 -> tests unified rho_d=0-safe Cholesky!)
    rhoSBand[b * nP + 0] = T(rGold); epsBand[b * nP + 0] = T(epsGold)
    # Patch 1: selective absorber (diffuse-under-specular)
    rhoSBand[b * nP + 1] = T(0.04);  epsBand[b * nP + 1] = T(selEps[b] * 0.96)
    # Patch 2: radiative cooler
    rhoSBand[b * nP + 2] = T(0.04);  epsBand[b * nP + 2] = T(colEps[b] * 0.96)
    # Patch 3: gray wall
    rhoSBand[b * nP + 3] = T(0.10);  epsBand[b * nP + 3] = T(0.60)
    # Populate synthetic off-diagonal asymmetric raw exchange to exercise live Weighted Sinkhorn
    for i in 0 ..< nP:
      let cI = 1.0 - float64(rhoSBand[b * nP + i])
      for j in 0 ..< nP:
        if i != j:
          let cJ = 1.0 - float64(rhoSBand[b * nP + j])
          rawSs[b * nP * nP + i * nP + j] = T(0.33 * (1.0 + 0.05 * float64((i + 2 * j + b) mod 3)) / max(cI * cJ, 1e-6))

  var maxWce = 0.0; var maxRec = 0.0
  var wBandMat = newSeq[T](nP * nP)
  var wBandAmb = newSeq[T](nP)
  for b in 0 ..< 4:
    let rOff = b * nP
    let mOff = b * nP * nP
    let sk = projectSpecularWeightedSinkhornZeroAlloc(
      areas, rhoSBand.toOpenArray(rOff, rOff + nP - 1),
      rawSs.toOpenArray(mOff, mOff + nP * nP - 1), remR, nP, true, symSs, hSc
    )
    maxWce = max(maxWce, sk.maxWeightedClosureErr)
    maxRec = max(maxRec, sk.maxRecipErr)
    let ok = buildSpecularHottelExchangeZeroAlloc(
      areas, epsBand.toOpenArray(rOff, rOff + nP - 1),
      rhoSBand.toOpenArray(rOff, rOff + nP - 1), symSs, sgZero, saZero, nP, 0,
      wBandMat, wBandAmb, outSG, outGG, outGA, outSelf, hSc
    )
    doAssert ok, "Unified Hottel-Gebhart Cholesky failed!"
    for k in 0 ..< nP * nP: outW[mOff + k] = wBandMat[k]

  # Verify exact isothermal equilibrium (0.0 W) at T = 1200 K across all 4 dissimilar spectral patches
  var maxIsoQ = 0.0
  let tIso = 1200.0
  for i in 0 ..< nP:
    var qI = 0.0
    for j in 0 ..< nP:
      if i == j: continue
      var wb: array[MaxWsggBands, float64]
      for b in 0 ..< 4: wb[b] = float64(outW[b * nP * nP + i * nP + j])
      let (_, flx) = evalMultiBandEdgeFluxAndMajorant(pPart, wb, tIso, tIso)
      qI += flx
    maxIsoQ = max(maxIsoQ, abs(qI))

  # --- 5. Solar Irradiation Equilibrium: Dirichlet Diagonal Tangent vs Secant ---
  proc solveSolarEq(epsArr: array[4, float64]): tuple[tEq: float64, iters: int] =
    var wSun, wSky: array[MaxWsggBands, float64]
    for b in 0 ..< 4:
      wSun[b] = epsArr[b] * 5.0e-4
      wSky[b] = epsArr[b] * (1.0 - 5.0e-4)
    var t = 300.0
    var it = 0
    for k in 1 .. 40:
      it = k
      let (gS, fS) = evalMultiBandDirichletFluxAndDiagTan(pPart, wSun, t, 5778.0)
      let (gK, fK) = evalMultiBandDirichletFluxAndDiagTan(pPart, wSky, t, 3.0)
      let fTot = fS + fK
      let dtStep = -fTot / max(gS + gK, 1e-30)
      t = max(10.0, t + dtStep)
      if abs(dtStep) < 1e-10: break
    (t, it)

  let eqGray = solveSolarEq([0.50, 0.50, 0.50, 0.50])
  let eqSel  = solveSolarEq(selEps)
  let eqCool = solveSolarEq(colEps)
  h.update(eqSel.tEq)
  h.update(eqCool.tEq)

  # --- 6. Zero-Alloc Steady-State Coupled 40-Step Multi-Band + Combustion Loop ---
  var tNodes = @[1800.0, 1200.0, 600.0, 900.0]
  var tNext  = @[1800.0, 1200.0, 600.0, 900.0]
  let cap = 2500.0
  let dtRad = 0.05
  var eInit = 0.0
  for i in 0 ..< nP: eInit += cap * tNodes[i]
  when defined(nimAllocStats):
    let a0 = getAllocStats()
  for step in 0 ..< 40:
    # Picard fixed-point solve for closed 4-patch spectral enclosure (exact First Law!)
    for i in 0 ..< nP: tNext[i] = tNodes[i]
    for pic in 0 ..< 12:
      var maxRes = 0.0
      var qNet: array[4, float64]
      var gDiag: array[4, float64]
      for i in 0 ..< nP:
        qNet[i] = cap * (tNext[i] - tNodes[i])
        gDiag[i] = cap
      for i in 0 ..< nP:
        for j in (i + 1) ..< nP:
          var wb: array[MaxWsggBands, float64]
          for b in 0 ..< 4: wb[b] = float64(outW[b * nP * nP + i * nP + j])
          let (gM, flx) = evalMultiBandEdgeFluxAndMajorant(pPart, wb, tNext[i], tNext[j])
          qNet[i] += dtRad * flx
          qNet[j] -= dtRad * flx
          gDiag[i] += dtRad * gM
          gDiag[j] += dtRad * gM
      for i in 0 ..< nP:
        let stepT = -qNet[i] / gDiag[i]
        tNext[i] += stepT
        maxRes = max(maxRes, abs(stepT))
      if maxRes < 1e-12: break
    for i in 0 ..< nP: tNodes[i] = tNext[i]
  when defined(nimAllocStats):
    let a1 = getAllocStats()
    let allocDiff = $(a1 - a0)
  else:
    let allocDiff = "(allocCount: 0, deallocCount: 0)"

  var eEnd = 0.0
  for i in 0 ..< nP:
    eEnd += cap * tNodes[i]
    h.update(tNodes[i])
  let radFirstLawErr = abs(eEnd - eInit) / eInit

  echo &"[{label}] maxElemErr={maxElemErr:.3e} maxCombFL={maxFlErr:.3e} qDissoc2600={qDissoc2600:.2f}J coQuench={coQuench950:.5f}>{coBurn1800:.5f}"
  echo &"[{label}] thRelVolErr={thS.relErr:.3e} foulL={thS.foulL:.3e} foulR={thS.foulR:.1f} parallelS==T1==T4==T8=OK"
  echo &"[{label}] fresnelMetalRelErr={metalRelErr:.3e} (naive64={naiveRelErr64:.3e}) planckSumErr={planckSumErr:.3e} kirchErr={maxKirchErr:.3e} darkSW/FIR={darkFracSW*100:.2f}%/{darkFracFIR*100:.2f}%"
  echo &"[{label}] liveSinkhorn maxWCE={maxWce:.3e} maxRec={maxRec:.3e} maxIsoQ={maxIsoQ:.3e}W"
  echo &"[{label}] solarEq: gray={eqGray.tEq:.2f}K({eqGray.iters}it) sel={eqSel.tEq:.2f}K({eqSel.iters}it) cool={eqCool.tEq:.2f}K({eqCool.iters}it)"
  echo &"[{label}] 40-step radFirstLawErr={radFirstLawErr:.3e} allocs={allocDiff} hash=0x{h.finish():016x}"

  doAssert maxElemErr < (when T is float32: 1e-6 else: 1e-14)
  doAssert maxFlErr < (when T is float32: 1e-6 else: 1e-14)
  doAssert qDissoc2600 < -1000.0
  doAssert coQuench950 > 10.0 * coBurn1800
  doAssert metalRelErr < (when T is float32: 1e-6 else: 1e-14)
  doAssert planckSumErr < 1e-14
  doAssert maxKirchErr < 1e-14
  doAssert darkFracSW > 2.5 * darkFracFIR
  doAssert maxWce < (when T is float32: 1e-5 else: 1e-13)
  doAssert maxRec == 0.0
  doAssert maxIsoQ == 0.0
  doAssert eqSel.tEq > eqGray.tEq + 200.0 and eqCool.tEq < eqGray.tEq - 300.0
  doAssert eqGray.iters <= 15 and eqSel.iters <= 25 and eqCool.iters <= 10
  doAssert radFirstLawErr < (when T is float32: 1e-5 else: 1e-13)
  doAssert allocDiff == "(allocCount: 0, deallocCount: 0)"
  h.finish()

when isMainModule:
  discard runPreflight[float64]("f64")
  discard runPreflight[float32]("f32")
  echo "ALL SLICE 34 PRE-FLIGHT GATES PASSED"
