## Cycle 132 (Slot 0 — Build Slice 34 Research Part A) Prototype:
## Multi-Step Hydrocarbon-CO-CO2 Combustion Kinetics (Exact Riccati Integrator)
## & Soot Thermophoresis (Talbot 1980 Knudsen + Conservative Flux-Limited Upwind SPH + Wall Fouling)

import std/[math, strformat]

const
  # Exact IUPAC atomic weights [g/mol] so stoichiometry identities hold to machine precision
  AtomicMassC* = 12.011'f64
  AtomicMassH* = 1.008'f64
  AtomicMassO* = 15.9994'f64
  MolarMassO2* = 2.0 * AtomicMassO
  MolarMassCO* = AtomicMassC + AtomicMassO
  MolarMassCO2* = AtomicMassC + 2.0 * AtomicMassO
  MolarMassH2O* = 2.0 * AtomicMassH + AtomicMassO
  UniversalGasR* = 8.314462618'f64

  # Talbot et al. (1980) thermophoresis constants
  TalbotCs* = 1.17'f64
  TalbotCt* = 2.18'f64
  TalbotCm* = 1.14'f64
  WaldmannKth* = 0.554'f64

type
  TwoStepCombustionDef*[T: SomeFloat] = object
    enabled*: bool
    carbonAtoms*: T      ## n in C_n H_m (default 1.0 for CH4)
    hydrogenAtoms*: T    ## m in C_n H_m (default 4.0 for CH4)
    a1*: T               ## Step 1 (Fuel -> CO + H2O) pre-exponential [1/s]
    tAct1*: T            ## Step 1 activation temperature [K]
    a2f*: T              ## Step 2f (CO + 0.5 O2 -> CO2) pre-exponential [1/s]
    tAct2f*: T           ## Step 2f activation temperature [K]
    a2b*: T              ## Step 2b (CO2 -> CO + 0.5 O2) pre-exponential [1/s]
    tAct2b*: T           ## Step 2b activation temperature [K] (> tAct2f via van 't Hoff)
    dh1PerKgFuel*: T     ## Step 1 heat release [J/kg_fuel]
    dh2PerKgCO*: T       ## Step 2 heat release [J/kg_CO]
    substeps*: int       ## Optional fixed substeps per dt (default 1)

  ThermophoresisMode* = enum
    tmkWaldmannConstant  ## Free-molecular Waldmann-Schmitt K_th = 0.554
    tmkTalbotKnudsen     ## Full-Knudsen Talbot (1980) with Cunningham slip

  SootThermophoresisDef*[T: SomeFloat] = object
    enabled*: bool
    mode*: ThermophoresisMode
    kThConst*: T         ## Constant K_th when mode == tmkWaldmannConstant (default 0.554)
    particleDiamM*: T    ## Primary soot diameter d_p [m] (default 30 nm)
    kGasOverKPart*: T    ## Thermal conductivity ratio k_g / k_p (default 0.05)
    gasViscosityPaS*: T  ## Reference gas dynamic viscosity mu_g [Pa*s] (default 5.0e-5 at flame T)
    gasDensityKgM3*: T   ## Reference gas density rho_g [kg/m^3] (default 0.35)
    gasPressurePa*: T    ## Ambient pressure p [Pa] (default 101325)
    gasSpecificR*: T     ## Specific gas constant R_g [J/(kg*K)] (default 287.05)
    sootDensityKgM3*: T  ## Solid soot density rho_soot [kg/m^3] (default 1800)
    foulEpsSoot*: T      ## Optically thick soot layer emissivity (default 0.92)
    foulKappaM1*: T      ## Fouling optical extinction coeff [1/m] (default 2.0e5)
    minWallDistM*: T     ## Floor for wall-normal distance delta_w [m]

func defaultTwoStepCH4*[T: SomeFloat](): TwoStepCombustionDef[T] {.inline.} =
  # CH4: total LHV = 5.00e7 J/kg_CH4; CO LHV = 1.010e7 J/kg_CO
  # nu1_CO = 28.0104 / 16.043 = 1.7459577 -> nu1_CO * dh2 = 1.763417e7 J/kg_CH4
  # dh1 = 5.00e7 - 1.763417e7 = 3.236583e7 J/kg_CH4
  # van 't Hoff: dH2_mol = 283.0 kJ/mol -> dH2_mol / R_u = 34037 K
  TwoStepCombustionDef[T](
    enabled: true,
    carbonAtoms: T(1.0),
    hydrogenAtoms: T(4.0),
    a1: T(2.0e6),
    tAct1: T(15098.0),
    a2f: T(2.0e8),
    tAct2f: T(20130.0),
    a2b: T(6.0e13),
    tAct2b: T(54167.0),
    dh1PerKgFuel: T(3.236583e7),
    dh2PerKgCO: T(1.010e7),
    substeps: 1,
  )

func defaultSootThermophoresis*[T: SomeFloat](): SootThermophoresisDef[T] {.inline.} =
  SootThermophoresisDef[T](
    enabled: true,
    mode: tmkTalbotKnudsen,
    kThConst: T(WaldmannKth),
    particleDiamM: T(30.0e-9),
    kGasOverKPart: T(0.05),
    gasViscosityPaS: T(5.0e-5),
    gasDensityKgM3: T(0.35),
    gasPressurePa: T(101325.0),
    gasSpecificR: T(287.05),
    sootDensityKgM3: T(1800.0),
    foulEpsSoot: T(0.92),
    foulKappaM1: T(2.0e5),
    minWallDistM: T(1.0e-3),
  )

func evalTwoStepStoich*(nC, mH: float64): tuple[
  mFuel, s1O2, nu1CO, nu1H2O, s2O2, nu2CO2, sTotO2: float64
] {.inline.} =
  let nc = max(1e-6, nC)
  let mh = max(0.0, mH)
  let mFuel = nc * AtomicMassC + mh * AtomicMassH
  let s1O2 = (0.5 * nc + 0.25 * mh) * MolarMassO2 / mFuel
  let nu1CO = nc * MolarMassCO / mFuel
  let nu1H2O = (0.5 * mh) * MolarMassH2O / mFuel
  let s2O2 = (0.5 * MolarMassO2) / MolarMassCO
  let nu2CO2 = MolarMassCO2 / MolarMassCO
  let sTotO2 = (nc + 0.25 * mh) * MolarMassO2 / mFuel
  (mFuel, s1O2, nu1CO, nu1H2O, s2O2, nu2CO2, sTotO2)

func evalExpm1Neg(x: float64): float64 {.inline.} =
  ## Cancellation-free 1 - exp(-x) for x >= 0.
  if x <= 0.0: return 0.0
  if x < 1e-5:
    let x2 = x * x
    return x - 0.5 * x2 + (1.0 / 6.0) * x2 * x
  1.0 - exp(-x)

func stepTwoStepCombustionRiccati*[T: SomeFloat](
  cd: TwoStepCombustionDef[T];
  yFuel, yOx, yCO, yCO2, yH2O, tempK, massKg, dt: T
): tuple[yFuelNew, yOxNew, yCONew, yCO2New, yH2ONew, qCombJ: T] {.inline.} =
  ## Unconditionally positive, element-conserving 2-step hydrocarbon/CO/CO2 kinetics:
  ##   Stage 1: Exact exponential fuel -> CO + H2O
  ##   Stage 2: Exact cancellation-free Riccati ODE for reversible CO + 0.5 O2 <-> CO2
  if not cd.enabled or dt <= T(0) or tempK <= T(0):
    return (yFuel, yOx, yCO, yCO2, yH2O, T(0))
  let st = evalTwoStepStoich(float64(cd.carbonAtoms), float64(cd.hydrogenAtoms))
  let tk = max(1.0, float64(tempK))
  let nSub = max(1, cd.substeps)
  let hDt = float64(dt) / float64(nSub)
  let mKg = max(0.0, float64(massKg))
  let dh1 = max(0.0, float64(cd.dh1PerKgFuel))
  let dh2 = max(0.0, float64(cd.dh2PerKgCO))

  var yf = max(0.0, float64(yFuel))
  var yo = max(0.0, float64(yOx))
  var yco = max(0.0, float64(yCO))
  var yco2 = max(0.0, float64(yCO2))
  var yh2o = max(0.0, float64(yH2O))
  var qTot = 0.0

  let k1Base = max(0.0, float64(cd.a1)) * exp(-max(0.0, float64(cd.tAct1)) / tk)
  let k2f = max(0.0, float64(cd.a2f)) * exp(-max(0.0, float64(cd.tAct2f)) / tk)
  let k2b = max(0.0, float64(cd.a2b)) * exp(-max(0.0, float64(cd.tAct2b)) / tk)

  for _ in 0 ..< nSub:
    # Stage 1: irreversible Fuel + s1O2 * O2 -> nu1CO * CO + nu1H2O * H2O
    let yfAvail = min(yf, yo / st.s1O2)
    if yfAvail > 0.0 and k1Base > 0.0:
      let rate1 = k1Base * yo
      let xi1 = yfAvail * evalExpm1Neg(rate1 * hDt)
      yf = max(0.0, yf - xi1)
      yo = max(0.0, yo - st.s1O2 * xi1)
      yco += st.nu1CO * xi1
      yh2o += st.nu1H2O * xi1
      qTot += mKg * dh1 * xi1

    # Stage 2: exact autonomous Riccati ODE for CO + 0.5 O2 <-> CO2
    # d(xi2)/dt = a*xi2^2 + b*xi2 + c
    let a = k2f * st.s2O2
    let b = -(k2f * (yo + st.s2O2 * yco) + k2b)
    let co2InCO = yco2 / st.nu2CO2
    let c = k2f * yco * yo - k2b * co2InCO
    let disc = max(0.0, b * b - 4.0 * a * c)
    let sDisc = sqrt(disc)
    let q = 0.5 * (-b + sDisc)
    if sDisc > 1e-30 or q > 1e-30:
      let x = sDisc * hDt
      let oneMinusE = evalExpm1Neg(x)
      let eVal = if x > 700.0: 0.0 else: exp(-x)
      let denom = sDisc * eVal + q * oneMinusE
      var xi2 = if denom > 1e-300: (c * oneMinusE) / denom else: c * hDt
      # Clamp strictly to stoichiometric bounds to prevent any 1-ULP negative undershoot
      let xiMaxPos = min(yco, yo / st.s2O2)
      let xiMaxNeg = co2InCO
      xi2 = clamp(xi2, -xiMaxNeg, xiMaxPos)
      yco = max(0.0, yco - xi2)
      yo = max(0.0, yo - st.s2O2 * xi2)
      yco2 = max(0.0, yco2 + st.nu2CO2 * xi2)
      qTot += mKg * dh2 * xi2

  (T(yf), T(yo), T(yco), T(yco2), T(yh2o), T(qTot))

func evalChemicalEnthalpyJ*(
  cd: TwoStepCombustionDef[float64];
  yFuel, yCO, massKg: float64
): float64 {.inline.} =
  ## Exact chemical enthalpy reference H_chem = m * (Y_F * (dh1 + nu1_CO*dh2) + Y_CO * dh2) [J].
  let st = evalTwoStepStoich(cd.carbonAtoms, cd.hydrogenAtoms)
  let dhTot = cd.dh1PerKgFuel + st.nu1CO * cd.dh2PerKgCO
  massKg * (yFuel * dhTot + yCO * cd.dh2PerKgCO)

func evalElementalMassFractions*(
  nC, mH, yFuel, yOx, yCO, yCO2, yH2O: float64
): tuple[zC, zH, zO, ySum: float64] {.inline.} =
  let mFuel = nC * AtomicMassC + mH * AtomicMassH
  let zC = yFuel * (nC * AtomicMassC / mFuel) +
           yCO * (AtomicMassC / MolarMassCO) +
           yCO2 * (AtomicMassC / MolarMassCO2)
  let zH = yFuel * (mH * AtomicMassH / mFuel) +
           yH2O * (2.0 * AtomicMassH / MolarMassH2O)
  let zO = yOx +
           yCO * (AtomicMassO / MolarMassCO) +
           yCO2 * (2.0 * AtomicMassO / MolarMassCO2) +
           yH2O * (AtomicMassO / MolarMassH2O)
  let ySum = yFuel + yOx + yCO + yCO2 + yH2O
  (zC, zH, zO, ySum)

func evalTalbotKth*(kn, kGasOverKPart: float64): float64 {.inline.} =
  ## Talbot et al. (1980) thermophoretic coefficient K_th(Kn) across continuum..free-molecular.
  let knC = max(0.0, kn)
  let kr = max(0.0, kGasOverKPart)
  let expTerm = if knC > 1e-12: exp(-0.88 / knC) else: 0.0
  let cc = 1.0 + knC * (1.20 + 0.41 * expTerm)
  let num = 2.0 * TalbotCs * (kr + TalbotCt * knC) * cc
  let den = (1.0 + 3.0 * TalbotCm * knC) * (1.0 + 2.0 * kr + 2.0 * TalbotCt * knC)
  num / max(den, 1e-30)

func evalSootThermophoreticCoeff*[T: SomeFloat](
  th: SootThermophoresisDef[T]; tempK: T
): T {.inline.} =
  if not th.enabled: return T(0)
  if th.mode == tmkWaldmannConstant:
    return max(T(0), th.kThConst)
  let tk = max(1.0, float64(tempK))
  let p = max(1.0, float64(th.gasPressurePa))
  let mu = max(1e-12, float64(th.gasViscosityPaS))
  let rg = max(1.0, float64(th.gasSpecificR))
  let dp = max(1e-10, float64(th.particleDiamM))
  let lambdaG = (mu / p) * sqrt(0.5 * PI * rg * tk)
  let kn = 2.0 * lambdaG / dp
  T(evalTalbotKth(kn, float64(th.kGasOverKPart)))

func evalFouledEmissivity*[T: SomeFloat](
  epsClean, epsSoot, kappaFoul, deltaFoulM: T
): T {.inline.} =
  ## Monotone Beer-Lambert wall emissivity darkening due to deposited soot thickness deltaFoulM [m].
  let d = max(0.0, float64(deltaFoulM))
  let k = max(0.0, float64(kappaFoul))
  let ec = clamp(float64(epsClean), 0.0, 1.0)
  let es = clamp(float64(epsSoot), 0.0, 1.0)
  let atten = exp(-k * d)
  T(clamp(es - (es - ec) * atten, 0.0, 1.0))

# Conservative flux-limited upwind SPH thermophoresis + wall fouling step (zero steady-state allocs)
type
  ThermoScratch*[T: SomeFloat] = object
    kTh*: seq[T]
    outRate*: seq[T]
    phi*: seq[T]
    deltaVol*: seq[T]

proc stepThermophoresis1DSlab*[T: SomeFloat](
  th: SootThermophoresisDef[T];
  fv: var seq[T];
  tempK: openArray[T];
  vol: openArray[T];
  dx: T;
  dt: T;
  wallLeftTempK, wallRightTempK, wallArea: T;
  wallLeftFoulVol, wallRightFoulVol: var T;
  sc: var ThermoScratch[T]
) =
  ## Conservative, unconditionally positive flux-limited upwind thermophoresis on an N-cell 1D slab
  ## (exact discrete analog of pairwise SPH drift) with cold-wall fouling / hot-wall dust-free layer.
  let n = fv.len
  if n == 0 or not th.enabled or dt <= T(0): return
  if sc.kTh.len != n:
    sc.kTh.setLen(n); sc.outRate.setLen(n); sc.phi.setLen(n); sc.deltaVol.setLen(n)
  let nu = float64(th.gasViscosityPaS) / max(1e-12, float64(th.gasDensityKgM3))
  let invDx = 1.0 / max(1e-12, float64(dx))
  let areaF = max(0.0, float64(wallArea))
  let dtF = float64(dt)

  for i in 0 ..< n:
    sc.kTh[i] = evalSootThermophoreticCoeff(th, tempK[i])
    sc.outRate[i] = T(0)
    sc.deltaVol[i] = T(0)

  # Pass 1: accumulate outgoing volumetric flux rates for positivity flux limiter phi_i
  for i in 0 ..< n - 1:
    let ti = max(1.0, float64(tempK[i]))
    let tj = max(1.0, float64(tempK[i + 1]))
    let tHarm = 2.0 * ti * tj / (ti + tj)
    let kAvg = 0.5 * (float64(sc.kTh[i]) + float64(sc.kTh[i + 1]))
    let uij = kAvg * (nu / tHarm) * (ti - tj) * invDx * areaF # > 0 means drift i -> i+1
    if uij > 0.0:
      sc.outRate[i] = sc.outRate[i] + T(uij)
    elif uij < 0.0:
      sc.outRate[i + 1] = sc.outRate[i + 1] + T(-uij)

  # Wall deposition outgoing rates (cold wall attracts soot; hot wall repels -> 0 deposition)
  let dWall = max(float64(th.minWallDistM), 0.5 * float64(dx))
  var uLeft = 0.0
  block:
    let ti = max(1.0, float64(tempK[0]))
    let tw = max(1.0, float64(wallLeftTempK))
    if ti > tw:
      let tHarm = 2.0 * ti * tw / (ti + tw)
      uLeft = float64(sc.kTh[0]) * (nu / tHarm) * ((ti - tw) / dWall) * areaF
      sc.outRate[0] = sc.outRate[0] + T(uLeft)
  var uRight = 0.0
  block:
    let ti = max(1.0, float64(tempK[n - 1]))
    let tw = max(1.0, float64(wallRightTempK))
    if ti > tw:
      let tHarm = 2.0 * ti * tw / (ti + tw)
      uRight = float64(sc.kTh[n - 1]) * (nu / tHarm) * ((ti - tw) / dWall) * areaF
      sc.outRate[n - 1] = sc.outRate[n - 1] + T(uRight)

  for i in 0 ..< n:
    let outV = float64(sc.outRate[i]) * dtF
    let vi = max(1e-30, float64(vol[i]))
    sc.phi[i] = if outV > vi: T(vi / outV) else: T(1.0)

  # Pass 2: exact skew-symmetric limited upwind fluxes
  for i in 0 ..< n - 1:
    let ti = max(1.0, float64(tempK[i]))
    let tj = max(1.0, float64(tempK[i + 1]))
    let tHarm = 2.0 * ti * tj / (ti + tj)
    let kAvg = 0.5 * (float64(sc.kTh[i]) + float64(sc.kTh[i + 1]))
    let uij = kAvg * (nu / tHarm) * (ti - tj) * invDx * areaF
    let dV =
      if uij > 0.0: dtF * float64(sc.phi[i]) * uij * float64(fv[i])
      elif uij < 0.0: dtF * float64(sc.phi[i + 1]) * uij * float64(fv[i + 1])
      else: 0.0
    sc.deltaVol[i] = sc.deltaVol[i] - T(dV)
    sc.deltaVol[i + 1] = sc.deltaVol[i + 1] + T(dV)

  if uLeft > 0.0:
    let dVL = dtF * float64(sc.phi[0]) * uLeft * float64(fv[0])
    sc.deltaVol[0] = sc.deltaVol[0] - T(dVL)
    wallLeftFoulVol = wallLeftFoulVol + T(dVL)
  if uRight > 0.0:
    let dVR = dtF * float64(sc.phi[n - 1]) * uRight * float64(fv[n - 1])
    sc.deltaVol[n - 1] = sc.deltaVol[n - 1] - T(dVR)
    wallRightFoulVol = wallRightFoulVol + T(dVR)

  for i in 0 ..< n:
    let vi = max(1e-30, float64(vol[i]))
    fv[i] = max(T(0), fv[i] + T(float64(sc.deltaVol[i]) / vi))

func fnvMix64(h: uint64; v: uint64): uint64 {.inline.} =
  (h xor v) * 1099511628211'u64

func hashVal[T: SomeFloat](h: uint64; x: T): uint64 {.inline.} =
  when T is float64:
    let u = cast[uint64](x)
    fnvMix64(h, if u == 0x8000000000000000'u64: 0'u64 else: u)
  else:
    let u = cast[uint32](x)
    fnvMix64(h, uint64(if u == 0x80000000'u32: 0'u32 else: u))

proc runSuite[T: SomeFloat](label: string) =
  echo &"=== Suite [{label}] ==="
  let cd = defaultTwoStepCH4[T]()
  let cd64 = defaultTwoStepCH4[float64]()
  let tol = when T is float64: 1e-13 else: 1e-5

  # --- MSC-1 & MSC-3: Stoichiometric CH4/air combustion: elemental + First-Law conservation ---
  var yf = T(0.055)
  var yo = T(0.220)
  var yco = T(0.0)
  var yco2 = T(0.0)
  var yh2o = T(0.0)
  var tempK = T(1400.0)
  let massKg = T(1.0)
  let cp = T(1350.0)

  let elem0 = evalElementalMassFractions(1.0, 4.0, float64(yf), float64(yo), float64(yco), float64(yco2), float64(yh2o))
  let hTot0 = float64(massKg) * float64(cp) * float64(tempK) + evalChemicalEnthalpyJ(cd64, float64(yf), float64(yco), float64(massKg))
  var maxElemErr = 0.0
  var maxFirstLawErr = 0.0
  var peakCO = 0.0

  for _ in 0 ..< 200:
    let r = stepTwoStepCombustionRiccati(cd, yf, yo, yco, yco2, yh2o, tempK, massKg, T(1.0e-4))
    yf = r.yFuelNew; yo = r.yOxNew; yco = r.yCONew; yco2 = r.yCO2New; yh2o = r.yH2ONew
    tempK = tempK + T(float64(r.qCombJ) / (float64(massKg) * float64(cp)))
    peakCO = max(peakCO, float64(yco))
    let elem = evalElementalMassFractions(1.0, 4.0, float64(yf), float64(yo), float64(yco), float64(yco2), float64(yh2o))
    maxElemErr = max(maxElemErr, abs(elem.zC - elem0.zC))
    maxElemErr = max(maxElemErr, abs(elem.zH - elem0.zH))
    maxElemErr = max(maxElemErr, abs(elem.zO - elem0.zO))
    maxElemErr = max(maxElemErr, abs(elem.ySum - elem0.ySum))
    let hTot = float64(massKg) * float64(cp) * float64(tempK) + evalChemicalEnthalpyJ(cd64, float64(yf), float64(yco), float64(massKg))
    maxFirstLawErr = max(maxFirstLawErr, abs(hTot - hTot0) / abs(hTot0))

  doAssert maxElemErr <= tol, &"MSC-1 elem err {maxElemErr}"
  doAssert maxFirstLawErr <= tol, &"MSC-3 First-Law err {maxFirstLawErr}"
  doAssert peakCO > 0.01, &"Expected CO intermediate peak > 0.01, got {peakCO}"
  echo &"  MSC-1/3 Stoich CH4: T_end={float64(tempK):.2f} K, peakY_CO={peakCO:.5f}, endY_CO={float64(yco):.5f}, maxElemErr={maxElemErr:.3e}, maxFL={maxFirstLawErr:.3e}"

  # --- MSC-2a: Exact Riccati vs 2000-substep RK4 reference (forward CO ox & reverse CO2 dissoc) ---
  when T is float64:
    let st = evalTwoStepStoich(1.0, 4.0)
    for tc in [(1850.0, 0.06, 0.10, 0.02, 5e-4, "Fwd CO->CO2"), (2800.0, 0.001, 0.01, 0.18, 5e-4, "Rev CO2->CO")]:
      let (tTest, co0, o20, co20, dtTest, name) = tc
      var cdStage2 = cd
      cdStage2.a1 = 0.0
      let rRic = stepTwoStepCombustionRiccati(cdStage2, 0.0, o20, co0, co20, 0.0, tTest, 1.0, dtTest)
      let k2f = cdStage2.a2f * exp(-cdStage2.tAct2f / tTest)
      let k2b = cdStage2.a2b * exp(-cdStage2.tAct2b / tTest)
      let nRk = 2000
      let hRk = dtTest / float64(nRk)
      var xi = 0.0
      proc rhs(x: float64): float64 =
        k2f * (co0 - x) * (o20 - st.s2O2 * x) - k2b * (co20 / st.nu2CO2 + x)
      for _ in 0 ..< nRk:
        let k1 = rhs(xi)
        let k2 = rhs(xi + 0.5 * hRk * k1)
        let k3 = rhs(xi + 0.5 * hRk * k2)
        let k4 = rhs(xi + hRk * k3)
        xi += (hRk / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
      let coRef = co0 - xi
      let errRic = abs(rRic.yCONew - coRef)
      doAssert errRic < 1e-12, &"Riccati vs RK4 mismatch ({name}): {errRic}"
      echo &"  MSC-2a Riccati vs RK4 ({name}): Y_CO={rRic.yCONew:.8f}, ref={coRef:.8f}, err={errRic:.3e}, Q={rRic.qCombJ:.2f} J"

  # --- MSC-2b: Cold-wall CO quenching (950 K) vs hot-core CO oxidation (1800 K) ---
  let rCold = stepTwoStepCombustionRiccati(cd, T(0.0), T(0.15), T(0.05), T(0.0), T(0.0), T(950.0), T(1.0), T(1e-2))
  let rHot = stepTwoStepCombustionRiccati(cd, T(0.0), T(0.15), T(0.05), T(0.0), T(0.0), T(1800.0), T(1.0), T(1e-2))
  doAssert float64(rCold.yCONew) > 0.049, "Cold wall should freeze CO oxidation"
  doAssert float64(rHot.yCONew) < 0.005, "Hot core should rapidly oxidize CO"
  echo &"  MSC-2b Quenching: Y_CO(950K)={float64(rCold.yCONew):.5f} vs Y_CO(1800K)={float64(rHot.yCONew):.6f}"

  # --- THP-1: Talbot (1980) Knudsen asymptotics ---
  let kCont = evalTalbotKth(1e-4, 0.05)
  let kEpstein = 2.0 * TalbotCs * 0.05 / (1.0 + 2.0 * 0.05)
  let kFM = evalTalbotKth(1e4, 0.05)
  let kWaldLim = (2.0 * TalbotCs * 1.61) / (6.0 * TalbotCm)
  doAssert abs(kCont - kEpstein) < 1e-3
  doAssert abs(kFM - kWaldLim) < 1e-3
  echo &"  THP-1 Talbot Kn: continuum={kCont:.5f} (Epstein {kEpstein:.5f}), FM={kFM:.5f} (Waldmann {kWaldLim:.5f})"

  # --- THP-2 & THP-3: Conservative soot thermophoresis + wall fouling + hot-wall repulsion ---
  let th = defaultSootThermophoresis[T]()
  const N = 16
  var fv = newSeq[T](N)
  var tSlab = newSeq[T](N)
  var vol = newSeq[T](N)
  let dx = T(0.005)
  let area = T(0.01)
  for i in 0 ..< N:
    fv[i] = T(1.0e-5)
    # Hot right side (1800 K) -> cold left side (400 K)
    tSlab[i] = T(400.0 + 1400.0 * (float64(i) + 0.5) / float64(N))
    vol[i] = dx * area
  var foulL = T(0.0)
  var foulR = T(0.0)
  var sc: ThermoScratch[T]

  var totVol0 = 0.0
  for i in 0 ..< N: totVol0 += float64(vol[i]) * float64(fv[i])

  # Warmup 1 step so scratch seqs are allocated
  stepThermophoresis1DSlab(th, fv, tSlab, vol, dx, T(0.02), T(350.0), T(1900.0), area, foulL, foulR, sc)

  when defined(nimAllocStats):
    let aBefore = getAllocStats()

  # Run 60 steps (including stiff dt where flux limiter engages if needed)
  for _ in 0 ..< 60:
    stepThermophoresis1DSlab(th, fv, tSlab, vol, dx, T(0.02), T(350.0), T(1900.0), area, foulL, foulR, sc)

  when defined(nimAllocStats):
    let aAfter = getAllocStats()
    let diffStr = $(aAfter - aBefore)
    doAssert diffStr == "(allocCount: 0, deallocCount: 0)", &"Expected zero steady-state allocs, got {diffStr}"
    echo &"  ALLOC steady-state (60 steps): {diffStr}"

  var totVolEnd = float64(foulL) + float64(foulR)
  var minFv = 1e30
  for i in 0 ..< N:
    totVolEnd += float64(vol[i]) * float64(fv[i])
    minFv = min(minFv, float64(fv[i]))
  let relVolErr = abs(totVolEnd - totVol0) / totVol0
  doAssert minFv >= 0.0, &"Negative soot fv: {minFv}"
  doAssert relVolErr <= tol, &"Soot volume conservation err: {relVolErr}"
  doAssert float64(foulL) > 0.0, "Cold left wall must accumulate fouling"
  doAssert float64(foulR) == 0.0, "Hot right wall must have exact 0.0 fouling (dust-free layer)"
  doAssert float64(fv[N - 1]) < 1.0e-5, "Hot right cell must deplete soot toward colder cells"

  # Closed non-fouling slab check (walls hotter than adjacent gas -> zero deposition, pure cold-end pileup)
  var fvClosed = newSeq[T](N)
  for i in 0 ..< N: fvClosed[i] = T(1.0e-5)
  var fClosedL = T(0.0); var fClosedR = T(0.0)
  for _ in 0 ..< 60:
    stepThermophoresis1DSlab(th, fvClosed, tSlab, vol, dx, T(0.10), T(2000.0), T(2000.0), area, fClosedL, fClosedR, sc)
  var totClosed = 0.0
  for i in 0 ..< N: totClosed += float64(vol[i]) * float64(fvClosed[i])
  let relClosedErr = abs(totClosed - totVol0) / totVol0
  doAssert fClosedL == T(0) and fClosedR == T(0)
  doAssert float64(fvClosed[0]) > 2.0 * float64(fvClosed[N - 1]), "Closed slab must pile soot at cold end"
  doAssert relClosedErr <= tol, &"Closed slab conservation err: {relClosedErr}"
  echo &"  THP-2a Closed Slab Pileup: fv[0]={float64(fvClosed[0]):.3e} >> fv[15]={float64(fvClosed[N-1]):.3e}, relErr={relClosedErr:.3e}"

  # Fouled emissivity check (scale thickness to realistic 10 um deposit)
  let epsClean = T(0.10)
  let epsFouled = evalFouledEmissivity(epsClean, th.foulEpsSoot, th.foulKappaM1, T(1.0e-5))
  doAssert float64(epsFouled) > 0.80 and float64(epsFouled) <= float64(th.foulEpsSoot)

  # Stiff 50x CFL thermophoresis positivity & conservation stress test (dt = 2.0 s)
  var fvStiff = newSeq[T](N)
  for i in 0 ..< N: fvStiff[i] = T(1.0e-5)
  var fStiffL = T(0.0); var fStiffR = T(0.0)
  for _ in 0 ..< 10:
    stepThermophoresis1DSlab(th, fvStiff, tSlab, vol, dx, T(2.0), T(350.0), T(1900.0), area, fStiffL, fStiffR, sc)
  var totStiff = float64(fStiffL) + float64(fStiffR)
  var minStiffFv = 1e30
  for i in 0 ..< N:
    totStiff += float64(vol[i]) * float64(fvStiff[i])
    minStiffFv = min(minStiffFv, float64(fvStiff[i]))
  let relStiffErr = abs(totStiff - totVol0) / totVol0
  doAssert minStiffFv >= 0.0 and relStiffErr <= tol, &"Stiff CFL err: min={minStiffFv}, rel={relStiffErr}"
  echo &"  THP-2b Stiff 50x-CFL (dt=2.0s): minFv={minStiffFv:.3e}, relVolErr={relStiffErr:.3e}, foulL={float64(fStiffL):.3e}"

  # Isothermal exact zero-drift check
  var fvIso = newSeq[T](N)
  var tIso = newSeq[T](N)
  for i in 0 ..< N:
    fvIso[i] = T(1.0e-5 * float64(i + 1))
    tIso[i] = T(1200.0)
  var fIsoL = T(0.0); var fIsoR = T(0.0)
  stepThermophoresis1DSlab(th, fvIso, tIso, vol, dx, T(0.05), T(1200.0), T(1200.0), area, fIsoL, fIsoR, sc)
  for i in 0 ..< N:
    doAssert fvIso[i] == T(1.0e-5 * float64(i + 1)), "Isothermal drift must be exact 0"
  doAssert fIsoL == T(0) and fIsoR == T(0)

  # Deterministic state hash
  var h = 14695981039346656037'u64
  h = hashVal(h, yf); h = hashVal(h, yo); h = hashVal(h, yco); h = hashVal(h, yco2); h = hashVal(h, tempK)
  h = hashVal(h, foulL); h = hashVal(h, foulR); h = hashVal(h, epsFouled)
  for i in 0 ..< N: h = hashVal(h, fv[i])
  echo &"  THP-2/3 Slab: fv[0]={float64(fv[0]):.3e} > fv[15]={float64(fv[N-1]):.3e}, foulL={float64(foulL):.3e}, foulR={float64(foulR):.1e}, relVolErr={relVolErr:.3e}, eps(10um)={float64(epsFouled):.4f}"
  echo &"  DET HASH [{label}]: 0x{h:016x}"

runSuite[float64]("f64")
runSuite[float32]("f32")
