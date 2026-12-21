## Build Slice 31 Pre-Flight Combined Live Prototype (Cycle 122, Slot 2)
##
## Compiles directly against live src/nim_physics:
## - math/*, determinism, parallel/pool, dynamics/world, dynamics/articulation,
##   dynamics/spatial, fluid/rheology, fluid/pbf_solver
##
## Verifies all frozen Build Slice 31 APIs and numerical gates:
##   NCG-1..4, CAV-1..5, ALLOC-1, DET-1 (f64 & f32, S == T1 == T4 == T8, ARC/ORC, SSE2/AVX2)

import std/[math, strformat, sequtils]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat, transform]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/collision/shapes
import ../../src/nim_physics/dynamics/[spatial, arena, world, articulation]
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/[rheology, pbf_solver]

const
  RuGas* = 8.31446261815324'f64  ## Universal gas constant J/(mol*K)
  TStdHenry* = 298.15'f64        ## Standard Henry's law reference temperature (K)
  TorrToPa* = 133.322387415'f64  ## Exact mmHg/Torr -> Pa
  RayleighCoeff* = 0.9146813946'f64 ## Gamma(5/6)*Gamma(1/2)/(sqrt(6)*Gamma(4/3))

type
  SatCurveKind* = enum
    sckClausiusClapeyron
    sckAntoineWater

  NcgMixtureDef*[T: SomeFloat] = object
    enabled*: bool
    satKind*: SatCurveKind
    pRef*: T            ## Reference pressure (Pa), default 101325
    tRef*: T            ## Reference boiling temp at pRef (K), default 373.15
    hFg*: T             ## Latent heat of vaporization (J/kg), default 2.257e6
    molarMassVapor*: T  ## M_v (kg/mol), default 0.01801528 (H2O)
    molarMassGas*: T    ## M_g (kg/mol), default 0.02897 (dry air)
    diffusivityRef*: T  ## Binary D_vg at (pRef, tRef) (m^2/s), default 2.6e-5
    gasCondK*: T        ## NCG thermal conductivity k_g (W/(m*K)), default 0.028
    prandtlGas*: T      ## Gas Prandtl number, default 0.71
    schmidtGas*: T      ## Gas Schmidt number, default 0.60
    henryH0*: T         ## Sander (2023) H^ominus at 298.15 K (mol/(m^3*Pa)), default 7.60e-6 (air)
    henryDsolHR*: T     ## -Delta_sol H / R (K), default 1400 (air)
    speciesDiffusivity*: T ## PBF species diffusion D (m^2/s), default 1e-4
    liquidDensity*: T   ## Reference liquid density rho_l (kg/m^3), default 998.2

  BubbleModelKind* = enum
    bmkRayleighPlesset
    bmkKellerMiksis

  CavitationDef*[T: SomeFloat] = object
    enabled*: bool
    bubbleModel*: BubbleModelKind
    pRef*: T            ## Ambient/reference pressure P_ref (Pa), default 101325
    pMin*: T            ## Lower pressure clamp P_min (Pa), default 100
    uRef*: T            ## Freestream reference speed U_ref (m/s) for suction Bernoulli
    betaDyn*: T         ## Suction Bernoulli scaling (default 1.0; 0 disables Bernoulli branch)
    rhoL*: T            ## Liquid density (kg/m^3), default 998.2
    rhoV*: T            ## Vapor density (kg/m^3), default 0.023
    muL*: T             ## Liquid dynamic viscosity (Pa*s), default 1.002e-3
    sigmaSurf*: T       ## Surface tension (N/m), default 0.0728
    soundSpeedL*: T     ## Liquid speed of sound c_l (m/s), default 1482.0
    gammaGas*: T        ## Polytropic gas exponent gamma, default 1.4
    nBubblesPerM3*: T   ## Schnerr-Sauer bubble number density n0 (1/m^3), default 1e11
    alphaNucMin*: T     ## Minimum nucleation void fraction, default 5e-4
    rMinRatio*: T       ## Minimum R/R0 clamp, default 1e-3
    cflBubble*: T       ## Adaptive RK4 CFL factor, default 0.05
    maxSubsteps*: int   ## Max RK4 internal substeps per outer dt, default 2048
    etaAcoustic*: T     ## Max fraction of collapse PV work converted to solid KE, default 0.25
    rStandoffMin*: T    ## Minimum acoustic standoff distance r_min (m), default 0.005

  BubbleState*[T: SomeFloat] = object
    r*: T
    rDot*: T
    r0*: T
    pGas0*: T

  BubbleStepResult*[T: SomeFloat] = object
    state*: BubbleState[T]
    rMin*: T
    pMax*: T
    acImpulse*: T       ## Telescoping sum max(0, rho_l * Delta(R^2 * Rdot)) [Pa*m*s]
    eAvail*: T          ## Available collapse PV work [J]
    substeps*: int

func defaultNcgWaterAir*[T: SomeFloat](): NcgMixtureDef[T] =
  NcgMixtureDef[T](
    enabled: false,
    satKind: sckAntoineWater,
    pRef: T(101325.0),
    tRef: T(373.15),
    hFg: T(2.257e6),
    molarMassVapor: T(0.01801528),
    molarMassGas: T(0.02897),
    diffusivityRef: T(2.6e-5),
    gasCondK: T(0.028),
    prandtlGas: T(0.71),
    schmidtGas: T(0.60),
    henryH0: T(7.60e-6),
    henryDsolHR: T(1400.0),
    speciesDiffusivity: T(1e-4),
    liquidDensity: T(998.2),
  )

func defaultCavitationWater*[T: SomeFloat](): CavitationDef[T] =
  CavitationDef[T](
    enabled: false,
    bubbleModel: bmkKellerMiksis,
    pRef: T(101325.0),
    pMin: T(100.0),
    uRef: T(0.0),
    betaDyn: T(1.0),
    rhoL: T(998.2),
    rhoV: T(0.023),
    muL: T(1.002e-3),
    sigmaSurf: T(0.0728),
    soundSpeedL: T(1482.0),
    gammaGas: T(1.4),
    nBubblesPerM3: T(1e11),
    alphaNucMin: T(5e-4),
    rMinRatio: T(1e-3),
    cflBubble: T(0.02),
    maxSubsteps: 2048,
    etaAcoustic: T(0.25),
    rStandoffMin: T(0.005),
  )

# ---------------------------------------------------------------------------
# 1. NCG Saturation, Dalton Dew Point, Colburn-Hougen & Henry's Law (f64 core)
# ---------------------------------------------------------------------------

func evalPSatF64(kind: SatCurveKind; pRef, tRef, hFg, mv, tempK: float64): tuple[pSat, dpDt: float64] {.inline.} =
  let tc = max(tempK, 200.0)
  if kind == sckAntoineWater:
    # NIST Antoine for water (1-100 C, Bridgeman & Aldrich 1964):
    # log10(P_mmHg) = 8.07131 - 1730.63 / (T_C + 233.426) = 8.07131 - 1730.63 / (T_K - 39.724)
    let denom = max(tc - 39.724, 1.0)
    let log10P = 8.07131 - 1730.63 / denom
    let pSat = pow(10.0, log10P) * TorrToPa
    let dpDt = pSat * ln(10.0) * 1730.63 / (denom * denom)
    (pSat, dpDt)
  else:
    let coeff = (hFg * mv) / RuGas
    let pSat = pRef * exp(coeff * (1.0 / tRef - 1.0 / tc))
    let dpDt = pSat * coeff / (tc * tc)
    (pSat, dpDt)

func evalTSatF64(kind: SatCurveKind; pRef, tRef, hFg, mv, pPa: float64): float64 {.inline.} =
  let p = max(pPa, 1.0)
  if kind == sckAntoineWater:
    let log10P = log10(p / TorrToPa)
    39.724 + 1730.63 / max(8.07131 - log10P, 1e-6)
  else:
    let coeff = (hFg * mv) / RuGas
    1.0 / max(1.0 / tRef - ln(p / pRef) / coeff, 1e-9)

func evalPSat*[T: SomeFloat](m: NcgMixtureDef[T]; tempK: T): T {.inline.} =
  T(evalPSatF64(m.satKind, float64(m.pRef), float64(m.tRef), float64(m.hFg), float64(m.molarMassVapor), float64(tempK)).pSat)

func evalTSat*[T: SomeFloat](m: NcgMixtureDef[T]; pPa: T): T {.inline.} =
  T(evalTSatF64(m.satKind, float64(m.pRef), float64(m.tRef), float64(m.hFg), float64(m.molarMassVapor), float64(pPa)))

func evalNcgMoleFrac*[T: SomeFloat](m: NcgMixtureDef[T]; wGas: T): T {.inline.} =
  let wg = clamp(float64(wGas), 0.0, 1.0)
  let ng = wg / float64(m.molarMassGas)
  let nv = (1.0 - wg) / float64(m.molarMassVapor)
  T(ng / max(ng + nv, 1e-30))

func evalDewPoint*[T: SomeFloat](m: NcgMixtureDef[T]; pTot, wGas: T): T {.inline.} =
  let yg = float64(evalNcgMoleFrac(m, wGas))
  let pv = max(1.0, (1.0 - yg) * float64(pTot))
  T(evalTSatF64(m.satKind, float64(m.pRef), float64(m.tRef), float64(m.hFg), float64(m.molarMassVapor), pv))

func evalColburnHougenExact*[T: SomeFloat](
  m: NcgMixtureDef[T];
  pTot, tWall, wGas, hPure, shOverL: T;
): tuple[hEff, tInt, tDew: T, iters: int] =
  ## Analytical-Newton bracketed Colburn-Hougen (1934) interfacial balance in f64.
  let p = max(float64(pTot), 1.0)
  let tw = float64(tWall)
  let hp = max(float64(hPure), 0.0)
  let sh = max(float64(shOverL), 0.0)
  let wg = clamp(float64(wGas), 0.0, 1.0)
  let ygB = float64(evalNcgMoleFrac(m, T(wg)))
  let yvB = max(0.0, 1.0 - ygB)
  let tDew =
    if yvB <= 1e-12: 200.0
    else: evalTSatF64(m.satKind, float64(m.pRef), float64(m.tRef), float64(m.hFg), float64(m.molarMassVapor), yvB * p)

  if wg <= 1e-12:
    if tw >= tDew: return (T(0), T(tw), T(tDew), 0)
    return (T(hp), T(tDew), T(tDew), 0)
  if tw >= tDew or hp <= 0.0 or sh <= 0.0:
    return (T(0), T(tw), T(tDew), 0)

  let hConv = sh * float64(m.gasCondK) * pow(float64(m.prandtlGas) / max(float64(m.schmidtGas), 1e-6), 1.0 / 3.0)
  let mv = float64(m.molarMassVapor)
  let hfg = float64(m.hFg)
  let pRef = float64(m.pRef)
  let tRef = float64(m.tRef)
  let dRef = float64(m.diffusivityRef)

  var lo = tw
  var hi = tDew
  var ti = 0.5 * (lo + hi)
  var iters = 0
  for it in 1 .. 16:
    iters = it
    let tAvg = 0.5 * (ti + tDew)
    let dvg = dRef * (pRef / p) * pow(tAvg / tRef, 1.75)
    let (ps, dps) = evalPSatF64(m.satKind, pRef, tRef, hfg, mv, ti)
    let yvi = min(ps / p, 1.0 - 1e-12)
    let ygi = max(1.0 - yvi, 1e-12)
    let ratio = max(ygi / max(ygB, 1e-12), 1.0)
    let pref = (p / (RuGas * tAvg)) * sh * dvg * mv * hfg
    let qCond = pref * ln(ratio)
    let qGas = hConv * (tDew - ti) + qCond
    let r = hp * (ti - tw) - qGas
    let scale = max(1.0, abs(hp * (tDew - tw)))
    if abs(r) <= 1e-10 * scale:
      break
    if r < 0.0: lo = ti else: hi = ti
    let dYgiDt = -dps / p
    let dQcondDt = pref * (dYgiDt / ygi)
    let dr = hp + hConv - dQcondDt
    var nextT = if dr > 1e-12: ti - r / dr else: 0.5 * (lo + hi)
    if nextT <= lo or nextT >= hi:
      nextT = 0.5 * (lo + hi)
    ti = nextT
    if (hi - lo) <= 1e-11 * max(1.0, abs(ti)):
      break

  let hEff = hp * (ti - tw) / max(tDew - tw, 1e-12)
  (T(max(0.0, hEff)), T(ti), T(tDew), iters)

func evalHenryPartition*[T: SomeFloat](
  m: NcgMixtureDef[T];
  pTot, tempK, fGasTot, fVapor: T;
): tuple[wEq, fDiss, fFree: T] =
  ## Sander (2023) van 't Hoff Henry's law equilibrium & two-phase dissolved/free split.
  let p = max(float64(pTot), 1.0)
  let tc = max(float64(tempK), 200.0)
  let fg = clamp(float64(fGasTot), 0.0, 1.0)
  let fv = clamp(float64(fVapor), 0.0, 1.0)
  let hT = float64(m.henryH0) * exp(float64(m.henryDsolHR) * (1.0 / tc - 1.0 / TStdHenry))
  let wEqFull = hT * p * float64(m.molarMassGas) / max(float64(m.liquidDensity), 1.0)
  if fv <= 1e-12:
    let fDiss = min(fg, wEqFull)
    return (T(wEqFull), T(fDiss), T(max(0.0, fg - fDiss)))
  if fg <= 1e-15 or fv >= 1.0 - 1e-12:
    return (T(wEqFull), T(0.0), T(fg))
  # Monotone root: fFree + (1 - fv) * wEqFull * yg(fFree) = fg
  let mv = float64(m.molarMassVapor)
  let mg = float64(m.molarMassGas)
  let liqW = (1.0 - fv) * wEqFull
  var lo = 0.0
  var hi = fg
  for _ in 0 ..< 50:
    let mid = 0.5 * (lo + hi)
    let ng = mid / mg
    let nv = fv / mv
    let yg = ng / max(ng + nv, 1e-30)
    let val = mid + liqW * yg
    if val < fg: lo = mid else: hi = mid
    if hi - lo <= 1e-15 * max(1.0, fg): break
  let fFree = 0.5 * (lo + hi)
  let fDiss = max(0.0, fg - fFree)
  (T(wEqFull), T(fDiss), T(fFree))

func evalPairCondConductance*[T: SomeFloat](
  vp: VaporPlumeDef[T];
  ncg: NcgMixtureDef[T];
  fvI, fvJ, fgI, fgJ, tI, tJ, volI, volJ, uRelMag: T;
): T {.inline.} =
  ## Unified condensation conductance for all 5 PBF/multiphysics call sites (Trap 1).
  let gPure = evalRanzMarshallCondConductance(vp, fvI, fvJ, volI, volJ, uRelMag)
  if (not ncg.enabled) or gPure <= T(0):
    return gPure
  let fvMax = max(fvI, fvJ)
  if fvMax <= T(1e-8): return T(0)
  let wgPair =
    if fvI > fvJ: fgI / max(fvI + fgI, T(1e-12))
    elif fvJ > fvI: fgJ / max(fvJ + fgJ, T(1e-12))
    else: max(fgI / max(fvI + fgI, T(1e-12)), fgJ / max(fvJ + fgJ, T(1e-12)))
  if wgPair <= T(1e-12):
    return gPure
  let tCold = min(tI, tJ)
  let tHot = max(tI, tJ)
  let db = max(vp.bubbleDiameter, T(1e-5))
  let reL = vp.rhoL * uRelMag * db / max(vp.muL, T(1e-9))
  let muG = T(1.8e-5)  ## Gas-side dynamic viscosity (Pa*s); Trap 9: gas-side Re_g, never liquid Re_l
  let reG = vp.rhoV * uRelMag * db / muG
  let shOverL = (T(2) + T(0.6) * sqrt(max(reG, T(0))) * pow(max(ncg.schmidtGas, T(1e-6)), T(1.0 / 3.0))) / db
  let prL = vp.muL * vp.cpL / max(vp.kL, T(1e-12))
  let hPure = (T(2) + T(0.6) * sqrt(max(reL, T(0))) * pow(max(prL, T(1e-6)), T(1.0 / 3.0))) * vp.kL / db
  let (hEff, _, tDew, _) = evalColburnHougenExact(ncg, ncg.pRef, tCold, wgPair, hPure, shOverL)
  if hEff <= T(0) or tCold >= tDew:
    return T(0)
  let ratio = min(T(1), (tDew - tCold) / max(tHot - tCold, T(1e-6)))
  gPure * (hEff / max(hPure, T(1e-12))) * ratio

# ---------------------------------------------------------------------------
# 2. Cavitation: Pressure Reconstruction, Rayleigh-Plesset/Keller-Miksis, Schnerr-Sauer
# ---------------------------------------------------------------------------

func evalLocalFluidPressure*[T: SomeFloat](
  cav: CavitationDef[T];
  lamI, vol0, subDt: T;
  velI, uFrame: Vec3[T];
): T {.inline.} =
  ## Suction-clamped PBF + Bernoulli pressure reconstruction (zero stagnation double-counting).
  let pPbf = if subDt > T(0) and vol0 > T(0): max(T(0), -lamI / (vol0 * subDt * subDt)) else: T(0)
  let vRelSq = lengthSq(velI - uFrame)
  let suction = cav.betaDyn * min(T(0), T(0.5) * cav.rhoL * (cav.uRef * cav.uRef - vRelSq))
  max(cav.pMin, cav.pRef + pPbf + suction)

func bubbleAccelF64(
  model: BubbleModelKind;
  r, rDot, r0, pGas0, pInf, pV, rhoL, muL, sigma, cL, gamma: float64;
): tuple[rDDot, pInterior: float64] {.inline.} =
  let rSafe = max(r, 1e-9)
  let pGas = pGas0 * pow(r0 / rSafe, 3.0 * gamma)
  let pB = pV + pGas - 2.0 * sigma / rSafe - 4.0 * muL * rDot / rSafe
  if model == bmkRayleighPlesset:
    let rDDot = ((pB - pInf) / rhoL - 1.5 * rDot * rDot) / rSafe
    return (rDDot, pV + pGas)
  # Keller-Miksis (1980) with implicit viscous dP_B/dt move to LHS
  let ma = clamp(rDot / max(cL, 1.0), -0.85, 0.85)
  let dPbNoAcc = (-3.0 * gamma * pGas + 2.0 * sigma / rSafe + 4.0 * muL * rDot / rSafe) * (rDot / rSafe)
  let rhs = ((1.0 + ma) * (pB - pInf) + (rSafe / cL) * dPbNoAcc) / rhoL - 1.5 * (1.0 - ma / 3.0) * rDot * rDot
  let denom = max((1.0 - ma) * rSafe + 4.0 * muL / (rhoL * cL), 1e-12)
  (rhs / denom, pV + pGas)

func stepBubbleAdaptiveRk4*[T: SomeFloat](
  cav: CavitationDef[T];
  st: BubbleState[T];
  pInf, pV, dt: T;
): BubbleStepResult[T] =
  ## Adaptive-substep RK4 in float64 with exact telescoping acoustic collapse impulse.
  var r = max(float64(st.r), 1e-9)
  var rd = float64(st.rDot)
  let r0 = max(float64(st.r0), 1e-9)
  let pGas0 = max(float64(st.pGas0), 0.0)
  let pInf64 = float64(pInf)
  let pV64 = float64(pV)
  let rhoL = max(float64(cav.rhoL), 1.0)
  let muL = max(float64(cav.muL), 0.0)
  let sigma = max(float64(cav.sigmaSurf), 0.0)
  let cL = max(float64(cav.soundSpeedL), 10.0)
  let gamma = float64(cav.gammaGas)
  let rFloor = max(r0 * float64(cav.rMinRatio), 1e-9)
  let cfl = clamp(float64(cav.cflBubble), 0.005, 0.25)

  var rMin = r
  var pMax = pV64 + pGas0 * pow(r0 / r, 3.0 * gamma)
  var acImp = 0.0
  var tRem = max(float64(dt), 0.0)
  var sub = 0
  let rStart = r

  while tRem > 1e-15 and sub < cav.maxSubsteps:
    inc sub
    let (a1, pInt1) = bubbleAccelF64(cav.bubbleModel, r, rd, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)
    if pInt1 > pMax: pMax = pInt1
    let pGasCur = pGas0 * pow(r0 / r, 3.0 * gamma)
    let pDiff = abs(pV64 + pGasCur - 2.0 * sigma / r - pInf64)
    let vScale = max(abs(rd), sqrt(pDiff / rhoL) + 1e-6)
    var h = min(tRem, cfl * r / vScale)
    if abs(a1) > 1e-9:
      h = min(h, cfl * sqrt(r / abs(a1)))
    h = max(h, min(tRem, 1e-11))

    # RK4
    let r2 = max(rFloor, r + 0.5 * h * rd)
    let rd2 = rd + 0.5 * h * a1
    let (a2, _) = bubbleAccelF64(cav.bubbleModel, r2, rd2, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let r3 = max(rFloor, r + 0.5 * h * rd2)
    let rd3 = rd + 0.5 * h * a2
    let (a3, _) = bubbleAccelF64(cav.bubbleModel, r3, rd3, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let r4 = max(rFloor, r + h * rd3)
    let rd4 = rd + h * a3
    let (a4, _) = bubbleAccelF64(cav.bubbleModel, r4, rd4, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let qPrev = r * r * rd
    var rNext = r + (h / 6.0) * (rd + 2.0 * rd2 + 2.0 * rd3 + rd4)
    var rdNext = rd + (h / 6.0) * (a1 + 2.0 * a2 + 2.0 * a3 + a4)
    if rNext <= rFloor:
      rNext = rFloor
      if rdNext < 0.0: rdNext = 0.0
    let qNext = rNext * rNext * rdNext
    let dq = rhoL * (qNext - qPrev)
    if dq > 0.0: acImp += dq

    r = rNext
    rd = rdNext
    if r < rMin: rMin = r
    let pInt = pV64 + pGas0 * pow(r0 / r, 3.0 * gamma)
    if pInt > pMax: pMax = pInt
    tRem -= h

  let eAvail = (4.0 * PI / 3.0) * max(0.0, pInf64 - pV64) * max(0.0, rStart*rStart*rStart - rMin*rMin*rMin)
  BubbleStepResult[T](
    state: BubbleState[T](r: T(r), rDot: T(rd), r0: T(r0), pGas0: T(pGas0)),
    rMin: T(rMin),
    pMax: T(pMax),
    acImpulse: T(acImp),
    eAvail: T(eAvail),
    substeps: sub,
  )

func stepSchnerrSauerLogistic*[T: SomeFloat](
  cav: CavitationDef[T];
  fvIn, pLocal, pV, alphaNucSeed, dt: T;
): tuple[fv, alphaV: T] =
  ## Exact 4-substep logistic Schnerr-Sauer (2001) propagator (no alpha_v=1 absorbing lockup).
  let rhoL = float64(cav.rhoL)
  let rhoV = float64(cav.rhoV)
  let n0 = max(float64(cav.nBubblesPerM3), 1.0)
  let pDiff = float64(pV) - float64(pLocal)
  let aNuc = clamp(max(float64(cav.alphaNucMin), float64(alphaNucSeed)), 1e-9, 0.2)
  let fNuc = (aNuc * rhoV) / (aNuc * rhoV + (1.0 - aNuc) * rhoL)
  var fv = clamp(float64(fvIn), 0.0, 1.0)
  if pDiff == 0.0 or dt <= T(0):
    let av = (fv / rhoV) / max(fv / rhoV + (1.0 - fv) / rhoL, 1e-30)
    return (T(fv), T(av))

  let sgn = if pDiff > 0.0: 1.0 else: -1.0
  let rDotAsymp = sgn * sqrt((2.0 / 3.0) * abs(pDiff) / rhoL)
  let hSub = float64(dt) * 0.25
  for _ in 0 ..< 4:
    let fWork =
      if pDiff > 0.0: max(fv, fNuc)
      else: min(fv, 1.0 - 1e-9)
    if pDiff < 0.0 and fWork <= fNuc:
      fv = 0.0
      break
    let av = clamp((fWork / rhoV) / max(fWork / rhoV + (1.0 - fWork) / rhoL, 1e-30), aNuc, 1.0 - 1e-9)
    let rB = pow((av / (1.0 - av)) * (3.0 / (4.0 * PI * n0)), 1.0 / 3.0)
    let kRate = (3.0 / max(rB, 1e-8)) * rDotAsymp
    let eTerm = exp(clamp(-kRate * hSub, -60.0, 60.0))
    fv = clamp(fWork / (fWork + (1.0 - fWork) * eTerm), 0.0, 1.0)
    if pDiff < 0.0 and fv <= fNuc * 1.01:
      fv = 0.0
      break
  let avOut = (fv / rhoV) / max(fv / rhoV + (1.0 - fv) / rhoL, 1e-30)
  (T(fv), T(avOut))

# ---------------------------------------------------------------------------
# 3. M-Matrix SPD Species Diffusion PCG over live PbfFluidSystem neighbor slab
# ---------------------------------------------------------------------------

type
  SpeciesPcgScratch*[T: SomeFloat] = object
    b*, diag*, x*, r*, z*, p*, ap*, chunkSums*: seq[T]

  SpeciesWorkerCtx[T: SomeFloat] = object
    nf: int
    dt, diffD, h2, eps2, mSingle, rho0Single, hInv, h: T
    px, py, pz, rho, fg, inX, outY, diag, rhs: ptr UncheckedArray[T]
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    ffMax: int32
    ffHasOv: bool

func wendlandGradOverR[T: SomeFloat](r2, h: T): T {.inline.} =
  let r = sqrt(r2)
  let q = r / h
  if q >= T(1) or r <= T(1e-12): return T(0)
  let omq = T(1) - q
  let sigma = T(21.0 / (2.0 * PI)) / (h * h * h)
  # dW/dr = sigma * (-20 q (1-q)^3 / h) -> (dW/dr)/r = -20 sigma (1-q)^3 / h^2
  -T(20) * sigma * omq * omq * omq / (h * h)

proc speciesDiagRhsWorker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.gcsafe.} =
  let c = cast[ptr SpeciesWorkerCtx[T]](user)
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vi = c.mSingle / max(c.rho[i], T(0.25) * c.rho0Single)
    var dAcc = c.mSingle
    template acc(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let dx = xi - c.px[j]; let dy = yi - c.py[j]; let dz = zi - c.pz[j]
        let r2 = dx*dx + dy*dy + dz*dz
        if r2 < c.h2 and r2 > T(1e-24):
          let vj = c.mSingle / max(c.rho[j], T(0.25) * c.rho0Single)
          let gij = c.rho0Single * vi * vj * c.diffD * (-wendlandGradOverR(r2, c.h)) * r2 / (r2 + c.eps2)
          dAcc += c.dt * gij
    let cnt = int(c.ffCnt[i])
    let base = i * int(c.ffMax)
    let lim = min(cnt, int(c.ffMax))
    for k in 0 ..< lim: acc(c.ffSlab[base + k])
    if c.ffHasOv and cnt > int(c.ffMax):
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): acc(c.ffOvIdx[e])
    c.diag[i] = dAcc
    c.rhs[i] = c.mSingle * c.fg[i]

proc speciesMatvecWorker[T: SomeFloat](startIdx, endIdx: int; user: pointer) {.gcsafe.} =
  let c = cast[ptr SpeciesWorkerCtx[T]](user)
  for i in startIdx ..< endIdx:
    let xi = c.px[i]; let yi = c.py[i]; let zi = c.pz[i]
    let vi = c.mSingle / max(c.rho[i], T(0.25) * c.rho0Single)
    let ui = c.inX[i]
    var ax = c.mSingle * ui
    template acc(jIdx: int32) =
      let j = int(jIdx)
      if j != i:
        let dx = xi - c.px[j]; let dy = yi - c.py[j]; let dz = zi - c.pz[j]
        let r2 = dx*dx + dy*dy + dz*dz
        if r2 < c.h2 and r2 > T(1e-24):
          let vj = c.mSingle / max(c.rho[j], T(0.25) * c.rho0Single)
          let gij = c.rho0Single * vi * vj * c.diffD * (-wendlandGradOverR(r2, c.h)) * r2 / (r2 + c.eps2)
          ax += c.dt * gij * (ui - c.inX[j])
    let cnt = int(c.ffCnt[i])
    let base = i * int(c.ffMax)
    let lim = min(cnt, int(c.ffMax))
    for k in 0 ..< lim: acc(c.ffSlab[base + k])
    if c.ffHasOv and cnt > int(c.ffMax):
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): acc(c.ffOvIdx[e])
    c.outY[i] = ax

proc applySpeciesDiffusionPcg[T: SomeFloat](
  f: var PbfFluidSystem[T];
  gasFrac: var seq[T];
  sc: var SpeciesPcgScratch[T];
  diffD, dt: T;
  poolPtr: ptr ForkJoinPool;
): int =
  let nf = f.pos.len
  if nf == 0 or diffD <= T(0) or dt <= T(0): return 0
  if sc.b.len != nf:
    sc.b.setLen(nf); sc.diag.setLen(nf); sc.x.setLen(nf)
    sc.r.setLen(nf); sc.z.setLen(nf); sc.p.setLen(nf); sc.ap.setLen(nf)
  var ctx = SpeciesWorkerCtx[T](
    nf: nf, dt: dt, diffD: diffD,
    h: f.kernel.h, h2: f.kernel.h * f.kernel.h,
    eps2: T(0.01) * f.kernel.h * f.kernel.h,
    mSingle: f.particleMass, rho0Single: f.cfg.restDensity,
    px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
    py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
    pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    fg: cast[ptr UncheckedArray[T]](addr gasFrac[0]),
    inX: cast[ptr UncheckedArray[T]](addr sc.x[0]),
    outY: cast[ptr UncheckedArray[T]](addr sc.ap[0]),
    diag: cast[ptr UncheckedArray[T]](addr sc.diag[0]),
    rhs: cast[ptr UncheckedArray[T]](addr sc.b[0]),
    ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
    ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
    ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
    ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
    ffMax: f.scratch.ffSlab.maxSlab,
    ffHasOv: f.scratch.ffSlab.hasOverflow,
  )
  if poolPtr != nil:
    poolPtr[].parallelFor(nf, 64, speciesDiagRhsWorker[T], addr ctx)
  else:
    speciesDiagRhsWorker[T](0, nf, addr ctx)

  for i in 0 ..< nf: sc.x[i] = gasFrac[i]
  ctx.inX = cast[ptr UncheckedArray[T]](addr sc.x[0])
  if poolPtr != nil:
    poolPtr[].parallelFor(nf, 64, speciesMatvecWorker[T], addr ctx)
  else:
    speciesMatvecWorker[T](0, nf, addr ctx)

  var rz = T(0)
  var bNorm2 = T(0)
  for i in 0 ..< nf:
    sc.r[i] = sc.b[i] - sc.ap[i]
    sc.z[i] = sc.r[i] / max(sc.diag[i], T(1e-30))
    sc.p[i] = sc.z[i]
    rz += sc.r[i] * sc.z[i]
    bNorm2 += sc.b[i] * sc.b[i]
  let tol = when T is float32: T(1e-6) else: T(1e-13)
  let tol2 = tol * tol * max(bNorm2, T(1e-30))
  var iters = 0
  for it in 1 .. 60:
    if rz <= tol2: break
    iters = it
    ctx.inX = cast[ptr UncheckedArray[T]](addr sc.p[0])
    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, speciesMatvecWorker[T], addr ctx)
    else:
      speciesMatvecWorker[T](0, nf, addr ctx)
    var pAp = T(0)
    for i in 0 ..< nf: pAp += sc.p[i] * sc.ap[i]
    if pAp <= T(1e-30): break
    let alpha = rz / pAp
    var rzNew = T(0)
    for i in 0 ..< nf:
      sc.x[i] += alpha * sc.p[i]
      sc.r[i] -= alpha * sc.ap[i]
      sc.z[i] = sc.r[i] / max(sc.diag[i], T(1e-30))
      rzNew += sc.r[i] * sc.z[i]
    if rzNew <= tol2: break
    let beta = rzNew / max(rz, T(1e-30))
    for i in 0 ..< nf: sc.p[i] = sc.z[i] + beta * sc.p[i]
    rz = rzNew
  for i in 0 ..< nf: gasFrac[i] = sc.x[i]
  iters

# ---------------------------------------------------------------------------
# 4. Run All Gates for Precision T
# ---------------------------------------------------------------------------

proc runSlice31Preflight[T: SomeFloat](label: string; numThreads: int): uint64 =
  var h = initStateHasher()
  var pool: ForkJoinPool
  var poolPtr: ptr ForkJoinPool = nil
  if numThreads > 0:
    pool = initForkJoinPool(numThreads)
    poolPtr = addr pool
  defer:
    if poolPtr != nil: pool.shutdown()

  # --- NCG-1: Saturation round-trip & dew-point depression ---
  let ncg = defaultNcgWaterAir[T]()
  let p373 = evalPSat(ncg, T(373.15))
  var maxRtErr = T(0)
  for k in 0 .. 18:
    let tk = T(280.0 + float64(k) * 5.0)
    let ps = evalPSat(ncg, tk)
    let tr = evalTSat(ncg, ps)
    maxRtErr = max(maxRtErr, abs(tr - tk))
  let tDew50 = evalDewPoint(ncg, T(101325.0), T(0.5))
  assert abs(float64(p373) - 101325.0) / 101325.0 < 5e-4, "NCG-1 P_sat(373.15)"
  assert float64(maxRtErr) < (when T is float32: 1e-4 else: 1e-12), "NCG-1 round-trip"
  assert float64(tDew50) < 361.0 and float64(tDew50) > 359.0, "NCG-1 dew point"
  h.update(p373); h.update(maxRtErr); h.update(tDew50)

  # --- NCG-2: Colburn-Hougen condensation suppression & unified pair conductance ---
  let wgs = [0.0, 0.01, 0.05, 0.25, 0.80, 0.95]
  var prevH = T(1e9)
  var maxChIters = 0
  for wg in wgs:
    let (hEff, tInt, tDew, iters) = evalColburnHougenExact(ncg, T(101325.0), T(333.15), T(wg), T(10000.0), T(120.0))
    if iters > maxChIters: maxChIters = iters
    assert hEff <= prevH + T(1e-6), "NCG-2 monotone suppression"
    if wg == 0.0: assert abs(float64(hEff) - 10000.0) < 1e-3, "NCG-2 pure steam"
    if wg == 0.95: assert hEff == T(0), "NCG-2 dew-point shutoff"
    prevH = hEff
    h.update(hEff); h.update(tInt); h.update(tDew)
  assert maxChIters <= 5, "NCG-2 Newton convergence <= 5 iters"

  # Trap 1 check: disabled NCG must be bit-identical to evalRanzMarshallCondConductance
  var vp = defaultVaporPlume[T]()
  vp.enableCondensation = true
  let gBase = evalRanzMarshallCondConductance(vp, T(0.25), T(0.0), T(1.25e-4), T(1.25e-4), T(0.5))
  let gDisabled = evalPairCondConductance(vp, ncg, T(0.25), T(0.0), T(0.02), T(0.0), T(373.15), T(333.15), T(1.25e-4), T(1.25e-4), T(0.5))
  assert gBase == gDisabled, "Trap 1: disabled NCG bit-identical to Ranz-Marshall"
  var ncgOn = ncg; ncgOn.enabled = true
  let gSuppressed = evalPairCondConductance(vp, ncgOn, T(0.25), T(0.0), T(0.02), T(0.0), T(373.15), T(333.15), T(1.25e-4), T(1.25e-4), T(0.5))
  if numThreads == 0: echo fmt"[{label}] Trap9 gas-side Sh_g: gBase={float64(gBase):.4e} gSup={float64(gSuppressed):.4e} ratio={float64(gSuppressed)/max(float64(gBase),1e-30):.4f}"
  assert gSuppressed > T(0) and gSuppressed < gBase * T(0.60), "NCG-2 strong suppression"
  h.update(gSuppressed)

  # --- NCG-3: Henry's law solubility, exsolution & two-phase partition ---
  let (wEq1, _, _) = evalHenryPartition(ncgOn, T(101325.0), T(298.15), T(0.0), T(0.0))
  let (_, fDissLow, fFreeLow) = evalHenryPartition(ncgOn, T(20265.0), T(298.15), wEq1, T(0.0))
  let (wEqHot, _, _) = evalHenryPartition(ncgOn, T(101325.0), T(363.15), T(0.0), T(0.0))
  let (_, fDiss2p, fFree2p) = evalHenryPartition(ncgOn, T(101325.0), T(350.0), T(0.005), T(0.10))
  assert abs(float64(wEq1) * 1e6 - 22.35) < 1.5, "NCG-3 air in water ~22-23 ppm"
  assert fFreeLow > T(0) and abs(float64(fDissLow + fFreeLow - wEq1)) < 1e-6, "NCG-3 pressure exsolution"
  assert wEqHot < wEq1, "NCG-3 retrograde solubility"
  assert abs(float64(fDiss2p + fFree2p) - 0.005) < (when T is float32: 1e-6 else: 1e-13), "NCG-3 2-phase mass balance"
  h.update(wEq1); h.update(fFreeLow); h.update(fFree2p)

  # --- NCG-4: M-matrix SPD species diffusion on live PbfFluidSystem + ALLOC-1 ---
  var cfg = defaultPbfConfig[T](T(0.05))
  cfg.substeps = 1; cfg.iterations = 2; cfg.gravity = zeroVec3[T]()
  var f = initPbfFluid[T](cfg)
  f.addFluidBox(vec3(T(0), T(0), T(0)), 4, 4, 4)
  f.step(T(0.002))  # populates predX/Y/Z, rho, ffSlab
  let nf = f.pos.len
  var gasFrac = newSeq[T](nf)
  var m0 = T(0)
  for i in 0 ..< nf:
    gasFrac[i] = if f.pos[i].x < T(0.10): T(0.08) else: T(0.01)
    m0 += f.particleMass * gasFrac[i]
  var specSc: SpeciesPcgScratch[T]
  discard applySpeciesDiffusionPcg(f, gasFrac, specSc, T(1e-3), T(0.01), poolPtr) # warm up scratch
  GC_fullCollect()
  let memBefore = getOccupiedMem()
  for _ in 0 ..< 8:
    discard applySpeciesDiffusionPcg(f, gasFrac, specSc, T(1e-3), T(0.01), poolPtr)
  let memAfter = getOccupiedMem()
  let allocDelta = if memAfter > memBefore: memAfter - memBefore else: 0
  var m1 = T(0); var minFg = T(1); var maxFg = T(0)
  for i in 0 ..< nf:
    m1 += f.particleMass * gasFrac[i]
    if gasFrac[i] < minFg: minFg = gasFrac[i]
    if gasFrac[i] > maxFg: maxFg = gasFrac[i]
    h.update(gasFrac[i])
  let relMassErr = abs(m1 - m0) / max(m0, T(1e-30))
  assert float64(relMassErr) < (when T is float32: 1e-5 else: 1e-13), "NCG-4 mass conservation"
  assert minFg >= T(0.01) - T(1e-6) and maxFg <= T(0.08) + T(1e-6), "NCG-4 discrete maximum principle"
  assert allocDelta == 0, "ALLOC-1 zero steady-state allocations in species diffusion PCG"

  # --- CAV-1: Pure Rayleigh collapse time & conservative RP Hamiltonian ---
  var cavRp = defaultCavitationWater[T]()
  cavRp.enabled = true; cavRp.bubbleModel = bmkRayleighPlesset
  cavRp.muL = T(0); cavRp.sigmaSurf = T(0)
  let r0 = T(1e-3); let pInf = T(101325.0); let pV = T(2338.0)
  let tauExact = RayleighCoeff * float64(r0) * sqrt(float64(cavRp.rhoL) / float64(pInf - pV))
  var stPure = BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(0))
  var tCol = 0.0
  for step in 1 .. 1200:
    let res = stepBubbleAdaptiveRk4(cavRp, stPure, pInf, pV, T(1e-7))
    stPure = res.state
    tCol = float64(step) * 1e-7
    if float64(stPure.r) <= float64(r0) * 1.1e-3: break
  let tauErr = abs(tCol - tauExact) / tauExact
  assert tauErr < 2e-3, "CAV-1 Rayleigh collapse time"

  var stCons = BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(2000.0))
  func rpEnergy(r, rd: float64): float64 =
    2.0 * PI * 998.2 * r*r*r * rd*rd + (4.0 * PI / 3.0) * (101325.0 - 2338.0) * r*r*r +
      (4.0 * PI * 2000.0 * pow(1e-3, 4.2) / (3.0 * 0.4)) * pow(r, -1.2)
  let e0 = rpEnergy(1e-3, 0.0)
  var maxRelDE = 0.0
  for _ in 0 ..< 50:
    let res = stepBubbleAdaptiveRk4(cavRp, stCons, pInf, pV, T(5e-6))
    stCons = res.state
    let relDE = abs(rpEnergy(float64(stCons.r), float64(stCons.rDot)) - e0) / e0
    if relDE > maxRelDE: maxRelDE = relDE
  assert maxRelDE < (when T is float32: 5e-6 else: 1e-6), "CAV-1 conservative Hamiltonian"
  h.update(T(tauErr)); h.update(T(maxRelDE))

  # --- CAV-2: Keller-Miksis acoustic damping & dt-invariant collapse impulse ---
  var cavKm = defaultCavitationWater[T]()
  cavKm.enabled = true; cavKm.bubbleModel = bmkKellerMiksis
  let res200 = stepBubbleAdaptiveRk4(cavKm, BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(2000.0)), pInf, pV, T(2e-4))
  var st10 = BubbleState[T](r: r0, rDot: T(0), r0: r0, pGas0: T(2000.0))
  var imp10 = T(0)
  for _ in 0 ..< 20:
    let r = stepBubbleAdaptiveRk4(cavKm, st10, pInf, pV, T(1e-5))
    st10 = r.state; imp10 += r.acImpulse
  let dtInvErr = abs(float64(imp10) - float64(res200.acImpulse)) / float64(res200.acImpulse)
  assert dtInvErr < 1e-3, "CAV-2 dt-invariant telescoping acoustic impulse"
  assert float64(res200.state.r) < float64(r0), "CAV-2 acoustic radiation damping"
  h.update(res200.acImpulse); h.update(imp10)

  # --- CAV-3: Logistic Schnerr-Sauer hydrofoil streamline ---
  var fvS = T(0); var maxAv = T(0); var avTe = T(0)
  let cChord = 0.1; let uInf = 20.0; let dtStr = T(2.5e-5)
  let pInfHyd = float64(pV) + 0.6 * 0.5 * 998.2 * uInf * uInf
  for k in 0 ..< 200:
    let s = float64(k) / 199.0
    let cp = if s < 0.45: -1.2 * sin(PI * s / 0.45) else: 0.3 * sin(PI * (s - 0.45) / 0.55)
    let pLoc = T(max(100.0, pInfHyd + cp * 0.5 * 998.2 * uInf * uInf))
    let (fvNew, avNew) = stepSchnerrSauerLogistic(cavKm, fvS, pLoc, pV, T(5e-4), dtStr)
    fvS = fvNew
    assert fvS >= T(0) and fvS <= T(1), "CAV-3 unconditional fv in [0,1]"
    if avNew > maxAv: maxAv = avNew
    if k == 199: avTe = avNew
  assert float64(maxAv) > 0.90 and float64(avTe) < 1e-3, "CAV-3 growth + trailing-edge re-condensation"
  h.update(maxAv); h.update(avTe)

  # --- CAV-4: Suction-clamped PBF + Bernoulli pressure reconstruction ---
  var cavHyd = cavKm; cavHyd.uRef = T(20.0); cavHyd.pRef = T(101325.0)
  let pHydro = evalLocalFluidPressure(cavKm, T(-1.0), T(1.25e-4), T(0.01), zeroVec3[T](), zeroVec3[T]())
  let pStag = evalLocalFluidPressure(cavHyd, T(-1.0), T(1.25e-4), T(0.01), vec3(T(10), T(0), T(0)), zeroVec3[T]())
  let pSuc = evalLocalFluidPressure(cavHyd, T(0.0), T(1.25e-4), T(0.01), vec3(T(26), T(0), T(0)), zeroVec3[T]())
  assert pHydro == pStag, "CAV-4 zero stagnation double-counting"
  assert pSuc < pV, "CAV-4 hydrofoil suction drops below P_v"
  h.update(pHydro); h.update(pSuc)

  # --- CAV-5: Central energy-budgeted collapse impulse on live PhysicsWorld rigid + Articulation flap ---
  var w = initWorld[T]()
  w.cfg.gravity = zeroVec3[T]()
  let bodyDef = defaultBodyDef[T](
    boxShape(vec3(T(0.05), T(0.01), T(0.05))),
    btDynamic,
    pos = vec3(T(0.10), T(0.0), T(0.0)),
    rot = identityQuat[T](),
    mass = T(2.0),
  )
  let bh = w.createBody(bodyDef)
  let dIdx = int(w.arena.denseIndex(bh))
  let xFluid = vec3(T(0.06), T(0.03), T(0.01))
  var vFluid = zeroVec3[T]()
  let mFluid = T(0.125)
  # Multi-sample resolution-independent weighting (4 samples on rigid hydrofoil)
  let bSamples = [
    vec3(T(0.07), T(0.01), T(0.00)),
    vec3(T(0.09), T(0.01), T(0.01)),
    vec3(T(0.11), T(0.01), T(0.00)),
    vec3(T(0.08), T(0.01), T(-0.01)),
  ]
  var wSum = T(0); var rMinEff = T(1e9)
  for xb in bSamples:
    let rEff = max(length(xb - xFluid), cavKm.rStandoffMin)
    if rEff < rMinEff: rMinEff = rEff
    wSum += T(1) / rEff
  let aEff = T(0.0025)
  var jTot = (res200.acImpulse / rMinEff) * aEff
  # Energy-budget clamp: dKE <= eta_ac * eAvail
  let invMSys = T(1) / mFluid + w.arena.sims[dIdx].invMass
  let jCap = sqrt(max(T(0), T(2) * cavKm.etaAcoustic * res200.eAvail / max(invMSys, T(1e-12))))
  if jTot > jCap: jTot = jCap

  let pBefore = vFluid * mFluid + w.arena.states[dIdx].linVel * T(2.0)
  let lBefore = cross(xFluid, vFluid * mFluid) + cross(w.arena.sims[dIdx].pos, w.arena.states[dIdx].linVel * T(2.0))
  for xb in bSamples:
    let dVec = xb - xFluid
    let dLen = length(dVec)
    let rEff = max(dLen, cavKm.rStandoffMin)
    let frac = (T(1) / rEff) / wSum
    let jVec = dVec * (jTot * frac / dLen)
    vFluid = vFluid - jVec * (T(1) / mFluid)
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + jVec * w.arena.sims[dIdx].invMass
    w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel +
      w.arena.sims[dIdx].invInertiaWorld * cross(xb - w.arena.sims[dIdx].pos, jVec)
  let pAfter = vFluid * mFluid + w.arena.states[dIdx].linVel * T(2.0)
  let lAfter = cross(xFluid, vFluid * mFluid) + cross(w.arena.sims[dIdx].pos, w.arena.states[dIdx].linVel * T(2.0)) +
    inverse(w.arena.sims[dIdx].invInertiaWorld) * w.arena.states[dIdx].angVel
  let dpRig = length(pAfter - pBefore)
  let dlRig = length(lAfter - lBefore)
  let keAfter = T(0.5) * mFluid * lengthSq(vFluid) + T(0.5) * T(2.0) * lengthSq(w.arena.states[dIdx].linVel) +
    T(0.5) * dot(w.arena.states[dIdx].angVel, inverse(w.arena.sims[dIdx].invInertiaWorld) * w.arena.states[dIdx].angVel)
  assert float64(dpRig) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 rigid |dP|"
  assert float64(dlRig) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 rigid |dL|"
  assert keAfter <= cavKm.etaAcoustic * res200.eAvail + T(1e-12), "CAV-5 energy budget"

  # Articulated hydrofoil + revolute trailing-edge flap (floating base)
  var art = initArticulation[T](floatingBase = true, basePos = vec3(T(0.10), T(0.0), T(0.0)))
  let l0 = defaultArtLinkDef[T](
    parent = -1'i32, jointKind = ajFixed, mass = T(1.5),
    inertiaCom = mat3FromColumns(vec3(T(0.01), T(0), T(0)), vec3(T(0), T(0.02), T(0)), vec3(T(0), T(0), T(0.01))),
  )
  discard art.addLink(l0)
  let l1 = defaultArtLinkDef[T](
    parent = 0'i32, jointKind = ajRevolute, mass = T(0.5),
    inertiaCom = mat3FromColumns(vec3(T(0.002), T(0), T(0)), vec3(T(0), T(0.003), T(0)), vec3(T(0), T(0), T(0.002))),
    xTree = SpatialTransform[T](E: identity3[T](), r: vec3(T(0.05), T(0), T(0))),
    axis = vec3(T(0), T(0), T(1)),
    com = vec3(T(0.02), T(0), T(0)),
  )
  discard art.addLink(l1)
  art.forwardKinematics()
  var bAcc: SpatialVec[T]; var ddq = newSeq[T](art.nV); art.computeAba(zeroVec3[T](), bAcc, ddq)
  let em0 = art.computeEnergyAndMomentum(zeroVec3[T]())
  var vF2 = zeroVec3[T]()
  let xF2 = vec3(T(0.17), T(0.03), T(0.0))
  let xbFlap = vec3(T(0.17), T(0.005), T(0.0))
  let d2 = xbFlap - xF2
  let j2 = d2 * (jTot / length(d2))
  vF2 = vF2 - j2 * (T(1) / mFluid)
  let xW1 = art.xWorld[1]
  let fLink1 = applyForce(xW1, spatialVec(cross(xbFlap, j2), j2))
  art.applyImpulseFullTree(1, fLink1)
  let em1 = art.computeEnergyAndMomentum(zeroVec3[T]())
  let dpArt = length((em1.linearMomentum + vF2 * mFluid) - em0.linearMomentum)
  let dlArt = length((em1.angularMomentum + cross(xF2, vF2 * mFluid)) - em0.angularMomentum)
  assert float64(dpArt) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 art |dP|"
  assert float64(dlArt) < (when T is float32: 1e-6 else: 1e-14), "CAV-5 art |dL|"
  h.update(dpRig); h.update(dlRig); h.update(dpArt); h.update(dlArt)

  if numThreads == 0:
    echo fmt"[{label}] PASS: NCG-1 rt={float64(maxRtErr):.3e} | NCG-2 maxIters={maxChIters} | NCG-3 wEq={float64(wEq1)*1e6:.2f}ppm | NCG-4 massErr={float64(relMassErr):.3e} alloc={allocDelta} | CAV-1 tauErr={tauErr:.3e} dE={maxRelDE:.3e} | CAV-2 dtInv={dtInvErr:.3e} | CAV-3 maxAv={float64(maxAv):.4f} teAv={float64(avTe):.4f} | CAV-5 rig(|dP|={float64(dpRig):.3e},|dL|={float64(dlRig):.3e}) art(|dP|={float64(dpArt):.3e},|dL|={float64(dlArt):.3e})"
  h.finish()

when isMainModule:
  for prec in ["f64", "f32"]:
    let hs = if prec == "f64": runSlice31Preflight[float64]("f64", 0) else: runSlice31Preflight[float32]("f32", 0)
    let h1 = if prec == "f64": runSlice31Preflight[float64]("f64", 1) else: runSlice31Preflight[float32]("f32", 1)
    let h4 = if prec == "f64": runSlice31Preflight[float64]("f64", 4) else: runSlice31Preflight[float32]("f32", 4)
    let h8 = if prec == "f64": runSlice31Preflight[float64]("f64", 8) else: runSlice31Preflight[float32]("f32", 8)
    assert hs == h1 and hs == h4 and hs == h8, fmt"DET-1 mismatch {prec}: S={hs:#x} T1={h1:#x} T4={h4:#x} T8={h8:#x}"
    echo fmt"[{prec}] DET-1 S==T1==T4==T8 == 0x{hs:016x}"
