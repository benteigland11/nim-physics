## Cycle 114 (Slot 2) — Build Slice 29 Combined Live Prototype
## Compiles directly against live src/nim_physics modules to freeze the Slice 29 API
## and verify Part A (Conjugate Boiling, 3-Phase Enthalpy, Nukiyama + Positive Majorant SPD PCG)
## combined with Part B (Void-Fraction Buoyancy, Semi-Implicit Harmathy/Schiller-Naumann Drag,
## Symmetric Ranz-Marshall Subcooled Condensation, and Vapor-Optical Voxel/Flux-Limited P1 Coupling).

import std/[math, strformat, strutils]
import nim_physics/math/vec3
import nim_physics/determinism
import nim_physics/parallel/pool
import nim_physics/fluid/[rheology, view_factors]

# ============================================================================
# 1. Proposed Slice 29 Frozen Types & Kernels (to land in rheology.nim)
# ============================================================================

type
  BoilingRegime* = enum
    brSubcooled, brNucleate, brTransition, brFilm

  EnthalpyState3Phase*[T: SomeFloat] = object
    temp*: T
    liquidFrac*: T
    vaporFrac*: T
    dH_dT*: T

  ThermalPhase3Def*[T: SomeFloat] = object
    base*: ThermalPhaseDef[T]
    latentHeatVap*: T      ## L_vap (J/kg); <= 0 disables boiling (bit-identical Slice 28)
    tBoilLo*: T            ## Lower vaporization band T (K)
    tBoilHi*: T            ## Upper vaporization band T (K); >= tBoilLo
    specificHeatVapor*: T  ## c_{p,v} (J/(kg*K))
    conductivityVapor*: T  ## k_v (W/(m*K))

  NukiyamaBoilingDef*[T: SomeFloat] = object
    enabled*: bool
    tSat*: T               ## Saturation temperature T_sat (K)
    rhoL*, rhoV*: T        ## Liquid and vapor densities (kg/m^3)
    muL*, muV*: T          ## Liquid and vapor dynamic viscosities (Pa*s)
    cpL*, cpV*: T          ## Specific heats (J/(kg*K))
    kL*, kV*: T            ## Thermal conductivities (W/(m*K))
    latentHeatVap*: T      ## L_vap (J/kg)
    sigma*: T              ## Surface tension (N/m)
    gravityMag*: T         ## |g| (m/s^2)
    cSf*: T                ## Rohsenow surface-fluid constant (0.013 polished copper-water)
    prExpN*: T             ## Rohsenow Prandtl exponent (1.0 water, 1.7 others)
    cZuber*: T             ## Zuber CHF constant (default pi/24 ~ 0.1309)
    emissivityFilm*: T     ## Film-boiling radiative emissivity (0 disables)
    # Precomputed float64 landmarks (populated by precomputeBoilingCurve)
    kNuc64*, qChf64*, dTChf64*, qMin64*, dTLeid64*, transExp64*, filmBase64*: float64

  VaporBuoyancyKind* = enum
    vbkNone,
    vbkMixtureBoussinesq,  ## a_b = -alpha_v * (1 - rho_v/rho_l) * g  (<= |g|)
    vbkVirtualMass         ## a_b = -alpha_v * (rho_l - rho_v)/(rho_v + C_vm*rho_l) * g (C_vm=0.5 -> <= 2|g|)

  VaporPlumeDef*[T: SomeFloat] = object
    buoyancyKind*: VaporBuoyancyKind
    rhoL*, rhoV*: T        ## Saturated liquid & vapor densities (kg/m^3)
    muL*: T                ## Liquid viscosity (Pa*s)
    sigma*: T              ## Surface tension (N/m)
    slipRatio*: T          ## Zuber-Findlay / Zivi slip ratio S >= 1 (1.0 = homogeneous)
    virtualMassCvm*: T     ## Added-mass coefficient C_vm (0.5 sphere)
    bubbleDiameter*: T     ## Representative bubble diameter d_b (m)
    enableDrag*: bool      ## Unconditionally stable semi-implicit Harmathy/Schiller-Naumann drag
    enableCondensation*: bool ## Symmetric Ranz-Marshall subcooled bulk condensation in SPD PCG
    kL*, cpL*: T           ## Liquid conductivity & specific heat for Ranz-Marshall Nu
    tSat*: T               ## Saturation temperature (K)

  VaporOpticalDef*[T: SomeFloat] = object
    enabled*: bool
    kappaLiquid*: T        ## Liquid absorption kappa_l (1/m)
    kappaVapor*: T         ## Vapor absorption kappa_v (1/m)
    betaLiquid*: T         ## Liquid Rosseland extinction beta_l (1/m)
    betaVapor*: T          ## Vapor Rosseland extinction beta_v (1/m)
    kappaDirtyEps*: T      ## Voxel refresh threshold max_c |dkappa| > eps
    enableFluxLimiter*: bool ## Levermore-Pomraning blackbody cap on P1 fluid-fluid exchange

func hasBoilingPhase*[T: SomeFloat](tp: ThermalPhase3Def[T]): bool {.inline.} =
  tp.base.enabled and tp.latentHeatVap > T(0)

func enthalpyFromTemp3Phase*[T: SomeFloat](tp: ThermalPhase3Def[T]; temp: T; vaporFrac: T = T(0)): T {.inline.} =
  let b = tp.base
  let cpL = max(b.specificHeat, T(1e-12))
  let hMelt = if b.latentHeat > T(0) and b.tLiquidus > b.tSolidus:
    b.latentHeat * clamp((temp - b.tSolidus) / (b.tLiquidus - b.tSolidus), T(0), T(1))
  else: T(0)
  if not hasBoilingPhase(tp):
    return cpL * temp + hMelt
  let tLo = tp.tBoilLo
  let tHi = max(tLo, tp.tBoilHi)
  let cpV = if tp.specificHeatVapor > T(0): tp.specificHeatVapor else: cpL
  if temp < tLo:
    cpL * temp + hMelt
  elif temp <= tHi:
    let fv = if tHi > tLo: clamp((temp - tLo) / (tHi - tLo), T(0), T(1)) else: clamp(vaporFrac, T(0), T(1))
    cpL * temp + hMelt + tp.latentHeatVap * fv
  else:
    cpL * tHi + hMelt + tp.latentHeatVap + cpV * (temp - tHi)

func evalEnthalpyState3Phase*[T: SomeFloat](tp: ThermalPhase3Def[T]; H: T): EnthalpyState3Phase[T] {.inline.} =
  let b = tp.base
  let cpL = max(b.specificHeat, T(1e-12))
  if not hasBoilingPhase(tp):
    let st = evalEnthalpyState(b, H)
    return EnthalpyState3Phase[T](temp: st.temp, liquidFrac: st.liquidFrac, vaporFrac: T(0), dH_dT: st.dH_dT)
  let hMeltFull = if b.latentHeat > T(0) and b.tLiquidus > b.tSolidus: b.latentHeat else: T(0)
  let tLo = tp.tBoilLo
  let tHi = max(tLo, tp.tBoilHi)
  let cpV = if tp.specificHeatVapor > T(0): tp.specificHeatVapor else: cpL
  let hBoilLo = cpL * tLo + hMeltFull
  let hBoilHi = cpL * tHi + hMeltFull + tp.latentHeatVap
  if H < hBoilLo:
    let st = evalEnthalpyState(b, H)
    EnthalpyState3Phase[T](temp: st.temp, liquidFrac: st.liquidFrac, vaporFrac: T(0), dH_dT: st.dH_dT)
  elif H <= hBoilHi:
    let dH = max(hBoilHi - hBoilLo, T(1e-30))
    let fv = clamp((H - hBoilLo) / dH, T(0), T(1))
    let dT = tHi - tLo
    let temp = tLo + fv * dT
    let cEff = if dT > T(1e-9): cpL + tp.latentHeatVap / dT else: cpL + tp.latentHeatVap / T(1e-3)
    EnthalpyState3Phase[T](temp: temp, liquidFrac: T(1) - fv, vaporFrac: fv, dH_dT: cEff)
  else:
    let temp = tHi + (H - hBoilHi) / cpV
    EnthalpyState3Phase[T](temp: temp, liquidFrac: T(0), vaporFrac: T(1), dH_dT: cpV)

proc precomputeBoilingCurve*[T: SomeFloat](b: var NukiyamaBoilingDef[T]) =
  let rhoL = float64(b.rhoL); let rhoV = float64(b.rhoV)
  let muL = float64(b.muL); let muV = float64(b.muV)
  let cpL = float64(b.cpL); let cpV = float64(b.cpV)
  let kL = float64(b.kL); let kV = float64(b.kV)
  let lv = float64(b.latentHeatVap); let sig = float64(b.sigma)
  let g = float64(b.gravityMag); let cSf = float64(b.cSf)
  let n = float64(b.prExpN); let cZub = if b.cZuber > T(0): float64(b.cZuber) else: PI / 24.0
  let dRho = max(rhoL - rhoV, 1e-12)
  let prL = cpL * muL / max(kL, 1e-12)
  let cap = sqrt(g * dRho / max(sig, 1e-12))
  let rohsTerm = cpL / (cSf * lv * pow(prL, n))
  b.kNuc64 = muL * lv * cap * (rohsTerm * rohsTerm * rohsTerm)
  b.qChf64 = cZub * lv * rhoV * pow(sig * g * dRho / (rhoV * rhoV), 0.25)
  b.dTChf64 = cbrt(b.qChf64 / max(b.kNuc64, 1e-30))
  b.qMin64 = 0.09 * lv * rhoV * pow(sig * g * dRho / ((rhoL + rhoV) * (rhoL + rhoV)), 0.25)
  b.dTLeid64 = 0.127 * (rhoV * lv / max(kV, 1e-12)) *
               pow(g * dRho / (rhoL + rhoV), 2.0 / 3.0) *
               sqrt(sig / max(g * dRho, 1e-12)) *
               pow(muV / max(g * dRho, 1e-12), 1.0 / 3.0)
  if b.dTLeid64 <= b.dTChf64 * 1.1:
    b.dTLeid64 = b.dTChf64 * 2.5
  b.transExp64 = ln(b.qMin64 / max(b.qChf64, 1e-30)) / ln(b.dTLeid64 / max(b.dTChf64, 1e-30))
  let filmRef = pow(b.dTLeid64, 0.75) * pow(lv + 0.5 * cpV * b.dTLeid64, 0.25)
  b.filmBase64 = b.qMin64 / max(filmRef, 1e-30)

func evalNukiyamaFluxAndMajorant*[T: SomeFloat](
  b: NukiyamaBoilingDef[T]; tWall: T
): tuple[qFlux, hMajorant: T, regime: BoilingRegime] {.inline.} =
  if not b.enabled:
    return (T(0), T(0), brSubcooled)
  let dT = float64(tWall) - float64(b.tSat)
  if dT <= 0.0:
    return (T(0), T(0), brSubcooled)
  if dT <= b.dTChf64:
    let q = b.kNuc64 * dT * dT * dT
    let hSec = b.kNuc64 * dT * dT
    let dq = 3.0 * hSec
    return (T(q), T(max(hSec, abs(dq))), brNucleate)
  elif dT < b.dTLeid64:
    let q = b.qChf64 * pow(dT / b.dTChf64, b.transExp64)
    let hSec = q / dT
    let dq = b.transExp64 * hSec # negative slope!
    return (T(q), T(max(hSec, abs(dq))), brTransition)
  else:
    let lv = float64(b.latentHeatVap)
    let cpV = float64(b.cpV)
    let hLat = lv + 0.5 * cpV * dT
    let qConv = b.filmBase64 * pow(dT, 0.75) * pow(hLat, 0.25)
    let dqConv = qConv * (0.75 / dT + 0.125 * cpV / hLat)
    var qRad = 0.0
    var dqRad = 0.0
    if b.emissivityFilm > T(0):
      let ramp = min(1.0, (dT - b.dTLeid64) / max(0.2 * b.dTLeid64, 1.0))
      let eps = float64(b.emissivityFilm) * ramp
      qRad = eps * StefanBoltzmannSigma * float64(diffT4Factored(tWall, b.tSat))
      let tw = float64(tWall)
      dqRad = 4.0 * eps * StefanBoltzmannSigma * tw * tw * tw
    let q = qConv + qRad
    let hSec = q / dT
    let dq = dqConv + dqRad
    return (T(q), T(max(hSec, abs(dq))), brFilm)

func evalVoidFraction*[T: SomeFloat](fv, rhoL, rhoV, slipRatio: T): T {.inline.} =
  let f = clamp(fv, T(0), T(1))
  if f <= T(0): return T(0)
  if f >= T(1): return T(1)
  let s = max(slipRatio, T(1e-6))
  let num = float64(f) / max(float64(rhoV), 1e-12)
  let den = num + float64(s) * (1.0 - float64(f)) / max(float64(rhoL), 1e-12)
  T(clamp(num / max(den, 1e-30), 0.0, 1.0))

func evalVaporBuoyancyAccel*[T: SomeFloat](
  vp: VaporPlumeDef[T]; fv: T; gravity: Vec3[T]
): Vec3[T] {.inline.} =
  if vp.buoyancyKind == vbkNone or fv <= T(0):
    return vec3(T(0), T(0), T(0))
  let alphaV = evalVoidFraction(fv, vp.rhoL, vp.rhoV, vp.slipRatio)
  let dRho = max(vp.rhoL - vp.rhoV, T(0))
  let coeff = case vp.buoyancyKind
    of vbkNone: T(0)
    of vbkMixtureBoussinesq: alphaV * dRho / max(vp.rhoL, T(1e-12))
    of vbkVirtualMass:
      let cvm = max(vp.virtualMassCvm, T(0.1))
      alphaV * dRho / max(vp.rhoV + cvm * vp.rhoL, T(1e-12))
  gravity * (-coeff)

func evalHarmathyTerminalVel*[T: SomeFloat](vp: VaporPlumeDef[T]; gMag: T): T {.inline.} =
  let dRho = max(float64(vp.rhoL) - float64(vp.rhoV), 0.0)
  if dRho <= 0.0 or gMag <= T(0): return T(0)
  T(1.53 * pow(float64(gMag) * float64(vp.sigma) * dRho / (float64(vp.rhoL) * float64(vp.rhoL)), 0.25))

func evalSemiImplicitDragFactor*[T: SomeFloat](
  vp: VaporPlumeDef[T]; fv: T; uRelMag, gMag, dt: T
): T {.inline.} =
  ## Returns dimensionless damping factor in [0, 1]: v_new = v_liq + factor * (v_old - v_liq).
  if not vp.enableDrag or fv <= T(0) or dt <= T(0):
    return T(1)
  let db = max(float64(vp.bubbleDiameter), 1e-6)
  let rhoL = max(float64(vp.rhoL), 1e-12)
  let muL = max(float64(vp.muL), 1e-12)
  let uRel = max(float64(uRelMag), 1e-6)
  let re = rhoL * uRel * db / muL
  let cdSN = (24.0 / max(re, 1e-6)) * (1.0 + 0.15 * pow(re, 0.687))
  let vHarm = max(float64(evalHarmathyTerminalVel(vp, gMag)), 1e-6)
  let cdHarm = (4.0 / 3.0) * float64(gMag) * db * max(rhoL - float64(vp.rhoV), 0.0) / (rhoL * vHarm * vHarm)
  let cd = max(cdSN, cdHarm)
  let mEff = float64(vp.rhoV) + max(float64(vp.virtualMassCvm), 0.1) * rhoL
  let tauInv = (0.75 * cd * rhoL * uRel) / (db * mEff)
  T(1.0 / (1.0 + float64(dt) * tauInv))

func evalRanzMarshallCondConductance*[T: SomeFloat](
  vp: VaporPlumeDef[T]; fvI, fvJ, volI, volJ, uRelMag: T
): T {.inline.} =
  ## Symmetric positive Ranz-Marshall subcooled bulk condensation conductance G_cond >= 0 (W/K).
  if not vp.enableCondensation: return T(0)
  let fvMax = max(fvI, fvJ)
  if fvMax <= T(0): return T(0)
  let alphaV = evalVoidFraction(fvMax, vp.rhoL, vp.rhoV, vp.slipRatio)
  if alphaV <= T(0): return T(0)
  let db = max(float64(vp.bubbleDiameter), 1e-6)
  let rhoL = max(float64(vp.rhoL), 1e-12)
  let muL = max(float64(vp.muL), 1e-12)
  let kL = max(float64(vp.kL), 1e-12)
  let cpL = max(float64(vp.cpL), 1e-12)
  let re = rhoL * float64(uRelMag) * db / muL
  let pr = cpL * muL / kL
  let nu = 2.0 + 0.6 * sqrt(max(re, 0.0)) * cbrt(max(pr, 0.0))
  let hCond = nu * kL / db
  let vPair = min(float64(volI), float64(volJ))
  let aInt = (6.0 * float64(alphaV) / db) * vPair * 0.25 # 1/4 share per neighbor pair
  T(hCond * aInt)

func evalVaporOpticalKappa*[T: SomeFloat](vo: VaporOpticalDef[T]; alphaV: T): T {.inline.} =
  let a = clamp(alphaV, T(0), T(1))
  (T(1) - a) * vo.kappaLiquid + a * vo.kappaVapor

func evalFluxLimitedP1Weight*[T: SomeFloat](
  wDiff, volI, volJ: T; enableFluxLimiter: bool
): T {.inline.} =
  if not enableFluxLimiter: return wDiff
  let aEff = pow(float64(min(volI, volJ)), 2.0 / 3.0)
  T(min(float64(wDiff), aEff))

# ============================================================================
# 2. Combined Live Coupled Simulation (Solid + 3-Phase Boiling + Plume + Voxel Optical)
# ============================================================================

type
  CombinedResult[T: SomeFloat] = object
    qChf, dTChf, qMin, dTLeid: float64
    maxRelFirstLaw: float64
    maxBuoyAccelRatio: float64
    maxP1BbRatio: float64
    voxelRefreshes, voxelCacheHits: int
    maxPicardIters: int
    totalCondDrop: float64
    regimesVisited: int
    finalHash: uint64
    allocStr: string

type
  ZeroAllocScratch[T: SomeFloat] = object
    h0, hCur, tStar, cEff, diag, rhs, dtVec, r, z, p, ap: seq[T]
    alphaSum: seq[T]
    countBuf: seq[int32]
    prevKappa: seq[T]
    # Parallel chunk scratch
    chunkSums: seq[float64]

proc initScratch[T: SomeFloat](n, nVox: int): ZeroAllocScratch[T] =
  result.h0 = newSeq[T](n)
  result.hCur = newSeq[T](n)
  result.tStar = newSeq[T](n)
  result.cEff = newSeq[T](n)
  result.diag = newSeq[T](n)
  result.rhs = newSeq[T](n)
  result.dtVec = newSeq[T](n)
  result.r = newSeq[T](n)
  result.z = newSeq[T](n)
  result.p = newSeq[T](n)
  result.ap = newSeq[T](n)
  result.alphaSum = newSeq[T](nVox)
  result.countBuf = newSeq[int32](nVox)
  result.prevKappa = newSeq[T](nVox)
  result.chunkSums = newSeq[float64]((n + 15) div 16 + 1)

type
  DotCtx[T: SomeFloat] = object
    a, b: ptr UncheckedArray[T]
    outSums: ptr UncheckedArray[float64]
    n: int

proc dotChunkWorker[T: SomeFloat](startC, endC: int; raw: pointer) {.nimcall, gcsafe.} =
  let ctx = cast[ptr DotCtx[T]](raw)
  for c in startC ..< endC:
    let lo = c * 16
    let hi = min(lo + 16, ctx.n)
    var s = 0.0
    for i in lo ..< hi:
      s += float64(ctx.a[i]) * float64(ctx.b[i])
    ctx.outSums[c] = s

proc detDot[T: SomeFloat](
  a, b: seq[T]; n: int; chunkSums: var seq[float64]; pool: ptr ForkJoinPool
): float64 =
  let nc = (n + 15) div 16
  var ctx = DotCtx[T](
    a: cast[ptr UncheckedArray[T]](unsafeAddr a[0]),
    b: cast[ptr UncheckedArray[T]](unsafeAddr b[0]),
    outSums: cast[ptr UncheckedArray[float64]](addr chunkSums[0]),
    n: n,
  )
  if pool != nil:
    pool[].parallelFor(nc, 1, dotChunkWorker[T], addr ctx)
  else:
    dotChunkWorker[T](0, nc, addr ctx)
  result = 0.0
  for c in 0 ..< nc:
    result += chunkSums[c]

proc runCombinedSlice29[T: SomeFloat](nThreads: int): CombinedResult[T] =
  # Setup 1D-vertical 3D column of 24 PBF water particles above a heated copper block (node 0..23 = fluid, node 24 = copper wall)
  const nF = 24
  const nTot = nF + 1
  const wallIdx = nF
  let dx = T(0.02)
  let vol = dx * dx * dx
  let rhoL = T(958.4)
  let rhoV = T(0.5977)
  let mF = rhoL * vol
  let cWall = T(1.5) # Thin copper foil heater (J/K) to quench through Film -> Transition -> CHF -> Nucleate
  let aWall = dx * dx * T(16.0) # Contact patch area (m^2)

  var tp = ThermalPhase3Def[T](
    base: ThermalPhaseDef[T](
      enabled: true, conductivity: T(0.679), specificHeat: T(4216.0),
      latentHeat: T(0), tSolidus: T(273.15), tLiquidus: T(273.15), tRef: T(373.15),
    ),
    latentHeatVap: T(2.257e6),
    tBoilLo: T(373.15),
    tBoilHi: T(373.65),
    specificHeatVapor: T(2080.0),
    conductivityVapor: T(0.025),
  )

  var boil = NukiyamaBoilingDef[T](
    enabled: true, tSat: T(373.15),
    rhoL: rhoL, rhoV: rhoV,
    muL: T(2.82e-4), muV: T(1.23e-5),
    cpL: T(4216.0), cpV: T(2080.0),
    kL: T(0.679), kV: T(0.025),
    latentHeatVap: T(2.257e6), sigma: T(0.0589),
    gravityMag: T(9.81), cSf: T(0.013), prExpN: T(1.0),
    cZuber: T(PI / 24.0), emissivityFilm: T(0.25),
  )
  precomputeBoilingCurve(boil)
  result.qChf = boil.qChf64
  result.dTChf = boil.dTChf64
  result.qMin = boil.qMin64
  result.dTLeid = boil.dTLeid64

  let vp = VaporPlumeDef[T](
    buoyancyKind: vbkVirtualMass,
    rhoL: rhoL, rhoV: rhoV, muL: T(2.82e-4), sigma: T(0.0589),
    slipRatio: T(1.0), virtualMassCvm: T(0.5),
    bubbleDiameter: T(0.002), enableDrag: true,
    enableCondensation: true, kL: T(0.679), cpL: T(4216.0), tSat: T(373.15),
  )

  let vo = VaporOpticalDef[T](
    enabled: true, kappaLiquid: T(120.0), kappaVapor: T(0.5),
    betaLiquid: T(200.0), betaVapor: T(0.5),
    kappaDirtyEps: T(2.0), enableFluxLimiter: true,
  )

  # Live VoxelMediaGrid from view_factors.nim
  var vGrid = initVoxelMediaGrid[T](2, 6, 2, 2, vec3(T(-0.04), T(0.0), T(-0.04)), vec3(T(0.04), T(0.50), T(0.04)))
  let nVox = vGrid.nx * vGrid.ny * vGrid.nz

  var pos = newSeq[Vec3[T]](nF)
  var vel = newSeq[Vec3[T]](nF)
  var enthalpy = newSeq[T](nF)
  var temp = newSeq[T](nF)
  var vaporFrac = newSeq[T](nF)
  for i in 0 ..< nF:
    pos[i] = vec3(T(0), dx * (T(i) + T(0.5)), T(0))
    vel[i] = vec3(T(0), T(0), T(0))
    # Bottom half near saturation, top half subcooled (355 K) to trigger condensation!
    let tInit = if i < 12: T(373.15) else: T(355.0)
    let fvInit = if i >= 8 and i < 12: T(0.002) else: T(0) # pre-seeded rising vapor packet
    temp[i] = tInit
    vaporFrac[i] = fvInit
    enthalpy[i] = enthalpyFromTemp3Phase(tp, tInit, fvInit)

  # Start wall at 500 K (film boiling!) so it cools through Film -> Transition (negative slope!) -> CHF -> Nucleate!
  var tWall = T(464.0)
  var sc = initScratch[T](nTot, nVox)

  var poolObj: ForkJoinPool
  var poolPtr: ptr ForkJoinPool = nil
  if nThreads > 0:
    poolObj = initForkJoinPool(nThreads)
    poolPtr = addr poolObj
  defer:
    if poolPtr != nil:
      shutdown(poolObj)

  let dt = T(0.01)
  let gVec = vec3(T(0), T(-9.81), T(0))
  let gCondBase = T(0.679) * (dx * dx) / dx # fluid-fluid conduction W/K
  let sigmaSB = T(StefanBoltzmannSigma)
  var regimeMask = 0

  # Warmup 2 steps before measuring allocations
  const nWarmup = 2
  const nSteps = 40
  when defined(nimAllocStats):
    var allocBefore = getAllocStats()

  for step in 0 ..< (nWarmup + nSteps):
    if step == nWarmup:
      when defined(nimAllocStats):
        allocBefore = getAllocStats()

    # Initial total energy before step (exact First-Law reference)
    var eBefore = float64(cWall) * float64(tWall)
    for i in 0 ..< nF:
      eBefore += float64(mF) * float64(enthalpy[i])

    # 1) Void-fraction vapor buoyancy + semi-implicit Harmathy/Schiller-Naumann drag
    for i in 0 ..< nF:
      let ab = evalVaporBuoyancyAccel(vp, vaporFrac[i], gVec)
      let ratio = float64(length(ab)) / 9.81
      if ratio > result.maxBuoyAccelRatio: result.maxBuoyAccelRatio = ratio
      let vStar = vel[i] + ab * dt
      let damp = evalSemiImplicitDragFactor(vp, vaporFrac[i], length(vStar), T(9.81), dt)
      vel[i] = vStar * damp
      pos[i] = pos[i] + vel[i] * dt
      pos[i].y = clamp(pos[i].y, T(0.005), T(0.49))

    # 2) Monolithic SPD Thermal PCG (Fluid + Heated Wall + Boiling + Subcooled Condensation + Flux-Limited P1)
    for i in 0 ..< nF:
      sc.h0[i] = enthalpy[i]
      sc.hCur[i] = enthalpy[i]
      let st = evalEnthalpyState3Phase(tp, enthalpy[i])
      sc.tStar[i] = st.temp
      sc.cEff[i] = st.dH_dT
    sc.tStar[wallIdx] = tWall
    sc.cEff[wallIdx] = cWall

    let fvBeforeCond = float64(vaporFrac[11])
    var picUsed = 0
    for pic in 0 ..< 24:
      inc picUsed
      for k in 0 ..< nTot:
        sc.rhs[k] = T(0)
        sc.diag[k] = T(0)
      for i in 0 ..< nF:
        sc.rhs[i] = -mF * (sc.hCur[i] - sc.h0[i])
        sc.diag[i] = mF * sc.cEff[i]
      sc.rhs[wallIdx] = -cWall * (sc.tStar[wallIdx] - tWall)
      sc.diag[wallIdx] = cWall

      # Wall-to-bottom-fluid (i=0) conjugate boiling via Positive Majorant
      let (qBoil, hMaj, reg) = evalNukiyamaFluxAndMajorant(boil, sc.tStar[wallIdx])
      regimeMask = regimeMask or (1 shl ord(reg))
      let dtQ = dt * aWall * qBoil
      let dtGmaj = dt * aWall * hMaj
      sc.rhs[wallIdx] -= dtQ
      sc.rhs[0] += dtQ
      sc.diag[wallIdx] += dtGmaj
      sc.diag[0] += dtGmaj

      # Fluid-fluid pairs (i, i+1): conduction + Ranz-Marshall condensation + Flux-limited P1
      for i in 0 ..< (nF - 1):
        let j = i + 1
        let ti = sc.tStar[i]; let tj = sc.tStar[j]
        let uRel = length(vel[i] - vel[j])
        let fvI = evalEnthalpyState3Phase(tp, sc.hCur[i]).vaporFrac
        let fvJ = evalEnthalpyState3Phase(tp, sc.hCur[j]).vaporFrac
        let gCond = evalRanzMarshallCondConductance(vp, fvI, fvJ, vol, vol, uRel)
        let dtGlin = dt * (gCondBase + gCond)
        let qLin = dtGlin * (ti - tj)
        sc.rhs[i] -= qLin; sc.rhs[j] += qLin
        sc.diag[i] += dtGlin; sc.diag[j] += dtGlin

        # Flux-limited P1 fluid-fluid radiation
        let aI = evalVoidFraction(fvI, vp.rhoL, vp.rhoV, vp.slipRatio)
        let aJ = evalVoidFraction(fvJ, vp.rhoL, vp.rhoV, vp.slipRatio)
        let betaI = (T(1) - aI) * vo.betaLiquid + aI * vo.betaVapor
        let betaJ = (T(1) - aJ) * vo.betaLiquid + aJ * vo.betaVapor
        let wDiff = (T(8.0 / 3.0) / max(betaI + betaJ, T(1e-12))) * (dx * dx) / dx
        let wEff = evalFluxLimitedP1Weight(wDiff, vol, vol, vo.enableFluxLimiter)
        let aFace = pow(float64(vol), 2.0 / 3.0)
        let bbRatio = float64(wEff) / aFace
        if bbRatio > result.maxP1BbRatio: result.maxP1BbRatio = bbRatio
        let qRad = dt * sigmaSB * wEff * diffT4Factored(ti, tj)
        let tMax = max(ti, tj)
        let dtGrad = dt * T(4) * sigmaSB * wEff * tMax * tMax * tMax
        sc.rhs[i] -= qRad; sc.rhs[j] += qRad
        sc.diag[i] += dtGrad; sc.diag[j] += dtGrad

      # Jacobi-preconditioned PCG solve for dT
      for k in 0 ..< nTot:
        sc.dtVec[k] = T(0)
        sc.r[k] = sc.rhs[k]
        sc.z[k] = sc.r[k] / max(sc.diag[k], T(1e-30))
        sc.p[k] = sc.z[k]
      var rz = detDot(sc.r, sc.z, nTot, sc.chunkSums, poolPtr)
      let r0 = sqrt(detDot(sc.r, sc.r, nTot, sc.chunkSums, poolPtr))
      let rTol = when T is float32: 1e-6 else: 1e-12
      if r0 > 1e-30:
        for it in 0 ..< 60:
          for k in 0 ..< nTot: sc.ap[k] = T(0)
          for i in 0 ..< nF: sc.ap[i] = mF * sc.cEff[i] * sc.p[i]
          sc.ap[wallIdx] = cWall * sc.p[wallIdx]
          # Wall boiling majorant coupling
          let diffW = sc.p[wallIdx] - sc.p[0]
          sc.ap[wallIdx] += dtGmaj * diffW
          sc.ap[0] -= dtGmaj * diffW
          # Fluid-fluid pairs
          for i in 0 ..< (nF - 1):
            let j = i + 1
            let uRel = length(vel[i] - vel[j])
            let fvI = evalEnthalpyState3Phase(tp, sc.hCur[i]).vaporFrac
            let fvJ = evalEnthalpyState3Phase(tp, sc.hCur[j]).vaporFrac
            let gCond = evalRanzMarshallCondConductance(vp, fvI, fvJ, vol, vol, uRel)
            let aI = evalVoidFraction(fvI, vp.rhoL, vp.rhoV, vp.slipRatio)
            let aJ = evalVoidFraction(fvJ, vp.rhoL, vp.rhoV, vp.slipRatio)
            let betaI = (T(1) - aI) * vo.betaLiquid + aI * vo.betaVapor
            let betaJ = (T(1) - aJ) * vo.betaLiquid + aJ * vo.betaVapor
            let wDiff = (T(8.0 / 3.0) / max(betaI + betaJ, T(1e-12))) * (dx * dx) / dx
            let wEff = evalFluxLimitedP1Weight(wDiff, vol, vol, vo.enableFluxLimiter)
            let tMax = max(sc.tStar[i], sc.tStar[j])
            let dtGtot = dt * (gCondBase + gCond) + dt * T(4) * sigmaSB * wEff * tMax * tMax * tMax
            let dp = sc.p[i] - sc.p[j]
            sc.ap[i] += dtGtot * dp
            sc.ap[j] -= dtGtot * dp
          let pAp = detDot(sc.p, sc.ap, nTot, sc.chunkSums, poolPtr)
          if pAp <= 1e-30: break
          let alpha = T(rz / pAp)
          for k in 0 ..< nTot:
            sc.dtVec[k] += alpha * sc.p[k]
            sc.r[k] -= alpha * sc.ap[k]
          let rNorm = sqrt(detDot(sc.r, sc.r, nTot, sc.chunkSums, poolPtr))
          if rNorm <= rTol * max(r0, 1.0): break
          for k in 0 ..< nTot: sc.z[k] = sc.r[k] / max(sc.diag[k], T(1e-30))
          let rzNew = detDot(sc.r, sc.z, nTot, sc.chunkSums, poolPtr)
          if abs(rz) <= 1e-30: break
          let beta = T(rzNew / rz)
          for k in 0 ..< nTot: sc.p[k] = sc.z[k] + beta * sc.p[k]
          rz = rzNew

      # Incremental conservative dH update (Trap 1 fix!)
      var maxRelDt = 0.0
      for i in 0 ..< nF:
        let dti = sc.dtVec[i]
        sc.hCur[i] += sc.cEff[i] * dti
        let st = evalEnthalpyState3Phase(tp, sc.hCur[i])
        sc.tStar[i] = st.temp
        sc.cEff[i] = st.dH_dT
        let rel = abs(float64(dti)) / max(abs(float64(st.temp)), 1.0)
        if rel > maxRelDt: maxRelDt = rel
      let dtw = sc.dtVec[wallIdx]
      sc.tStar[wallIdx] += dtw
      let relW = abs(float64(dtw)) / max(abs(float64(sc.tStar[wallIdx])), 1.0)
      if relW > maxRelDt: maxRelDt = relW
      if maxRelDt <= (when T is float32: 1e-5 else: 1e-10):
        break

    if picUsed > result.maxPicardIters: result.maxPicardIters = picUsed

    # Exact post-Picard conservative pairwise flux projection
    for k in 0 ..< nTot: sc.rhs[k] = T(0) # reuse rhs as qIn
    let (qBoilFin, _, _) = evalNukiyamaFluxAndMajorant(boil, sc.tStar[wallIdx])
    let dtQfin = dt * aWall * qBoilFin
    sc.rhs[wallIdx] -= dtQfin
    sc.rhs[0] += dtQfin
    for i in 0 ..< (nF - 1):
      let j = i + 1
      let ti = sc.tStar[i]; let tj = sc.tStar[j]
      let uRel = length(vel[i] - vel[j])
      let fvI = evalEnthalpyState3Phase(tp, sc.hCur[i]).vaporFrac
      let fvJ = evalEnthalpyState3Phase(tp, sc.hCur[j]).vaporFrac
      let gCond = evalRanzMarshallCondConductance(vp, fvI, fvJ, vol, vol, uRel)
      let aI = evalVoidFraction(fvI, vp.rhoL, vp.rhoV, vp.slipRatio)
      let aJ = evalVoidFraction(fvJ, vp.rhoL, vp.rhoV, vp.slipRatio)
      let betaI = (T(1) - aI) * vo.betaLiquid + aI * vo.betaVapor
      let betaJ = (T(1) - aJ) * vo.betaLiquid + aJ * vo.betaVapor
      let wDiff = (T(8.0 / 3.0) / max(betaI + betaJ, T(1e-12))) * (dx * dx) / dx
      let wEff = evalFluxLimitedP1Weight(wDiff, vol, vol, vo.enableFluxLimiter)
      let qPair = dt * (gCondBase + gCond) * (ti - tj) + dt * sigmaSB * wEff * diffT4Factored(ti, tj)
      sc.rhs[i] -= qPair; sc.rhs[j] += qPair

    for i in 0 ..< nF:
      enthalpy[i] = sc.h0[i] + sc.rhs[i] / mF
      let st = evalEnthalpyState3Phase(tp, enthalpy[i])
      temp[i] = st.temp
      vaporFrac[i] = st.vaporFrac
    tWall = tWall + sc.rhs[wallIdx] / cWall

    if float64(vaporFrac[11]) < fvBeforeCond:
      result.totalCondDrop += (fvBeforeCond - float64(vaporFrac[11]))

    var eAfter = float64(cWall) * float64(tWall)
    for i in 0 ..< nF:
      eAfter += float64(mF) * float64(enthalpy[i])
    let relFL = abs(eAfter - eBefore) / max(abs(eBefore), 1.0)
    if relFL > result.maxRelFirstLaw: result.maxRelFirstLaw = relFL

    # 3) Vapor-fraction voxel rasterization with kappaDirtyEps cache gating
    for c in 0 ..< nVox:
      sc.countBuf[c] = 0'i32
      sc.alphaSum[c] = T(0)
    for i in 0 ..< nF:
      let cIdx = voxelCellIndex(vGrid, pos[i])
      inc sc.countBuf[cIdx]
      sc.alphaSum[cIdx] += evalVoidFraction(vaporFrac[i], vp.rhoL, vp.rhoV, vp.slipRatio)
    var maxDk = T(0)
    for c in 0 ..< nVox:
      let kNew = if sc.countBuf[c] > 0'i32:
        evalVaporOpticalKappa(vo, sc.alphaSum[c] / T(sc.countBuf[c]))
      else: T(0)
      let dk = abs(kNew - sc.prevKappa[c])
      if dk > maxDk: maxDk = dk
      vGrid.kappa[c] = kNew
    if step == 0 or maxDk > vo.kappaDirtyEps:
      for c in 0 ..< nVox: sc.prevKappa[c] = vGrid.kappa[c]
      if step >= nWarmup: inc result.voxelRefreshes
    else:
      if step >= nWarmup: inc result.voxelCacheHits

  result.allocStr = "n/a"
  when defined(nimAllocStats):
    result.allocStr = $(getAllocStats() - allocBefore)

  result.regimesVisited = 0
  for b in 0 ..< 4:
    if (regimeMask and (1 shl b)) != 0: inc result.regimesVisited

  var h = initStateHasher()
  h.update(tWall)
  for i in 0 ..< nF:
    h.update(pos[i]); h.update(vel[i]); h.update(enthalpy[i]); h.update(temp[i]); h.update(vaporFrac[i])
  for c in 0 ..< nVox: h.update(vGrid.kappa[c])
  result.finalHash = h.finish()

when isMainModule:
  let r64S = runCombinedSlice29[float64](0)
  let r64T1 = runCombinedSlice29[float64](1)
  let r64T4 = runCombinedSlice29[float64](4)
  let r32S = runCombinedSlice29[float32](0)
  let r32T1 = runCombinedSlice29[float32](1)
  let r32T4 = runCombinedSlice29[float32](4)

  doAssert r64S.finalHash == r64T1.finalHash and r64S.finalHash == r64T4.finalHash, "f64 parallel determinism mismatch!"
  doAssert r32S.finalHash == r32T1.finalHash and r32S.finalHash == r32T4.finalHash, "f32 parallel determinism mismatch!"

  echo fmt"f64: qCHF={r64S.qChf/1e6:.4f} MW/m^2 @ dT={r64S.dTChf:.2f} K | qMin={r64S.qMin/1e3:.3f} kW/m^2 @ dT={r64S.dTLeid:.2f} K"
  echo fmt"f64: maxRelFL={r64S.maxRelFirstLaw:.3e} | maxBuoy={r64S.maxBuoyAccelRatio:.4f}g | maxP1/BB={r64S.maxP1BbRatio:.4f} | regimes={r64S.regimesVisited} | maxPic={r64S.maxPicardIters}"
  echo fmt"f64: condDrop={r64S.totalCondDrop:.6f} | voxRefresh={r64S.voxelRefreshes} voxHit={r64S.voxelCacheHits} | allocs={r64S.allocStr} | hash=0x{r64S.finalHash.toHex(16)}"
  echo fmt"f32: maxRelFL={r32S.maxRelFirstLaw:.3e} | maxBuoy={r32S.maxBuoyAccelRatio:.4f}g | maxP1/BB={r32S.maxP1BbRatio:.4f} | regimes={r32S.regimesVisited} | maxPic={r32S.maxPicardIters}"
  echo fmt"f32: condDrop={r32S.totalCondDrop:.6f} | voxRefresh={r32S.voxelRefreshes} voxHit={r32S.voxelCacheHits} | allocs={r32S.allocStr} | hash=0x{r32S.finalHash.toHex(16)}"
