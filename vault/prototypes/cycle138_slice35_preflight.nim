## Cycle 138 (Slot 2) — Build Slice 35 Pre-Flight Combined Live Prototype
## Compiles & runs directly against live src/nim_physics:
##   math/vec3, determinism, parallel/pool, fluid/rheology, fluid/view_factors, fluid/acoustic_probes
## Unifies:
##   Part A: Porous Soot-Fouling Conductive Thermal Resistance + Hot-Wall Oxidative Burn-Off
##           + Live DynamicRadiativeEnclosure Clean-Optics Restoration
##   Part B: Commander-Prosperetti (1989) & Wood's Law Bubble-Cloud Acoustic Dispersion/Attenuation
##           + 3D Amanatides-Woo DDA into Live AcousticProbe3D
##           + Momentum-Conserving Secondary Bjerknes & Clamped Radial Acoustic Pressure Coupling

import std/[math, strformat]
import ../../src/nim_physics/math/[vec3, quat, transform]
import ../../src/nim_physics/determinism
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/fluid/view_factors
import ../../src/nim_physics/fluid/acoustic_probes

# ============================================================================
# Part A: Soot-Fouling Thermal Resistance & Hot-Wall Oxidative Burn-Off
# ============================================================================

const
  SigmaSB = 5.670374419e-8
  RCalMolK = 1.98720425864083
  MolMassC = 12.011e-3       # kg/mol
  MolMassO2Kg = 31.9988e-3   # kg/mol
  MolMassCOKg = 28.0104e-3   # kg/mol
  MolMassCO2Kg = 44.0098e-3  # kg/mol
  DhCtoCO = 9.20198e6        # J/kg_C (110.525 kJ/mol)
  DhCtoCO2 = 32.76238e6      # J/kg_C (393.509 kJ/mol)
  AtmPa = 101325.0

type
  SootConductivityKind* = enum
    sfkConstant
    sfkPorousEffective

  SootFoulingThermalDef*[T: SomeFloat] = object
    enabled*: bool
    kind*: SootConductivityKind
    kConst*: T          ## Constant deposit conductivity [W/(m*K)] (ORNL Lance 2009: 0.041)
    porosity*: T        ## Cake void fraction phi_s in [0, 0.999) (default 0.96)
    kSolidCarbon*: T    ## Dense carbon skeleton conductivity [W/(m*K)] (default 1.6)
    kGasRef*: T         ## Reference gas conductivity at tRef [W/(m*K)] (default 0.0263)
    tRef*: T            ## Reference gas temperature [K] (default 300.0)
    fBridge*: T         ## Solid-skeleton percolation bridge factor (default 0.175)
    betaPore*: T        ## Rosseland pore extinction coeff [1/m] (default 1e5)

  WallSootOxidationMode* = enum
    wsoNagleStricklandConstable
    wsoArrhenius

  WallSootOxidationDef*[T: SomeFloat] = object
    enabled*: bool
    mode*: WallSootOxidationMode
    rhoCarbon*: T       ## Solid carbon density [kg/m^3] (default 1800.0)
    aOx*: T             ## Arrhenius pre-exponential [kg_C/(m^2*s*atm^nO2)]
    taOx*: T            ## Arrhenius activation temp E_a/R [K] (default 18040.9 -> 150 kJ/mol)
    nO2*: T             ## O2 reaction order (default 1.0)
    kMassTransfer*: T   ## External O2 mass-transfer coeff k_m [m/s] (default 0.05)
    pGasPa*: T          ## Operating gas pressure [Pa] (default 101325.0)
    molMassGas*: T      ## Mean bulk gas molar mass [kg/mol] (default 0.02897)

  SootOxBranching* = object
    fCo*, fCo2*: float64
    nuO2*, nuCo*, nuCo2*: float64
    dhOx*: float64

func defaultSootFoulingThermal*[T: SomeFloat](enabled = false): SootFoulingThermalDef[T] =
  SootFoulingThermalDef[T](
    enabled: enabled,
    kind: sfkConstant,
    kConst: T(0.041),
    porosity: T(0.96),
    kSolidCarbon: T(1.6),
    kGasRef: T(0.0263),
    tRef: T(300.0),
    fBridge: T(0.175),
    betaPore: T(1.0e5),
  )

func defaultWallSootOxidation*[T: SomeFloat](enabled = false): WallSootOxidationDef[T] =
  WallSootOxidationDef[T](
    enabled: enabled,
    mode: wsoNagleStricklandConstable,
    rhoCarbon: T(1800.0),
    aOx: T(1.2e3),
    taOx: T(18040.9),
    nO2: T(1.0),
    kMassTransfer: T(0.05),
    pGasPa: T(101325.0),
    molMassGas: T(0.02897),
  )

func oneMinusExpNegOverX(x: float64): float64 {.inline.} =
  if x <= 0.0: return 1.0
  if x < 1e-6:
    return 1.0 - 0.5 * x + (x * x) / 6.0 - (x * x * x) / 24.0
  if x > 700.0:
    return 1.0 / x
  (1.0 - exp(-x)) / x

func evalSootDepositConductivity*[T: SomeFloat](
  cfg: SootFoulingThermalDef[T]; tCakeK: T
): T {.inline.} =
  if cfg.kind == sfkConstant:
    return max(cfg.kConst, T(1e-6))
  let tK = max(float64(tCakeK), 50.0)
  let phi = clamp(float64(cfg.porosity), 0.0, 0.999)
  let solidFrac = 1.0 - phi
  let tRef = max(float64(cfg.tRef), 1.0)
  let kg = max(float64(cfg.kGasRef), 1e-6) * pow(tK / tRef, 0.81)
  let kc = max(float64(cfg.kSolidCarbon), 1e-6)
  let num = kc + 2.0 * kg + 2.0 * solidFrac * (kc - kg)
  let den = max(kc + 2.0 * kg - solidFrac * (kc - kg), 1e-12)
  let kMe = kg * (num / den)
  let kBridge = max(float64(cfg.fBridge), 0.0) * solidFrac * kc
  let betaP = max(float64(cfg.betaPore), 1.0)
  let kRad = (16.0 * SigmaSB * tK * tK * tK) / (3.0 * betaP)
  T(max(kMe + kBridge + kRad, 1e-6))

func evalCakeThicknessFromSolidVol*[T: SomeFloat](
  solidVol, patchArea, porosity: T
): T {.inline.} =
  if solidVol <= T(0) or patchArea <= T(0):
    return T(0)
  let solidFrac = max(1.0 - clamp(float64(porosity), 0.0, 0.999), 1e-3)
  T(float64(solidVol) / (solidFrac * max(float64(patchArea), 1e-18)))

func evalFouledRobinWallConductance*[T: SomeFloat](
  gClean, aEff, rFoulAreal: T
): T {.inline.} =
  ## Cancellation-free series resistance: G_eff = (G_clean * A_eff) / (A_eff + G_clean * R''_foul).
  ## Bit-exact G_clean when rFoulAreal <= 0. Preserves 0 <= G_eff <= G_clean (SPD M-matrix).
  if rFoulAreal <= T(0) or gClean <= T(0) or aEff <= T(0):
    return gClean
  let gC = float64(gClean)
  let aE = float64(aEff)
  let rF = float64(rFoulAreal)
  let den = aE + gC * rF
  if den <= 1e-30: return gClean
  T((gC * aE) / den)

func evalFouledWallSurfaceTemp*[T: SomeFloat](
  tWall, tGas, gEff, aEff, rFoulAreal: T
): T {.inline.} =
  if rFoulAreal <= T(0) or gEff <= T(0) or aEff <= T(0):
    return tWall
  let frac = clamp((float64(gEff) / float64(aEff)) * float64(rFoulAreal), 0.0, 1.0)
  T(float64(tWall) + frac * (float64(tGas) - float64(tWall)))

func evalArthurCoCo2Branching*(tSurfK: float64): SootOxBranching {.inline.} =
  let tK = max(tSurfK, 200.0)
  let arg = clamp(-12400.0 / (RCalMolK * tK), -700.0, 700.0)
  let psi = pow(10.0, 3.4) * exp(arg)
  let fCo = psi / (1.0 + psi)
  let fCo2 = 1.0 - fCo
  let nuO2 = (1.0 - 0.5 * fCo) * (MolMassO2Kg / MolMassC)
  let nuCo = fCo * (MolMassCOKg / MolMassC)
  let nuCo2 = fCo2 * (MolMassCO2Kg / MolMassC)
  let dhOx = fCo * DhCtoCO + fCo2 * DhCtoCO2
  SootOxBranching(fCo: fCo, fCo2: fCo2, nuO2: nuO2, nuCo: nuCo, nuCo2: nuCo2, dhOx: dhOx)

func evalWallSootOxidationRate*[T: SomeFloat](
  cfg: WallSootOxidationDef[T];
  tSurfK, yO2, rhoGas: T;
  branching: SootOxBranching;
): T {.inline.} =
  if not cfg.enabled or yO2 <= T(0) or rhoGas <= T(0):
    return T(0)
  let tK = max(float64(tSurfK), 200.0)
  let yO = clamp(float64(yO2), 0.0, 1.0)
  let mGas = max(float64(cfg.molMassGas), 1e-4)
  let xO2 = clamp(yO * (mGas / MolMassO2Kg), 0.0, 1.0)
  let pO2Atm = max(xO2 * (float64(cfg.pGasPa) / AtmPa), 0.0)
  if pO2Atm <= 0.0:
    return T(0)
  var mDotKin = 0.0
  if cfg.mode == wsoNagleStricklandConstable:
    let kA = 20.0 * exp(clamp(-30000.0 / (RCalMolK * tK), -700.0, 700.0))
    let kB = 4.46e-3 * exp(clamp(-15200.0 / (RCalMolK * tK), -700.0, 700.0))
    let kT = 1.51e5 * exp(clamp(-97000.0 / (RCalMolK * tK), -700.0, 700.0))
    let kZ = 21.3 * exp(clamp(4100.0 / (RCalMolK * tK), -700.0, 700.0))
    let denomXa = kB * pO2Atm + kT
    let xA = if denomXa > 1e-300: (kB * pO2Atm) / denomXa else: 0.0
    # NSC returns g_C/(cm^2*s) = 10 * kg_C/(m^2*s) * (mol/g)... exact factor: 10 * M_C[kg/mol]*1e3?
    # Note: NSC rate in mol_C/(cm^2*s) * M_C[g/mol] * 10 = kg_C/(m^2*s) -> 10 * (MolMassC*1000) * 1e-3 = 10 * MolMassC?
    # Wait: 1 mol/(cm^2*s) * 12.011 g/mol = 12.011 g/(cm^2*s) = 120.11 kg/(m^2*s) = 10^4 * MolMassC [kg/mol]!
    # Check Note 137 §2.3: 10 * M_C where M_C = 12.011 g/mol -> 120.11 kg/(m^2*s) per mol/(cm^2*s)!
    let molRateCm2 = (kA * pO2Atm / (1.0 + kZ * pO2Atm)) * xA + kB * pO2Atm * (1.0 - xA)
    mDotKin = 1.0e4 * MolMassC * molRateCm2
  else:
    let nExp = max(float64(cfg.nO2), 0.0)
    let arg = clamp(-float64(cfg.taOx) / tK, -700.0, 700.0)
    mDotKin = max(float64(cfg.aOx), 0.0) * pow(pO2Atm, nExp) * exp(arg)
  if mDotKin <= 0.0:
    return T(0)
  let km = max(float64(cfg.kMassTransfer), 0.0)
  if km <= 0.0:
    return T(mDotKin)
  let mDotDiff = (km * float64(rhoGas) * yO) / max(branching.nuO2, 1e-12)
  if mDotDiff <= 0.0:
    return T(0)
  T((mDotKin * mDotDiff) / (mDotKin + mDotDiff))

# ============================================================================
# Part A: Deterministic Parallel 2-Pass SPH Burn-Off (i -> b neighbor direction)
# Matches live pbf_solver.nim sbSlab/sbOff direction with zero new neighbor lists!
# ============================================================================

type
  BurnOffFluidWallCtx[T: SomeFloat] = object
    nf*, ns*: int
    dt64*: float64
    oxCfg*: WallSootOxidationDef[T]
    # i -> b CSR neighbor list (mirrors live sbOff/sbIdx)
    sbOff*: ptr UncheckedArray[int32]
    sbIdx*: ptr UncheckedArray[int32]
    sbW*: ptr UncheckedArray[float64]
    # Fluid state
    fMass*, fRho*, fTemp*, fYO2*, fCo*, fCo2*, fCombHeatJ*: ptr UncheckedArray[T]
    # Wall state
    wFoulVol*, wTemp*, wArea*: ptr UncheckedArray[T]
    # Per-wall scratch
    wWsum*, wYO2*, wRho*, wMO2Avail*: ptr UncheckedArray[float64]
    wDmReq*, wNuO2*, wNuCo*, wNuCo2*, wDhOx*: ptr UncheckedArray[float64]
    # Per-fluid scratch
    fPhi*: ptr UncheckedArray[float64]

proc burnPass1bWallWorker[T: SomeFloat](startB, endB: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BurnOffFluidWallCtx[T]](user)
  let rhoC = max(float64(c.oxCfg.rhoCarbon), 1.0)
  for b in startB ..< endB:
    let vSolid = float64(c.wFoulVol[b])
    let wSum = c.wWsum[b]
    if vSolid <= 0.0 or wSum <= 1e-30:
      c.wDmReq[b] = 0.0
      c.wNuO2[b] = 0.0; c.wNuCo[b] = 0.0; c.wNuCo2[b] = 0.0; c.wDhOx[b] = 0.0
      continue
    let yO2 = c.wYO2[b] / wSum
    let rhoG = c.wRho[b] / wSum
    let mO2Avail = c.wMO2Avail[b]
    let br = evalArthurCoCo2Branching(float64(c.wTemp[b]))
    let mDotAreal = float64(evalWallSootOxidationRate(c.oxCfg, c.wTemp[b], T(yO2), T(rhoG), br))
    let mDotRaw = mDotAreal * max(float64(c.wArea[b]), 0.0)
    if mDotRaw <= 0.0 or mO2Avail <= 1e-30:
      c.wDmReq[b] = 0.0
      c.wNuO2[b] = br.nuO2; c.wNuCo[b] = br.nuCo; c.wNuCo2[b] = br.nuCo2; c.wDhOx[b] = br.dhOx
      continue
    let lam = (br.nuO2 * mDotRaw) / mO2Avail
    let dmExp = mDotRaw * c.dt64 * oneMinusExpNegOverX(lam * c.dt64)
    c.wDmReq[b] = min(rhoC * vSolid, max(dmExp, 0.0))
    c.wNuO2[b] = br.nuO2; c.wNuCo[b] = br.nuCo; c.wNuCo2[b] = br.nuCo2; c.wDhOx[b] = br.dhOx

proc burnPass1cFluidPhiWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BurnOffFluidWallCtx[T]](user)
  for i in startI ..< endI:
    var drawO2 = 0.0
    for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[e])
      let wSum = c.wWsum[b]
      if wSum > 1e-30 and c.wDmReq[b] > 0.0:
        let wTilde = c.sbW[e] / wSum
        drawO2 += wTilde * c.wDmReq[b] * c.wNuO2[b]
    let mO2I = float64(c.fMass[i]) * max(float64(c.fYO2[i]), 0.0)
    c.fPhi[i] = if drawO2 > mO2I and drawO2 > 1e-30: mO2I / drawO2 else: 1.0

proc burnPass2FluidWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BurnOffFluidWallCtx[T]](user)
  for i in startI ..< endI:
    let phiI = c.fPhi[i]
    let invM = 1.0 / max(float64(c.fMass[i]), 1e-30)
    var dO2 = 0.0; var dCo = 0.0; var dCo2 = 0.0; var qJ = 0.0
    for e in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[e])
      let wSum = c.wWsum[b]
      if wSum > 1e-30 and c.wDmReq[b] > 0.0:
        let dmC = (c.sbW[e] / wSum) * c.wDmReq[b] * phiI
        dO2 += dmC * c.wNuO2[b]
        dCo += dmC * c.wNuCo[b]
        dCo2 += dmC * c.wNuCo2[b]
        qJ += dmC * c.wDhOx[b]
    if dO2 > 0.0 or qJ > 0.0:
      c.fYO2[i] = T(max(0.0, float64(c.fYO2[i]) - dO2 * invM))
      c.fCo[i] = T(float64(c.fCo[i]) + dCo * invM)
      c.fCo2[i] = T(float64(c.fCo2[i]) + dCo2 * invM)
      c.fCombHeatJ[i] = T(float64(c.fCombHeatJ[i]) + qJ)

proc runBurnOffStep[T: SomeFloat](
  ctx: var BurnOffFluidWallCtx[T]; poolPtr: ptr ForkJoinPool
) =
  # Pass 1a: canonical fluid -> wall gather (zero races, S==T1==T4==T8)
  for b in 0 ..< ctx.ns:
    ctx.wWsum[b] = 0.0; ctx.wYO2[b] = 0.0; ctx.wRho[b] = 0.0; ctx.wMO2Avail[b] = 0.0
  for i in 0 ..< ctx.nf:
    let yO = max(float64(ctx.fYO2[i]), 0.0)
    let rG = max(float64(ctx.fRho[i]), 0.0)
    let mO = float64(ctx.fMass[i]) * yO
    for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]):
      let b = int(ctx.sbIdx[e])
      let w = ctx.sbW[e]
      ctx.wWsum[b] += w
      ctx.wYO2[b] += w * yO
      ctx.wRho[b] += w * rG
      ctx.wMO2Avail[b] += mO
  # Pass 1b & 1c & 2a (parallel)
  if poolPtr != nil:
    poolPtr[].parallelFor(ctx.ns, 16, burnPass1bWallWorker[T], addr ctx)
    poolPtr[].parallelFor(ctx.nf, 16, burnPass1cFluidPhiWorker[T], addr ctx)
    poolPtr[].parallelFor(ctx.nf, 16, burnPass2FluidWorker[T], addr ctx)
  else:
    burnPass1bWallWorker[T](0, ctx.ns, addr ctx)
    burnPass1cFluidPhiWorker[T](0, ctx.nf, addr ctx)
    burnPass2FluidWorker[T](0, ctx.nf, addr ctx)
  # Pass 2b: canonical wall volume decrement (zero races, S==T1==T4==T8)
  let invRhoC = 1.0 / max(float64(ctx.oxCfg.rhoCarbon), 1.0)
  for i in 0 ..< ctx.nf:
    let phiI = ctx.fPhi[i]
    for e in int(ctx.sbOff[i]) ..< int(ctx.sbOff[i + 1]):
      let b = int(ctx.sbIdx[e])
      let wSum = ctx.wWsum[b]
      if wSum > 1e-30 and ctx.wDmReq[b] > 0.0:
        let dmC = (ctx.sbW[e] / wSum) * ctx.wDmReq[b] * phiI
        ctx.wFoulVol[b] = T(max(0.0, float64(ctx.wFoulVol[b]) - dmC * invRhoC))

# ============================================================================
# Part B: Bubble-Cloud Acoustic Dispersion, 3D DDA & Secondary Bjerknes
# ============================================================================

type
  BubbleCloudAcousticsDef*[T: SomeFloat] = object
    enabled*: bool
    rhoL*: T            ## Liquid density [kg/m^3] (default 998.2)
    cL*: T              ## Pure-liquid sound speed [m/s] (default 1482.0)
    muL*: T             ## Liquid dynamic viscosity [Pa*s] (default 1.002e-3)
    sigma*: T           ## Surface tension [N/m] (default 0.0728)
    pAmbient*: T        ## Ambient pressure [Pa] (default 101325.0)
    pVapor*: T          ## Vapor pressure [Pa] (default 2338.0)
    rhoGas*: T          ## Gas density [kg/m^3] (default 1.2)
    gammaGas*: T        ## Gas specific heat ratio (default 1.4)
    diffThermalG*: T    ## Gas thermal diffusivity D_g [m^2/s] (default 2.1e-5)
    fCenterHz*: T       ## Carrier acoustic frequency [Hz] (0 -> Wood's law limit; default 20000.0)
    alphaMax*: T        ## Max void fraction clamp (default 0.5)

  BubbleDispersionResult*[T: SomeFloat] = object
    cPhase*: T          ## Phase speed c_ph [m/s]
    alphaAtt*: T        ## Amplitude attenuation coeff [Np/m] (>= 0)
    omega0*: T          ## Bubble natural angular frequency [rad/s]
    bTotal*: T          ## Total linear damping rate [1/s]
    kappaEff*: T        ## Effective polytropic exponent [1..gamma]
    zProbe*: T          ## Local acoustic impedance rho_m * c_ph [Pa*s/m]

  BjerknesDef*[T: SomeFloat] = object
    enabled*: bool
    radialCoupling*: bool
    rhoL*: T            ## Liquid density [kg/m^3] (default 998.2)
    cSoft*: T           ## Softening factor multiplying (R_i + R_j) (default 1.5)
    dMin*: T            ## Absolute softening floor [m] (default 1e-4)
    betaRadMax*: T      ## Max fractional radial pressure perturbation (default 0.5)
    rCutoff*: T         ## Max interaction distance [m] (default 0.05)

  AcousticVoxelGrid*[T: SomeFloat] = object
    nx*, ny*, nz*: int
    bMin*, bMax*, invDx*: Vec3[T]
    alphaV*: seq[T]
    r0Mean*: seq[T]
    weightSum*: seq[T]

func defaultBubbleCloudWater*[T: SomeFloat](enabled = false): BubbleCloudAcousticsDef[T] =
  BubbleCloudAcousticsDef[T](
    enabled: enabled,
    rhoL: T(998.2),
    cL: T(1482.0),
    muL: T(1.002e-3),
    sigma: T(0.0728),
    pAmbient: T(101325.0),
    pVapor: T(2338.0),
    rhoGas: T(1.2),
    gammaGas: T(1.4),
    diffThermalG: T(2.1e-5),
    fCenterHz: T(20000.0),
    alphaMax: T(0.5),
  )

func defaultBjerknesWater*[T: SomeFloat](enabled = false): BjerknesDef[T] =
  BjerknesDef[T](
    enabled: enabled,
    radialCoupling: true,
    rhoL: T(998.2),
    cSoft: T(1.5),
    dMin: T(1e-4),
    betaRadMax: T(0.5),
    rCutoff: T(0.05),
  )

func evalProsperettiPhi*(
  omega, r0, gammaGas, diffThermalG: float64
): tuple[phiRe, phiImOverOmega: float64] {.inline.} =
  ## 3-regime overflow- & cancellation-free Prosperetti (1977, Eq. 25) complex polytropic index.
  ## Returns Re(Phi) and Im(Phi)/omega (finite at omega -> 0 with zero 0/0 division).
  let g = max(gammaGas, 1.0)
  let dg = max(diffThermalG, 1e-12)
  let r0Sq = max(r0 * r0, 1e-24)
  let w = max(omega, 0.0)
  let s = w * r0Sq / dg
  if s < 0.05:
    let s2 = s * s
    let s3 = s2 * s
    let denRe = 1.0 - (g - 1.0) * (-1.0 + (2.0 / 315.0) * s2)
    let denIm = -(g - 1.0) * (s / 15.0 - s3 / 1575.0)
    let den2 = denRe * denRe + denIm * denIm
    let phiRe = (3.0 * g * denRe) / den2
    # Im(Phi)/omega = (-3*g*denIm/den2)/w = (3*g*(g-1)*(1/15 - s^2/1575)/den2) * (r0^2 / dg)
    let phiImOverW = (3.0 * g * (g - 1.0) * (1.0 / 15.0 - s2 / 1575.0) / den2) * (r0Sq / dg)
    return (phiRe, max(phiImOverW, 0.0))
  let a = sqrt(0.5 * s)
  var cothRe, cothIm: float64
  if a > 20.0:
    cothRe = 1.0
    cothIm = 0.0
  else:
    let e = exp(-2.0 * a)
    let c2 = cos(2.0 * a)
    let s2 = sin(2.0 * a)
    let numRe = 1.0 + e * c2
    let numIm = -e * s2
    let dRe = 1.0 - e * c2
    let dIm = e * s2
    # Smith's overflow-safe complex division
    if abs(dRe) >= abs(dIm):
      let r = dIm / dRe
      let den = dRe + dIm * r
      cothRe = (numRe + numIm * r) / den
      cothIm = (numIm - numRe * r) / den
    else:
      let r = dRe / dIm
      let den = dIm + dRe * r
      cothRe = (numRe * r + numIm) / den
      cothIm = (numIm * r - numRe) / den
  # z * coth(z) - 1 where z = a + i*a
  let zcRe = a * (cothRe - cothIm) - 1.0
  let zcIm = a * (cothRe + cothIm)
  # (i/s) * (zcRe + i*zcIm) = (-zcIm/s) + i*(zcRe/s)
  let coef = 3.0 * (g - 1.0) / s
  let denRe = 1.0 + coef * zcIm
  let denIm = -coef * zcRe
  let den2 = denRe * denRe + denIm * denIm
  let phiRe = (3.0 * g * denRe) / den2
  let phiIm = (-3.0 * g * denIm) / den2
  (phiRe, max(phiIm / w, 0.0))

func evalBubbleCloudDispersion*[T: SomeFloat](
  cfg: BubbleCloudAcousticsDef[T]; alphaV, r0, omega: T
): BubbleDispersionResult[T] {.inline.} =
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let cL = max(float64(cfg.cL), 1.0)
  let aV = clamp(float64(alphaV), 0.0, clamp(float64(cfg.alphaMax), 0.0, 0.9))
  let rB = max(float64(r0), 1e-7)
  let w = max(float64(omega), 0.0)
  let pG0 = max(float64(cfg.pAmbient) + 2.0 * float64(cfg.sigma) / rB - float64(cfg.pVapor), 1.0)
  let (phiRe, phiImOverW) = evalProsperettiPhi(w, rB, float64(cfg.gammaGas), float64(cfg.diffThermalG))
  let kappaEff = clamp(phiRe / 3.0, 1.0, max(float64(cfg.gammaGas), 1.0))
  let kGEff = max(kappaEff * pG0 - (2.0 * float64(cfg.sigma)) / (3.0 * rB), 1.0)
  let w0Sq = (3.0 * kGEff) / (rhoL * rB * rB)
  let w0 = sqrt(max(w0Sq, 0.0))
  let bVis = (2.0 * float64(cfg.muL)) / (rhoL * rB * rB)
  let bTh = (pG0 / (2.0 * rhoL * rB * rB)) * phiImOverW
  let wrOverC = (w * rB) / cL
  let bAc = (w * w * rB) / (2.0 * cL * (1.0 + wrOverC * wrOverC))
  let bTot = max(bVis + bTh + bAc, 0.0)
  if aV <= 0.0:
    return BubbleDispersionResult[T](
      cPhase: T(cL), alphaAtt: T(0), omega0: T(w0), bTotal: T(bTot),
      kappaEff: T(kappaEff), zProbe: T(rhoL * cL)
    )
  let rhoM = (1.0 - aV) * rhoL + aV * max(float64(cfg.rhoGas), 0.0)
  let rhoRatio = rhoM / rhoL
  let dRe = w0Sq - w * w
  let dIm = -2.0 * bTot * w
  let d2 = max(dRe * dRe + dIm * dIm, 1e-30)
  let numBub = (3.0 * aV * cL * cL) / (rB * rB)
  # Z = (rhoM/rhoL) * [(1 - aV) + numBub / (dRe + i*dIm)]
  # Note: dIm <= 0 -> Im(1/(dRe + i*dIm)) = -dIm/d2 >= 0 -> Y >= 0 unconditionally!
  let x = rhoRatio * ((1.0 - aV) + numBub * (dRe / d2))
  let y = max(rhoRatio * numBub * (-dIm / d2), 0.0)
  # Kahan/Higham cancellation-free principal square root sqrt(x + i*y) = u + i*v, u > 0, v >= 0
  let rMag = hypot(x, y)
  var u, v: float64
  if x >= 0.0:
    u = sqrt(0.5 * (rMag + x))
    v = if u > 1e-30: y / (2.0 * u) else: 0.0
  else:
    v = sqrt(0.5 * (rMag - x))
    u = if v > 1e-30: y / (2.0 * v) else: 0.0
  let cPh = if u > 1e-30: cL / u else: cL * 1e6
  let alphaAtt = max((w / cL) * v, 0.0)
  BubbleDispersionResult[T](
    cPhase: T(cPh), alphaAtt: T(alphaAtt), omega0: T(w0), bTotal: T(bTot),
    kappaEff: T(kappaEff), zProbe: T(rhoM * cPh)
  )

func initAcousticVoxelGrid*[T: SomeFloat](
  nx, ny, nz: int; bMin, bMax: Vec3[T]
): AcousticVoxelGrid[T] =
  let n = nx * ny * nz
  let dx = vec3(
    T(nx) / max(bMax.x - bMin.x, T(1e-9)),
    T(ny) / max(bMax.y - bMin.y, T(1e-9)),
    T(nz) / max(bMax.z - bMin.z, T(1e-9)),
  )
  AcousticVoxelGrid[T](
    nx: nx, ny: ny, nz: nz, bMin: bMin, bMax: bMax, invDx: dx,
    alphaV: newSeq[T](n), r0Mean: newSeq[T](n), weightSum: newSeq[T](n),
  )

func ddaAcousticPath*[T: SomeFloat](
  g: AcousticVoxelGrid[T];
  cfg: BubbleCloudAcousticsDef[T];
  srcPos, probePos: Vec3[T];
  omega: T;
): tuple[tauEff, ampTrans, zProbe: float64] =
  ## Zero-allocation 3D Amanatides-Woo DDA acoustic ray-marching from srcPos to probePos.
  let cL = max(float64(cfg.cL), 1.0)
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let diff = probePos - srcPos
  let dist = sqrt(float64(diff.x)*float64(diff.x) + float64(diff.y)*float64(diff.y) + float64(diff.z)*float64(diff.z))
  if dist <= 1e-12 or g.nx <= 0 or g.ny <= 0 or g.nz <= 0:
    return (dist / cL, 1.0, rhoL * cL)
  let dirX = float64(diff.x) / dist
  let dirY = float64(diff.y) / dist
  let dirZ = float64(diff.z) / dist
  # Slab AABB intersection
  var tEnter = 0.0
  var tExit = dist
  template clipAxis(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1: return (dist / cL, 1.0, rhoL * cL)
    else:
      var t0 = (b0 - o) / d
      var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipAxis(float64(srcPos.x), dirX, float64(g.bMin.x), float64(g.bMax.x))
  clipAxis(float64(srcPos.y), dirY, float64(g.bMin.y), float64(g.bMax.y))
  clipAxis(float64(srcPos.z), dirZ, float64(g.bMin.z), float64(g.bMax.z))
  if tExit <= tEnter:
    return (dist / cL, 1.0, rhoL * cL)
  var tauEff = (tEnter + (dist - tExit)) / cL
  var tauAtt = 0.0
  let pStartX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  let dx = (float64(g.bMax.x) - float64(g.bMin.x)) / float64(g.nx)
  let dy = (float64(g.bMax.y) - float64(g.bMin.y)) / float64(g.ny)
  let dz = (float64(g.bMax.z) - float64(g.bMin.z)) / float64(g.nz)
  var ix = clamp(int(floor((pStartX - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
  var iy = clamp(int(floor((pStartY - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
  var iz = clamp(int(floor((pStartZ - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX =
    if abs(dirX) > 1e-15:
      let nextB = float64(g.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx
      (nextB - float64(srcPos.x)) / dirX
    else: 1e30
  var tMaxY =
    if abs(dirY) > 1e-15:
      let nextB = float64(g.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy
      (nextB - float64(srcPos.y)) / dirY
    else: 1e30
  var tMaxZ =
    if abs(dirZ) > 1e-15:
      let nextB = float64(g.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz
      (nextB - float64(srcPos.z)) / dirZ
    else: 1e30
  var tCur = tEnter
  let maxSteps = g.nx + g.ny + g.nz + 4
  for _ in 0 ..< maxSteps:
    if tCur >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCur, 0.0)
    if ds > 0.0:
      let cid = (iz * g.ny + iy) * g.nx + ix
      let aV = g.alphaV[cid]
      if aV > T(0):
        let r0C = if g.r0Mean[cid] > T(0): g.r0Mean[cid] else: T(1e-4)
        let disp = evalBubbleCloudDispersion(cfg, aV, r0C, omega)
        tauEff += ds / max(float64(disp.cPhase), 1.0)
        tauAtt += float64(disp.alphaAtt) * ds
      else:
        tauEff += ds / cL
    tCur = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break
  # Local probe impedance
  var zProbe = rhoL * cL
  let px = float64(probePos.x); let py = float64(probePos.y); let pz = float64(probePos.z)
  if px >= float64(g.bMin.x) and px <= float64(g.bMax.x) and
     py >= float64(g.bMin.y) and py <= float64(g.bMax.y) and
     pz >= float64(g.bMin.z) and pz <= float64(g.bMax.z):
    let pix = clamp(int(floor((px - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
    let piy = clamp(int(floor((py - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
    let piz = clamp(int(floor((pz - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
    let pcid = (piz * g.ny + piy) * g.nx + pix
    if g.alphaV[pcid] > T(0):
      let r0P = if g.r0Mean[pcid] > T(0): g.r0Mean[pcid] else: T(1e-4)
      zProbe = float64(evalBubbleCloudDispersion(cfg, g.alphaV[pcid], r0P, omega).zProbe)
  (tauEff, exp(-clamp(tauAtt, 0.0, 700.0)), zProbe)

func depositAttenuatedMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: Vec3[T];
  tEmit, tauEff, ampTrans, zProbe: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  ## Proposed universal-acoustic-probe3d-nim v1.1.0 API operating directly on live AcousticProbe3D[T].
  let dx = float64(pr.pos.x) - float64(srcPos.x)
  let dy = float64(pr.pos.y) - float64(srcPos.y)
  let dz = float64(pr.pos.z) - float64(srcPos.z)
  let r = max(sqrt(dx * dx + dy * dy + dz * dz), pr.rMin)
  let tArr = tEmit + max(tauEff, 0.0)
  let binF = tArr / pr.dtBin
  let k0 = int64(floor(binF))
  let alpha = binF - float64(k0)
  let w0 = 1.0 - alpha
  let w1 = alpha
  let cap = int64(pr.mask + 1)
  if k0 < pr.baseBin or (k0 + 1 - pr.baseBin) >= cap:
    inc pr.overflowCount
    return
  let tr = clamp(ampTrans, 0.0, 1.0)
  let idx0 = int(k0 and int64(pr.mask))
  let idx1 = int((k0 + 1) and int64(pr.mask))
  let dp = (tr * acImpulseSigned) / (r * pr.dtBin)
  pr.pWave[idx0] += w0 * dp
  pr.pWave[idx1] += w1 * dp
  let dSel =
    if eAcoustic > 0.0 and zProbe > 0.0:
      (zProbe / (4.0 * PI * r * r)) * tr * tr * eAcoustic
    else:
      0.0
  pr.eSel[idx0] += w0 * dSel
  pr.eSel[idx1] += w1 * dSel
  let pPk = (tr * sPeakPos) / r
  if pPk > pr.pPeak[idx0]:
    pr.pPeak[idx0] = pPk
  if alpha > 0.0 and pPk > pr.pPeak[idx1]:
    pr.pPeak[idx1] = pPk
  inc pr.totalDeposited

func evalSecondaryBjerknesTransientPair*[T: SomeFloat](
  cfg: BjerknesDef[T];
  posI, posJ: Vec3[T];
  rI, rJ, vDotI, vDotJ: T;
): Vec3[T] {.inline.} =
  let dx = float64(posJ.x) - float64(posI.x)
  let dy = float64(posJ.y) - float64(posI.y)
  let dz = float64(posJ.z) - float64(posI.z)
  let d2 = dx * dx + dy * dy + dz * dz
  if d2 <= 1e-30:
    return vec3(T(0), T(0), T(0))
  let d = sqrt(d2)
  if cfg.rCutoff > T(0) and d > float64(cfg.rCutoff):
    return vec3(T(0), T(0), T(0))
  let soft = max(float64(cfg.cSoft) * (float64(rI) + float64(rJ)), float64(cfg.dMin))
  let dEff2 = d2 + soft * soft
  let fMag = (float64(cfg.rhoL) / (4.0 * PI * dEff2)) * float64(vDotI) * float64(vDotJ)
  let invD = 1.0 / d
  vec3(T(fMag * dx * invD), T(fMag * dy * invD), T(fMag * dz * invD))

func evalSecondaryBjerknesHarmonicPair*[T: SomeFloat](
  cloudCfg: BubbleCloudAcousticsDef[T];
  bjCfg: BjerknesDef[T];
  posI, posJ: Vec3[T];
  r0I, r0J, pDriveAmp, omegaDrive: T;
): Vec3[T] {.inline.} =
  let dx = float64(posJ.x) - float64(posI.x)
  let dy = float64(posJ.y) - float64(posI.y)
  let dz = float64(posJ.z) - float64(posI.z)
  let d2 = dx * dx + dy * dy + dz * dz
  if d2 <= 1e-30:
    return vec3(T(0), T(0), T(0))
  let d = sqrt(d2)
  let dispI = evalBubbleCloudDispersion(cloudCfg, T(0), r0I, omegaDrive)
  let dispJ = evalBubbleCloudDispersion(cloudCfg, T(0), r0J, omegaDrive)
  let w = float64(omegaDrive)
  let rhoL = max(float64(bjCfg.rhoL), 1.0)
  let pA = float64(pDriveAmp)
  let aI = float64(dispI.omega0) * float64(dispI.omega0) - w * w
  let bI = -2.0 * float64(dispI.bTotal) * w
  let dI2 = max(aI * aI + bI * bI, 1e-30)
  let aJ = float64(dispJ.omega0) * float64(dispJ.omega0) - w * w
  let bJ = -2.0 * float64(dispJ.bTotal) * w
  let dJ2 = max(aJ * aJ + bJ * bJ, 1e-30)
  # DeltaV_k = (-4*pi*R0_k*Pa / rhoL) / (a_k + i*b_k)
  let cI = (-4.0 * PI * float64(r0I) * pA) / rhoL
  let cJ = (-4.0 * PI * float64(r0J) * pA) / rhoL
  let vIRe = cI * (aI / dI2); let vIIm = cI * (-bI / dI2)
  let vJRe = cJ * (aJ / dJ2); let vJIm = cJ * (-bJ / dJ2)
  let reProd = vIRe * vJRe + vIIm * vJIm
  let soft = max(float64(bjCfg.cSoft) * (float64(r0I) + float64(r0J)), float64(bjCfg.dMin))
  let dEff2 = d2 + soft * soft
  let fMag = (rhoL * w * w / (8.0 * PI * dEff2)) * reProd
  let invD = 1.0 / d
  vec3(T(fMag * dx * invD), T(fMag * dy * invD), T(fMag * dz * invD))

type
  BjerknesGatherCtx[T: SomeFloat] = object
    n*: int
    bjCfg*: BjerknesDef[T]
    pos*: ptr UncheckedArray[Vec3[T]]
    r*, vDot*, sMean*, pLoc*: ptr UncheckedArray[T]
    fOut*: ptr UncheckedArray[Vec3[T]]
    dpRadOut*: ptr UncheckedArray[T]

proc bjerknesGatherWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BjerknesGatherCtx[T]](user)
  let rCut = float64(c.bjCfg.rCutoff)
  let beta = clamp(float64(c.bjCfg.betaRadMax), 0.0, 1.0)
  for i in startI ..< endI:
    var fx = 0.0; var fy = 0.0; var fz = 0.0
    var dpSum = 0.0
    let pi = c.pos[i]; let ri = c.r[i]; let vi = c.vDot[i]
    for j in 0 ..< c.n:
      if j == i: continue
      let f = evalSecondaryBjerknesTransientPair(c.bjCfg, pi, c.pos[j], ri, c.r[j], vi, c.vDot[j])
      fx += float64(f.x); fy += float64(f.y); fz += float64(f.z)
      if c.bjCfg.radialCoupling:
        let dx = float64(c.pos[j].x) - float64(pi.x)
        let dy = float64(c.pos[j].y) - float64(pi.y)
        let dz = float64(c.pos[j].z) - float64(pi.z)
        let d2 = dx * dx + dy * dy + dz * dz
        if rCut <= 0.0 or d2 <= rCut * rCut:
          let soft = max(float64(c.bjCfg.cSoft) * (float64(ri) + float64(c.r[j])), float64(c.bjCfg.dMin))
          let dEff = sqrt(d2 + soft * soft)
          dpSum += float64(c.sMean[j]) / dEff
    c.fOut[i] = vec3(T(fx), T(fy), T(fz))
    let lim = beta * max(float64(c.pLoc[i]), 0.0)
    c.dpRadOut[i] = T(clamp(dpSum, -lim, lim))

# ============================================================================
# End-to-End Combined Verification Suite (float64 & float32)
# ============================================================================

proc runSuite[T: SomeFloat](label: string) =
  echo fmt"=== SLICE 35 COMBINED LIVE PREFLIGHT [{label}] ==="
  var allPass = true
  var masterH = initStateHasher()

  # --- FOUL-1: Porous soot deposit conductivity ---
  let fConst = defaultSootFoulingThermal[T](true)
  var fPor = defaultSootFoulingThermal[T](true)
  fPor.kind = sfkPorousEffective
  let kConst = evalSootDepositConductivity(fConst, T(600.0))
  let k300 = evalSootDepositConductivity(fPor, T(300.0))
  let k900 = evalSootDepositConductivity(fPor, T(900.0))
  let k1200 = evalSootDepositConductivity(fPor, T(1200.0))
  let foul1Ok = abs(float64(kConst) - 0.041) < 1e-6 and float64(k300) > 0.039 and float64(k300) < 0.042 and
                k300 < k900 and k900 < k1200
  if not foul1Ok: allPass = false
  echo fmt"  FOUL-1: kConst={float64(kConst):.5f}, kPor(300/900/1200K)={float64(k300):.5f}/{float64(k900):.5f}/{float64(k1200):.5f} -> {foul1Ok}"
  masterH.update(kConst); masterH.update(k300); masterH.update(k1200)

  # --- FOUL-2: Live rheology.evalRobinWallConductance + Series Fouling + Pure Cleary Trap A1 ---
  let aEff = T(0.01)
  let gBase = T(0.25)
  let gCleanRobin = evalRobinWallConductance(T(0.05), T(14.7), T(100.0), aEff, gBase)
  let gCleanCleary = evalRobinWallConductance(T(0.05), T(14.7), T(0.0), aEff, gBase)
  let gZeroFoul = evalFouledRobinWallConductance(gCleanRobin, aEff, T(0.0))
  let zeroExact = (gZeroFoul == gCleanRobin)
  let deltaCake = T(250e-6) # 250 um cake
  let rFoul = deltaCake / kConst
  let gFoulRobin = evalFouledRobinWallConductance(gCleanRobin, aEff, rFoul)
  let gFoulCleary = evalFouledRobinWallConductance(gCleanCleary, aEff, rFoul)
  let gExact = 1.0 / (1.0 / float64(gCleanRobin) + float64(rFoul) / float64(aEff))
  let relErrG = abs(float64(gFoulRobin) - gExact) / gExact
  let tW = T(350.0); let tG = T(900.0)
  let tS = evalFouledWallSurfaceTemp(tW, tG, gFoulRobin, aEff, rFoul)
  let qTot = float64(gFoulRobin) * (float64(tG) - float64(tW))
  let qCake = (float64(aEff) / float64(rFoul)) * (float64(tS) - float64(tW))
  let relFluxErr = abs(qTot - qCake) / max(abs(qTot), 1e-30)
  let tolG = when T is float64: 1e-13 else: 1e-6
  let foul2Ok = zeroExact and relErrG < tolG and relFluxErr < (when T is float64: 1e-12 else: 5e-6) and
                gFoulRobin < gCleanRobin and gFoulCleary < gCleanCleary and tS > tW and tS < tG
  if not foul2Ok: allPass = false
  echo fmt"  FOUL-2: zeroExact={zeroExact}, relErrG={relErrG:.3e}, relFlux={relFluxErr:.3e}, ClearyDrop={(1.0 - float64(gFoulCleary)/float64(gCleanCleary))*100.0:.2f}%, Ts={float64(tS):.2f}K -> {foul2Ok}"
  masterH.update(gFoulRobin); masterH.update(gFoulCleary); masterH.update(tS)

  # --- BURN-1: Arthur CO/CO2 + NSC/Arrhenius kinetics ---
  let br600 = evalArthurCoCo2Branching(600.0)
  let br1200 = evalArthurCoCo2Branching(1200.0)
  let massBalErr = abs((1.0 + br1200.nuO2) - (br1200.nuCo + br1200.nuCo2))
  let oxNsc = defaultWallSootOxidation[T](true)
  var oxArr = defaultWallSootOxidation[T](true); oxArr.mode = wsoArrhenius
  let rNsc600 = evalWallSootOxidationRate(oxNsc, T(600.0), T(0.10), T(0.45), br600)
  let rNsc1200 = evalWallSootOxidationRate(oxNsc, T(1200.0), T(0.10), T(0.30), br1200)
  let rArr1200 = evalWallSootOxidationRate(oxArr, T(1200.0), T(0.10), T(0.30), br1200)
  let burn1Ok = massBalErr < 1e-14 and br600.fCo < 0.1 and br1200.fCo > 0.9 and
                rNsc600 > T(0) and rNsc1200 > rNsc600 * T(1e4) and rArr1200 > T(0)
  if not burn1Ok: allPass = false
  echo fmt"  BURN-1: massBalErr={massBalErr:.3e}, fCO(600/1200)={br600.fCo:.4f}/{br1200.fCo:.4f}, NSC(1200)={float64(rNsc1200):.3e} -> {burn1Ok}"
  masterH.update(rNsc1200); masterH.update(rArr1200)

  # --- BURN-2: Stiff 2-Pass Parallel SPH Burn-Off (S == T1 == T4 == T8) ---
  const nfB = 64
  const nsB = 16
  var sbOff = newSeq[int32](nfB + 1)
  var sbIdx = newSeq[int32](nfB * 3)
  var sbW = newSeq[float64](nfB * 3)
  var curE = 0'i32
  for i in 0 ..< nfB:
    sbOff[i] = curE
    for k in 0 ..< 3:
      sbIdx[curE] = int32((i + k) mod nsB)
      sbW[curE] = 1.0 / float64(k + 1)
      inc curE
  sbOff[nfB] = curE

  proc runBurnCase(threads: int): tuple[h: uint64, relC, relO, relE: float64, posOk: bool] =
    var fMass = newSeq[T](nfB); var fRho = newSeq[T](nfB); var fTemp = newSeq[T](nfB)
    var fYO2 = newSeq[T](nfB); var fCo = newSeq[T](nfB); var fCo2 = newSeq[T](nfB); var fQ = newSeq[T](nfB)
    var wFoul = newSeq[T](nsB); var wTemp = newSeq[T](nsB); var wArea = newSeq[T](nsB)
    var wWsum = newSeq[float64](nsB); var wYO2 = newSeq[float64](nsB); var wRho = newSeq[float64](nsB)
    var wMO2 = newSeq[float64](nsB); var wDmReq = newSeq[float64](nsB)
    var wNuO2 = newSeq[float64](nsB); var wNuCo = newSeq[float64](nsB); var wNuCo2 = newSeq[float64](nsB); var wDh = newSeq[float64](nsB)
    var fPhi = newSeq[float64](nfB)
    for i in 0 ..< nfB:
      fMass[i] = T(2.0e-5); fRho[i] = T(0.32); fTemp[i] = T(1150.0)
      fYO2[i] = T(0.08 + 0.02 * float64(i mod 4))
    for b in 0 ..< nsB:
      wFoul[b] = T(2.0e-9); wTemp[b] = T(1100.0 + 10.0 * float64(b mod 5)); wArea[b] = T(1.0e-3)
    var c0 = 0.0; var o0 = 0.0
    for b in 0 ..< nsB: c0 += 1800.0 * float64(wFoul[b])
    for i in 0 ..< nfB: o0 += float64(fMass[i]) * float64(fYO2[i])
    var ctx = BurnOffFluidWallCtx[T](
      nf: nfB, ns: nsB, dt64: 10.0, # 100x stiff dt!
      oxCfg: defaultWallSootOxidation[T](true),
      sbOff: cast[ptr UncheckedArray[int32]](addr sbOff[0]),
      sbIdx: cast[ptr UncheckedArray[int32]](addr sbIdx[0]),
      sbW: cast[ptr UncheckedArray[float64]](addr sbW[0]),
      fMass: cast[ptr UncheckedArray[T]](addr fMass[0]),
      fRho: cast[ptr UncheckedArray[T]](addr fRho[0]),
      fTemp: cast[ptr UncheckedArray[T]](addr fTemp[0]),
      fYO2: cast[ptr UncheckedArray[T]](addr fYO2[0]),
      fCo: cast[ptr UncheckedArray[T]](addr fCo[0]),
      fCo2: cast[ptr UncheckedArray[T]](addr fCo2[0]),
      fCombHeatJ: cast[ptr UncheckedArray[T]](addr fQ[0]),
      wFoulVol: cast[ptr UncheckedArray[T]](addr wFoul[0]),
      wTemp: cast[ptr UncheckedArray[T]](addr wTemp[0]),
      wArea: cast[ptr UncheckedArray[T]](addr wArea[0]),
      wWsum: cast[ptr UncheckedArray[float64]](addr wWsum[0]),
      wYO2: cast[ptr UncheckedArray[float64]](addr wYO2[0]),
      wRho: cast[ptr UncheckedArray[float64]](addr wRho[0]),
      wMO2Avail: cast[ptr UncheckedArray[float64]](addr wMO2[0]),
      wDmReq: cast[ptr UncheckedArray[float64]](addr wDmReq[0]),
      wNuO2: cast[ptr UncheckedArray[float64]](addr wNuO2[0]),
      wNuCo: cast[ptr UncheckedArray[float64]](addr wNuCo[0]),
      wNuCo2: cast[ptr UncheckedArray[float64]](addr wNuCo2[0]),
      wDhOx: cast[ptr UncheckedArray[float64]](addr wDh[0]),
      fPhi: cast[ptr UncheckedArray[float64]](addr fPhi[0]),
    )
    if threads == 0:
      runBurnOffStep(ctx, nil)
    else:
      var pool = initForkJoinPool(threads)
      runBurnOffStep(ctx, addr pool)
      pool.shutdown()
    var c1 = 0.0; var o1 = 0.0; var qTotJ = 0.0; var qExpJ = 0.0; var posOk = true
    for b in 0 ..< nsB:
      if wFoul[b] < T(0): posOk = false
      c1 += 1800.0 * float64(wFoul[b])
    for i in 0 ..< nfB:
      if fYO2[i] < T(0): posOk = false
      let mi = float64(fMass[i])
      c1 += mi * (float64(fCo[i]) * (MolMassC / MolMassCOKg) + float64(fCo2[i]) * (MolMassC / MolMassCO2Kg))
      o1 += mi * (float64(fYO2[i]) + float64(fCo[i]) * (15.9994e-3 / MolMassCOKg) + float64(fCo2[i]) * (MolMassO2Kg / MolMassCO2Kg))
      qTotJ += float64(fQ[i])
      qExpJ += mi * (float64(fCo[i]) * (MolMassC / MolMassCOKg) * DhCtoCO + float64(fCo2[i]) * (MolMassC / MolMassCO2Kg) * DhCtoCO2)
    var h = initStateHasher()
    for b in 0 ..< nsB: h.update(wFoul[b])
    for i in 0 ..< nfB: h.update(fYO2[i]); h.update(fCo[i]); h.update(fCo2[i]); h.update(fQ[i])
    (h.finish(), abs(c1 - c0) / max(c0, 1e-30), abs(o1 - o0) / max(o0, 1e-30), abs(qTotJ - qExpJ) / max(qExpJ, 1e-30), posOk)

  let bS = runBurnCase(0); let b1 = runBurnCase(1); let b4 = runBurnCase(4); let b8 = runBurnCase(8)
  let tolCons = when T is float64: 1e-13 else: 1e-5
  let burn2Ok = bS.posOk and bS.relC < tolCons and bS.relO < tolCons and bS.relE < tolCons and
                bS.h == b1.h and bS.h == b4.h and bS.h == b8.h
  if not burn2Ok: allPass = false
  echo fmt"  BURN-2: relC/O/E={bS.relC:.2e}/{bS.relO:.2e}/{bS.relE:.2e}, S==T1==T4==T8={bS.h == b1.h and bS.h == b4.h and bS.h == b8.h} -> {burn2Ok}"
  masterH.updateUint64(bS.h)

  # --- OPT-REGEN-1: Live DynamicRadiativeEnclosure clean -> fouled -> burned-off clean restoration ---
  var p0 = initQuadPatch[T](T(0.5), T(0.5), T(0.25), Transform[T](translation: vec3(T(0), T(0), T(0)), rotation: identityQuat[T]()))
  p0.specularReflectivity = T(0.75)
  var p1 = initQuadPatch[T](T(0.5), T(0.5), T(0.25), Transform[T](translation: vec3(T(0), T(0), T(0.5)), rotation: quat(T(1), T(0), T(0), T(0))))
  p1.specularReflectivity = T(0.75)
  var enc = initDynamicRadiativeEnclosure[T]([p0, p1], closedEnclosure = false, raysPerPatch = 128)
  enc.patches[0].sootFoulOptics = defaultSootFoulingOptics[T]()
  enc.patches[1].sootFoulOptics = defaultSootFoulingOptics[T]()
  discard refreshDynamicRadiativeEnclosure(enc)
  let cleanW01 = float64(enc.wMat[1])
  let cleanRebuilds = enc.refreshCount
  # Foul patch 0 with 50 um soot
  enc.patches[0].sootFoulThickness = T(50e-6)
  discard refreshDynamicRadiativeEnclosure(enc)
  let fouledW01 = float64(enc.wMat[1])
  let fouledRebuilds = enc.refreshCount
  # Burn off patch 0 completely back to 0
  enc.patches[0].sootFoulThickness = T(0.0)
  discard refreshDynamicRadiativeEnclosure(enc)
  let regenW01 = float64(enc.wMat[1])
  let regenRebuilds = enc.refreshCount
  let regenErr = abs(regenW01 - cleanW01) / max(abs(cleanW01), 1e-12)
  let optRegenOk = fouledRebuilds == cleanRebuilds + 1 and regenRebuilds == fouledRebuilds + 1 and
                   fouledW01 != cleanW01 and regenErr < (when T is float64: 1e-12 else: 1e-5)
  if not optRegenOk: allPass = false
  echo fmt"  OPT-REGEN-1: W01 clean={cleanW01:.5f} -> fouled={fouledW01:.5f} -> regen={regenW01:.5f} (err={regenErr:.2e}, rebuilds={cleanRebuilds}->{fouledRebuilds}->{regenRebuilds}) -> {optRegenOk}"
  masterH.update(T(regenW01))

  # --- DISP-1 & DISP-2: Prosperetti Phi + Wood's Law + Commander-Prosperetti Stop-Band ---
  let cloudCfg = defaultBubbleCloudWater[T](true)
  let (phiIsoRe, phiIsoImW) = evalProsperettiPhi(1e-2, 1e-4, 1.4, 2.1e-5)
  let (phiAdiRe, _) = evalProsperettiPhi(1e12, 1e-4, 1.4, 2.1e-5)
  let bThExact = (0.4 * 101325.0) / (10.0 * 1.4 * 998.2 * 2.1e-5)
  let bThNum = (101325.0 / (2.0 * 998.2 * 1e-8)) * phiIsoImW
  let bThErr = abs(bThNum - bThExact) / bThExact
  let dispClean = evalBubbleCloudDispersion(cloudCfg, T(0.0), T(1e-4), T(2.0 * PI * 20000.0))
  let dispWood = evalBubbleCloudDispersion(cloudCfg, T(0.01), T(1e-4), T(1e-2))
  # Exact Wood's law at isothermal limit
  let pG0 = 101325.0 + 2.0 * 0.0728 / 1e-4 - 2338.0
  let kG = pG0 - (2.0 * 0.0728) / (3.0 * 1e-4)
  let rhoM = 0.99 * 998.2 + 0.01 * 1.2
  let cWoodExact = 1.0 / sqrt(rhoM * (0.99 / (998.2 * 1482.0 * 1482.0) + 0.01 / kG))
  let woodErr = abs(float64(dispWood.cPhase) - cWoodExact) / cWoodExact
  # Stop-band passive check
  let dispStop = evalBubbleCloudDispersion(cloudCfg, T(0.005), T(1e-4), T(2.0 * PI * 60000.0))
  let dispOk = abs(phiIsoRe / 3.0 - 1.0) < 1e-10 and abs(phiAdiRe / 3.0 - 1.4) < 1e-3 and bThErr < 1e-6 and
               dispClean.cPhase == cloudCfg.cL and dispClean.alphaAtt == T(0) and
               woodErr < (when T is float64: 1e-10 else: 1e-5) and
               float64(dispStop.cPhase) > float64(cloudCfg.cL) and float64(dispStop.alphaAtt) > 0.0
  if not dispOk: allPass = false
  echo fmt"  DISP-1/2: bThErr={bThErr:.2e}, woodErr={woodErr:.2e} (cWood={float64(dispWood.cPhase):.2f} m/s), stopBand cPh={float64(dispStop.cPhase):.1f} m/s, att={float64(dispStop.alphaAtt)*8.68589:.1f} dB/m -> {dispOk}"
  masterH.update(dispWood.cPhase); masterH.update(dispStop.cPhase); masterH.update(dispStop.alphaAtt)

  # --- ACOUSTIC-1: Live AcousticProbe3D + 3D Amanatides-Woo DDA Slab ---
  var grid = initAcousticVoxelGrid[T](10, 4, 4, vec3(T(0.0), T(-0.2), T(-0.2)), vec3(T(1.0), T(0.2), T(0.2)))
  let srcP = vec3(T(0.0), T(0.0), T(0.0))
  let prP = vec3(T(1.0), T(0.0), T(0.0))
  let omegaTest = T(2.0 * PI * 10000.0)
  # Clean grid check against live depositMonopoleEvent
  var prLive = initAcousticProbe3D[T](prP, dtBin = 1e-5, capPow2 = 512)
  var prAttClean = initAcousticProbe3D[T](prP, dtBin = 1e-5, capPow2 = 512)
  let (tau0, tr0, z0) = ddaAcousticPath(grid, cloudCfg, srcP, prP, omegaTest)
  depositMonopoleEvent(prLive, srcP, 0.0, float64(cloudCfg.cL), float64(cloudCfg.rhoL), 1e-3, 1e-2, 50.0)
  depositAttenuatedMonopoleEvent(prAttClean, srcP, 0.0, tau0, tr0, z0, 1e-3, 1e-2, 50.0)
  let mLive = computeProbeMetrics(prLive, 512)
  let mAttClean = computeProbeMetrics(prAttClean, 512)
  let cleanSelErr = abs(mAttClean.selDb - mLive.selDb)
  # Populate 0.2 m bubbly slab at x in [0.4, 0.6) -> ix in {4, 5}
  for iz in 0 ..< 4:
    for iy in 0 ..< 4:
      for ix in 4 .. 5:
        let cid = (iz * 4 + iy) * 10 + ix
        grid.alphaV[cid] = T(0.005)
        grid.r0Mean[cid] = T(1e-4)
  let (tauSlab, trSlab, zSlab) = ddaAcousticPath(grid, cloudCfg, srcP, prP, omegaTest)
  let dispSlab = evalBubbleCloudDispersion(cloudCfg, T(0.005), T(1e-4), omegaTest)
  let tauExact = 0.8 / float64(cloudCfg.cL) + 0.2 / float64(dispSlab.cPhase)
  let trExact = exp(-float64(dispSlab.alphaAtt) * 0.2)
  let tauErr = abs(tauSlab - tauExact) / tauExact
  let trErr = abs(trSlab - trExact) / trExact
  var prAttSlab = initAcousticProbe3D[T](prP, dtBin = 1e-5, capPow2 = 512)
  depositAttenuatedMonopoleEvent(prAttSlab, srcP, 0.0, tauSlab, trSlab, zSlab, 1e-3, 1e-2, 50.0)
  let mAttSlab = computeProbeMetrics(prAttSlab, 512)
  let selDropMeas = mAttSlab.selDb - mLive.selDb
  let selDropExact = -20.0 * log10(E) * float64(dispSlab.alphaAtt) * 0.2
  let selDropErr = abs(selDropMeas - selDropExact)
  let acOk = cleanSelErr < 1e-12 and tauErr < (when T is float64: 1e-12 else: 1e-5) and
             trErr < (when T is float64: 1e-12 else: 5e-6) and selDropErr < (when T is float64: 1e-10 else: 1e-4)
  if not acOk: allPass = false
  echo fmt"  ACOUSTIC-1: cleanSelErr={cleanSelErr:.2e}, tauErr={tauErr:.2e}, trErr={trErr:.2e}, selDrop={selDropMeas:.4f} dB (exact {selDropExact:.4f}) -> {acOk}"
  masterH.update(tauSlab); masterH.update(trSlab); masterH.update(mAttSlab.selDb)

  # --- BJERK-1: Harmonic Sign Flip + Parallel 64-Bubble Momentum Conservation + Live RK4 Radial Focusing ---
  let bjCfg = defaultBjerknesWater[T](true)
  let pA = vec3(T(0), T(0), T(0)); let pB = vec3(T(5e-3), T(0), T(0))
  let fLow = evalSecondaryBjerknesHarmonicPair(cloudCfg, bjCfg, pA, pB, T(50e-6), T(150e-6), T(5e4), T(2.0 * PI * 10000.0))
  let fMid = evalSecondaryBjerknesHarmonicPair(cloudCfg, bjCfg, pA, pB, T(50e-6), T(150e-6), T(5e4), T(2.0 * PI * 35000.0))
  let fHi  = evalSecondaryBjerknesHarmonicPair(cloudCfg, bjCfg, pA, pB, T(50e-6), T(150e-6), T(5e4), T(2.0 * PI * 100000.0))
  let flipOk = fLow.x > T(0) and fMid.x < T(0) and fHi.x > T(0)

  const nBub = 64
  var bPos = newSeq[Vec3[T]](nBub); var bR = newSeq[T](nBub); var bVDot = newSeq[T](nBub)
  var bSMean = newSeq[T](nBub); var bPLoc = newSeq[T](nBub)
  for k in 0 ..< nBub:
    let ix = k mod 4; let iy = (k div 4) mod 4; let iz = k div 16
    bPos[k] = vec3(T(float64(ix) * 4e-3), T(float64(iy) * 4e-3), T(float64(iz) * 4e-3))
    bR[k] = T(100e-6 + 10e-6 * float64(k mod 5))
    bVDot[k] = T(if (k mod 3) == 0: -2e-7 else: 1.5e-7)
    bSMean[k] = T(5.0)
    bPLoc[k] = T(101325.0)

  proc runBjerknes(threads: int): tuple[h: uint64, linErr, angErr: float64, centerDp: float64] =
    var fOut = newSeq[Vec3[T]](nBub); var dpOut = newSeq[T](nBub)
    var ctx = BjerknesGatherCtx[T](
      n: nBub, bjCfg: bjCfg,
      pos: cast[ptr UncheckedArray[Vec3[T]]](addr bPos[0]),
      r: cast[ptr UncheckedArray[T]](addr bR[0]),
      vDot: cast[ptr UncheckedArray[T]](addr bVDot[0]),
      sMean: cast[ptr UncheckedArray[T]](addr bSMean[0]),
      pLoc: cast[ptr UncheckedArray[T]](addr bPLoc[0]),
      fOut: cast[ptr UncheckedArray[Vec3[T]]](addr fOut[0]),
      dpRadOut: cast[ptr UncheckedArray[T]](addr dpOut[0]),
    )
    if threads == 0:
      bjerknesGatherWorker[T](0, nBub, addr ctx)
    else:
      var pool = initForkJoinPool(threads)
      pool.parallelFor(nBub, 8, bjerknesGatherWorker[T], addr ctx)
      pool.shutdown()
    var sumFx = 0.0; var sumFy = 0.0; var sumFz = 0.0; var maxF = 0.0
    var sumTx = 0.0; var sumTy = 0.0; var sumTz = 0.0; var maxT = 0.0
    var h = initStateHasher()
    for k in 0 ..< nBub:
      let f = fOut[k]; let p = bPos[k]
      sumFx += float64(f.x); sumFy += float64(f.y); sumFz += float64(f.z)
      let fm = sqrt(float64(f.x)*float64(f.x) + float64(f.y)*float64(f.y) + float64(f.z)*float64(f.z))
      if fm > maxF: maxF = fm
      let tx = float64(p.y)*float64(f.z) - float64(p.z)*float64(f.y)
      let ty = float64(p.z)*float64(f.x) - float64(p.x)*float64(f.z)
      let tz = float64(p.x)*float64(f.y) - float64(p.y)*float64(f.x)
      sumTx += tx; sumTy += ty; sumTz += tz
      let tm = sqrt(tx*tx + ty*ty + tz*tz)
      if tm > maxT: maxT = tm
      h.update(f.x); h.update(f.y); h.update(f.z); h.update(dpOut[k])
    let linE = sqrt(sumFx*sumFx + sumFy*sumFy + sumFz*sumFz) / max(maxF, 1e-30)
    let angE = sqrt(sumTx*sumTx + sumTy*sumTy + sumTz*sumTz) / max(maxT, 1e-30)
    (h.finish(), linE, angE, float64(dpOut[21]))

  let bjS = runBjerknes(0); let bj1 = runBjerknes(1); let bj4 = runBjerknes(4); let bj8 = runBjerknes(8)
  # Verify live rheology.stepBubbleAdaptiveRk4 reacts to positive centerDp focusing
  var cavCfg = defaultCavitationWater[T](); cavCfg.enabled = true
  let bSt = BubbleState[T](r: T(100e-6), rDot: T(0.0), r0: T(100e-6), pGas0: T(101325.0))
  let rFree = stepBubbleAdaptiveRk4(cavCfg, bSt, T(101325.0), T(2338.0), T(5e-6))
  let rFocus = stepBubbleAdaptiveRk4(cavCfg, bSt, T(101325.0 + bjS.centerDp), T(2338.0), T(5e-6))
  let tolMom = when T is float64: 1e-14 else: 1e-5
  let bjerkOk = flipOk and bjS.linErr < tolMom and bjS.angErr < tolMom and
                bjS.h == bj1.h and bjS.h == bj4.h and bjS.h == bj8.h and
                bjS.centerDp > 0.0 and bjS.centerDp <= 0.5 * 101325.0 and
                rFocus.state.r < rFree.state.r
  if not bjerkOk: allPass = false
  echo fmt"  BJERK-1: flip={flipOk}, linErr={bjS.linErr:.2e}, angErr={bjS.angErr:.2e}, S==T1==T4==T8={bjS.h == bj1.h and bjS.h == bj4.h and bjS.h == bj8.h}, dpCenter={bjS.centerDp:.1f}Pa, R_focus<R_free={rFocus.state.r < rFree.state.r} -> {bjerkOk}"
  masterH.updateUint64(bjS.h); masterH.update(rFocus.state.r)

  # --- ALLOC-1: Zero steady-state heap allocations over 500 combined Part A + Part B iterations ---
  var fOutA = newSeq[Vec3[T]](nBub); var dpOutA = newSeq[T](nBub)
  var bjCtxA = BjerknesGatherCtx[T](
    n: nBub, bjCfg: bjCfg,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr bPos[0]),
    r: cast[ptr UncheckedArray[T]](addr bR[0]),
    vDot: cast[ptr UncheckedArray[T]](addr bVDot[0]),
    sMean: cast[ptr UncheckedArray[T]](addr bSMean[0]),
    pLoc: cast[ptr UncheckedArray[T]](addr bPLoc[0]),
    fOut: cast[ptr UncheckedArray[Vec3[T]]](addr fOutA[0]),
    dpRadOut: cast[ptr UncheckedArray[T]](addr dpOutA[0]),
  )
  # Warm up once
  discard ddaAcousticPath(grid, cloudCfg, srcP, prP, omegaTest)
  bjerknesGatherWorker[T](0, nBub, addr bjCtxA)
  let memBefore = getOccupiedMem()
  var accSink = 0.0
  for iter in 0 ..< 500:
    let kS = evalSootDepositConductivity(fPor, T(900.0))
    let gF = evalFouledRobinWallConductance(gCleanRobin, aEff, T(200e-6) / kS)
    let br = evalArthurCoCo2Branching(1100.0)
    let mOx = evalWallSootOxidationRate(oxNsc, T(1100.0), T(0.10), T(0.32), br)
    let (tauI, trI, zI) = ddaAcousticPath(grid, cloudCfg, srcP, prP, omegaTest)
    depositAttenuatedMonopoleEvent(prAttSlab, srcP, 0.0, tauI, trI, zI, 1e-4, 1e-4, 1.0)
    bjerknesGatherWorker[T](0, nBub, addr bjCtxA)
    accSink += float64(gF) + float64(mOx) + float64(dpOutA[0])
  let memAfter = getOccupiedMem()
  let memDelta = memAfter - memBefore
  let allocOk = memDelta == 0 and accSink > 0.0
  if not allocOk: allPass = false
  echo fmt"  ALLOC-1: 500 steady-state combined iters mem={memBefore} -> {memAfter} B (delta={memDelta} B) -> {allocOk}"

  let finalHash = masterH.finish()
  echo fmt"  DET-1 [{label}]: hash=0x{finalHash:016x} ALL_PASS={allPass}"
  if not allPass:
    quit(1)

runSuite[float64]("float64")
runSuite[float32]("float32")
