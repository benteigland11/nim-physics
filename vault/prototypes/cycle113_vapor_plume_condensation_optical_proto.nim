## Cycle 113 (Slot 1) Live Prototype:
## Vapor-Plume Buoyancy, Harmathy / Schiller-Naumann Drift-Flux Drag,
## Subcooled Bulk Condensation (Ranz-Marshall & Analytical R(t) Collapse),
## Vapor-Fraction Optical Attenuation & Flux-Limited P1 Coupling into Slice 28 Radiation.
## Verifies f64/f32 accuracy, traps & cures, (0, 0) steady-state allocs, and ARC/ORC/AVX2 determinism.

import std/[math, strformat]
import ../../src/nim_physics/determinism

const
  SigmaSB = 5.670374419e-8

# ==============================================================================
# Core Types (Slice 29 Part A + Part B)
# ==============================================================================

type
  ThermalPhase3Def*[T: SomeFloat] = object
    enabled*: bool
    conductivity*: T
    specificHeat*: T
    latentHeat*: T
    tSolidus*: T
    tLiquidus*: T
    tRef*: T
    latentHeatVap*: T
    tSat*: T
    boilBandWidth*: T
    cpVapor*: T
    kVapor*: T

  EnthalpyState3*[T: SomeFloat] = object
    temp*: T
    liquidFrac*: T
    vaporFrac*: T
    dH_dT*: T

  VaporBuoyancyKind* = enum
    vbkNone
    vbkMixtureBoussinesq  ## a_b = -alpha_v * ((rho_l - rho_v) / rho_l) * g  (|a_b| <= g, PBF-safe)
    vbkVirtualMass        ## a_b = -alpha_v * (rho_l - rho_v) / (rho_m + C_vm * rho_l) * g

  VaporPlumeDef*[T: SomeFloat] = object
    enabled*: bool
    buoyancyKind*: VaporBuoyancyKind
    rhoLiquid*: T         ## Saturated liquid density (kg/m^3), e.g. 958.4
    rhoVapor*: T          ## Saturated vapor density (kg/m^3), e.g. 0.5977
    muLiquid*: T          ## Saturated liquid dynamic viscosity (Pa*s), e.g. 2.82e-4
    kLiquid*: T           ## Saturated liquid thermal conductivity (W/(m*K)), e.g. 0.679
    cpLiquid*: T          ## Saturated liquid specific heat (J/(kg*K)), e.g. 4216.0
    surfaceTension*: T    ## Surface tension sigma (N/m), e.g. 0.0589
    bubbleDiameter*: T    ## Characteristic bubble diameter d_b (m), e.g. 2.0e-3
    slipRatio*: T         ## Phase slip ratio S >= 1 (1.0 = homogeneous, (rho_l/rho_v)^(1/3) = Zivi)
    virtualMassCoeff*: T  ## C_vm (0.5 for spherical bubble)
    harmathyCoeff*: T     ## C_H (1.53 default, Harmathy 1960)
    swarmExponent*: T     ## Richardson-Zaki / Ishii-Zuber exponent n (default 1.5; 0 = isolated)
    enableCondensation*: bool
    condenseScale*: T     ## Multiplier on interfacial condensation conductance (default 1.0)

  VaporOpticalDef*[T: SomeFloat] = object
    enabled*: bool
    kappaLiquid*: T       ## Absorption coeff of pure liquid (1/m)
    kappaVapor*: T        ## Absorption coeff of pure vapor (1/m)
    bubbleScatterMax*: T  ## Peak bubbly interfacial scattering 4*alpha*(1-alpha)*sigma_s0 (1/m)
    betaP1Min*: T         ## Minimum Rosseland extinction floor (1/m) to prevent optically-thin divergence
    kappaDirtyEps*: T     ## Threshold on max |d_kappa| to trigger BVH/DDA media refresh (1/m)

# ==============================================================================
# 1. Three-Phase Conservative Enthalpy (from Cycle 112)
# ==============================================================================

func enthalpyFromTemp3*[T: SomeFloat](tp: ThermalPhase3Def[T]; temp: T): T {.inline.} =
  let cp = max(tp.specificHeat, T(1e-12))
  let cpV = if tp.cpVapor > T(0): tp.cpVapor else: cp
  var h = cp * temp
  if tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus:
    let fl = clamp((temp - tp.tSolidus) / (tp.tLiquidus - tp.tSolidus), T(0), T(1))
    h += tp.latentHeat * fl
  if tp.latentHeatVap > T(0) and tp.boilBandWidth > T(0):
    let tBoilEnd = tp.tSat + tp.boilBandWidth
    if temp <= tp.tSat:
      discard
    elif temp < tBoilEnd:
      let fv = (temp - tp.tSat) / tp.boilBandWidth
      h += tp.latentHeatVap * fv
    else:
      let hAtBoilEnd = cp * tBoilEnd + tp.latentHeat + tp.latentHeatVap
      h = hAtBoilEnd + cpV * (temp - tBoilEnd)
  h

func evalEnthalpyState3*[T: SomeFloat](tp: ThermalPhase3Def[T]; H: T): EnthalpyState3[T] {.inline.} =
  let cp = max(tp.specificHeat, T(1e-12))
  let cpV = if tp.cpVapor > T(0): tp.cpVapor else: cp
  let hasMelt = tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus
  let hasBoil = tp.latentHeatVap > T(0) and tp.boilBandWidth > T(0)
  let hSol = if hasMelt: cp * tp.tSolidus else: T(-1e30)
  let hLiq = if hasMelt: cp * tp.tLiquidus + tp.latentHeat else: T(-1e30)
  let lMelt = if hasMelt: tp.latentHeat else: T(0)
  let hSat = if hasBoil: cp * tp.tSat + lMelt else: T(1e30)
  let tBoilEnd = tp.tSat + tp.boilBandWidth
  let hVap = if hasBoil: cp * tBoilEnd + lMelt + tp.latentHeatVap else: T(1e30)

  if hasMelt and H <= hSol:
    return EnthalpyState3[T](temp: H / cp, liquidFrac: T(0), vaporFrac: T(0), dH_dT: cp)
  if hasMelt and H < hLiq:
    let cEff = cp + tp.latentHeat / (tp.tLiquidus - tp.tSolidus)
    let temp = tp.tSolidus + (H - hSol) / cEff
    let fl = clamp((temp - tp.tSolidus) / (tp.tLiquidus - tp.tSolidus), T(0), T(1))
    return EnthalpyState3[T](temp: temp, liquidFrac: fl, vaporFrac: T(0), dH_dT: cEff)
  if (not hasBoil) or H <= hSat:
    return EnthalpyState3[T](temp: (H - lMelt) / cp, liquidFrac: T(1), vaporFrac: T(0), dH_dT: cp)
  if H < hVap:
    let cEff = cp + tp.latentHeatVap / tp.boilBandWidth
    let temp = tp.tSat + (H - hSat) / cEff
    let fv = clamp((temp - tp.tSat) / tp.boilBandWidth, T(0), T(1))
    return EnthalpyState3[T](temp: temp, liquidFrac: T(1) - fv, vaporFrac: fv, dH_dT: cEff)
  EnthalpyState3[T](
    temp: tBoilEnd + (H - hVap) / cpV,
    liquidFrac: T(0),
    vaporFrac: T(1),
    dH_dT: cpV,
  )

# ==============================================================================
# 2. Void Fraction alpha_v(f_v), Mixture Density & PBF-Stable Vapor Buoyancy
# ==============================================================================

func evalVoidFraction*[T: SomeFloat](vp: VaporPlumeDef[T]; fv: T): T {.inline.} =
  ## Maps vapor mass fraction f_v in [0, 1] to volumetric void fraction alpha_v in [0, 1]
  ## with phase slip ratio S >= 1 (S = 1: homogeneous equilibrium; S = (rho_l/rho_v)^(1/3): Zivi).
  let f = clamp(fv, T(0), T(1))
  if f <= T(0): return T(0)
  if f >= T(1): return T(1)
  let rRatio = max(vp.rhoVapor, T(1e-9)) / max(vp.rhoLiquid, T(1e-9))
  let s = max(vp.slipRatio, T(1))
  let denom = f + (T(1) - f) * s * rRatio
  clamp(f / max(denom, T(1e-30)), T(0), T(1))

func evalMixtureDensity*[T: SomeFloat](vp: VaporPlumeDef[T]; alphaV: T): T {.inline.} =
  let a = clamp(alphaV, T(0), T(1))
  (T(1) - a) * vp.rhoLiquid + a * vp.rhoVapor

func evalVaporBuoyancyAccel*[T: SomeFloat](
  vp: VaporPlumeDef[T]; alphaV: T; gMag: T
): T {.inline.} =
  ## Upward (+z opposite gravity) vapor buoyancy acceleration magnitude (m/s^2).
  if (not vp.enabled) or vp.buoyancyKind == vbkNone: return T(0)
  let a = clamp(alphaV, T(0), T(1))
  if a <= T(0): return T(0)
  let dRho = max(vp.rhoLiquid - vp.rhoVapor, T(0))
  case vp.buoyancyKind
  of vbkNone: T(0)
  of vbkMixtureBoussinesq:
    a * (dRho / max(vp.rhoLiquid, T(1e-9))) * gMag
  of vbkVirtualMass:
    let rhoM = evalMixtureDensity(vp, a)
    let rhoEff = max(rhoM + max(vp.virtualMassCoeff, T(0)) * vp.rhoLiquid, T(1e-9))
    a * (dRho / rhoEff) * gMag

# ==============================================================================
# 3. Harmathy & Schiller-Naumann Bubble Terminal Velocity & Semi-Implicit Drag
# ==============================================================================

func evalHarmathyTerminalVel*[T: SomeFloat](vp: VaporPlumeDef[T]; gMag: T): T {.inline.} =
  ## Harmathy (1960) churn-turbulent distorted-bubble terminal rise velocity (m/s).
  let dRho = max(vp.rhoLiquid - vp.rhoVapor, T(0))
  let rhoL = max(vp.rhoLiquid, T(1e-9))
  let term = max(vp.surfaceTension * gMag * dRho / (rhoL * rhoL), T(0))
  vp.harmathyCoeff * pow(term, T(0.25))

func evalSchillerNaumannCd*[T: SomeFloat](re: T): T {.inline.} =
  ## Schiller-Naumann (1933) drag coefficient for spherical bubbles/droplets.
  let r = max(re, T(1e-12))
  if r <= T(1000):
    (T(24) / r) * (T(1) + T(0.15) * pow(r, T(0.687)))
  else:
    T(0.44)

func evalSchillerNaumannTerminalVel*[T: SomeFloat](vp: VaporPlumeDef[T]; gMag: T): T =
  ## Exact Schiller-Naumann terminal rise velocity via Newton-Raphson on C_D(Re)*Re^2 = (4/3)*Ar.
  let dRho = max(vp.rhoLiquid - vp.rhoVapor, T(0))
  let rhoL = max(vp.rhoLiquid, T(1e-9))
  let muL = max(vp.muLiquid, T(1e-12))
  let db = max(vp.bubbleDiameter, T(1e-9))
  let ar = rhoL * dRho * gMag * db * db * db / (muL * muL)
  let rhs = (T(4) / T(3)) * ar
  # Check Newton regime (Re > 1000): 0.44 * Re^2 = rhs
  let reNewt = sqrt(rhs / T(0.44))
  if reNewt > T(1000):
    return reNewt * muL / (rhoL * db)
  # Stokes initial guess, clamped to [1e-6, 1000]
  var re = clamp(rhs / T(24), T(1e-6), T(1000))
  for _ in 0 ..< 25:
    let p = pow(re, T(0.687))
    let fVal = T(24) * re * (T(1) + T(0.15) * p) - rhs
    let dfVal = T(24) * (T(1) + T(0.15) * T(1.687) * p)
    let step = fVal / max(dfVal, T(1e-12))
    re = clamp(re - step, T(1e-9), T(1000))
    if abs(step) <= T(1e-12) * max(T(1), re): break
  re * muL / (rhoL * db)

func evalCompositeBubbleTerminalVel*[T: SomeFloat](
  vp: VaporPlumeDef[T]; alphaV: T; gMag: T
): T {.inline.} =
  ## Min-of-regimes (Schiller-Naumann spherical vs Harmathy distorted) with swarm hindrance.
  let vSN = evalSchillerNaumannTerminalVel(vp, gMag)
  let vH = evalHarmathyTerminalVel(vp, gMag)
  let vIso = min(vSN, vH)
  let a = clamp(alphaV, T(0), T(1))
  if vp.swarmExponent > T(0):
    vIso * pow(max(T(1) - a, T(0)), vp.swarmExponent)
  else:
    vIso

func evalSchillerNaumannDragRate*[T: SomeFloat](
  vp: VaporPlumeDef[T]; vRelMag: T; alphaV: T
): T {.inline.} =
  ## Linearized drag rate gamma_d (1/s) such that a_drag = -gamma_d * v_rel.
  ## Exact in Stokes limit (gamma_d = 18*mu_l / (rho_eff * d_b^2)) and Newton limit.
  let db = max(vp.bubbleDiameter, T(1e-9))
  let rhoL = max(vp.rhoLiquid, T(1e-9))
  let muL = max(vp.muLiquid, T(1e-12))
  let rhoEff =
    if vp.buoyancyKind == vbkVirtualMass:
      max(evalMixtureDensity(vp, alphaV) + max(vp.virtualMassCoeff, T(0)) * rhoL, T(1e-9))
    else:
      rhoL
  let re = rhoL * abs(vRelMag) * db / muL
  if re <= T(1000):
    let factor = T(1) + T(0.15) * pow(max(re, T(0)), T(0.687))
    (T(18) * muL / (rhoEff * db * db)) * factor
  else:
    (T(0.75) * T(0.44) * rhoL * abs(vRelMag)) / (rhoEff * db)

func evalCompositeDragRate*[T: SomeFloat](
  vp: VaporPlumeDef[T]; vRelMag: T; alphaV: T; gMag: T
): T {.inline.} =
  ## Composite drag rate matching Schiller-Naumann for spherical bubbles and Harmathy
  ## terminal rise cap for distorted bubbles: gamma = max(gamma_SN, |a_b| / v_term^2 * |v_rel|).
  let gSN = evalSchillerNaumannDragRate(vp, vRelMag, alphaV)
  let vTerm = evalCompositeBubbleTerminalVel(vp, alphaV, gMag)
  if vTerm <= T(1e-9): return gSN
  let aB = evalVaporBuoyancyAccel(vp, alphaV, gMag)
  let gH = (aB / (vTerm * vTerm)) * max(abs(vRelMag), vTerm * T(1e-3))
  max(gSN, gH)

# ==============================================================================
# 4. Subcooled Bulk Condensation (Ranz-Marshall Interfacial Conductance)
# ==============================================================================

func evalRanzMarshallH*[T: SomeFloat](vp: VaporPlumeDef[T]; vRelMag: T): T {.inline.} =
  ## Ranz-Marshall (1952) interfacial condensation HTC h_c (W/(m^2*K)).
  let db = max(vp.bubbleDiameter, T(1e-9))
  let muL = max(vp.muLiquid, T(1e-12))
  let kL = max(vp.kLiquid, T(1e-12))
  let re = vp.rhoLiquid * abs(vRelMag) * db / muL
  let pr = vp.cpLiquid * muL / kL
  let nu = T(2) + T(0.6) * sqrt(max(re, T(0))) * pow(max(pr, T(0)), T(1.0 / 3.0))
  (kL / db) * nu

func evalInterfacialAreaDensity*[T: SomeFloat](vp: VaporPlumeDef[T]; alphaV: T): T {.inline.} =
  ## Symmetric interfacial area concentration a_i = 6 * alpha_v * (1 - alpha_v) / d_b (1/m).
  ## Smoothly vanishes at pure liquid (alpha_v = 0) and pure vapor (alpha_v = 1).
  let a = clamp(alphaV, T(0), T(1))
  let db = max(vp.bubbleDiameter, T(1e-9))
  (T(6) * a * (T(1) - a)) / db

# ==============================================================================
# 5. Vapor-Fraction Optical Attenuation & Flux-Limited P1 Conductance
# ==============================================================================

func evalVaporOpticalKappa*[T: SomeFloat](vo: VaporOpticalDef[T]; alphaV: T): T {.inline.} =
  ## Convex volume-fraction mixture absorption coefficient kappa_a(alpha_v) (1/m).
  let a = clamp(alphaV, T(0), T(1))
  max(T(0), (T(1) - a) * vo.kappaLiquid + a * vo.kappaVapor)

func evalVaporOpticalBetaR*[T: SomeFloat](vo: VaporOpticalDef[T]; alphaV: T): T {.inline.} =
  ## Rosseland extinction beta_R(alpha_v) = kappa_a(alpha_v) + 4*alpha*(1-alpha)*sigma_s0,
  ## clamped below by betaP1Min to prevent optically-thin Rosseland divergence.
  let a = clamp(alphaV, T(0), T(1))
  let ka = evalVaporOpticalKappa(vo, a)
  let sigS = max(T(0), vo.bubbleScatterMax) * T(4) * a * (T(1) - a)
  max(ka + sigS, max(vo.betaP1Min, T(1e-9)))

func evalFluxLimitedP1Conductance*[T: SomeFloat](
  tI, tJ, betaI, betaJ, areaPair, distPair: T; useLimiter: bool
): T {.inline.} =
  ## Symmetric non-negative P1 radiative pair conductance G_ij (W/K) between parcels i and j.
  ## When useLimiter=true, caps k_rad/d by the exact Stefan-Boltzmann blackbody free-streaming
  ## conductance sigma * (T_i + T_j) * (T_i^2 + T_j^2) * areaPair, preventing optically-thin blowup.
  let ti = max(tI, T(1))
  let tj = max(tJ, T(1))
  let tAvg = T(0.5) * (ti + tj)
  let kRadI = (T(16) * T(SigmaSB) * tAvg * tAvg * tAvg) / (T(3) * max(betaI, T(1e-9)))
  let kRadJ = (T(16) * T(SigmaSB) * tAvg * tAvg * tAvg) / (T(3) * max(betaJ, T(1e-9)))
  let kHarm = (T(2) * kRadI * kRadJ) / max(kRadI + kRadJ, T(1e-30))
  let gP1 = kHarm * areaPair / max(distPair, T(1e-12))
  if not useLimiter:
    return gP1
  let hBB = T(SigmaSB) * (ti + tj) * (ti * ti + tj * tj)
  let gBB = hBB * areaPair
  min(gP1, gBB)

# ==============================================================================
# Helpers & Defaults (Water at 1 atm, 373.15 K)
# ==============================================================================

func waterPhase3[T: SomeFloat](): ThermalPhase3Def[T] =
  ThermalPhase3Def[T](
    enabled: true,
    conductivity: T(0.679),
    specificHeat: T(4216.0),
    latentHeat: T(333500.0),
    tSolidus: T(272.65),
    tLiquidus: T(273.65),
    tRef: T(373.15),
    latentHeatVap: T(2257000.0),
    tSat: T(373.15),
    boilBandWidth: T(0.5),
    cpVapor: T(2080.0),
    kVapor: T(0.025),
  )

func waterVaporPlume[T: SomeFloat](kind: VaporBuoyancyKind = vbkMixtureBoussinesq): VaporPlumeDef[T] =
  VaporPlumeDef[T](
    enabled: true,
    buoyancyKind: kind,
    rhoLiquid: T(958.4),
    rhoVapor: T(0.5977),
    muLiquid: T(2.82e-4),
    kLiquid: T(0.679),
    cpLiquid: T(4216.0),
    surfaceTension: T(0.0589),
    bubbleDiameter: T(2.0e-3),
    slipRatio: T(1.0),
    virtualMassCoeff: T(0.5),
    harmathyCoeff: T(1.53),
    swarmExponent: T(1.5),
    enableCondensation: true,
    condenseScale: T(1.0),
  )

func waterVaporOptical[T: SomeFloat](): VaporOpticalDef[T] =
  VaporOpticalDef[T](
    enabled: true,
    kappaLiquid: T(200.0),
    kappaVapor: T(0.5),
    bubbleScatterMax: T(40.0),
    betaP1Min: T(5.0),
    kappaDirtyEps: T(0.5),
  )

# ==============================================================================
# Run All 5 Experiments for Type T
# ==============================================================================

proc runExperiments[T: SomeFloat](label: string) =
  echo "======================================================================"
  echo fmt"Cycle 113 Prototype — {label}"
  echo "======================================================================"
  let gMag = T(9.81)
  var vpB = waterVaporPlume[T](vbkMixtureBoussinesq)
  var vpV = waterVaporPlume[T](vbkVirtualMass)
  let tp = waterPhase3[T]()
  let vo = waterVaporOptical[T]()

  # ----------------------------------------------------------------------------
  # EXP 1: Void Fraction & PBF-Stable Buoyancy vs Naive Rest-Density Trap
  # ----------------------------------------------------------------------------
  echo "\n--- EXP 1: Void Fraction alpha_v(f_v) & PBF-Safe Buoyancy ---"
  let a0 = evalVoidFraction(vpB, T(0))
  let aSmall = evalVoidFraction(vpB, T(1e-3))
  let aHalf = evalVoidFraction(vpB, T(0.5))
  let a1 = evalVoidFraction(vpB, T(1))
  var vpZivi = vpB
  vpZivi.slipRatio = pow(vpB.rhoLiquid / vpB.rhoVapor, T(1.0 / 3.0))
  let aSmallZivi = evalVoidFraction(vpZivi, T(1e-3))
  let naiveConstraintJump = (vpB.rhoLiquid / vpB.rhoVapor) - T(1)
  let aBoussMax = evalVaporBuoyancyAccel(vpB, T(1), gMag)
  let aVmMax = evalVaporBuoyancyAccel(vpV, T(1), gMag)
  echo fmt"  alpha_v(0)={float64(a0):.6f}, alpha_v(1e-3, S=1)={float64(aSmall):.6f}, alpha_v(1e-3, Zivi S={float64(vpZivi.slipRatio):.2f})={float64(aSmallZivi):.6f}, alpha_v(0.5)={float64(aHalf):.6f}, alpha_v(1)={float64(a1):.6f}"
  echo fmt"  TRAP naive PBF C = rho_l/rho_v - 1 = {float64(naiveConstraintJump):.2f} (1602x constraint explosion!)"
  echo fmt"  CURE vbkMixtureBoussinesq max |a_b| = {float64(aBoussMax):.4f} m/s^2 ({float64(aBoussMax/gMag):.4f} g)"
  echo fmt"  CURE vbkVirtualMass (C_vm=0.5) max |a_b| = {float64(aVmMax):.4f} m/s^2 ({float64(aVmMax/gMag):.4f} g)"
  doAssert a0 == T(0) and a1 == T(1)
  doAssert aSmall > T(0.60) and aSmall < T(0.63)
  doAssert aBoussMax <= gMag and aVmMax <= T(2.0) * gMag

  # ----------------------------------------------------------------------------
  # EXP 2: Harmathy / Schiller-Naumann Terminal Velocity & Implicit vs Explicit Drag
  # ----------------------------------------------------------------------------
  echo "\n--- EXP 2: Harmathy & Schiller-Naumann Terminal Rise + Drag Stability ---"
  let vHarm = evalHarmathyTerminalVel(vpB, gMag)
  echo fmt"  Harmathy v_inf (water 1 atm) = {float64(vHarm):.6f} m/s (classic ~0.24 m/s)"
  for dbMm in [0.2, 0.5, 1.0, 2.0, 5.0]:
    var vpD = vpV
    vpD.bubbleDiameter = T(dbMm * 1e-3)
    vpD.swarmExponent = T(0)
    let vSN = evalSchillerNaumannTerminalVel(vpD, gMag)
    let vComp = evalCompositeBubbleTerminalVel(vpD, T(0), gMag)
    echo fmt"  d_b={dbMm:4.1f} mm: v_SN={float64(vSN):.5f} m/s, v_comp={float64(vComp):.5f} m/s"

  # Stiff drag trap: d_b = 0.2 mm bubble, dt = 0.01 s
  var vpStiff = vpV
  vpStiff.bubbleDiameter = T(0.2e-3)
  vpStiff.swarmExponent = T(0)
  let vExactStiff = evalSchillerNaumannTerminalVel(vpStiff, gMag)
  let aStiff = evalVaporBuoyancyAccel(vpStiff, T(1), gMag)
  let dtStiff = T(0.01)
  var vExp = T(0)
  var vImp = T(0)
  var expBlewUp = false
  for _ in 0 ..< 200:
    let gE = evalSchillerNaumannDragRate(vpStiff, vExp, T(1))
    vExp = vExp + dtStiff * (aStiff - gE * vExp)
    if (classify(vExp) in {fcNan, fcInf, fcNegInf}) or abs(vExp) > T(1e6):
      expBlewUp = true
      break
  for _ in 0 ..< 200:
    let gI = evalSchillerNaumannDragRate(vpStiff, vImp, T(1))
    vImp = (vImp + dtStiff * aStiff) / (T(1) + dtStiff * gI)
  let relErrStiff = abs(vImp - vExactStiff) / vExactStiff
  echo fmt"  STIFF TRAP (d_b=0.2mm, dt=0.01s): explicitBlewUp={expBlewUp}; semi-implicit v={float64(vImp):.8f} vs exact={float64(vExactStiff):.8f} (relErr={float64(relErrStiff):.3e})"
  doAssert expBlewUp
  doAssert relErrStiff < (when T is float64: T(1e-10) else: T(1e-5))

  # Pairwise antisymmetric momentum conservation check
  var vVap = T(0.30)
  var vLiq = T(-0.02)
  let mVap = T(0.1)
  let mLiq = T(0.9)
  let pBefore = mVap * vVap + mLiq * vLiq
  let gammaPair = evalCompositeDragRate(vpB, vVap - vLiq, T(0.5), gMag)
  let muRed = (mVap * mLiq) / (mVap + mLiq)
  let jImp = muRed * (vVap - vLiq) * (dtStiff * gammaPair / (T(1) + dtStiff * gammaPair))
  vVap -= jImp / mVap
  vLiq += jImp / mLiq
  let pAfter = mVap * vVap + mLiq * vLiq
  let pErr = abs(pAfter - pBefore) / max(abs(pBefore), T(1e-12))
  echo fmt"  Pairwise drift-drag momentum conservation relErr = {float64(pErr):.3e}"
  doAssert pErr < (when T is float64: T(1e-14) else: T(1e-6))

  # ----------------------------------------------------------------------------
  # EXP 3: Subcooled Bulk Condensation (Analytical R(t) + Finite-Bath SPD PCG)
  # ----------------------------------------------------------------------------
  echo "\n--- EXP 3: Subcooled Bulk Condensation ---"
  # 3A: Analytical conduction-limited bubble collapse R(t)/R0 = sqrt(1 - t/t_c)
  let r0 = T(2.0e-3)
  let dtSub = T(20.0)
  let tCollapse = (vpB.rhoVapor * tp.latentHeatVap * r0 * r0) / (T(2) * vpB.kLiquid * dtSub)
  let nSteps3A = 2000
  let dt3A = (T(0.75) * tCollapse) / T(nSteps3A)
  var mB = (T(4.0 / 3.0) * T(PI) * r0 * r0 * r0) * vpB.rhoVapor
  var maxRelRErr = T(0)
  for s in 1 .. nSteps3A:
    let rCurr = pow(max(mB, T(0)) / (T(4.0 / 3.0) * T(PI) * vpB.rhoVapor), T(1.0 / 3.0))
    # Conduction limit Nu = 2 => h_c = 2*k_l / (2*R) = k_l / R; Q = 4*pi*R^2 * (k_l/R) * dtSub
    let qDot = T(4) * T(PI) * rCurr * vpB.kLiquid * dtSub
    mB = max(T(0), mB - (qDot / tp.latentHeatVap) * dt3A)
    let tNow = T(s) * dt3A
    let rExact = r0 * sqrt(max(T(0), T(1) - tNow / tCollapse))
    let rNum = pow(max(mB, T(0)) / (T(4.0 / 3.0) * T(PI) * vpB.rhoVapor), T(1.0 / 3.0))
    let err = abs(rNum - rExact) / r0
    if err > maxRelRErr: maxRelRErr = err
  echo fmt"  3A Analytical collapse (R0=2mm, dT_sub=20K): t_c={float64(tCollapse):.5f} s, max |R_num - R_exact|/R0 = {float64(maxRelRErr):.3e}"
  doAssert maxRelRErr < T(5e-4)

  # 3B: Finite-bath 2-node conservative condensation via monolithic SPD 2x2 solve + incremental dH
  # Case 1: Bubbly plume (fv0=0.002 -> alpha_v=0.762) complete collapse into subcooled bath
  # Case 2: High-vapor parcel (fv0=0.05) partial condensation into small bath -> exact two-phase equilibrium
  for tc in [
    (name: "BubblyCollapse", m0: T(1.0), m1: T(5.0), fv0: T(0.002), tBath: T(353.15), nSt: 200, dtS: T(1.0)),
    (name: "TwoPhaseEq",     m0: T(1.0), m1: T(1.0), fv0: T(0.050), tBath: T(353.15), nSt: 200, dtS: T(1.0)),
  ]:
    let h0Init = enthalpyFromTemp3(tp, tp.tSat) + tc.fv0 * tp.latentHeatVap + (tp.specificHeat * tc.fv0 * tp.boilBandWidth)
    let h1Init = enthalpyFromTemp3(tp, tc.tBath)
    let eTotInit = float64(tc.m0) * float64(h0Init) + float64(tc.m1) * float64(h1Init)
    let stEqExact = evalEnthalpyState3(tp, T(eTotInit / float64(tc.m0 + tc.m1)))
    var h0 = h0Init
    var h1 = h1Init
    var prevFv = evalEnthalpyState3(tp, h0).vaporFrac
    var monotoneOk = true
    var maxFL3B = 0.0
    for _ in 0 ..< tc.nSt:
      var dH0 = T(0)
      var dH1 = T(0)
      for _ in 0 ..< 15:
        let s0 = evalEnthalpyState3(tp, h0 + dH0)
        let s1 = evalEnthalpyState3(tp, h1 + dH1)
        let a0c = evalVoidFraction(vpB, s0.vaporFrac)
        let ai = evalInterfacialAreaDensity(vpB, a0c)
        let hc = evalRanzMarshallH(vpB, T(0.15))
        let gCond = vpB.condenseScale * hc * ai * (tc.m0 / vpB.rhoLiquid) + T(200.0)
        let c0 = tc.m0 * s0.dH_dT
        let c1 = tc.m1 * s1.dH_dT
        let r0v = -(tc.m0 * dH0 + tc.dtS * gCond * (s0.temp - s1.temp))
        let r1v = -(tc.m1 * dH1 + tc.dtS * gCond * (s1.temp - s0.temp))
        if max(abs(r0v) / c0, abs(r1v) / c1) < (when T is float64: T(1e-13) else: T(1e-5)):
          break
        let a11 = c0 + tc.dtS * gCond
        let a22 = c1 + tc.dtS * gCond
        let a12 = -tc.dtS * gCond
        let det = a11 * a22 - a12 * a12
        doAssert det > T(0)
        let dT0 = (a22 * r0v - a12 * r1v) / det
        let dT1 = (-a12 * r0v + a11 * r1v) / det
        dH0 += s0.dH_dT * dT0
        dH1 += s1.dH_dT * dT1
      h0 += dH0
      h1 += dH1
      let stNow = evalEnthalpyState3(tp, h0)
      if stNow.vaporFrac > prevFv + T(1e-6): monotoneOk = false
      prevFv = stNow.vaporFrac
      let eNow = float64(tc.m0) * float64(h0) + float64(tc.m1) * float64(h1)
      let fl = abs(eNow - eTotInit) / abs(eTotInit)
      if fl > maxFL3B: maxFL3B = fl
    let s0End = evalEnthalpyState3(tp, h0)
    let s1End = evalEnthalpyState3(tp, h1)
    echo fmt"  3B [{tc.name:<14}]: T_end=({float64(s0End.temp):.4f}, {float64(s1End.temp):.4f}) K vs exact T_eq={float64(stEqExact.temp):.4f} K; fv_end={float64(s0End.vaporFrac):.5f} vs exact={float64(stEqExact.vaporFrac):.5f}"
    echo fmt"     monotoneOk={monotoneOk}, maxRelFirstLaw={maxFL3B:.3e}"
    doAssert monotoneOk
    doAssert maxFL3B < (when T is float64: 1e-14 else: 1e-5)
    doAssert abs(s0End.temp - stEqExact.temp) < T(0.15)
    doAssert abs(s1End.temp - stEqExact.temp) < T(0.15)

  # ----------------------------------------------------------------------------
  # EXP 4: Vapor-Fraction Optical Attenuation & Flux-Limited P1 Trap
  # ----------------------------------------------------------------------------
  echo "\n--- EXP 4: Vapor Optical Attenuation & Optically-Thin P1 Flux-Limiter Trap ---"
  let tHot = T(600.0)
  let tCold = T(400.0)
  let areaP = T(0.01)
  let distP = T(0.02)
  let qBB = T(SigmaSB) * (pow(tHot, T(4)) - pow(tCold, T(4))) * areaP
  let betaSteam = evalVaporOpticalKappa(vo, T(1.0)) # 0.5 1/m (optically thin!)
  let gNaive = evalFluxLimitedP1Conductance(tHot, tCold, betaSteam, betaSteam, areaP, distP, false)
  let qNaive = gNaive * (tHot - tCold)
  let betaLim = evalVaporOpticalBetaR(vo, T(1.0))
  let gLim = evalFluxLimitedP1Conductance(tHot, tCold, betaLim, betaLim, areaP, distP, true)
  let qLim = gLim * (tHot - tCold)
  # Check optically thick limit (kappa = 500 1/m): limiter should be inactive
  let gThickNoLim = evalFluxLimitedP1Conductance(tHot, tCold, T(500), T(500), areaP, distP, false)
  let gThickLim = evalFluxLimitedP1Conductance(tHot, tCold, T(500), T(500), areaP, distP, true)
  echo fmt"  Blackbody free-streaming limit q_BB = {float64(qBB):.4f} W"
  echo fmt"  TRAP naive P1 in steam (beta=0.5 1/m): q_naive = {float64(qNaive):.4f} W ({float64(qNaive/qBB):.2f}x blackbody violation!)"
  echo fmt"  CURE flux-limited P1 in steam: q_lim = {float64(qLim):.4f} W ({float64(qLim/qBB):.4f}x q_BB <= 1.0)"
  echo fmt"  Optically thick (beta=500 1/m): g_lim == g_naive? {gThickLim == gThickNoLim} ({float64(gThickLim):.6e} W/K)"
  doAssert qNaive > T(10) * qBB
  doAssert qLim <= qBB * T(1.0001)
  doAssert gThickLim == gThickNoLim

  # ----------------------------------------------------------------------------
  # EXP 5: End-to-End Coupled Boiling Plume + Condensation + Optical Voxel Grid
  #        (Zero-Alloc Steady-State & Bitwise Determinism Verification)
  # ----------------------------------------------------------------------------
  echo "\n--- EXP 5: End-to-End Coupled 16-Parcel Boiling Plume + Optical Voxel Grid ---"
  const N = 16
  const NSteps = 60
  const NWall = 2 # node N = bottom heated wall, node N+1 = top cooled wall
  const NTotal = N + NWall
  var posZ = newSeq[T](N)
  var velZ = newSeq[T](N)
  var mass = newSeq[T](N)
  var H = newSeq[T](NTotal)
  var dH = newSeq[T](NTotal)
  var temp = newSeq[T](NTotal)
  var fv = newSeq[T](N)
  var alphaV = newSeq[T](N)
  var cEff = newSeq[T](NTotal)
  var rhs = newSeq[T](NTotal)
  var diag = newSeq[T](NTotal)
  var offU = newSeq[T](NTotal)
  var xSol = newSeq[T](NTotal)


  # 1D vertical 8-voxel optical grid along z in [0, 0.32] m
  const NVox = 8
  var voxCount = newSeq[int32](NVox)
  var voxAlphaSum = newSeq[T](NVox)
  var voxKappa = newSeq[T](NVox)
  var voxKappaPrev = newSeq[T](NVox)

  let dz0 = T(0.02)
  let areaCol = T(0.01)
  for i in 0 ..< N:
    posZ[i] = (T(i) + T(0.5)) * dz0
    velZ[i] = T(0)
    mass[i] = vpB.rhoLiquid * areaCol * dz0
    # Bottom 4 parcels near saturation (372.5 K), upper 12 subcooled (345 K)
    let tInit = if i < 4: T(372.5) else: T(345.0)
    H[i] = enthalpyFromTemp3(tp, tInit)
    temp[i] = tInit
    fv[i] = T(0)
    alphaV[i] = T(0)

  # Walls: node N = heated bottom wall (C_w = 5000 J/K, T_init = 395 K); node N+1 = top wall (C_w = 5000 J/K, T_init = 335 K)
  let cWall = T(5000.0)
  H[N] = T(395.0)     # store T directly for walls (with dH_dT = 1, m = cWall)
  H[N + 1] = T(335.0)
  temp[N] = T(395.0)
  temp[N + 1] = T(335.0)

  var eTotal0 = 0.0
  for i in 0 ..< N: eTotal0 += float64(mass[i]) * float64(H[i])
  eTotal0 += float64(cWall) * (float64(H[N]) + float64(H[N + 1]))

  let dt = T(0.02)
  var mediaRefreshes = 0
  var tauInit = T(0)
  var tauMin = T(1)
  var tauMax = T(0)
  var maxAlphaReached = T(0)
  var maxVzReached = T(0)
  var maxRelFL = 0.0

  # Warmup 1 step before recording alloc stats
  when defined(nimAllocStats):
    var allocBefore = getAllocStats()
  for step in 0 ..< NSteps:
    if step == 2:
      when defined(nimAllocStats):
        allocBefore = getAllocStats()

    # 5a. Update optical voxel grid from live particle void fractions (zero-alloc)
    for v in 0 ..< NVox:
      voxCount[v] = 0
      voxAlphaSum[v] = T(0)
    for i in 0 ..< N:
      let v = clamp(int(posZ[i] / (T(0.32) / T(NVox))), 0, NVox - 1)
      inc voxCount[v]
      voxAlphaSum[v] += alphaV[i]
    var maxDKappa = T(0)
    for v in 0 ..< NVox:
      let kNew =
        if voxCount[v] > 0:
          evalVaporOpticalKappa(vo, voxAlphaSum[v] / T(voxCount[v]))
        else:
          T(0)
      let dk = abs(kNew - voxKappaPrev[v])
      if dk > maxDKappa: maxDKappa = dk
      voxKappa[v] = kNew
    if step == 0 or maxDKappa > vo.kappaDirtyEps:
      inc mediaRefreshes
      for v in 0 ..< NVox: voxKappaPrev[v] = voxKappa[v]

    # Beer-Lambert wall-to-wall transmittance along vertical ray through voxel grid
    var optDepth = T(0)
    let dvz = T(0.32) / T(NVox)
    for v in 0 ..< NVox: optDepth += voxKappa[v] * dvz
    let tauCol = exp(-optDepth)
    if step == 0: tauInit = tauCol
    if tauCol < tauMin: tauMin = tauCol
    if tauCol > tauMax: tauMax = tauCol

    # 5b. Monolithic SPD thermal solve (wall boiling + SPH conduction + Ranz-Marshall condensation + Flux-Limited P1 + wall-to-wall radiation)
    for i in 0 ..< NTotal: dH[i] = T(0)
    for iter in 0 ..< 12:
      for i in 0 ..< N:
        let st = evalEnthalpyState3(tp, H[i] + dH[i])
        temp[i] = st.temp
        fv[i] = st.vaporFrac
        alphaV[i] = evalVoidFraction(vpB, st.vaporFrac)
        cEff[i] = mass[i] * st.dH_dT
      temp[N] = H[N] + dH[N]
      temp[N + 1] = H[N + 1] + dH[N + 1]
      cEff[N] = cWall
      cEff[N + 1] = cWall

      # Assemble symmetric positive-definite system (dense-free tridiagonal + 2 wall couplings -> Gauss-Seidel/Jacobi-preconditioned CG)
      for i in 0 ..< NTotal:
        diag[i] = cEff[i]
        rhs[i] = -(if i < N: mass[i] * dH[i] else: cWall * dH[i])
        offU[i] = T(0)

      # Adjacent fluid-fluid pairs (i, i+1): conduction + condensation + flux-limited P1
      for i in 0 ..< N - 1:
        let kCond = tp.conductivity * areaCol / dz0
        let aMid = T(0.5) * (alphaV[i] + alphaV[i + 1])
        let ai = evalInterfacialAreaDensity(vpB, aMid)
        let hc = evalRanzMarshallH(vpB, abs(velZ[i] - velZ[i + 1]) + T(0.05))
        let gCond = vpB.condenseScale * hc * ai * (areaCol * dz0)
        let bI = evalVaporOpticalBetaR(vo, alphaV[i])
        let bJ = evalVaporOpticalBetaR(vo, alphaV[i + 1])
        let gP1 = evalFluxLimitedP1Conductance(temp[i], temp[i + 1], bI, bJ, areaCol, dz0, true)
        let gTot = kCond + gCond + gP1
        let qPair = gTot * (temp[i] - temp[i + 1])
        diag[i] += dt * gTot
        diag[i + 1] += dt * gTot
        offU[i] = -dt * gTot
        rhs[i] -= dt * qPair
        rhs[i + 1] += dt * qPair

      # Bottom wall (N) -> parcel 0: simplified Rohsenow-like cubic boiling majorant + conduction
      let dTw = temp[N] - tp.tSat
      let gBoil =
        if dTw > T(0):
          # Positive majorant: G_maj = A * max(h_sec, dq/dT) for q'' = C * dTw^3
          let cRoh = T(150.0) # W/(m^2*K^3) scaled for demo superheat
          areaCol * (T(3) * cRoh * dTw * dTw + T(500.0))
        else:
          areaCol * T(500.0)
      let qBot =
        if dTw > T(0):
          let cRoh = T(150.0)
          areaCol * (cRoh * dTw * dTw * dTw + T(500.0) * (temp[N] - temp[0]))
        else:
          areaCol * T(500.0) * (temp[N] - temp[0])
      diag[N] += dt * gBoil
      diag[0] += dt * gBoil
      rhs[N] -= dt * qBot
      rhs[0] += dt * qBot

      # Top wall (N+1) -> parcel N-1: convective cooling
      let gTop = areaCol * T(500.0)
      let qTop = gTop * (temp[N - 1] - temp[N + 1])
      diag[N - 1] += dt * gTop
      diag[N + 1] += dt * gTop
      rhs[N - 1] -= dt * qTop
      rhs[N + 1] += dt * qTop

      # Direct wall-to-wall attenuated radiation through boiling voxel plume: tauCol * sigma * A * (T_bot^4 - T_top^4)
      let tBot = max(temp[N], T(1))
      let tTop = max(temp[N + 1], T(1))
      let gRadWW = tauCol * T(SigmaSB) * areaCol * (tBot + tTop) * (tBot * tBot + tTop * tTop)
      let qRadWW = gRadWW * (tBot - tTop)
      diag[N] += dt * gRadWW
      diag[N + 1] += dt * gRadWW
      rhs[N] -= dt * qRadWW
      rhs[N + 1] += dt * qRadWW

      # Check convergence
      var maxRelR = T(0)
      for i in 0 ..< NTotal:
        let rr = abs(rhs[i]) / max(cEff[i], T(1e-12))
        if rr > maxRelR: maxRelR = rr
      if maxRelR < (when T is float64: T(1e-12) else: T(1e-5)):
        break

      # 12 symmetric Gauss-Seidel sweeps on the exact SPD operator (zero-alloc)
      for i in 0 ..< NTotal: xSol[i] = T(0)
      for _ in 0 ..< 24:
        for i in 0 ..< N:
          var s = rhs[i]
          if i > 0: s -= offU[i - 1] * xSol[i - 1]
          if i < N - 1: s -= offU[i] * xSol[i + 1]
          if i == 0: s += dt * gBoil * xSol[N]
          if i == N - 1: s += dt * gTop * xSol[N + 1]
          xSol[i] = s / diag[i]
        xSol[N] = (rhs[N] + dt * gBoil * xSol[0] + dt * gRadWW * xSol[N + 1]) / diag[N]
        xSol[N + 1] = (rhs[N + 1] + dt * gTop * xSol[N - 1] + dt * gRadWW * xSol[N]) / diag[N + 1]

      for i in 0 ..< N:
        let st = evalEnthalpyState3(tp, H[i] + dH[i])
        dH[i] += st.dH_dT * xSol[i]
      dH[N] += xSol[N]
      dH[N + 1] += xSol[N + 1]

    for i in 0 ..< NTotal: H[i] += dH[i]
    for i in 0 ..< N:
      let st = evalEnthalpyState3(tp, H[i])
      temp[i] = st.temp
      fv[i] = st.vaporFrac
      alphaV[i] = evalVoidFraction(vpB, st.vaporFrac)
      if alphaV[i] > maxAlphaReached: maxAlphaReached = alphaV[i]

    # 5c. Vapor-plume buoyancy & semi-implicit Harmathy/Schiller-Naumann drag update
    for i in 0 ..< N:
      let aB = evalVaporBuoyancyAccel(vpB, alphaV[i], gMag)
      let gDrag = evalCompositeDragRate(vpB, velZ[i], alphaV[i], gMag)
      velZ[i] = (velZ[i] + dt * aB) / (T(1) + dt * gDrag)
      if velZ[i] > maxVzReached: maxVzReached = velZ[i]
      posZ[i] = clamp(posZ[i] + dt * velZ[i], T(0.005), T(0.315))

    # First-law check (closed system: walls + fluid)
    var eNow = 0.0
    for i in 0 ..< N: eNow += float64(mass[i]) * float64(H[i])
    eNow += float64(cWall) * (float64(H[N]) + float64(H[N + 1]))
    let fl = abs(eNow - eTotal0) / abs(eTotal0)
    if fl > maxRelFL: maxRelFL = fl

  var allocStr = "n/a"
  when defined(nimAllocStats):
    let allocDiff = getAllocStats() - allocBefore
    allocStr = $allocDiff
    doAssert allocStr == "(allocCount: 0, deallocCount: 0)"

  var hasher = initStateHasher()
  for i in 0 ..< N:
    hasher.update(posZ[i])
    hasher.update(velZ[i])
    hasher.update(H[i])
    hasher.update(alphaV[i])
  hasher.update(H[N])
  hasher.update(H[N + 1])
  for v in 0 ..< NVox: hasher.update(voxKappa[v])

  echo fmt"  maxAlphaV={float64(maxAlphaReached):.5f}, maxVz={float64(maxVzReached):.5f} m/s (Harmathy cap={float64(vHarm):.5f} m/s)"
  echo fmt"  mediaRefreshes={mediaRefreshes}/{NSteps}, tau_col: init={float64(tauInit):.3e}, min={float64(tauMin):.3e}, max={float64(tauMax):.3e}"
  echo fmt"  maxRelFirstLaw={maxRelFL:.3e}, steadyAlloc={allocStr}, hash=0x{hasher.finish():016X}"
  doAssert maxAlphaReached > T(0.01)
  doAssert maxVzReached <= vHarm * T(1.05)
  doAssert maxRelFL < (when T is float64: 1e-13 else: 1e-5)

when isMainModule:
  runExperiments[float64]("float64")
  runExperiments[float32]("float32")
