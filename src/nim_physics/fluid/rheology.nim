## Pure-math 3D Non-Newtonian Viscoplasticity & Granular Rheology primitives
## parameterized over `T: SomeFloat` (`float32` & `float64`).
##
## Implements:
## - Papanastasiou (1987) smooth exponential yield regularization (`papFactor`)
## - Unified constitutive viscosity (`evalEffectiveViscosity`):
##   Newtonian, Ostwald-de Waele Power-Law, Bingham Plastic, Herschel-Bulkley,
##   and Drucker-Prager / Jop et al. (2006) mu(I) granular rheology
## - Deviatoric strain-rate invariant gamma-dot = sqrt(2 D : D)
## - Closed-form 3x3 symmetric positive-definite block inversion (`SymMat3[T]`)
##   for Weiler et al. (2018) Block-Jacobi PCG implicit viscosity
## - Macklin et al. (2014) Eq. (23)-(24) pairwise hard-sphere granular contact
##   with static & kinetic Coulomb friction

import std/math
import ../math/[vec3, quat, mat3]

type
  FluidRheologyKind* = enum
    rkNone             ## Default: XSPH-only fast path (0 overhead)
    rkNewtonian        ## Constant dynamic viscosity mu0
    rkPowerLaw         ## Ostwald-de Waele: K * max(gdot, 1e-4)^(n - 1)
    rkBingham          ## Papanastasiou Bingham: muP + tauY * pap(m, gdot)
    rkHerschelBulkley  ## Papanastasiou HB: K * gdot^(n-1) + tauY * pap(m, gdot)
    rkDruckerPrager    ## Granular: tauY(p) = c_g + mu(I)*max(p,0), muEff = muP + tauY*pap(m, gdot)

  FluidRheologyDef*[T: SomeFloat] = object
    kind*: FluidRheologyKind
    viscosity*: T       ## Newtonian mu0 or Bingham/DP plastic viscosity muP (Pa*s)
    consistencyK*: T    ## Power-law / HB consistency K (Pa*s^n)
    flowIndexN*: T      ## Flow index n (1.0 = Bingham, <1 shear-thinning, >1 shear-thickening)
    yieldStress*: T     ## Static yield stress tauY0 or granular cohesion c_g (Pa)
    frictionMuS*: T     ## Drucker-Prager static friction tan(phi)
    frictionMu2*: T     ## Optional Jop et al. (2006) mu(I) upper friction (<= muS disables)
    inertialI0*: T      ## Reference inertial number I0 (default 0.279)
    regM*: T            ## Papanastasiou regularization m (s), default 100.0
    muMin*: T           ## Lower viscosity clamp (Pa*s), default 0.0
    muMax*: T           ## Upper viscosity clamp (Pa*s), default 1e4
    boundarySlip*: T    ## 1.0 = full no-slip static wall viscosity, 0.0 = free-slip wall

  GranularFrictionDef*[T: SomeFloat] = object
    enabled*: bool      ## Default: false (0 overhead when disabled)
    muStatic*: T        ## Static Coulomb friction coefficient (e.g. tan(phi))
    muKinetic*: T       ## Kinetic Coulomb friction coefficient (<= muStatic)
    grainDiameter*: T   ## Effective hard-sphere contact diameter (0 => cfg.particleSpacing)
    iterations*: int    ## Jacobi position-based granular iterations per substep (default: 2)
    omega*: T           ## Jacobi under-relaxation factor (default: 0.5)

  SymMat3*[T: SomeFloat] = object
    xx*, xy*, xz*, yy*, yz*, zz*: T

func defaultRheology*[T: SomeFloat](): FluidRheologyDef[T] =
  FluidRheologyDef[T](
    kind: rkNone,
    viscosity: T(0),
    consistencyK: T(0),
    flowIndexN: T(1),
    yieldStress: T(0),
    frictionMuS: T(0),
    frictionMu2: T(0),
    inertialI0: T(0.279),
    regM: T(100.0),
    muMin: T(0),
    muMax: T(1e4),
    boundarySlip: T(1.0),
  )

func defaultGranularFriction*[T: SomeFloat](): GranularFrictionDef[T] =
  GranularFrictionDef[T](
    enabled: false,
    muStatic: T(0.5),
    muKinetic: T(0.4),
    grainDiameter: T(0),
    iterations: 2,
    omega: T(0.5),
  )

func papFactor*[T: SomeFloat](m, gdot: T): T {.inline.} =
  ## Papanastasiou (1987) smooth regularization factor (1 - exp(-m * gdot)) / gdot.
  ## Uses a 3-term Taylor expansion for m * gdot < 1e-4 to avoid 0/0 cancellation.
  if m <= T(0):
    return T(0)
  let gd = max(gdot, T(0))
  let x = m * gd
  if x < T(1e-4):
    m * (T(1) - x * (T(0.5) - x * T(1.0 / 6.0)))
  elif x > T(40.0):
    T(1) / gd
  else:
    (T(1) - exp(-x)) / gd

func evalEffectiveViscosity*[T: SomeFloat](
  r: FluidRheologyDef[T]; gdot, pressure, restDensity, particleSpacing: T
): T {.inline.} =
  ## Evaluates effective dynamic viscosity mu_eff (Pa*s) clamped to [muMin, muMax].
  let raw =
    case r.kind
    of rkNone:
      return T(0)
    of rkNewtonian:
      r.viscosity
    of rkPowerLaw:
      r.consistencyK * pow(max(gdot, T(1e-4)), r.flowIndexN - T(1))
    of rkBingham:
      r.viscosity + r.yieldStress * papFactor(r.regM, gdot)
    of rkHerschelBulkley:
      r.consistencyK * pow(max(gdot, T(1e-4)), r.flowIndexN - T(1)) +
        r.yieldStress * papFactor(r.regM, gdot)
    of rkDruckerPrager:
      let pPos = max(pressure, T(0))
      var muF = r.frictionMuS
      if r.frictionMu2 > r.frictionMuS and r.inertialI0 > T(0) and gdot > T(0) and restDensity > T(0):
        let inert = gdot * particleSpacing / sqrt(max(pPos, T(1.0)) / restDensity)
        muF = r.frictionMuS + (r.frictionMu2 - r.frictionMuS) * inert / (r.inertialI0 + inert)
      r.viscosity + (r.yieldStress + muF * pPos) * papFactor(r.regM, gdot)
  let lo = max(T(0), r.muMin)
  let hi = max(lo, r.muMax)
  clamp(raw, lo, hi)

func evalStrainRateInvariant*[T: SomeFloat](
  l00, l01, l02, l10, l11, l12, l20, l21, l22: T
): T {.inline.} =
  ## Computes the second invariant of the traceless symmetric rate-of-deformation tensor:
  ## D = 0.5 * (L + L^T) - (tr(L)/3) * I,  gamma-dot = sqrt(2 * D : D).
  ## Vanishes identically for rigid-body rotation (skew-symmetric L) and uniform translation.
  let tr3 = (l00 + l11 + l22) * T(1.0 / 3.0)
  let d00 = l00 - tr3
  let d11 = l11 - tr3
  let d22 = l22 - tr3
  let d01 = T(0.5) * (l01 + l10)
  let d02 = T(0.5) * (l02 + l20)
  let d12 = T(0.5) * (l12 + l21)
  let dd = d00 * d00 + d11 * d11 + d22 * d22 + T(2) * (d01 * d01 + d02 * d02 + d12 * d12)
  sqrt(max(T(0), T(2) * dd))

func invertSymMat3*[T: SomeFloat](a: SymMat3[T]): SymMat3[T] {.inline.} =
  ## Closed-form cofactor inverse of a 3x3 symmetric matrix with diagonal fallback
  ## if the determinant is near-singular.
  let c00 = a.yy * a.zz - a.yz * a.yz
  let c01 = -(a.xy * a.zz - a.xz * a.yz)
  let c02 = a.xy * a.yz - a.xz * a.yy
  let c11 = a.xx * a.zz - a.xz * a.xz
  let c12 = -(a.xx * a.yz - a.xy * a.xz)
  let c22 = a.xx * a.yy - a.xy * a.xy
  let det = a.xx * c00 + a.xy * c01 + a.xz * c02
  if abs(det) < T(1e-30):
    return SymMat3[T](
      xx: if a.xx > T(1e-24): T(1) / a.xx else: T(0),
      yy: if a.yy > T(1e-24): T(1) / a.yy else: T(0),
      zz: if a.zz > T(1e-24): T(1) / a.zz else: T(0),
    )
  let invD = T(1) / det
  SymMat3[T](
    xx: c00 * invD, xy: c01 * invD, xz: c02 * invD,
    yy: c11 * invD, yz: c12 * invD, zz: c22 * invD,
  )

func mulSymMat3Vec3*[T: SomeFloat](a: SymMat3[T]; x, y, z: T): tuple[x, y, z: T] {.inline.} =
  (
    x: a.xx * x + a.xy * y + a.xz * z,
    y: a.xy * x + a.yy * y + a.yz * z,
    z: a.xz * x + a.yz * y + a.zz * z,
  )

func evalMacklinGranularPair*[T: SomeFloat](
  dx, dy, dz, relDispX, relDispY, relDispZ: T;
  dGrain, wI, wJ, muStatic, muKinetic: T
): tuple[hasContact: bool; dpIx, dpIy, dpIz: T] {.inline.} =
  ## Evaluates Macklin et al. (2014) Eq. (23)-(24) pairwise hard-sphere contact +
  ## static/kinetic Coulomb tangential friction displacement for particle i.
  ## `dx, dy, dz` is `x_i - x_j`, `relDisp` is `(pred_i - pos_i) - (pred_j - pos_j)`.
  ## For a static boundary neighbor, pass `wJ = T(0)` and `relDisp = pred_i - pos_i`.
  let d2 = dGrain * dGrain
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 <= T(1e-20) or r2 >= d2:
    return (false, T(0), T(0), T(0))
  let wSum = wI + wJ
  if wSum <= T(1e-24):
    return (false, T(0), T(0), T(0))
  let r = sqrt(r2)
  let pen = dGrain - r
  let invR = T(1) / r
  let nx = dx * invR
  let ny = dy * invR
  let nz = dz * invR
  let wShare = wI / wSum

  var dpx = nx * (wShare * pen)
  var dpy = ny * (wShare * pen)
  var dpz = nz * (wShare * pen)

  let rn = relDispX * nx + relDispY * ny + relDispZ * nz
  let tx = relDispX - rn * nx
  let ty = relDispY - rn * ny
  let tz = relDispZ - rn * nz
  let tLen = sqrt(tx * tx + ty * ty + tz * tz)
  if tLen > T(1e-12):
    let maxStatic = muStatic * pen
    if tLen <= maxStatic:
      dpx -= tx * wShare
      dpy -= ty * wShare
      dpz -= tz * wShare
    else:
      let maxKin = muKinetic * pen
      let frac = min(maxKin / tLen, T(1))
      let s = wShare * frac
      dpx -= tx * s
      dpy -= ty * s
      dpz -= tz * s

  (true, dpx, dpy, dpz)

# ============================================================================
# Thermal & Phase-Change SPH Rheology Primitives (Build Slice 20)
# ============================================================================

type
  ThermalViscKind* = enum
    tvkNone          ## No thermal viscosity modulation (default)
    tvkArrhenius     ## mu(T) = muRef * exp(activationTemp * (1/T - 1/tRef))
    tvkVft           ## mu(T) = muRef * exp(activationTemp / max(T - vftT0, 1.0))
    tvkMushyZone     ## Carman-Kozeny mushy-zone viscosity + solid yield stress tauY_s * (1 - fl)

  ThermalPhaseDef*[T: SomeFloat] = object
    enabled*: bool         ## Default: false (zero overhead when disabled)
    conductivity*: T       ## Thermal conductivity k (W/(m*K))
    specificHeat*: T       ## Specific heat capacity c_p (J/(kg*K))
    latentHeat*: T         ## Specific latent heat L (J/kg), 0 = sensible heat only
    tSolidus*: T           ## Solidus temperature T_s (K)
    tLiquidus*: T          ## Liquidus temperature T_l (K), > tSolidus when latentHeat > 0
    tRef*: T               ## Reference initial temperature (K)
    latentHeatVap*: T      ## Slice 29: L_vap (J/kg); <= 0 disables boiling (bit-identical Slice 28)
    tBoilLo*: T            ## Slice 29: Lower vaporization band T (K)
    tBoilHi*: T            ## Slice 29: Upper vaporization band T (K); >= tBoilLo
    specificHeatVapor*: T  ## Slice 29: Vapor specific heat c_{p,v} (J/(kg*K))
    conductivityVapor*: T  ## Slice 29: Vapor thermal conductivity k_v (W/(m*K))

  ThermalViscDef*[T: SomeFloat] = object
    kind*: ThermalViscKind
    muRef*: T              ## Reference viscosity at tRef (or muInf for VFT) (Pa*s)
    tRef*: T               ## Reference temperature (K) for Arrhenius / mushy base
    activationTemp*: T     ## E_a / R (K) for Arrhenius, or B (K) for VFT
    vftT0*: T              ## Vogel temperature T_0 (K) for VFT
    mushyFactor*: T        ## Carman-Kozeny mushy-zone stiffness multiplier
    mushyYieldMax*: T      ## Extra solid-phase yield stress tauY_s * (1 - f_l) (Pa)
    muMin*: T              ## Lower viscosity clamp (Pa*s)
    muMax*: T              ## Upper viscosity clamp (Pa*s)

  EnthalpyState*[T: SomeFloat] = object
    temp*: T               ## Temperature T (K)
    liquidFrac*: T         ## Liquid fraction f_l in [0, 1]
    dH_dT*: T              ## Effective specific heat c_eff = c_p + L * df_l/dT (J/(kg*K))

func defaultThermalPhase*[T: SomeFloat](): ThermalPhaseDef[T] =
  ThermalPhaseDef[T](
    enabled: false,
    conductivity: T(0.6),
    specificHeat: T(4184.0),
    latentHeat: T(0),
    tSolidus: T(272.0),
    tLiquidus: T(274.0),
    tRef: T(293.15),
    latentHeatVap: T(0),
    tBoilLo: T(373.15),
    tBoilHi: T(373.65),
    specificHeatVapor: T(2080.0),
    conductivityVapor: T(0.025),
  )

func defaultThermalVisc*[T: SomeFloat](): ThermalViscDef[T] =
  ThermalViscDef[T](
    kind: tvkNone,
    muRef: T(1e-3),
    tRef: T(293.15),
    activationTemp: T(0),
    vftT0: T(0),
    mushyFactor: T(0),
    mushyYieldMax: T(0),
    muMin: T(0),
    muMax: T(1e4),
  )

func clearyConductance*[T: SomeFloat](kI, kJ: T): T {.inline.} =
  ## Cleary & Monaghan (1999) harmonic-mean thermal conductance:
  ## 4 * k_i * k_j / (k_i + k_j). Strictly symmetric and handles discontinuous k.
  let s = kI + kJ
  if s <= T(0) or kI <= T(0) or kJ <= T(0): T(0)
  else: T(4) * kI * kJ / s

func enthalpyFromTemp*[T: SomeFloat](tp: ThermalPhaseDef[T]; temp: T): T {.inline.} =
  ## Maps temperature T (K) to specific enthalpy H (J/kg).
  let cp = max(tp.specificHeat, T(1e-12))
  if tp.latentHeat <= T(0) or tp.tLiquidus <= tp.tSolidus:
    return cp * temp
  let fl = clamp((temp - tp.tSolidus) / (tp.tLiquidus - tp.tSolidus), T(0), T(1))
  cp * temp + tp.latentHeat * fl

func evalEnthalpyState*[T: SomeFloat](tp: ThermalPhaseDef[T]; H: T): EnthalpyState[T] {.inline.} =
  ## Inverts specific enthalpy H (J/kg) -> (T, f_l, c_eff) for piecewise-linear
  ## mushy-zone phase change (Voller & Prakash 1987).
  let cp = max(tp.specificHeat, T(1e-12))
  if tp.latentHeat <= T(0) or tp.tLiquidus <= tp.tSolidus:
    return EnthalpyState[T](temp: H / cp, liquidFrac: T(1), dH_dT: cp)
  let hS = cp * tp.tSolidus
  let hL = cp * tp.tLiquidus + tp.latentHeat
  if H <= hS:
    EnthalpyState[T](temp: H / cp, liquidFrac: T(0), dH_dT: cp)
  elif H >= hL:
    EnthalpyState[T](temp: (H - tp.latentHeat) / cp, liquidFrac: T(1), dH_dT: cp)
  else:
    let dT = tp.tLiquidus - tp.tSolidus
    let cEff = cp + tp.latentHeat / dT
    let fl = (H - hS) / (hL - hS)
    let temp = tp.tSolidus + fl * dT
    EnthalpyState[T](temp: temp, liquidFrac: fl, dH_dT: cEff)

func evalThermalViscosity*[T: SomeFloat](
  tv: ThermalViscDef[T]; temp, liquidFrac: T
): tuple[mu: T, extraYield: T] {.inline.} =
  ## Evaluates temperature- and phase-dependent viscosity mu(T, f_l) and optional
  ## solid-phase yield stress tauY_s * (1 - f_l) for Arrhenius, VFT, and mushy-zone laws.
  if tv.kind == tvkNone:
    return (T(0), T(0))
  let lo = max(T(0), tv.muMin)
  let hi = max(lo, tv.muMax)
  var mu = tv.muRef
  var yExtra = T(0)
  case tv.kind
  of tvkNone: discard
  of tvkArrhenius:
    let tSafe = max(temp, T(1.0))
    let tRef = max(tv.tRef, T(1.0))
    let arg = clamp(tv.activationTemp * (T(1) / tSafe - T(1) / tRef), T(-40), T(40))
    mu = tv.muRef * exp(arg)
  of tvkVft:
    let dT = max(temp - tv.vftT0, T(1.0))
    let arg = clamp(tv.activationTemp / dT, T(-40), T(40))
    mu = tv.muRef * exp(arg)
  of tvkMushyZone:
    let fl = clamp(liquidFrac, T(0), T(1))
    let tSafe = max(temp, T(1.0))
    let tRef = max(tv.tRef, T(1.0))
    let baseMu =
      if tv.activationTemp != T(0):
        tv.muRef * exp(clamp(tv.activationTemp * (T(1) / tSafe - T(1) / tRef), T(-40), T(40)))
      else:
        tv.muRef
    let oneMinusFl = T(1) - fl
    let mush = T(1) + tv.mushyFactor * (oneMinusFl * oneMinusFl) / (fl * fl * fl + T(1e-3))
    mu = baseMu * mush
    yExtra = tv.mushyYieldMax * oneMinusFl
  (clamp(mu, lo, hi), yExtra)

# ============================================================================
# Thermal Buoyancy, Conservative CSS Marangoni & Free-Surface Thermal BCs (Slice 21)
# ============================================================================

const StefanBoltzmannSigma* = 5.670374419e-8  ## W / (m^2 * K^4)
const MinActiveRadiativePatchArea* = 1e-12  ## Slice 28: collapsed radiative patch threshold (m^2)

type
  ThermalBuoyancyKind* = enum
    tbkNone              ## Default: zero overhead
    tbkBoussinesq        ## a_b = -beta * (T - tRef) * gravity
    tbkThermalExpansion  ## Variable rest volume V_{0,i}(T) = V_{0,ref} * clamp(1 + beta*(T - tRef), minScale, maxScale)

  ThermalBuoyancyDef*[T: SomeFloat] = object
    kind*: ThermalBuoyancyKind
    beta*: T             ## Volumetric thermal expansion coefficient (1/K), default 0
    tRef*: T             ## Reference temperature T_ref (K), default 293.15
    minDensityScale*: T  ## Lower clamp on (1 + beta*dT), default 0.5
    maxDensityScale*: T  ## Upper clamp on (1 + beta*dT), default 2.0

  MarangoniKind* = enum
    mkNone               ## Default: zero overhead
    mkConservativeCss    ## Pairwise-antisymmetric Capillary Stress Tensor (exact linear momentum)

  MarangoniDef*[T: SomeFloat] = object
    kind*: MarangoniKind
    sigma0*: T           ## Reference surface tension at tRef (N/m), default 0.0728
    sigmaT*: T           ## d(sigma)/dT (N/(m*K), typically < 0), default 0
    tRef*: T             ## Reference temperature (K), default 293.15
    deltaXi*: T          ## Surface delta normalization Xi1 (default 1.0 for Wendland C2 H=2.1*dx)
    surfaceGradMin*: T   ## Threshold on |grad1| * H to activate surface layer (default 0.05)

  ThermalSurfaceBcDef*[T: SomeFloat] = object
    enabled*: bool       ## Default: false (zero overhead)
    hConv*: T            ## Robin convective coefficient (W/(m^2*K)), >= 0
    emissivity*: T       ## Radiative emissivity in [0, 1], 0 disables radiation
    tAmbient*: T         ## Ambient air/radiation temperature T_a (K), default 293.15
    surfaceHeatFlux*: T  ## Uniform imposed surface heat flux q''_ext (W/m^2, + = heating)
    deltaXi*: T          ## Surface delta normalization Xi1 (default 1.0)
    surfaceGradMin*: T   ## Threshold on |grad1| * H (default 0.05)

func defaultThermalBuoyancy*[T: SomeFloat](): ThermalBuoyancyDef[T] =
  ThermalBuoyancyDef[T](
    kind: tbkNone,
    beta: T(0),
    tRef: T(293.15),
    minDensityScale: T(0.5),
    maxDensityScale: T(2.0),
  )

func defaultMarangoni*[T: SomeFloat](): MarangoniDef[T] =
  MarangoniDef[T](
    kind: mkNone,
    sigma0: T(0.0728),
    sigmaT: T(0),
    tRef: T(293.15),
    deltaXi: T(1.0),
    surfaceGradMin: T(0.05),
  )

func defaultThermalSurfaceBc*[T: SomeFloat](): ThermalSurfaceBcDef[T] =
  ThermalSurfaceBcDef[T](
    enabled: false,
    hConv: T(0),
    emissivity: T(0),
    tAmbient: T(293.15),
    surfaceHeatFlux: T(0),
    deltaXi: T(1.0),
    surfaceGradMin: T(0.05),
  )

func evalBoussinesqAccel*[T: SomeFloat](
  def: ThermalBuoyancyDef[T]; temp: T; gravity: Vec3[T]
): Vec3[T] {.inline.} =
  ## Evaluates Boussinesq thermal buoyancy acceleration a_b = -beta * (T - tRef) * gravity.
  if def.kind != tbkBoussinesq or def.beta == T(0):
    return zeroVec3[T]()
  gravity * (-def.beta * (temp - def.tRef))

func evalThermalRestDensity*[T: SomeFloat](
  def: ThermalBuoyancyDef[T]; rho0Ref, temp: T
): T {.inline.} =
  ## Evaluates thermally expanded rest density rho_{0,i}(T) = rho0Ref / clamp(1 + beta*(T - tRef), lo, hi)
  ## so rest volume scales as V_{0,i}(T) = V_{0,ref} * clamp(1 + beta*(T - tRef), lo, hi).
  if def.kind != tbkThermalExpansion or def.beta == T(0):
    return rho0Ref
  let lo = if def.minDensityScale > T(0): def.minDensityScale else: T(0.5)
  let hi = max(lo, if def.maxDensityScale > T(0): def.maxDensityScale else: T(2.0))
  let volScale = clamp(T(1) + def.beta * (temp - def.tRef), lo, hi)
  rho0Ref / volScale

func evalMarangoniDeltaSigma*[T: SomeFloat](
  def: MarangoniDef[T]; temp: T
): T {.inline.} =
  ## Evaluates linear thermocapillary surface tension perturbation delta_sigma = sigmaT * (T - tRef).
  if def.kind != mkConservativeCss or def.sigmaT == T(0):
    return T(0)
  def.sigmaT * (temp - def.tRef)

func evalMarangoniStressTensor*[T: SomeFloat](
  def: MarangoniDef[T]; grad1: Vec3[T]; temp, h: T
): SymMat3[T] {.inline.} =
  ## Evaluates Lafaurie (1994) / Bierwisch (2021) symmetric Capillary Stress Tensor
  ## Pi_i = delta_sigma(T_i) * delta_i * (I - n_i (x) n_i), where
  ## delta_i = 2 * |grad1_i| / Xi1 and n_i = -grad1_i / |grad1_i|.
  ## Returns zero tensor for interior particles (|grad1_i| * h < surfaceGradMin).
  if def.kind != mkConservativeCss or def.sigmaT == T(0):
    return SymMat3[T]()
  let dSig = def.sigmaT * (temp - def.tRef)
  if dSig == T(0):
    return SymMat3[T]()
  let gLen = length(grad1)
  let gMin = if def.surfaceGradMin > T(0): def.surfaceGradMin else: T(0.05)
  if gLen * h < gMin or gLen <= T(1e-24):
    return SymMat3[T]()
  let xi1 = if def.deltaXi > T(0): def.deltaXi else: T(1.0)
  let invG = T(1) / gLen
  let nx = -grad1.x * invG
  let ny = -grad1.y * invG
  let nz = -grad1.z * invG
  let delta = (T(2) * gLen) / xi1
  let s = dSig * delta
  SymMat3[T](
    xx: s * (T(1) - nx * nx),
    xy: -s * nx * ny,
    xz: -s * nx * nz,
    yy: s * (T(1) - ny * ny),
    yz: -s * ny * nz,
    zz: s * (T(1) - nz * nz),
  )

func evalSurfaceHeatFlux*[T: SomeFloat](
  def: ThermalSurfaceBcDef[T]; temp: T
): T {.inline.} =
  ## Evaluates total imposed + Robin convective + Stefan-Boltzmann radiative heat flux q''_surf (W/m^2).
  ## Positive values heat the fluid particle; negative values cool it.
  if not def.enabled:
    return T(0)
  var q = def.surfaceHeatFlux
  if def.hConv > T(0):
    q += def.hConv * (def.tAmbient - temp)
  if def.emissivity > T(0):
    let eps = clamp(def.emissivity, T(0), T(1))
    let tSafe = max(temp, T(0))
    let taSafe = max(def.tAmbient, T(0))
    let t2 = tSafe * tSafe
    let ta2 = taSafe * taSafe
    q += eps * T(StefanBoltzmannSigma) * (ta2 * ta2 - t2 * t2)
  q

func evalSurfaceHeatFluxJac*[T: SomeFloat](
  def: ThermalSurfaceBcDef[T]; temp: T
): tuple[qSurf, dQdTNeg: T] {.inline.} =
  ## Evaluates (q''_surf, -d(q''_surf)/dT) for implicit SPD diagonal Jacobian assembly.
  ## dQdTNeg = hConv + 4 * emissivity * sigma_SB * T^3 >= 0.
  if not def.enabled:
    return (T(0), T(0))
  var q = def.surfaceHeatFlux
  var dqNeg = T(0)
  if def.hConv > T(0):
    q += def.hConv * (def.tAmbient - temp)
    dqNeg += def.hConv
  if def.emissivity > T(0):
    let eps = clamp(def.emissivity, T(0), T(1))
    let tSafe = max(temp, T(0))
    let taSafe = max(def.tAmbient, T(0))
    let t2 = tSafe * tSafe
    let ta2 = taSafe * taSafe
    q += eps * T(StefanBoltzmannSigma) * (ta2 * ta2 - t2 * t2)
    dqNeg += T(4) * eps * T(StefanBoltzmannSigma) * t2 * tSafe
  (q, dqNeg)

# ---------------------------------------------------------------------------
# Slice 22: Multi-Phase Interfacial CSS, Mushy-Zone Darcy-Brinkman & Multi-Physics CFL
# ---------------------------------------------------------------------------

type
  InterfacialTensionPairDef*[T: SomeFloat] = object
    sigma0*: T           ## Reference interfacial tension sigma_{0,ab} (N/m), default 0 (pair inactive)
    sigmaT*: T           ## d(sigma_ab)/dT (N/(m*K)), default 0
    tRef*: T             ## Reference temperature (K), default 293.15

  DarcyKind* = enum
    dpkNone                    ## Default: zero overhead
    dpkMushyCarmanKozeny       ## alpha_D = A_mush/rho0 * (1-fl)^2 / (fl^3 + epsMush); requires phase latentHeat > 0
    dpkConstantPorous          ## alpha_D = mu/(rho0*K), beta_F = C_F/sqrt(K)
    dpkAnisotropicPorous       ## Slice 25: SPD principal permeability tensor K = Q diag(k1,k2,k3) Q^T

  PorosityFeedbackKind* = enum
    pfkNone                    ## Constant permeability (default, 0 overhead)
    pfkKozenyCarman            ## K(J) = K0 * (phi/phi0)^3 * ((1-phi0)/(1-phi))^2
    pfkHolmesMow               ## K(J) = K0 * ((J - 1 + phi0)/phi0)^kappa * exp(0.5*M*(J^2 - 1))

  DarcyPorousDef*[T: SomeFloat] = object
    kind*: DarcyKind
    mushyCoeff*: T       ## A_mush (kg/(m^3*s)), default 1.6e6
    mushyEps*: T         ## eps_mush, default 1e-3
    permeability*: T     ## K (m^2), dpkConstantPorous
    forchheimer*: T      ## C_F, default 0
    # Slice 25: Anisotropic SPD tensor permeability & deformable porosity feedback K(J)
    permPrincipal*: Vec3[T]                  ## Principal permeabilities (k1, k2, k3) > 0 (m^2)
    permOrientation*: Quat[T]                ## Body/material-frame principal orientation q_K
    porosityFeedback*: PorosityFeedbackKind  ## Default pfkNone
    porosity0*: T                            ## Initial pore fraction phi_0 in (0, 1)
    porosityMin*: T                          ## Pore-collapse floor phi_min (default 1e-4)
    holmesMowKappa*: T                       ## Holmes-Mow exponent kappa >= 0
    holmesMowM*: T                           ## Holmes-Mow strain-sensitivity M >= 0
    deformPullback*: bool                    ## Optional F-based pullback/push-forward

  MultiPhysicsCflDef*[T: SomeFloat] = object
    enableCapillary*: bool   ## default false
    enableMarangoni*: bool   ## default false
    enableBuoyancy*: bool    ## default false
    cCap*: T                 ## default 0.25

func defaultInterfacialTensionPair*[T: SomeFloat](): InterfacialTensionPairDef[T] =
  InterfacialTensionPairDef[T](
    sigma0: T(0),
    sigmaT: T(0),
    tRef: T(293.15),
  )

func defaultDarcyPorous*[T: SomeFloat](): DarcyPorousDef[T] =
  DarcyPorousDef[T](
    kind: dpkNone,
    mushyCoeff: T(1.6e6),
    mushyEps: T(1e-3),
    permeability: T(1e-6),
    forchheimer: T(0),
    permPrincipal: vec3(T(1e-6), T(1e-6), T(1e-6)),
    permOrientation: identityQuat[T](),
    porosityFeedback: pfkNone,
    porosity0: T(0),
    porosityMin: T(1e-4),
    holmesMowKappa: T(0),
    holmesMowM: T(0),
    deformPullback: false,
  )

func defaultMultiPhysicsCfl*[T: SomeFloat](): MultiPhysicsCflDef[T] =
  MultiPhysicsCflDef[T](
    enableCapillary: false,
    enableMarangoni: false,
    enableBuoyancy: false,
    cCap: T(0.25),
  )

func evalInterfacialSigma*[T: SomeFloat](
  p: InterfacialTensionPairDef[T]; temp: T
): T {.inline.} =
  ## Evaluates linear temperature-dependent interfacial tension sigma_ab(T) = max(0, sigma0 + sigmaT*(T - tRef)).
  max(T(0), p.sigma0 + p.sigmaT * (temp - p.tRef))

func accumInterfacialCssTensor*[T: SomeFloat](
  pi: var SymMat3[T];
  pair: InterfacialTensionPairDef[T];
  g: Vec3[T];
  temp, h, xi1, gMin: T;
) {.inline.} =
  ## Accumulates two-sided liquid-liquid interfacial CSS tensor
  ## sigma_ab(T) * (|g|/xi1) * (I - n (x) n) into pi.
  ## Two-sided interface: NO factor 2 in delta = |g| / xi1.
  let gLen = length(g)
  let gThresh = if gMin > T(0): gMin else: T(0.05)
  if gLen * h < gThresh or gLen <= T(1e-24):
    return
  let sig = evalInterfacialSigma(pair, temp)
  if sig <= T(0):
    return
  let xiSafe = if xi1 > T(0): xi1 else: T(1.0)
  let invG = T(1) / gLen
  let nx = g.x * invG
  let ny = g.y * invG
  let nz = g.z * invG
  let delta = gLen / xiSafe
  let s = sig * delta
  pi.xx += s * (T(1) - nx * nx)
  pi.xy -= s * nx * ny
  pi.xz -= s * nx * nz
  pi.yy += s * (T(1) - ny * ny)
  pi.yz -= s * ny * nz
  pi.zz += s * (T(1) - nz * nz)

func evalCarmanKozenyAlpha*[T: SomeFloat](
  d: DarcyPorousDef[T]; liquidFrac, rho0Rest: T
): T {.inline.} =
  ## Evaluates Carman-Kozeny mushy-zone Darcy drag coefficient
  ## alpha_D = (A_mush / rho0Rest) * (1 - fl)^2 / (fl^3 + epsMush) (1/s).
  ## rho0Rest MUST be the physical phase rest density, never volume-fraction scratch.rho.
  if d.kind != dpkMushyCarmanKozeny or d.mushyCoeff <= T(0) or rho0Rest <= T(0):
    return T(0)
  let fl = clamp(liquidFrac, T(0), T(1))
  let om = T(1) - fl
  let eps = if d.mushyEps > T(0): d.mushyEps else: T(1e-3)
  (d.mushyCoeff / rho0Rest) * (om * om) / (fl * fl * fl + eps)

func evalConstantPorousCoeffs*[T: SomeFloat](
  d: DarcyPorousDef[T]; muFluid, rho0Rest: T
): tuple[alphaD, betaF: T] {.inline.} =
  ## Evaluates constant porous-medium Darcy-Forchheimer coefficients:
  ## alpha_D = mu / (rho0Rest * K) (1/s), beta_F = C_F / sqrt(K) (1/m).
  if d.kind != dpkConstantPorous or d.permeability <= T(0) or rho0Rest <= T(0):
    return (T(0), T(0))
  let alphaD = if muFluid > T(0): muFluid / (rho0Rest * d.permeability) else: T(0)
  let betaF = if d.forchheimer > T(0): d.forchheimer / sqrt(d.permeability) else: T(0)
  (alphaD, betaF)

func solveImplicitDarcyForchheimer*[T: SomeFloat](
  u: Vec3[T]; dt, alphaD, betaF, sWeight: T
): Vec3[T] {.inline.} =
  ## Exact Citardauq implicit Darcy-Forchheimer relative-velocity update:
  ## solves s1 + dt * sWeight * (alphaD * s1 + betaF * s1^2) = |u| unconditionally.
  ## sWeight = m_i * w_eff (1.0 for static frame / mushy zone).
  let s0 = length(u)
  if s0 <= T(1e-24) or dt <= T(0):
    return u
  let aPos = max(T(0), alphaD)
  let bPos = max(T(0), betaF)
  if aPos <= T(0) and bPos <= T(0):
    return u
  let sw = if sWeight > T(0): sWeight else: T(1)
  let a = T(1) + dt * aPos * sw
  let b = dt * bPos * sw
  if b <= T(0):
    return u * (T(1) / a)
  let disc = a * a + T(4) * b * s0
  let s1 = (T(2) * s0) / (a + sqrt(disc))
  u * (s1 / s0)

func computeMultiPhysicsCflSubsteps*[T: SomeFloat](
  dt, dx, h, vMax, gMag, betaMax, dTMax, rhoMin, sigmaMax, sigmaTMax: T;
  cfl, cCap: T; minSub, maxSub: int; mp: MultiPhysicsCflDef[T];
): int =
  ## Deterministic IEEE-754 multi-physics CFL substep estimator.
  ## When all mp flags are false, reduces bit-identically to legacy advective+gravity CFL.
  let loSub = max(1, minSub)
  let hiSub = max(loSub, maxSub)
  if dt <= T(0):
    return loSub
  let cflEff = if cfl > T(0): cfl else: T(0.45)
  let denom = cflEff * dx
  if denom <= T(1e-12):
    return loSub
  let anyMp = mp.enableCapillary or mp.enableMarangoni or mp.enableBuoyancy
  if not anyMp:
    let vEff = max(vMax + gMag * dt, sqrt(dx * gMag))
    if vEff <= T(1e-12):
      return loSub
    return clamp(int(ceil((dt * vEff) / denom)), loSub, hiSub)

  let gEff =
    if mp.enableBuoyancy and betaMax > T(0) and dTMax > T(0):
      gMag * (T(1) + betaMax * dTMax)
    else:
      gMag
  let vEff = max(vMax + gEff * dt, sqrt(dx * gEff))
  var dtLim = if vEff > T(1e-12): denom / vEff else: dt
  let cCapEff = if cCap > T(0): cCap else: (if mp.cCap > T(0): mp.cCap else: T(0.25))
  if mp.enableCapillary and sigmaMax > T(0) and rhoMin > T(0) and h > T(0):
    let dtCap = cCapEff * sqrt((rhoMin * h * h * h) / (T(2) * T(PI) * sigmaMax))
    if dtCap < dtLim: dtLim = dtCap
  if mp.enableMarangoni and sigmaTMax > T(0) and dTMax > T(0) and rhoMin > T(0) and h > T(0):
    let dtMar = cCapEff * sqrt((rhoMin * h * h * h) / (sigmaTMax * dTMax))
    if dtMar < dtLim: dtLim = dtMar
  if dtLim <= T(1e-18):
    return hiSub
  clamp(int(ceil(dt / dtLim)), loSub, hiSub)

# ------------------------------------------------------------------------------
# Slice 23: Triple-Line Wetting (TL-CSS) & Heterogeneous Thermal Wall Kernels
# ------------------------------------------------------------------------------

const
  XiWallTripleLineWendlandC2* = 0.848080
  XiWallFluxDirectedWendlandC2* = 0.491153
  XiWallFluxIsotropicWendlandC2* = 0.592824

type
  WettingModel*[T: SomeFloat] = object
    enabled*: bool
    sigma0*: T           ## Surface tension sigma_0 (N/m)
    contactAngleRad*: T  ## Equilibrium Young contact angle theta_eq (rad)
    xiWallTl*: T         ## Calibrated wall-delta quadrature factor (default 0.848080)
    xi1*: T              ## Surface unity-gradient quadrature factor (default 1.0017)
    gradEps*: T          ## Minimum gradient threshold (default 1e-6)
    # Slice 24: dynamic wetting (all default 0 => exact Slice 23 behaviour)
    thetaRecRad*: T         ## Receding contact angle theta_rec (rad); hysteresis active iff thetaAdv > thetaRec and hysteresisVelScale > 0
    thetaAdvRad*: T         ## Advancing contact angle theta_adv (rad)
    hysteresisVelScale*: T  ## Velocity regularization scale u_hys (m/s)
    coxVoinovLogRatio*: T   ## Lambda = ln(L / L_m) (Cox-Voinov); active iff > 0
    coxVoinovViscosity*: T  ## Cox-Voinov viscosity mu (Pa*s); <= 0 falls back to fluid/phase viscosity
    sigmaT*: T              ## d(sigma)/dT (N/(m*K))
    tRef*: T                ## Reference temperature for sigma(T), theta(T) (K)
    sigmaMin*: T            ## Lower clamp on sigma(T) (<= 0 => 1e-6)
    thetaT*: T              ## d(theta)/dT (rad/K)

func defaultWettingModel*[T: SomeFloat](): WettingModel[T] {.inline.} =
  WettingModel[T](
    enabled: false,
    sigma0: T(0),
    contactAngleRad: T(PI * 0.5),
    xiWallTl: T(XiWallTripleLineWendlandC2),
    xi1: T(1.0017),
    gradEps: T(1e-6),
  )

func initWettingModel*[T: SomeFloat](
  sigma0, contactAngleRad: T;
  xiWallTl: T = T(XiWallTripleLineWendlandC2);
  xi1: T = T(1.0017);
  gradEps: T = T(1e-6);
): WettingModel[T] {.inline.} =
  WettingModel[T](
    enabled: sigma0 > T(0),
    sigma0: sigma0,
    contactAngleRad: contactAngleRad,
    xiWallTl: if xiWallTl > T(0): xiWallTl else: T(XiWallTripleLineWendlandC2),
    xi1: if xi1 > T(0): xi1 else: T(1.0017),
    gradEps: if gradEps > T(0): gradEps else: T(1e-6),
  )

func evalTripleLineYoungForce*[T: SomeFloat](
  vol, sigma, cosTheta, deltaSurf, xiWallTl: T;
  nOut, gWall: Vec3[T];
): Vec3[T] {.inline.} =
  ## Jacobian-exact Triple-Line Continuum Surface Stress (TL-CSS) Young's force:
  ## F_TL,i = V_i * sigma * cos(theta_eq) * delta_surf * delta_w * (n_out - (n_out . n_w) n_w),
  ## where n_w = gWall / |gWall| and delta_w = 2 * |gWall| / xiWallTl.
  if abs(cosTheta) <= T(1e-12) or sigma <= T(0) or deltaSurf <= T(0) or vol <= T(0):
    return zeroVec3[T]()
  let gwLen = length(gWall)
  if gwLen <= T(1e-12):
    return zeroVec3[T]()
  let nw = gWall * (T(1) / gwLen)
  let tRaw = nOut - nw * dot(nOut, nw)
  let xiW = if xiWallTl > T(0): xiWallTl else: T(XiWallTripleLineWendlandC2)
  let deltaW = (T(2) * gwLen) / xiW
  tRaw * (vol * sigma * cosTheta * deltaSurf * deltaW)

func evalRobinWallConductance*[T: SomeFloat](
  kFluid, kWall, hRobin, areaEff, gBase: T
): T {.inline.} =
  ## Pairwise harmonic-series Cleary-Monaghan + Robin convective wall conductance:
  ## G_eff = (G_cond * G_rob) / (G_cond + G_rob) with G_rob = areaEff * hRobin.
  ## - kWall > 0, hRobin <= 0: pure Dirichlet wall (G_cond = gBase * clearyConductance(kFluid, kWall))
  ## - kWall <= 0, hRobin > 0: pure Robin wall (G_cond = gBase * 4 * kFluid in series with G_rob)
  ## - kWall > 0, hRobin > 0: composite wall conduction + external Robin convection in series
  ## - kWall <= 0, hRobin <= 0: adiabatic wall (returns 0)
  if kFluid <= T(0) or gBase <= T(0):
    return T(0)
  let gCond =
    if kWall > T(0): gBase * clearyConductance(kFluid, kWall)
    elif hRobin > T(0): gBase * (T(4) * kFluid)
    else: T(0)
  if hRobin <= T(0):
    return gCond
  let gRob = areaEff * hRobin
  if gCond <= T(0) or gRob <= T(0):
    return T(0)
  (gCond * gRob) / (gCond + gRob)

func evalWallImposedFluxPower*[T: SomeFloat](
  qFluxWall, areaEff: T
): T {.inline.} =
  ## Calibrated imposed wall heat flux power (W) injected into a fluid particle:
  ## P_ib = q''_imp,b * A_eff (positive heats fluid, negative cools fluid).
  if areaEff <= T(0) or qFluxWall == T(0):
    return T(0)
  qFluxWall * areaEff

# ------------------------------------------------------------------------------
# Slice 24: Dynamic Wetting (Hysteresis, Cox-Voinov, Thermocapillary) &
#           Solid-Solid Thermal Contact Conductance Kernels
# ------------------------------------------------------------------------------

func hasDynamicWetting*[T: SomeFloat](m: WettingModel[T]): bool {.inline.} =
  ## True if any Slice 24 dynamic wetting feature (hysteresis, Cox-Voinov, thermocapillary) is configured.
  (m.thetaAdvRad > m.thetaRecRad and m.hysteresisVelScale > T(0)) or
    m.coxVoinovLogRatio > T(0) or m.sigmaT != T(0) or m.thetaT != T(0)

func hasVelocityDependentWetting*[T: SomeFloat](m: WettingModel[T]): bool {.inline.} =
  ## True if the contact angle depends on the wall-relative contact-line velocity.
  (m.thetaAdvRad > m.thetaRecRad and m.hysteresisVelScale > T(0)) or m.coxVoinovLogRatio > T(0)

func evalWettingSigmaAndAngles*[T: SomeFloat](
  m: WettingModel[T]; temp: T; hasTemp: bool
): tuple[sigma, thetaEq, thetaRec, thetaAdv: T] {.inline.} =
  ## Thermocapillary sigma(T) = max(sigmaMin, sigma0 + sigmaT*(T - tRef)) and
  ## theta_eq/rec/adv(T) = clamp(theta_0 + thetaT*(T - tRef)) with theta_rec <= theta_eq <= theta_adv.
  ## Without temperature (or with sigmaT == thetaT == 0) returns the static Slice 23 values exactly.
  const thMin = T(0.05)
  const thMax = T(PI) - T(0.05)
  let dT = if hasTemp: temp - m.tRef else: T(0)
  let sMin = if m.sigmaMin > T(0): m.sigmaMin else: T(1e-6)
  let sigma =
    if hasTemp and m.sigmaT != T(0): max(sMin, m.sigma0 + m.sigmaT * dT)
    else: m.sigma0
  let thShift = if hasTemp and m.thetaT != T(0): m.thetaT * dT else: T(0)
  let thEq =
    if thShift != T(0): clamp(m.contactAngleRad + thShift, thMin, thMax)
    else: m.contactAngleRad
  let hasHys = m.thetaAdvRad > m.thetaRecRad and m.hysteresisVelScale > T(0)
  if hasHys:
    let thRec = clamp(min(m.thetaRecRad + thShift, thEq), thMin, thMax)
    let thAdv = clamp(max(m.thetaAdvRad + thShift, thEq), thMin, thMax)
    (sigma, thEq, thRec, thAdv)
  else:
    (sigma, thEq, thEq, thEq)

func evalDynamicWettingCosTheta*[T: SomeFloat](
  m: WettingModel[T];
  sigma, thetaEq, thetaRec, thetaAdv, uCl, muFluid, aStiff: T
): T {.inline.} =
  ## Effective cos(theta_d) for velocity-regularized hysteresis + Cox-Voinov
  ## (theta_d^3 = theta_hys^3 + 9*Lambda*mu*u_cl/sigma, Landau-Levich clamped) with
  ## unconditionally passive backward-Euler secant damping of stiffness aStiff = A_i.
  ## Returns cos(thetaEq) exactly when neither hysteresis nor Cox-Voinov is active.
  const thMin = T(0.05)
  const thMax = T(PI) - T(0.05)
  let cEq = cos(thetaEq)
  let hasHys = thetaAdv > thetaRec and m.hysteresisVelScale > T(0)
  let mu = if m.coxVoinovViscosity > T(0): m.coxVoinovViscosity else: muFluid
  let hasCv = m.coxVoinovLogRatio > T(0) and mu > T(0) and sigma > T(0)
  if (not hasHys) and (not hasCv):
    return cEq

  var cHys = cEq
  var hysSlope = T(0)
  if hasHys:
    if uCl >= T(0):
      let dc = cos(thetaAdv) - cEq
      cHys = cEq + dc * tanh(uCl / m.hysteresisVelScale)
      hysSlope = abs(dc) / m.hysteresisVelScale
    else:
      let dc = cos(thetaRec) - cEq
      cHys = cEq + dc * tanh((-uCl) / m.hysteresisVelScale)
      hysSlope = abs(dc) / m.hysteresisVelScale
  let thHys = arccos(clamp(cHys, T(-1), T(1)))

  var thD = thHys
  var cvSlope = T(0)
  if hasCv:
    let ca = (mu * uCl) / sigma
    let rhs = thHys * thHys * thHys + T(9) * m.coxVoinovLogRatio * ca
    let rhsClamped = clamp(rhs, thMin * thMin * thMin, thMax * thMax * thMax)
    thD = cbrt(rhsClamped)
    let thRef = max(thHys, thMin)
    cvSlope = (T(3) * m.coxVoinovLogRatio * mu * sin(thRef)) / (sigma * thRef * thRef)

  let dcDyn = cos(thD) - cEq
  if aStiff <= T(0) or abs(dcDyn) <= T(0):
    return cEq + dcDyn

  let uSmall = when T is float32: T(1e-4) else: T(1e-9)
  let s =
    if abs(uCl) > uSmall: abs(dcDyn) / abs(uCl)
    else: hysSlope + cvSlope
  var dcImp = dcDyn / (T(1) + aStiff * s)
  if abs(uCl) > T(0):
    let maxDc = abs(uCl) / aStiff
    if abs(dcImp) > maxDc:
      dcImp = (if dcImp >= T(0): maxDc else: -maxDc)
  cEq + dcImp

type
  ThermalContactKind* = enum
    tccNone          ## Disabled (0 overhead)
    tccConstant      ## Constant pair conductance G_0 (W/K) while F_n > 0
    tccCmyPlastic    ## Cooper-Mikic-Yovanovich (1969) plastic asperity model (G ~ F_n^0.95)
    tccHertzElastic  ## Holm (1958) / Batchelor-O'Brien (1977) Hertzian constriction (G ~ F_n^(1/3))

  ThermalContactModel*[T: SomeFloat] = object
    kind*: ThermalContactKind
    constantConductance*: T  ## G_0 (W/K) for tccConstant
    roughnessRms*: T         ## Combined RMS roughness sigma_r (m)
    asperitySlope*: T        ## Combined RMS asperity slope m
    microhardness*: T        ## Softer Vickers microhardness H_c (Pa)
    apparentArea*: T         ## Apparent contact area A_app (m^2)
    effectiveRadius*: T      ## Hertz effective radius R* (m)
    effectiveModulus*: T     ## Hertz effective modulus E* (Pa)

func defaultThermalContactModel*[T: SomeFloat](): ThermalContactModel[T] {.inline.} =
  ThermalContactModel[T](kind: tccNone)

func evalSolidContactConductance*[T: SomeFloat](
  m: ThermalContactModel[T]; kA, kB, normalForceN: T
): T {.inline.} =
  ## Pair-aggregated solid-solid thermal contact conductance G_c (W/K) for total pair normal force F_n.
  if m.kind == tccNone or normalForceN <= T(0):
    return T(0)
  if m.kind == tccConstant:
    return max(T(0), m.constantConductance)
  if kA <= T(0) or kB <= T(0):
    return T(0)
  let ks = (T(2) * kA * kB) / (kA + kB)
  case m.kind
  of tccCmyPlastic:
    if m.roughnessRms <= T(0) or m.asperitySlope <= T(0) or m.microhardness <= T(0) or m.apparentArea <= T(0):
      return T(0)
    let ratio = normalForceN / (m.apparentArea * m.microhardness)
    if ratio <= T(0): return T(0)
    T(1.25) * ks * (m.asperitySlope / m.roughnessRms) * m.apparentArea * pow(ratio, T(0.95))
  of tccHertzElastic:
    if m.effectiveRadius <= T(0) or m.effectiveModulus <= T(0):
      return T(0)
    let aH = cbrt((T(0.75) * normalForceN * m.effectiveRadius) / m.effectiveModulus)
    T(2) * ks * aH
  else:
    T(0)

# ------------------------------------------------------------------------------
# Slice 25: Anisotropic SPD Porous Media (Knupp-Lage 1995), Deformable Porosity
#           K(J) (Kozeny-Carman / Holmes-Mow) & Tribological Frictional Heating
# ------------------------------------------------------------------------------

func symMat3FromPrincipal*[T: SomeFloat](q: Quat[T]; d1, d2, d3: T): SymMat3[T] {.inline.} =
  ## Builds guaranteed-symmetric Q * diag(d1, d2, d3) * Q^T from principal orientation q.
  ## Treats a zero-norm quaternion as identity.
  let q2 = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if q2 <= T(1e-24):
    return SymMat3[T](xx: d1, yy: d2, zz: d3)
  let qn = normalize(q)
  let m = toMat3(qn)
  let c0 = m.cols[0]; let c1 = m.cols[1]; let c2 = m.cols[2]
  SymMat3[T](
    xx: d1 * c0.x * c0.x + d2 * c1.x * c1.x + d3 * c2.x * c2.x,
    xy: d1 * c0.x * c0.y + d2 * c1.x * c1.y + d3 * c2.x * c2.y,
    xz: d1 * c0.x * c0.z + d2 * c1.x * c1.z + d3 * c2.x * c2.z,
    yy: d1 * c0.y * c0.y + d2 * c1.y * c1.y + d3 * c2.y * c2.y,
    yz: d1 * c0.y * c0.z + d2 * c1.y * c1.z + d3 * c2.y * c2.z,
    zz: d1 * c0.z * c0.z + d2 * c1.z * c1.z + d3 * c2.z * c2.z,
  )

func evalDeformablePermeabilityScale*[T: SomeFloat](
  kind: PorosityFeedbackKind;
  phi0, jDet, hmKappa, hmM: T;
  phiMin: T = T(1e-4);
  phiMax: T = T(0.999);
): tuple[phi, kScale: T] {.inline.} =
  ## Evaluates updated pore fraction phi(J) and permeability multiplier K(J)/K0
  ## under Kozeny-Carman or Holmes-Mow finite-strain compaction, with a smooth
  ## pore-collapse clamp preventing division by zero when J <= 1 - phi0.
  if kind == pfkNone or phi0 <= T(0) or phi0 >= T(1):
    return (phi0, T(1))
  let pMin = clamp(if phiMin > T(0): phiMin else: T(1e-4), T(1e-6), T(0.5))
  let pMax = clamp(phiMax, pMin + T(1e-4), T(0.9999))
  let jSafe = max(jDet, (T(1) - phi0) / (T(1) - pMin))
  let phi = clamp(T(1) - (T(1) - phi0) / jSafe, pMin, pMax)
  case kind
  of pfkNone:
    (phi0, T(1))
  of pfkKozenyCarman:
    let rPhi = phi / phi0
    let rSol = (T(1) - phi0) / (T(1) - phi)
    (phi, rPhi * rPhi * rPhi * rSol * rSol)
  of pfkHolmesMow:
    let ratio = max(pMin / phi0, (jSafe - T(1) + phi0) / phi0)
    let expo = clamp(T(0.5) * hmM * (jSafe * jSafe - T(1)), T(-40), T(40))
    (phi, pow(ratio, hmKappa) * exp(expo))

func cholSolve3x3F64(
  a00, a01, a02, a11, a12, a22: float64;
  bx, by, bz: float64
): tuple[x, y, z: float64] {.inline.} =
  let l00 = sqrt(max(1e-30, a00))
  let l10 = a01 / l00
  let l20 = a02 / l00
  let l11 = sqrt(max(1e-30, a11 - l10 * l10))
  let l21 = (a12 - l20 * l10) / l11
  let l22 = sqrt(max(1e-30, a22 - l20 * l20 - l21 * l21))
  let y0 = bx / l00
  let y1 = (by - l10 * y0) / l11
  let y2 = (bz - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) / l11
  let x0 = (y0 - l10 * x1 - l20 * x2) / l00
  (x0, x1, x2)

func solveAnisoDarcyForchheimerF64Core(
  u0x, u0y, u0z: float64;
  w00, w01, w02, w11, w12, w22: float64;
  dm: float64;
  ad00, ad01, ad02, ad11, ad12, ad22: float64;
  cf: float64;
  g00, g01, g02, g11, g12, g22: float64;
  maxIters: int
): tuple[ux, uy, uz, jx, jy, jz: float64; iters: int] {.inline.} =
  let u0Norm = sqrt(u0x * u0x + u0y * u0y + u0z * u0z)
  if u0Norm <= 1e-30 or dm <= 0.0:
    return (u0x, u0y, u0z, 0.0, 0.0, 0.0, 0)

  let c00 = w11 * w22 - w12 * w12
  let c01 = w02 * w12 - w01 * w22
  let c02 = w01 * w12 - w02 * w11
  let c11 = w00 * w22 - w02 * w02
  let c12 = w01 * w02 - w00 * w12
  let c22 = w00 * w11 - w01 * w01
  let detW = w00 * c00 + w01 * c01 + w02 * c02
  if detW <= 1e-30:
    return (u0x, u0y, u0z, 0.0, 0.0, 0.0, 0)
  let invDet = 1.0 / detW
  let m00 = c00 * invDet; let m01 = c01 * invDet; let m02 = c02 * invDet
  let m11 = c11 * invDet; let m12 = c12 * invDet; let m22 = c22 * invDet

  let rhsX = m00 * u0x + m01 * u0y + m02 * u0z
  let rhsY = m01 * u0x + m11 * u0y + m12 * u0z
  let rhsZ = m02 * u0x + m12 * u0y + m22 * u0z
  let rhsNorm = sqrt(rhsX * rhsX + rhsY * rhsY + rhsZ * rhsZ)

  let a00 = m00 + dm * ad00; let a01 = m01 + dm * ad01; let a02 = m02 + dm * ad02
  let a11 = m11 + dm * ad11; let a12 = m12 + dm * ad12; let a22 = m22 + dm * ad22

  let (lx, ly, lz) = cholSolve3x3F64(a00, a01, a02, a11, a12, a22, rhsX, rhsY, rhsZ)
  let cfD = dm * max(0.0, cf)
  if cfD <= 0.0:
    let dux = lx - u0x; let duy = ly - u0y; let duz = lz - u0z
    let jx = m00 * dux + m01 * duy + m02 * duz
    let jy = m01 * dux + m11 * duy + m12 * duz
    let jz = m02 * dux + m12 * duy + m22 * duz
    return (lx, ly, lz, jx, jy, jz, 0)

  # Exact 1D directional Rayleigh-Ritz seed along linear Darcy solution u_L
  let p = lx * rhsX + ly * rhsY + lz * rhsZ
  let glX = g00 * lx + g01 * ly + g02 * lz
  let glY = g01 * lx + g11 * ly + g12 * lz
  let glZ = g02 * lx + g12 * ly + g22 * lz
  let qG = max(0.0, lx * glX + ly * glY + lz * glZ)
  let q = cfD * qG * sqrt(qG)
  let tStar = if p > 1e-30 and q > 0.0: 2.0 / (1.0 + sqrt(1.0 + 4.0 * q / p)) else: 1.0

  var ux = tStar * lx; var uy = tStar * ly; var uz = tStar * lz
  var iters = 0

  for _ in 0 ..< maxIters:
    let gux = g00 * ux + g01 * uy + g02 * uz
    let guy = g01 * ux + g11 * uy + g12 * uz
    let guz = g02 * ux + g12 * uy + g22 * uz
    let uGu = max(0.0, ux * gux + uy * guy + uz * guz)
    let sG = sqrt(uGu)
    let rx = (a00 * ux + a01 * uy + a02 * uz) + cfD * sG * gux - rhsX
    let ry = (a01 * ux + a11 * uy + a12 * uz) + cfD * sG * guy - rhsY
    let rz = (a02 * ux + a12 * uy + a22 * uz) + cfD * sG * guz - rhsZ
    let rNorm = sqrt(rx * rx + ry * ry + rz * rz)
    let relRes = if rhsNorm > 1e-30: rNorm / rhsNorm else: rNorm
    if relRes <= 1e-13:
      break
    inc iters
    var h00 = a00 + cfD * sG * g00; var h01 = a01 + cfD * sG * g01; var h02 = a02 + cfD * sG * g02
    var h11 = a11 + cfD * sG * g11; var h12 = a12 + cfD * sG * g12; var h22 = a22 + cfD * sG * g22
    if sG > 1e-30:
      let invS = cfD / sG
      h00 += invS * gux * gux; h01 += invS * gux * guy; h02 += invS * gux * guz
      h11 += invS * guy * guy; h12 += invS * guy * guz; h22 += invS * guz * guz
    let (dx, dy, dz) = cholSolve3x3F64(h00, h01, h02, h11, h12, h22, -rx, -ry, -rz)
    ux += dx; uy += dy; uz += dz
    let dNorm = sqrt(dx * dx + dy * dy + dz * dz)
    let uNorm = sqrt(ux * ux + uy * uy + uz * uz)
    if dNorm <= 1e-13 * max(1e-15, uNorm):
      break

  let dux = ux - u0x; let duy = uy - u0y; let duz = uz - u0z
  let jx = m00 * dux + m01 * duy + m02 * duz
  let jy = m01 * dux + m11 * duy + m12 * duz
  let jz = m02 * dux + m12 * duy + m22 * duz
  (ux, uy, uz, jx, jy, jz, iters)

func solveAnisoDarcyForchheimerCoupled*[T: SomeFloat](
  u0: Vec3[T];
  wEff: SymMat3[T];
  dtMi: T;
  aD: SymMat3[T];
  cf: T;
  gMat: SymMat3[T];
  maxIters: int = 16
): tuple[u1, jImp: Vec3[T]; iters: int] =
  ## Coupled 3x3 Knupp-Lage (1995) anisotropic Darcy-Forchheimer implicit Newton-Cholesky
  ## solver promoted internally to float64 for unconditional SPD passivity and high-contrast
  ## stability. Solves: (M_eff + dt*m_i*A_D + dt*m_i*C_F*sqrt(u^T G u)*G) u1 = M_eff u0.
  let res = solveAnisoDarcyForchheimerF64Core(
    float64(u0.x), float64(u0.y), float64(u0.z),
    float64(wEff.xx), float64(wEff.xy), float64(wEff.xz),
    float64(wEff.yy), float64(wEff.yz), float64(wEff.zz),
    float64(dtMi),
    float64(aD.xx), float64(aD.xy), float64(aD.xz),
    float64(aD.yy), float64(aD.yz), float64(aD.zz),
    float64(cf),
    float64(gMat.xx), float64(gMat.xy), float64(gMat.xz),
    float64(gMat.yy), float64(gMat.yz), float64(gMat.zz),
    maxIters,
  )
  (vec3(T(res.ux), T(res.uy), T(res.uz)), vec3(T(res.jx), T(res.jy), T(res.jz)), res.iters)

func solveAnisoDarcyForchheimerPrincipal*[T: SomeFloat](
  u0: Vec3[T];
  wEff: SymMat3[T];
  dtMi: T;
  qWorld: Quat[T];
  k1, k2, k3, muOverRho0, cf: T;
  maxIters: int = 16
): tuple[u1, jImp: Vec3[T]; iters: int] =
  ## Principal-axis entry point that forms A_D = (mu/rho0)*Q*diag(1/k)*Q^T and
  ## G = Q*diag(k^(-1/3))*Q^T directly in float64 before solving, avoiding float32
  ## pre-rounding loss on high-contrast permeability tensors (k1/k2 up to 1e6).
  let k1d = max(1e-30, float64(k1))
  let k2d = max(1e-30, float64(k2))
  let k3d = max(1e-30, float64(k3))
  let muRd = max(0.0, float64(muOverRho0))
  let qx = float64(qWorld.x); let qy = float64(qWorld.y)
  let qz = float64(qWorld.z); let qw = float64(qWorld.w)
  let qLen2 = qx * qx + qy * qy + qz * qz + qw * qw
  let qd =
    if qLen2 <= 1e-24: identityQuat[float64]()
    else: normalize(quat(qx, qy, qz, qw))
  let aD = symMat3FromPrincipal[float64](qd, muRd / k1d, muRd / k2d, muRd / k3d)
  let gM =
    if float64(cf) > 0.0:
      symMat3FromPrincipal[float64](qd, pow(k1d, -1.0 / 3.0), pow(k2d, -1.0 / 3.0), pow(k3d, -1.0 / 3.0))
    else:
      SymMat3[float64]()
  let res = solveAnisoDarcyForchheimerF64Core(
    float64(u0.x), float64(u0.y), float64(u0.z),
    float64(wEff.xx), float64(wEff.xy), float64(wEff.xz),
    float64(wEff.yy), float64(wEff.yz), float64(wEff.zz),
    float64(dtMi),
    aD.xx, aD.xy, aD.xz, aD.yy, aD.yz, aD.zz,
    float64(cf),
    gM.xx, gM.xy, gM.xz, gM.yy, gM.yz, gM.zz,
    maxIters,
  )
  (vec3(T(res.ux), T(res.uy), T(res.uz)), vec3(T(res.jx), T(res.jy), T(res.jz)), res.iters)

type
  FrictionHeatPartitionKind* = enum
    fhpNone          ## Disabled (0 overhead, default)
    fhpEqual         ## Constant 50/50 split (beta = 0.5)
    fhpConductivity  ## Stationary conductivity ratio: kA / (kA + kB)
    fhpCharron       ## Charron (1943) effusivity ratio: eA / (eA + eB)
    fhpBlokPeclet    ## Blok (1937) / Tian-Kennedy (1994) Peclet-aware interpolation

  FrictionHeatModel*[T: SomeFloat] = object
    kind*: FrictionHeatPartitionKind
    efficiency*: T      ## Taylor-Quinney fraction eta in [0, 1] (default 1.0)
    contactRadius*: T   ## Characteristic contact half-width a (m) for Blok Peclet (default 0.01)

func defaultFrictionHeatModel*[T: SomeFloat](): FrictionHeatModel[T] {.inline.} =
  FrictionHeatModel[T](
    kind: fhpNone,
    efficiency: T(1),
    contactRadius: T(0.01),
  )

func evalFrictionHeatPartition*[T: SomeFloat](
  m: FrictionHeatModel[T]; kA, kB, eA, eB, vA, vB: T
): T {.inline.} =
  ## Returns the fraction beta in [0, 1] of frictional heat routed into body A
  ## (with 1 - beta routed into body B).
  case m.kind
  of fhpNone, fhpEqual:
    T(0.5)
  of fhpConductivity:
    let ka = max(T(0), kA); let kb = max(T(0), kB)
    let s = ka + kb
    if s > T(1e-30): ka / s else: T(0.5)
  of fhpCharron:
    let ea = max(T(0), eA); let eb = max(T(0), eB)
    let s = ea + eb
    if s > T(1e-30): ea / s else: T(0.5)
  of fhpBlokPeclet:
    let a = max(T(0), m.contactRadius)
    let c2pi = T(2.0 / PI)
    let ka = max(T(0), kA); let kb = max(T(0), kB)
    let ea = max(T(0), eA); let eb = max(T(0), eB)
    let rA = sqrt(ka * ka + c2pi * abs(vA) * a * ea * ea)
    let rB = sqrt(kb * kb + c2pi * abs(vB) * a * eb * eb)
    let s = rA + rB
    if s > T(1e-30): rA / s else: T(0.5)

# ==============================================================================
# Build Slice 26 (Notes 101 & 102): Gray-Body Radiative Enclosure Exchange,
# Temperature-Dependent Friction mu(T), Thermal Softening E(T) & Archard Wear
# ==============================================================================

func diffT4Factored*[T: SomeFloat](ta, tb: T): T {.inline.} =
  ## Cancellation-free factored (ta^4 - tb^4) with exact bitwise antisymmetry.
  (ta - tb) * (ta + tb) * (ta * ta + tb * tb)

func viewFactorCoaxialDisks*[T: SomeFloat](r1, r2, h: T): T =
  ## Howell Catalog C-41: coaxial parallel disks of radii r1, r2 separated by h > 0.
  if r1 <= T(0) or r2 <= T(0) or h <= T(0): return T(0)
  let R1 = float64(r1) / float64(h)
  let R2 = float64(r2) / float64(h)
  let X = 1.0 + (1.0 + R2 * R2) / (R1 * R1)
  let disc = max(0.0, X * X - 4.0 * (R2 * R2) / (R1 * R1))
  T(clamp(0.5 * (X - sqrt(disc)), 0.0, 1.0))

func viewFactorParallelRectangles*[T: SomeFloat](a, b, c: T): T =
  ## Howell Catalog C-11: identical aligned parallel rectangles (a x b) separated by c > 0.
  if a <= T(0) or b <= T(0) or c <= T(0): return T(0)
  let X = float64(a) / float64(c)
  let Y = float64(b) / float64(c)
  let x2 = X * X
  let y2 = Y * Y
  let t1 = ln(sqrt(((1.0 + x2) * (1.0 + y2)) / (1.0 + x2 + y2)))
  let t2 = X * sqrt(1.0 + y2) * arctan(X / sqrt(1.0 + y2))
  let t3 = Y * sqrt(1.0 + x2) * arctan(Y / sqrt(1.0 + x2))
  let t4 = -X * arctan(X) - Y * arctan(Y)
  T(clamp((2.0 / (PI * X * Y)) * (t1 + t2 + t3 + t4), 0.0, 1.0))

func viewFactorPerpRectangles*[T: SomeFloat](h, w, l: T): T =
  ## Howell Catalog C-14: perpendicular rectangles sharing common edge l > 0.
  ## Surface 1 has width w (area w*l), surface 2 has height h (area h*l); returns F_{1->2}.
  if h <= T(0) or w <= T(0) or l <= T(0): return T(0)
  let H = float64(h) / float64(l)
  let W = float64(w) / float64(l)
  let H2 = H * H
  let W2 = W * W
  let s = H2 + W2
  let t1 = W * arctan(1.0 / W) + H * arctan(1.0 / H) - sqrt(s) * arctan(1.0 / sqrt(s))
  let termA = ln(((1.0 + W2) * (1.0 + H2)) / (1.0 + s))
  let termB = W2 * ln((W2 * (1.0 + s)) / ((1.0 + W2) * s))
  let termC = H2 * ln((H2 * (1.0 + s)) / ((1.0 + H2) * s))
  T(clamp((1.0 / (PI * W)) * (t1 + 0.25 * (termA + termB + termC)), 0.0, 1.0))

proc projectSymmetricViewFactors*[T: SomeFloat](
  areas: openArray[T];
  rawF: openArray[T];
  n: int;
  closedEnclosure: bool;
  outS: var seq[T];
  maxIters: int = 500;
  tol: float64 = 1e-13;
): tuple[iters: int, maxClosureErr: float64] =
  ## Symmetric Sinkhorn-Knopp reciprocity & closure projection preserving exact zeros.
  ## Projects S_ij = 0.5*(A_i F_ij + A_j F_ji) onto S = S^T >= 0 with sum_j S_ij = A_i (closed)
  ## or sum_j S_ij <= A_i (open enclosure).
  outS.setLen(n * n)
  if n <= 0:
    return (0, 0.0)
  var s64 = newSeq[float64](n * n)
  var a64 = newSeq[float64](n)
  for i in 0 ..< n:
    a64[i] = max(0.0, float64(areas[i]))
  for i in 0 ..< n:
    for j in i ..< n:
      let sij = 0.5 * (a64[i] * max(0.0, float64(rawF[i * n + j])) +
                       a64[j] * max(0.0, float64(rawF[j * n + i])))
      s64[i * n + j] = sij
      s64[j * n + i] = sij
  var d = newSeq[float64](n)
  var it = 0
  var maxErr = 0.0
  for iter in 0 ..< maxIters:
    it = iter + 1
    maxErr = 0.0
    var anyScale = false
    for i in 0 ..< n:
      var rs = 0.0
      for j in 0 ..< n: rs += s64[i * n + j]
      if a64[i] <= 0.0 or rs <= 0.0:
        d[i] = 1.0
      elif closedEnclosure:
        let err = abs(rs - a64[i]) / a64[i]
        if err > maxErr: maxErr = err
        d[i] = sqrt(a64[i] / rs)
        anyScale = true
      else:
        if rs > a64[i]:
          let err = (rs - a64[i]) / a64[i]
          if err > maxErr: maxErr = err
          d[i] = sqrt(a64[i] / rs)
          anyScale = true
        else:
          d[i] = 1.0
    if not anyScale or maxErr <= tol:
      break
    for i in 0 ..< n:
      let di = d[i]
      for j in i ..< n:
        let v = di * s64[i * n + j] * d[j]
        s64[i * n + j] = v
        s64[j * n + i] = v
  for k in 0 ..< n * n:
    outS[k] = T(s64[k])
  (it, maxErr)

proc buildGrayBodyExchangeMatrix*[T: SomeFloat](
  areas: openArray[T];
  emissivity: openArray[T];
  symS: openArray[T];
  n: int;
  outW: var seq[T];
  outWa: var seq[T];
): bool =
  ## Exact singularity-free symmetrized Gebhart-Oppenheim exchange matrix W (n x n)
  ## and ambient exchange vector w_a (n) via float64-promoted dense SPD Cholesky of
  ## M = A - R^(1/2) S R^(1/2). Handles eps=1 (blackbody) and eps=0 (perfect mirror)
  ## without division by zero.
  outW.setLen(n * n)
  outWa.setLen(n)
  if n <= 0:
    return true
  var a64 = newSeq[float64](n)
  var e64 = newSeq[float64](n)
  var rSqrt = newSeq[float64](n)
  var sa = newSeq[float64](n)
  var M = newSeq[float64](n * n)
  for i in 0 ..< n:
    a64[i] = max(0.0, float64(areas[i]))
    e64[i] = clamp(float64(emissivity[i]), 0.0, 1.0)
    rSqrt[i] = sqrt(max(0.0, 1.0 - e64[i]))
    var rowSum = 0.0
    for j in 0 ..< n:
      rowSum += max(0.0, float64(symS[i * n + j]))
    sa[i] = max(0.0, a64[i] - rowSum)
  for i in 0 ..< n:
    for j in 0 ..< n:
      let sij = max(0.0, float64(symS[i * n + j]))
      M[i * n + j] = (if i == j: a64[i] else: 0.0) - rSqrt[i] * sij * rSqrt[j]
  # Unpivoted Cholesky M = L L^T
  var L = newSeq[float64](n * n)
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = M[i * n + j]
      for k in 0 ..< j:
        s -= L[i * n + k] * L[j * n + k]
      if i == j:
        if s <= 1e-30: return false
        L[i * n + j] = sqrt(s)
      else:
        L[i * n + j] = s / L[j * n + j]
  template solveM(rhs: openArray[float64]; dst: var seq[float64]) =
    for i in 0 ..< n:
      var s = rhs[i]
      for k in 0 ..< i: s -= L[i * n + k] * dst[k]
      dst[i] = s / L[i * n + i]
    for i in countdown(n - 1, 0):
      var s = dst[i]
      for k in (i + 1) ..< n: s -= L[k * n + i] * dst[k]
      dst[i] = s / L[i * n + i]

  var rhs = newSeq[float64](n)
  var sol = newSeq[float64](n)
  var Y = newSeq[float64](n * n) # Y[:, j] = M^-1 R^(1/2) S[:, j]
  for j in 0 ..< n:
    for i in 0 ..< n:
      rhs[i] = rSqrt[i] * max(0.0, float64(symS[i * n + j]))
    solveM(rhs, sol)
    for i in 0 ..< n:
      Y[i * n + j] = sol[i]
  for i in 0 ..< n:
    for j in i ..< n:
      var bounce = 0.0
      for k in 0 ..< n:
        bounce += max(0.0, float64(symS[i * n + k])) * rSqrt[k] * Y[k * n + j]
      let wij = max(0.0, e64[i] * e64[j] * (max(0.0, float64(symS[i * n + j])) + bounce))
      outW[i * n + j] = T(wij)
      outW[j * n + i] = T(wij)
  for i in 0 ..< n:
    rhs[i] = rSqrt[i] * sa[i]
  solveM(rhs, sol)
  for i in 0 ..< n:
    var bounce = 0.0
    for k in 0 ..< n:
      bounce += max(0.0, float64(symS[i * n + k])) * rSqrt[k] * sol[k]
    outWa[i] = T(max(0.0, e64[i] * (sa[i] + bounce)))
  true

type
  RadiativeEnclosureScratch* = object
    s64*, a64*, d*, e64*, rSqrt*, sa*: seq[float64]
    mMat*, lMat*, rhs*, sol*: seq[float64]

proc ensureEnclosureScratch*(sc: var RadiativeEnclosureScratch; n: int) =
  ## Pre-allocates float64 scratch buffers for zero-alloc Sinkhorn-Knopp & Gebhart-Oppenheim solves.
  let n2 = n * n
  if sc.s64.len < n2: sc.s64.setLen(n2)
  if sc.a64.len < n: sc.a64.setLen(n)
  if sc.d.len < n: sc.d.setLen(n)
  if sc.e64.len < n: sc.e64.setLen(n)
  if sc.rSqrt.len < n: sc.rSqrt.setLen(n)
  if sc.sa.len < n: sc.sa.setLen(n)
  if sc.mMat.len < n2: sc.mMat.setLen(n2)
  if sc.lMat.len < n2: sc.lMat.setLen(n2)
  if sc.rhs.len < n: sc.rhs.setLen(n)
  if sc.sol.len < n: sc.sol.setLen(n)

proc projectSymmetricViewFactorsZeroAlloc*[T: SomeFloat](
  areas: openArray[T];
  rawF: openArray[T];
  n: int;
  closedEnclosure: bool;
  outS: var seq[T];
  sc: var RadiativeEnclosureScratch;
  maxIters: int = 500;
  tol: float64 = 1e-13;
): tuple[iters: int, maxClosureErr: float64] =
  ## Zero-allocation symmetric Sinkhorn-Knopp reciprocity & closure projection using pre-sized scratch.
  if outS.len < n * n: outS.setLen(n * n)
  if n <= 0:
    return (0, 0.0)
  ensureEnclosureScratch(sc, n)
  # Slice 28: active-patch masking only engages when a collapsed patch (A <= 1e-12) exists,
  # keeping the all-active path bitwise identical to Slice 27.
  var anyInactive = false
  for i in 0 ..< n:
    sc.a64[i] = max(0.0, float64(areas[i]))
    if sc.a64[i] <= MinActiveRadiativePatchArea: anyInactive = true
  if anyInactive:
    for i in 0 ..< n:
      if sc.a64[i] <= MinActiveRadiativePatchArea: sc.a64[i] = 0.0
  for i in 0 ..< n:
    for j in i ..< n:
      var sij = 0.5 * (sc.a64[i] * max(0.0, float64(rawF[i * n + j])) +
                       sc.a64[j] * max(0.0, float64(rawF[j * n + i])))
      if anyInactive and (sc.a64[i] <= 0.0 or sc.a64[j] <= 0.0): sij = 0.0
      sc.s64[i * n + j] = sij
      sc.s64[j * n + i] = sij
  var it = 0
  var maxErr = 0.0
  for iter in 0 ..< maxIters:
    it = iter + 1
    maxErr = 0.0
    var anyScale = false
    for i in 0 ..< n:
      var rs = 0.0
      for j in 0 ..< n: rs += sc.s64[i * n + j]
      if sc.a64[i] <= 0.0 or rs <= 0.0:
        sc.d[i] = 1.0
      elif closedEnclosure:
        let err = abs(rs - sc.a64[i]) / sc.a64[i]
        if err > maxErr: maxErr = err
        sc.d[i] = sqrt(sc.a64[i] / rs)
        anyScale = true
      else:
        if rs > sc.a64[i]:
          let err = (rs - sc.a64[i]) / sc.a64[i]
          if err > maxErr: maxErr = err
          sc.d[i] = sqrt(sc.a64[i] / rs)
          anyScale = true
        else:
          sc.d[i] = 1.0
    if not anyScale or maxErr <= tol:
      break
    for i in 0 ..< n:
      let di = sc.d[i]
      for j in i ..< n:
        let v = di * sc.s64[i * n + j] * sc.d[j]
        sc.s64[i * n + j] = v
        sc.s64[j * n + i] = v
  for k in 0 ..< n * n:
    outS[k] = T(sc.s64[k])
  (it, maxErr)

proc buildGrayBodyExchangeMatrixMasked[T: SomeFloat](
  areas: openArray[T];
  emissivity: openArray[T];
  symS: openArray[T];
  n: int;
  outW: var seq[T];
  outWa: var seq[T];
  sc: var RadiativeEnclosureScratch;
): bool =
  ## Slice 28: active-patch-masked Gebhart-Oppenheim Cholesky. Inactive patches
  ## (A <= MinActiveRadiativePatchArea) get pinned rows (M_ii = 1, M_ij = 0) and
  ## contribute zero exchange, keeping M strictly SPD with zero NaNs.
  ensureEnclosureScratch(sc, n)
  var act = newSeq[bool](n)  # cold path: only reached when a collapsed patch exists
  for i in 0 ..< n:
    let a = max(0.0, float64(areas[i]))
    act[i] = a > MinActiveRadiativePatchArea
    sc.a64[i] = if act[i]: a else: 0.0
    sc.e64[i] = if act[i]: clamp(float64(emissivity[i]), 0.0, 1.0) else: 0.0
    sc.rSqrt[i] = if act[i]: sqrt(max(0.0, 1.0 - sc.e64[i])) else: 0.0
    var rs = 0.0
    for j in 0 ..< n:
      if act[i] and act[j]: rs += max(0.0, float64(symS[i * n + j]))
    sc.sa[i] = if act[i]: max(0.0, sc.a64[i] - rs) else: 0.0
  template sij(i, j: int): float64 =
    (if act[i] and act[j]: max(0.0, float64(symS[i * n + j])) else: 0.0)
  for i in 0 ..< n:
    for j in 0 ..< n:
      if not act[i] or not act[j]:
        sc.mMat[i * n + j] = if i == j: 1.0 else: 0.0
      else:
        sc.mMat[i * n + j] = (if i == j: sc.a64[i] else: 0.0) - sc.rSqrt[i] * sij(i, j) * sc.rSqrt[j]
      sc.lMat[i * n + j] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = sc.mMat[i * n + j]
      for k in 0 ..< j: s -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if not (s > 1e-30): return false
        sc.lMat[i * n + j] = sqrt(s)
      else:
        sc.lMat[i * n + j] = s / sc.lMat[j * n + j]
  template solveM() =
    for i in 0 ..< n:
      var s = sc.rhs[i]
      for k in 0 ..< i: s -= sc.lMat[i * n + k] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
    for i in countdown(n - 1, 0):
      var s = sc.sol[i]
      for k in (i + 1) ..< n: s -= sc.lMat[k * n + i] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
  for k in 0 ..< n * n: outW[k] = T(0)
  for j in 0 ..< n:
    if not act[j]: continue
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * sij(i, j)
    solveM()
    for i in 0 ..< n:
      if not act[i]: continue
      var corr = 0.0
      for k in 0 ..< n:
        corr += sij(i, k) * sc.rSqrt[k] * sc.sol[k]
      outW[i * n + j] = T(max(0.0, sc.e64[i] * (sij(i, j) + corr) * sc.e64[j]))
  for i in 0 ..< n:
    outW[i * n + i] = T(0)
    for j in (i + 1) ..< n:
      let avg = T(0.5) * (outW[i * n + j] + outW[j * n + i])
      outW[i * n + j] = avg
      outW[j * n + i] = avg
  for i in 0 ..< n:
    sc.rhs[i] = sc.rSqrt[i] * sc.sa[i]
  solveM()
  for i in 0 ..< n:
    if not act[i]:
      outWa[i] = T(0)
      continue
    var corr = 0.0
    for k in 0 ..< n:
      corr += sij(i, k) * sc.rSqrt[k] * sc.sol[k]
    outWa[i] = T(max(0.0, sc.e64[i] * (sc.sa[i] + corr)))
  true

proc buildGrayBodyExchangeMatrixZeroAlloc*[T: SomeFloat](
  areas: openArray[T];
  emissivity: openArray[T];
  symS: openArray[T];
  n: int;
  outW: var seq[T];
  outWa: var seq[T];
  sc: var RadiativeEnclosureScratch;
): bool =
  ## Zero-allocation singularity-free symmetrized Gebhart-Oppenheim gray-body exchange matrix W
  ## and ambient exchange vector w_a via float64-promoted dense SPD Cholesky using pre-sized scratch.
  if outW.len < n * n: outW.setLen(n * n)
  if outWa.len < n: outWa.setLen(n)
  if n <= 0:
    return true
  ensureEnclosureScratch(sc, n)
  var anyInactive = false
  for i in 0 ..< n:
    if max(0.0, float64(areas[i])) <= MinActiveRadiativePatchArea: anyInactive = true
  if anyInactive:
    return buildGrayBodyExchangeMatrixMasked(areas, emissivity, symS, n, outW, outWa, sc)
  for i in 0 ..< n:
    sc.a64[i] = max(0.0, float64(areas[i]))
    sc.e64[i] = clamp(float64(emissivity[i]), 0.0, 1.0)
    sc.rSqrt[i] = sqrt(max(0.0, 1.0 - sc.e64[i]))
    var rs = 0.0
    for j in 0 ..< n: rs += max(0.0, float64(symS[i * n + j]))
    sc.sa[i] = max(0.0, sc.a64[i] - rs)
  for i in 0 ..< n:
    for j in 0 ..< n:
      let sij = max(0.0, float64(symS[i * n + j]))
      sc.mMat[i * n + j] = (if i == j: sc.a64[i] else: 0.0) - sc.rSqrt[i] * sij * sc.rSqrt[j]
      sc.lMat[i * n + j] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = sc.mMat[i * n + j]
      for k in 0 ..< j: s -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if s <= 1e-30: return false
        sc.lMat[i * n + j] = sqrt(s)
      else:
        sc.lMat[i * n + j] = s / sc.lMat[j * n + j]

  template solveCholesky() =
    for i in 0 ..< n:
      var s = sc.rhs[i]
      for k in 0 ..< i: s -= sc.lMat[i * n + k] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
    for i in countdown(n - 1, 0):
      var s = sc.sol[i]
      for k in (i + 1) ..< n: s -= sc.lMat[k * n + i] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]

  for j in 0 ..< n:
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * max(0.0, float64(symS[i * n + j]))
    solveCholesky()
    for i in 0 ..< n:
      var corr = 0.0
      for k in 0 ..< n:
        corr += max(0.0, float64(symS[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
      let wij = sc.e64[i] * (max(0.0, float64(symS[i * n + j])) + corr) * sc.e64[j]
      outW[i * n + j] = T(max(0.0, wij))
  for i in 0 ..< n:
    outW[i * n + i] = T(0)
    for j in (i + 1) ..< n:
      let avg = T(0.5) * (outW[i * n + j] + outW[j * n + i])
      outW[i * n + j] = avg
      outW[j * n + i] = avg
  for i in 0 ..< n:
    sc.rhs[i] = sc.rSqrt[i] * sc.sa[i]
  solveCholesky()
  for i in 0 ..< n:
    var corr = 0.0
    for k in 0 ..< n:
      corr += max(0.0, float64(symS[i * n + k])) * sc.rSqrt[k] * sc.sol[k]
    outWa[i] = T(max(0.0, sc.e64[i] * (sc.sa[i] + corr)))
  true

# --- Note 102: Temperature-Dependent Friction, Thermal Softening & Archard Wear ---

type
  ThermalFrictionKind* = enum
    tfmNone,         ## Disabled: constant mu0
    tfmSigmoidFade,  ## Smooth sigmoid transition mu0 -> muHigh around tTrans (brake fade / warm grip)
    tfmArrhenius,    ## Arrhenius activated friction muHigh + (mu0 - muHigh)*exp(Ea/R*(1/T - 1/Tref))
    tfmJohnsonCook   ## Johnson-Cook power softening muHigh + (mu0 - muHigh)*(1 - T*^m)

  ThermalFrictionModel*[T: SomeFloat] = object
    kind*: ThermalFrictionKind
    muHigh*: T      ## High-temperature asymptotic friction coefficient
    tTrans*: T      ## Transition temperature (K) for tfmSigmoidFade
    tempWidth*: T   ## Transition half-width (K) for tfmSigmoidFade
    eaOverR*: T     ## Activation temperature E_a / R (K) for tfmArrhenius
    tRef*: T        ## Reference temperature (K) for tfmArrhenius / tfmJohnsonCook
    tMelt*: T       ## Melting temperature (K) for tfmJohnsonCook
    jcM*: T         ## Johnson-Cook exponent m > 0
    muMax*: T       ## Upper safety clamp (<= 0 defaults to 10)

  ThermalSofteningKind* = enum
    tsmNone,            ## Disabled: phi(T) = 1
    tsmGlassLogSigmoid, ## Log-linear glass transition between phiMax and phiMin
    tsmGlassLinSigmoid, ## Linear sigmoid glass transition between phiMax and phiMin
    tsmJohnsonCook,     ## Johnson-Cook thermal softening
    tsmLinearClamped,   ## Linear clamped softening 1 - alphaE*(T - tRef)
    tsmEntropicRubber   ## Gough-Joule entropic elastomer: phi(T) = clamp(T / tRef, phiMin, phiMax)

  ThermalSofteningModel*[T: SomeFloat] = object
    kind*: ThermalSofteningKind
    phiMin*: T      ## Minimum stiffness scale (clamped >= 1e-6)
    phiMax*: T      ## Maximum stiffness scale (clamped >= phiMin)
    tGlass*: T      ## Glass transition temperature T_g (K)
    tempWidth*: T   ## Transition width (K)
    tRef*: T        ## Reference temperature (K)
    tMelt*: T       ## Melting temperature (K)
    jcM*: T         ## Johnson-Cook exponent m > 0
    alphaE*: T      ## Linear softening coefficient (1/K)

func defaultThermalFrictionModel*[T: SomeFloat](): ThermalFrictionModel[T] {.inline.} =
  ThermalFrictionModel[T](
    kind: tfmNone,
    muHigh: T(0),
    tTrans: T(400),
    tempWidth: T(25),
    eaOverR: T(0),
    tRef: T(300),
    tMelt: T(1000),
    jcM: T(1),
    muMax: T(10),
  )

func defaultThermalSofteningModel*[T: SomeFloat](): ThermalSofteningModel[T] {.inline.} =
  ThermalSofteningModel[T](
    kind: tsmNone,
    phiMin: T(0.01),
    phiMax: T(1),
    tGlass: T(350),
    tempWidth: T(15),
    tRef: T(300),
    tMelt: T(1000),
    jcM: T(1),
    alphaE: T(0),
  )

func safeSigmoidThermal[T: SomeFloat](x: T): T {.inline.} =
  let xc = clamp(x, T(-40), T(40))
  if xc >= T(0):
    let e = exp(-xc)
    e / (T(1) + e)
  else:
    let e = exp(xc)
    T(1) / (T(1) + e)

func evalInterfaceTemp*[T: SomeFloat](tA, tB, eA, eB, kA, kB: T): T {.inline.} =
  ## Effusivity-weighted contact interface temperature T_int = (eA*tA + eB*tB)/(eA + eB),
  ## falling back to conductivity weighting and then arithmetic mean.
  let eSum = eA + eB
  if eSum > T(0):
    return (eA * tA + eB * tB) / eSum
  let kSum = kA + kB
  if kSum > T(0):
    return (kA * tA + kB * tB) / kSum
  T(0.5) * (tA + tB)

func evalThermalFriction*[T: SomeFloat](m: ThermalFrictionModel[T]; mu0, temp: T): T =
  ## Evaluates overflow-safe non-negative temperature-dependent friction coefficient mu(T).
  if m.kind == tfmNone:
    return max(T(0), mu0)
  let cap = if m.muMax > T(0): m.muMax else: T(10)
  case m.kind
  of tfmNone:
    max(T(0), mu0)
  of tfmSigmoidFade:
    let tw = max(m.tempWidth, T(1e-6))
    clamp(m.muHigh + (mu0 - m.muHigh) * safeSigmoidThermal((temp - m.tTrans) / tw), T(0), cap)
  of tfmArrhenius:
    let tSafe = max(temp, T(1))
    let tRef = max(m.tRef, T(1))
    let ex = clamp(m.eaOverR * (T(1) / tSafe - T(1) / tRef), T(-40), T(40))
    clamp(m.muHigh + (mu0 - m.muHigh) * exp(ex), T(0), cap)
  of tfmJohnsonCook:
    let span = max(m.tMelt - m.tRef, T(1e-6))
    let ts = clamp((temp - m.tRef) / span, T(0), T(1))
    let pw = if m.jcM > T(0): pow(ts, m.jcM) else: ts
    clamp(m.muHigh + (mu0 - m.muHigh) * (T(1) - pw), T(0), cap)

func combineThermalFriction*[T: SomeFloat](
  mA: ThermalFrictionModel[T]; mu0A, tA, eA, kA: T;
  mB: ThermalFrictionModel[T]; mu0B, tB, eB, kB: T;
): T {.inline.} =
  ## Pair-specific geometric-mean friction evaluated at effusivity-weighted interface temp T_int.
  ## Bit-identical to sqrt(max(0, mu0A * mu0B)) when both models are tfmNone.
  if mA.kind == tfmNone and mB.kind == tfmNone:
    return sqrt(max(T(0), mu0A * mu0B))
  let tInt = evalInterfaceTemp(tA, tB, eA, eB, kA, kB)
  let muA = evalThermalFriction(mA, mu0A, tInt)
  let muB = evalThermalFriction(mB, mu0B, tInt)
  sqrt(max(T(0), muA * muB))

func evalStiffnessScale*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T =
  ## Dimensionless elastic stiffness multiplier phi(T) in [phiMin, phiMax].
  if m.kind == tsmNone:
    return T(1)
  let lo = max(m.phiMin, T(1e-6))
  let hi = max(m.phiMax, lo)
  case m.kind
  of tsmNone:
    T(1)
  of tsmGlassLogSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = safeSigmoidThermal((temp - m.tGlass) / tw)
    exp(ln(lo) + (ln(hi) - ln(lo)) * s)
  of tsmGlassLinSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = safeSigmoidThermal((temp - m.tGlass) / tw)
    lo + (hi - lo) * s
  of tsmJohnsonCook:
    let span = max(m.tMelt - m.tRef, T(1e-6))
    let ts = clamp((temp - m.tRef) / span, T(0), T(1))
    let pw = if m.jcM > T(0): pow(ts, m.jcM) else: ts
    lo + (hi - lo) * (T(1) - pw)
  of tsmLinearClamped:
    clamp(T(1) - m.alphaE * (temp - m.tRef), lo, hi)
  of tsmEntropicRubber:
    let tRef = max(m.tRef, T(1e-6))
    clamp(temp / tRef, lo, hi)

func evalStiffnessDeriv*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T =
  ## Analytic derivative d(phi)/dT (1/K) for the discrete enthalpy tangent C_eff.
  if m.kind == tsmNone:
    return T(0)
  let lo = max(m.phiMin, T(1e-6))
  let hi = max(m.phiMax, lo)
  case m.kind
  of tsmNone:
    T(0)
  of tsmGlassLogSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = safeSigmoidThermal((temp - m.tGlass) / tw)
    let phi = exp(ln(lo) + (ln(hi) - ln(lo)) * s)
    -phi * (ln(hi) - ln(lo)) * s * (T(1) - s) / tw
  of tsmGlassLinSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = safeSigmoidThermal((temp - m.tGlass) / tw)
    -(hi - lo) * s * (T(1) - s) / tw
  of tsmJohnsonCook:
    let span = max(m.tMelt - m.tRef, T(1e-6))
    let ts = (temp - m.tRef) / span
    if ts <= T(1e-12) or ts >= T(1):
      T(0)
    else:
      let mm = if m.jcM > T(0): m.jcM else: T(1)
      -(hi - lo) * mm * pow(ts, mm - T(1)) / span
  of tsmLinearClamped:
    let raw = T(1) - m.alphaE * (temp - m.tRef)
    if raw <= lo or raw >= hi: T(0) else: -m.alphaE
  of tsmEntropicRubber:
    let tRef = max(m.tRef, T(1e-6))
    let raw = temp / tRef
    if raw <= lo or raw >= hi: T(0) else: T(1) / tRef

func evalStiffnessDeriv2*[T: SomeFloat](m: ThermalSofteningModel[T]; temp: T): T =
  ## Analytic second derivative d^2(phi)/dT^2 (1/K^2) for Helmholtz thermoelastic heat capacity C_F.
  if m.kind == tsmNone:
    return T(0)
  let lo = max(m.phiMin, T(1e-6))
  let hi = max(m.phiMax, lo)
  case m.kind
  of tsmNone, tsmLinearClamped, tsmEntropicRubber:
    T(0)
  of tsmGlassLogSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = safeSigmoidThermal((temp - m.tGlass) / tw)
    let logSpan = ln(hi) - ln(lo)
    let phi = exp(ln(lo) + logSpan * s)
    let s1ms = s * (T(1) - s)
    phi * logSpan * s1ms * (logSpan * s1ms + (T(1) - T(2) * s)) / (tw * tw)
  of tsmGlassLinSigmoid:
    let tw = max(m.tempWidth, T(1e-6))
    let s = safeSigmoidThermal((temp - m.tGlass) / tw)
    (hi - lo) * s * (T(1) - s) * (T(1) - T(2) * s) / (tw * tw)
  of tsmJohnsonCook:
    let span = max(m.tMelt - m.tRef, T(1e-6))
    let ts = (temp - m.tRef) / span
    if ts <= T(1e-12) or ts >= T(1):
      T(0)
    else:
      let mm = if m.jcM > T(0): m.jcM else: T(1)
      if mm <= T(1):
        T(0)
      else:
        -(hi - lo) * mm * (mm - T(1)) * pow(ts, mm - T(2)) / (span * span)

func evalArchardWearVolume*[T: SomeFloat](wearCoeff, normalForceSlip, hardness0, phiT: T): T {.inline.} =
  ## Passive Archard wear volume increment dV = K * (F_n * ds) / (H_0 * phi(T)) (m^3).
  if wearCoeff <= T(0) or normalForceSlip <= T(0) or hardness0 <= T(0):
    return T(0)
  wearCoeff * normalForceSlip / max(hardness0 * max(phiT, T(1e-6)), T(1e-30))


# --- Note 106/107: Active Thermal Expansion F_th(T) & Unified Helmholtz SNH Thermoelasticity ---

type
  ThermalExpansionKind* = enum
    texNone,            ## Disabled: theta(T) = 1
    texIsotropicExp,    ## Finite-strain exponential: theta(T) = clamp(exp(alphaL*(T - tRef)), minStretch, maxStretch)
    texIsotropicLinear  ## Linearized isotropic: theta(T) = clamp(1 + alphaL*(T - tRef), minStretch, maxStretch)

  ThermalExpansionModel*[T: SomeFloat] = object
    kind*: ThermalExpansionKind
    alphaL*: T      ## Linear thermal expansion coefficient alpha_L (1/K)
    tRef*: T        ## Reference stress-free temperature T_ref (K)
    minStretch*: T  ## Lower safety clamp (<= 0 defaults to 0.25)
    maxStretch*: T  ## Upper safety clamp (<= minStretch defaults to 4.0)

  SnhStrainSummary* = object
    ## Centered float64-accumulated volume-weighted SNH deformation invariants for O(1) thermal PCG evaluation.
    sumVolDF*: float64   ## sum_e V_{0,e} * (||F_e||_F^2 - 3)
    sumVolDJ1*: float64  ## sum_e V_{0,e} * (det(F_e) - 1)
    sumVolDJ2*: float64  ## sum_e V_{0,e} * (det(F_e) - 1)^2
    totalVol*: float64   ## sum_e V_{0,e}

  SnhThermoEval* = object
    ## Helmholtz free energy E_el, derivatives, internal energy U_el = E_el - T*dE_el/dT,
    ## and Mayer compensation U_comp(T), dU_comp/dT.
    eEl*, dEdT*, d2EdT2*, uEl*, uComp*, dUCompdT*: float64

func defaultThermalExpansionModel*[T: SomeFloat](): ThermalExpansionModel[T] {.inline.} =
  ThermalExpansionModel[T](
    kind: texNone,
    alphaL: T(0),
    tRef: T(300),
    minStretch: T(0.25),
    maxStretch: T(4.0),
  )

func initIsoExpExpansion*[T: SomeFloat](
  alphaL: T;
  tRef: T = T(300);
  minStretch: T = T(0.25);
  maxStretch: T = T(4.0);
): ThermalExpansionModel[T] {.inline.} =
  ThermalExpansionModel[T](
    kind: texIsotropicExp,
    alphaL: alphaL,
    tRef: tRef,
    minStretch: minStretch,
    maxStretch: maxStretch,
  )

func initIsoLinearExpansion*[T: SomeFloat](
  alphaL: T;
  tRef: T = T(300);
  minStretch: T = T(0.25);
  maxStretch: T = T(4.0);
): ThermalExpansionModel[T] {.inline.} =
  ThermalExpansionModel[T](
    kind: texIsotropicLinear,
    alphaL: alphaL,
    tRef: tRef,
    minStretch: minStretch,
    maxStretch: maxStretch,
  )

func evalThermalStretch*[T: SomeFloat](m: ThermalExpansionModel[T]; temp: T): T {.inline.} =
  ## Evaluates isotropic thermal stretch theta(T) > 0. Returns exact T(1) when disabled.
  if m.kind == texNone or m.alphaL == T(0):
    return T(1)
  let dT = temp - m.tRef
  let raw =
    if m.kind == texIsotropicExp:
      T(exp(clamp(float64(m.alphaL) * float64(dT), -10.0, 10.0)))
    else:
      T(1) + m.alphaL * dT
  let lo = if m.minStretch > T(0): m.minStretch else: T(0.25)
  let hi = if m.maxStretch > lo: m.maxStretch else: T(4.0)
  clamp(raw, lo, hi)

func evalThermalStretchRate*[T: SomeFloat](m: ThermalExpansionModel[T]; temp: float64): float64 {.inline.} =
  ## Evaluates logarithmic stretch rate alpha_eff(T) = (1 / theta) * d(theta)/dT (1/K).
  if m.kind == texNone or m.alphaL == T(0):
    return 0.0
  let a = float64(m.alphaL)
  let dT = temp - float64(m.tRef)
  let lo = if m.minStretch > T(0): float64(m.minStretch) else: 0.25
  let hi = if m.maxStretch > T(lo): float64(m.maxStretch) else: 4.0
  if m.kind == texIsotropicExp:
    let raw = exp(clamp(a * dT, -10.0, 10.0))
    if raw <= lo or raw >= hi: return 0.0
    a
  else:
    let raw = 1.0 + a * dT
    if raw <= lo or raw >= hi: return 0.0
    a / raw

func evalSnhThermoO1*[T: SomeFloat](
  sum: SnhStrainSummary;
  mu0, lam0, temp, phi, dPhi, d2Phi: float64;
  expModel: ThermalExpansionModel[T];
  useMayerComp: bool = true;
): SnhThermoEval =
  ## O(1) float64-promoted evaluation of SNH Helmholtz elastic free energy E_el(F, T),
  ## entropy derivative dE_el/dT, heat-capacity curvature d^2E_el/dT^2, internal energy U_el,
  ## and Mayer compensation U_comp(T) from pre-reduced centered strain summary invariants.
  if sum.totalVol <= 0.0 or mu0 <= 0.0 or lam0 <= 0.0:
    return SnhThermoEval()
  let gamma = 1.0 + mu0 / lam0
  let vTot = sum.totalVol
  let alphaEff = evalThermalStretchRate(expModel, temp)
  var r, u, s: float64
  if expModel.kind == texIsotropicExp and expModel.alphaL != T(0):
    let x = clamp(-float64(expModel.alphaL) * (temp - float64(expModel.tRef)), -10.0, 10.0)
    let lo = if expModel.minStretch > T(0): float64(expModel.minStretch) else: 0.25
    let hi = if expModel.maxStretch > T(lo): float64(expModel.maxStretch) else: 4.0
    let thetaRaw = exp(-x)
    if thetaRaw <= lo or thetaRaw >= hi:
      let theta = clamp(thetaRaw, lo, hi)
      s = 1.0 / theta; r = s - 1.0; u = s * s * s - 1.0
    else:
      if abs(x) < 1e-4:
        r = x * (1.0 + x * (0.5 + x * (1.0 / 6.0 + x / 24.0)))
        let x3 = 3.0 * x
        u = x3 * (1.0 + x3 * (0.5 + x3 * (1.0 / 6.0 + x3 / 24.0)))
      else:
        r = exp(x) - 1.0
        u = exp(3.0 * x) - 1.0
      s = 1.0 + r
  else:
    let theta = float64(evalThermalStretch(expModel, T(temp)))
    s = 1.0 / theta; r = s - 1.0; u = s * s * s - 1.0
  let s2 = s * s; let s3 = s2 * s; let s6 = s3 * s3

  let w0 =
    0.5 * mu0 * s2 * sum.sumVolDF +
    0.5 * lam0 * s6 * sum.sumVolDJ2 +
    (lam0 * u - mu0) * s3 * sum.sumVolDJ1 +
    0.5 * (lam0 * u * u - mu0 * r * r * (3.0 + 2.0 * r)) * vTot

  let virial0 =
    mu0 * s2 * sum.sumVolDF +
    3.0 * lam0 * s6 * sum.sumVolDJ2 +
    3.0 * (lam0 * (2.0 * s3 - 1.0) - mu0) * s3 * sum.sumVolDJ1 +
    3.0 * (lam0 * s3 * u - mu0 * s2 * r) * vTot

  let dW0dT = -alphaEff * virial0
  let sumF2 = sum.sumVolDF + 3.0 * vTot
  let sumJ2 = sum.sumVolDJ2 + 2.0 * sum.sumVolDJ1 + vTot
  let sumJ1 = sum.sumVolDJ1 + vTot
  let d2W0dT2 =
    if alphaEff != 0.0:
      alphaEff * alphaEff * (2.0 * mu0 * s2 * sumF2 + 9.0 * lam0 * (2.0 * s6 * sumJ2 - gamma * s3 * sumJ1))
    else:
      0.0

  let eEl = phi * w0
  let dEdT = dPhi * w0 + phi * dW0dT
  let d2EdT2 = d2Phi * w0 + 2.0 * dPhi * dW0dT + phi * d2W0dT2

  var uComp = 0.0
  var dUCompdT = 0.0
  if useMayerComp and expModel.kind != texNone and expModel.alphaL != T(0):
    let kSnh = max(0.0, lam0 - mu0 / 3.0)
    let a = float64(expModel.alphaL)
    let cMayer = 9.0 * kSnh * vTot * a * a
    let tR = float64(expModel.tRef)
    uComp = 0.5 * cMayer * (temp * temp - tR * tR)
    dUCompdT = cMayer * temp

  SnhThermoEval(
    eEl: eEl, dEdT: dEdT, d2EdT2: d2EdT2,
    uEl: eEl - temp * dEdT,
    uComp: uComp, dUCompdT: dUCompdT,
  )

# ==============================================================================
# Build Slice 28 (Notes 109, 110, 111): Participating-Media Fluid Radiation
# (absorptanceSafe, Hottel-Gebhart zones, P1/Rosseland) & Active-Patch Masking
# ==============================================================================


const
  MaxWsggBands* = 5          ## Slice 30: band 0 = clear gas (K_0 = 0), bands 1..4 = absorbing gray gases
  PerfectMirrorEps* = 1e-12  ## Slice 30: 1 - rho_s <= PerfectMirrorEps -> perfect mirror (J_d = 0, masked)

type
  WsggPresetKind* = enum
    wpkGrayExact,       ## 1 absorbing band with a_1 = 1, a_0 = 0 (exact Slice 28/29 reduction)
    wpkSmithCO2,        ## Smith et al. (1982) Table 7: pure CO2 (P_w/P_c = 0)
    wpkSmithH2ODilute,  ## Smith et al. (1982) Table 7: pure H2O, P_w -> 0
    wpkSmithH2O1Atm,    ## Smith et al. (1982) Table 7: pure H2O, P_w = 1 atm
    wpkSmithRatio1,     ## Smith et al. (1982) Table 7: P_w/P_c = 1 (oil combustion)
    wpkSmithRatio2      ## Smith et al. (1982) Table 7: P_w/P_c = 2 (methane combustion)

  WsggWeightKind* = enum
    wwkPolynomial,  ## Smith et al. (1982) / Gauss-Planck cubic polynomial weights (default)
    wwkPlanckBands  ## Exact Planck fractional blackbody band partition (Slice 34)

  WsggModel*[T: SomeFloat] = object
    nAbsBands*: int                                  ## J in 0..4 (0 = legacy gray fast path)
    kBand*: array[MaxWsggBands, T]                   ## K_k [atm^-1 m^-1], kBand[0] = 0
    bPoly*: array[MaxWsggBands, array[4, float64]]   ## cubic poly coeffs for a_k(T), k=1..J
    tMin*, tMax*: float64                            ## valid clamp range [600, 2400] K
    pWcDefault*: T                                   ## default P_w + P_c [atm]
    weightKind*: WsggWeightKind                      ## Slice 34: polynomial (default) or exact Planck bands
    planckCutoffsUm*: array[MaxWsggBands, float64]   ## Slice 34: interior band cutoffs [um] for b=0..nAbsBands-1
    repLambdaUm*: array[MaxWsggBands, float64]       ## Slice 34: representative wavelengths [um] for b=0..nAbsBands

  ParticipatingMediaKind* = enum
    pmkNone,          ## Transparent vacuum (default; bit-identical to Slice 27)
    pmkGrayUniform,   ## Spatially uniform gray absorption kappa_a (1/m)
    pmkGrayVoxelDda,  ## Heterogeneous 3D Amanatides-Woo DDA voxel grid
    pmkP1Diffusion    ## Optically-thick P1/Rosseland conservative T^4 fluid-fluid diffusion

  ParticipatingMediaDef*[T: SomeFloat] = object
    kind*: ParticipatingMediaKind
    absorptionKappa*: T          ## Gray absorption coefficient kappa_a (1/m, >= 0)
    extinctionBeta*: T           ## Rosseland extinction beta_R = kappa_a + sigma_s*(1-g) (1/m, >= 0)
    enableP1FluidDiffusion*: bool ## Enables conservative T^4 P1/Rosseland fluid-fluid exchange
    enableFluxLimiter*: bool     ## Slice 29: Levermore-Pomraning blackbody cap (default false for Slice 28 bit-identity)
    scatteringSigma*: T   ## Slice 30: scattering coefficient sigma_s (1/m, >= 0)
    asymmetryG*: T        ## Slice 30: Henyey-Greenstein asymmetry g in (-1, 1)
    wsgg*: WsggModel[T]          ## Slice 30: WSGGM non-gray model (nAbsBands == 0 = legacy gray fast path)

  HottelZoneScratch* = object
    capN*, capM*: int
    a64*, e64*, rSqrt*, sa*, d*, rhs*, sol*: seq[float64]
    s64*, mMat*, lMat*, sg64*: seq[float64]
    active*: seq[bool]
    # Slice 30: zero-alloc specular weighted Sinkhorn & Hottel-Gebhart scratch
    c64*, target64*, rhoD64*, solGas64*: seq[float64]

func defaultParticipatingMedia*[T: SomeFloat](): ParticipatingMediaDef[T] {.inline.} =
  ## Transparent vacuum default (participating-media radiation disabled).
  ParticipatingMediaDef[T](kind: pmkNone, absorptionKappa: T(0), extinctionBeta: T(0),
                           enableP1FluidDiffusion: false, enableFluxLimiter: false,
                           scatteringSigma: T(0), asymmetryG: T(0))

func hasParticipatingP1*[T: SomeFloat](pm: ParticipatingMediaDef[T]): bool {.inline.} =
  ## True when optically-thick P1/Rosseland fluid-fluid radiative diffusion is active.
  pm.enableP1FluidDiffusion and pm.kind != pmkNone and
    (pm.extinctionBeta > T(0) or pm.absorptionKappa > T(0) or pm.scatteringSigma > T(0) or pm.wsgg.nAbsBands > 0)

func absorptanceSafe*[T: SomeFloat](tau: T): T {.inline.} =
  ## Pure-Nim, zero-FFI precision-safe 1 - exp(-tau) without cancellation at small tau.
  ## 12-term Horner Taylor series in float64 for tau < 0.25 (truncation < 2.4e-18),
  ## 1 - exp(-tau) otherwise. Negative tau returns 0.
  if tau <= T(0): return T(0)
  let x = float64(tau)
  if x < 0.25:
    let res = x * (1.0 - x * (0.5 - x * (1.0/6.0 - x * (1.0/24.0 -
              x * (1.0/120.0 - x * (1.0/720.0 - x * (1.0/5040.0 -
              x * (1.0/40320.0 - x * (1.0/362880.0 - x * (1.0/3628800.0 -
              x * (1.0/39916800.0 - x * (1.0/479001600.0))))))))))))
    return T(res)
  T(1.0 - exp(-x))

func evalRosselandRadConductivity*[T: SomeFloat](temp, extinctionBeta: T): T {.inline.} =
  ## Rosseland radiative conductivity k_rad(T) = 16 sigma T^3 / (3 beta_R).
  if extinctionBeta <= T(0): return T(0)
  let t = max(T(0), temp)
  T(16.0 * StefanBoltzmannSigma) * t * t * t / (T(3) * extinctionBeta)

proc ensureHottelScratch*(sc: var HottelZoneScratch; n, m: int) =
  ## Pre-allocates float64 scratch buffers for zero-alloc participating-media solves.
  let nn = max(1, n)
  let mm = max(1, m)
  if sc.capN < nn: sc.capN = nn
  if sc.capM < mm: sc.capM = mm
  let cn = sc.capN
  let cm = sc.capM
  template grow(s: untyped; k: int) =
    if s.len < k: s.setLen(k)
  grow(sc.a64, cn); grow(sc.e64, cn); grow(sc.rSqrt, cn); grow(sc.sa, cn)
  grow(sc.d, cn); grow(sc.rhs, cn); grow(sc.sol, cn); grow(sc.active, cn)
  grow(sc.s64, cn * cn); grow(sc.mMat, cn * cn); grow(sc.lMat, cn * cn)
  grow(sc.sg64, cn * cm)
  grow(sc.c64, cn); grow(sc.target64, cn); grow(sc.rhoD64, cn)
  grow(sc.solGas64, cm * cn)

proc projectParticipatingClosureZeroAlloc*[T: SomeFloat](
  areas, rawStau, rawSsg, rawSa: openArray[T];
  n, m: int; closedEnclosure: bool;
  outStau, outSsg, outSa: var seq[T];
  sc: var HottelZoneScratch;
  maxIters: int = 500; tol: float64 = 1e-13;
): tuple[iters: int, maxClosureErr: float64] =
  ## Symmetrizes direct transmitted exchange areas S_tau and projects exact row closure
  ## sum_j S_tau_ij + sum_g S_sg_ig + S_a_i = A_i for active patches.
  ## Closed vacuum (remainder <= 1e-30) falls back to full symmetric Sinkhorn-Knopp.
  ## Inactive patches (A <= 1e-12) are masked to zero rows/cols.
  let mm = max(1, m)
  if outStau.len < n * n: outStau.setLen(n * n)
  if outSsg.len < n * mm: outSsg.setLen(n * mm)
  if outSa.len < n: outSa.setLen(n)
  if n <= 0:
    return (0, 0.0)
  ensureHottelScratch(sc, n, m)
  var anyInactive = false
  for i in 0 ..< n:
    let a = max(0.0, float64(areas[i]))
    sc.active[i] = a > MinActiveRadiativePatchArea
    if not sc.active[i]: anyInactive = true
    sc.a64[i] = if sc.active[i]: a else: 0.0
  for i in 0 ..< n:
    for j in i ..< n:
      var sym = 0.0
      if sc.active[i] and sc.active[j]:
        sym = 0.5 * (max(0.0, float64(rawStau[i * n + j])) + max(0.0, float64(rawStau[j * n + i])))
      sc.s64[i * n + j] = sym
      sc.s64[j * n + i] = sym

  var totalRawRem = 0.0
  for i in 0 ..< n:
    if not sc.active[i]: continue
    for g in 0 ..< m:
      totalRawRem += max(0.0, float64(rawSsg[i * m + g]))
    if not closedEnclosure and i < rawSa.len:
      totalRawRem += max(0.0, float64(rawSa[i]))

  var iters = 0
  if closedEnclosure and totalRawRem <= 1e-30:
    for iter in 0 ..< maxIters:
      iters = iter + 1
      var maxErr = 0.0
      var anyScale = false
      for i in 0 ..< n:
        var rs = 0.0
        for j in 0 ..< n: rs += sc.s64[i * n + j]
        if not sc.active[i] or rs <= 0.0:
          sc.d[i] = 1.0
        else:
          maxErr = max(maxErr, abs(rs - sc.a64[i]) / sc.a64[i])
          sc.d[i] = sqrt(sc.a64[i] / rs)
          anyScale = true
      if not anyScale or maxErr <= tol: break
      for i in 0 ..< n:
        let di = sc.d[i]
        for j in i ..< n:
          let v = di * sc.s64[i * n + j] * sc.d[j]
          sc.s64[i * n + j] = v
          sc.s64[j * n + i] = v
  else:
    for iter in 0 ..< maxIters:
      iters = iter + 1
      var violated = false
      for i in 0 ..< n:
        if not sc.active[i]: continue
        var rs = 0.0
        for j in 0 ..< n: rs += sc.s64[i * n + j]
        if rs > sc.a64[i] * (1.0 + 1e-13) and rs > 0.0:
          violated = true
          let s = sqrt(sc.a64[i] / rs)
          for j in 0 ..< n:
            sc.s64[i * n + j] *= s
            sc.s64[j * n + i] *= s
      if not violated: break

  var maxClosure = 0.0
  for i in 0 ..< n:
    if not sc.active[i]:
      for g in 0 ..< m: outSsg[i * mm + g] = T(0)
      outSa[i] = T(0)
      continue
    var rsTau = 0.0
    for j in 0 ..< n: rsTau += sc.s64[i * n + j]
    let rem = max(0.0, sc.a64[i] - rsTau)
    var rawRem = 0.0
    for g in 0 ..< m: rawRem += max(0.0, float64(rawSsg[i * m + g]))
    let rawA = if closedEnclosure or i >= rawSa.len: 0.0 else: max(0.0, float64(rawSa[i]))
    rawRem += rawA
    var sgSum = 0.0
    if rawRem > 1e-30:
      let s = rem / rawRem
      for g in 0 ..< m:
        let v = max(0.0, float64(rawSsg[i * m + g])) * s
        outSsg[i * mm + g] = T(v)
        sgSum += v
      outSa[i] = T(rawA * s)
      sgSum += rawA * s
    elif closedEnclosure and totalRawRem <= 1e-30:
      for g in 0 ..< m: outSsg[i * mm + g] = T(0)
      outSa[i] = T(0)
    else:
      for g in 0 ..< m: outSsg[i * mm + g] = T(0)
      outSa[i] = if closedEnclosure: T(0) else: T(rem)
      if not closedEnclosure: sgSum = rem
    if not (closedEnclosure and totalRawRem <= 1e-30):
      maxClosure = max(maxClosure, abs(rsTau + sgSum - sc.a64[i]) / sc.a64[i])
    else:
      maxClosure = max(maxClosure, abs(rsTau - sc.a64[i]) / sc.a64[i])
  for k in 0 ..< n * n:
    outStau[k] = T(sc.s64[k])
  (iters, maxClosure)

proc buildHottelGebhartZeroAlloc*[T: SomeFloat](
  areas, emissivity, symStau, symSsg, symSa: openArray[T];
  n, m: int;
  outSS, outSG, outGG, outSA, outGA: var seq[T];
  sc: var HottelZoneScratch;
): bool =
  ## Singularity-free symmetrized Hottel-Gebhart total exchange areas
  ## SS (n x n), SG (n x m), GG^refl (m x m), SA (n), GA^refl (m) via one float64
  ## Cholesky factorization of M = A - R S_tau R. Inactive patches are pinned
  ## (M_ii = 1, M_ij = 0) and contribute zero exchange.
  let mm = max(1, m)
  if outSS.len < n * n: outSS.setLen(n * n)
  if outSG.len < n * mm: outSG.setLen(n * mm)
  if outGG.len < mm * mm: outGG.setLen(mm * mm)
  if outSA.len < n: outSA.setLen(n)
  if outGA.len < mm: outGA.setLen(mm)
  for k in 0 ..< n * n: outSS[k] = T(0)
  for k in 0 ..< n * mm: outSG[k] = T(0)
  for k in 0 ..< mm * mm: outGG[k] = T(0)
  for k in 0 ..< n: outSA[k] = T(0)
  for k in 0 ..< mm: outGA[k] = T(0)
  if n <= 0: return true
  ensureHottelScratch(sc, n, m)

  for i in 0 ..< n:
    let a = max(0.0, float64(areas[i]))
    sc.active[i] = a > MinActiveRadiativePatchArea
    sc.a64[i] = if sc.active[i]: a else: 0.0
    sc.e64[i] = if sc.active[i]: clamp(float64(emissivity[i]), 0.0, 1.0) else: 0.0
    sc.rSqrt[i] = sqrt(max(0.0, 1.0 - sc.e64[i]))
    sc.sa[i] = if sc.active[i] and i < symSa.len: max(0.0, float64(symSa[i])) else: 0.0
  for i in 0 ..< n:
    for g in 0 ..< m:
      sc.sg64[i * mm + g] = if sc.active[i]: max(0.0, float64(symSsg[i * m + g])) else: 0.0

  template stau(i, j: int): float64 =
    (if sc.active[i] and sc.active[j]: max(0.0, float64(symStau[i * n + j])) else: 0.0)

  for i in 0 ..< n:
    for j in 0 ..< n:
      if not sc.active[i] or not sc.active[j]:
        sc.mMat[i * n + j] = if i == j: 1.0 else: 0.0
      else:
        sc.mMat[i * n + j] = (if i == j: sc.a64[i] else: 0.0) - sc.rSqrt[i] * stau(i, j) * sc.rSqrt[j]
      sc.lMat[i * n + j] = 0.0
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = sc.mMat[i * n + j]
      for k in 0 ..< j: s -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if not (s > 1e-30): return false
        sc.lMat[i * n + j] = sqrt(s)
      else:
        sc.lMat[i * n + j] = s / sc.lMat[j * n + j]

  template solveH() =
    for i in 0 ..< n:
      var s = sc.rhs[i]
      for k in 0 ..< i: s -= sc.lMat[i * n + k] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]
    for i in countdown(n - 1, 0):
      var s = sc.sol[i]
      for k in (i + 1) ..< n: s -= sc.lMat[k * n + i] * sc.sol[k]
      sc.sol[i] = s / sc.lMat[i * n + i]

  # 1. SS = diag(eps) (S_tau + S_tau R M^-1 R S_tau) diag(eps); reuse mMat as K
  for j in 0 ..< n:
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * stau(i, j)
    solveH()
    for i in 0 ..< n:
      var acc = stau(i, j)
      for k in 0 ..< n:
        acc += stau(i, k) * sc.rSqrt[k] * sc.sol[k]
      sc.mMat[i * n + j] = acc
  for i in 0 ..< n:
    for j in i ..< n:
      var w = 0.0
      if sc.active[i] and sc.active[j]:
        w = max(0.0, sc.e64[i] * 0.5 * (sc.mMat[i * n + j] + sc.mMat[j * n + i]) * sc.e64[j])
      outSS[i * n + j] = T(w)
      outSS[j * n + i] = T(w)
    outSS[i * n + i] = T(0)

  # 2. SG and GG^refl
  for g in 0 ..< m:
    for i in 0 ..< n:
      sc.rhs[i] = sc.rSqrt[i] * sc.sg64[i * mm + g]
    solveH()
    for i in 0 ..< n:
      if not sc.active[i]: continue
      var acc = sc.sg64[i * mm + g]
      for k in 0 ..< n:
        acc += stau(i, k) * sc.rSqrt[k] * sc.sol[k]
      outSG[i * mm + g] = T(max(0.0, sc.e64[i] * acc))
    for g2 in 0 ..< m:
      var acc = 0.0
      for k in 0 ..< n:
        acc += sc.sg64[k * mm + g2] * sc.rSqrt[k] * sc.sol[k]
      outGG[g2 * mm + g] = T(max(0.0, acc))
  for g1 in 0 ..< m:
    for g2 in (g1 + 1) ..< m:
      let sym = T(0.5) * (outGG[g1 * mm + g2] + outGG[g2 * mm + g1])
      outGG[g1 * mm + g2] = sym
      outGG[g2 * mm + g1] = sym

  # 3. SA and GA^refl
  for i in 0 ..< n:
    sc.rhs[i] = sc.rSqrt[i] * sc.sa[i]
  solveH()
  for i in 0 ..< n:
    if not sc.active[i]: continue
    var acc = sc.sa[i]
    for k in 0 ..< n:
      acc += stau(i, k) * sc.rSqrt[k] * sc.sol[k]
    outSA[i] = T(max(0.0, sc.e64[i] * acc))
  for g in 0 ..< m:
    var acc = 0.0
    for k in 0 ..< n:
      acc += sc.sg64[k * mm + g] * sc.rSqrt[k] * sc.sol[k]
    outGA[g] = T(max(0.0, acc))
  true

# ============================================================================
# Slice 29: 3-Phase Conservative Enthalpy, C0 Nukiyama Pool Boiling Curve,
#           Vapor-Plume Buoyancy, Semi-Implicit Harmathy/Schiller-Naumann Drag,
#           Ranz-Marshall Subcooled Condensation & Vapor Optical Coupling
# ============================================================================

type
  EnthalpyState3Phase*[T: SomeFloat] = object
    temp*: T               ## Temperature T (K)
    liquidFrac*: T         ## Liquid mass fraction f_l in [0, 1]
    vaporFrac*: T          ## Vapor mass fraction f_v in [0, 1]
    dH_dT*: T              ## Effective specific heat c_eff = dH/dT (J/(kg*K))

  BoilingRegime* = enum
    brSubcooled, brNucleate, brTransition, brFilm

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
    enablePairwiseDrag*: bool ## Optional momentum-conserving pairwise liquid-vapor drag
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

func hasBoilingPhase*[T: SomeFloat](tp: ThermalPhaseDef[T]): bool {.inline.} =
  ## True when the 3-phase vaporization band is enabled (latentHeatVap > 0).
  tp.enabled and tp.latentHeatVap > T(0)

func enthalpyFromTemp3Phase*[T: SomeFloat](
  tp: ThermalPhaseDef[T]; temp: T; vaporFrac: T = T(0)
): T {.inline.} =
  ## Maps temperature T (K) and optional vaporFrac in [0, 1] to 3-phase specific enthalpy H (J/kg).
  ## Falls back bit-identically to enthalpyFromTemp when latentHeatVap <= 0.
  if not hasBoilingPhase(tp):
    return enthalpyFromTemp(tp, temp)
  let cpL = max(tp.specificHeat, T(1e-12))
  let hMeltFull = if tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus: tp.latentHeat else: T(0)
  let hMelt = if hMeltFull > T(0):
    hMeltFull * clamp((temp - tp.tSolidus) / (tp.tLiquidus - tp.tSolidus), T(0), T(1))
  else: T(0)
  let tLo = tp.tBoilLo
  let tHi = max(tLo, tp.tBoilHi)
  let cpV = if tp.specificHeatVapor > T(0): tp.specificHeatVapor else: cpL
  if vaporFrac > T(0) and temp >= tLo - T(1e-6) and temp <= tHi + T(1e-6):
    let fv = clamp(vaporFrac, T(0), T(1))
    let tEff = tLo + fv * (tHi - tLo)
    return cpL * tEff + hMeltFull + tp.latentHeatVap * fv
  if temp < tLo:
    cpL * temp + hMelt
  elif temp <= tHi:
    let fv = if tHi > tLo: clamp((temp - tLo) / (tHi - tLo), T(0), T(1)) else: clamp(vaporFrac, T(0), T(1))
    cpL * temp + hMeltFull + tp.latentHeatVap * fv
  else:
    cpL * tHi + hMeltFull + tp.latentHeatVap + cpV * (temp - tHi)

func evalEnthalpyState3Phase*[T: SomeFloat](
  tp: ThermalPhaseDef[T]; H: T
): EnthalpyState3Phase[T] {.inline.} =
  ## Inverts 3-phase specific enthalpy H (J/kg) -> (temp, liquidFrac, vaporFrac, dH_dT).
  if not hasBoilingPhase(tp):
    let st = evalEnthalpyState(tp, H)
    return EnthalpyState3Phase[T](temp: st.temp, liquidFrac: st.liquidFrac, vaporFrac: T(0), dH_dT: st.dH_dT)
  let cpL = max(tp.specificHeat, T(1e-12))
  let hMeltFull = if tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus: tp.latentHeat else: T(0)
  let tLo = tp.tBoilLo
  let tHi = max(tLo, tp.tBoilHi)
  let cpV = if tp.specificHeatVapor > T(0): tp.specificHeatVapor else: cpL
  let hBoilLo = cpL * tLo + hMeltFull
  let hBoilHi = cpL * tHi + hMeltFull + tp.latentHeatVap
  if H < hBoilLo:
    let st = evalEnthalpyState(tp, H)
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


func advanceEnthalpy3PhasePiecewise*[T: SomeFloat](
  tp: ThermalPhaseDef[T]; hCur, cEff, dT: T
): T {.inline.} =
  ## Advances 3-phase specific enthalpy H by temperature increment dT using exact
  ## piecewise-linear segment crossing across hBoilLo / hBoilHi so exiting a
  ## high-c_eff boiling band never overshoots into liquid or superheated vapor.
  if not hasBoilingPhase(tp):
    return hCur + cEff * dT
  let cpL = max(tp.specificHeat, T(1e-12))
  let hMeltFull = if tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus: tp.latentHeat else: T(0)
  let tLo = tp.tBoilLo
  let tHi = max(tLo, tp.tBoilHi)
  let cpV = if tp.specificHeatVapor > T(0): tp.specificHeatVapor else: cpL
  let hBoilLo = cpL * tLo + hMeltFull
  let hBoilHi = cpL * tHi + hMeltFull + tp.latentHeatVap
  let dTband = tHi - tLo
  let cBoil = if dTband > T(1e-9): cpL + tp.latentHeatVap / dTband else: cpL + tp.latentHeatVap / T(1e-3)
  var h = hCur
  var remT = dT
  # At most 2 segment crossings (liquid <-> boil <-> vapor)
  for _ in 0 ..< 3:
    if abs(remT) <= T(1e-30): break
    if h < hBoilLo or (h == hBoilLo and remT < T(0)):
      let slope = if h < hBoilLo: cEff else: cpL
      let hTry = h + slope * remT
      if remT > T(0) and hTry > hBoilLo:
        remT -= (hBoilLo - h) / max(slope, T(1e-12))
        h = hBoilLo
      else:
        return hTry
    elif h > hBoilHi or (h == hBoilHi and remT > T(0)):
      let hTry = h + cpV * remT
      if remT < T(0) and hTry < hBoilHi:
        remT -= (hBoilHi - h) / max(cpV, T(1e-12))
        h = hBoilHi
      else:
        return hTry
    else:
      let hTry = h + cBoil * remT
      if remT < T(0) and hTry < hBoilLo:
        remT -= (hBoilLo - h) / max(cBoil, T(1e-12))
        h = hBoilLo
      elif remT > T(0) and hTry > hBoilHi:
        remT -= (hBoilHi - h) / max(cBoil, T(1e-12))
        h = hBoilHi
      else:
        return hTry
  h

func evalPhaseConductivity3Phase*[T: SomeFloat](
  tp: ThermalPhaseDef[T]; vaporFrac: T
): T {.inline.} =
  ## Evaluates 3-phase thermal conductivity k(f_v), blending liquid k to vapor k_v.
  if not hasBoilingPhase(tp) or vaporFrac <= T(0):
    return tp.conductivity
  let fv = clamp(vaporFrac, T(0), T(1))
  let kV = if tp.conductivityVapor > T(0): tp.conductivityVapor else: tp.conductivity
  (T(1) - fv) * tp.conductivity + fv * kV

proc precomputeBoilingCurve*[T: SomeFloat](b: var NukiyamaBoilingDef[T]) =
  ## Precomputes C0 Nukiyama boiling curve landmarks in float64 to prevent float32 overflow/underflow.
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
  let rohsTerm = cpL / max(cSf * lv * pow(prL, n), 1e-30)
  b.kNuc64 = muL * lv * cap * (rohsTerm * rohsTerm * rohsTerm)
  b.qChf64 = cZub * lv * rhoV * pow(sig * g * dRho / max(rhoV * rhoV, 1e-30), 0.25)
  b.dTChf64 = cbrt(b.qChf64 / max(b.kNuc64, 1e-30))
  b.qMin64 = 0.09 * lv * rhoV * pow(sig * g * dRho / max((rhoL + rhoV) * (rhoL + rhoV), 1e-30), 0.25)
  b.dTLeid64 = 0.127 * (rhoV * lv / max(kV, 1e-12)) *
               pow(g * dRho / max(rhoL + rhoV, 1e-12), 2.0 / 3.0) *
               sqrt(sig / max(g * dRho, 1e-12)) *
               pow(muV / max(g * dRho, 1e-12), 1.0 / 3.0)
  if b.dTLeid64 <= b.dTChf64 * 1.1:
    b.dTLeid64 = b.dTChf64 * 2.5
  b.transExp64 = ln(b.qMin64 / max(b.qChf64, 1e-30)) / ln(b.dTLeid64 / max(b.dTChf64, 1e-30))
  let filmRef = pow(b.dTLeid64, 0.75) * pow(lv + 0.5 * cpV * b.dTLeid64, 0.25)
  b.filmBase64 = b.qMin64 / max(filmRef, 1e-30)

func defaultNukiyamaBoiling*[T: SomeFloat](): NukiyamaBoilingDef[T] =
  ## Disabled default Nukiyama pool boiling definition.
  NukiyamaBoilingDef[T](
    enabled: false,
    tSat: T(373.15),
    rhoL: T(958.4), rhoV: T(0.5977),
    muL: T(2.82e-4), muV: T(1.23e-5),
    cpL: T(4216.0), cpV: T(2080.0),
    kL: T(0.679), kV: T(0.025),
    latentHeatVap: T(2.257e6),
    sigma: T(0.0589),
    gravityMag: T(9.81),
    cSf: T(0.013),
    prExpN: T(1.0),
    cZuber: T(PI / 24.0),
    emissivityFilm: T(0),
  )

proc waterAtmNukiyamaBoiling*[T: SomeFloat](emissivityFilm: T = T(0)): NukiyamaBoilingDef[T] =
  ## Precomputed 1 atm saturated water on polished copper Nukiyama pool boiling curve.
  result = defaultNukiyamaBoiling[T]()
  result.enabled = true
  result.emissivityFilm = emissivityFilm
  precomputeBoilingCurve(result)

func evalNukiyamaFluxAndMajorant*[T: SomeFloat](
  b: NukiyamaBoilingDef[T]; tWall: T
): tuple[qFlux, hMajorant: T, regime: BoilingRegime] {.inline.} =
  ## Evaluates C0 Nukiyama boiling heat flux q''(W/m^2), Positive Majorant h_maj = max(h_sec, |dq''/dT|) >= 0,
  ## and active BoilingRegime. Preserves SPD PCG even across the negative-slope transition regime.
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
    let dq = b.transExp64 * hSec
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

func defaultVaporPlume*[T: SomeFloat](): VaporPlumeDef[T] =
  ## Disabled default vapor-plume buoyancy, drag, and condensation definition.
  VaporPlumeDef[T](
    buoyancyKind: vbkNone,
    rhoL: T(958.4), rhoV: T(0.5977),
    muL: T(2.82e-4),
    sigma: T(0.0589),
    slipRatio: T(1.0),
    virtualMassCvm: T(0.5),
    bubbleDiameter: T(0.002),
    enableDrag: false,
    enablePairwiseDrag: false,
    enableCondensation: false,
    kL: T(0.679), cpL: T(4216.0),
    tSat: T(373.15),
  )

func evalVoidFraction*[T: SomeFloat](fv, rhoL, rhoV, slipRatio: T): T {.inline.} =
  ## Maps vapor mass fraction f_v in [0, 1] to volume void fraction alpha_v in [0, 1] via Zuber-Findlay / Zivi slip S.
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
  ## PBF-stable void-fraction vapor buoyancy acceleration (bounded <= |g| or <= 2|g|).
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
  ## Harmathy (1960) churn-turbulent distorted-bubble terminal rise speed (m/s).
  let dRho = max(float64(vp.rhoL) - float64(vp.rhoV), 0.0)
  if dRho <= 0.0 or gMag <= T(0): return T(0)
  T(1.53 * pow(float64(gMag) * float64(vp.sigma) * dRho / (float64(vp.rhoL) * float64(vp.rhoL)), 0.25))

func evalSemiImplicitDragFactor*[T: SomeFloat](
  vp: VaporPlumeDef[T]; fv: T; uRelMag, gMag, dt: T
): T {.inline.} =
  ## Unconditionally stable semi-implicit Harmathy / Schiller-Naumann drag damping factor in [0, 1].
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
  let aInt = (6.0 * float64(alphaV) / db) * vPair * 0.25
  T(hCond * aInt)

func defaultVaporOptical*[T: SomeFloat](): VaporOpticalDef[T] =
  ## Disabled default vapor-fraction optical coupling definition.
  VaporOpticalDef[T](
    enabled: false,
    kappaLiquid: T(120.0),
    kappaVapor: T(0.5),
    betaLiquid: T(200.0),
    betaVapor: T(0.5),
    kappaDirtyEps: T(2.0),
    enableFluxLimiter: false,
  )

func evalVaporOpticalKappa*[T: SomeFloat](vo: VaporOpticalDef[T]; alphaV: T): T {.inline.} =
  ## Convex void-fraction-weighted absorption coefficient kappa_a(alpha_v) (1/m).
  let a = clamp(alphaV, T(0), T(1))
  (T(1) - a) * vo.kappaLiquid + a * vo.kappaVapor

func evalVaporOpticalBeta*[T: SomeFloat](vo: VaporOpticalDef[T]; alphaV: T): T {.inline.} =
  ## Convex void-fraction-weighted Rosseland extinction beta_R(alpha_v) (1/m).
  let a = clamp(alphaV, T(0), T(1))
  (T(1) - a) * vo.betaLiquid + a * vo.betaVapor

func evalFluxLimitedP1Weight*[T: SomeFloat](
  wDiff, volI, volJ: T; enableFluxLimiter: bool
): T {.inline.} =
  ## Levermore-Pomraning blackbody flux-limited P1 exchange weight: caps w_eff <= min(V_i, V_j)^(2/3).
  ## Returns wDiff bit-identically when enableFluxLimiter is false.
  if not enableFluxLimiter: return wDiff
  let aEff = pow(float64(min(volI, volJ)), 2.0 / 3.0)
  T(min(float64(wDiff), aEff))

# ==============================================================================
# Build Slice 30 (Notes 117, 118, 119): WSGGM Non-Gray Participating Radiation,
# Anisotropic Scattering (Delta-Eddington / Transport P1) & Specular-Diffuse
# Weighted Sinkhorn-Knopp / Perfect-Mirror-Masked Hottel-Gebhart Exchange
# ==============================================================================

# Verbatim Smith, Shen & Friedman (1982) ASME JHT 104(4) Table 7 coefficients
const SmithWsggTables: array[5, tuple[k: array[3, float64], b: array[3, array[4, float64]]]] = [
  # 0: pure CO2 (RR = 0)
  (
    k: [0.3966, 15.64, 394.3],
    b: [
      [ 0.4334e-1,  2.620e-4, -1.560e-7,  2.565e-11],
      [-0.4814e-1,  2.822e-4, -1.794e-7,  3.274e-11],
      [ 0.5492e-1,  0.1087e-4, -0.3500e-7,  0.9123e-11]
    ]
  ),
  # 1: pure H2O dilute (P_w -> 0)
  (
    k: [0.4098, 6.325, 120.5],
    b: [
      [ 0.5977, -5.119e-4,  3.042e-7, -5.564e-11],
      [ 0.05677, 3.333e-4, -1.967e-7,  2.718e-11],
      [ 0.1800, -2.334e-4,  1.008e-7, -1.454e-11]
    ]
  ),
  # 2: pure H2O 1 atm
  (
    k: [0.4496, 7.113, 119.7],
    b: [
      [ 0.6324, -8.358e-4,  6.135e-7, -13.03e-11],
      [-0.02016, 7.145e-4, -5.212e-7,  9.868e-11],
      [ 0.3500, -5.040e-4,  2.425e-7, -3.888e-11]
    ]
  ),
  # 3: P_w / P_c = 1 (RR = 1/2, oil combustion)
  (
    k: [0.4303, 7.055, 178.1],
    b: [
      [ 0.5150, -2.303e-4,  0.9779e-7, -1.494e-11],
      [ 0.07749, 3.399e-4, -2.297e-7,  3.770e-11],
      [ 0.1907, -1.824e-4,  0.5608e-7, -0.5122e-11]
    ]
  ),
  # 4: P_w / P_c = 2 (RR = 2/3, methane combustion)
  (
    k: [0.4201, 6.516, 131.9],
    b: [
      [ 0.6508, -5.551e-4,  3.029e-7, -5.353e-11],
      [-0.02504, 6.112e-4, -3.882e-7,  6.528e-11],
      [ 0.2718, -3.118e-4,  1.221e-7, -1.612e-11]
    ]
  )
]

func initWsggPreset*[T: SomeFloat](
  kind: WsggPresetKind;
  pWc: T = T(0.3);
  grayKappa: T = T(1.0);
): WsggModel[T] =
  ## Initializes a WSGGM spectral model from verbatim Smith (1982) Table 7 presets
  ## or exact 1-band gray reduction (wpkGrayExact).
  result.tMin = 600.0
  result.tMax = 2400.0
  result.pWcDefault = max(T(0), pWc)
  if kind == wpkGrayExact:
    result.nAbsBands = 1
    result.kBand[0] = T(0)
    result.kBand[1] = max(T(0), grayKappa)
    result.bPoly[1] = [1.0, 0.0, 0.0, 0.0]
    result.pWcDefault = T(1.0)
    return
  let idx = ord(kind) - 1
  result.nAbsBands = 3
  result.kBand[0] = T(0)
  for b in 0 ..< 3:
    result.kBand[b + 1] = T(SmithWsggTables[idx].k[b])
    result.bPoly[b + 1] = SmithWsggTables[idx].b[b]

func initWsggSmithInterpolated*[T: SomeFloat](pH2O, pCO2: T): WsggModel[T] =
  ## Piecewise-linear interpolation of Smith (1982) Table 7 in RR = P_w / (P_w + P_c) in [0, 1]
  ## across nodes {0 (CO2), 1/2 (Ratio1), 2/3 (Ratio2), 1 (H2O 1atm or dilute)}.
  let pw = max(0.0, float64(pH2O))
  let pc = max(0.0, float64(pCO2))
  let pTot = pw + pc
  if pTot <= 1e-15:
    return initWsggPreset[T](wpkSmithCO2, pWc = T(0))
  let rr = clamp(pw / pTot, 0.0, 1.0)
  let h2oPreset = if pw > 0.5: wpkSmithH2O1Atm else: wpkSmithH2ODilute
  var m0, m1: WsggModel[T]
  var alpha: float64
  if rr <= 0.5:
    m0 = initWsggPreset[T](wpkSmithCO2, T(pTot))
    m1 = initWsggPreset[T](wpkSmithRatio1, T(pTot))
    alpha = rr / 0.5
  elif rr <= (2.0 / 3.0):
    m0 = initWsggPreset[T](wpkSmithRatio1, T(pTot))
    m1 = initWsggPreset[T](wpkSmithRatio2, T(pTot))
    alpha = (rr - 0.5) / ((2.0 / 3.0) - 0.5)
  else:
    m0 = initWsggPreset[T](wpkSmithRatio2, T(pTot))
    m1 = initWsggPreset[T](h2oPreset, T(pTot))
    alpha = (rr - (2.0 / 3.0)) / (1.0 - (2.0 / 3.0))
  result.nAbsBands = 3
  result.tMin = 600.0
  result.tMax = 2400.0
  result.pWcDefault = T(pTot)
  result.kBand[0] = T(0)
  let omt = 1.0 - alpha
  for b in 1 .. 3:
    result.kBand[b] = T(omt * float64(m0.kBand[b]) + alpha * float64(m1.kBand[b]))
    for c in 0 ..< 4:
      result.bPoly[b][c] = omt * m0.bPoly[b][c] + alpha * m1.bPoly[b][c]

const
  PlanckC2Um* = 14387.76877'f64  ## h * c_0 / k_B [um * K]
  PlanckGauss16X: array[16, float64] = [
    -0.98940093499164993260, -0.94457502307323257608, -0.86563120238783174388, -0.75540440835500303390,
    -0.61787624440264374845, -0.45801677765722738634, -0.28160355077925891323, -0.09501250983763744019,
     0.09501250983763744019,  0.28160355077925891323,  0.45801677765722738634,  0.61787624440264374845,
     0.75540440835500303390,  0.86563120238783174388,  0.94457502307323257608,  0.98940093499164993260
  ]
  PlanckGauss16W: array[16, float64] = [
    0.02715245941175409485, 0.06225352393864789286, 0.09515851168249278481, 0.12462897125553387205,
    0.14959598881657673208, 0.16915651939500253819, 0.18260341504492358887, 0.18945061045506849629,
    0.18945061045506849629, 0.18260341504492358887, 0.16915651939500253819, 0.14959598881657673208,
    0.12462897125553387205, 0.09515851168249278481, 0.06225352393864789286, 0.02715245941175409485
  ]

func planckFraction*(lambdaUm, tempK: float64): float64 {.inline.} =
  ## Exact blackbody fractional emissive power F(0 -> lambdaUm * tempK) in [0, 1].
  ## Uses 16-term Chang-Rhee series for zeta >= 2 and 16-pt Gauss-Legendre for zeta < 2.
  if lambdaUm <= 0.0 or tempK <= 0.0: return 0.0
  let lt = lambdaUm * tempK
  if lt >= 1e9: return 1.0
  let zeta = PlanckC2Um / lt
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
      let x = halfZ * (1.0 + PlanckGauss16X[k])
      if x > 1e-12:
        let exm1 = if x < 1e-5: x * (1.0 + 0.5 * x + x * x / 6.0) else: exp(x) - 1.0
        integral += PlanckGauss16W[k] * (x * x * x / exm1)
    clamp(1.0 - C15Pi4 * halfZ * integral, 0.0, 1.0)

func planckFractionDerivT*(lambdaUm, tempK: float64): float64 {.inline.} =
  ## Exact temperature derivative dF/dT of the Planck fractional blackbody function [1/K].
  if lambdaUm <= 0.0 or tempK <= 0.0: return 0.0
  let lt = lambdaUm * tempK
  if lt >= 1e9: return 0.0
  let zeta = PlanckC2Um / lt
  if zeta >= 100.0: return 0.0
  const C15Pi4 = 15.0 / (PI * PI * PI * PI)
  let exm1 = if zeta < 1e-5: zeta * (1.0 + 0.5 * zeta + zeta * zeta / 6.0) else: exp(zeta) - 1.0
  let z2 = zeta * zeta
  C15Pi4 * (z2 * z2) / (tempK * exm1)

func initPlanckBandModel*[T: SomeFloat](
  cutoffsUm, repLambdaUm: openArray[float64];
  kBand: openArray[T] = @[];
): WsggModel[T] =
  ## Slice 34: Constructs a WsggModel using exact Planck fractional blackbody band weights.
  ## For N bands (up to MaxWsggBands), pass N-1 interior cutoffs in cutoffsUm and N representative
  ## wavelengths in repLambdaUm. Sets nAbsBands = N - 1 so vacuum selective enclosures enter
  ## the multi-band path cleanly.
  let nCut = min(MaxWsggBands - 1, cutoffsUm.len)
  let nBands = nCut + 1
  result = WsggModel[T](
    nAbsBands: nCut,
    tMin: 1.0,
    tMax: 1e6,
    pWcDefault: T(0),
    weightKind: wwkPlanckBands,
  )
  for b in 0 ..< nCut:
    result.planckCutoffsUm[b] = cutoffsUm[b]
  for b in 0 ..< min(nBands, repLambdaUm.len):
    result.repLambdaUm[b] = repLambdaUm[b]
  for b in 0 ..< min(nBands, kBand.len):
    result.kBand[b] = kBand[b]

func evalWsggWeights*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggBands, float64] {.inline.} =
  ## Evaluates non-negative WSGGM/Planck band weights a_0..a_J summing identically to 1.0.
  if m.nAbsBands <= 0:
    result[0] = 1.0
    return
  if m.weightKind == wwkPlanckBands:
    let nBands = min(MaxWsggBands, m.nAbsBands + 1)
    var prev = 0.0
    for b in 0 ..< nBands:
      let cur = if b == nBands - 1: 1.0 else: planckFraction(m.planckCutoffsUm[b], tempK)
      result[b] = max(0.0, cur - prev)
      prev = cur
    return
  let tc = clamp(tempK, m.tMin, m.tMax)
  var sumAbs = 0.0
  for b in 1 .. m.nAbsBands:
    let c = m.bPoly[b]
    let raw = ((c[3] * tc + c[2]) * tc + c[1]) * tc + c[0]
    let a = max(0.0, raw)
    result[b] = a
    sumAbs += a
  if sumAbs > 1.0:
    let inv = 1.0 / sumAbs
    for b in 1 .. m.nAbsBands: result[b] *= inv
    result[0] = 0.0
  else:
    result[0] = 1.0 - sumAbs

func evalWsggWeightDeriv*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggBands, float64] {.inline.} =
  ## Evaluates temperature derivatives da_b/dT (0 outside [tMin, tMax] clamp for polynomial WSGGM).
  if m.nAbsBands <= 0: return
  if m.weightKind == wwkPlanckBands:
    let nBands = min(MaxWsggBands, m.nAbsBands + 1)
    var prev = 0.0
    for b in 0 ..< nBands:
      let cur = if b == nBands - 1: 0.0 else: planckFractionDerivT(m.planckCutoffsUm[b], tempK)
      result[b] = cur - prev
      prev = cur
    return
  if tempK <= m.tMin or tempK >= m.tMax: return
  let tc = tempK
  var sumAbs = 0.0
  var sumD = 0.0
  for b in 1 .. m.nAbsBands:
    let c = m.bPoly[b]
    let raw = ((c[3] * tc + c[2]) * tc + c[1]) * tc + c[0]
    if raw > 0.0:
      let da = (3.0 * c[3] * tc + 2.0 * c[2]) * tc + c[1]
      result[b] = da
      sumAbs += raw
      sumD += da
    else:
      result[b] = 0.0
  if sumAbs >= 1.0:
    for b in 0 .. m.nAbsBands: result[b] = 0.0
  else:
    result[0] = -sumD

func evalWsggTotalEmissivity*[T: SomeFloat](m: WsggModel[T]; tempK, pWcL: float64): float64 {.inline.} =
  ## Total WSGGM gas emissivity eps(T, P_wc * L) = sum_{b=1..J} a_b(T) * (1 - exp(-K_b * P_wc * L)).
  if m.nAbsBands <= 0 or pWcL <= 0.0: return 0.0
  let a = evalWsggWeights(m, tempK)
  var epsTot = 0.0
  for b in 1 .. m.nAbsBands:
    epsTot += a[b] * absorptanceSafe(float64(m.kBand[b]) * pWcL)
  epsTot

func evalWsggEdgeLinearization*[T: SomeFloat](
  m: WsggModel[T];
  wBands: array[MaxWsggBands, float64];
  tA, tB: float64;
  nonMonoHits: var int;
): tuple[gEff, flux: float64] {.inline.} =
  ## Positive-Majorant Defect-Correction Picard split across all J+1 bands.
  ## Collapses all bands into ONE gEff >= 0 (strict SPD LHS) and ONE exact antisymmetric flux (RHS).
  let nB = m.nAbsBands + 1
  let aA = evalWsggWeights(m, tA)
  let aB = evalWsggWeights(m, tB)
  let eTotA = StefanBoltzmannSigma * (tA * tA) * (tA * tA)
  let eTotB = StefanBoltzmannSigma * (tB * tB) * (tB * tB)
  let dT = tA - tB
  let tM = 0.5 * (tA + tB)
  let hGray = StefanBoltzmannSigma * (tA + tB) * (tA * tA + tB * tB)
  var gEff = 0.0
  var flux = 0.0
  if abs(dT) <= 1e-9:
    let aM = evalWsggWeights(m, tM)
    let daM = evalWsggWeightDeriv(m, tM)
    let tM3 = tM * tM * tM
    let tM4 = tM3 * tM
    for b in 0 ..< nB:
      let w = wBands[b]
      if w <= 0.0: continue
      let hExact = StefanBoltzmannSigma * (4.0 * aM[b] * tM3 + daM[b] * tM4)
      let hPos = if hExact >= 0.0: hExact else:
        inc nonMonoHits
        max(0.0, aM[b] * hGray)
      gEff += w * hPos
      flux += w * (aA[b] * eTotA - aB[b] * eTotB)
  else:
    let aM = evalWsggWeights(m, tM)
    for b in 0 ..< nB:
      let w = wBands[b]
      if w <= 0.0: continue
      let dE = aA[b] * eTotA - aB[b] * eTotB
      let hSec = dE / dT
      let hPos = if hSec >= 0.0: hSec else:
        inc nonMonoHits
        max(0.0, aM[b] * hGray)
      gEff += w * hPos
      flux += w * dE
  (gEff, flux)

func evalMultiBandDirichletFluxAndDiagTan*[T: SomeFloat](
  m: WsggModel[T];
  wBands: array[MaxWsggBands, float64];
  tNode, tDir: float64;
): tuple[gDiag, flux: float64] {.inline.} =
  ## Slice 34 (Trap 1): Multi-band Dirichlet/ambient radiative flux and local diagonal tangent
  ## dE_b/dT(tNode). Avoids 300x secant over-damping under high-temperature irradiation (e.g. 5778 K solar)
  ## while preserving strict SPD diagonal dominance.
  let aN = evalWsggWeights(m, tNode)
  let daN = evalWsggWeightDeriv(m, tNode)
  let aD = evalWsggWeights(m, tDir)
  let eN = StefanBoltzmannSigma * (tNode * tNode) * (tNode * tNode)
  let eD = StefanBoltzmannSigma * (tDir * tDir) * (tDir * tDir)
  let tN3 = tNode * tNode * tNode
  let nBands = min(MaxWsggBands, max(0, m.nAbsBands) + 1)
  var gDiag = 0.0
  var flux = 0.0
  for b in 0 ..< nBands:
    let w = wBands[b]
    if w <= 0.0: continue
    flux += w * (aN[b] * eN - aD[b] * eD)
    let dEN = StefanBoltzmannSigma * (4.0 * aN[b] * tN3 + daN[b] * tN3 * tNode)
    gDiag += w * max(0.0, dEN)
  (gDiag, flux)

func evalWsggFluxLimitedP1Edge*[T: SomeFloat](
  m: WsggModel[T];
  pWcI, pWcJ, sigTrI, sigTrJ, tI, tJ, vi, vj, wKernelGeom: float64;
  fluxLimited: bool;
  nonMonoHits: var int;
  kContI: float64 = 0.0;
  kContJ: float64 = 0.0;
): tuple[gEff, flux: float64] {.inline.} =
  ## Per-band transport-corrected flux-limited P1 diffusion edge collapsed via Positive Majorant.
  ## wKernelGeom = V_i * V_j * (-W'(r)/r) * r^2 / (r^2 + eps^2).
  ## Slice 32: optional continuum absorption kContI/kContJ (soot + particle cloud) added to every band (including band 0).
  if m.nAbsBands <= 0 or wKernelGeom <= 0.0:
    return (0.0, 0.0)
  let nB = m.nAbsBands + 1
  let aEff = if fluxLimited: pow(max(0.0, min(vi, vj)), 2.0 / 3.0) else: Inf
  var wBands: array[MaxWsggBands, float64]
  for b in 0 ..< nB:
    let kb = float64(m.kBand[b])
    let betaSum = (kb * max(0.0, pWcI) + max(0.0, kContI) + max(0.0, sigTrI)) +
                  (kb * max(0.0, pWcJ) + max(0.0, kContJ) + max(0.0, sigTrJ))
    if betaSum > 0.0:
      let wRaw = (8.0 / 3.0) / betaSum * wKernelGeom
      wBands[b] = if fluxLimited: min(wRaw, aEff) else: wRaw
  evalWsggEdgeLinearization(m, wBands, tI, tJ, nonMonoHits)

func evalDeltaEddington*[T: SomeFloat](kappaA, sigmaS, g: T): tuple[kappaA, sigmaStar, gStar, betaTr: T] {.inline.} =
  ## Delta-Eddington anisotropic scattering scaling (Joseph, Wiscombe & Weinman 1976):
  ## f = g^2, sigma* = (1 - f)*sigma_s, g* = g / (1 + g), beta_tr = kappa_a + (1 - g)*sigma_s.
  let ka = max(T(0), kappaA)
  let ss = max(T(0), sigmaS)
  let gc = clamp(g, T(-0.999999), T(0.999999))
  let f = gc * gc
  let sStar = (T(1) - f) * ss
  let gStar = gc / (T(1) + gc)
  let betaTr = ka + (T(1) - gc) * ss
  (ka, sStar, gStar, betaTr)

func evalTransportBeta*[T: SomeFloat](kappaA, sigmaS, g: T): T {.inline.} =
  ## Transport-corrected extinction beta_tr = kappa_a + (1 - g) * sigma_s.
  let ka = max(T(0), kappaA)
  let ss = max(T(0), sigmaS)
  let gc = clamp(g, T(-0.999999), T(0.999999))
  ka + (T(1) - gc) * ss

proc projectSpecularWeightedSinkhornZeroAlloc*[T: SomeFloat](
  areas, rhoS, rawSs, remR: openArray[T];
  n: int;
  closedEnclosure: bool;
  outSymSs: var seq[T];
  sc: var HottelZoneScratch;
  maxIters: int = 500;
  tol: float64 = 1e-13;
): tuple[iters: int, maxWeightedClosureErr: float64, maxRecipErr: float64] =
  ## Zero-allocation Weighted Symmetric Sinkhorn-Knopp for specular-diffuse enclosures.
  ## Projects S_tilde_ij = c_i * c_j * S^s_ij (c_i = 1 - rho_s,i > PerfectMirrorEps)
  ## to exact row sum t_i = c_i * max(0, A_i - R_i), then recovers S^s_ij = S_tilde_ij / (c_i * c_j).
  ## Perfect mirrors (c_i <= PerfectMirrorEps) are cleanly masked to zero rows/cols.
  if outSymSs.len < n * n: outSymSs.setLen(n * n)
  for k in 0 ..< n * n: outSymSs[k] = T(0)
  if n <= 0:
    return (0, 0.0, 0.0)
  ensureHottelScratch(sc, n, 1)
  for i in 0 ..< n:
    let a = max(0.0, float64(areas[i]))
    let c = max(0.0, 1.0 - float64(rhoS[i]))
    sc.a64[i] = a
    sc.c64[i] = c
    sc.active[i] = a > MinActiveRadiativePatchArea and c > PerfectMirrorEps
    if sc.active[i]:
      let r = if i < remR.len: max(0.0, float64(remR[i])) else: 0.0
      sc.target64[i] = c * max(0.0, a - r)
    else:
      sc.target64[i] = 0.0
  # Build symmetric S_tilde_ij = c_i * c_j * 0.5 * (rawSs_ij + rawSs_ji) in sc.s64
  for i in 0 ..< n:
    for j in i ..< n:
      var v = 0.0
      if sc.active[i] and sc.active[j]:
        let sym = 0.5 * (max(0.0, float64(rawSs[i * n + j])) + max(0.0, float64(rawSs[j * n + i])))
        v = sc.c64[i] * sc.c64[j] * sym
      sc.s64[i * n + j] = v
      sc.s64[j * n + i] = v
  for i in 0 ..< n: sc.d[i] = 1.0
  var iters = 0
  if closedEnclosure:
    for it in 0 ..< maxIters:
      iters = it + 1
      var maxErr = 0.0
      for i in 0 ..< n:
        if not sc.active[i] or sc.target64[i] <= 1e-30: continue
        var rowSum = 0.0
        for j in 0 ..< n:
          if sc.active[j]:
            rowSum += sc.s64[i * n + j] * sc.d[j]
        rowSum *= sc.d[i]
        if rowSum > 1e-30:
          let err = abs(rowSum - sc.target64[i]) / sc.target64[i]
          if err > maxErr: maxErr = err
          sc.d[i] *= sqrt(sc.target64[i] / rowSum)
      if maxErr <= tol: break
  for i in 0 ..< n:
    if not sc.active[i]: continue
    for j in 0 ..< n:
      if not sc.active[j]: continue
      let val = (sc.d[i] * sc.d[j] * sc.s64[i * n + j]) / (sc.c64[i] * sc.c64[j])
      outSymSs[i * n + j] = T(val)
  var maxWCE = 0.0
  var maxRec = 0.0
  for i in 0 ..< n:
    if not sc.active[i]: continue
    var wSum = if i < remR.len: max(0.0, float64(remR[i])) else: 0.0
    for j in 0 ..< n:
      if sc.active[j]:
        let sIJ = float64(outSymSs[i * n + j])
        let sJI = float64(outSymSs[j * n + i])
        wSum += sc.c64[j] * sIJ
        let rec = abs(sIJ - sJI)
        if rec > maxRec: maxRec = rec
    let err = abs(wSum - sc.a64[i]) / sc.a64[i]
    if err > maxWCE: maxWCE = err
  (iters, maxWCE, maxRec)

proc buildSpecularHottelExchangeZeroAlloc*[T: SomeFloat](
  areas, eps, rhoS, symSs, sgIn, saIn: openArray[T];
  n, m: int;
  outW, outWa, outSG, outGG, outGA, outSelf: var seq[T];
  sc: var HottelZoneScratch;
): bool =
  ## Zero-allocation specular-diffuse participating Hottel-Gebhart Cholesky solve.
  ## Perfect mirrors (1 - rho_s <= PerfectMirrorEps) and collapsed patches (A <= 1e-12)
  ## are cleanly masked out with pinned diagonal M_ii = 1 and zero exchange rows/cols.
  let mm = max(1, m)
  if outW.len < n * n: outW.setLen(n * n)
  if outWa.len < n: outWa.setLen(n)
  if outSG.len < n * mm: outSG.setLen(n * mm)
  if outGG.len < mm * mm: outGG.setLen(mm * mm)
  if outGA.len < mm: outGA.setLen(mm)
  if outSelf.len < n: outSelf.setLen(n)
  for k in 0 ..< n * n: outW[k] = T(0)
  for k in 0 ..< n: outWa[k] = T(0); outSelf[k] = T(0)
  for k in 0 ..< n * m: outSG[k] = T(0)
  for k in 0 ..< m * m: outGG[k] = T(0)
  for k in 0 ..< m: outGA[k] = T(0)
  if n <= 0: return true
  ensureHottelScratch(sc, n, mm)
  for i in 0 ..< n:
    let a = max(0.0, float64(areas[i]))
    let e = clamp(float64(eps[i]), 0.0, 1.0)
    let c = max(0.0, 1.0 - float64(rhoS[i]))
    sc.a64[i] = a
    sc.e64[i] = e
    sc.c64[i] = c
    sc.active[i] = a > MinActiveRadiativePatchArea and c > PerfectMirrorEps
    if sc.active[i]:
      sc.rhoD64[i] = max(0.0, c - e)
      sc.rSqrt[i] = sqrt(sc.rhoD64[i])
    else:
      sc.rhoD64[i] = 0.0
      sc.rSqrt[i] = 0.0
  # Build symmetric SPD M_ij = A_i delta_ij - sqrt(rho_d,i) * symSs_ij * sqrt(rho_d,j)
  for i in 0 ..< n:
    if not sc.active[i]:
      for j in 0 ..< n: sc.mMat[i * n + j] = if i == j: 1.0 else: 0.0
      continue
    for j in 0 ..< n:
      if not sc.active[j]:
        sc.mMat[i * n + j] = 0.0
      else:
        let v = (if i == j: sc.a64[i] else: 0.0) - sc.rSqrt[i] * float64(symSs[i * n + j]) * sc.rSqrt[j]
        sc.mMat[i * n + j] = v
  # Dense Cholesky L L^T = M
  for i in 0 ..< n:
    for j in 0 .. i:
      var s = sc.mMat[i * n + j]
      for k in 0 ..< j: s -= sc.lMat[i * n + k] * sc.lMat[j * n + k]
      if i == j:
        if s <= 1e-18: return false
        sc.lMat[i * n + j] = sqrt(s)
      else:
        sc.lMat[i * n + j] = s / sc.lMat[j * n + j]
    for j in (i + 1) ..< n:
      sc.lMat[i * n + j] = 0.0

  template cholSolve() =
    for ii in 0 ..< n:
      var s = sc.rhs[ii]
      for kk in 0 ..< ii: s -= sc.lMat[ii * n + kk] * sc.sol[kk]
      sc.sol[ii] = s / sc.lMat[ii * n + ii]
    for ii in countdown(n - 1, 0):
      var s = sc.sol[ii]
      for kk in (ii + 1) ..< n: s -= sc.lMat[kk * n + ii] * sc.sol[kk]
      sc.sol[ii] = s / sc.lMat[ii * n + ii]

  # Surface-surface W_ij and self-absorption
  for j in 0 ..< n:
    if not sc.active[j] or sc.e64[j] <= 0.0: continue
    for i in 0 ..< n:
      sc.rhs[i] = if sc.active[i]: sc.rSqrt[i] * float64(symSs[i * n + j]) * sc.e64[j] else: 0.0
    cholSolve()
    for i in 0 ..< n:
      if not sc.active[i] or sc.e64[i] <= 0.0: continue
      var bounce = 0.0
      for k in 0 ..< n:
        if sc.active[k]: bounce += float64(symSs[i * n + k]) * sc.rSqrt[k] * sc.sol[k]
      let tot = sc.e64[i] * (float64(symSs[i * n + j]) * sc.e64[j] + bounce)
      if i == j:
        outSelf[i] = T(max(0.0, tot))
      else:
        outW[i * n + j] = T(max(0.0, tot))
  for i in 0 ..< n:
    for j in (i + 1) ..< n:
      let sym = T(0.5 * (float64(outW[i * n + j]) + float64(outW[j * n + i])))
      outW[i * n + j] = sym
      outW[j * n + i] = sym

  # Surface-gas SG_iz and reflected gas-gas GG_zm
  for z in 0 ..< m:
    for i in 0 ..< n:
      let sgVal = if i * m + z < sgIn.len: max(0.0, float64(sgIn[i * m + z])) else: 0.0
      sc.rhs[i] = if sc.active[i]: sc.rSqrt[i] * sgVal else: 0.0
    cholSolve()
    for i in 0 ..< n: sc.solGas64[z * n + i] = sc.sol[i]
    for i in 0 ..< n:
      if not sc.active[i] or sc.e64[i] <= 0.0: continue
      let sgVal = if i * m + z < sgIn.len: max(0.0, float64(sgIn[i * m + z])) else: 0.0
      var bounce = 0.0
      for k in 0 ..< n:
        if sc.active[k]: bounce += float64(symSs[i * n + k]) * sc.rSqrt[k] * sc.sol[k]
      outSG[i * m + z] = T(max(0.0, sc.e64[i] * (sgVal + bounce)))
  for z1 in 0 ..< m:
    for z2 in z1 ..< m:
      var s = 0.0
      for k in 0 ..< n:
        if sc.active[k]:
          let sgVal = if k * m + z1 < sgIn.len: max(0.0, float64(sgIn[k * m + z1])) else: 0.0
          s += sgVal * sc.rSqrt[k] * sc.solGas64[z2 * n + k]
      let v = T(max(0.0, s))
      outGG[z1 * m + z2] = v
      outGG[z2 * m + z1] = v

  # Ambient SA & reflected GA
  for i in 0 ..< n:
    let saVal = if i < saIn.len: max(0.0, float64(saIn[i])) else: 0.0
    sc.rhs[i] = if sc.active[i]: sc.rSqrt[i] * saVal else: 0.0
  cholSolve()
  for i in 0 ..< n:
    if not sc.active[i] or sc.e64[i] <= 0.0: continue
    let saVal = if i < saIn.len: max(0.0, float64(saIn[i])) else: 0.0
    var bounce = 0.0
    for k in 0 ..< n:
      if sc.active[k]: bounce += float64(symSs[i * n + k]) * sc.rSqrt[k] * sc.sol[k]
    outWa[i] = T(max(0.0, sc.e64[i] * (saVal + bounce)))
  for z in 0 ..< m:
    var s = 0.0
    for k in 0 ..< n:
      if sc.active[k]:
        let sgVal = if k * m + z < sgIn.len: max(0.0, float64(sgIn[k * m + z])) else: 0.0
        s += sgVal * sc.rSqrt[k] * sc.sol[k]
    outGA[z] = T(max(0.0, s))
  true

# ==============================================================================
# Slice 31: Multi-Species NCG Condensation Suppression (Clausius-Clapeyron / NIST
# Antoine, Dalton dew point, Colburn-Hougen, Sander Henry partition) & Pressure-
# Driven Cavitation (Rayleigh-Plesset / Keller-Miksis RK4, Schnerr-Sauer logistic)
# ==============================================================================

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
    rMax*: T            ## Maximum bubble radius during step [m] (Slice 33)
    pMax*: T
    acImpulse*: T       ## Telescoping sum max(0, rho_l * Delta(R^2 * Rdot)) [Pa*m*s]
    acImpulseSigned*: T ## Exact telescoping rho_l*(R_end^2*Rdot_end - R_start^2*Rdot_start) [Pa*m*s] (Slice 33)
    eAvail*: T          ## Available collapse PV work [J]
    eAcousticRaw*: T    ## Uncapped RK4 quadrature (4*pi/(rho_l*c_l)) * int s(t)^2 dt [J] (Slice 33)
    eAcousticCapped*: T ## First-Law capped min(eAcousticRaw, eAvail) [J] (Slice 33)
    sPeakPos*: T        ## Max positive monopole source s(t) = rho_l*(2*R*Rdot^2 + R^2*Rddot) [Pa*m] (Slice 33)
    tPeakRel*: T        ## Local timestamp within [0, dt] of sPeakPos [s] (Slice 33)
    substeps*: int

  CavitationErosionDef*[T: SomeFloat] = object
    ## Franc (2009) 2-stage work-conserving cavitation incubation & erosion definition (Slice 33).
    enabled*: bool
    pThreshold*: T      ## Elastic yield threshold p_th [Pa]
    eIncubation*: T     ## Incubation energy threshold E_inc [J]
    uErosion*: T        ## Specific erosion energy U_eros [J/m^3]
    etaFocus*: T        ## Shock-to-material plastic transfer efficiency in [0, 1]

  CavitationErosionState*[T: SomeFloat] = object
    ## Cumulative cavitation pit-damage & eroded volume state (Slice 33).
    eMatTotal*: T        ## Cumulative plastic work delivered E_mat [J]
    incubationDamage*: T ## Normalized incubation damage D in [0, 1]
    erodedVolume*: T     ## Cumulative eroded material volume V_eroded [m^3]
    pitCount*: int64     ## Number of above-threshold impact events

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
  var rMax = r
  var pMax = pV64 + pGas0 * pow(r0 / r, 3.0 * gamma)
  var acImp = 0.0
  var eAcRaw = 0.0
  var sPeak = 0.0
  var tPeak = 0.0
  var tElapsed = 0.0
  var tRem = max(float64(dt), 0.0)
  var sub = 0
  let qStart = r * r * rd
  let powerPref = 4.0 * PI / (rhoL * cL)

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

    # Substep-resolved monopole source s(t) = rho_l * (2*R*Rdot^2 + R^2*Rddot) [Pa*m]
    let s1 = rhoL * (2.0 * r * rd * rd + r * r * a1)
    let s2 = rhoL * (2.0 * r2 * rd2 * rd2 + r2 * r2 * a2)
    let s3 = rhoL * (2.0 * r3 * rd3 * rd3 + r3 * r3 * a3)
    let s4 = rhoL * (2.0 * r4 * rd4 * rd4 + r4 * r4 * a4)
    eAcRaw += powerPref * (h / 6.0) * (s1 * s1 + 2.0 * s2 * s2 + 2.0 * s3 * s3 + s4 * s4)
    if s1 > sPeak: sPeak = s1; tPeak = tElapsed
    if s2 > sPeak: sPeak = s2; tPeak = tElapsed + 0.5 * h
    if s3 > sPeak: sPeak = s3; tPeak = tElapsed + 0.5 * h
    if s4 > sPeak: sPeak = s4; tPeak = tElapsed + h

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
    if r > rMax: rMax = r
    let pInt = pV64 + pGas0 * pow(r0 / r, 3.0 * gamma)
    if pInt > pMax: pMax = pInt
    tElapsed += h
    tRem -= h

  let qEnd = r * r * rd
  let acImpSigned = rhoL * (qEnd - qStart)
  let rPeak = max(r0, rMax)
  let eAvail = (4.0 * PI / 3.0) * max(0.0, pInf64 - pV64) * max(0.0, rPeak*rPeak*rPeak - rMin*rMin*rMin)
  let eAcCapped = min(eAcRaw, eAvail)
  BubbleStepResult[T](
    state: BubbleState[T](r: T(r), rDot: T(rd), r0: T(r0), pGas0: T(pGas0)),
    rMin: T(rMin),
    rMax: T(rMax),
    pMax: T(pMax),
    acImpulse: T(acImp),
    acImpulseSigned: T(acImpSigned),
    eAvail: T(eAvail),
    eAcousticRaw: T(eAcRaw),
    eAcousticCapped: T(eAcCapped),
    sPeakPos: T(sPeak),
    tPeakRel: T(tPeak),
    substeps: sub,
  )

func defaultCavitationErosionSteel*[T: SomeFloat](): CavitationErosionDef[T] =
  ## Reference 316L stainless steel Franc (2009) cavitation erosion parameters.
  CavitationErosionDef[T](
    enabled: false,
    pThreshold: T(2.5e8),    ## 250 MPa elastic yield threshold
    eIncubation: T(1.0e-3),  ## 1 mJ incubation work threshold
    uErosion: T(1.0e10),     ## 10 GJ/m^3 specific erosion energy
    etaFocus: T(0.10),       ## 10% shock-to-material plastic transfer efficiency
  )

func accumulateCavitationErosion*[T: SomeFloat](
  def: CavitationErosionDef[T];
  st: var CavitationErosionState[T];
  eFocused, pPeakLocal: T;
) {.inline.} =
  ## Exact work-conserving Franc (2009) 2-stage incubation/erosion accumulator:
  ## E_mat = D * E_inc + U_eros * V_eroded identically for any substep split.
  if not def.enabled or eFocused <= T(0): return
  if pPeakLocal < def.pThreshold: return
  let dE = float64(eFocused) * clamp(float64(def.etaFocus), 0.0, 1.0)
  if dE <= 0.0: return
  inc st.pitCount
  st.eMatTotal = T(float64(st.eMatTotal) + dE)
  let eInc = max(float64(def.eIncubation), 0.0)
  let uEr = max(float64(def.uErosion), 1e-30)
  var remE = dE
  let curD = float64(st.incubationDamage)
  if curD < 1.0 and eInc > 0.0:
    let need = (1.0 - curD) * eInc
    if remE < need:
      st.incubationDamage = T(curD + remE / eInc)
      remE = 0.0
    else:
      st.incubationDamage = T(1.0)
      remE -= need
  elif eInc <= 0.0:
    st.incubationDamage = T(1.0)
  if remE > 0.0:
    st.erodedVolume = T(float64(st.erodedVolume) + remE / uEr)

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



# ==============================================================================
# Slice 32: Luminous Soot & Particle-Cloud Spectral Coupling + Combustion Kinetics
# ==============================================================================

const
  PlanckC2* = 1.438776877e-2'f64         ## h * c_0 / k_B [m * K]
  SootPlanckFactor* = 3.832229494391'f64 ## 360 * zeta(5) / pi^4 (Planck mean)
  SootRosselandFactor* = 3.6015709874'f64 ## 4 * pi^4 / (90 * zeta(3)) (Rosseland mean)
  SootFelskeTienFactor* = 3.72'f64       ## Felske & Tien (1973) gray soot mean
  GpW1* = 0.7211770740504457'f64         ## 2-pt Gauss-Planck weight 1
  GpK1* = 2.5711682909800450'f64         ## 2-pt Gauss-Planck node 1
  GpW2* = 0.2788229259495543'f64         ## 2-pt Gauss-Planck weight 2
  GpK2* = 7.0939773082941620'f64         ## 2-pt Gauss-Planck node 2

type
  SootOpticalDef*[T: SomeFloat] = object
    enabled*: bool
    c0*: T               ## Modest Eq. 11.126 C_0 = 6*pi*E(m) (default 4.3389 Chang & Charalampopoulos)
    grayFactor*: T       ## 3.72 Felske-Tien (or 3.832229 Planck, 3.601571 Rosseland)
    fvMax*: T            ## Max soot volume fraction clamp (default 1e-4)
    diffusivity*: T      ## Soot scalar diffusivity D_soot [m^2/s]
    aForm*: T            ## Arrhenius formation pre-exponential [1/s]
    tActForm*: T         ## Formation activation temperature [K]
    aOx*: T              ## Arrhenius oxidation pre-exponential [1/s]
    tActOx*: T           ## Oxidation activation temperature [K]
    aComb*: T            ## Global 1-step fuel oxidation rate pre-exponential [1/s]
    tActComb*: T         ## Combustion activation temperature [K]
    heatOfCombustion*: T ## Delta H_c [J/kg_fuel]
    stoichOxFuel*: T     ## Stoichiometric O2/fuel mass ratio s (default 4.0 for CH4)
    dirtyEps*: T         ## Voxel dirty threshold [1/m]

  ParticleCloudOpticalDef*[T: SomeFloat] = object
    enabled*: bool
    diamM*: T            ## Sauter mean particle diameter d_p [m]
    nRefr*: T            ## Real refractive index n >= 1
    kRefr*: T            ## Imaginary absorption index k >= 0
    gInf*: T             ## Geometric-optics forward asymmetry limit g_inf in [0, 0.99]
    dirtyEps*: T         ## Voxel dirty threshold [1/m]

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
# Slice 34: Multi-Step Hydrocarbon-CO-CO2 Combustion Kinetics & Talbot (1980)
#           Soot Thermophoresis + Beer-Lambert Fouled Emissivity
# ==============================================================================

const
  AtomicMassC* = 12.011'f64
  AtomicMassH* = 1.008'f64
  AtomicMassO* = 15.9994'f64
  MolMassO2*   = 2.0 * AtomicMassO
  MolMassCO*   = AtomicMassC + AtomicMassO
  MolMassCO2*  = AtomicMassC + 2.0 * AtomicMassO
  MolMassH2O*  = 2.0 * AtomicMassH + AtomicMassO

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

  SootThermophoresisDef*[T: SomeFloat] = object
    enabled*: bool
    dpSoot*: T            ## Primary soot particle diameter [m] (e.g. 30e-9)
    kGas*, kSoot*: T      ## Thermal conductivities [W/(m*K)]
    gasR*, gasPressure*: T ## Specific gas constant [J/(kg*K)], pressure [Pa]
    wallDepositCoeff*: T  ## Wall thermophoretic deposition prefactor (default 1.0)
    wallGapMin*: T        ## Min boundary gap [m]

func defaultTwoStepCombustion*[T: SomeFloat](): TwoStepCombustionDef[T] {.inline.} =
  ## Disabled default 2-step combustion configuration (methane stoichiometry ready when enabled).
  TwoStepCombustionDef[T](
    enabled: false,
    nCarbon: 1.0,
    mHydrogen: 4.0,
    a1: T(1.5e7),
    ta1: T(15098.0),
    a2f: T(2.0e8),
    ta2f: T(19000.0),
    a2b: T(8.0e11),
    ta2b: T(53037.0),
    dhTot: T(5.00e7),
    dh2: T(1.010e7),
  )

func defaultMethaneTwoStep*[T: SomeFloat](): TwoStepCombustionDef[T] {.inline.} =
  ## Enabled Westbrook-Dryer 2-step methane combustion with van 't Hoff CO2 dissociation.
  result = defaultTwoStepCombustion[T]()
  result.enabled = true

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

func oneMinusExpNegRiccati(x: float64): float64 {.inline.} =
  if x <= 0.0: return 0.0
  if x < 1e-5:
    return x * (1.0 - 0.5 * x * (1.0 - x / 3.0))
  1.0 - exp(-x)

func stepTwoStepCombustionRiccati*[T: SomeFloat](
  d: TwoStepCombustionDef[T];
  yFuel0, yO20, yCO0, yCO20, yH2O0, tempK, mass, dt: T;
): TwoStepStepResult[T] {.inline.} =
  ## Exact cancellation-free Citardauq Riccati integration for 2-step hydrocarbon-CO-CO2 kinetics.
  ## Preserves IUPAC C/H/O elemental conservation, unconditional species positivity, cold-wall CO
  ## quenching, and endothermic high-T CO2 dissociation (qCombJ < 0).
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
    let omE1 = oneMinusExpNegRiccati(s1 * dt64)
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
  let omE2 = oneMinusExpNegRiccati(s2 * dt64)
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

func defaultSootThermophoresis*[T: SomeFloat](): SootThermophoresisDef[T] {.inline.} =
  ## Disabled default Talbot (1980) soot thermophoresis configuration.
  SootThermophoresisDef[T](
    enabled: false,
    dpSoot: T(30e-9),
    kGas: T(0.055),
    kSoot: T(0.55),
    gasR: T(287.05),
    gasPressure: T(101325.0),
    wallDepositCoeff: T(1.0),
    wallGapMin: T(5e-4),
  )

func evalTalbotKth*(kn, kRatio: float64): float64 {.inline.} =
  ## Talbot et al. (1980) full-Knudsen thermophoretic coefficient K_th(Kn, k_g/k_p).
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

func evalFouledEmissivity*(epsClean, epsSoot, kappaFoul, deltaS: float64): float64 {.inline.} =
  ## Beer-Lambert radiative emissivity darkening for a soot layer of thickness deltaS [m].
  if deltaS <= 0.0 or kappaFoul <= 0.0:
    return clamp(epsClean, 0.0, 1.0)
  let beta = exp(-kappaFoul * deltaS)
  clamp(epsSoot + (epsClean - epsSoot) * beta, 0.0, 1.0)

# ============================================================================
# Slice 35 Part A: Coupled Soot-Fouling Thermal Resistance & Wall Burn-Off
# ============================================================================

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

func defaultSootFoulingThermal*[T: SomeFloat](enabled = false): SootFoulingThermalDef[T] {.inline.} =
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

func defaultWallSootOxidation*[T: SomeFloat](enabled = false): WallSootOxidationDef[T] {.inline.} =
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

func evalOneMinusExpNegOverX*(x: float64): float64 {.inline.} =
  ## Cancellation-free (1 - exp(-x)) / x for exponential-Euler burn-off integration.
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
  let kRad = (16.0 * StefanBoltzmannSigma * tK * tK * tK) / (3.0 * betaP)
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
  const
    RCalMolK = 1.98720425864083
    MolMassC = 12.011e-3
    MolMassO2Kg = 31.9988e-3
    MolMassCOKg = 28.0104e-3
    MolMassCO2Kg = 44.0098e-3
    DhCtoCO = 9.20198e6
    DhCtoCO2 = 32.76238e6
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
  const
    RCalMolK = 1.98720425864083
    MolMassC = 12.011e-3
    MolMassO2Kg = 31.9988e-3
    AtmPa = 101325.0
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
# Slice 35 Part B: Bubble-Cloud Acoustic Dispersion & Secondary Bjerknes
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

func defaultBubbleCloudWater*[T: SomeFloat](enabled = false): BubbleCloudAcousticsDef[T] {.inline.} =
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

func defaultBjerknesWater*[T: SomeFloat](enabled = false): BjerknesDef[T] {.inline.} =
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
  let zcRe = a * (cothRe - cothIm) - 1.0
  let zcIm = a * (cothRe + cothIm)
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
  let x = rhoRatio * ((1.0 - aV) + numBub * (dRe / d2))
  let y = max(rhoRatio * numBub * (-dIm / d2), 0.0)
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

# ============================================================================
# Slice 36: Dynamic Wall-Cake Spallation, Mechanical Shear Erosion &
# Thermal-Shock Delamination (Partheniades 1965, Kern-Seaton 1959,
# Sluder/Lance Mud-Cracking, Loo & Bridgwater 1985)
# ============================================================================

type
  WallSootErosionMode* = enum
    wsePartheniades       ## Surface shear attrition: dm/dt = M * (tau/tauCritEff - 1)^n
    wseKernSeaton         ## First-order bulk removal: lam = betaKs * max(tau - tauCritEff, 0)
    wseCombinedSpallation ## Surface attrition + flake spallation + thermal-shock delamination

  WallSootSpallationDef*[T: SomeFloat] = object
    enabled*: bool
    mode*: WallSootErosionMode
    rhoCarbon*: T         ## Solid carbon density [kg/m^3], default 1800
    porosity*: T          ## Porous cake void fraction phi_s in [0, 0.995], default 0.96
    tauCrit0*: T          ## Thin-film baseline critical shear stress [Pa], default 5.0
    erodibilityM*: T      ## Partheniades erodibility coefficient M [kg/(m^2*s)], default 1e-4
    erosionExp*: T        ## Partheniades exponent n >= 1.0, default 1.0
    betaKs*: T            ## Kern-Seaton removal rate coefficient [1/(Pa*s)], default 1e-3
    gammaSpall*: T        ## Flake-spallation threshold multiplier (> 1.0), default 2.0
    kSpall*: T            ## Flake-spallation rate constant [1/s], default 0.5
    deltaWeakRef*: T      ## Mud-cracking thickness-weakening scale [m], default 2e-4
    enableThermalShock*: bool ## Enable Loo-Bridgwater thermal-shock delamination
    eCakePa*: T           ## Cake effective Young's modulus [Pa], default 1e7
    nuCake*: T            ## Cake Poisson's ratio in [0, 0.49], default 0.25
    deltaAlphaTh*: T      ## Substrate-cake CTE mismatch [1/K], default 1e-5
    gCritJm2*: T          ## Interfacial fracture energy G_c [J/m^2], default 0.02
    kThermalDelam*: T     ## Super-critical thermal delamination rate [1/s], default 2.0
    minTauCritFrac*: T    ## Floor fraction of tauCrit0 under thermal shock, default 0.05
    yMinFracH*: T         ## Minimum wall-normal distance clamp y_min / h, default 0.25
    cTurbFriction*: T     ## Optional turbulent skin-friction coefficient C_f, default 0.0
    fineToPartFrac*: T    ## Fraction of surface-eroded fines routed to partFv [0..1], default 0.0
    flakeToPartFrac*: T   ## Fraction of spalled flakes routed to partFv [0..1], default 1.0
    fvCap*: T             ## Maximum total solid volume fraction (sootFv + partFv), default 0.25
    applyDragImpulse*: bool ## Apply momentum-conserving entrainment drag on fluid, default true

  WallSootSpallationStepResult* = object
    dvSoot*: float64
    dvPart*: float64
    dvTotal*: float64
    tauCritEff*: float64
    xiThermal*: float64
    deltaCake*: float64

func defaultWallSootSpallation*[T: SomeFloat](enabled = false): WallSootSpallationDef[T] {.inline.} =
  WallSootSpallationDef[T](
    enabled: enabled,
    mode: wseCombinedSpallation,
    rhoCarbon: T(1800.0),
    porosity: T(0.96),
    tauCrit0: T(5.0),
    erodibilityM: T(1.0e-4),
    erosionExp: T(1.0),
    betaKs: T(1.0e-3),
    gammaSpall: T(2.0),
    kSpall: T(0.5),
    deltaWeakRef: T(2.0e-4),
    enableThermalShock: false,
    eCakePa: T(1.0e7),
    nuCake: T(0.25),
    deltaAlphaTh: T(1.0e-5),
    gCritJm2: T(0.02),
    kThermalDelam: T(2.0),
    minTauCritFrac: T(0.05),
    yMinFracH: T(0.25),
    cTurbFriction: T(0.0),
    fineToPartFrac: T(0.0),
    flakeToPartFrac: T(1.0),
    fvCap: T(0.25),
    applyDragImpulse: true,
  )

func evalThermalShockRatio*[T: SomeFloat](
  cfg: WallSootSpallationDef[T];
  deltaCake, deltaTK: float64;
): float64 {.inline.} =
  ## Dimensionless Loo & Bridgwater (1985) thermal-shock delamination ratio
  ## xi_th = G_th / G_c = E_cake * (deltaAlphaTh * |deltaTK|)^2 * deltaCake / (2*(1-nu)*G_c).
  if not cfg.enableThermalShock or deltaCake <= 0.0 or deltaTK <= 0.0:
    return 0.0
  let eC = max(float64(cfg.eCakePa), 0.0)
  let nuC = clamp(float64(cfg.nuCake), 0.0, 0.49)
  let dAlpha = max(float64(cfg.deltaAlphaTh), 0.0)
  let gC = max(float64(cfg.gCritJm2), 1e-12)
  let epsTh = dAlpha * abs(deltaTK)
  (eC * epsTh * epsTh * deltaCake) / (2.0 * (1.0 - nuC) * gC)

func evalEffectiveCriticalShear*[T: SomeFloat](
  cfg: WallSootSpallationDef[T];
  deltaCake, xiTh: float64;
): float64 {.inline.} =
  ## Effective critical shear stress accounting for Sluder/Lance thickness
  ## mud-cracking weakening and Loo-Bridgwater thermal-shock debonding.
  let tau0 = max(float64(cfg.tauCrit0), 0.0)
  if tau0 <= 0.0:
    return 0.0
  let dRef = float64(cfg.deltaWeakRef)
  let fDelta = if dRef > 0.0 and deltaCake > 0.0: 1.0 / (1.0 + deltaCake / dRef) else: 1.0
  let fTh =
    if cfg.enableThermalShock:
      max(clamp(float64(cfg.minTauCritFrac), 1e-4, 1.0), 1.0 - max(xiTh, 0.0))
    else:
      1.0
  tau0 * fDelta * fTh

func evalWallSootSpallationStep*[T: SomeFloat](
  cfg: WallSootSpallationDef[T];
  vSolid, aPatch, tauW, deltaTK, dt: float64;
): WallSootSpallationStepResult {.inline.} =
  ## Exact affine exponential-Euler step for wall-cake spallation & shear erosion:
  ##   dV/dt = -lamFlake * V - vDotSurf
  ## Unconditionally non-negative, bounded by `vSolid`, and exact for constant
  ## `tauW`, `deltaTK`, and `aPatch` over `dt`.
  if not cfg.enabled or vSolid <= 0.0 or aPatch <= 0.0 or dt <= 0.0:
    return
  let rhoC = max(float64(cfg.rhoCarbon), 1.0)
  let deltaCake = float64(evalCakeThicknessFromSolidVol[T](T(vSolid), T(aPatch), cfg.porosity))
  let xiTh = evalThermalShockRatio(cfg, deltaCake, deltaTK)
  let tauCritEff = evalEffectiveCriticalShear(cfg, deltaCake, xiTh)
  let tauPos = max(tauW, 0.0)
  var vDotSurf = 0.0
  var lamFlake = 0.0
  case cfg.mode
  of wsePartheniades:
    if tauCritEff > 0.0 and tauPos > tauCritEff:
      let mDot = max(float64(cfg.erodibilityM), 0.0) *
        pow(tauPos / tauCritEff - 1.0, max(float64(cfg.erosionExp), 1.0))
      vDotSurf = (mDot * aPatch) / rhoC
  of wseKernSeaton:
    if tauPos > tauCritEff:
      lamFlake = max(float64(cfg.betaKs), 0.0) * (tauPos - tauCritEff)
  of wseCombinedSpallation:
    if tauCritEff > 0.0 and tauPos > tauCritEff:
      let mDot = max(float64(cfg.erodibilityM), 0.0) *
        pow(tauPos / tauCritEff - 1.0, max(float64(cfg.erosionExp), 1.0))
      vDotSurf = (mDot * aPatch) / rhoC
    let tauSpall = max(float64(cfg.gammaSpall), 1.01) * tauCritEff
    if tauSpall > 0.0 and tauPos > tauSpall:
      lamFlake += max(float64(cfg.kSpall), 0.0) * (tauPos / tauSpall - 1.0)
    if cfg.enableThermalShock and xiTh > 1.0:
      lamFlake += max(float64(cfg.kThermalDelam), 0.0) * (xiTh - 1.0)
  let factor = evalOneMinusExpNegOverX(lamFlake * dt)
  let dvFlakeRaw = (lamFlake * vSolid) * dt * factor
  let dvSurfRaw = vDotSurf * dt * factor
  let dvRaw = dvFlakeRaw + dvSurfRaw
  let dvTot = clamp(dvRaw, 0.0, vSolid)
  var dvSurf = 0.0
  var dvFlake = 0.0
  if dvRaw > 0.0 and dvTot > 0.0:
    let scale = dvTot / dvRaw
    dvSurf = dvSurfRaw * scale
    dvFlake = dvFlakeRaw * scale
  let dvPart = dvSurf * clamp(float64(cfg.fineToPartFrac), 0.0, 1.0) +
               dvFlake * clamp(float64(cfg.flakeToPartFrac), 0.0, 1.0)
  result = WallSootSpallationStepResult(
    dvSoot: max(0.0, dvTot - dvPart),
    dvPart: dvPart,
    dvTotal: dvTot,
    tauCritEff: tauCritEff,
    xiThermal: xiTh,
    deltaCake: deltaCake,
  )

# =============================================================================
# Slice 37 (v1.18.0): Non-Spherical Flake Drag, Hindered Settling & Re-Deposition
# =============================================================================

const MaxFlakeSizeBins* = 4

type
  FlakeDragModel* = enum
    fdmSchillerNaumann
    fdmHaiderLevenspiel

  FlakeSizeBin*[T: SomeFloat] = object
    diameter*: T
    density*: T
    sphericity*: T
    spallFrac*: T

  FlakeTransportDef*[T: SomeFloat] = object
    enabled*: bool
    dragModel*: FlakeDragModel
    nBins*: int
    bins*: array[MaxFlakeSizeBins, FlakeSizeBin[T]]
    alphaPack*: T
    cflMax*: T
    enableRedeposition*: bool
    tauStickCrit*: T
    tWallStickRef*: T
    stickTempGain*: T
    kTurbDep*: T
    cTurbFriction*: T
    stickProbMax*: T

  FlakeTerminalResult* = object
    vTerm*, reP*, cd*, ar*: float64

func defaultFlakeTransport*[T: SomeFloat](enabled = false): FlakeTransportDef[T] {.inline.} =
  result = FlakeTransportDef[T](
    enabled: enabled,
    dragModel: fdmHaiderLevenspiel,
    nBins: 1,
    alphaPack: T(0.60),
    cflMax: T(0.45),
    enableRedeposition: true,
    tauStickCrit: T(2.0),
    tWallStickRef: T(600.0),
    stickTempGain: T(0.0),
    kTurbDep: T(1.0),
    cTurbFriction: T(0.005),
    stickProbMax: T(1.0),
  )
  result.bins[0] = FlakeSizeBin[T](
    diameter: T(50e-6), density: T(1800.0), sphericity: T(0.55), spallFrac: T(1.0),
  )

func evalFlakeDragCoeff*(model: FlakeDragModel; rePIn, psiIn: float64): float64 {.inline.} =
  ## Non-spherical particle drag coefficient C_D(Re_p, psi) via Schiller-Naumann
  ## (1933) or Haider-Levenspiel (1989).
  let re = max(rePIn, 1e-12)
  case model
  of fdmSchillerNaumann:
    (24.0 / re) * (1.0 + 0.15 * pow(re, 0.687))
  of fdmHaiderLevenspiel:
    let psi = clamp(psiIn, 0.1, 1.0)
    let a = exp(2.3288 - 6.4581 * psi + 2.4486 * psi * psi)
    let b = 0.0964 + 0.5565 * psi
    let c = exp(4.905 - 13.8944 * psi + 18.4222 * psi * psi - 10.2599 * psi * psi * psi)
    let d = exp(1.4681 + 12.2584 * psi - 20.7322 * psi * psi + 15.8855 * psi * psi * psi)
    (24.0 / re) * (1.0 + a * pow(re, b)) + c / (1.0 + d / re)

func evalFlakeTerminalSpeed*(
  model: FlakeDragModel;
  dP, rhoP, psi, rhoF, muF, gMag: float64;
): FlakeTerminalResult {.inline.} =
  ## Exact isolated terminal settling speed by solving C_D(Re_p, psi) * Re_p^2 = (4/3) Ar
  ## via monotone bisection with Stokes asymptote for Ar <= 1e-4.
  let d = max(dP, 0.0)
  let rF = max(rhoF, 1e-12)
  let mu = max(muF, 1e-12)
  let g = max(gMag, 0.0)
  let drho = abs(rhoP - rF)
  if d <= 0.0 or g <= 0.0 or drho <= 1e-15:
    return
  let ar = (g * d * d * d * rF * drho) / (mu * mu)
  let rhs = (4.0 / 3.0) * ar
  var re = ar / 18.0
  if ar > 1e-4:
    var lo = 0.0
    var hi = max(1.0, sqrt(rhs / 0.1))
    while evalFlakeDragCoeff(model, hi, psi) * hi * hi < rhs and hi < 1e12:
      hi *= 2.0
    re = min(re, hi)
    for _ in 0 ..< 48:
      let mid = 0.5 * (lo + hi)
      let f = evalFlakeDragCoeff(model, mid, psi) * mid * mid
      if f < rhs: lo = mid else: hi = mid
      if hi - lo <= 1e-13 * max(1.0, hi): break
    re = 0.5 * (lo + hi)
  let cd = evalFlakeDragCoeff(model, re, psi)
  result = FlakeTerminalResult(vTerm: (re * mu) / (rF * d), reP: re, cd: cd, ar: ar)

func evalRichardsonZakiExp*(reP: float64): float64 {.inline.} =
  ## Rowe (1987) smooth Richardson-Zaki hindered settling exponent n(Re_p).
  let re = max(reP, 0.0)
  let x = 0.175 * pow(re, 0.75)
  (4.7 + 2.35 * x) / (1.0 + x)

func evalFlakeDriftVelScalar*(
  vTermInf, rhoP, rhoF, alphaTot, alphaPack, nRz: float64;
): float64 {.inline.} =
  ## Wallis-Kynch drift velocity magnitude relative to mixture velocity with
  ## Richardson-Zaki hindrance and packing-limit cutoff at alphaPack.
  let ap = clamp(alphaPack, 1e-6, 0.999)
  let frac = max(0.0, 1.0 - max(alphaTot, 0.0) / ap)
  if frac <= 0.0 or vTermInf <= 0.0:
    return 0.0
  let sgn = if rhoP > rhoF: 1.0 elif rhoP < rhoF: -1.0 else: 0.0
  sgn * vTermInf * pow(frac, max(nRz, 0.0) + 1.0)

func evalWoodTurbImpactionVel*(rhoP, dP, rhoF, muF, tauWall: float64): float64 {.inline.} =
  ## Wood (1981) turbulent eddy-impaction wall deposition velocity.
  if tauWall <= 1e-30 or rhoF <= 1e-12 or muF <= 1e-12 or dP <= 0.0 or rhoP <= 0.0:
    return 0.0
  let uStar = sqrt(tauWall / rhoF)
  let tauP = (rhoP * dP * dP) / (18.0 * muF)
  let tauPlus = tauP * (uStar * uStar) * (rhoF / muF)
  let kPlus = min(4.5e-4 * tauPlus * tauPlus, 0.13)
  kPlus * uStar

func evalFlakeWallStickingProb*[T: SomeFloat](
  cfg: FlakeTransportDef[T];
  tauWall, tWall: float64;
): float64 {.inline.} =
  ## Shear- and temperature-modulated secondary wall sticking probability in [0, 1].
  if not cfg.enableRedeposition:
    return 0.0
  let pMax = clamp(float64(cfg.stickProbMax), 0.0, 1.0)
  let tCrit = max(float64(cfg.tauStickCrit), 1e-12)
  let shearFac = 1.0 / (1.0 + pow(max(tauWall, 0.0) / tCrit, 2.0))
  let tRef = max(float64(cfg.tWallStickRef), 1.0)
  let gain = max(float64(cfg.stickTempGain), 0.0)
  let tempFac =
    if gain > 0.0 and tWall > 0.0:
      clamp(1.0 + gain * (tRef - tWall) / tRef, 0.1, 2.0)
    else:
      1.0
  clamp(pMax * shearFac * tempFac, 0.0, 1.0)

# =============================================================================
# Slice 38: Flake Population Balance (Smoluchowski / Kumar-Ramkrishna Fixed-Pivot MPRK22)
#           & Shields Bed-Load Resuspension (Soulsby-Whitehouse, van Rijn, Partheniades)
# =============================================================================
type
  CoagShearModel* = enum
    csmSmoluchowski   ## Laminar shear: (1/6) * G * (d_i + d_j)^3
    csmSaffmanTurner  ## Isotropic turbulence: sqrt(pi/120) * G * (d_i + d_j)^3

  BreakupModel* = enum
    bmPowerLaw        ## Winterwerp/Spicer-Pratsinis: k_b * G^q * (d_eff/d_0)^p * max(0, 1 - G_crit/G)
    bmExponential     ## Kusters/Babler: k_b * G * exp(-G_crit / G) * (d_eff/d_0)^p

  DaughterMode* = enum
    dmSymmetricBinary ## Parent v_k -> 2 daughters of v_k / 2
    dmErosion         ## Parent v_k -> primary v_0 + remnant (v_k - v_0)

  ResuspensionModel* = enum
    rmPartheniades    ## E_k = (M_e / rho_p) * f_bed,k * max(0, tau_w / tau_c,k - 1)^n_e
    rmVanRijn         ## E_k = 0.00033 * f_bed,k * sqrt((s-1)*g*d_k) * D_*^0.3 * T^1.5

  FlakePbeDef*[T: SomeFloat] = object
    enabled*: bool
    coagShearModel*: CoagShearModel
    breakupModel*: BreakupModel
    daughterMode*: DaughterMode
    enableBrownian*: bool
    enableShearCoag*: bool
    enableDiffSettling*: bool
    enableBreakup*: bool
    collisionEff*: T          ## Attachment efficiency alpha_c in [0, 1]
    fractalDim*: T            ## Floc fractal dimension D_f in [1.8, 3.0] (3.0 = compact)
    kBreakup*: T              ## Breakup rate prefactor k_b [s^(q-1)]
    breakupShearExp*: T       ## Shear exponent q (default 1.0)
    breakupSizeExp*: T        ## Size exponent p (default 1.0)
    gBreakupCrit*: T          ## Critical shear rate G_crit [1/s] for breakup
    useMprk2*: bool           ## true = 2nd-order MPRK22, false = 1st-order MPE

  BedResuspensionDef*[T: SomeFloat] = object
    enabled*: bool
    model*: ResuspensionModel
    erosionRate*: T           ## Partheniades M_e [kg/(m^2*s)]
    erosionExp*: T            ## Partheniades exponent n_e (default 1.0)
    tauCohesive*: T           ## Cohesive yield stress tau_coh [Pa] at d_ref (default 0.0)
    dCohesiveRef*: T          ## Reference diameter d_ref [m] for cohesion scaling (default 50e-6)
    cohesiveExp*: T           ## Cohesion diameter exponent beta_coh (default 1.0)
    reposeAngleDeg*: T        ## Angle of repose phi_r [deg] for slope correction (default 32.0)


func defaultFlakePbe*[T: SomeFloat](enabled = false): FlakePbeDef[T] {.inline.} =
  FlakePbeDef[T](
    enabled: enabled,
    coagShearModel: csmSaffmanTurner,
    breakupModel: bmPowerLaw,
    daughterMode: dmSymmetricBinary,
    enableBrownian: true,
    enableShearCoag: true,
    enableDiffSettling: true,
    enableBreakup: true,
    collisionEff: T(0.5),
    fractalDim: T(3.0),
    kBreakup: T(0.02),
    breakupShearExp: T(1.0),
    breakupSizeExp: T(1.0),
    gBreakupCrit: T(50.0),
    useMprk2: true,
  )

func defaultBedResuspension*[T: SomeFloat](enabled = false): BedResuspensionDef[T] {.inline.} =
  BedResuspensionDef[T](
    enabled: enabled,
    model: rmVanRijn,
    erosionRate: T(1.0e-3),
    erosionExp: T(1.0),
    tauCohesive: T(0.0),
    dCohesiveRef: T(50e-6),
    cohesiveExp: T(1.0),
    reposeAngleDeg: T(32.0),
  )

const BoltzmannK = 1.380649e-23
const SqrtPiOver120 = sqrt(PI / 120.0)

func evalEffectiveDiameter*(dVol, dPrimary, fractalDim: float64): float64 {.inline.} =
  let d = max(dVol, 1e-12)
  let d0 = max(dPrimary, 1e-12)
  let df = clamp(fractalDim, 1.5, 3.0)
  if df >= 2.999999 or d <= d0:
    return d
  d0 * pow(d / d0, 3.0 / df)

func evalCoagKernel*[T: SomeFloat](
  cfg: FlakePbeDef[T];
  diEff, djEff, vti, vtj, shearG, tempK, muF: float64;
): float64 {.inline.} =
  let ac = clamp(float64(cfg.collisionEff), 0.0, 1.0)
  if ac <= 0.0: return 0.0
  let dSum = diEff + djEff
  var beta = 0.0
  if cfg.enableBrownian and tempK > 0.0 and muF > 1e-12 and diEff > 0.0 and djEff > 0.0:
    beta += (2.0 * BoltzmannK * tempK) / (3.0 * muF) * ((dSum * dSum) / (diEff * djEff))
  if cfg.enableShearCoag and shearG > 0.0:
    let cSh =
      case cfg.coagShearModel
      of csmSmoluchowski: 1.0 / 6.0
      of csmSaffmanTurner: SqrtPiOver120
    beta += cSh * shearG * dSum * dSum * dSum
  if cfg.enableDiffSettling:
    beta += 0.25 * PI * dSum * dSum * abs(vti - vtj)
  ac * beta

func evalBreakupRate*[T: SomeFloat](
  cfg: FlakePbeDef[T];
  binIdx: int;
  dEff, d0Eff, shearG: float64;
): float64 {.inline.} =
  if (not cfg.enableBreakup) or binIdx <= 0 or shearG <= 0.0:
    return 0.0
  let kb = max(float64(cfg.kBreakup), 0.0)
  if kb <= 0.0: return 0.0
  let sizeRatio = max(dEff / max(d0Eff, 1e-12), 1.0)
  let sizeFac = pow(sizeRatio, max(float64(cfg.breakupSizeExp), 0.0))
  let gCrit = max(float64(cfg.gBreakupCrit), 0.0)
  case cfg.breakupModel
  of bmPowerLaw:
    if gCrit > 0.0 and shearG <= gCrit:
      return 0.0
    let thresh = if gCrit > 0.0: 1.0 - gCrit / shearG else: 1.0
    kb * pow(shearG, max(float64(cfg.breakupShearExp), 0.0)) * sizeFac * thresh
  of bmExponential:
    let barrier = if gCrit > 0.0: exp(-gCrit / shearG) else: 1.0
    kb * shearG * barrier * sizeFac

func buildPbeRateMatrix*[T: SomeFloat](
  cfg: FlakePbeDef[T];
  nBins: int;
  vols: array[MaxFlakeSizeBins, float64];
  beta: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]];
  sBreak: array[MaxFlakeSizeBins, float64];
  alpha: array[MaxFlakeSizeBins, float64];
  rMat: var array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]];
) {.inline.} =
  ## Builds non-negative off-diagonal volume transition rate matrix rMat[m][j] >= 0
  ## (rate [1/s] of volume transfer from bin j to bin m) such that
  ## d(alpha_m)/dt = sum_{j!=m} rMat[m][j]*alpha_j - (sum_{k!=m} rMat[k][m])*alpha_m
  ## matches the exact Kumar-Ramkrishna (1996) fixed-pivot PBE with zero 0/0 divisions.
  for m in 0 ..< MaxFlakeSizeBins:
    for j in 0 ..< MaxFlakeSizeBins:
      rMat[m][j] = 0.0

  # 1. Coagulation pairs (i <= j)
  for i in 0 ..< nBins:
    for j in i ..< nBins:
      let bij = beta[i][j]
      if bij <= 0.0: continue
      let sym = if i == j: 0.5 else: 1.0
      let vSum = vols[i] + vols[j]
      # Compute volume fractions phi into target bin(s)
      var kLo = nBins - 1
      var kHi = nBins - 1
      var phiLo = 1.0
      var phiHi = 0.0
      if vSum < vols[nBins - 1]:
        # Find bracket vols[k] <= vSum <= vols[k+1]
        var k = j
        while k + 1 < nBins and vols[k + 1] < vSum:
          inc k
        if k + 1 < nBins and vols[k + 1] > vols[k]:
          kLo = k
          kHi = k + 1
          let etaLo = (vols[kHi] - vSum) / (vols[kHi] - vols[kLo])
          let etaHi = (vSum - vols[kLo]) / (vols[kHi] - vols[kLo])
          phiLo = (etaLo * vols[kLo]) / vSum
          phiHi = (etaHi * vols[kHi]) / vSum
      # Donor i -> kLo, kHi: rate per alpha_i is sym * bij * (alpha_j / vols[j])
      let rateI = sym * bij * (max(alpha[j], 0.0) / vols[j])
      if kLo != i and phiLo > 0.0: rMat[kLo][i] += phiLo * rateI
      if kHi != i and phiHi > 0.0: rMat[kHi][i] += phiHi * rateI
      # Donor j -> kLo, kHi: rate per alpha_j is sym * bij * (alpha_i / vols[i])
      let rateJ = sym * bij * (max(alpha[i], 0.0) / vols[i])
      if kLo != j and phiLo > 0.0: rMat[kLo][j] += phiLo * rateJ
      if kHi != j and phiHi > 0.0: rMat[kHi][j] += phiHi * rateJ

  # 2. Breakup from bin j >= 1
  for j in 1 ..< nBins:
    let sj = sBreak[j]
    if sj <= 0.0: continue
    case cfg.daughterMode
    of dmSymmetricBinary:
      let vd = 0.5 * vols[j]
      if vd <= vols[0]:
        rMat[0][j] += sj
      else:
        var m = 0
        while m + 1 < j and vols[m + 1] < vd:
          inc m
        let etaLo = (vols[m + 1] - vd) / (vols[m + 1] - vols[m])
        let etaHi = (vd - vols[m]) / (vols[m + 1] - vols[m])
        let phiLo = (2.0 * etaLo * vols[m]) / vols[j]
        let phiHi = (2.0 * etaHi * vols[m + 1]) / vols[j]
        if m != j and phiLo > 0.0: rMat[m][j] += phiLo * sj
        if (m + 1) != j and phiHi > 0.0: rMat[m + 1][j] += phiHi * sj
    of dmErosion:
      let phi0 = vols[0] / vols[j]
      rMat[0][j] += phi0 * sj
      let vr = vols[j] - vols[0]
      if vr <= vols[0]:
        rMat[0][j] += (vr / vols[j]) * sj
      else:
        var m = 0
        while m + 1 < j and vols[m + 1] < vr:
          inc m
        let etaLo = (vols[m + 1] - vr) / (vols[m + 1] - vols[m])
        let etaHi = (vr - vols[m]) / (vols[m + 1] - vols[m])
        let phiLo = (etaLo * vols[m]) / vols[j]
        let phiHi = (etaHi * vols[m + 1]) / vols[j]
        if m != j and phiLo > 0.0: rMat[m][j] += phiLo * sj
        if (m + 1) != j and phiHi > 0.0: rMat[m + 1][j] += phiHi * sj

func solvePatankar4x4*(
  nBins: int;
  dt: float64;
  rMat: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]];
  rhs: array[MaxFlakeSizeBins, float64];
): array[MaxFlakeSizeBins, float64] {.inline.} =
  ## Solves (I + dt * L) * x = rhs where L has non-positive off-diagonals -rMat[m][j]
  ## and column sums of L equal 0 (exact M-matrix, unconditionally positive & conservative).
  var a: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  var b = rhs
  for j in 0 ..< nBins:
    var outSum = 0.0
    for m in 0 ..< nBins:
      if m != j:
        let v = max(rMat[m][j], 0.0)
        a[m][j] = -dt * v
        outSum += v
    a[j][j] = 1.0 + dt * outSum

  # Gaussian elimination with partial pivoting on tiny nBins <= 4 matrix
  for col in 0 ..< nBins:
    var piv = col
    var maxAbs = abs(a[col][col])
    for row in col + 1 ..< nBins:
      let v = abs(a[row][col])
      if v > maxAbs:
        maxAbs = v
        piv = row
    if piv != col:
      for k in col ..< nBins:
        swap(a[col][k], a[piv][k])
      swap(b[col], b[piv])
    let invPiv = 1.0 / a[col][col]
    for row in col + 1 ..< nBins:
      let fac = a[row][col] * invPiv
      a[row][col] = 0.0
      for k in col + 1 ..< nBins:
        a[row][k] -= fac * a[col][k]
      b[row] -= fac * b[col]

  for i in countdown(nBins - 1, 0):
    var s = b[i]
    for k in i + 1 ..< nBins:
      s -= a[i][k] * result[k]
    result[i] = max(0.0, s / a[i][i])

func stepFlakePbe*[T: SomeFloat](
  cfg: FlakePbeDef[T];
  nBins: int;
  dt: float64;
  vols: array[MaxFlakeSizeBins, float64];
  beta: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]];
  sBreak: array[MaxFlakeSizeBins, float64];
  alphaIn: array[MaxFlakeSizeBins, float64];
): array[MaxFlakeSizeBins, float64] {.inline.} =
  ## Unconditionally positive & volume-conserving MPE (1st-order) or MPRK22 (2nd-order)
  ## step for the 4-bin fixed-pivot population balance equation.
  if (not cfg.enabled) or nBins <= 1 or dt <= 0.0:
    return alphaIn
  var r1: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  buildPbeRateMatrix(cfg, nBins, vols, beta, sBreak, alphaIn, r1)
  let aStar = solvePatankar4x4(nBins, dt, r1, alphaIn)
  if not cfg.useMprk2:
    return aStar

  # MPRK22 (Kopecz & Meister 2018, alpha=1):
  # p_avg[m][j] = 0.5 * (r1[m][j]*alphaIn[j] + r2[m][j]*aStar[j])
  # weighted by aStar[j]: rEff[m][j] = p_avg[m][j] / aStar[j]
  # To avoid 0/0 when aStar[j] == 0 (which implies alphaIn[j] == 0 and no inflow),
  # fall back to 0.5*(r1[m][j] + r2[m][j]) when aStar[j] <= 1e-300.
  var r2: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  buildPbeRateMatrix(cfg, nBins, vols, beta, sBreak, aStar, r2)
  var rEff: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  for j in 0 ..< nBins:
    let aj0 = max(alphaIn[j], 0.0)
    let ajS = max(aStar[j], 0.0)
    for m in 0 ..< nBins:
      if m == j: continue
      if ajS > 1e-300:
        let pAvg = 0.5 * (r1[m][j] * aj0 + r2[m][j] * ajS)
        rEff[m][j] = pAvg / ajS
      else:
        rEff[m][j] = 0.5 * (r1[m][j] + r2[m][j])
  solvePatankar4x4(nBins, dt, rEff, alphaIn)

# =============================================================================
# Shields Critical Shear Stress & Bed-Load Resuspension
# =============================================================================

func evalDimensionlessGrainDia*(dP, rhoP, rhoF, muF, gMag: float64): float64 {.inline.} =
  if dP <= 0.0 or rhoP <= rhoF or rhoF <= 1e-12 or muF <= 1e-12 or gMag <= 0.0:
    return 0.0
  let sMinus1 = (rhoP - rhoF) / rhoF
  let nu = muF / rhoF
  dP * cbrt((sMinus1 * gMag) / (nu * nu))

func evalCriticalShieldsSoulsby*(dStar: float64): float64 {.inline.} =
  ## Soulsby & Whitehouse (1997) explicit critical Shields parameter theta_c(D_*).
  let ds = max(dStar, 0.0)
  0.30 / (1.0 + 1.2 * ds) + 0.055 * (1.0 - exp(-0.020 * ds))

func evalCriticalBedShear*[T: SomeFloat](
  cfg: BedResuspensionDef[T];
  dP, rhoP, rhoF, muF, gMag: float64;
  cosBedSlope: float64 = 1.0;
): tuple[tauCrit, thetaCrit, dStar: float64] {.inline.} =
  if dP <= 0.0 or rhoP <= rhoF or rhoF <= 1e-12 or muF <= 1e-12 or gMag <= 0.0:
    return (0.0, 0.0, 0.0)
  let dStar = evalDimensionlessGrainDia(dP, rhoP, rhoF, muF, gMag)
  let thetaC = evalCriticalShieldsSoulsby(dStar)
  var tauC = thetaC * (rhoP - rhoF) * gMag * dP
  # Optional cohesive yield stress augmentation for fine flakes
  let tauCoh = max(float64(cfg.tauCohesive), 0.0)
  if tauCoh > 0.0:
    let dRef = max(float64(cfg.dCohesiveRef), 1e-9)
    let expCoh = max(float64(cfg.cohesiveExp), 0.0)
    tauC += tauCoh * pow(dRef / dP, expCoh)
  # Soulsby (1997) bed-slope factor for inclined floor (cosBedSlope = -n . gHat)
  let cBeta = clamp(cosBedSlope, -1.0, 1.0)
  if cBeta < 0.999999:
    if cBeta <= 0.0:
      tauC = 0.0  # vertical wall or overhang: gravity does not hold loose bed
    else:
      let betaRad = arccos(cBeta)
      let phiRad = degToRad(clamp(float64(cfg.reposeAngleDeg), 5.0, 80.0))
      let slopeFac = max(0.0, sin(phiRad - betaRad) / sin(phiRad))
      tauC *= slopeFac
  (tauC, thetaC, dStar)

func evalBedResuspensionFlux*[T: SomeFloat](
  cfg: BedResuspensionDef[T];
  dP, rhoP, rhoF, muF, gMag, tauWall, bedFrac: float64;
  cosBedSlope: float64 = 1.0;
): float64 {.inline.} =
  ## Volumetric solid pickup flux E_k [m^3_solid / (m^2 * s)] for bin k.
  if (not cfg.enabled) or bedFrac <= 0.0 or tauWall <= 0.0:
    return 0.0
  let (tauC, _, dStar) = evalCriticalBedShear(cfg, dP, rhoP, rhoF, muF, gMag, cosBedSlope)
  if tauC <= 1e-30:
    return 0.0
  let excess = tauWall / tauC - 1.0
  if excess <= 0.0:
    return 0.0
  let fBed = clamp(bedFrac, 0.0, 1.0)
  case cfg.model
  of rmPartheniades:
    let me = max(float64(cfg.erosionRate), 0.0)
    let ne = max(float64(cfg.erosionExp), 0.1)
    (me / max(rhoP, 1e-9)) * fBed * pow(excess, ne)
  of rmVanRijn:
    let sMinus1 = max((rhoP - rhoF) / max(rhoF, 1e-12), 0.0)
    0.00033 * fBed * sqrt(sMinus1 * gMag * dP) * pow(max(dStar, 1e-12), 0.3) * pow(excess, 1.5)

func evalMeyerPeterMullerPhi*(theta, thetaCrit: float64): float64 {.inline.} =
  let ex = max(0.0, theta - thetaCrit)
  8.0 * ex * sqrt(ex)

