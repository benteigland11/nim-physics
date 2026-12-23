## Cycle 149 (Slot 1) Prototype:
## Polydisperse Flake Population Balance (Smoluchowski Coagulation + Shear Breakup,
## Kumar-Ramkrishna Fixed-Pivot + MPRK22) & Shields Bed-Load Resuspension
import std/[math, monotimes, times, strformat]

const MaxFlakeSizeBins* = 4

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

# =============================================================================
# FNV-1a Determinism Hash Helper
# =============================================================================
proc hashF64(h: var uint64; v: float64) =
  let bits = cast[uint64](v)
  for b in 0 ..< 8:
    h = (h xor ((bits shr (b * 8)) and 0xFF'u64)) * 1099511628211'u64

proc runBench[T: SomeFloat](label: string) =
  var hHash = 14695981039346656037'u64
  # ---------------------------------------------------------------------------
  # PBE-1: Constant-kernel Smoluchowski analytical N_tot(t) & order of accuracy
  # ---------------------------------------------------------------------------
  var pbe1 = FlakePbeDef[T](
    enabled: true, coagShearModel: csmSmoluchowski, breakupModel: bmPowerLaw,
    daughterMode: dmSymmetricBinary, enableBrownian: false, enableShearCoag: false,
    enableDiffSettling: false, enableBreakup: false,
    collisionEff: T(1.0), fractalDim: T(3.0), useMprk2: true
  )
  let v0 = 1.0e-15
  let volsGeom = [v0, 2.0 * v0, 4.0 * v0, 8.0 * v0]
  let beta0 = 1.0e-12
  var betaConst: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  for i in 0 ..< 4:
    for j in 0 ..< 4:
      betaConst[i][j] = beta0
  let sZero = [0.0, 0.0, 0.0, 0.0]
  # Initial N0 = 1e12 / m^3 => alpha0 = 1e-3, tau_coag = 2 / (beta0 * N0) = 2.0 s
  let nInit = 1.0e12
  let aInit = [nInit * v0, 0.0, 0.0, 0.0]
  let tEnd = 0.25 # early time before top-bin overflow (< 0.1% in bin 3)
  var errMpe = [0.0, 0.0]
  var errMprk = [0.0, 0.0]
  for idx, nSteps in [10, 20]:
    let dt = tEnd / float64(nSteps)
    var a1 = aInit
    var a2 = aInit
    pbe1.useMprk2 = false
    for _ in 0 ..< nSteps: a1 = stepFlakePbe(pbe1, 4, dt, volsGeom, betaConst, sZero, a1)
    pbe1.useMprk2 = true
    for _ in 0 ..< nSteps: a2 = stepFlakePbe(pbe1, 4, dt, volsGeom, betaConst, sZero, a2)
    let nExact = nInit / (1.0 + 0.5 * beta0 * nInit * tEnd)
    var n1 = 0.0
    var n2 = 0.0
    for k in 0 ..< 4:
      n1 += a1[k] / volsGeom[k]
      n2 += a2[k] / volsGeom[k]
    errMpe[idx] = abs(n1 - nExact) / nExact
    errMprk[idx] = abs(n2 - nExact) / nExact
  # Also compute pure temporal convergence order vs fine reference (nSteps = 4000)
  var aRef = aInit
  pbe1.useMprk2 = true
  for _ in 0 ..< 4000: aRef = stepFlakePbe(pbe1, 4, tEnd / 4000.0, volsGeom, betaConst, sZero, aRef)
  var tErrMprk = [0.0, 0.0]
  for idx, nSteps in [10, 20]:
    var a2 = aInit
    for _ in 0 ..< nSteps: a2 = stepFlakePbe(pbe1, 4, tEnd / float64(nSteps), volsGeom, betaConst, sZero, a2)
    var dMax = 0.0
    for k in 0 ..< 4: dMax = max(dMax, abs(a2[k] - aRef[k]))
    tErrMprk[idx] = dMax
  let ordMpe = ln(errMpe[0] / max(errMpe[1], 1e-16)) / ln(2.0)
  let ordMprk = ln(tErrMprk[0] / max(tErrMprk[1], 1e-16)) / ln(2.0)

  # ---------------------------------------------------------------------------
  # PBE-2: Stiff positivity & exact volume conservation (beta*N*dt = 100, S*dt = 500)
  # ---------------------------------------------------------------------------
  var pbeStiff = FlakePbeDef[T](
    enabled: true, coagShearModel: csmSaffmanTurner, breakupModel: bmPowerLaw,
    daughterMode: dmSymmetricBinary, enableBrownian: true, enableShearCoag: true,
    enableDiffSettling: true, enableBreakup: true,
    collisionEff: T(0.8), fractalDim: T(2.4), kBreakup: T(0.05),
    breakupShearExp: T(1.0), breakupSizeExp: T(1.0), gBreakupCrit: T(5.0),
    useMprk2: true
  )
  let diam4 = [20e-6, 50e-6, 125e-6, 300e-6]
  var vols4: array[MaxFlakeSizeBins, float64]
  var dEff4: array[MaxFlakeSizeBins, float64]
  for k in 0 ..< 4:
    vols4[k] = (PI / 6.0) * diam4[k] * diam4[k] * diam4[k]
    dEff4[k] = evalEffectiveDiameter(diam4[k], diam4[0], float64(pbeStiff.fractalDim))
  let vt4 = [0.0002, 0.0012, 0.0065, 0.0220]
  var betaStiff: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  var sStiff: array[MaxFlakeSizeBins, float64]
  let gExtreme = 5000.0
  for i in 0 ..< 4:
    sStiff[i] = evalBreakupRate(pbeStiff, i, dEff4[i], dEff4[0], gExtreme)
    for j in 0 ..< 4:
      betaStiff[i][j] = evalCoagKernel(pbeStiff, dEff4[i], dEff4[j], vt4[i], vt4[j], gExtreme, 300.0, 1e-3)
  var aStiff = [0.02, 0.03, 0.04, 0.01]
  let vTot0 = aStiff[0] + aStiff[1] + aStiff[2] + aStiff[3]
  var minAlpha = 1e99
  var maxVolErr = 0.0
  for _ in 0 ..< 200:
    aStiff = stepFlakePbe(pbeStiff, 4, 1.0, vols4, betaStiff, sStiff, aStiff)
    var s = 0.0
    for k in 0 ..< 4:
      minAlpha = min(minAlpha, aStiff[k])
      s += aStiff[k]
    maxVolErr = max(maxVolErr, abs(s - vTot0) / vTot0)
  for k in 0 ..< 4: hashF64(hHash, float64(T(aStiff[k])))

  # ---------------------------------------------------------------------------
  # PBE-3: Coagulation-Breakup Unique Dynamic Equilibrium & Shear-Downshift
  # ---------------------------------------------------------------------------
  var aFromFine = [0.01, 0.0, 0.0, 0.0]
  var aFromCoarse = [0.0, 0.0, 0.0, 0.01]
  let gMod = 80.0
  var betaMod: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  var sMod: array[MaxFlakeSizeBins, float64]
  for i in 0 ..< 4:
    sMod[i] = evalBreakupRate(pbeStiff, i, dEff4[i], dEff4[0], gMod)
    for j in 0 ..< 4:
      betaMod[i][j] = evalCoagKernel(pbeStiff, dEff4[i], dEff4[j], vt4[i], vt4[j], gMod, 300.0, 1e-3)
  for _ in 0 ..< 500:
    aFromFine = stepFlakePbe(pbeStiff, 4, 0.1, vols4, betaMod, sMod, aFromFine)
    aFromCoarse = stepFlakePbe(pbeStiff, 4, 0.1, vols4, betaMod, sMod, aFromCoarse)
  var eqDiff = 0.0
  var d32NumMod = 0.0
  var d32DenMod = 0.0
  for k in 0 ..< 4:
    eqDiff = max(eqDiff, abs(aFromFine[k] - aFromCoarse[k]))
    d32NumMod += aFromFine[k]
    d32DenMod += aFromFine[k] / diam4[k]
    hashF64(hHash, float64(T(aFromFine[k])))
  let d32Mod = d32NumMod / d32DenMod

  # Higher shear G = 800/s -> smaller equilibrium Sauter mean diameter d32
  var aHi = [0.01, 0.0, 0.0, 0.0]
  var betaHi: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  var sHi: array[MaxFlakeSizeBins, float64]
  for i in 0 ..< 4:
    sHi[i] = evalBreakupRate(pbeStiff, i, dEff4[i], dEff4[0], 800.0)
    for j in 0 ..< 4:
      betaHi[i][j] = evalCoagKernel(pbeStiff, dEff4[i], dEff4[j], vt4[i], vt4[j], 800.0, 300.0, 1e-3)
  for _ in 0 ..< 500:
    aHi = stepFlakePbe(pbeStiff, 4, 0.05, vols4, betaHi, sHi, aHi)
  var d32DenHi = 0.0
  for k in 0 ..< 4: d32DenHi += aHi[k] / diam4[k]
  let d32Hi = 0.01 / d32DenHi

  # ---------------------------------------------------------------------------
  # SHIELDS-1: Soulsby-Whitehouse curve, van Rijn pickup, MPM diagnostic
  # ---------------------------------------------------------------------------
  let th0 = evalCriticalShieldsSoulsby(0.0)
  let thInf = evalCriticalShieldsSoulsby(1e6)
  let th12 = evalCriticalShieldsSoulsby(12.0)
  let bedCfgVR = BedResuspensionDef[T](
    enabled: true, model: rmVanRijn, erosionRate: T(1e-4), erosionExp: T(1.0),
    tauCohesive: T(0.0), dCohesiveRef: T(50e-6), cohesiveExp: T(1.0), reposeAngleDeg: T(32.0)
  )
  let (tauC200, thC200, dStar200) = evalCriticalBedShear(bedCfgVR, 200e-6, 2650.0, 1000.0, 1e-3, 9.81)
  let eVr200 = evalBedResuspensionFlux(bedCfgVR, 200e-6, 2650.0, 1000.0, 1e-3, 9.81, 2.0 * tauC200, 1.0)
  let eVrExact = 0.00033 * sqrt(1.65 * 9.81 * 200e-6) * pow(dStar200, 0.3) * pow(1.0, 1.5)
  let phiMpm = evalMeyerPeterMullerPhi(2.0 * thC200, thC200)
  let phiMpmExact = 8.0 * pow(thC200, 1.5)
  hashF64(hHash, float64(T(tauC200)))
  hashF64(hHash, float64(T(eVr200)))

  # ---------------------------------------------------------------------------
  # SHIELDS-2: 3-bin size-selective winnowing, bed armoring & exact conservation
  # ---------------------------------------------------------------------------
  let dBed = [25e-6, 80e-6, 250e-6]
  let rhoBed = 2650.0
  let vFluid = 1.0e-4   # 100 cm^3 fluid cell
  let aPatch = 1.0e-2   # 100 cm^2 bed patch
  let alphaPack = 0.60
  var bedVol = [1.0e-6, 1.0e-6, 1.0e-6]  # 1 cm^3 solid per bin
  var suspAlpha = [0.0, 0.0, 0.0]
  let vSolidInit = bedVol[0] + bedVol[1] + bedVol[2]
  var tauC3: array[3, float64]
  for k in 0 ..< 3:
    tauC3[k] = evalCriticalBedShear(bedCfgVR, dBed[k], rhoBed, 1000.0, 1e-3, 9.81).tauCrit

  # Phase 1: tau = 0.5 * tauC3[0] -> zero resuspension
  let dtBed = 0.05
  proc stepBed(tauW: float64; nSteps: int) =
    for _ in 0 ..< nSteps:
      let bTot = bedVol[0] + bedVol[1] + bedVol[2]
      if bTot <= 0.0: break
      let aTot = suspAlpha[0] + suspAlpha[1] + suspAlpha[2]
      let headroom = max(0.0, (alphaPack - aTot) * vFluid)
      var req: array[3, float64]
      var reqSum = 0.0
      for k in 0 ..< 3:
        let eK = evalBedResuspensionFlux(bedCfgVR, dBed[k], rhoBed, 1000.0, 1e-3, 9.81, tauW, bedVol[k] / bTot)
        req[k] = min(bedVol[k], eK * aPatch * dtBed)
        reqSum += req[k]
      let sc = if reqSum > headroom and reqSum > 0.0: headroom / reqSum else: 1.0
      for k in 0 ..< 3:
        let dv = req[k] * sc
        bedVol[k] = max(0.0, bedVol[k] - dv)
        suspAlpha[k] += dv / vFluid

  stepBed(0.5 * tauC3[0], 50)
  let p1Resusp = (suspAlpha[0] + suspAlpha[1] + suspAlpha[2]) * vFluid
  # Phase 2: mid-shear between tauC3[0] and tauC3[2] -> fine winnows, coarse armors
  let tauMid = 0.5 * (tauC3[1] + tauC3[2])
  stepBed(tauMid, 200)
  let p2Bed0 = bedVol[0]
  let p2Bed2 = bedVol[2]
  # Phase 3: high shear > 3 * tauC3[2] -> full mobilization
  stepBed(4.0 * tauC3[2], 400)
  let vSolidEnd = bedVol[0] + bedVol[1] + bedVol[2] + (suspAlpha[0] + suspAlpha[1] + suspAlpha[2]) * vFluid
  let bedConsErr = abs(vSolidEnd - vSolidInit) / vSolidInit
  for k in 0 ..< 3:
    hashF64(hHash, float64(T(bedVol[k])))
    hashF64(hHash, float64(T(suspAlpha[k])))

  # Microbenchmark & zero-alloc check
  let mem0 = getOccupiedMem()
  let t0 = getMonoTime()
  var aBench = [0.005, 0.003, 0.001, 0.001]
  for _ in 0 ..< 10000:
    aBench = stepFlakePbe(pbeStiff, 4, 0.01, vols4, betaMod, sMod, aBench)
  let dtNs = float64((getMonoTime() - t0).inNanoseconds) / 10000.0
  let memDelta = getOccupiedMem() - mem0

  echo fmt"[{label}] PBE-1: MPE err={errMpe[1]:.3e} (ord={ordMpe:.2f}), MPRK22 err={errMprk[1]:.3e} (ord={ordMprk:.2f})"
  echo fmt"[{label}] PBE-2: stiff minAlpha={minAlpha:.3e}, maxVolErr={maxVolErr:.3e}"
  echo fmt"[{label}] PBE-3: eqDiff={eqDiff:.3e}, d32(G=80)={d32Mod*1e6:.2f} um -> d32(G=800)={d32Hi*1e6:.2f} um"
  echo fmt"[{label}] SHIELDS-1: th(0)={th0:.4f}, th(12)={th12:.4f}, th(inf)={thInf:.4f}, tauC(200um)={tauC200:.4f} Pa, vrErr={abs(eVr200-eVrExact)/eVrExact:.2e}, mpmErr={abs(phiMpm-phiMpmExact)/phiMpmExact:.2e}"
  echo fmt"[{label}] SHIELDS-2: tauC3=[{tauC3[0]:.4f}, {tauC3[1]:.4f}, {tauC3[2]:.4f}] Pa, p1Resusp={p1Resusp:.2e}, p2Bed0={p2Bed0*1e6:.4f}cm3 p2Bed2={p2Bed2*1e6:.4f}cm3, consErr={bedConsErr:.3e}"
  echo fmt"[{label}] PERF: {dtNs:.1f} ns/step, allocDelta={memDelta} B, hash=0x{hHash:016X} (sink={aBench[0]:.3e})"

runBench[float64]("f64")
runBench[float32]("f32")
