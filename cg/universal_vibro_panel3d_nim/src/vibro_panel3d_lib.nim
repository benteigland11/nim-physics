## Pure-Nim, zero-dependency generic 3D elastic wall panel vibro-acoustics library
## over `T: SomeFloat` (`float32` & `float64`).
##
## Provides:
## - Kirchhoff-Love rectangular plate modal basis (simply-supported & Warburton/Blevins clamped)
## - Fluid-loaded wet eigenfrequencies via modal added mass (Junger & Feit 1986)
## - Wallace (1972) modal radiation efficiency via 16x16 Gauss-Legendre quadrature + low-k asymptotes
## - Cremer / Fahy & Gardonio coincidence-aware field-incidence transmission loss
## - Energy-conserving Newmark-beta trapezoidal and exact ZOH exponential modal integrators
## - Fixed-capacity stack arrays (`MaxWallModes = 36`), zero steady-state allocations
## - Canonical 64-bit FNV-1a panel state hash

import std/math
const
  MaxWallModes* = 36
  MaxGlPts = 16

type
  WallBcKind* = enum
    wbcSimplySupported
    wbcClamped

  ElasticWallSpec*[T: SomeFloat] = object
    lx*, ly*, thickness*: T
    rhoSolid*, youngE*, poissonNu*, lossFactor*: T
    rhoFluidInt*, cFluidInt*: T
    rhoFluidExt*, cFluidExt*: T
    bc*: WallBcKind
    maxModeM*, maxModeN*: int

  WallMode*[T: SomeFloat] = object
    m*, n*: int
    kx*, ky*, kb*: T
    fVacuo*, omegaVacuo*: T
    fWet*, omegaWet*: T
    mSolid*, mAddedInt*, mAddedExt*, mEff*: T
    kStiff*: T
    sigmaInt*, sigmaExt*: T
    rRadInt*, rRadExt*, cStruct*, cTot*: T
    zetaStruct*, zetaRadInt*, zetaRadExt*: T
    normalCouple*: T ## integral of phi_mn over panel area (4*a*b/(pi^2*m*n) for odd-odd, else 0)
    # Modal state
    q*, v*, a*: T
    # Exact exponential integrator coefficients (precomputed for dt)
    expDt*: T
    exA11*, exA12*, exA21*, exA22*: T
    exB1*, exB2*: T

  ElasticWallPanel*[T: SomeFloat] = object
    spec*: ElasticWallSpec[T]
    flexRigidity*: T
    arealMass*: T
    area*: T
    fCritInt*, fCritExt*: T
    nModes*: int
    modes*: array[MaxWallModes, WallMode[T]]
    # Cumulative energy ledger (float64 for lossless energy conservation checks)
    eWorkIn*: float64
    eDissipStruct*: float64
    eRadInt*: float64
    eRadExt*: float64

# 16-point Gauss-Legendre nodes and weights on [0, 1]
const
  Gl16X: array[16, float64] = [
    0.005299532504175034, 0.027712488463383712, 0.06718439880608413, 0.12229779582249848,
    0.19106187779867812,  0.2709916111713863,   0.35919822461037054, 0.4524937450811813,
    0.5475062549188187,   0.6408017753896295,   0.7290083888286137,  0.8089381222013219,
    0.8777022041775015,   0.9328156011939159,   0.9722875115366163,  0.9947004674958250
  ]
  Gl16W: array[16, float64] = [
    0.013576229705877047, 0.031126761969323946, 0.04757925584124639, 0.062314485627766936,
    0.07479799440828837,  0.08457825969750127,  0.09130170752246179, 0.09472530522753425,
    0.09472530522753425,  0.09130170752246179,  0.08457825969750127, 0.07479799440828837,
    0.062314485627766936, 0.04757925584124639,  0.031126761969323946, 0.013576229705877047
  ]

func wallaceFactorSq(u: float64; modeIdx: int): float64 {.inline.} =
  ## Evaluates [cos(u/2) / ((u/(m*pi))^2 - 1)]^2 (odd m) or [sin(u/2) / ...]^2 (even m)
  ## with exact L'Hopital removable singularity at u = m*pi -> (m*pi/4)^2.
  let mp = float64(modeIdx) * PI
  let r = u / mp
  let denom = r * r - 1.0
  if abs(denom) < 1e-7:
    # Exact limit: |(mp/4) * (1 - (r-1)/2)|^2
    let lim = 0.25 * mp
    return lim * lim
  let num = if (modeIdx and 1) == 1: cos(0.5 * u) else: sin(0.5 * u)
  let val = num / denom
  val * val

func evalWallaceRadiationEfficiency*(k0, lx, ly: float64; m, n: int): float64 =
  ## Exact baffled simply-supported rectangular panel modal radiation efficiency
  ## via Wallace (1972) JASA 51(3B):946-952 Eq. (9) 2D hemispherical Rayleigh integral
  ## using 16x16 Gauss-Legendre quadrature on (theta, phi) in [0, pi/2]^2.
  if k0 <= 0.0 or lx <= 0.0 or ly <= 0.0 or m <= 0 or n <= 0:
    return 0.0
  let halfPi = 0.5 * PI
  # Subdivide theta when k0*max(lx,ly) is large to preserve quadrature accuracy at supersonic lobes
  let ka = k0 * max(lx, ly)
  let nSub = if ka > 12.0: 3 elif ka > 5.0: 2 else: 1
  let dTh = halfPi / float64(nSub)
  var sum = 0.0
  for sTh in 0 ..< nSub:
    let th0 = float64(sTh) * dTh
    for i in 0 ..< MaxGlPts:
      let theta = th0 + dTh * Gl16X[i]
      let sinTh = sin(theta)
      let wTh = dTh * Gl16W[i] * sinTh
      let kaS = k0 * lx * sinTh
      let kbS = k0 * ly * sinTh
      var sumPhi = 0.0
      for j in 0 ..< MaxGlPts:
        let phi = halfPi * Gl16X[j]
        let alpha = kaS * cos(phi)
        let beta = kbS * sin(phi)
        sumPhi += (halfPi * Gl16W[j]) * wallaceFactorSq(alpha, m) * wallaceFactorSq(beta, n)
      sum += wTh * sumPhi
  let pref = (64.0 * k0 * k0 * lx * ly) / (pow(PI, 6.0) * float64(m * m * n * n))
  pref * sum

func evalWallaceLowFreqAsymptote*(k0, lx, ly: float64; m, n: int): float64 {.inline.} =
  ## Exact low-frequency (k0*a, k0*b << 1) asymptote from Wallace (1972) Eqs. (15)-(18).
  let pi5 = pow(PI, 5.0)
  let mn2 = float64(m * m * n * n)
  let oddM = (m and 1) == 1
  let oddN = (n and 1) == 1
  if oddM and oddN:
    (32.0 * k0 * k0 * lx * ly) / (pi5 * mn2)
  elif oddM and not oddN:
    (8.0 * pow(k0, 4.0) * lx * ly * ly * ly) / (3.0 * pi5 * mn2)
  elif not oddM and oddN:
    (8.0 * pow(k0, 4.0) * lx * lx * lx * ly) / (3.0 * pi5 * mn2)
  else:
    (2.0 * pow(k0, 6.0) * lx * lx * lx * ly * ly * ly) / (15.0 * pi5 * mn2)

func evalModalFluidAddedMassPerArea*(rhoF, cF, omega, kb, panelCharLen: float64): float64 {.inline.} =
  ## Subsonic compressible fluid-loading added mass per unit area (Junger & Feit 1986;
  ## Fahy & Gardonio 2007) with finite-panel aperture regularization near coincidence k0 ~ kb
  ## and smooth rolloff to 0 in the supersonic regime k0 > kb.
  if rhoF <= 0.0 or kb <= 0.0:
    return 0.0
  let k0 = if cF > 0.0: omega / cF else: 0.0
  let dk = PI / max(panelCharLen, 1e-6) # finite-panel wavenumber bandwidth
  let diff = kb * kb - k0 * k0
  if diff <= 0.0:
    # Supersonic: reactive inertia rolls off smoothly as 1/(k0^2 - kb^2 + dk^2)^(1/2) scaled by aperture
    let reg = sqrt(diff * diff + dk * dk * kb * kb)
    let blend = exp(-2.0 * (k0 - kb) / max(dk, 1e-9))
    return (rhoF / sqrt(reg)) * blend
  # Subsonic: exact rhoF / sqrt(kb^2 - k0^2) regularized at k0 -> kb by finite-panel dk
  let kEff = sqrt(max(diff, dk * kb * 0.25))
  rhoF / kEff

func solveWetEigenfreq*(
  ms, flexD, kb, rhoInt, cInt, rhoExt, cExt, charLen: float64
): tuple[omegaWet, mAddInt, mAddExt: float64] =
  ## Solves omega^2 * (ms + mAddInt(omega) + mAddExt(omega)) = D * kb^4
  ## via damped fixed-point iteration starting from exact incompressible wet frequency.
  let k4D = flexD * kb * kb * kb * kb
  let mAdd0Int = if rhoInt > 0.0: rhoInt / kb else: 0.0
  let mAdd0Ext = if rhoExt > 0.0: rhoExt / kb else: 0.0
  var omega = sqrt(k4D / max(ms + mAdd0Int + mAdd0Ext, 1e-30))
  var maI = mAdd0Int
  var maE = mAdd0Ext
  for _ in 0 ..< 12:
    maI = evalModalFluidAddedMassPerArea(rhoInt, cInt, omega, kb, charLen)
    maE = evalModalFluidAddedMassPerArea(rhoExt, cExt, omega, kb, charLen)
    let omegaNew = sqrt(k4D / max(ms + maI + maE, 1e-30))
    if abs(omegaNew - omega) <= 1e-12 * max(omega, 1.0):
      omega = omegaNew
      break
    omega = 0.5 * (omega + omegaNew)
  (omega, maI, maE)

func initElasticWallPanel*[T: SomeFloat](spec: ElasticWallSpec[T]): ElasticWallPanel[T] =
  result.spec = spec
  let lx = float64(spec.lx)
  let ly = float64(spec.ly)
  let h = float64(spec.thickness)
  let E = float64(spec.youngE)
  let nu = float64(spec.poissonNu)
  let rhoS = float64(spec.rhoSolid)
  let etaS = max(float64(spec.lossFactor), 0.0)
  let rhoI = max(float64(spec.rhoFluidInt), 0.0)
  let cI = max(float64(spec.cFluidInt), 1.0)
  let rhoE = max(float64(spec.rhoFluidExt), 0.0)
  let cE = max(float64(spec.cFluidExt), 1.0)

  let flexD = (E * h * h * h) / (12.0 * (1.0 - nu * nu))
  let ms = rhoS * h
  let area = lx * ly
  let charLen = sqrt(area)

  result.flexRigidity = T(flexD)
  result.arealMass = T(ms)
  result.area = T(area)
  result.fCritInt = T((cI * cI) / (2.0 * PI) * sqrt(ms / flexD))
  result.fCritExt = T((cE * cE) / (2.0 * PI) * sqrt(ms / flexD))

  let mMax = clamp(spec.maxModeM, 1, 6)
  let nMax = clamp(spec.maxModeN, 1, 6)
  var idx = 0
  for m in 1 .. mMax:
    for n in 1 .. nMax:
      if idx >= MaxWallModes: break
      # Warburton (1954) / Blevins (1979) effective wavenumber for SS vs Clamped
      var kx, ky: float64
      if spec.bc == wbcSimplySupported:
        kx = float64(m) * PI / lx
        ky = float64(n) * PI / ly
      else:
        let gx = if m == 1: 1.506 else: float64(m) + 0.5
        let gy = if n == 1: 1.506 else: float64(n) + 0.5
        kx = gx * PI / lx
        ky = gy * PI / ly
      let kb = sqrt(kx * kx + ky * ky)
      let omega0 = sqrt(flexD / ms) * kb * kb
      let (omegaW, maI, maE) = solveWetEigenfreq(ms, flexD, kb, rhoI, cI, rhoE, cE, charLen)

      let mSolidMode = 0.25 * area * ms
      let mAddIMode = 0.25 * area * maI
      let mAddEMode = 0.25 * area * maE
      let mEff = mSolidMode + mAddIMode + mAddEMode
      let kStiff = 0.25 * area * flexD * kb * kb * kb * kb

      let k0I = omegaW / cI
      let k0E = omegaW / cE
      let sigI = if rhoI > 0.0: evalWallaceRadiationEfficiency(k0I, lx, ly, m, n) else: 0.0
      let sigE = if rhoE > 0.0: evalWallaceRadiationEfficiency(k0E, lx, ly, m, n) else: 0.0

      let rRadI = 0.25 * rhoI * cI * area * sigI
      let rRadE = 0.25 * rhoE * cE * area * sigE
      let zetaS = 0.5 * etaS
      let cStruct = 2.0 * zetaS * mEff * omegaW
      let cTot = cStruct + rRadI + rRadE
      let zetaRI = rRadI / max(2.0 * mEff * omegaW, 1e-30)
      let zetaRE = rRadE / max(2.0 * mEff * omegaW, 1e-30)

      let normC =
        if ((m and 1) == 1) and ((n and 1) == 1):
          (4.0 * area) / (PI * PI * float64(m * n))
        else:
          0.0

      result.modes[idx] = WallMode[T](
        m: m, n: n,
        kx: T(kx), ky: T(ky), kb: T(kb),
        fVacuo: T(omega0 / (2.0 * PI)), omegaVacuo: T(omega0),
        fWet: T(omegaW / (2.0 * PI)), omegaWet: T(omegaW),
        mSolid: T(mSolidMode), mAddedInt: T(mAddIMode), mAddedExt: T(mAddEMode),
        mEff: T(mEff), kStiff: T(kStiff),
        sigmaInt: T(sigI), sigmaExt: T(sigE),
        rRadInt: T(rRadI), rRadExt: T(rRadE), cStruct: T(cStruct), cTot: T(cTot),
        zetaStruct: T(zetaS), zetaRadInt: T(zetaRI), zetaRadExt: T(zetaRE),
        normalCouple: T(normC),
        q: T(0), v: T(0), a: T(0), expDt: T(-1)
      )
      inc idx
  result.nModes = idx

func precomputeExactExpCoeffs*[T: SomeFloat](panel: var ElasticWallPanel[T]; dt: float64) =
  ## Precomputes exact 2x2 ZOH exponential propagator for each damped harmonic mode.
  for i in 0 ..< panel.nModes:
    let mEff = float64(panel.modes[i].mEff)
    let cTot = float64(panel.modes[i].cTot)
    let kStiff = float64(panel.modes[i].kStiff)
    let wn = sqrt(kStiff / mEff)
    let zeta = cTot / (2.0 * mEff * wn)
    let alpha = zeta * wn
    var a11, a12, a21, a22: float64
    if zeta < 1.0 - 1e-9:
      let wd = wn * sqrt(1.0 - zeta * zeta)
      let e = exp(-alpha * dt)
      let c = cos(wd * dt)
      let s = sin(wd * dt)
      a11 = e * (c + (alpha / wd) * s)
      a12 = e * (s / wd)
      a21 = -e * ((wn * wn) / wd) * s
      a22 = e * (c - (alpha / wd) * s)
    elif zeta > 1.0 + 1e-9:
      let wd = wn * sqrt(zeta * zeta - 1.0)
      let e = exp(-alpha * dt)
      let c = cosh(wd * dt)
      let s = sinh(wd * dt)
      a11 = e * (c + (alpha / wd) * s)
      a12 = e * (s / wd)
      a21 = -e * ((wn * wn) / wd) * s
      a22 = e * (c - (alpha / wd) * s)
    else:
      let e = exp(-wn * dt)
      a11 = e * (1.0 + wn * dt)
      a12 = e * dt
      a21 = -e * wn * wn * dt
      a22 = e * (1.0 - wn * dt)
    let b1 = (1.0 - a11) / kStiff
    let b2 = a12 / mEff
    panel.modes[i].expDt = T(dt)
    panel.modes[i].exA11 = T(a11)
    panel.modes[i].exA12 = T(a12)
    panel.modes[i].exA21 = T(a21)
    panel.modes[i].exA22 = T(a22)
    panel.modes[i].exB1 = T(b1)
    panel.modes[i].exB2 = T(b2)

func stepPanelNewmarkTrapezoidal*[T: SomeFloat](
  panel: var ElasticWallPanel[T];
  modalForcesAvg: openArray[T];
  dt: float64;
  stepRadInt: var float64;
  stepRadExt: var float64;
) =
  ## Unconditionally stable, zero-numerical-dissipation Newmark-beta (gamma=1/2, beta=1/4)
  ## trapezoidal step with exact machine-epsilon discrete energy conservation.
  stepRadInt = 0.0
  stepRadExt = 0.0
  for i in 0 ..< panel.nModes:
    let mEff = float64(panel.modes[i].mEff)
    let cTot = float64(panel.modes[i].cTot)
    let kStiff = float64(panel.modes[i].kStiff)
    let q0 = float64(panel.modes[i].q)
    let v0 = float64(panel.modes[i].v)
    let fBar = if i < modalForcesAvg.len: float64(modalForcesAvg[i]) else: 0.0

    let denom = mEff + 0.5 * dt * cTot + 0.25 * dt * dt * kStiff
    let numer = (mEff - 0.5 * dt * cTot - 0.25 * dt * dt * kStiff) * v0 - dt * kStiff * q0 + dt * fBar
    let v1 = numer / denom
    let q1 = q0 + 0.5 * dt * (v0 + v1)
    let vBar = 0.5 * (v0 + v1)
    let a1 = (fBar - cTot * v1 - kStiff * q1) / mEff

    panel.modes[i].q = T(q1)
    panel.modes[i].v = T(v1)
    panel.modes[i].a = T(a1)

    let vBar2Dt = vBar * vBar * dt
    let dStruct = float64(panel.modes[i].cStruct) * vBar2Dt
    let dRadI = float64(panel.modes[i].rRadInt) * vBar2Dt
    let dRadE = float64(panel.modes[i].rRadExt) * vBar2Dt
    panel.eWorkIn += fBar * vBar * dt
    panel.eDissipStruct += dStruct
    panel.eRadInt += dRadI
    panel.eRadExt += dRadE
    stepRadInt += dRadI
    stepRadExt += dRadE

func stepPanelExactExp*[T: SomeFloat](
  panel: var ElasticWallPanel[T];
  modalForces: openArray[T];
  dt: float64;
) =
  ## Zero-phase-warp exact ZOH exponential modal step.
  for i in 0 ..< panel.nModes:
    let q0 = float64(panel.modes[i].q)
    let v0 = float64(panel.modes[i].v)
    let f = if i < modalForces.len: float64(modalForces[i]) else: 0.0
    let q1 = float64(panel.modes[i].exA11) * q0 + float64(panel.modes[i].exA12) * v0 + float64(panel.modes[i].exB1) * f
    let v1 = float64(panel.modes[i].exA21) * q0 + float64(panel.modes[i].exA22) * v0 + float64(panel.modes[i].exB2) * f
    panel.modes[i].q = T(q1)
    panel.modes[i].v = T(v1)

func panelMechanicalEnergy*[T: SomeFloat](panel: ElasticWallPanel[T]): float64 =
  result = 0.0
  for i in 0 ..< panel.nModes:
    let q = float64(panel.modes[i].q)
    let v = float64(panel.modes[i].v)
    result += 0.5 * float64(panel.modes[i].mEff) * v * v + 0.5 * float64(panel.modes[i].kStiff) * q * q

func evalCremerTransmissionLossDb*(
  freqHz, ms, fCrit, etaS, rhoF, cF: float64;
  thetaLimRad: float64 = 78.0 * PI / 180.0;
): tuple[tlNormalDb, tlFieldDb, tauField: float64] =
  ## Cremer (1942) / Fahy & Gardonio (2007) elastic plate transmission loss:
  ## normal-incidence mass law + field-incidence (0..thetaLim) oblique integral with coincidence dip.
  let omega = 2.0 * PI * freqHz
  let z0 = rhoF * cF
  let ratio0 = (omega * ms) / (2.0 * z0)
  let tau0 = 1.0 / (1.0 + ratio0 * ratio0)
  let tl0 = -10.0 * log10(max(tau0, 1e-30))

  let fRatio = freqHz / max(fCrit, 1e-9)
  let fRatio2 = fRatio * fRatio
  # Coincidence-aware split Gauss-Legendre quadrature on [0, thetaLimRad]:
  # For f >= fCrit, the coincidence peak at theta_c = arcsin(sqrt(fCrit/f)) has narrow
  # angular half-width dTh ~ 0.25*etaS*tan(theta_c); splitting [0, thetaLimRad] around
  # theta_c avoids quadrature aliasing of the coincidence resonance!
  var knots: array[6, float64]
  var nKnots = 0
  knots[0] = 0.0
  nKnots = 1
  if freqHz > fCrit:
    let sinTc = sqrt(fCrit / freqHz)
    if sinTc < sin(thetaLimRad):
      let tc = arcsin(sinTc)
      let hw = clamp(max(0.5 * max(etaS, 1e-3) * (sinTc / max(cos(tc), 0.1)), 0.005), 0.002, 0.15)
      for k in [tc - 6.0 * hw, tc - hw, tc + hw, tc + 6.0 * hw]:
        if k > knots[nKnots - 1] + 1e-6 and k < thetaLimRad - 1e-6:
          knots[nKnots] = k
          inc nKnots
  knots[nKnots] = thetaLimRad
  inc nKnots

  var num = 0.0
  var den = 0.0
  for seg in 0 ..< (nKnots - 1):
    let a = knots[seg]
    let b = knots[seg + 1]
    let span = b - a
    for i in 0 ..< MaxGlPts:
      let th = a + span * Gl16X[i]
      let w = span * Gl16W[i]
      let sTh = sin(th)
      let cTh = cos(th)
      let s4 = sTh * sTh * sTh * sTh
      let reZ = omega * ms * etaS * fRatio2 * s4
      let imZ = omega * ms * (1.0 - fRatio2 * s4)
      let reT = 1.0 + (reZ * cTh) / (2.0 * z0)
      let imT = (imZ * cTh) / (2.0 * z0)
      let tauTh = 1.0 / (reT * reT + imT * imT)
      let weight = sTh * cTh * w
      num += tauTh * weight
      den += weight
  let tauField = num / max(den, 1e-30)
  let tlField = -10.0 * log10(max(tauField, 1e-30))
  (tl0, tlField, tauField)


func projectUniformPressure*[T: SomeFloat](
  panel: ElasticWallPanel[T];
  pUniform: float64;
  fModal: var array[MaxWallModes, T];
) {.inline.} =
  ## Projects uniform cavity/blast pressure pUniform [Pa] onto SS modal coordinates.
  ## Only odd-odd modes (m, n odd) couple to spatially uniform pressure:
  ##   F_mn = p * (4 * a * b) / (pi^2 * m * n)
  let ab = float64(panel.spec.lx) * float64(panel.spec.ly)
  for idx in 0 ..< panel.nModes:
    let m = panel.modes[idx].m
    let n = panel.modes[idx].n
    if (m and 1) == 1 and (n and 1) == 1:
      fModal[idx] = T(pUniform * (4.0 * ab) / (PI * PI * float64(m * n)))
    else:
      fModal[idx] = T(0)

func evalPanelFarFieldAccel*[T: SomeFloat](
  panel: ElasticWallPanel[T];
  fModal: array[MaxWallModes, T];
): float64 {.inline.} =
  ## Computes volume-acceleration source term sum_{m,n odd} (4 a b / (pi^2 m n)) * qddot_mn [m^3/s^2]
  ## for far-field baffled radiation pressure p(r, t) = (rho_f / (2*pi*r)) * Qddot(t - r/c_f).
  let ab = float64(panel.spec.lx) * float64(panel.spec.ly)
  result = 0.0
  for idx in 0 ..< panel.nModes:
    let m = panel.modes[idx].m
    let n = panel.modes[idx].n
    if (m and 1) == 1 and (n and 1) == 1:
      let md = panel.modes[idx]
      let mEff = max(float64(md.mEff), 1e-30)
      let cTot = float64(md.cTot)
      let qdd = (float64(fModal[idx]) - cTot * float64(md.v) - float64(md.kStiff) * float64(md.q)) / mEff
      result += (4.0 * ab) / (PI * PI * float64(m * n)) * qdd

const
  VibroFnvOffsetBasis64 = 0xcbf29ce484222325'u64
  VibroFnvPrime64 = 0x100000001b3'u64

func vibroMixBytes(h: var uint64; bits: uint64; nBytes: static[int]) {.inline.} =
  var v = bits
  for _ in 0 ..< nBytes:
    h = h xor (v and 0xff'u64)
    h = h * VibroFnvPrime64
    v = v shr 8

func vibroHashFloat[T: SomeFloat](h: var uint64; v: T) {.inline.} =
  let clean = if v == T(0): T(0) else: v
  when sizeof(T) == 4:
    vibroMixBytes(h, uint64(cast[uint32](clean)), 4)
  else:
    vibroMixBytes(h, cast[uint64](clean), 8)

func vibroPanelStateHash*[T: SomeFloat](panel: ElasticWallPanel[T]): uint64 =
  ## Canonical 64-bit FNV-1a hash of modal state (q, v), wet frequencies, and energy ledger.
  var h = VibroFnvOffsetBasis64
  vibroMixBytes(h, uint64(panel.nModes), 8)
  for i in 0 ..< panel.nModes:
    vibroHashFloat(h, panel.modes[i].q)
    vibroHashFloat(h, panel.modes[i].v)
    vibroHashFloat(h, panel.modes[i].omegaWet)
  vibroHashFloat(h, panel.eWorkIn)
  vibroHashFloat(h, panel.eDissipStruct)
  vibroHashFloat(h, panel.eRadInt)
  vibroHashFloat(h, panel.eRadExt)
  h
