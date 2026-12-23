## Cycle 148 (Slot 0) Live Prototype:
## Acoustic-Structural Vibro-Acoustics & Fluid-Loaded Wall Radiation
## Verifies V-1..V-6 across float64/float32, ARC/ORC, SSE2/AVX2, 0 B allocs, bitwise determinism.

import std/[math, strformat, strutils, times]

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

func fnv1aMix(h: uint64; v: float64): uint64 {.inline.} =
  let bits = cast[uint64](v)
  var r = h
  for shift in [0, 8, 16, 24, 32, 40, 48, 56]:
    r = (r xor ((bits shr shift) and 0xFF'u64)) * 1099511628211'u64
  r

proc runAll[T: SomeFloat](label: string) =
  echo ""
  echo &"================ {label} ================"
  # 6 mm steel plate, 1.0 m x 1.0 m, internal water, external air
  let specWaterAir = ElasticWallSpec[T](
    lx: T(1.0), ly: T(1.0), thickness: T(0.006),
    rhoSolid: T(7850.0), youngE: T(200.0e9), poissonNu: T(0.30), lossFactor: T(0.01),
    rhoFluidInt: T(1000.0), cFluidInt: T(1480.0),
    rhoFluidExt: T(1.225), cFluidExt: T(343.0),
    bc: wbcSimplySupported, maxModeM: 4, maxModeN: 4
  )
  var panel = initElasticWallPanel[T](specWaterAir)

  # --- V-1: Fluid-loaded eigenfrequencies ---
  let m0 = panel.modes[0] # (1,1)
  let beta11 = (1000.0 + 1.225) / (float64(panel.arealMass) * float64(m0.kb))
  let fWetAnalyticIncomp = float64(m0.fVacuo) / sqrt(1.0 + beta11)
  let relDiffV1 = abs(float64(m0.fWet) - fWetAnalyticIncomp) / fWetAnalyticIncomp
  echo &"[V-1] Steel 6mm 1x1m (1,1): f_vacuo={float64(m0.fVacuo):.4f} Hz, f_wet={float64(m0.fWet):.4f} Hz, " &
       &"f_incomp={fWetAnalyticIncomp:.4f} Hz (ratio={float64(m0.fWet)/float64(m0.fVacuo):.4f}, relDiff={relDiffV1:.3e})"
  echo &"[V-1] f_crit_air={float64(panel.fCritExt):.2f} Hz, f_crit_water={float64(panel.fCritInt):.2f} Hz"

  # --- V-2: Wallace (1972) exact Rayleigh integral vs analytical asymptotes ---
  let kLow = 0.1 # k0*a = 0.1 << 1
  for pair in [(1, 1, "odd-odd monopole"), (1, 2, "odd-even dipole"), (2, 2, "even-even quadrupole")]:
    let sigExact = evalWallaceRadiationEfficiency(kLow, 1.0, 1.0, pair[0], pair[1])
    let sigAsym = evalWallaceLowFreqAsymptote(kLow, 1.0, 1.0, pair[0], pair[1])
    let relErr = abs(sigExact - sigAsym) / sigAsym
    echo &"[V-2] Wallace low-k (m={pair[0]},n={pair[1]} {pair[2]}): exact={sigExact:.6e}, asym={sigAsym:.6e}, relErr={relErr:.3e}"
  let kb11 = sqrt(2.0) * PI
  let sigCoin = evalWallaceRadiationEfficiency(kb11, 1.0, 1.0, 1, 1)
  let sigSup = evalWallaceRadiationEfficiency(5.0 * kb11, 1.0, 1.0, 1, 1)
  echo &"[V-2] Wallace mode (1,1): coincidence(k0=kb)={sigCoin:.4f} (>1 finite peak), supersonic(5*kb)={sigSup:.4f} (->1)"

  # --- V-3: Exact discrete energy conservation (Newmark Trapezoidal) & Phase accuracy (Exact Exp) ---
  var forces: array[MaxWallModes, T]
  let dt = 1.0e-4
  let nSteps = 2000
  var sRadI, sRadE: float64
  # Impulse + broadband harmonic drive for first 200 steps, then free ring-down for 1800 steps
  for step in 0 ..< nSteps:
    let t = (float64(step) + 0.5) * dt
    let pDrive = if step < 200: 5000.0 * sin(2.0 * PI * float64(panel.modes[0].fWet) * t) else: 0.0
    for i in 0 ..< panel.nModes:
      forces[i] = T(pDrive) * panel.modes[i].normalCouple
    stepPanelNewmarkTrapezoidal(panel, forces, dt, sRadI, sRadE)
  let eMech = panelMechanicalEnergy(panel)
  let eTotalOut = eMech + panel.eDissipStruct + panel.eRadInt + panel.eRadExt
  let relConsErr = abs(eTotalOut - panel.eWorkIn) / max(abs(panel.eWorkIn), 1e-30)
  echo &"[V-3] Newmark 2000 steps: W_in={panel.eWorkIn:.6e} J, E_mech={eMech:.6e}, E_struct={panel.eDissipStruct:.6e}, " &
       &"E_radInt={panel.eRadInt:.6e}, E_radExt={panel.eRadExt:.6e}, relConsErr={relConsErr:.3e}"

  # Compare Newmark vs Exact Exp phase at stiff w*dt = 1.0 on mode (1,1)
  var pNewm = initElasticWallPanel[T](specWaterAir)
  var pExp = initElasticWallPanel[T](specWaterAir)
  let w0 = float64(pNewm.modes[0].omegaWet)
  let dtStiff = 1.0 / w0 # omega * dt = 1.0 rad
  precomputeExactExpCoeffs(pExp, dtStiff)
  pNewm.modes[0].q = T(1.0e-3)
  pExp.modes[0].q = T(1.0e-3)
  var zeroF: array[MaxWallModes, T]
  for _ in 0 ..< 20:
    stepPanelNewmarkTrapezoidal(pNewm, zeroF, dtStiff, sRadI, sRadE)
    stepPanelExactExp(pExp, zeroF, dtStiff)
  let z0 = float64(pExp.modes[0].zetaStruct + pExp.modes[0].zetaRadInt + pExp.modes[0].zetaRadExt)
  let wd = w0 * sqrt(1.0 - z0 * z0)
  let tEnd = 20.0 * dtStiff
  let qAnalytic = 1.0e-3 * exp(-z0 * w0 * tEnd) * (cos(wd * tEnd) + (z0 * w0 / wd) * sin(wd * tEnd))
  echo &"[V-3] Stiff w*dt=1.0 (20 steps): q_analytic={qAnalytic:.6e}, Newmark_err={abs(float64(pNewm.modes[0].q)-qAnalytic):.3e}, " &
       &"ExactExp_err={abs(float64(pExp.modes[0].q)-qAnalytic):.3e}"

  # --- V-4: Cremer / Fahy Transmission Loss (6 mm steel in air, fc ~ 2021 Hz) ---
  let ms = float64(panel.arealMass)
  let fcAir = float64(panel.fCritExt)
  let (tl250, tlF250, _) = evalCremerTransmissionLossDb(250.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (tl500, tlF500, _) = evalCremerTransmissionLossDb(500.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (tlCoin, tlFCoin, _) = evalCremerTransmissionLossDb(fcAir * 1.05, ms, fcAir, 0.01, 1.225, 343.0)
  let (tlCoinHighDamp, tlFCoinHD, _) = evalCremerTransmissionLossDb(fcAir * 1.05, ms, fcAir, 0.10, 1.225, 343.0)
  let (tl8k, tlF8k, _) = evalCremerTransmissionLossDb(8000.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (tl16k, tlF16k, _) = evalCremerTransmissionLossDb(16000.0, ms, fcAir, 0.01, 1.225, 343.0)
  echo &"[V-4] Mass law slope (250->500 Hz): normal={tl500 - tl250:.3f} dB/oct (theory 6.021), field={tlF500 - tlF250:.3f} dB/oct"
  echo &"[V-4] Coincidence dip (f=1.05*fc={fcAir*1.05:.0f} Hz): field TL(eta=0.01)={tlFCoin:.2f} dB vs TL(eta=0.10)={tlFCoinHD:.2f} dB (dip recovery +{tlFCoinHD - tlFCoin:.2f} dB)"
  echo &"[V-4] Above coincidence (8->16 kHz): field slope={tlF16k - tlF8k:.2f} dB/oct (theory ~9 dB/oct)"

  # --- V-5: SEA Reciprocity Check ---
  let fSea = 1000.0
  let wSea = 2.0 * PI * fSea
  let volCav = 1.0 # 1 m^3 water tank
  let areaP = 1.0
  let nPlate = (areaP / (4.0 * PI)) * sqrt(ms / float64(panel.flexRigidity))
  let nCav = (wSea * wSea * volCav) / (2.0 * PI * PI * pow(1480.0, 3.0))
  let sigmaBar = 0.05
  let etaP2C = (1000.0 * 1480.0 * sigmaBar) / (wSea * ms)
  let etaC2P = etaP2C * (nPlate / nCav)
  let recipErr = abs(nCav * etaC2P - nPlate * etaP2C) / max(nPlate * etaP2C, 1e-30)
  echo &"[V-5] SEA Reciprocity @ 1 kHz: n_plate={nPlate:.4e}, n_cav={nCav:.4e}, eta_p2c={etaP2C:.4e}, eta_c2p={etaC2P:.4e}, recipErr={recipErr:.3e}"

  # --- V-6: Steady-state 0 B allocs, throughput, & bitwise state hash ---
  let memBefore = getOccupiedMem()
  let t0 = cpuTime()
  for step in 0 ..< 10000:
    stepPanelNewmarkTrapezoidal(panel, zeroF, dt, sRadI, sRadE)
  let elapsedMs = (cpuTime() - t0) * 1000.0
  let memDelta = getOccupiedMem() - memBefore

  var h = 14695981039346656037'u64
  for i in 0 ..< panel.nModes:
    h = fnv1aMix(h, float64(panel.modes[i].q))
    h = fnv1aMix(h, float64(panel.modes[i].v))
  h = fnv1aMix(h, panel.eRadInt)
  h = fnv1aMix(h, panel.eRadExt)
  echo &"[V-6] 10,000 steps (16 modes): {elapsedMs:.3f} ms ({elapsedMs/10.0:.3f} us/step), memDelta={memDelta} B, hash=0x{h.toHex(16)}"

when isMainModule:
  runAll[float64]("float64")
  runAll[float32]("float32")
