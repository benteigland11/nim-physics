## Cycle 150 (Slot 2) — Build Slice 38 Combined Live Pre-Flight Prototype
## Exercises BOTH Build Slice 38 subsystems against LIVE src/nim_physics modules:
##   Part A: Acoustic-Structural Vibro-Acoustics & Fluid-Loaded Elastic Wall Panels
##           coupled with live ShoeboxEnclosure, DiffuseReverbTank, AcousticProbe3D,
##           and MultiPhysicsCoupler.
##   Part B: Flake Population Balance (Smoluchowski + Kumar-Ramkrishna Fixed-Pivot
##           MPRK22) & Shields Bed-Load Resuspension coupled with live PbfFluidSystem,
##           FlakeTransportDef, partFvBins, sbFoulVol, and ForkJoinPool (S==T1==T4==T8).
## Verifies f64 & f32 invariants, backward-compatibility regression, steady-state
## (0, 0) allocations under ARC & ORC, and bitwise StateHasher determinism across
## ARC SSE2, ARC AVX2, and ORC SSE2.

import std/[math, strformat, monotimes, times, strutils]
import nim_physics/math/[vec3, quat, transform]
import nim_physics/determinism
import nim_physics/parallel/pool
import nim_physics/fluid/[kernels, rheology, acoustic_probes, reverb_enclosure, pbf_solver, multiphysics_world]

# =============================================================================
# PART A: Candidate universal-vibro-panel3d-nim (v1.0.0) Core
# =============================================================================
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

func depositPanelRadiationEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  panelCenter: Vec3[T];
  tEmit, dtStep, cSound, rhoExt, qDdotVol, stepRadExt: float64;
) {.inline.} =
  ## Candidate universal-acoustic-probe3d-nim v1.4.0 hook:
  ## Deposits baffled-wall far-field modal radiation pressure & energy onto AcousticProbe3D.
  ## Baffled half-space spreading: p(r) = (rhoExt / (2*pi*r)) * qDdotVol (2x free-space).
  let dx = float64(pr.pos.x) - float64(panelCenter.x)
  let dy = float64(pr.pos.y) - float64(panelCenter.y)
  let dz = float64(pr.pos.z) - float64(panelCenter.z)
  let r = max(sqrt(dx*dx + dy*dy + dz*dz), pr.rMin)
  let tau = r / max(cSound, 1.0)
  let tArr = tEmit + tau
  let bin = int64(floor(tArr / max(pr.dtBin, 1e-12)))
  let cap = pr.mask + 1
  if bin >= pr.baseBin and bin < pr.baseBin + int64(cap):
    let slot = int(bin and int64(pr.mask))
    let pRad = (rhoExt / (2.0 * PI * r)) * qDdotVol
    pr.pWave[slot] += pRad * (dtStep / max(pr.dtBin, 1e-12))
    if abs(pRad) > pr.pPeak[slot]: pr.pPeak[slot] = abs(pRad)
    let dSel = (rhoExt * cSound) * max(stepRadExt, 0.0) / (2.0 * PI * r * r)
    pr.eSel[slot] += dSel
    inc pr.totalDeposited
  elif bin >= pr.baseBin + int64(cap):
    inc pr.overflowCount

func vibroPanelStateHash*[T: SomeFloat](panel: ElasticWallPanel[T]): uint64 =
  var h = initStateHasher()
  h.updateUint64(uint64(panel.nModes))
  for i in 0 ..< panel.nModes:
    h.update(panel.modes[i].q)
    h.update(panel.modes[i].v)
    h.update(panel.modes[i].omegaWet)
  h.update(panel.eWorkIn)
  h.update(panel.eDissipStruct)
  h.update(panel.eRadInt)
  h.update(panel.eRadExt)
  h.finish()

# =============================================================================
# PART B: Candidate universal-rheology3d-nim (v1.19.0) PBE & Shields Core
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

# =============================================================================
# FNV-1a Determinism Hash Helper
# =============================================================================

# =============================================================================
# Live PbfFluidSystem[T] Coupled Substep Prototypes (Zero-Alloc, S==T1==T4==T8)
# =============================================================================
type
  Slice38PbfExt*[T: SomeFloat] = object
    pbeCfg*: FlakePbeDef[T]
    bedCfg*: BedResuspensionDef[T]
    sbBedVolBins*: seq[array[MaxFlakeSizeBins, T]]
    # Pre-allocated scratch buffers (zero steady-state allocs)
    pbeNewBins*: seq[array[MaxFlakeSizeBins, T]]
    bedReqBins*: seq[array[MaxFlakeSizeBins, float64]]
    bedFluidWsum*: seq[float64]
    fluidReqSum*: seq[float64]
    fluidScale*: seq[float64]

  PbeWorkerCtx[T: SomeFloat] = object
    nf: int
    nBins: int
    dt64: float64
    h2: T
    rhoRef: float64
    muRef: float64
    tempRef: float64
    gMag: float64
    mSingle: float64
    hasRheoGdot: bool
    hasTemp: bool
    useSlab: bool
    pbeCfg: FlakePbeDef[T]
    flCfg: FlakeTransportDef[T]
    kernel: FluidKernel[T]
    pos: ptr UncheckedArray[Vec3[T]]
    vel: ptr UncheckedArray[Vec3[T]]
    temp: ptr UncheckedArray[T]
    rheoGdot: ptr UncheckedArray[T]
    partFvBins: ptr UncheckedArray[array[MaxFlakeSizeBins, T]]
    pbeNewBins: ptr UncheckedArray[array[MaxFlakeSizeBins, T]]
    ffHasOv: bool
    ffMax: int
    ffCnt: ptr UncheckedArray[int32]
    ffSlab: ptr UncheckedArray[int32]
    ffOvOff: ptr UncheckedArray[int32]
    ffOvIdx: ptr UncheckedArray[int32]
    ffOff: ptr UncheckedArray[int32]
    ffIdx: ptr UncheckedArray[int32]

proc evalLocalSphStrainRate[T: SomeFloat](c: ptr PbeWorkerCtx[T]; i: int): float64 {.inline.} =
  ## Computes local SPH strain rate G = sqrt(2 D:D) when rheoGdot is not populated (Trap A).
  if c.hasRheoGdot:
    return max(float64(c.rheoGdot[i]), 0.0)
  let pi = c.pos[i]
  let vi = c.vel[i]
  let volJ = c.mSingle / max(c.rhoRef, 1e-9)
  var gxx, gxy, gxz, gyx, gyy, gyz, gzx, gzy, gzz = 0.0
  template accumJ(j: int) =
    if j != i:
      let rij = pi - c.pos[j]
      let r2 = lengthSq(rij)
      if r2 > T(1e-24) and r2 < c.h2:
        let r = sqrt(r2)
        let gw = evalGradW(c.kernel, rij, r)
        let dv = c.vel[j] - vi
        let wx = float64(gw.x) * volJ
        let wy = float64(gw.y) * volJ
        let wz = float64(gw.z) * volJ
        gxx += float64(dv.x) * wx; gxy += float64(dv.x) * wy; gxz += float64(dv.x) * wz
        gyx += float64(dv.y) * wx; gyy += float64(dv.y) * wy; gyz += float64(dv.y) * wz
        gzx += float64(dv.z) * wx; gzy += float64(dv.z) * wy; gzz += float64(dv.z) * wz
  if c.useSlab:
    let cnt = int(c.ffCnt[i])
    let base = i * c.ffMax
    for k in 0 ..< cnt:
      accumJ(int(c.ffSlab[base + k]))
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumJ(int(c.ffOvIdx[e]))
  else:
    for e in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      accumJ(int(c.ffIdx[e]))
  let dxx = gxx; let dyy = gyy; let dzz = gzz
  let dxy = 0.5 * (gxy + gyx)
  let dxz = 0.5 * (gxz + gzx)
  let dyz = 0.5 * (gyz + gzy)
  sqrt(max(2.0 * (dxx*dxx + dyy*dyy + dzz*dzz + 2.0*(dxy*dxy + dxz*dxz + dyz*dyz)), 0.0))

proc pbeWorkerRange[T: SomeFloat](lo, hi: int; raw: pointer) {.gcsafe.} =
  let c = cast[ptr PbeWorkerCtx[T]](raw)
  var dVol: array[MaxFlakeSizeBins, float64]
  var dEff: array[MaxFlakeSizeBins, float64]
  var vols: array[MaxFlakeSizeBins, float64]
  var vt: array[MaxFlakeSizeBins, float64]
  let d0 = max(float64(c.flCfg.bins[0].diameter), 1e-12)
  let df = float64(c.pbeCfg.fractalDim)
  for k in 0 ..< c.nBins:
    let dk = max(float64(c.flCfg.bins[k].diameter), 1e-12)
    dVol[k] = dk
    dEff[k] = evalEffectiveDiameter(dk, d0, df)
    vols[k] = (PI / 6.0) * dk * dk * dk
    let tr = evalFlakeTerminalSpeed(
      c.flCfg.dragModel, dk, float64(c.flCfg.bins[k].density),
      float64(c.flCfg.bins[k].sphericity), c.rhoRef, c.muRef, c.gMag
    )
    vt[k] = tr.vTerm

  for i in lo ..< hi:
    var aIn: array[MaxFlakeSizeBins, float64]
    var aTot = 0.0
    for k in 0 ..< c.nBins:
      aIn[k] = max(float64(c.partFvBins[i][k]), 0.0)
      aTot += aIn[k]
    if aTot <= 1e-30:
      for k in 0 ..< MaxFlakeSizeBins: c.pbeNewBins[i][k] = T(0)
      continue
    let gSph = evalLocalSphStrainRate(c, i)
    let gEff = sqrt(gSph * gSph + 25.0 * 25.0) # quadrature with sub-grid G_turb = 25 s^-1
    let tempI = if c.hasTemp: max(float64(c.temp[i]), 200.0) else: c.tempRef
    var beta: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
    var sRate: array[MaxFlakeSizeBins, float64]
    for a in 0 ..< c.nBins:
      sRate[a] = evalBreakupRate(c.pbeCfg, a, dEff[a], dEff[0], gEff)
      for b in a ..< c.nBins:
        let bij = evalCoagKernel(c.pbeCfg, dEff[a], dEff[b], vt[a], vt[b], c.muRef, tempI, gEff)
        beta[a][b] = bij
        beta[b][a] = bij
    let aOut = stepFlakePbe(c.pbeCfg, c.nBins, c.dt64, vols, beta, sRate, aIn)
    for k in 0 ..< MaxFlakeSizeBins:
      c.pbeNewBins[i][k] = if k < c.nBins: T(aOut[k]) else: T(0)

proc applyFlakePbeSubstepProto[T: SomeFloat](
  f: var PbfFluidSystem[T];
  ext: var Slice38PbfExt[T];
  dt: T;
  poolPtr: ptr ForkJoinPool;
) =
  let nf = f.pos.len
  let flCfg = f.cfg.flakeTransport
  let nBins = clamp(flCfg.nBins, 1, MaxFlakeSizeBins)
  if nf == 0 or not ext.pbeCfg.enabled or not flCfg.enabled or nBins < 2:
    return
  if f.partFvBins.len != nf:
    return
  if ext.pbeNewBins.len != nf:
    ext.pbeNewBins.setLen(nf)
  let useSlab = f.scratch.ffSlab.active and f.scratch.ffSlab.counts.len >= nf
  let gMag = float64(length(f.cfg.gravity))
  var ctx = PbeWorkerCtx[T](
    nf: nf, nBins: nBins, dt64: float64(dt), h2: f.kernel.h2,
    rhoRef: max(float64(f.cfg.restDensity), 1e-9),
    muRef: max(float64(f.cfg.rheology.viscosity), 1e-6),
    tempRef: 300.0, gMag: gMag,
    mSingle: float64(f.particleMass),
    hasRheoGdot: f.cfg.rheology.kind != rkNone and f.scratch.rheoGdot.len >= nf,
    hasTemp: f.temp.len == nf,
    useSlab: useSlab,
    pbeCfg: ext.pbeCfg, flCfg: flCfg, kernel: f.kernel,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    temp: if f.temp.len == nf: cast[ptr UncheckedArray[T]](addr f.temp[0]) else: nil,
    rheoGdot: if f.scratch.rheoGdot.len >= nf: cast[ptr UncheckedArray[T]](addr f.scratch.rheoGdot[0]) else: nil,
    partFvBins: cast[ptr UncheckedArray[array[MaxFlakeSizeBins, T]]](addr f.partFvBins[0]),
    pbeNewBins: cast[ptr UncheckedArray[array[MaxFlakeSizeBins, T]]](addr ext.pbeNewBins[0]),
  )
  if useSlab:
    ctx.ffHasOv = f.scratch.ffSlab.hasOverflow
    ctx.ffMax = f.scratch.ffSlab.maxSlab
    ctx.ffCnt = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0])
    ctx.ffSlab = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0])
    ctx.ffOvOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0])
    ctx.ffOvIdx = if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil
  else:
    ctx.ffOff = cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0])
    ctx.ffIdx = if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil

  if poolPtr != nil:
    parallelFor(poolPtr[], nf, 16, pbeWorkerRange[T], addr ctx)
  else:
    pbeWorkerRange[T](0, nf, addr ctx)

  for i in 0 ..< nf:
    var sumA = 0.0
    for k in 0 ..< nBins:
      f.partFvBins[i][k] = ext.pbeNewBins[i][k]
      sumA += float64(ext.pbeNewBins[i][k])
    f.partFv[i] = T(sumA)

proc applyShieldsBedResuspensionProto[T: SomeFloat](
  f: var PbfFluidSystem[T];
  ext: var Slice38PbfExt[T];
  dt: T;
  tauWallImposed: float64;
) =
  ## 2-pass packing-headroom-limited Shields bed-load resuspension with exact
  ## conservation between sbBedVolBins / sbFoulVol and fluid partFvBins / partFv.
  let nf = f.pos.len
  let ns = f.staticBoundaryPos.len
  let flCfg = f.cfg.flakeTransport
  let nBins = clamp(flCfg.nBins, 1, MaxFlakeSizeBins)
  if nf == 0 or ns == 0 or not ext.bedCfg.enabled or not flCfg.enabled:
    return
  if f.sbFoulVol.len != ns or f.partFvBins.len != nf:
    return
  # Trap B fix: lazily initialize sbBedVolBins from existing sbFoulVol if needed
  if ext.sbBedVolBins.len != ns:
    ext.sbBedVolBins.setLen(ns)
    var fracSum = 0.0
    for k in 0 ..< nBins: fracSum += max(float64(flCfg.bins[k].spallFrac), 0.0)
    for b in 0 ..< ns:
      let v0 = max(float64(f.sbFoulVol[b]), 0.0)
      for k in 0 ..< MaxFlakeSizeBins:
        let fk = if k < nBins: (if fracSum > 1e-30: max(float64(flCfg.bins[k].spallFrac), 0.0) / fracSum else: 1.0 / float64(nBins)) else: 0.0
        ext.sbBedVolBins[b][k] = T(v0 * fk)

  if ext.bedReqBins.len != ns: ext.bedReqBins.setLen(ns)
  if ext.bedFluidWsum.len != ns: ext.bedFluidWsum.setLen(ns)
  if ext.fluidReqSum.len != nf: ext.fluidReqSum.setLen(nf)
  if ext.fluidScale.len != nf: ext.fluidScale.setLen(nf)
  for b in 0 ..< ns:
    ext.bedFluidWsum[b] = 0.0
    for k in 0 ..< MaxFlakeSizeBins: ext.bedReqBins[b][k] = 0.0
  for i in 0 ..< nf:
    ext.fluidReqSum[i] = 0.0
    ext.fluidScale[i] = 1.0

  let rhoF = max(float64(f.cfg.restDensity), 1e-9)
  let muF = max(float64(f.cfg.rheology.viscosity), 1e-6)
  let gMag = float64(length(f.cfg.gravity))
  let gHat = if gMag > 1e-12: vec3(f.cfg.gravity.x / T(gMag), f.cfg.gravity.y / T(gMag), f.cfg.gravity.z / T(gMag)) else: vec3(T(0), T(-1), T(0))
  let volFluidI = float64(f.particleMass) / rhoF
  let alphaPack = float64(flCfg.alphaPack)
  let useSlab = f.scratch.sbSlab.active and f.scratch.sbSlab.counts.len >= nf
  let h2 = f.kernel.h2

  # Pass 1a: accumulate kernel weights per boundary particle in canonical fluid order
  for i in 0 ..< nf:
    let pi = f.pos[i]
    template visitB1(b: int) =
      let r2 = lengthSq(pi - f.staticBoundaryPos[b])
      if r2 < h2:
        let w = evalW(f.kernel, sqrt(r2))
        ext.bedFluidWsum[b] += float64(w)
    if useSlab:
      let cnt = int(f.scratch.sbSlab.counts[i])
      let base = i * f.scratch.sbSlab.maxSlab
      for k in 0 ..< cnt: visitB1(int(f.scratch.sbSlab.slab[base + k]))
      if f.scratch.sbSlab.hasOverflow:
        for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
          visitB1(int(f.scratch.sbSlab.ovIdx[e]))
    else:
      for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        visitB1(int(f.scratch.sbIdx[e]))

  # Pass 1b: compute per-boundary per-bin requested pickup volume
  for b in 0 ..< ns:
    if ext.bedFluidWsum[b] <= 1e-30: continue
    var bTot = 0.0
    for k in 0 ..< nBins: bTot += max(float64(ext.sbBedVolBins[b][k]), 0.0)
    if bTot <= 1e-30: continue
    let aPatch = pow(max(float64(f.staticBoundaryPsi[b]) / rhoF, 1e-18), 2.0 / 3.0)
    let cosBeta =
      if f.staticBoundaryNormal.len == ns:
        -float64(dot(f.staticBoundaryNormal[b], gHat))
      else: 1.0
    for k in 0 ..< nBins:
      let vb = max(float64(ext.sbBedVolBins[b][k]), 0.0)
      if vb <= 0.0: continue
      let eK = evalBedResuspensionFlux(
        ext.bedCfg, float64(flCfg.bins[k].diameter), float64(flCfg.bins[k].density),
        rhoF, muF, gMag, tauWallImposed, vb / bTot, cosBeta
      )
      ext.bedReqBins[b][k] = min(vb, eK * aPatch * float64(dt))

  # Pass 1c: accumulate fluid particle requested incoming solid volume
  for i in 0 ..< nf:
    let pi = f.pos[i]
    template visitB2(b: int) =
      let ws = ext.bedFluidWsum[b]
      if ws > 1e-30:
        let r2 = lengthSq(pi - f.staticBoundaryPos[b])
        if r2 < h2:
          let frac = float64(evalW(f.kernel, sqrt(r2))) / ws
          var reqB = 0.0
          for k in 0 ..< nBins: reqB += ext.bedReqBins[b][k]
          ext.fluidReqSum[i] += frac * reqB
    if useSlab:
      let cnt = int(f.scratch.sbSlab.counts[i])
      let base = i * f.scratch.sbSlab.maxSlab
      for k in 0 ..< cnt: visitB2(int(f.scratch.sbSlab.slab[base + k]))
      if f.scratch.sbSlab.hasOverflow:
        for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
          visitB2(int(f.scratch.sbSlab.ovIdx[e]))
    else:
      for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        visitB2(int(f.scratch.sbIdx[e]))

  for i in 0 ..< nf:
    let headroom = max(0.0, (alphaPack - max(float64(f.partFv[i]), 0.0)) * volFluidI)
    if ext.fluidReqSum[i] > headroom and ext.fluidReqSum[i] > 1e-30:
      ext.fluidScale[i] = headroom / ext.fluidReqSum[i]
    else:
      ext.fluidScale[i] = 1.0

  # Pass 2: apply exact conservative bed -> fluid transfer in canonical order
  for i in 0 ..< nf:
    let pi = f.pos[i]
    let scI = ext.fluidScale[i]
    template visitB3(b: int) =
      let ws = ext.bedFluidWsum[b]
      if ws > 1e-30:
        let r2 = lengthSq(pi - f.staticBoundaryPos[b])
        if r2 < h2:
          let frac = (float64(evalW(f.kernel, sqrt(r2))) / ws) * scI
          var dvTot = 0.0
          for k in 0 ..< nBins:
            let dv = min(ext.bedReqBins[b][k] * frac, max(float64(ext.sbBedVolBins[b][k]), 0.0))
            if dv > 0.0:
              ext.sbBedVolBins[b][k] = T(max(0.0, float64(ext.sbBedVolBins[b][k]) - dv))
              f.partFvBins[i][k] = T(float64(f.partFvBins[i][k]) + dv / volFluidI)
              dvTot += dv
          if dvTot > 0.0:
            f.sbFoulVol[b] = T(max(0.0, float64(f.sbFoulVol[b]) - dvTot))
            f.partFv[i] = T(float64(f.partFv[i]) + dvTot / volFluidI)
    if useSlab:
      let cnt = int(f.scratch.sbSlab.counts[i])
      let base = i * f.scratch.sbSlab.maxSlab
      for k in 0 ..< cnt: visitB3(int(f.scratch.sbSlab.slab[base + k]))
      if f.scratch.sbSlab.hasOverflow:
        for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
          visitB3(int(f.scratch.sbSlab.ovIdx[e]))
    else:
      for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        visitB3(int(f.scratch.sbIdx[e]))

# =============================================================================
# Helper: Build Live PbfFluidSystem[T] Column on a Horizontal Floor
# =============================================================================
proc buildLiveFlakeTank[T: SomeFloat](enableFlake: bool; nBins: int): PbfFluidSystem[T] =
  var cfg = defaultPbfConfig[T]()
  cfg.restDensity = T(998.0)
  cfg.particleSpacing = T(0.02)
  cfg.supportScale = T(2.1)
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.rheology = defaultRheology[T]()
  cfg.rheology.kind = rkNone
  cfg.rheology.viscosity = T(1.0e-3)

  var fl = defaultFlakeTransport[T](enabled = enableFlake)
  fl.dragModel = fdmHaiderLevenspiel
  fl.nBins = nBins
  fl.alphaPack = T(0.60)
  fl.enableRedeposition = true
  fl.tauStickCrit = T(10.0)
  fl.kTurbDep = T(1.0)
  fl.stickProbMax = T(1.0)
  fl.bins[0] = FlakeSizeBin[T](diameter: T(25e-6),  density: T(2650.0), sphericity: T(0.75), spallFrac: T(0.35))
  fl.bins[1] = FlakeSizeBin[T](diameter: T(80e-6),  density: T(2650.0), sphericity: T(0.70), spallFrac: T(0.35))
  fl.bins[2] = FlakeSizeBin[T](diameter: T(250e-6), density: T(2650.0), sphericity: T(0.65), spallFrac: T(0.30))
  cfg.flakeTransport = fl

  result = initPbfFluid[T](cfg)
  let dx = cfg.particleSpacing
  let psi = T(float64(cfg.restDensity) * pow(float64(dx), 3.0))
  # 3x3 horizontal floor with upward normal +Y
  for ix in 0 ..< 3:
    for iz in 0 ..< 3:
      result.staticBoundaryPos.add(vec3(T(ix) * dx, T(0), T(iz) * dx))
      result.staticBoundaryPsi.add(psi)
      result.staticBoundaryNormal.add(vec3(T(0), T(1), T(0)))
      result.sbFoulVol.add(T(3.0e-7)) # 0.3 cm^3 solid bed per boundary patch
  # 3x3x3 fluid column with shear velocity gradient above floor
  for ix in 0 ..< 3:
    for iy in 1 .. 3:
      for iz in 0 ..< 3:
        let p = vec3(T(ix) * dx, T(iy) * dx, T(iz) * dx)
        let v = vec3(T(0.25 * float64(iy)), T(0), T(0))
        result.addFluidParticle(p, v)
  result.partFv.setLen(result.pos.len)
  result.partFvBins.setLen(result.pos.len)
  for i in 0 ..< result.pos.len:
    result.partFv[i] = T(0.006)
    result.partFvBins[i][0] = T(0.002)
    result.partFvBins[i][1] = T(0.002)
    result.partFvBins[i][2] = T(0.002)
    result.partFvBins[i][3] = T(0.0)
  prepareFluidNeighbors(result)

# =============================================================================
# Full Combined Suite Runner (float64 & float32)
# =============================================================================
proc runCombinedSuite[T: SomeFloat](label: string): uint64 =
  var hSuite = initStateHasher()

  # ---------------------------------------------------------------------------
  # VIBRO-1: Fluid-Loaded Wet Natural Frequency & Coincidence Frequencies
  # ---------------------------------------------------------------------------
  var spec = ElasticWallSpec[T](
    lx: T(1.0), ly: T(1.0), thickness: T(0.006),
    rhoSolid: T(7850.0), youngE: T(200.0e9), poissonNu: T(0.30),
    lossFactor: T(0.01), bc: wbcSimplySupported,
    maxModeM: 4, maxModeN: 4,
    rhoFluidInt: T(1000.0), cFluidInt: T(1480.0),
    rhoFluidExt: T(1.225), cFluidExt: T(343.0),
  )
  var panel = initElasticWallPanel[T](spec)
  let m0 = panel.modes[0]
  let f0 = float64(m0.fVacuo)
  let fw = float64(m0.omegaWet) / (2.0 * PI)
  let wetRatio = fw / f0
  let beta11 = (1000.0 + 1.225) / (float64(panel.arealMass) * float64(m0.kb))
  let fwIncomp = f0 / sqrt(1.0 + beta11)
  let wetRelDiff = abs(fw - fwIncomp) / fwIncomp
  doAssert wetRatio > 0.40 and wetRatio < 0.43, fmt"VIBRO-1 wet ratio out of range: {wetRatio}"
  doAssert wetRelDiff < 1e-4, fmt"VIBRO-1 wetRelDiff too high: {wetRelDiff}"

  # ---------------------------------------------------------------------------
  # VIBRO-2: Wallace Radiation Efficiency, Cremer Coincidence TL, SEA Reciprocity
  # ---------------------------------------------------------------------------
  let k0Low = 0.1
  let s11 = evalWallaceRadiationEfficiency(k0Low, 1.0, 1.0, 1, 1)
  let a11 = evalWallaceLowFreqAsymptote(k0Low, 1.0, 1.0, 1, 1)
  let wallaceErr11 = abs(s11 - a11) / a11
  let kb11 = float64(m0.kb)
  let sPeak = evalWallaceRadiationEfficiency(kb11, 1.0, 1.0, 1, 1)
  let sSup = evalWallaceRadiationEfficiency(5.0 * kb11, 1.0, 1.0, 1, 1)
  doAssert wallaceErr11 < 1e-3, fmt"VIBRO-2 Wallace low-k err: {wallaceErr11}"
  doAssert sPeak > 1.05 and abs(sSup - 1.0) < 0.05

  let ms = float64(panel.arealMass)
  let fcAir = float64(panel.fCritExt)
  let (tl250, tlF250, _) = evalCremerTransmissionLossDb(250.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (tl500, tlF500, _) = evalCremerTransmissionLossDb(500.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (_, tlFCoin, _) = evalCremerTransmissionLossDb(fcAir * 1.05, ms, fcAir, 0.01, 1.225, 343.0)
  let (_, tlFCoinHD, _) = evalCremerTransmissionLossDb(fcAir * 1.05, ms, fcAir, 0.10, 1.225, 343.0)
  let (_, tlF8k, _) = evalCremerTransmissionLossDb(8000.0, ms, fcAir, 0.01, 1.225, 343.0)
  let (_, tlF16k, _) = evalCremerTransmissionLossDb(16000.0, ms, fcAir, 0.01, 1.225, 343.0)
  let massSlope = tl500 - tl250
  let dipRecov = tlFCoinHD - tlFCoin
  let stiffSlope = tlF16k - tlF8k
  doAssert abs(massSlope - 6.021) < 0.05
  doAssert dipRecov > 9.0 and dipRecov < 13.0
  doAssert stiffSlope > 8.5 and stiffSlope < 11.0

  let wSea = 2.0 * PI * 1000.0
  let nPlate = (1.0 / (4.0 * PI)) * sqrt(ms / float64(panel.flexRigidity))
  let nCav = (wSea * wSea * 1.0) / (2.0 * PI * PI * pow(1480.0, 3.0))
  let etaP2C = (1000.0 * 1480.0 * 0.05) / (wSea * ms)
  let etaC2P = etaP2C * (nPlate / nCav)
  let seaRecipErr = abs(nCav * etaC2P - nPlate * etaP2C) / max(nPlate * etaP2C, 1e-30)
  doAssert seaRecipErr < 1e-14

  # ---------------------------------------------------------------------------
  # VIBRO-3: Live Coupled ElasticWallPanel + MultiPhysicsCoupler + Shoebox + DiffuseReverbTank + Probes
  # ---------------------------------------------------------------------------
  let matWall = makeUniformWallMat[T](T(0.15), T(0.10))
  let shoebox = makeUniformShoebox[T](vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)), matWall)
  let cArr = [1480.0]
  let zArr = [1000.0 * 1480.0]
  let mAtt = [0.0]
  let revMet = computeShoeboxReverbMetrics(shoebox, 1, cArr, zArr, mAtt)
  let dtVib = 1.0e-4
  var coupler: MultiPhysicsCoupler[T]
  var enc = defaultAcousticEnclosure[T](enabled = true)
  enc.shoebox = shoebox
  enc.enableDiffuseTail = true
  configureAcousticEnclosure(coupler, enc)
  discard coupler.addAcousticProbe(initAcousticProbe3D[T](vec3(T(0.5), T(0.5), T(0.5)), dtVib, 2048))
  discard coupler.addAcousticProbe(initAcousticProbe3D[T](vec3(T(2.5), T(0.5), T(0.5)), dtVib, 2048))
  coupler.probeReverbTanks.add(initDiffuseReverbTank(1, revMet.gammaDecay, dtVib))
  let wallCenter = vec3(T(1.0), T(0.5), T(0.5))

  var fModal, zeroF: array[MaxWallModes, T]
  var sRadI, sRadE = 0.0
  let vCav = 1.0 # 1 m^3 enclosure
  for step in 0 ..< 1000:
    let tNow = float64(step) * dtVib
    let pPulse = if step < 10: 5.0e4 * sin(PI * float64(step + 1) / 10.0) else: 0.0
    projectUniformPressure(panel, pPulse, fModal)
    stepPanelNewmarkTrapezoidal(panel, fModal, dtVib, sRadI, sRadE)
    # Internal structure-borne radiation -> live DiffuseReverbTank -> internal AcousticProbe3D
    let dSelInt = (1000.0 * 1480.0 * 1480.0) * max(sRadI, 0.0) / vCav
    injectDiffuseEnergy(coupler.probeReverbTanks[0], 0, dSelInt)
    let binE = stepDiffuseTankBin(coupler.probeReverbTanks[0], 0)
    depositDiffuseEnergyBin(coupler.acousticProbes[0], int64(step), 0, binE)
    # External baffled far-field radiation -> external AcousticProbe3D
    let qDdot = evalPanelFarFieldAccel(panel, fModal)
    depositPanelRadiationEvent(coupler.acousticProbes[1], wallCenter, tNow, dtVib, 343.0, 1.225, qDdot, sRadE)

  let eMech = panelMechanicalEnergy(panel)
  let eOut = eMech + panel.eDissipStruct + panel.eRadInt + panel.eRadExt
  let vibConsErr = abs(eOut - panel.eWorkIn) / max(abs(panel.eWorkIn), 1e-30)
  let tolVibCons = when T is float32: 1e-5 else: 1e-11
  doAssert vibConsErr < tolVibCons, fmt"VIBRO-3 energy conservation err={vibConsErr}"
  let metInt = computeProbeMetrics(coupler.acousticProbes[0], 1000)
  let metExt = computeProbeMetrics(coupler.acousticProbes[1], 1000)
  doAssert metInt.selTotal > 0.0 and metExt.selTotal > 0.0

  # Stiff mode Newmark vs ExactExp
  var pNewm = initElasticWallPanel[T](spec)
  var pExp = initElasticWallPanel[T](spec)
  let w0 = float64(pNewm.modes[0].omegaWet)
  let dtStiff = 1.0 / w0
  precomputeExactExpCoeffs(pExp, dtStiff)
  pNewm.modes[0].q = T(1.0e-3)
  pExp.modes[0].q = T(1.0e-3)
  for _ in 0 ..< 20:
    stepPanelNewmarkTrapezoidal(pNewm, zeroF, dtStiff, sRadI, sRadE)
    stepPanelExactExp(pExp, zeroF, dtStiff)
  let z0 = float64(pExp.modes[0].zetaStruct + pExp.modes[0].zetaRadInt + pExp.modes[0].zetaRadExt)
  let wd = w0 * sqrt(1.0 - z0 * z0)
  let tEnd = 20.0 * dtStiff
  let qExact = 1.0e-3 * exp(-z0 * w0 * tEnd) * (cos(wd * tEnd) + (z0 * w0 / wd) * sin(wd * tEnd))
  let expPhaseErr = abs(float64(pExp.modes[0].q) - qExact)
  doAssert expPhaseErr < 1e-9

  # Steady-state 0 B allocation check for Vibro + Tank + Probes
  let memVib0 = getOccupiedMem()
  for step in 1000 ..< 1500:
    stepPanelNewmarkTrapezoidal(panel, zeroF, dtVib, sRadI, sRadE)
    let dSelInt = (1000.0 * 1480.0 * 1480.0) * max(sRadI, 0.0) / vCav
    injectDiffuseEnergy(coupler.probeReverbTanks[0], 0, dSelInt)
    let binE = stepDiffuseTankBin(coupler.probeReverbTanks[0], 0)
    depositDiffuseEnergyBin(coupler.acousticProbes[0], int64(step), 0, binE)
    let qDdot = evalPanelFarFieldAccel(panel, zeroF)
    depositPanelRadiationEvent(coupler.acousticProbes[1], wallCenter, float64(step) * dtVib, dtVib, 343.0, 1.225, qDdot, sRadE)
  let memVibDelta = getOccupiedMem() - memVib0
  doAssert memVibDelta == 0, fmt"ALLOC-1 Vibro steady-state allocs != 0: {memVibDelta} B"

  hSuite.updateUint64(vibroPanelStateHash(panel))
  hSuite.update(metInt.selTotal)
  hSuite.update(metExt.selTotal)
  hSuite.update(expPhaseErr)

  # ---------------------------------------------------------------------------
  # PBE-1: Constant-Kernel Smoluchowski Order & Stiff Positivity/Conservation
  # ---------------------------------------------------------------------------
  let v0C = 1.0e-15
  let volsC = [v0C, 2.0 * v0C, 4.0 * v0C, 8.0 * v0C]
  let beta0C = 1.0e-12
  var betaC: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  var sZero: array[MaxFlakeSizeBins, float64]
  for i in 0 ..< 4:
    for j in 0 ..< 4: betaC[i][j] = beta0C
  var cfgMpe = defaultFlakePbe[T](enabled = true)
  cfgMpe.enableBreakup = false; cfgMpe.useMprk2 = false
  var cfgMprk = defaultFlakePbe[T](enabled = true)
  cfgMprk.enableBreakup = false; cfgMprk.useMprk2 = true
  let nInitC = 1.0e12
  let aInitC = [nInitC * v0C, 0.0, 0.0, 0.0]
  let tTotC = 0.25
  let nExactC = nInitC / (1.0 + 0.5 * beta0C * nInitC * tTotC)
  proc evalNtotErr(cfg: FlakePbeDef[T]; nSteps: int): float64 =
    var a = aInitC
    let dt = tTotC / float64(nSteps)
    for _ in 0 ..< nSteps: a = stepFlakePbe(cfg, 4, dt, volsC, betaC, sZero, a)
    var nT = 0.0
    for k in 0 ..< 4: nT += a[k] / volsC[k]
    abs(nT - nExactC) / nExactC
  let eMpe1 = evalNtotErr(cfgMpe, 10); let eMpe2 = evalNtotErr(cfgMpe, 20)
  let eMprkNtot = evalNtotErr(cfgMprk, 20)
  var aRef = aInitC
  for _ in 0 ..< 4000: aRef = stepFlakePbe(cfgMprk, 4, tTotC / 4000.0, volsC, betaC, sZero, aRef)
  proc evalRefErr(nSteps: int): float64 =
    var a = aInitC
    for _ in 0 ..< nSteps: a = stepFlakePbe(cfgMprk, 4, tTotC / float64(nSteps), volsC, betaC, sZero, a)
    result = 0.0
    for k in 0 ..< 4: result = max(result, abs(a[k] - aRef[k]))
  let ordMpe = log2(eMpe1 / max(eMpe2, 1e-30))
  let ordMprk = log2(evalRefErr(10) / max(evalRefErr(20), 1e-30))
  doAssert eMprkNtot < 1e-6
  doAssert ordMpe > 0.90 and ordMpe < 1.15
  doAssert ordMprk > 1.90 and ordMprk < 2.20

  # Stiff test: G=5000 s^-1, dt=1 s, 200 steps
  var pbeStiff = defaultFlakePbe[T](enabled = true)
  pbeStiff.useMprk2 = true; pbeStiff.collisionEff = T(0.5); pbeStiff.kBreakup = T(0.05)
  pbeStiff.gBreakupCrit = T(50.0); pbeStiff.breakupShearExp = T(1.0); pbeStiff.breakupSizeExp = T(1.0)
  let d4 = [10e-6, 25e-6, 63e-6, 160e-6]
  var v4, s4: array[MaxFlakeSizeBins, float64]
  var b4: array[MaxFlakeSizeBins, array[MaxFlakeSizeBins, float64]]
  for k in 0 ..< 4:
    v4[k] = (PI / 6.0) * d4[k] * d4[k] * d4[k]
    s4[k] = evalBreakupRate(pbeStiff, k, d4[k], d4[0], 5000.0)
    for j in 0 ..< 4: b4[k][j] = evalCoagKernel(pbeStiff, d4[k], d4[j], 0.0, 0.0, 1e-3, 300.0, 5000.0)
  var aStiff = [0.005, 0.003, 0.001, 0.001]
  let aStiff0 = 0.010
  var minAlpha = 1e9
  var maxVolErr = 0.0
  for _ in 0 ..< 200:
    aStiff = stepFlakePbe(pbeStiff, 4, 1.0, v4, b4, s4, aStiff)
    var sm = 0.0
    for k in 0 ..< 4:
      minAlpha = min(minAlpha, aStiff[k])
      sm += aStiff[k]
    maxVolErr = max(maxVolErr, abs(sm - aStiff0) / aStiff0)
  doAssert minAlpha > 0.0 and maxVolErr < 1e-11

  # ---------------------------------------------------------------------------
  # SHIELDS-1: Soulsby-Whitehouse Critical Shear & van Rijn Pickup
  # ---------------------------------------------------------------------------
  let bedCfg = defaultBedResuspension[T](enabled = true)
  let tauC0 = evalCriticalBedShear(bedCfg, 25e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
  let tauC1 = evalCriticalBedShear(bedCfg, 80e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
  let tauC2 = evalCriticalBedShear(bedCfg, 250e-6, 2650.0, 998.0, 1e-3, 9.81).tauCrit
  doAssert tauC0 < tauC1 and tauC1 < tauC2
  let phiMpm = evalMeyerPeterMullerPhi(0.15, 0.05)
  doAssert abs(phiMpm - 8.0 * pow(0.10, 1.5)) < 1e-14

  # ---------------------------------------------------------------------------
  # PBE-2 + SHIELDS-2 + DET-1: Coupled Live PbfFluidSystem[T] + ForkJoinPool (S==T1==T4==T8)
  # ---------------------------------------------------------------------------
  proc runLiveCoupledFlake(nThreads: int): tuple[
    hash: uint64, consErr: float64, bedFineRem: float64, bedCoarseRem: float64, allocDelta: int
  ] =
    var f = buildLiveFlakeTank[T](enableFlake = true, nBins = 3)
    var ext: Slice38PbfExt[T]
    ext.pbeCfg = defaultFlakePbe[T](enabled = true)
    ext.pbeCfg.collisionEff = T(0.8)
    ext.pbeCfg.kBreakup = T(0.02)
    ext.pbeCfg.gBreakupCrit = T(10.0)
    ext.bedCfg = defaultBedResuspension[T](enabled = true)
    ext.bedCfg.model = rmVanRijn

    let volFluidI = float64(f.particleMass) / float64(f.cfg.restDensity)
    # Seed initial bed bins = 1.0e-7 m^3 each (total 3.0e-7 m^3 per patch)
    ext.sbBedVolBins.setLen(f.staticBoundaryPos.len)
    for b in 0 ..< f.staticBoundaryPos.len:
      ext.sbBedVolBins[b] = [T(1.0e-7), T(1.0e-7), T(1.0e-7), T(0.0)]
      f.sbFoulVol[b] = T(3.0e-7)

    proc totalSolidVol(): float64 =
      result = 0.0
      for i in 0 ..< f.pos.len:
        for k in 0 ..< 3: result += float64(f.partFvBins[i][k]) * volFluidI
      for b in 0 ..< f.staticBoundaryPos.len:
        for k in 0 ..< 3: result += float64(ext.sbBedVolBins[b][k])

    let vSolid0 = totalSolidVol()
    let tauMid = 0.5 * (tauC1 + tauC2) # winnows bins 0 & 1, armors coarse bin 2!
    let dt = T(0.002)

    var pool: ForkJoinPool
    if nThreads > 0:
      pool = initForkJoinPool(nThreads)
    defer:
      if nThreads > 0:
        pool.shutdown()

    let pPtr = if nThreads > 0: addr pool else: nil
    # Warm-up 2 steps to lazily allocate scratch buffers
    for _ in 0 ..< 2:
      applyFlakePbeSubstepProto(f, ext, dt, pPtr)
      applyShieldsBedResuspensionProto(f, ext, dt, tauMid)

    # Steady-state 10 steps (measure allocations here!)
    let mem0 = getOccupiedMem()
    for _ in 0 ..< 10:
      applyFlakePbeSubstepProto(f, ext, dt, pPtr)
      applyShieldsBedResuspensionProto(f, ext, dt, tauMid)
    let memDelta = getOccupiedMem() - mem0

    let vSolid1 = totalSolidVol()
    var bFine, bCoarse = 0.0
    for b in 0 ..< f.staticBoundaryPos.len:
      bFine += float64(ext.sbBedVolBins[b][0])
      bCoarse += float64(ext.sbBedVolBins[b][2])

    var h = initStateHasher()
    h.updateUint64(fluidStateHash(f))
    for b in 0 ..< ext.sbBedVolBins.len:
      for k in 0 ..< 3:
        h.update(ext.sbBedVolBins[b][k])
    result = (h.finish(), abs(vSolid1 - vSolid0) / vSolid0, bFine, bCoarse, memDelta)

  let rS = runLiveCoupledFlake(0)
  let rT1 = runLiveCoupledFlake(1)
  let rT4 = runLiveCoupledFlake(4)
  let rT8 = runLiveCoupledFlake(8)
  doAssert rS.hash == rT1.hash and rS.hash == rT4.hash and rS.hash == rT8.hash, "DET-1 S==T1==T4==T8 failed!"
  doAssert rS.allocDelta == 0 and rT4.allocDelta == 0, fmt"ALLOC-1 PBE+Shields allocDelta != 0: S={rS.allocDelta} T4={rT4.allocDelta}"
  let tolSolid = when T is float32: 1e-5 else: 1e-13
  doAssert rS.consErr < tolSolid, fmt"SHIELDS-2 conservation err={rS.consErr}"
  # Verify size-selective winnowing: fine bin eroded (< 9.0e-7), coarse bin armored (== 9.0e-7)
  doAssert rS.bedFineRem < 9.0e-7 and abs(rS.bedCoarseRem - 9.0e-7) < 1e-12

  # ---------------------------------------------------------------------------
  # REG-1: Backward-Compatibility Regression (Disabled Slice 38 == Baseline Slice 37)
  # ---------------------------------------------------------------------------
  var fBase = buildLiveFlakeTank[T](enableFlake = true, nBins = 3)
  var fDis = buildLiveFlakeTank[T](enableFlake = true, nBins = 3)
  var extDis: Slice38PbfExt[T]
  extDis.pbeCfg = defaultFlakePbe[T](enabled = false)
  extDis.bedCfg = defaultBedResuspension[T](enabled = false)
  for _ in 0 ..< 3:
    step(fBase, T(0.001))
    step(fDis, T(0.001))
    applyFlakePbeSubstepProto(fDis, extDis, T(0.001), nil)
    applyShieldsBedResuspensionProto(fDis, extDis, T(0.001), 1.0)
  let hBase = fluidStateHash(fBase)
  let hDis = fluidStateHash(fDis)
  doAssert hBase == hDis, "REG-1 disabled Slice 38 diverged from baseline Slice 37!"

  hSuite.update(ordMprk)
  hSuite.update(maxVolErr)
  hSuite.update(tauC0)
  hSuite.updateUint64(rS.hash)
  hSuite.updateUint64(hBase)
  let suiteHash = hSuite.finish()

  echo fmt"[{label}] PASS | VIBRO: f0={f0:.2f}Hz->fw={fw:.2f}Hz (ratio={wetRatio:.4f}, relDiff={wetRelDiff:.2e}) | WallaceErr={wallaceErr11:.2e} peak={sPeak:.3f} | TL slope={massSlope:.3f}dB/oct dipRecov=+{dipRecov:.2f}dB stiff={stiffSlope:.2f}dB/oct | SEA={seaRecipErr:.1e} | vibCons={vibConsErr:.2e} expErr={expPhaseErr:.2e} | probeInt={metInt.selTotal:.3e} probeExt={metExt.selTotal:.3e}"
  echo fmt"[{label}] PASS | PBE/SHIELDS: ordMPE={ordMpe:.2f} ordMPRK22={ordMprk:.2f} | stiffMin={minAlpha:.2e} stiffVolErr={maxVolErr:.2e} | tauC=[{tauC0:.4f},{tauC1:.4f},{tauC2:.4f}]Pa | bedFine={rS.bedFineRem*1e6:.4f}cm3 bedCoarse={rS.bedCoarseRem*1e6:.4f}cm3 | consErr={rS.consErr:.2e} | allocs=(vib:{memVibDelta}B,pbeS:{rS.allocDelta}B,pbeT4:{rT4.allocDelta}B)"
  echo fmt"[{label}] PASS | DET/REG: S==T1==T4==T8=0x{rS.hash:016x} | REG-1=0x{hBase:016x} | suiteHash=0x{suiteHash:016x}"
  suiteHash

when isMainModule:
  discard runCombinedSuite[float64]("f64")
  discard runCombinedSuite[float32]("f32")
