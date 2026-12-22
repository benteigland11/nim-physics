import std/[math, strformat]
import nim_physics/math/[vec3]
import nim_physics/determinism
import nim_physics/fluid/rheology

# =============================================================================
# Cycle 128 Research Prototype:
#   1. Substep-resolved monopole acoustic source (I_signed, E_ac, S_peak, tPeakRel)
#   2. Retarded-time far-field acoustic probes (linear hat ring buffer + ISO 18405 SPL/SEL)
#   3. Schenke-conservative solid-angle cavitation erosion + Franc 2-stage incubation
# =============================================================================

type
  BubbleAcousticResult*[T: SomeFloat] = object
    state*: BubbleState[T]
    rMin*: T
    rMax*: T
    pMax*: T
    acImpulsePos*: T     ## Slice 31 positive-only collapse impulse [Pa*m*s]
    acImpulseSigned*: T  ## Exact telescoping signed impulse rho_l * Delta(R^2 * Rdot) [Pa*m*s]
    eAvail*: T           ## Available collapse potential energy [J]
    eAcousticRaw*: T     ## Exact RK4-substep radiated monopole energy (4*pi/(rho*c)) * int s^2 dt [J]
    eAcousticCapped*: T  ## Energy-bounded radiated acoustic energy min(eAcousticRaw, eAvail) [J]
    sPeakPos*: T         ## Peak positive acoustic source strength max(0, rho_l * d(R^2 Rdot)/dt) [Pa*m]
    tPeakRel*: T         ## Time offset within [0, dt] where s(t) peaked [s]
    hitFloor*: bool
    substeps*: int

func bubbleAccelF64Local(
  model: BubbleModelKind;
  r, rDot, r0, pGas0, pInf, pV, rhoL, muL, sigma, cL, gamma: float64;
): tuple[rDDot, pInterior: float64] {.inline.} =
  let rSafe = max(r, 1e-9)
  let pGas = pGas0 * pow(r0 / rSafe, 3.0 * gamma)
  let pB = pV + pGas - 2.0 * sigma / rSafe - 4.0 * muL * rDot / rSafe
  if model == bmkRayleighPlesset:
    let rDDot = ((pB - pInf) / rhoL - 1.5 * rDot * rDot) / rSafe
    return (rDDot, pV + pGas)
  let ma = clamp(rDot / max(cL, 1.0), -0.85, 0.85)
  let dPbNoAcc = (-3.0 * gamma * pGas + 2.0 * sigma / rSafe + 4.0 * muL * rDot / rSafe) * (rDot / rSafe)
  let rhs = ((1.0 + ma) * (pB - pInf) + (rSafe / cL) * dPbNoAcc) / rhoL - 1.5 * (1.0 - ma / 3.0) * rDot * rDot
  let denom = max((1.0 - ma) * rSafe + 4.0 * muL / (rhoL * cL), 1e-12)
  (rhs / denom, pV + pGas)

func stepBubbleAcousticRk4*[T: SomeFloat](
  cav: CavitationDef[T];
  st: BubbleState[T];
  pInf, pV, dt: T;
): BubbleAcousticResult[T] =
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
  var acImpPos = 0.0
  let qStart = r * r * rd
  var eAcInt = 0.0
  var sPeak = 0.0
  var tPeak = 0.0
  var tElapsed = 0.0
  var tRem = max(float64(dt), 0.0)
  var sub = 0
  var hitFloor = false

  while tRem > 1e-15 and sub < cav.maxSubsteps:
    inc sub
    let (a1, pInt1) = bubbleAccelF64Local(cav.bubbleModel, r, rd, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)
    if pInt1 > pMax: pMax = pInt1
    let pGasCur = pGas0 * pow(r0 / r, 3.0 * gamma)
    let pDiff = abs(pV64 + pGasCur - 2.0 * sigma / r - pInf64)
    let vScale = max(abs(rd), sqrt(pDiff / rhoL) + 1e-6)
    var h = min(tRem, cfl * r / vScale)
    if abs(a1) > 1e-9:
      h = min(h, cfl * sqrt(r / abs(a1)))
    h = max(h, min(tRem, 1e-11))

    let r2 = max(rFloor, r + 0.5 * h * rd)
    let rd2 = rd + 0.5 * h * a1
    let (a2, _) = bubbleAccelF64Local(cav.bubbleModel, r2, rd2, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let r3 = max(rFloor, r + 0.5 * h * rd2)
    let rd3 = rd + 0.5 * h * a2
    let (a3, _) = bubbleAccelF64Local(cav.bubbleModel, r3, rd3, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    let r4 = max(rFloor, r + h * rd3)
    let rd4 = rd + h * a3
    let (a4, _) = bubbleAccelF64Local(cav.bubbleModel, r4, rd4, r0, pGas0, pInf64, pV64, rhoL, muL, sigma, cL, gamma)

    # Monopole source strength s = rho_l * d(R^2 * Rdot)/dt = rho_l * (2*R*Rdot^2 + R^2*Rddot) [Pa*m]
    let s1 = rhoL * (2.0 * r * rd * rd + r * r * a1)
    let s2 = rhoL * (2.0 * r2 * rd2 * rd2 + r2 * r2 * a2)
    let s3 = rhoL * (2.0 * r3 * rd3 * rd3 + r3 * r3 * a3)
    let s4 = rhoL * (2.0 * r4 * rd4 * rd4 + r4 * r4 * a4)

    # Simpson/RK4 quadrature for int s(t)^2 dt
    eAcInt += (h / 6.0) * (s1 * s1 + 2.0 * s2 * s2 + 2.0 * s3 * s3 + s4 * s4)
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
      hitFloor = true
    let qNext = rNext * rNext * rdNext
    let dq = rhoL * (qNext - qPrev)
    if dq > 0.0: acImpPos += dq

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
  let eAvail = (4.0 * PI / 3.0) * max(0.0, pInf64 - pV64) * max(0.0, rMax*rMax*rMax - rMin*rMin*rMin)
  let eAcRaw = (4.0 * PI / (rhoL * cL)) * eAcInt
  let eAcCapped = if eAvail > 0.0: min(eAcRaw, eAvail) else: eAcRaw

  BubbleAcousticResult[T](
    state: BubbleState[T](r: T(r), rDot: T(rd), r0: T(r0), pGas0: T(pGas0)),
    rMin: T(rMin),
    rMax: T(rMax),
    pMax: T(pMax),
    acImpulsePos: T(acImpPos),
    acImpulseSigned: T(acImpSigned),
    eAvail: T(eAvail),
    eAcousticRaw: T(eAcRaw),
    eAcousticCapped: T(eAcCapped),
    sPeakPos: T(sPeak),
    tPeakRel: T(tPeak),
    hitFloor: hitFloor,
    substeps: sub,
  )

# =============================================================================
# Retarded-Time Far-Field Monopole Acoustic Probe (zero steady-state allocs)
# =============================================================================
type
  AcousticProbe*[T: SomeFloat] = object
    pos*: Vec3[T]
    rMin*: T
    soundSpeed*: T       ## c_l [m/s]; <= 0 => instantaneous (tau = 0)
    pRef*: T             ## Reference pressure [Pa] (ISO 18405 underwater = 1e-6 Pa)
    ringDt*: T           ## Bin duration [s]
    ringMask*: int       ## ringLen - 1 (power of 2)
    curBin*: int64
    pWaveRing*: seq[float64]  ## Retarded pressure bins [Pa]
    selRing*: seq[float64]    ## Retarded broadband SEL bins [Pa^2 * s]
    peakRing*: seq[float64]   ## Retarded peak overpressure bins [Pa]
    # Readout accumulators (updated as curBin advances)
    lastPressurePa*: T
    sumWaveP2Dt*: float64
    sumSelBroadband*: float64
    cumTimeS*: float64
    peakOverpressurePa*: T
    droppedHorizon*: int64

proc initAcousticProbe*[T: SomeFloat](
  pos: Vec3[T]; ringDt: T; ringLenPow2 = 256; soundSpeed = T(1482.0); rMin = T(0.05); pRef = T(1e-6)
): AcousticProbe[T] =
  var n = 16
  while n < ringLenPow2: n = n shl 1
  AcousticProbe[T](
    pos: pos, rMin: rMin, soundSpeed: soundSpeed, pRef: pRef,
    ringDt: ringDt, ringMask: n - 1, curBin: 0,
    pWaveRing: newSeq[float64](n),
    selRing: newSeq[float64](n),
    peakRing: newSeq[float64](n),
  )

proc depositMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe[T];
  srcPos: Vec3[T];
  tEmit: float64;
  iSigned, eAc, sPeak, rhoL, cL: float64;
) {.inline.} =
  let d = pr.pos - srcPos
  let r = max(float64(length(d)), max(float64(pr.rMin), 1e-6))
  let tau = if float64(pr.soundSpeed) > 0.0: r / float64(pr.soundSpeed) else: 0.0
  let tArr = tEmit + tau
  let dtBin = float64(pr.ringDt)
  let fBin = tArr / dtBin
  let k0 = int64(floor(fBin))
  let frac = fBin - float64(k0)
  let ringLen = int64(pr.ringMask + 1)

  # Signed waveform pressure impulse I_signed / (r * dtBin) [Pa]
  let dpWave = iSigned / (r * dtBin)
  # Broadband sound exposure (rho_l * c_l / (4*pi*r^2)) * E_ac [Pa^2 * s]
  let dSel = (rhoL * cL / (4.0 * PI * r * r)) * eAc
  let pPk = sPeak / r

  for side in 0 .. 1:
    let k = k0 + int64(side)
    let w = if side == 0: 1.0 - frac else: frac
    if w <= 0.0: continue
    let off = k - pr.curBin
    if off < 0 or off >= ringLen:
      inc pr.droppedHorizon
      continue
    let slot = int(k and int64(pr.ringMask))
    pr.pWaveRing[slot] += w * dpWave
    pr.selRing[slot] += w * dSel
    if pPk > pr.peakRing[slot]:
      pr.peakRing[slot] = pPk

proc advanceProbeTo*[T: SomeFloat](pr: var AcousticProbe[T]; targetBin: int64) {.inline.} =
  let dtBin = float64(pr.ringDt)
  while pr.curBin < targetBin:
    let slot = int(pr.curBin and int64(pr.ringMask))
    let p = pr.pWaveRing[slot]
    let sel = pr.selRing[slot]
    let pk = pr.peakRing[slot]
    pr.lastPressurePa = T(p)
    pr.sumWaveP2Dt += p * p * dtBin
    pr.sumSelBroadband += sel
    pr.cumTimeS += dtBin
    if T(pk) > pr.peakOverpressurePa:
      pr.peakOverpressurePa = T(pk)
    pr.pWaveRing[slot] = 0.0
    pr.selRing[slot] = 0.0
    pr.peakRing[slot] = 0.0
    inc pr.curBin

func probeSplDb*[T: SomeFloat](pr: AcousticProbe[T]; broadband = true): float64 {.inline.} =
  if pr.cumTimeS <= 0.0: return -999.0
  let p2Int = if broadband: pr.sumSelBroadband else: pr.sumWaveP2Dt
  if p2Int <= 0.0: return -999.0
  let pRms = sqrt(p2Int / pr.cumTimeS)
  20.0 * log10(pRms / max(float64(pr.pRef), 1e-30))

# =============================================================================
# Cavitation Erosion Model (Schenke-Conservative Solid Angle + Franc 2-Stage)
# =============================================================================
type
  CavitationErosionDef*[T: SomeFloat] = object
    enabled*: bool
    pThreshold*: T         ## Yield / fatigue threshold pressure p_th [Pa]
    erosionEnergy*: T      ## Specific erosion resistance U_eros [J/m^3 = Pa] (e.g. UR / K_cav)
    incubationEnergyJ*: T  ## Incubation plastic energy E_inc [J] (0 => immediate erosion)
    etaMaterial*: T        ## Fraction of focused shockwave energy absorbed plastically (0, 1]
    betaJet*: T            ## Near-wall microjet amplification factor (>= 0)
    gammaJet*: T           ## Characteristic standoff parameter gamma = d / R_max (~1.5..2.0)

  CavitationErosionState*[T: SomeFloat] = object
    cumShockEnergyJ*: T
    cumPlasticEnergyJ*: T
    incubationDamage*: T   ## Dimensionless D in [0, 1]
    erodedVolume*: T       ## Cumulative eroded pit volume [m^3]
    peakImpactPressurePa*: T
    pitCount*: int64

proc accumulateCavitationErosion*[T: SomeFloat](
  edef: CavitationErosionDef[T];
  est: var CavitationErosionState[T];
  eFocusedJ, pShockPa, rStandoff, rMax: T;
) {.inline.} =
  if not edef.enabled or eFocusedJ <= T(0):
    return
  est.cumShockEnergyJ = est.cumShockEnergyJ + eFocusedJ
  var pImp = pShockPa
  if edef.betaJet > T(0) and rMax > T(1e-9) and edef.gammaJet > T(1e-9):
    let gamma = rStandoff / rMax
    let ratio = gamma / edef.gammaJet
    pImp = pImp * (T(1) + edef.betaJet * exp(-ratio * ratio))
  if pImp > est.peakImpactPressurePa:
    est.peakImpactPressurePa = pImp
  if pImp <= edef.pThreshold:
    return
  inc est.pitCount
  let over = T(1) - edef.pThreshold / pImp
  let chi = over * over
  let dEmat = edef.etaMaterial * chi * eFocusedJ
  if dEmat <= T(0):
    return
  est.cumPlasticEnergyJ = est.cumPlasticEnergyJ + dEmat
  var eExcess = dEmat
  if edef.incubationEnergyJ > T(0) and est.incubationDamage < T(1):
    let eToInc = max(T(0), (T(1) - est.incubationDamage) * edef.incubationEnergyJ)
    if dEmat <= eToInc:
      est.incubationDamage = min(T(1), est.incubationDamage + dEmat / edef.incubationEnergyJ)
      eExcess = T(0)
    else:
      est.incubationDamage = T(1)
      eExcess = dEmat - eToInc
  if eExcess > T(0) and edef.erosionEnergy > T(0):
    est.erodedVolume = est.erodedVolume + eExcess / edef.erosionEnergy

# =============================================================================
# Experiment 1: Keller-Miksis vs Rayleigh-Plesset E_ac / E_pot across pGas0
# =============================================================================
proc runExp1() =
  echo "=== EXP 1: Keller-Miksis vs Rayleigh-Plesset E_ac/E_pot & rFloor check ==="
  let pInf = 101325.0
  let pV = 2338.0
  let r0 = 1.0e-3
  for model in [bmkKellerMiksis, bmkRayleighPlesset]:
    var cav = defaultCavitationWater[float64]()
    cav.enabled = true
    cav.bubbleModel = model
    cav.maxSubsteps = 8192
    for pGas0 in [10.0, 100.0, 500.0, 2000.0]:
      let st = BubbleState[float64](r: r0, rDot: 0.0, r0: r0, pGas0: pGas0)
      let res = stepBubbleAcousticRk4(cav, st, pInf, pV, 2.0e-4)
      let ratio = if res.eAvail > 0: res.eAcousticRaw / res.eAvail else: 0.0
      echo fmt"  {model:<18} pGas0={pGas0:6.1f}Pa: rMin/r0={res.rMin/r0:.4f} hitFloor={res.hitFloor:<5} " &
           fmt"E_avail={res.eAvail:.4e}J E_acRaw={res.eAcousticRaw:.4e}J E_ac/E_av={ratio:.4f} " &
           fmt"sPeak={res.sPeakPos:.3e}Pa*m sub={res.substeps}"

# =============================================================================
# Experiment 2: Macro-dt Invariance & Naive Aliasing Error
# =============================================================================
proc runExp2() =
  echo "\n=== EXP 2: Macro-dt Invariance (Substep-Resolved vs Naive Macro Average) ==="
  var cav = defaultCavitationWater[float64]()
  cav.enabled = true
  cav.bubbleModel = bmkKellerMiksis
  cav.maxSubsteps = 8192
  let pInf = 101325.0
  let pV = 2338.0
  let r0 = 1.0e-3
  let pGas0 = 500.0
  let tTotal = 2.0e-4
  for dt in [2.5e-5, 5.0e-5, 1.0e-4, 2.0e-4]:
    var st = BubbleState[float64](r: r0, rDot: 0.0, r0: r0, pGas0: pGas0)
    var sumEac = 0.0
    var sumEacNaive = 0.0
    var maxSpeak = 0.0
    var maxSpeakNaive = 0.0
    let nSteps = int(round(tTotal / dt))
    for k in 0 ..< nSteps:
      let res = stepBubbleAcousticRk4(cav, st, pInf, pV, dt)
      st = res.state
      sumEac += res.eAcousticRaw
      let sNaive = res.acImpulseSigned / dt
      sumEacNaive += (4.0 * PI / (cav.rhoL * cav.soundSpeedL)) * sNaive * sNaive * dt
      if res.sPeakPos > maxSpeak: maxSpeak = res.sPeakPos
      if abs(sNaive) > maxSpeakNaive: maxSpeakNaive = abs(sNaive)
    echo fmt"  dt={dt:.1e}s ({nSteps:2d} steps): E_ac={sumEac:.6e}J (naive={sumEacNaive:.3e}J, ratio={sumEac/max(sumEacNaive,1e-30):8.1f}x) " &
         fmt"sPeak={maxSpeak:.5e} (naive={maxSpeakNaive:.3e}, ratio={maxSpeak/max(maxSpeakNaive,1e-30):6.1f}x)"

# =============================================================================
# Experiment 3: Signed vs Positive-Only DC Drift over Multi-Cycle Oscillation
# =============================================================================
proc runExp3() =
  echo "\n=== EXP 3: Signed vs Positive-Only Monopole DC Drift (10 cycles) ==="
  var cav = defaultCavitationWater[float64]()
  cav.enabled = true
  cav.bubbleModel = bmkRayleighPlesset  # lossless periodic oscillator
  cav.muL = 0.0
  cav.maxSubsteps = 8192
  let pInf = 101325.0
  let pV = 2338.0
  let r0 = 1.0e-3
  # Equilibrium gas pressure pGasEq = pInf - pV + 2*sigma/r0; perturb R = 1.2*r0
  let pGasEq = pInf - pV + 2.0 * cav.sigmaSurf / r0
  var st = BubbleState[float64](r: 1.2 * r0, rDot: 0.0, r0: r0, pGas0: pGasEq)
  var sumSigned = 0.0
  var sumPos = 0.0
  let dt = 1.0e-5
  for step in 0 ..< 100:
    let res = stepBubbleAcousticRk4(cav, st, pInf, pV, dt)
    st = res.state
    sumSigned += res.acImpulseSigned
    sumPos += res.acImpulsePos
  let qBound = cav.rhoL * abs(st.r * st.r * st.rDot)
  echo fmt"  100 steps (1ms): |sumSigned|={abs(sumSigned):.4e} (exact end Q={qBound:.4e}, diff={abs(abs(sumSigned)-qBound):.2e}), sumPos={sumPos:.4e} (DC ramp ratio={sumPos/max(abs(sumSigned),1e-30):.1f}x)"

# =============================================================================
# Experiment 4: Far-Field Retarded-Time Probes (ToF, 1/r, Coherent +6dB vs +3dB)
# =============================================================================
proc runExp4() =
  echo "\n=== EXP 4: Far-Field Retarded-Time Probes (ToF, 1/r, Coherent vs Incoherent) ==="
  var cav = defaultCavitationWater[float64]()
  cav.enabled = true
  cav.bubbleModel = bmkKellerMiksis
  cav.maxSubsteps = 8192
  let dt = 5.0e-5
  let cL = cav.soundSpeedL
  var pr1 = initAcousticProbe[float64](vec3(1.0, 0.0, 0.0), ringDt = dt, ringLenPow2 = 512, soundSpeed = cL)
  var pr2 = initAcousticProbe[float64](vec3(2.0, 0.0, 0.0), ringDt = dt, ringLenPow2 = 512, soundSpeed = cL)
  var prCoherent = initAcousticProbe[float64](vec3(1.0, 0.0, 0.0), ringDt = dt, ringLenPow2 = 512, soundSpeed = cL)

  var st = BubbleState[float64](r: 1.0e-3, rDot: 0.0, r0: 1.0e-3, pGas0: 500.0)
  var tPeak1 = -1.0
  var tPeak2 = -1.0
  var maxP1 = 0.0
  var maxP2 = 0.0
  for step in 0 ..< 80:
    let tEmit = float64(step) * dt
    let res = stepBubbleAcousticRk4(cav, st, 101325.0, 2338.0, dt)
    st = res.state
    let tEvt = tEmit + res.tPeakRel
    depositMonopoleEvent(pr1, vec3(0.0, 0.0, 0.0), tEvt, res.acImpulseSigned, res.eAcousticCapped, res.sPeakPos, cav.rhoL, cL)
    depositMonopoleEvent(pr2, vec3(0.0, 0.0, 0.0), tEvt, res.acImpulseSigned, res.eAcousticCapped, res.sPeakPos, cav.rhoL, cL)
    # Two identical co-located bubbles for coherent vs broadband check
    depositMonopoleEvent(prCoherent, vec3(0.0, 0.0, 0.0), tEvt, res.acImpulseSigned, res.eAcousticCapped, res.sPeakPos, cav.rhoL, cL)
    depositMonopoleEvent(prCoherent, vec3(0.0, 0.0, 0.0), tEvt, res.acImpulseSigned, res.eAcousticCapped, res.sPeakPos, cav.rhoL, cL)

    advanceProbeTo(pr1, int64(step + 1))
    advanceProbeTo(pr2, int64(step + 1))
    advanceProbeTo(prCoherent, int64(step + 1))
    if pr1.lastPressurePa > maxP1: maxP1 = pr1.lastPressurePa; tPeak1 = tEmit
    if pr2.lastPressurePa > maxP2: maxP2 = pr2.lastPressurePa; tPeak2 = tEmit

  let tofMeasured = tPeak2 - tPeak1
  let tofExact = (2.0 - 1.0) / cL
  let spl1Bb = probeSplDb(pr1, broadband = true)
  let spl2Bb = probeSplDb(pr2, broadband = true)
  let spl1Wv = probeSplDb(pr1, broadband = false)
  let splCohWv = probeSplDb(prCoherent, broadband = false)
  let splCohBb = probeSplDb(prCoherent, broadband = true)
  echo fmt"  ToF (r=1m->2m): measured={tofMeasured*1e3:.4f}ms, exact={tofExact*1e3:.4f}ms (err={abs(tofMeasured-tofExact)*1e3:.4f}ms <= dt={dt*1e3:.3f}ms)"
  echo fmt"  Distance doubling (1m->2m): SPL_bb={spl1Bb:.3f} -> {spl2Bb:.3f} dB (delta={spl2Bb-spl1Bb:.4f} dB, exact=-6.0206 dB)"
  echo fmt"  Peak overpressure (1m->2m): {pr1.peakOverpressurePa:.2f} -> {pr2.peakOverpressurePa:.2f} Pa (ratio={pr1.peakOverpressurePa/pr2.peakOverpressurePa:.6f}, exact=2.0)"
  echo fmt"  2-bubble gain: waveform={splCohWv-spl1Wv:+.4f} dB (exact +6.0206 coherent), broadband={splCohBb-spl1Bb:+.4f} dB (exact +3.0103 incoherent)"
  echo fmt"  droppedHorizon: pr1={pr1.droppedHorizon}, pr2={pr2.droppedHorizon}"

# =============================================================================
# Experiment 5: Schenke Solid-Angle Resolution Independence & Franc 2-Stage Invariant
# =============================================================================
proc runExp5() =
  echo "\n=== EXP 5: Schenke Solid-Angle Projection & Franc 2-Stage Incubation Invariant ==="
  # Flat wall at z=0, patch [-0.05, 0.05]^2, bubble at (0,0,d=0.02m)
  for nSide in [10, 20, 40]:
    let L = 0.10
    let dx = L / float64(nSide)
    let aSample = dx * dx
    var fTot = 0.0
    for ix in 0 ..< nSide:
      for iy in 0 ..< nSide:
        let x = -0.5 * L + (float64(ix) + 0.5) * dx
        let y = -0.5 * L + (float64(iy) + 0.5) * dx
        let r2 = x*x + y*y + 0.02*0.02
        fTot += aSample / (4.0 * PI * r2)
    let phiSum = fTot / max(1.0, fTot)
    echo fmt"  Flat wall nSide={nSide:2d} (dx={dx*1e3:4.1f}mm): F_tot={fTot:.6f}, clamped sum(phi)={phiSum:.6f}"

  # Enclosed box (all 6 faces of cube [-0.02, 0.02]^3), bubble at center -> F_tot > 1, clamped sum(phi) == 1.0
  var fBox = 0.0
  let nB = 10
  let Lbox = 0.04
  let dxb = Lbox / float64(nB)
  let aB = dxb * dxb
  for face in 0 ..< 6:
    for ix in 0 ..< nB:
      for iy in 0 ..< nB:
        let u = -0.5 * Lbox + (float64(ix) + 0.5) * dxb
        let v = -0.5 * Lbox + (float64(iy) + 0.5) * dxb
        let r2 = u*u + v*v + (0.5*Lbox)*(0.5*Lbox)
        fBox += aB / (4.0 * PI * r2)
  echo fmt"  Closed cube (6 faces): F_tot={fBox:.6f} (>1), clamped sum(phi)={fBox/max(1.0,fBox):.15f}"

  # Franc 2-stage incubation exact energy conservation: 1-step vs 10-step splitting
  let edef = CavitationErosionDef[float64](
    enabled: true, pThreshold: 2.0e8, erosionEnergy: 1.0e10,
    incubationEnergyJ: 1.0e-3, etaMaterial: 0.25, betaJet: 0.5, gammaJet: 1.5
  )
  var st1: CavitationErosionState[float64]
  var st10: CavitationErosionState[float64]
  accumulateCavitationErosion(edef, st1, eFocusedJ = 2.0e-2, pShockPa = 5.0e8, rStandoff = 2.0e-3, rMax = 1.0e-3)
  for k in 0 ..< 10:
    accumulateCavitationErosion(edef, st10, eFocusedJ = 2.0e-3, pShockPa = 5.0e8, rStandoff = 2.0e-3, rMax = 1.0e-3)
  let eCheck1 = st1.incubationDamage * edef.incubationEnergyJ + edef.erosionEnergy * st1.erodedVolume
  let eCheck10 = st10.incubationDamage * edef.incubationEnergyJ + edef.erosionEnergy * st10.erodedVolume
  echo fmt"  Franc 2-stage 1-step vs 10-step: V1={st1.erodedVolume:.12e} V10={st10.erodedVolume:.12e} relDiff={abs(st1.erodedVolume-st10.erodedVolume)/st1.erodedVolume:.3e}"
  echo fmt"  Work conservation |E_mat - (D*E_inc + U*V)|/E_mat: 1-step={abs(st1.cumPlasticEnergyJ-eCheck1)/st1.cumPlasticEnergyJ:.3e}, 10-step={abs(st10.cumPlasticEnergyJ-eCheck10)/st10.cumPlasticEnergyJ:.3e}"

  # Below-threshold elastic immunity
  var stEl: CavitationErosionState[float64]
  accumulateCavitationErosion(edef, stEl, eFocusedJ = 1.0, pShockPa = 1.0e8, rStandoff = 1.0e-2, rMax = 1.0e-3)
  echo fmt"  Below-threshold elastic test: pitCount={stEl.pitCount}, D={stEl.incubationDamage}, V={stEl.erodedVolume}"

# =============================================================================
# Experiment 6: Determinism & Zero Steady-State Allocations (f64 & f32)
# =============================================================================
proc runDetBench[T: SomeFloat](label: string) =
  var cav = defaultCavitationWater[T]()
  cav.enabled = true
  cav.bubbleModel = bmkKellerMiksis
  cav.maxSubsteps = 4096
  var pr = initAcousticProbe[T](vec3(T(1.5), T(0), T(0)), ringDt = T(1e-4), ringLenPow2 = 256, soundSpeed = cav.soundSpeedL)
  let edef = CavitationErosionDef[T](
    enabled: true, pThreshold: T(1.0e7), erosionEnergy: T(5.0e9),
    incubationEnergyJ: T(1.0e-5), etaMaterial: T(0.2), betaJet: T(0.5), gammaJet: T(1.5)
  )
  var est: CavitationErosionState[T]
  var st = BubbleState[T](r: T(1e-3), rDot: T(0), r0: T(1e-3), pGas0: T(500.0))

  # Warmup 1 step then measure steady-state allocs
  let dt = T(1e-4)
  let wRes = stepBubbleAcousticRk4(cav, st, T(101325.0), T(2338.0), dt)
  st = wRes.state
  depositMonopoleEvent(pr, vec3(T(0), T(0), T(0)), 0.0, float64(wRes.acImpulseSigned),
    float64(wRes.eAcousticCapped), float64(wRes.sPeakPos), float64(cav.rhoL), float64(cav.soundSpeedL))
  advanceProbeTo(pr, 1)

  when defined(gcArc) or defined(gcOrc):
    let a0 = getOccupiedMem()
  var h = initStateHasher()
  for step in 1 ..< 40:
    let res = stepBubbleAcousticRk4(cav, st, T(101325.0), T(2338.0), dt)
    st = res.state
    depositMonopoleEvent(pr, vec3(T(0), T(0), T(0)), float64(step) * float64(dt) + float64(res.tPeakRel),
      float64(res.acImpulseSigned), float64(res.eAcousticCapped), float64(res.sPeakPos),
      float64(cav.rhoL), float64(cav.soundSpeedL))
    advanceProbeTo(pr, int64(step + 1))
    accumulateCavitationErosion(edef, est, res.eAcousticCapped * T(0.1), res.sPeakPos / T(0.005), T(0.005), res.rMax)
    h.update(res.state.r)
    h.update(res.eAcousticCapped)
    h.update(res.sPeakPos)
    h.update(pr.lastPressurePa)
    h.update(est.erodedVolume)
  when defined(gcArc) or defined(gcOrc):
    let dMem = getOccupiedMem() - a0
  else:
    let dMem = 0
  echo fmt"  {label}: hash=0x{h.finish():016x} dMem={dMem}B splBb={probeSplDb(pr,true):.3f}dB V_erod={float64(est.erodedVolume):.4e}m^3 pits={est.pitCount}"

runExp1()
runExp2()
runExp3()
runExp4()
runExp5()
echo "\n=== EXP 6: Determinism & Zero-Alloc Check ==="
runDetBench[float64]("f64")
runDetBench[float32]("f32")
