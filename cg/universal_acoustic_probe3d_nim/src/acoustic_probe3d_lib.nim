## Pure-Nim, zero-dependency generic 3D retarded-time monopole acoustic probe
## parameterized over `T: SomeFloat` (`float32` & `float64`).
##
## Features:
## - Power-of-two ring-buffered waveform (`pWave`), sub-bin acoustic energy
##   exposure (`eSel`), and peak acoustic pressure (`pPeak`) arrays.
## - Retarded-time linear hat-kernel deposition (`t_arr = t_emit + r / c_sound`)
##   preserving exact 1/r spherical spreading and signed monopole impulse
##   telescoping (zero DC drift).
## - Horizon-overflow protection (drops out-of-window events without wrapping
##   into active bins and increments `overflowCount`).
## - ISO 18405 metrics: RMS pressure, peak pressure, Sound Exposure Level (SEL),
##   and Sound Pressure Level (SPL) in dB relative to `pRef`.
## - v1.1.0: Dispersive/attenuated monopole deposition (`depositAttenuatedMonopoleEvent`).
## - v1.2.0: Multi-band broadband monopole deposition (`depositMultiBandMonopoleEvent`),
##   zero-alloc ring-buffer waveform extraction (`extractProbeWaveform`), per-band
##   SEL in dB (`computeProbeBandSelDb`), and band total reset (`resetProbeBandTotals`).
## - Zero steady-state allocations during deposition, window advance, and reset.

import std/math

const
  MaxAcousticProbeBands* = 24

type
  AcousticVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  AcousticProbe3D*[T: SomeFloat] = object
    pos*: AcousticVec3[T]
    dtBin*: float64
    rMin*: float64
    pRef*: float64
    mask*: int
    baseBin*: int64
    totalDeposited*: int64
    overflowCount*: int64
    pWave*: seq[float64]
    eSel*: seq[float64]
    pPeak*: seq[float64]
    nBands*: int
    eSelBand*: array[MaxAcousticProbeBands, float64]
    pPeakBand*: array[MaxAcousticProbeBands, float64]
    totalMultiBandDeposits*: int64

  AcousticProbeMetrics* = object
    pRms*: float64
    pPeakMax*: float64
    selTotal*: float64
    splDb*: float64
    selDb*: float64
    overflowCount*: int64

func acousticVec3*[T: SomeFloat](x, y, z: T): AcousticVec3[T] {.inline.} =
  AcousticVec3[T](x: x, y: y, z: z)

func probeCapacity*[T: SomeFloat](pr: AcousticProbe3D[T]): int {.inline.} =
  pr.mask + 1

func initAcousticProbe3D*[T: SomeFloat](
  pos: AcousticVec3[T];
  dtBin: float64;
  capPow2: int;
  rMin = 0.005;
  pRef = 1e-6;
): AcousticProbe3D[T] =
  var cap = 16
  while cap < capPow2:
    cap = cap shl 1
  AcousticProbe3D[T](
    pos: pos,
    dtBin: max(dtBin, 1e-9),
    rMin: max(rMin, 1e-6),
    pRef: max(pRef, 1e-12),
    mask: cap - 1,
    baseBin: 0'i64,
    totalDeposited: 0'i64,
    overflowCount: 0'i64,
    pWave: newSeq[float64](cap),
    eSel: newSeq[float64](cap),
    pPeak: newSeq[float64](cap),
    nBands: 0,
    totalMultiBandDeposits: 0'i64,
  )

func resetProbeBandTotals*[T: SomeFloat](pr: var AcousticProbe3D[T]) {.inline.} =
  ## v1.2.0: Resets per-band cumulative SEL, peak pressure, and deposit counter.
  for b in 0 ..< MaxAcousticProbeBands:
    pr.eSelBand[b] = 0.0
    pr.pPeakBand[b] = 0.0
  pr.totalMultiBandDeposits = 0'i64

func depositMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: AcousticVec3[T];
  tEmit, cSound, rhoL: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  let dx = float64(pr.pos.x) - float64(srcPos.x)
  let dy = float64(pr.pos.y) - float64(srcPos.y)
  let dz = float64(pr.pos.z) - float64(srcPos.z)
  let r = max(sqrt(dx * dx + dy * dy + dz * dz), pr.rMin)
  let tau = if cSound > 0.0: r / cSound else: 0.0
  let tArr = tEmit + tau
  let binF = tArr / pr.dtBin
  let k0 = int64(floor(binF))
  let alpha = binF - float64(k0)
  let w0 = 1.0 - alpha
  let w1 = alpha
  let cap = int64(pr.mask + 1)
  if k0 < pr.baseBin or (k0 + 1 - pr.baseBin) >= cap:
    inc pr.overflowCount
    return
  let idx0 = int(k0 and int64(pr.mask))
  let idx1 = int((k0 + 1) and int64(pr.mask))
  let dp = acImpulseSigned / (r * pr.dtBin)
  pr.pWave[idx0] += w0 * dp
  pr.pWave[idx1] += w1 * dp
  let dSel =
    if eAcoustic > 0.0 and rhoL > 0.0 and cSound > 0.0:
      (rhoL * cSound / (4.0 * PI * r * r)) * eAcoustic
    else:
      0.0
  pr.eSel[idx0] += w0 * dSel
  pr.eSel[idx1] += w1 * dSel
  let pPk = sPeakPos / r
  if pPk > pr.pPeak[idx0]:
    pr.pPeak[idx0] = pPk
  if alpha > 0.0 and pPk > pr.pPeak[idx1]:
    pr.pPeak[idx1] = pPk
  inc pr.totalDeposited

func computeProbeMetrics*[T: SomeFloat](
  pr: AcousticProbe3D[T];
  nBins: int;
): AcousticProbeMetrics =
  let cap = pr.mask + 1
  let n = clamp(nBins, 1, cap)
  var selWave = 0.0
  var selEnergy = 0.0
  var pMax = 0.0
  for k in 0 ..< n:
    let idx = int((pr.baseBin + int64(k)) and int64(pr.mask))
    selWave += pr.pWave[idx] * pr.pWave[idx] * pr.dtBin
    selEnergy += pr.eSel[idx]
    if pr.pPeak[idx] > pMax:
      pMax = pr.pPeak[idx]
  let selTot = max(selWave, selEnergy)
  let tWin = max(float64(n) * pr.dtBin, pr.dtBin)
  let pRms = sqrt(max(0.0, selTot / tWin))
  let spl = if pRms > 1e-30: 20.0 * log10(pRms / pr.pRef) else: -300.0
  let selDb = if selTot > 1e-60: 10.0 * log10(selTot / (pr.pRef * pr.pRef)) else: -300.0
  AcousticProbeMetrics(
    pRms: pRms,
    pPeakMax: pMax,
    selTotal: selTot,
    splDb: spl,
    selDb: selDb,
    overflowCount: pr.overflowCount,
  )

func advanceProbeWindow*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  nAdvance: int;
) =
  if nAdvance <= 0:
    return
  let cap = pr.mask + 1
  let clearCount = min(nAdvance, cap)
  for k in 0 ..< clearCount:
    let idx = int((pr.baseBin + int64(k)) and int64(pr.mask))
    pr.pWave[idx] = 0.0
    pr.eSel[idx] = 0.0
    pr.pPeak[idx] = 0.0
  pr.baseBin += int64(nAdvance)

func resetAcousticProbe*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  newBaseBin: int64 = 0;
) =
  let cap = pr.mask + 1
  for i in 0 ..< cap:
    pr.pWave[i] = 0.0
    pr.eSel[i] = 0.0
    pr.pPeak[i] = 0.0
  pr.baseBin = newBaseBin
  pr.totalDeposited = 0'i64
  pr.overflowCount = 0'i64
  resetProbeBandTotals(pr)

func depositAttenuatedMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: AcousticVec3[T];
  tEmit, tauEff, ampTrans, zProbe: float64;
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  ## v1.1.0: Dispersive/attenuated retarded-time monopole deposition along an
  ## inhomogeneous bubble-cloud path with effective delay tauEff [s], amplitude
  ## transmission ampTrans in [0, 1], and local probe acoustic impedance zProbe [Pa*s/m].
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

func depositMultiBandMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  srcPos: AcousticVec3[T];
  tEmit: float64;
  nBands: int;
  tauArr, ampTrans, zProbe, bandWeights: openArray[float64];
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  ## v1.2.0: Broadband multi-band dispersive/attenuated retarded-time monopole
  ## deposition across `nBands` spectral bands with per-band arrival delay
  ## `tauArr[b]`, amplitude transmission `ampTrans[b]`, local impedance
  ## `zProbe[b]`, and normalized spectral weight `bandWeights[b]`.
  let nb = min(min(nBands, MaxAcousticProbeBands), min(min(tauArr.len, ampTrans.len), min(zProbe.len, bandWeights.len)))
  if nb <= 0:
    return
  let dx = float64(pr.pos.x) - float64(srcPos.x)
  let dy = float64(pr.pos.y) - float64(srcPos.y)
  let dz = float64(pr.pos.z) - float64(srcPos.z)
  let r = max(sqrt(dx * dx + dy * dy + dz * dz), pr.rMin)
  let invFourPiR2 = 1.0 / (4.0 * PI * r * r)
  let cap = int64(pr.mask + 1)
  pr.nBands = nb
  var anyDep = false
  for b in 0 ..< nb:
    let wb = bandWeights[b]
    if wb <= 0.0:
      continue
    let tArr = tEmit + max(tauArr[b], 0.0)
    let binF = tArr / pr.dtBin
    let k0 = int64(floor(binF))
    let alpha = binF - float64(k0)
    let w0 = 1.0 - alpha
    let w1 = alpha
    if k0 < pr.baseBin or (k0 + 1 - pr.baseBin) >= cap:
      inc pr.overflowCount
      continue
    let tr = clamp(ampTrans[b], 0.0, 1.0)
    let idx0 = int(k0 and int64(pr.mask))
    let idx1 = int((k0 + 1) and int64(pr.mask))
    let dp = (wb * tr * acImpulseSigned) / (r * pr.dtBin)
    pr.pWave[idx0] += w0 * dp
    pr.pWave[idx1] += w1 * dp
    let dSelB =
      if eAcoustic > 0.0 and zProbe[b] > 0.0:
        zProbe[b] * invFourPiR2 * tr * tr * (wb * eAcoustic)
      else:
        0.0
    pr.eSel[idx0] += w0 * dSelB
    pr.eSel[idx1] += w1 * dSelB
    pr.eSelBand[b] += dSelB
    let pPkB = (sqrt(wb) * tr * sPeakPos) / r
    if pPkB > pr.pPeakBand[b]:
      pr.pPeakBand[b] = pPkB
    if pPkB > pr.pPeak[idx0]:
      pr.pPeak[idx0] = pPkB
    if alpha > 0.0 and pPkB > pr.pPeak[idx1]:
      pr.pPeak[idx1] = pPkB
    anyDep = true
  if anyDep:
    inc pr.totalDeposited
    inc pr.totalMultiBandDeposits

func extractProbeWaveform*[T: SomeFloat](
  pr: AcousticProbe3D[T];
  startOffset, nSamples: int;
  dst: var openArray[float64];
) {.inline.} =
  ## v1.2.0: Zero-allocation chronological extraction of `pWave` samples from
  ## the power-of-two ring buffer starting at `pr.baseBin + startOffset`.
  let cap = pr.mask + 1
  let n = min(min(max(nSamples, 0), cap), dst.len)
  for i in 0 ..< n:
    let idx = int((pr.baseBin + int64(startOffset + i)) and int64(pr.mask))
    dst[i] = pr.pWave[idx]

func computeProbeBandSelDb*[T: SomeFloat](
  pr: AcousticProbe3D[T];
  bandIdx: int;
): float64 {.inline.} =
  ## v1.2.0: Cumulative Sound Exposure Level (dB re pRef^2*s) in band `bandIdx`.
  if bandIdx < 0 or bandIdx >= MaxAcousticProbeBands:
    return -300.0
  let e = pr.eSelBand[bandIdx]
  if e > 1e-60:
    10.0 * log10(e / (pr.pRef * pr.pRef))
  else:
    -300.0

func depositReflectedMultiBandEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  pathDist, tEmit: float64;
  nBands: int;
  tauArr, ampSigned, zProbe, bandWeights: openArray[float64];
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  ## v1.3.0: Signed-phase reflected multi-band monopole deposition with explicit
  ## unfolded/multi-segment path length `pathDist`. Preserves negative reflection
  ## coefficients (e.g. pressure-release free surface R_p = -1 for Lloyd's Mirror)
  ## by clamping `ampSigned[b]` to [-1.0, 1.0].
  let nb = min(min(nBands, MaxAcousticProbeBands), min(min(tauArr.len, ampSigned.len), min(zProbe.len, bandWeights.len)))
  if nb <= 0:
    return
  let r = max(pathDist, pr.rMin)
  let invFourPiR2 = 1.0 / (4.0 * PI * r * r)
  let cap = int64(pr.mask + 1)
  pr.nBands = nb
  var anyDep = false
  for b in 0 ..< nb:
    let wb = bandWeights[b]
    if wb <= 0.0:
      continue
    let tArr = tEmit + max(tauArr[b], 0.0)
    let binF = tArr / pr.dtBin
    let k0 = int64(floor(binF))
    let alpha = binF - float64(k0)
    let w0 = 1.0 - alpha
    let w1 = alpha
    if k0 < pr.baseBin or (k0 + 1 - pr.baseBin) >= cap:
      inc pr.overflowCount
      continue
    let tr = clamp(ampSigned[b], -1.0, 1.0)
    let idx0 = int(k0 and int64(pr.mask))
    let idx1 = int((k0 + 1) and int64(pr.mask))
    let dp = (wb * tr * acImpulseSigned) / (r * pr.dtBin)
    pr.pWave[idx0] += w0 * dp
    pr.pWave[idx1] += w1 * dp
    let dSelB =
      if eAcoustic > 0.0 and zProbe[b] > 0.0:
        zProbe[b] * invFourPiR2 * (tr * tr) * (wb * eAcoustic)
      else:
        0.0
    pr.eSel[idx0] += w0 * dSelB
    pr.eSel[idx1] += w1 * dSelB
    pr.eSelBand[b] += dSelB
    let pPkB = (sqrt(wb) * abs(tr) * sPeakPos) / r
    if pPkB > pr.pPeakBand[b]:
      pr.pPeakBand[b] = pPkB
    if pPkB > pr.pPeak[idx0]:
      pr.pPeak[idx0] = pPkB
    if alpha > 0.0 and pPkB > pr.pPeak[idx1]:
      pr.pPeak[idx1] = pPkB
    anyDep = true
  if anyDep:
    inc pr.totalDeposited
    inc pr.totalMultiBandDeposits

func depositDiffuseEnergyBin*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  binIdx: int64;
  bandIdx: int;
  dSelB: float64;
) {.inline.} =
  ## v1.3.0: Zero-allocation ring-buffer deposition of late diffuse reverberant
  ## energy `dSelB` into bin `binIdx` and spectral band `bandIdx`.
  if dSelB <= 0.0 or bandIdx < 0 or bandIdx >= MaxAcousticProbeBands:
    return
  let cap = int64(pr.mask + 1)
  if binIdx < pr.baseBin or (binIdx - pr.baseBin) >= cap:
    inc pr.overflowCount
    return
  let idx = int(binIdx and int64(pr.mask))
  pr.eSel[idx] += dSelB
  pr.eSelBand[bandIdx] += dSelB

# Slice 38 (v1.4.0): Baffled Elastic-Wall Far-Field Radiation Deposition
func depositPanelRadiationEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  panelCenter: AcousticVec3[T];
  tEmit, dtStep, cSound, rhoExt, qDdotVol, stepRadExt: float64;
) {.inline.} =
  ## Deposits baffled-wall far-field modal radiation pressure and energy onto an
  ## AcousticProbe3D ring buffer. Baffled half-space spreading:
  ##   p(r, t) = (rhoExt / (2*pi*r)) * qDdotVol(t - r/c)
  ## with radiated energy density (rhoExt * c) * stepRadExt / (2*pi*r^2).
  ## Arrivals beyond the ring horizon increment `overflowCount`.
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
