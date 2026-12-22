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
## - Zero steady-state allocations during deposition, window advance, and reset.

import std/math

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
  )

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
