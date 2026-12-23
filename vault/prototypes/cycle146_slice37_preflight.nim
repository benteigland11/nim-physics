## Cycle 146 (Slot 2) — Build Slice 37 Pre-Flight Live Combined Prototype
## Imports LIVE src/nim_physics modules and validates BOTH:
##   Part A: Reverberant Enclosure Acoustics (Allen-Berkley ISM, Borish patches/baffles,
##           signed-phase Lloyd's Mirror + Welch PSD, folded multi-segment bubble-cloud DDA,
##           Eyring-Norris + impulse-invariant DiffuseReverbTank, ISO 3382-1 Schroeder EDC)
##   Part B: Spalled Flake Transport, Slip Settling & Secondary Re-Deposition
##           (Schiller-Naumann & Haider-Levenspiel drag, Archimedes terminal speed,
##           Richardson-Zaki/Rowe hindered settling, 3-bin polydisperse sorting,
##           Wood turbulent impaction + wall sticking, unified positivity flux-limiter,
##           coupled Spallation -> Settling -> Re-Deposition, parallel S == T1 == T4 == T8)

import std/[math, strformat]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/fluid/acoustic_probes
import ../../src/nim_physics/fluid/spectral_psd
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/determinism

# =============================================================================
# PART A: Frozen Slice 37 API — universal-reverb-enclosure3d-nim (v1.0.0)
#         + universal-acoustic-probe3d-nim (v1.3.0) additions
# =============================================================================

const
  MaxReverbBands* = 16
  MaxIsmOrder* = 8

type
  AcousticWallBoundaryKind* = enum
    awbAbsorption
    awbImpedance

  AcousticWallMaterial*[T: SomeFloat] = object
    kind*: AcousticWallBoundaryKind
    alphaBand*: array[MaxReverbBands, T]
    scatterBand*: array[MaxReverbBands, T]
    phaseSign*: T
    zWallReal*: array[MaxReverbBands, T]

  AcousticWallPatch*[T: SomeFloat] = object
    center*, normal*, tangentU*, tangentV*: Vec3[T]
    halfU*, halfV*: T
    mat*: AcousticWallMaterial[T]
    occluderOnly*: bool

  ShoeboxEnclosure*[T: SomeFloat] = object
    bMin*, bMax*: Vec3[T]
    faces*: array[6, AcousticWallMaterial[T]]

  EnclosureReverbMetrics* = object
    nBands*: int
    volume*, surfaceArea*, meanFreePath*: float64
    alphaBar*: array[MaxReverbBands, float64]
    alphaEff*: array[MaxReverbBands, float64]
    rt60Sabine*: array[MaxReverbBands, float64]
    rt60Eyring*: array[MaxReverbBands, float64]
    gammaDecay*: array[MaxReverbBands, float64]
    roomConst*: array[MaxReverbBands, float64]
    critDist*: array[MaxReverbBands, float64]
    schroederHz*: array[MaxReverbBands, float64]
    mixingTime*: array[MaxReverbBands, float64]

  DiffuseReverbTank* = object
    nBands*: int
    dtBin*: float64
    lastDrainedBin*: int64
    energy*: array[MaxReverbBands, float64]
    decayFactor*: array[MaxReverbBands, float64]
    totalInjected*: array[MaxReverbBands, float64]
    totalDrained*: array[MaxReverbBands, float64]

  SchroederMetrics* = object
    edt*, t20*, t30*, c80Db*, d50*, r2T20*, r2T30*: float64
    valid*: bool

func makeUniformWallMat*[T: SomeFloat](
  alpha, scatter: T;
  phaseSign: T = T(1);
  nBands: int = MaxReverbBands;
): AcousticWallMaterial[T] {.inline.} =
  result.kind = awbAbsorption
  result.phaseSign = if float64(phaseSign) < 0.0: T(-1) else: T(1)
  let nb = clamp(nBands, 1, MaxReverbBands)
  let a = clamp(alpha, T(0), T(1))
  let s = clamp(scatter, T(0), T(1))
  for b in 0 ..< nb:
    result.alphaBand[b] = a
    result.scatterBand[b] = s

func makeImpedanceWallMat*[T: SomeFloat](
  zWall, scatter: T;
  nBands: int = MaxReverbBands;
): AcousticWallMaterial[T] {.inline.} =
  result.kind = awbImpedance
  result.phaseSign = T(1)
  let nb = clamp(nBands, 1, MaxReverbBands)
  let zw = max(zWall, T(0))
  let s = clamp(scatter, T(0), T(1))
  for b in 0 ..< nb:
    result.zWallReal[b] = zw
    result.scatterBand[b] = s

func evalParisStatAbsorption*(zWall, zFluid: float64): float64 {.inline.} =
  if zFluid <= 0.0 or zWall <= 0.0: return 0.0
  let r = zWall / zFluid
  if r < 1e-4:
    return clamp(8.0 * r * (1.0/3.0 - 0.5*r + 0.6*r*r - (2.0/3.0)*r*r*r), 0.0, 1.0)
  if r > 1e8:
    return clamp(8.0 / r, 0.0, 1.0)
  let rp1 = r + 1.0
  clamp((8.0 / (r * r)) * (rp1 - 1.0 / rp1 - 2.0 * ln(rp1)), 0.0, 1.0)

func evalWallPressureRefl*[T: SomeFloat](
  mat: AcousticWallMaterial[T];
  band: int;
  cosTheta, zFluid: float64;
): tuple[rSpec: float64, alpha: float64, scatter: float64] {.inline.} =
  let b = clamp(band, 0, MaxReverbBands - 1)
  let s = clamp(float64(mat.scatterBand[b]), 0.0, 1.0)
  let c = clamp(cosTheta, 0.0, 1.0)
  case mat.kind
  of awbAbsorption:
    let a = clamp(float64(mat.alphaBand[b]), 0.0, 1.0)
    let sg = if float64(mat.phaseSign) < 0.0: -1.0 else: 1.0
    (sg * sqrt(max(0.0, (1.0 - a) * (1.0 - s))), a, s)
  of awbImpedance:
    let zw = max(float64(mat.zWallReal[b]), 0.0)
    let z0 = max(zFluid, 1e-12)
    let denom = zw * c + z0
    let rp = if denom > 1e-30: (zw * c - z0) / denom else: -1.0
    let a = clamp(1.0 - rp * rp, 0.0, 1.0)
    let sg = if rp < 0.0: -1.0 else: 1.0
    (sg * abs(rp) * sqrt(max(0.0, 1.0 - s)), a, s)

func computeShoeboxReverbMetrics*[T: SomeFloat](
  box: ShoeboxEnclosure[T];
  nBands: int;
  cSoundArr, zFluidArr, mAttenArr: openArray[float64];
): EnclosureReverbMetrics =
  let nb = clamp(nBands, 1, MaxReverbBands)
  result.nBands = nb
  let lx = max(float64(box.bMax.x) - float64(box.bMin.x), 1e-9)
  let ly = max(float64(box.bMax.y) - float64(box.bMin.y), 1e-9)
  let lz = max(float64(box.bMax.z) - float64(box.bMin.z), 1e-9)
  let vol = lx * ly * lz
  let areas = [ly*lz, ly*lz, lx*lz, lx*lz, lx*ly, lx*ly]
  let sTot = 2.0 * (lx*ly + ly*lz + lx*lz)
  let mfp = 4.0 * vol / sTot
  result.volume = vol
  result.surfaceArea = sTot
  result.meanFreePath = mfp
  const ln1e6 = 13.815510557964274
  for b in 0 ..< nb:
    let cB = max(cSoundArr[b], 1.0)
    let zB = max(zFluidArr[b], 1.0)
    let mB = max(mAttenArr[b], 0.0)
    var aSum = 0.0
    for f in 0 ..< 6:
      let aF =
        if box.faces[f].kind == awbAbsorption: clamp(float64(box.faces[f].alphaBand[b]), 0.0, 1.0)
        else: evalParisStatAbsorption(float64(box.faces[f].zWallReal[b]), zB)
      aSum += areas[f] * aF
    let aBar = clamp(aSum / sTot, 0.0, 0.999999999)
    let aEyring = -ln(max(1.0 - aBar, 1e-12))
    let denomSab = aSum + 4.0 * mB * vol
    let denomEyr = sTot * aEyring + 4.0 * mB * vol
    result.alphaBar[b] = aBar
    result.alphaEff[b] = aEyring
    result.rt60Sabine[b] = if denomSab > 1e-30: (4.0 * ln1e6 * vol) / (cB * denomSab) else: 1e30
    result.rt60Eyring[b] = if denomEyr > 1e-30: (4.0 * ln1e6 * vol) / (cB * denomEyr) else: 1e30
    result.gammaDecay[b] = if result.rt60Eyring[b] < 1e29: ln1e6 / result.rt60Eyring[b] else: 0.0
    let aEyrEff = clamp(1.0 - exp(-aEyring), 0.0, 0.999999999)
    result.roomConst[b] = if aEyrEff < 0.999999: (sTot * aBar) / max(1.0 - aBar, 1e-9) else: 1e30
    result.critDist[b] = sqrt(max(result.roomConst[b], 0.0) / (16.0 * PI))
    result.schroederHz[b] =
      if result.rt60Eyring[b] < 1e29: sqrt((cB * cB * cB * result.rt60Eyring[b]) / (4.0 * ln1e6 * vol))
      else: 0.0
    result.mixingTime[b] = sqrt(vol) / max(cB, 1.0)

func initDiffuseReverbTank*(nBands: int; gammaArr: openArray[float64]; dtBin: float64): DiffuseReverbTank =
  let nb = clamp(nBands, 1, MaxReverbBands)
  result.nBands = nb
  result.dtBin = max(dtBin, 1e-12)
  result.lastDrainedBin = -1
  for b in 0 ..< nb:
    result.decayFactor[b] = exp(-max(gammaArr[b], 0.0) * result.dtBin)

func injectDiffuseEnergy*(tank: var DiffuseReverbTank; band: int; eSelTotal: float64) {.inline.} =
  if band < 0 or band >= tank.nBands or eSelTotal <= 0.0: return
  tank.energy[band] += eSelTotal
  tank.totalInjected[band] += eSelTotal

func stepDiffuseTankBin*(tank: var DiffuseReverbTank; band: int): float64 {.inline.} =
  if band < 0 or band >= tank.nBands: return 0.0
  let eOld = tank.energy[band]
  if eOld <= 0.0: return 0.0
  let eNew = eOld * tank.decayFactor[band]
  result = eOld - eNew
  tank.energy[band] = eNew
  tank.totalDrained[band] += result

# Trap 1 & 2 fix: v1.3.0 signed-amplitude reflected deposition with explicit pathDist
func depositReflectedMultiBandEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  pathDist, tEmit: float64;
  nBands: int;
  tauArr, ampSigned, zProbe, bandWeights: openArray[float64];
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) {.inline.} =
  let nb = min(min(nBands, MaxAcousticProbeBands), min(min(tauArr.len, ampSigned.len), min(zProbe.len, bandWeights.len)))
  if nb <= 0: return
  let r = max(pathDist, pr.rMin)
  let invFourPiR2 = 1.0 / (4.0 * PI * r * r)
  let cap = int64(pr.mask + 1)
  pr.nBands = nb
  var anyDep = false
  for b in 0 ..< nb:
    let wb = bandWeights[b]
    if wb <= 0.0: continue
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
    if pPkB > pr.pPeakBand[b]: pr.pPeakBand[b] = pPkB
    if pPkB > pr.pPeak[idx0]: pr.pPeak[idx0] = pPkB
    if alpha > 0.0 and pPkB > pr.pPeak[idx1]: pr.pPeak[idx1] = pPkB
    anyDep = true
  if anyDep:
    inc pr.totalDeposited
    inc pr.totalMultiBandDeposits

# Trap 3 fix: v1.3.0 zero-alloc diffuse bin accumulator on AcousticProbe3D
func depositDiffuseEnergyBin*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  binIdx: int64;
  bandIdx: int;
  dSelB: float64;
) {.inline.} =
  if dSelB <= 0.0 or bandIdx < 0 or bandIdx >= MaxAcousticProbeBands: return
  let cap = int64(pr.mask + 1)
  if binIdx < pr.baseBin or (binIdx - pr.baseBin) >= cap:
    inc pr.overflowCount
    return
  let idx = int(binIdx and int64(pr.mask))
  pr.eSel[idx] += dSelB
  pr.eSelBand[bandIdx] += dSelB

func mirrorCoord1D*(x, bMin, bMax: float64; n: int): float64 {.inline.} =
  let l = bMax - bMin
  let u = x - bMin
  let uImg = if (n and 1) == 0: float64(n) * l + u else: float64(n + 1) * l - u
  bMin + uImg

func countFaceBounces1D*(n: int): tuple[nMin, nMax: int] {.inline.} =
  let a = abs(n)
  if n == 0: (0, 0)
  elif n > 0: (a div 2, (a + 1) div 2)
  else: ((a + 1) div 2, a div 2)

# Folded interior bounce points for multi-segment bubble-cloud DDA (Trap 4)
func foldCoord1D*(u, bMin, bMax: float64): float64 {.inline.} =
  let l = bMax - bMin
  if l <= 0.0: return bMin
  let rel = (u - bMin) / l
  let cell = int(floor(rel))
  let frac = rel - float64(cell)
  if (cell and 1) == 0: bMin + frac * l else: bMax - frac * l

func evalFoldedPathAtten*(
  sImg, rPos, bMin, bMax: Vec3[float64];
  cloudCenter: Vec3[float64];
  cloudRadius, alphaCloud: float64;
  nSteps: int = 32;
): float64 =
  ## Reference line integral of heterogeneous bubble-cloud attenuation along the
  ## FOLDED interior trajectory inside [bMin, bMax] (Trap 4 verification).
  let d = rPos - sImg
  let dist = length(d)
  if dist <= 1e-12: return 0.0
  let ds = dist / float64(nSteps)
  var optDepth = 0.0
  for k in 0 ..< nSteps:
    let t = (float64(k) + 0.5) / float64(nSteps)
    let pUnf = sImg + d * t
    let pFold = vec3(
      foldCoord1D(pUnf.x, bMin.x, bMax.x),
      foldCoord1D(pUnf.y, bMin.y, bMax.y),
      foldCoord1D(pUnf.z, bMin.z, bMax.z),
    )
    if length(pFold - cloudCenter) <= cloudRadius:
      optDepth += alphaCloud * ds
  optDepth

func rayIntersectsQuadPatch*[T: SomeFloat](
  a, b: Vec3[T];
  patch: AcousticWallPatch[T];
  hitT: var float64;
  hitPos: var Vec3[T];
): bool =
  let d = b - a
  let denom = float64(dot(d, patch.normal))
  if abs(denom) < 1e-12: return false
  let t = float64(dot(patch.center - a, patch.normal)) / denom
  if t <= 1e-7 or t >= 1.0 - 1e-7: return false
  let p = a + d * T(t)
  let rel = p - patch.center
  let u = float64(dot(rel, patch.tangentU))
  let v = float64(dot(rel, patch.tangentV))
  if abs(u) <= float64(patch.halfU) + 1e-9 and abs(v) <= float64(patch.halfV) + 1e-9:
    hitT = t; hitPos = p
    return true
  false

func computeSchroederMetrics*(
  eSel: openArray[float64];
  dtBin: float64;
  directBin: int = 0;
): SchroederMetrics =
  let n = eSel.len
  if n <= directBin + 4 or dtBin <= 0.0: return
  var edc = newSeq[float64](n - directBin)
  var acc = 0.0
  for i in countdown(n - 1, directBin):
    acc += max(eSel[i], 0.0)
    edc[i - directBin] = acc
  let e0 = edc[0]
  if e0 <= 1e-60: return
  let m = edc.len
  var db = newSeq[float64](m)
  for i in 0 ..< m:
    db[i] = if edc[i] > 1e-60: 10.0 * log10(edc[i] / e0) else: -300.0
  proc fitRange(hiDb, loDb: float64): tuple[rt60: float64, r2: float64, ok: bool] =
    var cnt = 0
    var sx, sy, sxx, sxy, syy = 0.0
    for i in 0 ..< m:
      if db[i] <= hiDb and db[i] >= loDb:
        let x = float64(i) * dtBin
        let y = db[i]
        sx += x; sy += y; sxx += x*x; sxy += x*y; syy += y*y
        inc cnt
    if cnt < 3: return (0.0, 0.0, false)
    let fn = float64(cnt)
    let denom = fn * sxx - sx * sx
    if abs(denom) < 1e-30: return (0.0, 0.0, false)
    let slope = (fn * sxy - sx * sy) / denom
    if slope >= -1e-12: return (0.0, 0.0, false)
    let num = fn * sxy - sx * sy
    let denR = sqrt(max((fn * sxx - sx * sx) * (fn * syy - sy * sy), 0.0))
    let r = if denR > 1e-30: num / denR else: 0.0
    (-60.0 / slope, r * r, true)
  let fEdt = fitRange(0.0, -10.0)
  let f20 = fitRange(-5.0, -25.0)
  let f30 = fitRange(-5.0, -35.0)
  let k50 = min(m - 1, int(round(0.050 / dtBin)))
  let k80 = min(m - 1, int(round(0.080 / dtBin)))
  let eEarly50 = e0 - edc[k50]
  let eEarly80 = e0 - edc[k80]
  let eLate80 = max(edc[k80], 1e-60)
  result.edt = fEdt.rt60
  result.t20 = f20.rt60; result.r2T20 = f20.r2
  result.t30 = f30.rt60; result.r2T30 = f30.r2
  result.d50 = clamp(eEarly50 / e0, 0.0, 1.0)
  result.c80Db = 10.0 * log10(max(eEarly80, 1e-60) / eLate80)
  result.valid = f20.ok

# =============================================================================
# PART B: Frozen Slice 37 API — universal-rheology3d-nim (v1.18.0)
#         + universal-pbf-fluid3d-nim (v1.19.0) Flake Transport & Re-Deposition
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
  result.bins[0] = FlakeSizeBin[T](diameter: T(50e-6), density: T(1800.0), sphericity: T(0.55), spallFrac: T(1.0))

func evalFlakeDragCoeff*(model: FlakeDragModel; rePIn, psiIn: float64): float64 {.inline.} =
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
  let d = max(dP, 0.0)
  let rF = max(rhoF, 1e-12)
  let mu = max(muF, 1e-12)
  let g = max(gMag, 0.0)
  let drho = abs(rhoP - rF)
  if d <= 0.0 or g <= 0.0 or drho <= 1e-15: return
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
  let re = max(reP, 0.0)
  let x = 0.175 * pow(re, 0.75)
  (4.7 + 2.35 * x) / (1.0 + x)

func evalFlakeDriftVelScalar*(
  vTermInf, rhoP, rhoF, alphaTot, alphaPack, nRz: float64;
): float64 {.inline.} =
  let ap = clamp(alphaPack, 1e-6, 0.999)
  let frac = max(0.0, 1.0 - max(alphaTot, 0.0) / ap)
  if frac <= 0.0 or vTermInf <= 0.0: return 0.0
  let sgn = if rhoP > rhoF: 1.0 elif rhoP < rhoF: -1.0 else: 0.0
  sgn * vTermInf * pow(frac, max(nRz, 0.0) + 1.0)

func evalWoodTurbImpactionVel*(rhoP, dP, rhoF, muF, tauWall: float64): float64 {.inline.} =
  if tauWall <= 1e-30 or rhoF <= 1e-12 or muF <= 1e-12 or dP <= 0.0 or rhoP <= 0.0: return 0.0
  let uStar = sqrt(tauWall / rhoF)
  let tauP = (rhoP * dP * dP) / (18.0 * muF)
  let tauPlus = tauP * (uStar * uStar) * (rhoF / muF)
  let kPlus = min(4.5e-4 * tauPlus * tauPlus, 0.13)
  kPlus * uStar

func evalFlakeWallStickingProb*[T: SomeFloat](
  cfg: FlakeTransportDef[T];
  tauWall, tWall: float64;
): float64 {.inline.} =
  if not cfg.enableRedeposition: return 0.0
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
# Parallel 2-Pass Flake Transport + Wall Re-Deposition Driver (Live ForkJoinPool)
# =============================================================================

func wendlandC2GradOverR(r2, h: float64): float64 {.inline.} =
  let h2 = h * h
  if r2 >= h2 or r2 <= 1e-24: return 0.0
  let r = sqrt(r2)
  let q = r / h
  let omq = 1.0 - q
  let sigma = 21.0 / (2.0 * PI * h * h * h)
  sigma * (20.0 * omq * omq * omq) / (h * h)

func wendlandC2W(r2, h: float64): float64 {.inline.} =
  let h2 = h * h
  if r2 >= h2: return 0.0
  let q = sqrt(r2) / h
  let omq = 1.0 - q
  let omq2 = omq * omq
  (21.0 / (2.0 * PI * h * h * h)) * omq2 * omq2 * (1.0 + 4.0 * q)

type
  FlakeColSim*[T: SomeFloat] = object
    pos*: seq[Vec3[T]]
    vel*: seq[Vec3[T]]
    vol*: seq[T]
    rhoF*, muF*, h*, dx*: float64
    gVec*: Vec3[float64]
    partFv*: seq[T]
    partFvBins*: seq[array[MaxFlakeSizeBins, T]]
    sbPos*: seq[Vec3[T]]
    sbNormal*: seq[Vec3[T]]
    sbArea*: seq[T]
    sbTemp*: seq[T]
    sbTau*: seq[T]
    sbFoulVol*: seq[T]
    ffOff*, ffIdx*: seq[int32]
    sbOff*, sbIdx*: seq[int32]
    # Scratch buffers (zero steady-state allocs)
    vpmX*, vpmY*, vpmZ*: seq[float64]
    scale*: seq[float64]
    wallDepI*: seq[float64]
    newAlpha*: seq[float64]

  FlakePassCtx[T: SomeFloat] = object
    s: ptr FlakeColSim[T]
    cfg: FlakeTransportDef[T]
    binIdx: int
    useBins: bool
    dt, gMag, vTermInf, nRz, rhoP, dP: float64
    gHat: Vec3[float64]

proc flakePass0Worker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr FlakePassCtx[T]](user)
  let s = c.s
  let nBins = clamp(c.cfg.nBins, 1, MaxFlakeSizeBins)
  for i in startI ..< endI:
    var aTot = 0.0
    if c.useBins:
      for k in 0 ..< nBins: aTot += max(float64(s.partFvBins[i][k]), 0.0)
    else:
      aTot = max(float64(s.partFv[i]), 0.0)
    let vScal = evalFlakeDriftVelScalar(c.vTermInf, c.rhoP, s.rhoF, aTot, float64(c.cfg.alphaPack), c.nRz)
    s.vpmX[i] = vScal * c.gHat.x
    s.vpmY[i] = vScal * c.gHat.y
    s.vpmZ[i] = vScal * c.gHat.z

proc flakePass1Worker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr FlakePassCtx[T]](user)
  let s = c.s
  for i in startI ..< endI:
    let ai = if c.useBins: max(float64(s.partFvBins[i][c.binIdx]), 0.0) else: max(float64(s.partFv[i]), 0.0)
    let vi = max(float64(s.vol[i]), 1e-18)
    if ai <= 0.0:
      s.scale[i] = 1.0
      s.wallDepI[i] = 0.0
      continue
    var outFluid = 0.0
    for e in int(s.ffOff[i]) ..< int(s.ffOff[i + 1]):
      let j = int(s.ffIdx[e])
      let dx = float64(s.pos[j].x) - float64(s.pos[i].x)
      let dy = float64(s.pos[j].y) - float64(s.pos[i].y)
      let dz = float64(s.pos[j].z) - float64(s.pos[i].z)
      let r2 = dx*dx + dy*dy + dz*dz
      let wgr = wendlandC2GradOverR(r2, s.h)
      if wgr <= 0.0: continue
      let vx = 0.5 * (s.vpmX[i] + s.vpmX[j])
      let vy = 0.5 * (s.vpmY[i] + s.vpmY[j])
      let vz = 0.5 * (s.vpmZ[i] + s.vpmZ[j])
      let uij = 2.0 * vi * float64(s.vol[j]) * wgr * (vx*dx + vy*dy + vz*dz)
      if uij > 0.0:
        outFluid += uij * ai
    var outWall = 0.0
    if c.cfg.enableRedeposition:
      let nWalls = int(s.sbOff[i + 1]) - int(s.sbOff[i])
      if nWalls > 0:
        var wSum = 0.0
        for e in int(s.sbOff[i]) ..< int(s.sbOff[i + 1]):
          let b = int(s.sbIdx[e])
          let dx = float64(s.sbPos[b].x) - float64(s.pos[i].x)
          let dy = float64(s.sbPos[b].y) - float64(s.pos[i].y)
          let dz = float64(s.sbPos[b].z) - float64(s.pos[i].z)
          wSum += wendlandC2W(dx*dx + dy*dy + dz*dz, s.h)
        if wSum > 1e-30:
          for e in int(s.sbOff[i]) ..< int(s.sbOff[i + 1]):
            let b = int(s.sbIdx[e])
            let dx = float64(s.sbPos[b].x) - float64(s.pos[i].x)
            let dy = float64(s.sbPos[b].y) - float64(s.pos[i].y)
            let dz = float64(s.sbPos[b].z) - float64(s.pos[i].z)
            let w = wendlandC2W(dx*dx + dy*dy + dz*dz, s.h)
            if w <= 0.0: continue
            let vn = -(s.vpmX[i]*float64(s.sbNormal[b].x) + s.vpmY[i]*float64(s.sbNormal[b].y) + s.vpmZ[i]*float64(s.sbNormal[b].z))
            let vTurb = float64(c.cfg.kTurbDep) * evalWoodTurbImpactionVel(c.rhoP, c.dP, s.rhoF, s.muF, float64(s.sbTau[b]))
            let vDep = max(vn, 0.0) + vTurb
            let pStick = evalFlakeWallStickingProb(c.cfg, float64(s.sbTau[b]), float64(s.sbTemp[b]))
            outWall += (w / wSum) * float64(s.sbArea[b]) * vDep * pStick * ai
    # Trap 8: Single UNIFIED flux limiter over fluid-fluid + fluid-wall outflow!
    let outTot = outFluid + outWall
    let capVol = vi * ai
    let sc = if c.dt * outTot > capVol and outTot > 1e-30: capVol / (c.dt * outTot) else: 1.0
    s.scale[i] = sc
    s.wallDepI[i] = c.dt * outWall * sc

proc flakePass2aWorker[T: SomeFloat](startI, endI: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr FlakePassCtx[T]](user)
  let s = c.s
  for i in startI ..< endI:
    let ai = if c.useBins: max(float64(s.partFvBins[i][c.binIdx]), 0.0) else: max(float64(s.partFv[i]), 0.0)
    let vi = max(float64(s.vol[i]), 1e-18)
    var netVol = -s.wallDepI[i]
    for e in int(s.ffOff[i]) ..< int(s.ffOff[i + 1]):
      let j = int(s.ffIdx[e])
      let aj = if c.useBins: max(float64(s.partFvBins[j][c.binIdx]), 0.0) else: max(float64(s.partFv[j]), 0.0)
      let dx = float64(s.pos[j].x) - float64(s.pos[i].x)
      let dy = float64(s.pos[j].y) - float64(s.pos[i].y)
      let dz = float64(s.pos[j].z) - float64(s.pos[i].z)
      let r2 = dx*dx + dy*dy + dz*dz
      let wgr = wendlandC2GradOverR(r2, s.h)
      if wgr <= 0.0: continue
      let vx = 0.5 * (s.vpmX[i] + s.vpmX[j])
      let vy = 0.5 * (s.vpmY[i] + s.vpmY[j])
      let vz = 0.5 * (s.vpmZ[i] + s.vpmZ[j])
      let uij = 2.0 * vi * float64(s.vol[j]) * wgr * (vx*dx + vy*dy + vz*dz)
      if uij > 0.0:
        netVol -= c.dt * uij * ai * s.scale[i]
      elif uij < 0.0:
        netVol += c.dt * (-uij) * aj * s.scale[j]
    s.newAlpha[i] = max(0.0, ai + netVol / vi)

proc stepFlakeCol*[T: SomeFloat](
  s: var FlakeColSim[T];
  cfg: FlakeTransportDef[T];
  dt: float64;
  poolPtr: ptr ForkJoinPool;
) =
  let nf = s.pos.len
  if nf == 0 or not cfg.enabled: return
  let nBins = clamp(cfg.nBins, 1, MaxFlakeSizeBins)
  let useBins = nBins > 1
  if s.vpmX.len != nf:
    s.vpmX.setLen(nf); s.vpmY.setLen(nf); s.vpmZ.setLen(nf)
    s.scale.setLen(nf); s.wallDepI.setLen(nf); s.newAlpha.setLen(nf)
  let gMag = length(s.gVec)
  let gHat = if gMag > 1e-12: s.gVec * (1.0 / gMag) else: vec3(0.0, -1.0, 0.0)
  for k in 0 ..< nBins:
    let bCfg = cfg.bins[k]
    let tr = evalFlakeTerminalSpeed(cfg.dragModel, float64(bCfg.diameter), float64(bCfg.density), float64(bCfg.sphericity), s.rhoF, s.muF, gMag)
    var ctx = FlakePassCtx[T](
      s: addr s, cfg: cfg, binIdx: k, useBins: useBins, dt: dt,
      gMag: gMag, vTermInf: tr.vTerm, nRz: evalRichardsonZakiExp(tr.reP),
      rhoP: float64(bCfg.density), dP: float64(bCfg.diameter), gHat: gHat,
    )
    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 8, flakePass0Worker[T], addr ctx)
      poolPtr[].parallelFor(nf, 8, flakePass1Worker[T], addr ctx)
      poolPtr[].parallelFor(nf, 8, flakePass2aWorker[T], addr ctx)
    else:
      flakePass0Worker[T](0, nf, addr ctx)
      flakePass1Worker[T](0, nf, addr ctx)
      flakePass2aWorker[T](0, nf, addr ctx)
    # Pass 2b: deterministic serial wall scatter (Trap 9)
    if cfg.enableRedeposition:
      for i in 0 ..< nf:
        if s.wallDepI[i] <= 0.0: continue
        var wSum = 0.0
        for e in int(s.sbOff[i]) ..< int(s.sbOff[i + 1]):
          let b = int(s.sbIdx[e])
          let dx = float64(s.sbPos[b].x) - float64(s.pos[i].x)
          let dy = float64(s.sbPos[b].y) - float64(s.pos[i].y)
          let dz = float64(s.sbPos[b].z) - float64(s.pos[i].z)
          wSum += wendlandC2W(dx*dx + dy*dy + dz*dz, s.h)
        if wSum <= 1e-30: continue
        let ai = if useBins: max(float64(s.partFvBins[i][k]), 0.0) else: max(float64(s.partFv[i]), 0.0)
        for e in int(s.sbOff[i]) ..< int(s.sbOff[i + 1]):
          let b = int(s.sbIdx[e])
          let dx = float64(s.sbPos[b].x) - float64(s.pos[i].x)
          let dy = float64(s.sbPos[b].y) - float64(s.pos[i].y)
          let dz = float64(s.sbPos[b].z) - float64(s.pos[i].z)
          let w = wendlandC2W(dx*dx + dy*dy + dz*dz, s.h)
          if w <= 0.0: continue
          let vn = -(s.vpmX[i]*float64(s.sbNormal[b].x) + s.vpmY[i]*float64(s.sbNormal[b].y) + s.vpmZ[i]*float64(s.sbNormal[b].z))
          let vTurb = float64(cfg.kTurbDep) * evalWoodTurbImpactionVel(ctx.rhoP, ctx.dP, s.rhoF, s.muF, float64(s.sbTau[b]))
          let vDep = max(vn, 0.0) + vTurb
          let pStick = evalFlakeWallStickingProb(cfg, float64(s.sbTau[b]), float64(s.sbTemp[b]))
          let dv = dt * (w / wSum) * float64(s.sbArea[b]) * vDep * pStick * ai * s.scale[i]
          s.sbFoulVol[b] = T(float64(s.sbFoulVol[b]) + dv)
    for i in 0 ..< nf:
      if useBins: s.partFvBins[i][k] = T(s.newAlpha[i])
      else: s.partFv[i] = T(s.newAlpha[i])
  if useBins:
    for i in 0 ..< nf:
      var tot = 0.0
      for k in 0 ..< nBins: tot += float64(s.partFvBins[i][k])
      s.partFv[i] = T(tot)

proc buildCol[T: SomeFloat](nx, ny, nz: int; dx, h, floorTau, floorTemp: float64): FlakeColSim[T] =
  result.rhoF = 1000.0; result.muF = 1e-3; result.h = h; result.dx = dx
  result.gVec = vec3(0.0, -9.81, 0.0)
  let vol = dx * dx * dx
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        result.pos.add(vec3(T((float64(ix)+0.5)*dx), T((float64(iy)+0.5)*dx), T((float64(iz)+0.5)*dx)))
        result.vel.add(zeroVec3[T]())
        result.vol.add(T(vol))
        result.partFv.add(T(0))
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      result.sbPos.add(vec3(T((float64(ix)+0.5)*dx), T(0.0), T((float64(iz)+0.5)*dx)))
      result.sbNormal.add(vec3(T(0), T(1), T(0)))
      result.sbArea.add(T(dx * dx))
      result.sbTemp.add(T(floorTemp))
      result.sbTau.add(T(floorTau))
      result.sbFoulVol.add(T(0))
  let nf = result.pos.len; let ns = result.sbPos.len
  let h2 = h * h
  result.ffOff.setLen(nf + 1)
  for i in 0 ..< nf:
    result.ffOff[i] = int32(result.ffIdx.len)
    for j in 0 ..< nf:
      if i == j: continue
      let d = result.pos[j] - result.pos[i]
      if float64(dot(d, d)) < h2: result.ffIdx.add(int32(j))
  result.ffOff[nf] = int32(result.ffIdx.len)
  result.sbOff.setLen(nf + 1)
  for i in 0 ..< nf:
    result.sbOff[i] = int32(result.sbIdx.len)
    for b in 0 ..< ns:
      let d = result.sbPos[b] - result.pos[i]
      if float64(dot(d, d)) < h2: result.sbIdx.add(int32(b))
  result.sbOff[nf] = int32(result.sbIdx.len)

# =============================================================================
# Combined Pre-Flight Verification Suite
# =============================================================================

proc runSuite[T: SomeFloat](label: string): uint64 =
  var h = initStateHasher()

  # --- A1: Paris (1928) analytical absorption limits & peak ---
  let aRigid = evalParisStatAbsorption(1e12, 1.5e6)
  let aFree = evalParisStatAbsorption(1e-12, 1.5e6)
  let aMatch = evalParisStatAbsorption(1.5e6, 1.5e6)
  let aMatchExact = 8.0 * (1.5 - 2.0 * ln(2.0))
  doAssert aRigid < 2e-5 and aFree < 1e-15 and abs(aMatch - aMatchExact) < 1e-14

  # --- A2: Signed-phase Lloyd's Mirror (Trap 1 & 2) + live Welch PSD notch ---
  let fs = 400_000.0
  let dtBin = 1.0 / fs
  let nSamp = 2048
  var pr = initAcousticProbe3D[T](vec3(T(3.0), T(1.0), T(0.0)), dtBin, nSamp)
  let src = vec3(T(0.0), T(1.0), T(0.0))
  let srcImg = vec3(T(0.0), T(-1.0), T(0.0)) # mirror across y=0 free surface (R = -1)
  let rDir = float64(length(vec3(T(3.0), T(1.0), T(0.0)) - src))
  let rRef = float64(length(vec3(T(3.0), T(1.0), T(0.0)) - srcImg))
  let cWater = 1500.0; let zWater = 1.5e6
  let tauDir = [rDir / cWater]; let tauRef = [rRef / cWater]
  let ampDir = [1.0]; let ampRef = [-1.0]; let zArr = [zWater]; let wArr = [1.0]
  depositReflectedMultiBandEvent(pr, rDir, 0.0, 1, tauDir, ampDir, zArr, wArr, 1.0, 10.0, 100.0)
  depositReflectedMultiBandEvent(pr, rRef, 0.0, 1, tauRef, ampRef, zArr, wArr, 1.0, 10.0, 100.0)
  var wav = newSeq[float64](nSamp)
  extractProbeWaveform(pr, 0, nSamp, wav)
  # Check exact destructive comb notch at f_notch = c / (rRef - rDir)
  let fNotch = cWater / (rRef - rDir)
  let fPeak = 0.5 * fNotch
  proc dftMag(sig: openArray[float64]; fHz, dt: float64): float64 =
    var re, im = 0.0
    for n in 0 ..< sig.len:
      let th = 2.0 * PI * fHz * float64(n) * dt
      re += sig[n] * cos(th); im -= sig[n] * sin(th)
    sqrt(re * re + im * im)
  let mPeak = dftMag(wav, fPeak, dtBin)
  let mNotch = dftMag(wav, fNotch, dtBin)
  let combDepthDb = 20.0 * log10(mPeak / max(mNotch, 1e-30))
  let analyticalCombDb = 20.0 * log10((1.0/rDir + 1.0/rRef) / (1.0/rDir - 1.0/rRef))
  doAssert abs(combDepthDb - analyticalCombDb) < 0.15, fmt"Lloyd comb mismatch: {combDepthDb:.3f} vs {analyticalCombDb:.3f}"
  var psdBank = initAcousticBandBank[T](abkOctave, 0, 4, 1000.0)
  var psdScratch = initSpectralPsdScratch(256)
  var psdSum: BandSpectralSummary
  computeProbeWelchPsd(pr, 0, nSamp, wav, psdBank, psdScratch, psdSum)
  let psdParsevalErr = abs(psdSum.msPsdTotal - psdSum.msTimeWeighted) / max(psdSum.msTimeWeighted, 1e-30)
  doAssert psdSum.msTimeWeighted > 0.0 and psdParsevalErr < 1e-12

  # --- A3: Folded vs Unfolded Bubble-Cloud DDA (Trap 4) ---
  let bMin64 = vec3(0.0, 0.0, 0.0); let bMax64 = vec3(4.0, 3.0, 2.0)
  let sImg64 = vec3(mirrorCoord1D(1.0, 0.0, 4.0, 1), 1.5, 1.0) # 1st bounce off x=4 wall -> x=7.0
  let rPos64 = vec3(3.0, 1.5, 1.0)
  let optFolded = evalFoldedPathAtten(sImg64, rPos64, bMin64, bMax64, vec3(3.5, 1.5, 1.0), 0.6, 2.0, 64)
  doAssert optFolded > 1.0, fmt"Folded DDA must intersect interior cloud, got {optFolded}"

  # --- A4: Borish Baffle Occlusion ---
  let baffle = AcousticWallPatch[T](
    center: vec3(T(1.5), T(1.0), T(0.0)),
    normal: vec3(T(1), T(0), T(0)),
    tangentU: vec3(T(0), T(1), T(0)),
    tangentV: vec3(T(0), T(0), T(1)),
    halfU: T(0.5), halfV: T(0.5),
    occluderOnly: true,
  )
  var hitT = 0.0; var hitP: Vec3[T]
  doAssert rayIntersectsQuadPatch(vec3(T(0), T(1), T(0)), vec3(T(3), T(1), T(0)), baffle, hitT, hitP)
  doAssert not rayIntersectsQuadPatch(vec3(T(0), T(2.5), T(0)), vec3(T(3), T(2.5), T(0)), baffle, hitT, hitP)

  # --- A5: Eyring-Norris + DiffuseReverbTank Energy Conservation & ISO 3382-1 Schroeder T20/T30 ---
  var box = ShoeboxEnclosure[T](bMin: vec3(T(0), T(0), T(0)), bMax: vec3(T(4), T(3), T(2.5)))
  for f in 0 ..< 6: box.faces[f] = makeUniformWallMat[T](T(0.20), T(0.30), T(1), 1)
  let met = computeShoeboxReverbMetrics(box, 1, [343.0], [413.0], [0.0])
  let dtTank = 0.001
  var tank = initDiffuseReverbTank(1, [met.gammaDecay[0]], dtTank)
  injectDiffuseEnergy(tank, 0, 100.0)
  var prTank = initAcousticProbe3D[T](vec3(T(2), T(1.5), T(1.25)), dtTank, 1024)
  var eSeries = newSeq[float64](600)
  for k in 0 ..< 600:
    let dE = stepDiffuseTankBin(tank, 0)
    depositDiffuseEnergyBin(prTank, int64(k), 0, dE)
    eSeries[k] = dE
  let tankErr = abs((tank.totalDrained[0] + tank.energy[0]) - tank.totalInjected[0]) / tank.totalInjected[0]
  doAssert tankErr < 1e-14, fmt"Tank energy drift: {tankErr}"
  let sch = computeSchroederMetrics(eSeries, dtTank, 0)
  doAssert sch.valid and sch.r2T20 > 0.99999 and abs(sch.t20 - met.rt60Eyring[0]) / met.rt60Eyring[0] < 0.02

  # --- B1: Haider-Levenspiel Non-Spherical Drag vs Schiller-Naumann & Kynch Flux Peak ---
  let vSph = evalFlakeTerminalSpeed(fdmSchillerNaumann, 200e-6, 1800.0, 1.0, 1000.0, 1e-3, 9.81)
  let vFlake = evalFlakeTerminalSpeed(fdmHaiderLevenspiel, 200e-6, 1800.0, 0.45, 1000.0, 1e-3, 9.81)
  doAssert vFlake.vTerm < vSph.vTerm and vFlake.cd > vSph.cd
  let nRzTest = evalRichardsonZakiExp(vFlake.reP)
  let alphaStar = 0.60 / (nRzTest + 2.0)
  let jPeak = alphaStar * evalFlakeDriftVelScalar(vFlake.vTerm, 1800.0, 1000.0, alphaStar, 0.60, nRzTest)
  let jLeft = (alphaStar * 0.9) * evalFlakeDriftVelScalar(vFlake.vTerm, 1800.0, 1000.0, alphaStar * 0.9, 0.60, nRzTest)
  let jRight = (alphaStar * 1.1) * evalFlakeDriftVelScalar(vFlake.vTerm, 1800.0, 1000.0, alphaStar * 1.1, 0.60, nRzTest)
  doAssert jPeak > jLeft and jPeak > jRight

  # --- B2: Coupled Spallation -> 3-Bin Settling -> Secondary Re-Deposition + S == T1 == T4 == T8 ---
  proc runFlakeSim(nThreads: int): tuple[hash: uint64, relErr: float64, foulSum: float64, coarseBias: float64, minAlpha: float64] =
    var sim = buildCol[T](3, 6, 3, 0.02, 0.042, 0.2, 350.0)
    var cfg = defaultFlakeTransport[T](enabled = true)
    cfg.nBins = 3
    cfg.bins[0] = FlakeSizeBin[T](diameter: T(30e-6),  density: T(1800.0), sphericity: T(0.60), spallFrac: T(0.25))
    cfg.bins[1] = FlakeSizeBin[T](diameter: T(120e-6), density: T(1800.0), sphericity: T(0.50), spallFrac: T(0.50))
    cfg.bins[2] = FlakeSizeBin[T](diameter: T(350e-6), density: T(1800.0), sphericity: T(0.45), spallFrac: T(0.25))
    # Live Slice 36 spallation kernel seeds initial flake volume from a hot high-shear upstream wall patch
    let spCfg = defaultWallSootSpallation[T](enabled = true)
    let spStep = evalWallSootSpallationStep(spCfg, 1e-6, 4e-4, 20.0, 400.0, 0.05)
    doAssert spStep.dvPart > 0.0
    sim.partFvBins.setLen(sim.pos.len)
    # Seed top half with spalled flakes distributed by spallFrac
    var initVol = 0.0
    for i in 0 ..< sim.pos.len:
      if float64(sim.pos[i].y) > 0.06:
        let fvSeed = 0.04
        for k in 0 ..< 3:
          sim.partFvBins[i][k] = T(fvSeed * float64(cfg.bins[k].spallFrac))
        sim.partFv[i] = T(fvSeed)
        initVol += float64(sim.vol[i]) * fvSeed
    var poolObj: ForkJoinPool
    var pPtr: ptr ForkJoinPool = nil
    if nThreads > 0:
      poolObj = initForkJoinPool(nThreads)
      pPtr = addr poolObj
    for _ in 0 ..< 25:
      stepFlakeCol(sim, cfg, 0.02, pPtr)
    if nThreads > 0:
      shutdown(poolObj)
    var endFluidVol = 0.0; var endWallVol = 0.0; var minA = 1e9
    var yFine, wFine, yCoarse, wCoarse = 0.0
    var sh = initStateHasher()
    for i in 0 ..< sim.pos.len:
      let vi = float64(sim.vol[i])
      endFluidVol += vi * float64(sim.partFv[i])
      minA = min(minA, float64(sim.partFv[i]))
      yFine += float64(sim.pos[i].y) * float64(sim.partFvBins[i][0])
      wFine += float64(sim.partFvBins[i][0])
      yCoarse += float64(sim.pos[i].y) * float64(sim.partFvBins[i][2])
      wCoarse += float64(sim.partFvBins[i][2])
      sh.update(sim.partFv[i])
      for k in 0 ..< 3: sh.update(sim.partFvBins[i][k])
    for b in 0 ..< sim.sbFoulVol.len:
      endWallVol += float64(sim.sbFoulVol[b])
      sh.update(sim.sbFoulVol[b])
    let relErr = abs((endFluidVol + endWallVol) - initVol) / initVol
    let coarseBias = (yFine / max(wFine, 1e-30)) - (yCoarse / max(wCoarse, 1e-30))
    (sh.finish(), relErr, endWallVol, coarseBias, minA)

  let rS = runFlakeSim(0)
  let rT1 = runFlakeSim(1)
  let rT4 = runFlakeSim(4)
  let rT8 = runFlakeSim(8)
  doAssert rS.hash == rT1.hash and rS.hash == rT4.hash and rS.hash == rT8.hash, "Parallel determinism S==T1==T4==T8 failed!"
  let tolCons = when T is float32: 2e-6 else: 1e-14
  doAssert rS.relErr < tolCons, fmt"Mass conservation error {rS.relErr} >= {tolCons}"
  doAssert rS.minAlpha >= 0.0 and rS.foulSum > 0.0 and rS.coarseBias > 0.0

  h.update(combDepthDb)
  h.update(met.rt60Eyring[0])
  h.update(sch.t20)
  h.update(vFlake.vTerm)
  h.updateUint64(rS.hash)
  let fin = h.finish()
  echo fmt"[{label}] PASS | Lloyd={combDepthDb:.2f}dB (exact {analyticalCombDb:.2f}dB) | RT60_Eyr={met.rt60Eyring[0]:.4f}s Sch_T20={sch.t20:.4f}s R2={sch.r2T20:.6f} | tankErr={tankErr:.2e} | foldedOpt={optFolded:.3f} | vFlake={vFlake.vTerm*1e3:.3f}mm/s | consErr={rS.relErr:.2e} foulVol={rS.foulSum:.3e} coarseBias={rS.coarseBias*1e3:.3f}mm | S==T1==T4==T8=0x{rS.hash:016x} | suiteHash=0x{fin:016x}"
  fin

let h64 = runSuite[float64]("f64")
let h32 = runSuite[float32]("f32")
echo fmt"SUMMARY f64=0x{h64:016x} f32=0x{h32:016x}"
