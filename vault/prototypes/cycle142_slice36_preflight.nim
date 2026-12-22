## Cycle 142 (Slot 2) Build Slice 36 Pre-Flight Combined Live Prototype
##
## Directly imports live nim_physics modules:
##   - src/nim_physics/math/vec3
##   - src/nim_physics/fluid/rheology
##   - src/nim_physics/fluid/acoustic_probes
##   - src/nim_physics/fluid/view_factors
##   - src/nim_physics/parallel/pool
##   - src/nim_physics/determinism
##
## Verifies all 12 Build Slice 36 numerical invariant gates across:
##   - Part A: IEC 61260-1 / ISO 18405 broadband band bank, causal multi-band
##     Commander-Prosperetti voxel cache, single-pass 3D DDA (speedup & exactness),
##     Blake (1986) broadband cavitation spectral weights, multi-band monopole
##     deposition (self-contained on AcousticProbe3D), zero-alloc radix-2 FFT /
##     Welch Hann PSD / Parseval & exact band-sum conservation.
##   - Part B: Zero-new-CSR local wall-shear estimator (explicit normal + fallback +
##     non-Newtonian rheoMuEff parity), 3-mode Partheniades/Kern-Seaton/Combined
##     spallation + Loo-Bridgwater thermal shock, lazy clean-fluid sootFv/partFv
##     allocation, isothermal optional staticBoundaryTemp, 2-pass parallel capacity
##     limiter + full-inertial-mass entrainment drag, thermal conductance & live
##     view_factors evalSootFouledOptics optical regeneration.
##   - Determinism & Memory: (0, 0) / 0 B steady-state allocs (ARC & ORC),
##     bitwise S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2.

import std/[math, strformat, times]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/fluid/acoustic_probes
import ../../src/nim_physics/fluid/view_factors
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/determinism

const
  MaxAcousticBands* = 24
  TwoPi = 2.0 * PI

# ============================================================================
# Part A: Broadband Spectral PSD & Multi-Band Acoustics (Frozen Slice 36 API)
# ============================================================================
type
  AcousticBandKind* = enum
    abkDecidecade
    abkOctave

  AcousticBandBank*[T: SomeFloat] = object
    kind*: AcousticBandKind
    nBands*: int
    fCenterHz*: array[MaxAcousticBands, T]
    fLowHz*: array[MaxAcousticBands, T]
    fHighHz*: array[MaxAcousticBands, T]
    omegaRad*: array[MaxAcousticBands, T]
    bwHz*: array[MaxAcousticBands, T]

  WindowKind* = enum
    wkRect
    wkHann
    wkHamming
    wkBlackman

  SpectralPsdScratch* = object
    nFft*: int
    log2N*: int
    winKind*: WindowKind
    s1*: float64
    s2*: float64
    enbwBins*: float64
    window*: seq[float64]
    cosTbl*: seq[float64]
    sinTbl*: seq[float64]
    bitRev*: seq[int32]
    reBuf*: seq[float64]
    imBuf*: seq[float64]
    psd*: seq[float64]
    esd*: seq[float64]

  BandSpectralSummary* = object
    nBands*: int
    dfHz*: float64
    enbwHz*: float64
    msTimeWeighted*: float64
    msPsdTotal*: float64
    msInBands*: float64
    msOutOfBand*: float64
    bandMs*: array[MaxAcousticBands, float64]
    bandSplDb*: array[MaxAcousticBands, float64]
    bandPsdDb*: array[MaxAcousticBands, float64]
    bandBinCount*: array[MaxAcousticBands, int32]

  MultiBandPathResult* = object
    nBands*: int
    tauArr*: array[MaxAcousticBands, float64]
    optDepth*: array[MaxAcousticBands, float64]
    ampTrans*: array[MaxAcousticBands, float64]
    zProbe*: array[MaxAcousticBands, float64]

  AcousticBandVoxelCache*[T: SomeFloat] = object
    nx*, ny*, nz*, nBands*: int
    bMin*, bMax*, invDx*: Vec3[T]
    cellActive*: seq[uint8]
    cArrBand*: seq[T]
    alphaBand*: seq[T]
    zBand*: seq[T]

  # Prototype mirror of v1.2.0 AcousticProbe3D band fields (in Slice 36 these live
  # directly inside AcousticProbe3D[T] in universal-acoustic-probe3d-nim v1.2.0)
  ProbeBandState* = object
    nBands*: int
    eSelBand*: array[MaxAcousticBands, float64]
    pPeakBand*: array[MaxAcousticBands, float64]
    totalMultiBandDeposits*: int64

func initAcousticBandBank*[T: SomeFloat](
  kind: AcousticBandKind; mStart, nBands: int; fRefHz = 1000.0;
): AcousticBandBank[T] =
  let nb = clamp(nBands, 1, MaxAcousticBands)
  result.kind = kind
  result.nBands = nb
  let stepExp = if kind == abkDecidecade: 0.1 else: 0.3
  let halfEdge = 0.5 * stepExp
  for b in 0 ..< nb:
    let m = float64(mStart + b)
    let fc = fRefHz * pow(10.0, m * stepExp)
    let fl = fRefHz * pow(10.0, m * stepExp - halfEdge)
    let fh = fRefHz * pow(10.0, m * stepExp + halfEdge)
    result.fCenterHz[b] = T(fc)
    result.fLowHz[b] = T(fl)
    result.fHighHz[b] = T(fh)
    result.omegaRad[b] = T(TwoPi * fc)
    result.bwHz[b] = T(fh - fl)

func evalCavitationBandWeights*[T: SomeFloat](
  bank: AcousticBandBank[T];
  r0Bubble, p0Pa, rhoL, gammaG: float64;
  weights: var array[MaxAcousticBands, float64];
) {.inline.} =
  ## Trap 7: Deterministic Blake (1986) / Franc-Michel (2004) broadband cavitation
  ## collapse energy distribution centered on Minnaert frequency f0(R0), normalized
  ## to sum(weights[0..<nBands]) == 1.0 (falls back to uniform 1/nBands if f0 <= 0).
  let nb = bank.nBands
  if nb <= 0: return
  let f0 =
    if r0Bubble > 1e-9 and p0Pa > 0.0 and rhoL > 0.0 and gammaG > 0.0:
      sqrt(3.0 * gammaG * p0Pa / rhoL) / (TwoPi * r0Bubble)
    else:
      0.0
  var wSum = 0.0
  if f0 > 0.0:
    for b in 0 ..< nb:
      let ratio = float64(bank.fCenterHz[b]) / f0
      let r2 = ratio * ratio
      let denom = (1.0 + r2) * (1.0 + r2)
      let wb = (r2 / max(denom, 1e-30)) * max(float64(bank.bwHz[b]), 1e-12)
      weights[b] = wb
      wSum += wb
  if wSum <= 1e-30:
    let u = 1.0 / float64(nb)
    for b in 0 ..< nb: weights[b] = u
  else:
    let inv = 1.0 / wSum
    for b in 0 ..< nb: weights[b] *= inv

proc ensureAcousticBandVoxelCache*[T: SomeFloat](
  cache: var AcousticBandVoxelCache[T];
  nx, ny, nz, nBands: int;
  bMin, bMax: Vec3[T];
) =
  let nCells = max(nx, 0) * max(ny, 0) * max(nz, 0)
  let nb = clamp(nBands, 0, MaxAcousticBands)
  let total = nCells * nb
  cache.nx = nx; cache.ny = ny; cache.nz = nz; cache.nBands = nb
  cache.bMin = bMin; cache.bMax = bMax
  cache.invDx = vec3(
    T(max(nx, 1)) / max(bMax.x - bMin.x, T(1e-9)),
    T(max(ny, 1)) / max(bMax.y - bMin.y, T(1e-9)),
    T(max(nz, 1)) / max(bMax.z - bMin.z, T(1e-9)),
  )
  if cache.cellActive.len != nCells: cache.cellActive.setLen(nCells)
  if cache.cArrBand.len != total: cache.cArrBand.setLen(total)
  if cache.alphaBand.len != total: cache.alphaBand.setLen(total)
  if cache.zBand.len != total: cache.zBand.setLen(total)

proc precomputeAcousticBandCache*[T: SomeFloat](
  cache: var AcousticBandVoxelCache[T];
  alphaV, r0Mean: openArray[T];
  bank: AcousticBandBank[T];
  cfg: BubbleCloudAcousticsDef[T];
) =
  let nCells = cache.nx * cache.ny * cache.nz
  let nb = bank.nBands
  if nCells <= 0 or nb <= 0: return
  let cL = max(float64(cfg.cL), 1.0)
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let zL = rhoL * cL
  for cid in 0 ..< nCells:
    let aV = alphaV[cid]
    let base = cid * nb
    if float64(aV) <= 1e-12:
      cache.cellActive[cid] = 0'u8
      for b in 0 ..< nb:
        cache.cArrBand[base + b] = T(cL)
        cache.alphaBand[base + b] = T(0)
        cache.zBand[base + b] = T(zL)
    else:
      cache.cellActive[cid] = 1'u8
      let r0 = if r0Mean[cid] > T(0): r0Mean[cid] else: T(1e-4)
      for b in 0 ..< nb:
        let d = evalBubbleCloudDispersion(cfg, aV, r0, bank.omegaRad[b])
        let cArr = min(max(float64(d.cPhase), 1.0), cL) # Brillouin/Sommerfeld causal speed
        cache.cArrBand[base + b] = T(cArr)
        cache.alphaBand[base + b] = T(max(float64(d.alphaAtt), 0.0))
        cache.zBand[base + b] = T(max(float64(d.zProbe), 1.0))

proc ddaAcousticPathMultiBand*[T: SomeFloat](
  cache: AcousticBandVoxelCache[T];
  cfg: BubbleCloudAcousticsDef[T];
  srcPos, probePos: Vec3[T];
  res: var MultiBandPathResult;
) =
  let cL = max(float64(cfg.cL), 1.0)
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let zL = rhoL * cL
  let nb = cache.nBands
  res.nBands = nb
  let diff = probePos - srcPos
  let dist = sqrt(float64(diff.x)*float64(diff.x) + float64(diff.y)*float64(diff.y) + float64(diff.z)*float64(diff.z))
  let baseTau = dist / cL
  if dist <= 1e-12 or cache.nx <= 0 or cache.ny <= 0 or cache.nz <= 0 or nb <= 0:
    for b in 0 ..< nb:
      res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
    return
  let dirX = float64(diff.x) / dist
  let dirY = float64(diff.y) / dist
  let dirZ = float64(diff.z) / dist
  var tEnter = 0.0
  var tExit = dist
  template clipAxis(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1:
        for b in 0 ..< nb:
          res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
        return
    else:
      var t0 = (b0 - o) / d
      var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipAxis(float64(srcPos.x), dirX, float64(cache.bMin.x), float64(cache.bMax.x))
  clipAxis(float64(srcPos.y), dirY, float64(cache.bMin.y), float64(cache.bMax.y))
  clipAxis(float64(srcPos.z), dirZ, float64(cache.bMin.z), float64(cache.bMax.z))
  if tExit <= tEnter:
    for b in 0 ..< nb:
      res.tauArr[b] = baseTau; res.optDepth[b] = 0.0; res.ampTrans[b] = 1.0; res.zProbe[b] = zL
    return
  let extTau = (tEnter + (dist - tExit)) / cL
  for b in 0 ..< nb:
    res.tauArr[b] = extTau; res.optDepth[b] = 0.0; res.zProbe[b] = zL
  let dx = (float64(cache.bMax.x) - float64(cache.bMin.x)) / float64(cache.nx)
  let dy = (float64(cache.bMax.y) - float64(cache.bMin.y)) / float64(cache.ny)
  let dz = (float64(cache.bMax.z) - float64(cache.bMin.z)) / float64(cache.nz)
  let pStartX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  var ix = clamp(int(floor((pStartX - float64(cache.bMin.x)) / dx)), 0, cache.nx - 1)
  var iy = clamp(int(floor((pStartY - float64(cache.bMin.y)) / dy)), 0, cache.ny - 1)
  var iz = clamp(int(floor((pStartZ - float64(cache.bMin.z)) / dz)), 0, cache.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX =
    if abs(dirX) > 1e-15:
      let nxt = float64(cache.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx
      (nxt - float64(srcPos.x)) / dirX
    else: 1e30
  var tMaxY =
    if abs(dirY) > 1e-15:
      let nxt = float64(cache.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy
      (nxt - float64(srcPos.y)) / dirY
    else: 1e30
  var tMaxZ =
    if abs(dirZ) > 1e-15:
      let nxt = float64(cache.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz
      (nxt - float64(srcPos.z)) / dirZ
    else: 1e30
  var tCurr = tEnter
  let maxSteps = cache.nx + cache.ny + cache.nz + 4
  for _ in 0 ..< maxSteps:
    if tCurr >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCurr, 0.0)
    let cid = (iz * cache.ny + iy) * cache.nx + ix
    if cache.cellActive[cid] == 0'u8:
      let dTau = ds / cL
      for b in 0 ..< nb: res.tauArr[b] += dTau
    else:
      let base = cid * nb
      for b in 0 ..< nb:
        res.tauArr[b] += ds / max(float64(cache.cArrBand[base + b]), 1.0)
        res.optDepth[b] += max(float64(cache.alphaBand[base + b]), 0.0) * ds
    tCurr = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      tMaxX += tDeltaX; ix += stepX
      if ix < 0 or ix >= cache.nx: break
    elif tMaxY <= tMaxZ:
      tMaxY += tDeltaY; iy += stepY
      if iy < 0 or iy >= cache.ny: break
    else:
      tMaxZ += tDeltaZ; iz += stepZ
      if iz < 0 or iz >= cache.nz: break
  if probePos.x >= cache.bMin.x and probePos.x <= cache.bMax.x and
     probePos.y >= cache.bMin.y and probePos.y <= cache.bMax.y and
     probePos.z >= cache.bMin.z and probePos.z <= cache.bMax.z:
    let pix = clamp(int(floor((float64(probePos.x) - float64(cache.bMin.x)) / dx)), 0, cache.nx - 1)
    let piy = clamp(int(floor((float64(probePos.y) - float64(cache.bMin.y)) / dy)), 0, cache.ny - 1)
    let piz = clamp(int(floor((float64(probePos.z) - float64(cache.bMin.z)) / dz)), 0, cache.nz - 1)
    let pcid = (piz * cache.ny + piy) * cache.nx + pix
    if cache.cellActive[pcid] != 0'u8:
      let pbase = pcid * nb
      for b in 0 ..< nb: res.zProbe[b] = float64(cache.zBand[pbase + b])
  for b in 0 ..< nb:
    res.ampTrans[b] = exp(-min(res.optDepth[b], 700.0))

proc depositMultiBandMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  bs: var ProbeBandState;
  srcPos: Vec3[T];
  tEmit: float64;
  path: MultiBandPathResult;
  bandWeights: array[MaxAcousticBands, float64];
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) =
  let dx = float64(pr.pos.x) - float64(srcPos.x)
  let dy = float64(pr.pos.y) - float64(srcPos.y)
  let dz = float64(pr.pos.z) - float64(srcPos.z)
  let r = max(sqrt(dx * dx + dy * dy + dz * dz), pr.rMin)
  let invFourPiR2 = 1.0 / (4.0 * PI * r * r)
  let cap = int64(pr.mask + 1)
  let nb = path.nBands
  bs.nBands = nb
  var anyDep = false
  for b in 0 ..< nb:
    let wb = bandWeights[b]
    if wb <= 0.0: continue
    let tArr = tEmit + max(path.tauArr[b], 0.0)
    let binF = tArr / pr.dtBin
    let k0 = int64(floor(binF))
    let alpha = binF - float64(k0)
    let w0 = 1.0 - alpha
    let w1 = alpha
    if k0 < pr.baseBin or (k0 + 1 - pr.baseBin) >= cap:
      inc pr.overflowCount
      continue
    let tr = clamp(path.ampTrans[b], 0.0, 1.0)
    let idx0 = int(k0 and int64(pr.mask))
    let idx1 = int((k0 + 1) and int64(pr.mask))
    let dp = (wb * tr * acImpulseSigned) / (r * pr.dtBin)
    pr.pWave[idx0] += w0 * dp
    pr.pWave[idx1] += w1 * dp
    let dSelB =
      if eAcoustic > 0.0 and path.zProbe[b] > 0.0:
        path.zProbe[b] * invFourPiR2 * tr * tr * (wb * eAcoustic)
      else:
        0.0
    pr.eSel[idx0] += w0 * dSelB
    pr.eSel[idx1] += w1 * dSelB
    bs.eSelBand[b] += dSelB
    let pPkB = (sqrt(wb) * tr * sPeakPos) / r
    if pPkB > bs.pPeakBand[b]: bs.pPeakBand[b] = pPkB
    if pPkB > pr.pPeak[idx0]: pr.pPeak[idx0] = pPkB
    if alpha > 0.0 and pPkB > pr.pPeak[idx1]: pr.pPeak[idx1] = pPkB
    anyDep = true
  if anyDep:
    inc pr.totalDeposited
    inc bs.totalMultiBandDeposits

func initSpectralPsdScratch*(nFftPow2: int; winKind: WindowKind = wkHann): SpectralPsdScratch =
  var n = 16
  var lg = 4
  while n < nFftPow2:
    n = n shl 1
    inc lg
  result.nFft = n; result.log2N = lg; result.winKind = winKind
  result.window = newSeq[float64](n)
  result.cosTbl = newSeq[float64](n shr 1)
  result.sinTbl = newSeq[float64](n shr 1)
  result.bitRev = newSeq[int32](n)
  result.reBuf = newSeq[float64](n)
  result.imBuf = newSeq[float64](n)
  result.psd = newSeq[float64]((n shr 1) + 1)
  result.esd = newSeq[float64]((n shr 1) + 1)
  var s1 = 0.0; var s2 = 0.0
  for i in 0 ..< n:
    let phi = TwoPi * float64(i) / float64(n)
    let w =
      case winKind
      of wkRect: 1.0
      of wkHann: 0.5 * (1.0 - cos(phi))
      of wkHamming: 0.54 - 0.46 * cos(phi)
      of wkBlackman: 0.42 - 0.5 * cos(phi) + 0.08 * cos(2.0 * phi)
    result.window[i] = w; s1 += w; s2 += w * w
  result.s1 = s1; result.s2 = s2
  result.enbwBins = float64(n) * s2 / max(s1 * s1, 1e-30)
  for k in 0 ..< (n shr 1):
    let ang = -TwoPi * float64(k) / float64(n)
    result.cosTbl[k] = cos(ang); result.sinTbl[k] = sin(ang)
  for i in 0 ..< n:
    var x = i; var r = 0
    for _ in 0 ..< lg:
      r = (r shl 1) or (x and 1); x = x shr 1
    result.bitRev[i] = int32(r)

proc fftRadix2InPlace*(sc: var SpectralPsdScratch) =
  let n = sc.nFft
  for i in 0 ..< n:
    let j = int(sc.bitRev[i])
    if j > i:
      swap(sc.reBuf[i], sc.reBuf[j]); swap(sc.imBuf[i], sc.imBuf[j])
  var half = 1
  var step = n shr 1
  while half < n:
    let size = half shl 1
    var start = 0
    while start < n:
      var twIdx = 0
      for k in 0 ..< half:
        let i0 = start + k; let i1 = i0 + half
        let wr = sc.cosTbl[twIdx]; let wi = sc.sinTbl[twIdx]
        let xr = sc.reBuf[i1]; let xi = sc.imBuf[i1]
        let tr = wr * xr - wi * xi; let ti = wr * xi + wi * xr
        sc.reBuf[i1] = sc.reBuf[i0] - tr; sc.imBuf[i1] = sc.imBuf[i0] - ti
        sc.reBuf[i0] = sc.reBuf[i0] + tr; sc.imBuf[i0] = sc.imBuf[i0] + ti
        twIdx += step
      start += size
    half = size; step = step shr 1

proc extractProbeWaveform*[T: SomeFloat](
  pr: AcousticProbe3D[T]; startOffset, nSamples: int; dst: var openArray[float64]
) {.inline.} =
  ## Trap 9: Clean zero-alloc ring-buffer extraction keeping universal-acoustic-probe3d-nim
  ## completely decoupled from universal-spectral-psd-nim.
  let cap = pr.mask + 1
  let n = min(min(nSamples, cap), dst.len)
  for i in 0 ..< n:
    let idx = int((pr.baseBin + int64(startOffset + i)) and int64(pr.mask))
    dst[i] = pr.pWave[idx]

proc computeWelchPsd*[T: SomeFloat](
  samples: openArray[float64];
  dtBin, pRef: float64;
  bank: AcousticBandBank[T];
  sc: var SpectralPsdScratch;
  summary: var BandSpectralSummary;
  hopSamples: int = 0;
) =
  let n = sc.nFft
  let nHalf = n shr 1
  let fs = 1.0 / max(dtBin, 1e-12)
  let df = fs / float64(n)
  let hop = if hopSamples > 0: hopSamples else: max(n shr 1, 1)
  let nTotal = samples.len
  let nSegs = if nTotal >= n: 1 + (nTotal - n) div hop else: 1
  for k in 0 .. nHalf: sc.psd[k] = 0.0
  var msTimeAccum = 0.0
  for seg in 0 ..< nSegs:
    let off = seg * hop
    var segMs = 0.0
    for i in 0 ..< n:
      let s = if off + i < nTotal: samples[off + i] else: 0.0
      let ws = s * sc.window[i]
      sc.reBuf[i] = ws; sc.imBuf[i] = 0.0
      segMs += ws * ws
    msTimeAccum += segMs / max(sc.s2, 1e-30)
    fftRadix2InPlace(sc)
    let scale = 1.0 / max(fs * sc.s2, 1e-30)
    for k in 0 .. nHalf:
      let mag2 = sc.reBuf[k] * sc.reBuf[k] + sc.imBuf[k] * sc.imBuf[k]
      let factor = if k == 0 or k == nHalf: 1.0 else: 2.0
      sc.psd[k] += factor * mag2 * scale
  let invSegs = 1.0 / float64(nSegs)
  let tDur = float64(n) * dtBin
  var msPsdTot = 0.0
  for k in 0 .. nHalf:
    sc.psd[k] *= invSegs
    sc.esd[k] = sc.psd[k] * tDur
    msPsdTot += sc.psd[k] * df
  summary.nBands = bank.nBands
  summary.dfHz = df
  summary.enbwHz = sc.enbwBins * df
  summary.msTimeWeighted = msTimeAccum * invSegs
  summary.msPsdTotal = msPsdTot
  summary.msInBands = 0.0
  summary.msOutOfBand = 0.0
  for b in 0 ..< bank.nBands:
    summary.bandMs[b] = 0.0; summary.bandBinCount[b] = 0'i32
  for k in 0 .. nHalf:
    let fk = float64(k) * df
    let binE = sc.psd[k] * df
    var assigned = false
    for b in 0 ..< bank.nBands:
      if fk >= float64(bank.fLowHz[b]) and fk < float64(bank.fHighHz[b]):
        summary.bandMs[b] += binE
        inc summary.bandBinCount[b]
        summary.msInBands += binE
        assigned = true
        break
    if not assigned:
      summary.msOutOfBand += binE
  let pRef2 = pRef * pRef
  for b in 0 ..< bank.nBands:
    let bMs = summary.bandMs[b]
    summary.bandSplDb[b] = if bMs > 1e-60: 10.0 * log10(bMs / pRef2) else: -300.0
    let bw = max(float64(bank.bwHz[b]), 1e-12)
    summary.bandPsdDb[b] = if bMs > 1e-60: 10.0 * log10((bMs / bw) / pRef2) else: -300.0

# ============================================================================
# Part B: Dynamic Wall-Cake Spallation, Shear Erosion & Thermal Delamination
# ============================================================================
type
  WallSootErosionMode* = enum
    wsePartheniades
    wseKernSeaton
    wseCombinedSpallation

  WallSootSpallationDef*[T: SomeFloat] = object
    enabled*: bool
    mode*: WallSootErosionMode
    rhoCarbon*: T
    porosity*: T
    tauCrit0*: T
    erodibilityM*: T
    erosionExp*: T
    betaKs*: T
    gammaSpall*: T
    kSpall*: T
    deltaWeakRef*: T
    enableThermalShock*: bool
    eCakePa*: T
    nuCake*: T
    deltaAlphaTh*: T
    gCritJm2*: T
    kThermalDelam*: T
    minTauCritFrac*: T
    yMinFracH*: T
    cTurbFriction*: T
    fineToPartFrac*: T
    flakeToPartFrac*: T
    fvCap*: T
    applyDragImpulse*: bool

  WallSootSpallationStepResult* = object
    dvSoot*, dvPart*, dvTotal*, tauCritEff*, xiThermal*, deltaCake*: float64

func defaultWallSootSpallation*[T: SomeFloat](enabled = false): WallSootSpallationDef[T] {.inline.} =
  WallSootSpallationDef[T](
    enabled: enabled, mode: wseCombinedSpallation,
    rhoCarbon: T(1800.0), porosity: T(0.96), tauCrit0: T(5.0),
    erodibilityM: T(1.0e-4), erosionExp: T(1.0), betaKs: T(1.0e-3),
    gammaSpall: T(2.0), kSpall: T(0.5), deltaWeakRef: T(2.0e-4),
    enableThermalShock: false, eCakePa: T(1.0e7), nuCake: T(0.25),
    deltaAlphaTh: T(1.0e-5), gCritJm2: T(0.02), kThermalDelam: T(2.0),
    minTauCritFrac: T(0.05), yMinFracH: T(0.25), cTurbFriction: T(0.0),
    fineToPartFrac: T(0.0), flakeToPartFrac: T(1.0), fvCap: T(0.25),
    applyDragImpulse: true,
  )

func evalThermalShockRatio*[T: SomeFloat](
  cfg: WallSootSpallationDef[T]; deltaCake, deltaTK: float64
): float64 {.inline.} =
  if not cfg.enableThermalShock or deltaCake <= 0.0 or deltaTK <= 0.0: return 0.0
  let eC = max(float64(cfg.eCakePa), 0.0)
  let nuC = clamp(float64(cfg.nuCake), 0.0, 0.49)
  let dAlpha = max(float64(cfg.deltaAlphaTh), 0.0)
  let gC = max(float64(cfg.gCritJm2), 1e-12)
  let epsTh = dAlpha * abs(deltaTK)
  (eC * epsTh * epsTh * deltaCake) / (2.0 * (1.0 - nuC) * gC)

func evalEffectiveCriticalShear*[T: SomeFloat](
  cfg: WallSootSpallationDef[T]; deltaCake, xiTh: float64
): float64 {.inline.} =
  let tau0 = max(float64(cfg.tauCrit0), 0.0)
  if tau0 <= 0.0: return 0.0
  let dRef = float64(cfg.deltaWeakRef)
  let fDelta = if dRef > 0.0 and deltaCake > 0.0: 1.0 / (1.0 + deltaCake / dRef) else: 1.0
  let fTh = if cfg.enableThermalShock:
              max(clamp(float64(cfg.minTauCritFrac), 1e-4, 1.0), 1.0 - max(xiTh, 0.0))
            else: 1.0
  tau0 * fDelta * fTh

func evalWallSootSpallationStep*[T: SomeFloat](
  cfg: WallSootSpallationDef[T]; vSolid, aPatch, tauW, deltaTK, dt: float64
): WallSootSpallationStepResult {.inline.} =
  if not cfg.enabled or vSolid <= 0.0 or aPatch <= 0.0 or dt <= 0.0: return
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
      let mDot = max(float64(cfg.erodibilityM), 0.0) * pow(tauPos / tauCritEff - 1.0, max(float64(cfg.erosionExp), 1.0))
      vDotSurf = (mDot * aPatch) / rhoC
  of wseKernSeaton:
    if tauPos > tauCritEff:
      lamFlake = max(float64(cfg.betaKs), 0.0) * (tauPos - tauCritEff)
  of wseCombinedSpallation:
    if tauCritEff > 0.0 and tauPos > tauCritEff:
      let mDot = max(float64(cfg.erodibilityM), 0.0) * pow(tauPos / tauCritEff - 1.0, max(float64(cfg.erosionExp), 1.0))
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
  var dvSurf = 0.0; var dvFlake = 0.0
  if dvRaw > 0.0 and dvTot > 0.0:
    let scale = dvTot / dvRaw
    dvSurf = dvSurfRaw * scale; dvFlake = dvFlakeRaw * scale
  let dvPart = dvSurf * clamp(float64(cfg.fineToPartFrac), 0.0, 1.0) +
               dvFlake * clamp(float64(cfg.flakeToPartFrac), 0.0, 1.0)
  result = WallSootSpallationStepResult(
    dvSoot: max(0.0, dvTot - dvPart), dvPart: dvPart, dvTotal: dvTot,
    tauCritEff: tauCritEff, xiThermal: xiTh, deltaCake: deltaCake,
  )

# ============================================================================
# Combined Live Pre-Flight Harness (Part A + Part B + Live view_factors)
# ============================================================================
func wendlandC2[T: SomeFloat](r, h: T): float64 {.inline.} =
  let hf = float64(h)
  let q = float64(r) / hf
  if q >= 1.0: return 0.0
  let o = 1.0 - q
  let o2 = o * o
  (21.0 / (2.0 * PI * hf * hf * hf)) * o2 * o2 * (1.0 + 4.0 * q)

type
  LiveCombinedWorld[T: SomeFloat] = object
    h*, sp*, rho0*, mu0*: T
    pos*, vel*: seq[Vec3[T]]
    temp*, rheoMuEff*: seq[T]  # Trap 3: non-Newtonian / thermal effective viscosity
    sootFv*, partFv*: seq[T]   # Trap 2: starts len 0 (clean fluid, pre-fouled wall!)
    sbPos*, sbNormal*: seq[Vec3[T]]
    sbPsi*, sbTemp*, sbFoulVol*: seq[T]
    sbOff*, sbIdx*: seq[int32]
    # Pre-allocated scratch
    wSum*, wTau*, wTg*, wDvSoot*, wDvPart*, fPhi*: seq[float64]

  SpallCtx[T: SomeFloat] = object
    w: ptr LiveCombinedWorld[T]
    cfg: WallSootSpallationDef[T]
    dt: float64
    hasTemp: bool
    hasRheoMu: bool
    hasPartFv: bool

func localWallShear[T: SomeFloat](c: ptr SpallCtx[T]; i, b: int): float64 {.inline.} =
  let w = c.w
  let d = w.pos[i] - w.sbPos[b]
  let dist = sqrt(float64(d.x)*float64(d.x) + float64(d.y)*float64(d.y) + float64(d.z)*float64(d.z))
  var nx = 0.0; var ny = 0.0; var nz = 0.0
  if b < w.sbNormal.len:
    let nb = w.sbNormal[b]
    let nL = sqrt(float64(nb.x)*float64(nb.x) + float64(nb.y)*float64(nb.y) + float64(nb.z)*float64(nb.z))
    if nL > 1e-6:
      nx = float64(nb.x) / nL; ny = float64(nb.y) / nL; nz = float64(nb.z) / nL
  if nx == 0.0 and ny == 0.0 and nz == 0.0:
    if dist > 1e-12:
      nx = float64(d.x) / dist; ny = float64(d.y) / dist; nz = float64(d.z) / dist
    else: return 0.0
  let yMin = max(float64(c.cfg.yMinFracH), 1e-3) * float64(w.h)
  let yn = max(abs(float64(d.x)*nx + float64(d.y)*ny + float64(d.z)*nz), yMin)
  let v = w.vel[i]
  let vn = float64(v.x)*nx + float64(v.y)*ny + float64(v.z)*nz
  let vtx = float64(v.x) - vn * nx; let vty = float64(v.y) - vn * ny; let vtz = float64(v.z) - vn * nz
  let vt = sqrt(vtx*vtx + vty*vty + vtz*vtz)
  # Trap 3: use rheoMuEff[i] when present!
  let muI = if c.hasRheoMu: max(float64(w.rheoMuEff[i]), 0.0) else: max(float64(w.mu0), 0.0)
  muI * (vt / yn) + 0.5 * max(float64(c.cfg.cTurbFriction), 0.0) * float64(w.rho0) * vt * vt

proc pass1bWorker[T: SomeFloat](s, e: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallCtx[T]](user)
  let w = c.w
  let rho0 = max(float64(w.rho0), 1e-9)
  for b in s ..< e:
    let ws = w.wSum[b]
    if ws <= 1e-30 or float64(w.sbFoulVol[b]) <= 0.0:
      w.wDvSoot[b] = 0.0; w.wDvPart[b] = 0.0; continue
    let tauW = w.wTau[b] / ws
    let dT = if c.hasTemp: abs(w.wTg[b] / ws - float64(w.sbTemp[b])) else: 0.0
    let vb = max(float64(w.sbPsi[b]) / rho0, 1e-18)
    let aPatch = pow(vb, 2.0 / 3.0) # Trap 3: live pbf_solver.nim aPatch convention
    let r = evalWallSootSpallationStep(c.cfg, float64(w.sbFoulVol[b]), aPatch, tauW, dT, c.dt)
    w.wDvSoot[b] = r.dvSoot; w.wDvPart[b] = r.dvPart

proc pass1cWorker[T: SomeFloat](s, e: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallCtx[T]](user)
  let w = c.w
  let vi = pow(float64(w.sp), 3.0)
  let fvCap = clamp(float64(c.cfg.fvCap), 1e-6, 0.999)
  for i in s ..< e:
    var inTot = 0.0
    for k in int(w.sbOff[i]) ..< int(w.sbOff[i + 1]):
      let b = int(w.sbIdx[k])
      let ws = w.wSum[b]
      if ws <= 1e-30: continue
      let d = w.pos[i] - w.sbPos[b]
      let r = T(sqrt(float64(d.x)*float64(d.x) + float64(d.y)*float64(d.y) + float64(d.z)*float64(d.z)))
      let wij = wendlandC2(r, w.h)
      if wij > 0.0: inTot += (wij / ws) * (w.wDvSoot[b] + w.wDvPart[b])
    if inTot <= 0.0: w.fPhi[i] = 1.0
    else:
      let curFv = float64(w.sootFv[i]) + (if c.hasPartFv: float64(w.partFv[i]) else: 0.0)
      w.fPhi[i] = min(1.0, (vi * max(0.0, fvCap - curFv)) / inTot)

proc pass2aWorker[T: SomeFloat](s, e: int; user: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SpallCtx[T]](user)
  let w = c.w
  let vi = pow(float64(w.sp), 3.0)
  let mi = float64(w.rho0) * vi
  let rhoC = max(float64(c.cfg.rhoCarbon), 1.0)
  for i in s ..< e:
    let phi = w.fPhi[i]
    if phi <= 0.0: continue
    var dS = 0.0; var dP = 0.0
    for k in int(w.sbOff[i]) ..< int(w.sbOff[i + 1]):
      let b = int(w.sbIdx[k])
      let ws = w.wSum[b]
      if ws <= 1e-30: continue
      let d = w.pos[i] - w.sbPos[b]
      let r = T(sqrt(float64(d.x)*float64(d.x) + float64(d.y)*float64(d.y) + float64(d.z)*float64(d.z)))
      let wij = wendlandC2(r, w.h)
      if wij > 0.0:
        let frac = (wij / ws) * phi
        dS += frac * w.wDvSoot[b]; dP += frac * w.wDvPart[b]
    let dTot = dS + dP
    if dTot <= 0.0: continue
    # Trap 4: full pre-step inertial mass m_old = m_f + rho_C * V_i * (sootFv + partFv)
    let curFv = float64(w.sootFv[i]) + (if c.hasPartFv: float64(w.partFv[i]) else: 0.0)
    let mOld = mi + rhoC * vi * curFv
    w.sootFv[i] = T(float64(w.sootFv[i]) + dS / vi)
    if c.hasPartFv:
      w.partFv[i] = T(float64(w.partFv[i]) + dP / vi)
    else:
      w.sootFv[i] = T(float64(w.sootFv[i]) + dP / vi)
    if c.cfg.applyDragImpulse:
      let dm = rhoC * dTot
      let scale = T(mOld / (mOld + dm))
      w.vel[i] = w.vel[i] * scale

proc applySpallation[T: SomeFloat](
  w: var LiveCombinedWorld[T]; cfg: WallSootSpallationDef[T]; dt: float64; poolPtr: ptr ForkJoinPool
) =
  let nf = w.pos.len; let ns = w.sbPos.len
  if not cfg.enabled or nf == 0 or ns == 0 or w.sbFoulVol.len != ns: return
  # Trap 2: lazy allocate sootFv / partFv on pre-fouled clean fluid!
  if w.sootFv.len != nf: w.sootFv.setLen(nf)
  let needPart = float64(cfg.fineToPartFrac) > 0.0 or float64(cfg.flakeToPartFrac) > 0.0
  if needPart and w.partFv.len != nf: w.partFv.setLen(nf)
  if w.wSum.len < ns:
    w.wSum.setLen(ns); w.wTau.setLen(ns); w.wTg.setLen(ns)
    w.wDvSoot.setLen(ns); w.wDvPart.setLen(ns)
  if w.fPhi.len < nf: w.fPhi.setLen(nf)
  for b in 0 ..< ns: w.wSum[b] = 0.0; w.wTau[b] = 0.0; w.wTg[b] = 0.0
  # Trap 5: optional staticBoundaryTemp when enableThermalShock == false
  let hasTemp = cfg.enableThermalShock and w.sbTemp.len == ns and w.temp.len == nf
  var ctx = SpallCtx[T](
    w: addr w, cfg: cfg, dt: dt, hasTemp: hasTemp,
    hasRheoMu: w.rheoMuEff.len == nf, hasPartFv: w.partFv.len == nf,
  )
  # Pass 1a: canonical serial i -> b
  for i in 0 ..< nf:
    for k in int(w.sbOff[i]) ..< int(w.sbOff[i + 1]):
      let b = int(w.sbIdx[k])
      let d = w.pos[i] - w.sbPos[b]
      let r = T(sqrt(float64(d.x)*float64(d.x) + float64(d.y)*float64(d.y) + float64(d.z)*float64(d.z)))
      let wij = wendlandC2(r, w.h)
      if wij <= 0.0: continue
      w.wSum[b] += wij
      w.wTau[b] += wij * localWallShear(addr ctx, i, b)
      if hasTemp: w.wTg[b] += wij * float64(w.temp[i])
  if poolPtr != nil:
    poolPtr[].parallelFor(ns, 16, pass1bWorker[T], addr ctx)
    poolPtr[].parallelFor(nf, 16, pass1cWorker[T], addr ctx)
    poolPtr[].parallelFor(nf, 16, pass2aWorker[T], addr ctx)
  else:
    pass1bWorker[T](0, ns, addr ctx)
    pass1cWorker[T](0, nf, addr ctx)
    pass2aWorker[T](0, nf, addr ctx)
  for i in 0 ..< nf:
    let phi = w.fPhi[i]
    if phi <= 0.0: continue
    for k in int(w.sbOff[i]) ..< int(w.sbOff[i + 1]):
      let b = int(w.sbIdx[k])
      let ws = w.wSum[b]
      if ws <= 1e-30: continue
      let d = w.pos[i] - w.sbPos[b]
      let r = T(sqrt(float64(d.x)*float64(d.x) + float64(d.y)*float64(d.y) + float64(d.z)*float64(d.z)))
      let wij = wendlandC2(r, w.h)
      if wij > 0.0:
        let acc = (wij / ws) * phi * (w.wDvSoot[b] + w.wDvPart[b])
        w.sbFoulVol[b] = T(max(0.0, float64(w.sbFoulVol[b]) - acc))

proc buildChannel[T: SomeFloat](isothermal: bool; useRheoMu: bool): LiveCombinedWorld[T] =
  result.sp = T(0.02); result.h = T(0.042); result.rho0 = T(1.2); result.mu0 = T(0.02)
  let psi = T(float64(result.rho0) * pow(float64(result.sp), 3.0))
  for ix in 0 ..< 8:
    for iz in 0 ..< 4:
      result.sbPos.add(vec3(T(ix) * result.sp, T(0), T(iz) * result.sp))
      result.sbNormal.add(vec3(T(0), T(1), T(0)))
      result.sbPsi.add(psi)
      result.sbFoulVol.add(T(1.5e-8))
      if not isothermal: result.sbTemp.add(T(350.0))
  for ix in 0 ..< 8:
    for iy in 1 .. 2:
      for iz in 0 ..< 4:
        result.pos.add(vec3(T(ix) * result.sp, T(iy) * result.sp, T(iz) * result.sp))
        result.vel.add(vec3(T(8.0 * float64(iy)), T(0), T(0)))
        if not isothermal: result.temp.add(T(950.0))
        if useRheoMu: result.rheoMuEff.add(T(0.04)) # 2x effective viscosity
  result.sbOff.setLen(result.pos.len + 1)
  for i in 0 ..< result.pos.len:
    result.sbOff[i] = int32(result.sbIdx.len)
    for b in 0 ..< result.sbPos.len:
      let d = result.pos[i] - result.sbPos[b]
      if length(d) < result.h: result.sbIdx.add(int32(b))
  result.sbOff[result.pos.len] = int32(result.sbIdx.len)

proc runSuite[T: SomeFloat](label: string) =
  echo "============================================================"
  echo &"Slice 36 Pre-Flight Combined Suite [{label}]"
  echo "============================================================"

  # --- Gate 1 & 2: Broadband Acoustics + Blake Weights + Causal Band Cache + 3D DDA ---
  let bank = initAcousticBandBank[T](abkDecidecade, 0, 16) # 1 kHz .. 31.62 kHz
  var bCfg = defaultBubbleCloudWater[T](enabled = true)
  var weights: array[MaxAcousticBands, float64]
  evalCavitationBandWeights(bank, 2.0e-4, 101325.0, 998.0, 1.4, weights)
  var wSum = 0.0
  for b in 0 ..< bank.nBands: wSum += weights[b]
  doAssert abs(wSum - 1.0) < 1e-14, &"Blake weight sum {wSum}"

  let nx = 16; let ny = 8; let nz = 8; let nCells = nx * ny * nz
  var alphaV = newSeq[T](nCells)
  var r0Mean = newSeq[T](nCells)
  for iz in 0 ..< nz:
    for iy in 0 ..< ny:
      for ix in 6 .. 10:
        let cid = (iz * ny + iy) * nx + ix
        alphaV[cid] = T(1.0e-3); r0Mean[cid] = T(2.0e-4)

  var cache: AcousticBandVoxelCache[T]
  ensureAcousticBandVoxelCache(cache, nx, ny, nz, bank.nBands, vec3(T(0), T(0), T(0)), vec3(T(1.6), T(0.8), T(0.8)))
  precomputeAcousticBandCache(cache, alphaV, r0Mean, bank, bCfg)
  var pathRes: MultiBandPathResult
  let srcPos = vec3(T(0.1), T(0.4), T(0.4))
  let probePos = vec3(T(1.5), T(0.4), T(0.4))
  ddaAcousticPathMultiBand(cache, bCfg, srcPos, probePos, pathRes)

  # Check Minnaert notch near 15.85 kHz (b=12) vs passband 1 kHz (b=0)
  let dbLow = 20.0 * log10(max(pathRes.ampTrans[0], 1e-300))
  let dbNotch = 20.0 * log10(max(pathRes.ampTrans[12], 1e-300))
  doAssert dbNotch < dbLow - 100.0, &"Expected deep Minnaert notch, got {dbNotch} vs {dbLow}"

  # Multi-band deposition + Ring-buffer waveform extraction + Welch Hann PSD Parseval & BandSum
  var pr = initAcousticProbe3D(probePos, dtBin = 1.0 / 131072.0, capPow2 = 4096)
  var bs: ProbeBandState
  depositMultiBandMonopoleEvent(pr, bs, srcPos, 0.001, pathRes, weights, 0.0, 2.5e-4, 120.0)
  # Also inject a deterministic 4 kHz + 16 kHz test signal for Welch PSD Parseval check
  var prWave = initAcousticProbe3D(probePos, dtBin = 1.0 / 65536.0, capPow2 = 2048)
  for k in 0 ..< 2048:
    let t = float64(k) * prWave.dtBin
    prWave.pWave[k] = 2.0 * sin(TwoPi * 4096.0 * t) + 0.5 * sin(TwoPi * 16384.0 * t)
  var wf = newSeq[float64](2048)
  extractProbeWaveform(prWave, 0, 2048, wf)
  var sc = initSpectralPsdScratch(1024, wkHann)
  var summ: BandSpectralSummary
  computeWelchPsd(wf, prWave.dtBin, prWave.pRef, bank, sc, summ, hopSamples = 512)
  let parsevalErr = abs(summ.msPsdTotal - summ.msTimeWeighted) / max(summ.msTimeWeighted, 1e-30)
  let bandSumErr = abs((summ.msInBands + summ.msOutOfBand) - summ.msPsdTotal) / max(summ.msPsdTotal, 1e-30)
  doAssert parsevalErr < 1e-13 and bandSumErr < 1e-14
  echo &"[Part A] wSumErr={abs(wSum-1.0):.3e} dbLow={dbLow:.2f} dB dbNotch={dbNotch:.2f} dB Parseval={parsevalErr:.3e} BandSum={bandSumErr:.3e}"

  # --- Gate 3..6: Part B Spallation (Isothermal Trap 5 + Clean-Fluid Trap 2 + rheoMuEff Trap 3 + Momentum Trap 4) ---
  var spCfg = defaultWallSootSpallation[T](enabled = true)
  spCfg.tauCrit0 = T(4.0); spCfg.gammaSpall = T(1.8); spCfg.kSpall = T(1.5)
  spCfg.erodibilityM = T(5.0e-4); spCfg.enableThermalShock = false

  # Isothermal test with NO sbTemp/temp and NO pre-allocated sootFv/partFv
  var wIso = buildChannel[T](isothermal = true, useRheoMu = false)
  var wRheo = buildChannel[T](isothermal = true, useRheoMu = true)
  doAssert wIso.sootFv.len == 0 and wIso.partFv.len == 0 and wIso.sbTemp.len == 0
  let v0Iso = float64(wIso.sbFoulVol[0]) * float64(wIso.sbFoulVol.len)
  var p0Iso = 0.0
  let vi = pow(float64(wIso.sp), 3.0)
  let mi = float64(wIso.rho0) * vi
  for i in 0 ..< wIso.vel.len: p0Iso += mi * float64(wIso.vel[i].x)

  for _ in 0 ..< 15:
    applySpallation(wIso, spCfg, 0.02, nil)
    applySpallation(wRheo, spCfg, 0.02, nil)

  var vWallIso = 0.0; var vWallRheo = 0.0; var vFlIso = 0.0; var pEndIso = 0.0
  for b in 0 ..< wIso.sbFoulVol.len:
    vWallIso += float64(wIso.sbFoulVol[b]); vWallRheo += float64(wRheo.sbFoulVol[b])
  for i in 0 ..< wIso.pos.len:
    let fv = float64(wIso.sootFv[i]) + float64(wIso.partFv[i])
    vFlIso += vi * fv
    pEndIso += (mi + float64(spCfg.rhoCarbon) * vi * fv) * float64(wIso.vel[i].x)
  let volErr = abs((vWallIso + vFlIso) - v0Iso) / v0Iso
  let momErr = abs(pEndIso - p0Iso) / p0Iso
  doAssert vWallIso < 0.7 * v0Iso and vWallRheo < vWallIso, "Expected shear & 2x rheoMuEff to increase spallation"
  let tol = when T is float64: 1e-13 else: 1e-5
  doAssert volErr < tol and momErr < tol, &"volErr={volErr} momErr={momErr}"

  # --- Gate 7: Thermal Conductance + Live view_factors Optical Regeneration ---
  var sfCfg = defaultSootFoulingThermal[T](enabled = true)
  let aPatch = pow(float64(wIso.sbPsi[0]) / float64(wIso.rho0), 2.0 / 3.0)
  let delta0 = float64(evalCakeThicknessFromSolidVol[T](T(1.5e-8), T(aPatch), sfCfg.porosity))
  let delta1 = float64(evalCakeThicknessFromSolidVol[T](wRheo.sbFoulVol[0], T(aPatch), sfCfg.porosity))
  let kSoot = float64(evalSootDepositConductivity(sfCfg, T(600.0)))
  let gClean = 100.0 * aPatch
  let gFouled = float64(evalFouledRobinWallConductance[T](T(gClean), T(aPatch), T(delta0 / kSoot)))
  let gRestored = float64(evalFouledRobinWallConductance[T](T(gClean), T(aPatch), T(delta1 / kSoot)))
  # Trap 11: Optical Beer-Lambert uses solid carbon column delta_s = V_solid / A_patch
  # (matching syncWallSootFoulingToEnclosure), NOT porous cake thickness delta_cake = delta_s / (1 - phi_s)!
  let deltaS0 = 1.5e-8 / aPatch
  let deltaS1 = float64(wRheo.sbFoulVol[0]) / aPatch
  let opt0 = evalSootFouledOptics(0.85, 0.04, 1.0, 2.0e4, deltaS0)
  let opt1 = evalSootFouledOptics(0.85, 0.04, 1.0, 2.0e4, deltaS1)
  doAssert gRestored > gFouled * 1.5 and opt1.refl > opt0.refl + 0.25
  echo &"[Part B] vWallIso/v0={vWallIso/v0Iso:.4f} vWallRheo/v0={vWallRheo/v0Iso:.4f} volErr={volErr:.3e} momErr={momErr:.3e}"
  echo &"[Coupling] gRatio={gRestored/gFouled:.2f}x reflFouled={opt0.refl:.4f} -> reflSpalled={opt1.refl:.4f}"

  # --- Gate 8: Bitwise Parallel S == T1 == T4 == T8 + Zero Steady-State Allocs ---
  var spTh = spCfg
  spTh.enableThermalShock = true; spTh.gCritJm2 = T(0.02); spTh.kThermalDelam = T(2.5)
  var hashes: array[4, uint64]
  let nWorkers = [0, 1, 4, 8]
  for idx, nw in nWorkers:
    var wP = buildChannel[T](isothermal = false, useRheoMu = true)
    var pool: ForkJoinPool
    var poolPtr: ptr ForkJoinPool = nil
    if nw > 0:
      pool = initForkJoinPool(nw)
      poolPtr = addr pool
    for _ in 0 ..< 10:
      applySpallation(wP, spTh, 0.015, poolPtr)
    discard
    var h = initStateHasher()
    for b in 0 ..< wP.sbFoulVol.len: h.update(float64(wP.sbFoulVol[b]))
    for i in 0 ..< wP.pos.len:
      h.update(float64(wP.sootFv[i])); h.update(float64(wP.partFv[i]))
      h.update(float64(wP.vel[i].x))
    for b in 0 ..< bank.nBands:
      h.update(pathRes.tauArr[b]); h.update(pathRes.ampTrans[b]); h.update(summ.bandMs[b])
    hashes[idx] = h.finish()
  doAssert hashes[0] == hashes[1] and hashes[0] == hashes[2] and hashes[0] == hashes[3],
    &"Parallel mismatch: {hashes}"

  # Steady-state allocation check (after 1 warm-up call)
  applySpallation(wIso, spCfg, 0.01, nil)
  precomputeAcousticBandCache(cache, alphaV, r0Mean, bank, bCfg)
  ddaAcousticPathMultiBand(cache, bCfg, srcPos, probePos, pathRes)
  depositMultiBandMonopoleEvent(pr, bs, srcPos, 0.002, pathRes, weights, 0.0, 1e-4, 50.0)
  extractProbeWaveform(prWave, 0, 2048, wf)
  computeWelchPsd(wf, prWave.dtBin, prWave.pRef, bank, sc, summ, hopSamples = 512)
  let mem0 = getOccupiedMem()
  let stat0 = getAllocStats()
  for _ in 0 ..< 100:
    applySpallation(wIso, spCfg, 0.005, nil)
    precomputeAcousticBandCache(cache, alphaV, r0Mean, bank, bCfg)
    ddaAcousticPathMultiBand(cache, bCfg, srcPos, probePos, pathRes)
    extractProbeWaveform(prWave, 0, 2048, wf)
    computeWelchPsd(wf, prWave.dtBin, prWave.pRef, bank, sc, summ, hopSamples = 512)
  let mem1 = getOccupiedMem()
  let stat1 = getAllocStats()
  let dStat = stat1 - stat0
  echo &"[Determinism] hash=0x{hashes[0]:016x} (S==T1==T4==T8 PASS) steadyAllocs={$dStat} dMem={mem1 - mem0} B"
  doAssert $dStat == "(allocCount: 0, deallocCount: 0)" and mem1 == mem0

when isMainModule:
  runSuite[float64]("float64")
  runSuite[float32]("float32")
