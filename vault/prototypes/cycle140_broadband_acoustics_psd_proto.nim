## Cycle 140 (Slot 0) Live Verification Prototype:
## Multi-Frequency Broadband Acoustic Attenuation & Spectral Hydrophone PSD
##
## Imports live nim_physics modules:
##   - src/nim_physics/math/vec3
##   - src/nim_physics/fluid/rheology (evalBubbleCloudDispersion, BubbleCloudAcousticsDef)
##   - src/nim_physics/fluid/acoustic_probes (AcousticProbe3D, depositMonopoleEvent, depositAttenuatedMonopoleEvent)
##   - src/nim_physics/determinism (StateHasher)

import std/[math, strformat, times]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/fluid/acoustic_probes
import ../../src/nim_physics/determinism

const
  MaxAcousticBands* = 24
  TwoPi = 2.0 * PI

type
  AcousticBandKind* = enum
    abkDecidecade   ## ISO 18405:2017 / IEC 61260-1 base-10 1/3-octave (10 bands/decade)
    abkOctave       ## IEC 61260-1 base-10 octave (G = 10^(3/10))

  AcousticBandBank*[T: SomeFloat] = object
    kind*: AcousticBandKind
    nBands*: int
    fCenterHz*: array[MaxAcousticBands, T]
    fLowHz*: array[MaxAcousticBands, T]
    fHighHz*: array[MaxAcousticBands, T]
    omegaRad*: array[MaxAcousticBands, T]
    bwHz*: array[MaxAcousticBands, T]

  MultiBandAcousticGrid*[T: SomeFloat] = object
    nx*, ny*, nz*: int
    bMin*, bMax*, invDx*: Vec3[T]
    alphaV*: seq[T]
    r0Mean*: seq[T]
    weightSum*: seq[T]
    cellActive*: seq[uint8]
    bands*: AcousticBandBank[T]
    # Flat SoA indexed by cid * nBands + b (contiguous over b for DDA cache locality)
    cArrBand*: seq[T]      ## Causal arrival speed min(c_ph, c_L) [m/s]
    alphaBand*: seq[T]     ## Amplitude attenuation alpha_b [Np/m]
    zBand*: seq[T]         ## Local acoustic impedance rho_m * c_ph [Pa*s/m]

  MultiBandPathResult* = object
    nBands*: int
    tauArr*: array[MaxAcousticBands, float64]
    optDepth*: array[MaxAcousticBands, float64]
    ampTrans*: array[MaxAcousticBands, float64]
    zProbe*: array[MaxAcousticBands, float64]

  MultiBandProbeExt* = object
    nBands*: int
    eSelBand*: array[MaxAcousticBands, float64]
    pPeakBand*: array[MaxAcousticBands, float64]
    totalMultiBandDeposits*: int64

  WindowKind* = enum
    wkRect
    wkHann

  SpectralPsdScratch* = object
    nFft*: int
    log2N*: int
    winKind*: WindowKind
    s1*: float64           ## sum(w[n])
    s2*: float64           ## sum(w[n]^2)
    enbwBins*: float64     ## N * S2 / S1^2
    window*: seq[float64]
    cosTbl*: seq[float64]  ## Precomputed twiddle cos(-2*pi*k/N), len N/2
    sinTbl*: seq[float64]  ## Precomputed twiddle sin(-2*pi*k/N), len N/2
    bitRev*: seq[int32]    ## Precomputed bit-reversal indices, len N
    reBuf*: seq[float64]   ## In-place FFT real scratch, len N
    imBuf*: seq[float64]   ## In-place FFT imag scratch, len N
    psd*: seq[float64]     ## One-sided PSD G_pp[k] [Pa^2/Hz], len N/2 + 1
    esd*: seq[float64]     ## One-sided ESD E_pp[k] [Pa^2*s/Hz], len N/2 + 1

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

# ---------------------------------------------------------------------------
# 1. ISO 18405:2017 / IEC 61260-1:2014 Band Bank Construction
# ---------------------------------------------------------------------------
func initAcousticBandBank*[T: SomeFloat](
  kind: AcousticBandKind;
  mStart, nBands: int;
  fRefHz = 1000.0;
): AcousticBandBank[T] =
  let nb = clamp(nBands, 1, MaxAcousticBands)
  result.kind = kind
  result.nBands = nb
  let stepExp = if kind == abkDecidecade: 0.1 else: 0.3
  let halfEdge = 0.5 * stepExp
  for b in 0 ..< nb:
    let m = float64(mStart + b)
    let fc = fRefHz * pow(10.0, m * stepExp)
    let flo = fc * pow(10.0, -halfEdge)
    let fhi = fc * pow(10.0, halfEdge)
    result.fCenterHz[b] = T(fc)
    result.fLowHz[b] = T(flo)
    result.fHighHz[b] = T(fhi)
    result.omegaRad[b] = T(TwoPi * fc)
    result.bwHz[b] = T(fhi - flo)

func buildCavitationSourceWeights*[T: SomeFloat](
  bank: AcousticBandBank[T];
  fCharHz: float64;
): array[MaxAcousticBands, float64] =
  ## Rayleigh-Plesset / Blake broadband cavitation collapse spectral shape:
  ## S(f) ~ (f/f_c)^2 / (1 + (f/f_c)^2)^2 integrated over band width bwHz,
  ## normalized so sum_b w_b = 1.
  let fc = max(fCharHz, 1.0)
  var total = 0.0
  for b in 0 ..< bank.nBands:
    let r = float64(bank.fCenterHz[b]) / fc
    let r2 = r * r
    let dens = r2 / ((1.0 + r2) * (1.0 + r2))
    let w = dens * float64(bank.bwHz[b])
    result[b] = w
    total += w
  if total > 0.0:
    for b in 0 ..< bank.nBands:
      result[b] /= total
  else:
    let invN = 1.0 / float64(max(bank.nBands, 1))
    for b in 0 ..< bank.nBands:
      result[b] = invN

# ---------------------------------------------------------------------------
# 2. Multi-Band AcousticVoxelGrid[T] & Single-Pass 3D Amanatides-Woo DDA
# ---------------------------------------------------------------------------
func initMultiBandAcousticGrid*[T: SomeFloat](
  nx, ny, nz: int;
  bMin, bMax: Vec3[T];
  bands: AcousticBandBank[T];
): MultiBandAcousticGrid[T] =
  let nCells = max(nx, 0) * max(ny, 0) * max(nz, 0)
  let nb = clamp(bands.nBands, 1, MaxAcousticBands)
  let invDx = vec3(
    T(max(nx, 1)) / max(bMax.x - bMin.x, T(1e-9)),
    T(max(ny, 1)) / max(bMax.y - bMin.y, T(1e-9)),
    T(max(nz, 1)) / max(bMax.z - bMin.z, T(1e-9)),
  )
  MultiBandAcousticGrid[T](
    nx: nx, ny: ny, nz: nz,
    bMin: bMin, bMax: bMax, invDx: invDx,
    alphaV: newSeq[T](nCells),
    r0Mean: newSeq[T](nCells),
    weightSum: newSeq[T](nCells),
    cellActive: newSeq[uint8](nCells),
    bands: bands,
    cArrBand: newSeq[T](nCells * nb),
    alphaBand: newSeq[T](nCells * nb),
    zBand: newSeq[T](nCells * nb),
  )

proc precomputeAcousticGridBands*[T: SomeFloat](
  g: var MultiBandAcousticGrid[T];
  cfg: BubbleCloudAcousticsDef[T];
) =
  ## Zero-allocation per-step precomputation of (cArr, alpha, zProbe) for
  ## occupied voxels across all nBands. Pure-liquid voxels are flagged inactive.
  let nCells = g.nx * g.ny * g.nz
  let nb = g.bands.nBands
  let cL = max(float64(cfg.cL), 1.0)
  for cid in 0 ..< nCells:
    let aV = g.alphaV[cid]
    if aV <= T(0):
      g.cellActive[cid] = 0'u8
      continue
    g.cellActive[cid] = 1'u8
    let r0C = if g.r0Mean[cid] > T(0): g.r0Mean[cid] else: T(1e-4)
    let baseIdx = cid * nb
    for b in 0 ..< nb:
      let disp = evalBubbleCloudDispersion(cfg, aV, r0C, g.bands.omegaRad[b])
      # Causal arrival speed clamp: c_arr = min(c_ph, c_L) prevents superluminal
      # anomalous-dispersion arrivals inside the Minnaert stop-band.
      let cArr = min(max(float64(disp.cPhase), 1.0), cL)
      g.cArrBand[baseIdx + b] = T(cArr)
      g.alphaBand[baseIdx + b] = disp.alphaAtt
      g.zBand[baseIdx + b] = disp.zProbe

proc ddaAcousticPathMultiBand*[T: SomeFloat](
  g: MultiBandAcousticGrid[T];
  cfg: BubbleCloudAcousticsDef[T];
  srcPos, probePos: Vec3[T];
  res: var MultiBandPathResult;
) =
  ## Single-pass zero-allocation 3D Amanatides-Woo DDA accumulating per-band
  ## causal travel time tauArr[b] and optical depth optDepth[b] simultaneously.
  let nb = g.bands.nBands
  res.nBands = nb
  let cL = max(float64(cfg.cL), 1.0)
  let rhoL = max(float64(cfg.rhoL), 1.0)
  let zPure = rhoL * cL
  let diff = probePos - srcPos
  let dist = sqrt(
    float64(diff.x) * float64(diff.x) +
    float64(diff.y) * float64(diff.y) +
    float64(diff.z) * float64(diff.z)
  )
  template fillPureLiquid() =
    let tauPure = dist / cL
    for b in 0 ..< nb:
      res.tauArr[b] = tauPure
      res.optDepth[b] = 0.0
      res.ampTrans[b] = 1.0
      res.zProbe[b] = zPure
    return

  if dist <= 1e-12 or g.nx <= 0 or g.ny <= 0 or g.nz <= 0 or g.alphaV.len != g.nx * g.ny * g.nz:
    fillPureLiquid()

  let dirX = float64(diff.x) / dist
  let dirY = float64(diff.y) / dist
  let dirZ = float64(diff.z) / dist
  var tEnter = 0.0
  var tExit = dist
  template clipAxis(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1:
        fillPureLiquid()
    else:
      var t0 = (b0 - o) / d
      var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipAxis(float64(srcPos.x), dirX, float64(g.bMin.x), float64(g.bMax.x))
  clipAxis(float64(srcPos.y), dirY, float64(g.bMin.y), float64(g.bMax.y))
  clipAxis(float64(srcPos.z), dirZ, float64(g.bMin.z), float64(g.bMax.z))
  if tExit <= tEnter:
    fillPureLiquid()

  var tauLiquid = (tEnter + (dist - tExit)) / cL
  for b in 0 ..< nb:
    res.tauArr[b] = 0.0
    res.optDepth[b] = 0.0

  let pStartX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  let dx = (float64(g.bMax.x) - float64(g.bMin.x)) / float64(g.nx)
  let dy = (float64(g.bMax.y) - float64(g.bMin.y)) / float64(g.ny)
  let dz = (float64(g.bMax.z) - float64(g.bMin.z)) / float64(g.nz)
  var ix = clamp(int(floor((pStartX - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
  var iy = clamp(int(floor((pStartY - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
  var iz = clamp(int(floor((pStartZ - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX =
    if abs(dirX) > 1e-15:
      let nextB = float64(g.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx
      (nextB - float64(srcPos.x)) / dirX
    else: 1e30
  var tMaxY =
    if abs(dirY) > 1e-15:
      let nextB = float64(g.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy
      (nextB - float64(srcPos.y)) / dirY
    else: 1e30
  var tMaxZ =
    if abs(dirZ) > 1e-15:
      let nextB = float64(g.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz
      (nextB - float64(srcPos.z)) / dirZ
    else: 1e30

  var tCur = tEnter
  let maxSteps = g.nx + g.ny + g.nz + 4
  for _ in 0 ..< maxSteps:
    if tCur >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCur, 0.0)
    if ds > 0.0:
      let cid = (iz * g.ny + iy) * g.nx + ix
      if g.cellActive[cid] != 0'u8:
        let baseIdx = cid * nb
        for b in 0 ..< nb:
          res.tauArr[b] += ds / float64(g.cArrBand[baseIdx + b])
          res.optDepth[b] += float64(g.alphaBand[baseIdx + b]) * ds
      else:
        tauLiquid += ds / cL
    tCur = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break

  # Probe voxel local impedance lookup
  var probeActiveCid = -1
  let px = float64(probePos.x); let py = float64(probePos.y); let pz = float64(probePos.z)
  if px >= float64(g.bMin.x) and px <= float64(g.bMax.x) and
     py >= float64(g.bMin.y) and py <= float64(g.bMax.y) and
     pz >= float64(g.bMin.z) and pz <= float64(g.bMax.z):
    let pix = clamp(int(floor((px - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
    let piy = clamp(int(floor((py - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
    let piz = clamp(int(floor((pz - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
    let pcid = (piz * g.ny + piy) * g.nx + pix
    if g.cellActive[pcid] != 0'u8:
      probeActiveCid = pcid

  for b in 0 ..< nb:
    res.tauArr[b] += tauLiquid
    # Clamp optical depth to [0, 700] to avoid exp underflow/subnormals in f64
    let od = clamp(res.optDepth[b], 0.0, 700.0)
    res.ampTrans[b] = exp(-od)
    res.zProbe[b] =
      if probeActiveCid >= 0: float64(g.zBand[probeActiveCid * nb + b])
      else: zPure

# Reference single-band Slice-35 DDA for timing comparison
func ddaSingleBandRef[T: SomeFloat](
  g: MultiBandAcousticGrid[T];
  cfg: BubbleCloudAcousticsDef[T];
  srcPos, probePos: Vec3[T];
  omega: T;
): tuple[tauEff, ampTrans: float64] =
  let cL = max(float64(cfg.cL), 1.0)
  let diff = probePos - srcPos
  let dist = sqrt(float64(diff.x)*float64(diff.x) + float64(diff.y)*float64(diff.y) + float64(diff.z)*float64(diff.z))
  let dirX = float64(diff.x) / dist
  let dirY = float64(diff.y) / dist
  let dirZ = float64(diff.z) / dist
  var tEnter = 0.0
  var tExit = dist
  template clipA(o, d, b0, b1: float64) =
    if abs(d) < 1e-15:
      if o < b0 or o > b1: return (dist / cL, 1.0)
    else:
      var t0 = (b0 - o) / d; var t1 = (b1 - o) / d
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
  clipA(float64(srcPos.x), dirX, float64(g.bMin.x), float64(g.bMax.x))
  clipA(float64(srcPos.y), dirY, float64(g.bMin.y), float64(g.bMax.y))
  clipA(float64(srcPos.z), dirZ, float64(g.bMin.z), float64(g.bMax.z))
  if tExit <= tEnter: return (dist / cL, 1.0)
  var tauEff = (tEnter + (dist - tExit)) / cL
  var tauAtt = 0.0
  let pStartX = float64(srcPos.x) + dirX * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartY = float64(srcPos.y) + dirY * (tEnter + 1e-9 * (tExit - tEnter))
  let pStartZ = float64(srcPos.z) + dirZ * (tEnter + 1e-9 * (tExit - tEnter))
  let dx = (float64(g.bMax.x) - float64(g.bMin.x)) / float64(g.nx)
  let dy = (float64(g.bMax.y) - float64(g.bMin.y)) / float64(g.ny)
  let dz = (float64(g.bMax.z) - float64(g.bMin.z)) / float64(g.nz)
  var ix = clamp(int(floor((pStartX - float64(g.bMin.x)) / dx)), 0, g.nx - 1)
  var iy = clamp(int(floor((pStartY - float64(g.bMin.y)) / dy)), 0, g.ny - 1)
  var iz = clamp(int(floor((pStartZ - float64(g.bMin.z)) / dz)), 0, g.nz - 1)
  let stepX = if dirX >= 0.0: 1 else: -1
  let stepY = if dirY >= 0.0: 1 else: -1
  let stepZ = if dirZ >= 0.0: 1 else: -1
  let tDeltaX = if abs(dirX) > 1e-15: dx / abs(dirX) else: 1e30
  let tDeltaY = if abs(dirY) > 1e-15: dy / abs(dirY) else: 1e30
  let tDeltaZ = if abs(dirZ) > 1e-15: dz / abs(dirZ) else: 1e30
  var tMaxX = if abs(dirX) > 1e-15: (float64(g.bMin.x) + float64(if stepX > 0: ix + 1 else: ix) * dx - float64(srcPos.x)) / dirX else: 1e30
  var tMaxY = if abs(dirY) > 1e-15: (float64(g.bMin.y) + float64(if stepY > 0: iy + 1 else: iy) * dy - float64(srcPos.y)) / dirY else: 1e30
  var tMaxZ = if abs(dirZ) > 1e-15: (float64(g.bMin.z) + float64(if stepZ > 0: iz + 1 else: iz) * dz - float64(srcPos.z)) / dirZ else: 1e30
  var tCur = tEnter
  for _ in 0 ..< (g.nx + g.ny + g.nz + 4):
    if tCur >= tExit - 1e-12: break
    let tNext = min(min(tMaxX, tMaxY), min(tMaxZ, tExit))
    let ds = max(tNext - tCur, 0.0)
    if ds > 0.0:
      let cid = (iz * g.ny + iy) * g.nx + ix
      if g.alphaV[cid] > T(0):
        let disp = evalBubbleCloudDispersion(cfg, g.alphaV[cid], g.r0Mean[cid], omega)
        tauEff += ds / min(max(float64(disp.cPhase), 1.0), cL)
        tauAtt += float64(disp.alphaAtt) * ds
      else:
        tauEff += ds / cL
    tCur = tNext
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX; if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY; if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ; if iz < 0 or iz >= g.nz: break
  (tauEff, exp(-clamp(tauAtt, 0.0, 700.0)))

# ---------------------------------------------------------------------------
# 3. Multi-Band Monopole Deposition into AcousticProbe3D[T]
# ---------------------------------------------------------------------------
proc depositMultiBandMonopoleEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  ext: var MultiBandProbeExt;
  srcPos: Vec3[T];
  tEmit: float64;
  path: MultiBandPathResult;
  bandWeights: array[MaxAcousticBands, float64];
  acImpulseSigned, eAcoustic, sPeakPos: float64;
) =
  ## Deposits a broadband cavitation monopole event across path.nBands frequency
  ## bands into AcousticProbe3D[T] + MultiBandProbeExt with zero allocations:
  ##   - Per-band retarded-time hat-kernel deposition into pWave & eSel
  ##   - Exact per-band SEL accumulation into ext.eSelBand[b]
  ##   - Reduces identically to depositMonopoleEvent when all ampTrans[b] = 1
  ##     and tauArr[b] = r / c_L.
  let dx = float64(pr.pos.x) - float64(srcPos.x)
  let dy = float64(pr.pos.y) - float64(srcPos.y)
  let dz = float64(pr.pos.z) - float64(srcPos.z)
  let r = max(sqrt(dx * dx + dy * dy + dz * dz), pr.rMin)
  let invFourPiR2 = 1.0 / (4.0 * PI * r * r)
  let cap = int64(pr.mask + 1)
  let nb = path.nBands
  ext.nBands = nb
  var anyDeposited = false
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
    ext.eSelBand[b] += dSelB
    let pPkB = (sqrt(wb) * tr * sPeakPos) / r
    if pPkB > ext.pPeakBand[b]: ext.pPeakBand[b] = pPkB
    if pPkB > pr.pPeak[idx0]: pr.pPeak[idx0] = pPkB
    if alpha > 0.0 and pPkB > pr.pPeak[idx1]: pr.pPeak[idx1] = pPkB
    anyDeposited = true
  if anyDeposited:
    inc pr.totalDeposited
    inc ext.totalMultiBandDeposits

# ---------------------------------------------------------------------------
# 4. Zero-Allocation Radix-2 Cooley-Tukey FFT, ISO 18405 PSD/ESD & Band Integrator
# ---------------------------------------------------------------------------
func initSpectralPsdScratch*(nFftPow2: int; winKind: WindowKind = wkHann): SpectralPsdScratch =
  var n = 16
  var lg = 4
  while n < nFftPow2:
    n = n shl 1
    inc lg
  result.nFft = n
  result.log2N = lg
  result.winKind = winKind
  result.window = newSeq[float64](n)
  result.cosTbl = newSeq[float64](n shr 1)
  result.sinTbl = newSeq[float64](n shr 1)
  result.bitRev = newSeq[int32](n)
  result.reBuf = newSeq[float64](n)
  result.imBuf = newSeq[float64](n)
  result.psd = newSeq[float64]((n shr 1) + 1)
  result.esd = newSeq[float64]((n shr 1) + 1)

  # Periodic window (exact DFT symmetry)
  var s1 = 0.0
  var s2 = 0.0
  for i in 0 ..< n:
    let w =
      case winKind
      of wkRect: 1.0
      of wkHann: 0.5 * (1.0 - cos(TwoPi * float64(i) / float64(n)))
    result.window[i] = w
    s1 += w
    s2 += w * w
  result.s1 = s1
  result.s2 = s2
  result.enbwBins = float64(n) * s2 / max(s1 * s1, 1e-30)

  # Precomputed twiddle factors exp(-i * 2*pi*k/N) for k = 0 ..< N/2
  for k in 0 ..< (n shr 1):
    let ang = -TwoPi * float64(k) / float64(n)
    result.cosTbl[k] = cos(ang)
    result.sinTbl[k] = sin(ang)

  # Precomputed bit-reversal permutation
  for i in 0 ..< n:
    var x = i
    var r = 0
    for _ in 0 ..< lg:
      r = (r shl 1) or (x and 1)
      x = x shr 1
    result.bitRev[i] = int32(r)

proc fftRadix2InPlace*(sc: var SpectralPsdScratch) =
  ## Deterministic, zero-allocation iterative radix-2 DIT Cooley-Tukey FFT.
  let n = sc.nFft
  for i in 0 ..< n:
    let j = int(sc.bitRev[i])
    if j > i:
      swap(sc.reBuf[i], sc.reBuf[j])
      swap(sc.imBuf[i], sc.imBuf[j])
  var half = 1
  var step = n shr 1
  while half < n:
    let size = half shl 1
    var start = 0
    while start < n:
      var twIdx = 0
      for k in 0 ..< half:
        let i0 = start + k
        let i1 = i0 + half
        let wr = sc.cosTbl[twIdx]
        let wi = sc.sinTbl[twIdx]
        let xr = sc.reBuf[i1]
        let xi = sc.imBuf[i1]
        let tr = wr * xr - wi * xi
        let ti = wr * xi + wi * xr
        sc.reBuf[i1] = sc.reBuf[i0] - tr
        sc.imBuf[i1] = sc.imBuf[i0] - ti
        sc.reBuf[i0] = sc.reBuf[i0] + tr
        sc.imBuf[i0] = sc.imBuf[i0] + ti
        twIdx += step
      start += size
    half = size
    step = step shr 1

proc computeProbeSpectralPsd*[T: SomeFloat](
  sc: var SpectralPsdScratch;
  pr: AcousticProbe3D[T];
  startOffsetBins: int;
  bank: AcousticBandBank[T];
  summary: var BandSpectralSummary;
) =
  ## Computes exact ISO 18405 one-sided PSD G_pp[k] [Pa^2/Hz], ESD E_pp[k] [Pa^2*s/Hz],
  ## and contiguous half-open [f_lo, f_hi) band levels from AcousticProbe3D.pWave.
  ## Zero heap allocations.
  let n = sc.nFft
  let nHalf = n shr 1
  let fs = 1.0 / pr.dtBin
  let df = fs / float64(n)
  let tWin = float64(n) * pr.dtBin

  var sumW2P2 = 0.0
  for i in 0 ..< n:
    let idx = int((pr.baseBin + int64(startOffsetBins + i)) and int64(pr.mask))
    let wp = sc.window[i] * pr.pWave[idx]
    sc.reBuf[i] = wp
    sc.imBuf[i] = 0.0
    sumW2P2 += wp * wp

  fftRadix2InPlace(sc)

  let invFsS2 = 1.0 / (fs * sc.s2)
  var msPsdTotal = 0.0
  for k in 0 .. nHalf:
    let re = sc.reBuf[k]
    let im = sc.imBuf[k]
    let mag2 = re * re + im * im
    let cK = if k == 0 or k == nHalf: 1.0 else: 2.0
    let g = cK * invFsS2 * mag2
    sc.psd[k] = g
    sc.esd[k] = tWin * g
    msPsdTotal += g * df

  summary.nBands = bank.nBands
  summary.dfHz = df
  summary.enbwHz = sc.enbwBins * df
  summary.msTimeWeighted = sumW2P2 / sc.s2
  summary.msPsdTotal = msPsdTotal
  summary.msInBands = 0.0
  summary.msOutOfBand = 0.0
  for b in 0 ..< bank.nBands:
    summary.bandMs[b] = 0.0
    summary.bandBinCount[b] = 0'i32

  let pRef2 = pr.pRef * pr.pRef
  for k in 0 .. nHalf:
    let fk = float64(k) * df
    let binMs = sc.psd[k] * df
    var assigned = false
    for b in 0 ..< bank.nBands:
      if fk >= float64(bank.fLowHz[b]) and fk < float64(bank.fHighHz[b]):
        summary.bandMs[b] += binMs
        inc summary.bandBinCount[b]
        summary.msInBands += binMs
        assigned = true
        break
    if not assigned:
      summary.msOutOfBand += binMs

  for b in 0 ..< bank.nBands:
    let ms = summary.bandMs[b]
    let bw = max(float64(bank.bwHz[b]), 1e-12)
    summary.bandSplDb[b] = if ms > 1e-60: 10.0 * log10(ms / pRef2) else: -300.0
    summary.bandPsdDb[b] = if ms > 1e-60: 10.0 * log10((ms / bw) / pRef2) else: -300.0

proc computeWelchPsd*[T: SomeFloat](
  sc: var SpectralPsdScratch;
  pr: AcousticProbe3D[T];
  totalSamples: int;
  psdOut: var seq[float64];
): int =
  ## Zero-allocation 50%-overlap Welch PSD averaging over totalSamples in pr.pWave.
  ## Returns the number of averaged segments.
  let n = sc.nFft
  let nHalf = n shr 1
  let hop = n shr 1
  let fs = 1.0 / pr.dtBin
  let invFsS2 = 1.0 / (fs * sc.s2)
  for k in 0 .. nHalf:
    psdOut[k] = 0.0
  var nSeg = 0
  var off = 0
  while off + n <= totalSamples:
    for i in 0 ..< n:
      let idx = int((pr.baseBin + int64(off + i)) and int64(pr.mask))
      sc.reBuf[i] = sc.window[i] * pr.pWave[idx]
      sc.imBuf[i] = 0.0
    fftRadix2InPlace(sc)
    for k in 0 .. nHalf:
      let re = sc.reBuf[k]; let im = sc.imBuf[k]
      let cK = if k == 0 or k == nHalf: 1.0 else: 2.0
      psdOut[k] += cK * invFsS2 * (re * re + im * im)
    inc nSeg
    off += hop
  if nSeg > 0:
    let invSeg = 1.0 / float64(nSeg)
    for k in 0 .. nHalf:
      psdOut[k] *= invSeg
  nSeg

# ---------------------------------------------------------------------------
# 5. Verification Suite (Generic over float64 & float32)
# ---------------------------------------------------------------------------
proc runSuite[T: SomeFloat](label: string) =
  echo &"==================== {label} ===================="
  var h = initStateHasher()

  # --- TEST 1: Multi-Band Commander-Prosperetti Dispersion Sweep (3 Regimes) ---
  let cfg = defaultBubbleCloudWater[T](enabled = true)
  let r0 = T(2.0e-4)    # 200 um -> Minnaert f0 ~ 16.4 kHz
  let aV = T(1.0e-3)    # 0.1% void fraction
  let bank16 = initAcousticBandBank[T](abkDecidecade, mStart = 3, nBands = 16) # 2.0 kHz .. 63.1 kHz

  let dispLow = evalBubbleCloudDispersion(cfg, aV, r0, T(TwoPi * 100.0))
  let dispHi  = evalBubbleCloudDispersion(cfg, aV, r0, T(TwoPi * 316227.766))
  let f0Hz = float64(dispLow.omega0) / TwoPi
  # Analytical Wood's law sound speed at omega -> 0 (isothermal kappa = 1)
  let pG0 = float64(cfg.pAmbient) + 2.0 * float64(cfg.sigma) / float64(r0) - float64(cfg.pVapor)
  let kGEffWood = pG0 - 2.0 * float64(cfg.sigma) / (3.0 * float64(r0))
  let rhoM = (1.0 - float64(aV)) * float64(cfg.rhoL) + float64(aV) * float64(cfg.rhoGas)
  let invKMix = (1.0 - float64(aV)) / (float64(cfg.rhoL) * float64(cfg.cL) * float64(cfg.cL)) + float64(aV) / kGEffWood
  let cWoodExact = 1.0 / sqrt(rhoM * invKMix)

  var maxAlphaNp = 0.0
  var peakBandIdx = 0
  var superluminalCount = 0
  var negCgCount = 0
  for b in 0 ..< bank16.nBands:
    let w = bank16.omegaRad[b]
    let d = evalBubbleCloudDispersion(cfg, aV, r0, w)
    if float64(d.alphaAtt) > maxAlphaNp:
      maxAlphaNp = float64(d.alphaAtt)
      peakBandIdx = b
    if float64(d.cPhase) > float64(cfg.cL):
      inc superluminalCount
    # Finite-difference group velocity c_g = (d(Re(k))/dw)^-1
    let dw = float64(w) * 1e-4
    let dM = evalBubbleCloudDispersion(cfg, aV, r0, T(float64(w) - dw))
    let dP = evalBubbleCloudDispersion(cfg, aV, r0, T(float64(w) + dw))
    let krM = (float64(w) - dw) / max(float64(dM.cPhase), 1.0)
    let krP = (float64(w) + dw) / max(float64(dP.cPhase), 1.0)
    let dkrDw = (krP - krM) / (2.0 * dw)
    if dkrDw <= 0.0:
      inc negCgCount
    h.update(d.cPhase); h.update(d.alphaAtt)

  let woodRelErr = abs(float64(dispLow.cPhase) - cWoodExact) / cWoodExact
  let hiRelErr = abs(float64(dispHi.cPhase) - float64(cfg.cL)) / float64(cfg.cL)
  echo &"[T1 DISP] f0={f0Hz:.2f} Hz | cWood={cWoodExact:.3f} m/s, c(100Hz)={float64(dispLow.cPhase):.3f} (relErr={woodRelErr:.3e})"
  echo &"[T1 DISP] Peak stop-band b={peakBandIdx} (fc={float64(bank16.fCenterHz[peakBandIdx]):.1f} Hz): alpha={maxAlphaNp:.2f} Np/m ({maxAlphaNp*8.685889638:.1f} dB/m)"
  echo &"[T1 DISP] Anomalous bands: c_ph>c_L in {superluminalCount} bands, c_g<0 in {negCgCount} bands | c(316kHz)={float64(dispHi.cPhase):.3f} m/s (relErr={hiRelErr:.3e})"

  # --- TEST 2: Analytical Slab Transmission & Single-Pass Multi-Band 3D DDA ---
  var grid = initMultiBandAcousticGrid[T](
    16, 8, 8,
    vec3(T(0.0), T(0.0), T(0.0)),
    vec3(T(0.8), T(0.4), T(0.4)),
    bank16
  )
  # Uniform bubbly slab at ix in 4..7 -> x in [0.20, 0.40] m (thickness 0.20 m)
  for iz in 0 ..< grid.nz:
    for iy in 0 ..< grid.ny:
      for ix in 4 ..< 8:
        let cid = (iz * grid.ny + iy) * grid.nx + ix
        grid.alphaV[cid] = aV
        grid.r0Mean[cid] = r0
        grid.weightSum[cid] = T(1)

  precomputeAcousticGridBands(grid, cfg)

  let srcPos = vec3(T(0.05), T(0.12), T(0.15))
  let probePos = vec3(T(0.65), T(0.28), T(0.25))
  var pathRes: MultiBandPathResult
  ddaAcousticPathMultiBand(grid, cfg, srcPos, probePos, pathRes)

  let diff = probePos - srcPos
  let distTot = sqrt(float64(diff.x)*float64(diff.x) + float64(diff.y)*float64(diff.y) + float64(diff.z)*float64(diff.z))
  let cosTheta = float64(diff.x) / distTot
  let lSlab = 0.20 / cosTheta
  let lLiq = distTot - lSlab

  var maxTauRelErr = 0.0
  var maxOdRelErr = 0.0
  var maxTrAbsErr = 0.0
  for b in 0 ..< bank16.nBands:
    let dExact = evalBubbleCloudDispersion(cfg, aV, r0, bank16.omegaRad[b])
    let cArrExact = min(max(float64(dExact.cPhase), 1.0), float64(cfg.cL))
    let tauExact = lLiq / float64(cfg.cL) + lSlab / cArrExact
    let odExact = float64(dExact.alphaAtt) * lSlab
    let trExact = exp(-clamp(odExact, 0.0, 700.0))
    maxTauRelErr = max(maxTauRelErr, abs(pathRes.tauArr[b] - tauExact) / tauExact)
    if odExact > 1e-12:
      maxOdRelErr = max(maxOdRelErr, abs(pathRes.optDepth[b] - odExact) / odExact)
    maxTrAbsErr = max(maxTrAbsErr, abs(pathRes.ampTrans[b] - trExact))
    # Verify strict causality: tauArr[b] >= distTot / cL - 1e-12
    doAssert pathRes.tauArr[b] >= (distTot / float64(cfg.cL)) - 1e-12
    h.update(pathRes.tauArr[b]); h.update(pathRes.ampTrans[b])

  # Timing comparison: 2000 rays single-pass multi-band vs 16x Slice-35 single-band
  let nBenchRays = 2000
  let t0Multi = cpuTime()
  var sinkM = 0.0
  for _ in 0 ..< nBenchRays:
    ddaAcousticPathMultiBand(grid, cfg, srcPos, probePos, pathRes)
    sinkM += pathRes.ampTrans[0]
  let dtMultiMs = (cpuTime() - t0Multi) * 1000.0

  let t0Single = cpuTime()
  var sinkS = 0.0
  for _ in 0 ..< nBenchRays:
    for b in 0 ..< bank16.nBands:
      let (te, tr) = ddaSingleBandRef(grid, cfg, srcPos, probePos, bank16.omegaRad[b])
      sinkS += tr + te * 0.0
  let dtSingleMs = (cpuTime() - t0Single) * 1000.0
  let speedup = dtSingleMs / max(dtMultiMs, 1e-9)

  echo &"[T2 DDA] maxTauRelErr={maxTauRelErr:.3e} | maxOdRelErr={maxOdRelErr:.3e} | maxTrAbsErr={maxTrAbsErr:.3e} (causal=PASS)"
  echo &"[T2 PERF] 2000 rays x 16 bands: single-pass={dtMultiMs:.2f} ms vs 16x Slice35={dtSingleMs:.2f} ms ({speedup:.2f}x speedup) [chk={sinkM+sinkS:.1e}]"

  # --- TEST 3: Resonant Bubble-Screen Notch Test (Broadband vs Single-Carrier Pitfall) ---
  # Thinner screen: 1 voxel layer (0.05 m) at ix=4, alphaV=5e-4, R0=200 um -> strong notch at ~16-20 kHz
  var screenGrid = initMultiBandAcousticGrid[T](
    16, 4, 4,
    vec3(T(0.0), T(0.0), T(0.0)),
    vec3(T(0.8), T(0.2), T(0.2)),
    bank16
  )
  for iz in 0 ..< screenGrid.nz:
    for iy in 0 ..< screenGrid.ny:
      let cid = (iz * screenGrid.ny + iy) * screenGrid.nx + 4
      screenGrid.alphaV[cid] = T(5.0e-4)
      screenGrid.r0Mean[cid] = r0
      screenGrid.weightSum[cid] = T(1)
  precomputeAcousticGridBands(screenGrid, cfg)

  let srcS = vec3(T(0.10), T(0.10), T(0.10))
  let prbS = vec3(T(0.50), T(0.10), T(0.10))
  var pathScreen: MultiBandPathResult
  ddaAcousticPathMultiBand(screenGrid, cfg, srcS, prbS, pathScreen)

  # Clean path for reference
  var pathClean: MultiBandPathResult
  pathClean.nBands = bank16.nBands
  let rClean = 0.40
  for b in 0 ..< bank16.nBands:
    pathClean.tauArr[b] = rClean / float64(cfg.cL)
    pathClean.optDepth[b] = 0.0
    pathClean.ampTrans[b] = 1.0
    pathClean.zProbe[b] = float64(cfg.rhoL) * float64(cfg.cL)

  let weights = buildCavitationSourceWeights(bank16, fCharHz = 15000.0)
  let eAc = 1.0e-3    # 1 mJ collapse acoustic energy
  let impS = 2.0e-4   # Pa*m*s
  let sPk = 500.0     # Pa*m
  let dtBin = 5.0e-6  # fs = 200 kHz

  var prClean = initAcousticProbe3D[T](prbS, dtBin, 1024)
  var extClean: MultiBandProbeExt
  depositMultiBandMonopoleEvent(prClean, extClean, srcS, 0.0005, pathClean, weights, impS, eAc, sPk)

  var prRefClean = initAcousticProbe3D[T](prbS, dtBin, 1024)
  depositMonopoleEvent(prRefClean, srcS, 0.0005, float64(cfg.cL), float64(cfg.rhoL), impS, eAc, sPk)

  let mClean = computeProbeMetrics(prClean, 1024)
  let mRefClean = computeProbeMetrics(prRefClean, 1024)
  var sumBandClean = 0.0
  for b in 0 ..< bank16.nBands: sumBandClean += extClean.eSelBand[b]
  let cleanConsErr = abs(sumBandClean - mRefClean.selTotal) / mRefClean.selTotal

  var prMulti = initAcousticProbe3D[T](prbS, dtBin, 1024)
  var extMulti: MultiBandProbeExt
  depositMultiBandMonopoleEvent(prMulti, extMulti, srcS, 0.0005, pathScreen, weights, impS, eAc, sPk)
  let mMulti = computeProbeMetrics(prMulti, 1024)

  # Single-carrier comparisons: on-resonance (b=9, 15.85 kHz) and sub-resonant (b=0, 2.0 kHz)
  var prCarrierRes = initAcousticProbe3D[T](prbS, dtBin, 1024)
  depositAttenuatedMonopoleEvent(prCarrierRes, srcS, 0.0005, pathScreen.tauArr[9], pathScreen.ampTrans[9], pathScreen.zProbe[9], impS, eAc, sPk)
  let mCarRes = computeProbeMetrics(prCarrierRes, 1024)

  var prCarrierLow = initAcousticProbe3D[T](prbS, dtBin, 1024)
  depositAttenuatedMonopoleEvent(prCarrierLow, srcS, 0.0005, pathScreen.tauArr[0], pathScreen.ampTrans[0], pathScreen.zProbe[0], impS, eAc, sPk)
  let mCarLow = computeProbeMetrics(prCarrierLow, 1024)

  let dbBand0  = 10.0 * log10(max(extMulti.eSelBand[0], 1e-60) / extClean.eSelBand[0])
  let dbBand9  = 10.0 * log10(max(extMulti.eSelBand[9], 1e-60) / extClean.eSelBand[9])
  let dbBand15 = 10.0 * log10(max(extMulti.eSelBand[15], 1e-60) / extClean.eSelBand[15])
  let dbAnalytic9 = 20.0 * log10(max(pathScreen.ampTrans[9], 1e-300))
  let notchErrDb = abs(dbBand9 - dbAnalytic9)

  echo &"[T3 NOTCH] Clean conservation err={cleanConsErr:.3e} | Band loss: b0(2.0kHz)={dbBand0:.2f} dB, b9(15.8kHz)={dbBand9:.2f} dB, b15(63.1kHz)={dbBand15:.2f} dB (analyticErr={notchErrDb:.3e} dB)"
  echo &"[T3 PITFALL] Total SEL dB: MultiBand={mMulti.selDb:.2f} dB | SingleCarrier@15.8kHz={mCarRes.selDb:.2f} dB (err={mCarRes.selDb - mMulti.selDb:.2f} dB) | SingleCarrier@2.0kHz={mCarLow.selDb:.2f} dB (err={mCarLow.selDb - mMulti.selDb:.2f} dB)"
  h.update(mMulti.selDb); h.update(dbBand9)

  # --- TEST 4: Exact Parseval Identity & ISO 18405 Spectral PSD / Band Calibration ---
  var scRect = initSpectralPsdScratch(1024, wkRect)
  var scHann = initSpectralPsdScratch(1024, wkHann)
  var sumRect: BandSpectralSummary
  var sumHann: BandSpectralSummary

  # Construct exact two-tone + broadband test signal in a probe ring buffer (fs = 200 kHz, df = 195.3125 Hz)
  var prTone = initAcousticProbe3D[T](prbS, dtBin, 2048)
  let a1 = 10.0   # Pa -> p_rms^2 = 50 Pa^2, k1 = 51 -> f1 = 9960.9375 Hz (inside 10 kHz band b=7)
  let a2 = 4.0    # Pa -> p_rms^2 = 8 Pa^2,  k2 = 160 -> f2 = 31250.0 Hz (inside 31.5 kHz band b=12)
  let k1 = 51
  let k2 = 160
  for n in 0 ..< 2048:
    let t = float64(n)
    prTone.pWave[n] = a1 * cos(TwoPi * float64(k1) * t / 1024.0) + a2 * cos(TwoPi * float64(k2) * t / 1024.0)

  computeProbeSpectralPsd(scRect, prTone, 0, bank16, sumRect)
  computeProbeSpectralPsd(scHann, prTone, 0, bank16, sumHann)

  let exactTotalMs = 0.5 * a1 * a1 + 0.5 * a2 * a2  # 58.0 Pa^2
  let parsevalRectErr = abs(sumRect.msPsdTotal - sumRect.msTimeWeighted) / sumRect.msTimeWeighted
  let parsevalHannErr = abs(sumHann.msPsdTotal - sumHann.msTimeWeighted) / sumHann.msTimeWeighted
  let bandSumHannErr = abs((sumHann.msInBands + sumHann.msOutOfBand) - sumHann.msPsdTotal) / sumHann.msPsdTotal
  let peakPsdExact1 = (0.5 * a1 * a1) / sumHann.enbwHz
  let peakPsdErr1 = abs(scHann.psd[k1] - peakPsdExact1) / peakPsdExact1
  let exactSpl1 = 10.0 * log10((0.5 * a1 * a1) / (prTone.pRef * prTone.pRef))
  let exactSpl2 = 10.0 * log10((0.5 * a2 * a2) / (prTone.pRef * prTone.pRef))
  let splErr1 = abs(sumHann.bandSplDb[7] - exactSpl1)
  let splErr2 = abs(sumHann.bandSplDb[12] - exactSpl2)

  # Welch 50%-overlap PSD over 2048 samples (3 segments of 1024)
  var welchPsd = newSeq[float64](513)
  let nSeg = computeWelchPsd(scHann, prTone, 2048, welchPsd)
  var welchMs = 0.0
  for k in 0 .. 512: welchMs += welchPsd[k] * sumHann.dfHz
  let welchErr = abs(welchMs - exactTotalMs) / exactTotalMs

  # Time-domain broadband notch verification: deposit 16-band cos-summed clean vs bubble-screen waveform
  var prWaveClean = initAcousticProbe3D[T](prbS, dtBin, 1024)
  var prWaveAtt = initAcousticProbe3D[T](prbS, dtBin, 1024)
  for n in 0 ..< 1024:
    let t = float64(n) * dtBin
    var pC = 0.0; var pA = 0.0
    for b in 0 ..< bank16.nBands:
      # Snap to nearest FFT bin inside band b so there is zero scalloping leakage
      let kb = int(round(float64(bank16.fCenterHz[b]) / sumHann.dfHz))
      let fb = float64(kb) * sumHann.dfHz
      let phaseC = TwoPi * fb * (t - pathClean.tauArr[b])
      let phaseA = TwoPi * fb * (t - pathScreen.tauArr[b])
      pC += cos(phaseC)
      pA += pathScreen.ampTrans[b] * cos(phaseA)
    prWaveClean.pWave[n] = pC
    prWaveAtt.pWave[n] = pA

  var sumWaveC, sumWaveA: BandSpectralSummary
  computeProbeSpectralPsd(scHann, prWaveClean, 0, bank16, sumWaveC)
  computeProbeSpectralPsd(scHann, prWaveAtt, 0, bank16, sumWaveA)
  let fftNotchDb9 = sumWaveA.bandSplDb[9] - sumWaveC.bandSplDb[9]
  let fftNotchErr9 = abs(fftNotchDb9 - dbAnalytic9)

  echo &"[T4 PSD] Parseval err: Rect={parsevalRectErr:.3e}, Hann={parsevalHannErr:.3e}, BandSum={bandSumHannErr:.3e}"
  echo &"[T4 CAL] Tone1 peakPSD err={peakPsdErr1:.3e}, SPL1 err={splErr1:.3e} dB, SPL2 err={splErr2:.3e} dB | Welch({nSeg} seg) err={welchErr:.3e}"
  echo &"[T4 FFT-NOTCH] Waveform PSD notch at b9(15.8kHz)={fftNotchDb9:.2f} dB vs analytic={dbAnalytic9:.2f} dB (err={fftNotchErr9:.3e} dB)"
  h.update(sumHann.msPsdTotal); h.update(scHann.psd[k1]); h.update(fftNotchDb9)

  # --- TEST 5: Zero Steady-State Heap Allocations (500 Iterations) ---
  var prBench = initAcousticProbe3D[T](prbS, dtBin, 1024)
  var extBench: MultiBandProbeExt
  var sumBench: BandSpectralSummary
  # Warmup 1 iteration
  precomputeAcousticGridBands(screenGrid, cfg)
  ddaAcousticPathMultiBand(screenGrid, cfg, srcS, prbS, pathScreen)
  depositMultiBandMonopoleEvent(prBench, extBench, srcS, 0.0005, pathScreen, weights, impS, eAc, sPk)
  computeProbeSpectralPsd(scHann, prBench, 0, bank16, sumBench)

  let memBefore = getOccupiedMem()
  when defined(nimAllocStats):
    let stBefore = getAllocStats()
  for it in 0 ..< 500:
    resetAcousticProbe(prBench)
    for b in 0 ..< bank16.nBands:
      extBench.eSelBand[b] = 0.0
      extBench.pPeakBand[b] = 0.0
    precomputeAcousticGridBands(screenGrid, cfg)
    ddaAcousticPathMultiBand(screenGrid, cfg, srcS, prbS, pathScreen)
    depositMultiBandMonopoleEvent(prBench, extBench, srcS, 0.0005, pathScreen, weights, impS, eAc, sPk)
    computeProbeSpectralPsd(scHann, prBench, 0, bank16, sumBench)
  let memDelta = getOccupiedMem() - memBefore
  when defined(nimAllocStats):
    let stDeltaStr = $(getAllocStats() - stBefore)
    echo &"[T5 ALLOC] 500 steady-state iters: memDelta={memDelta} B, allocs={stDeltaStr}"
    doAssert stDeltaStr == "(allocCount: 0, deallocCount: 0)"
  else:
    echo &"[T5 ALLOC] 500 steady-state iters: memDelta={memDelta} B"

  h.update(sumBench.msPsdTotal)
  for b in 0 ..< bank16.nBands:
    h.update(extBench.eSelBand[b])

  let finalHash = h.finish()
  echo &"[T5 HASH] {label} stateHash = 0x{finalHash:016x}"

when isMainModule:
  runSuite[float64]("float64")
  runSuite[float32]("float32")
