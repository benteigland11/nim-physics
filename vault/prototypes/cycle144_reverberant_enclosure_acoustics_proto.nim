## Cycle 144 (Slot 0) Live Prototype:
## Reverberant Enclosure Acoustics, Multi-Bounce Specular-Diffuse Reflections,
## Lloyd's Mirror Phase Inversion, Eyring-Sabine-Kuttruff RT60, ISO 3382-1
## Schroeder Backward Integration & Bubble-Cloud AcousticBandVoxelCache Coupling.
##
## Compiles and runs directly against live src/nim_physics modules.

import std/[math, strformat, monotimes, times]
import ../../src/nim_physics/math/vec3
import ../../src/nim_physics/fluid/acoustic_probes
import ../../src/nim_physics/fluid/spectral_psd
import ../../src/nim_physics/fluid/rheology
import ../../src/nim_physics/determinism

const
  MaxReverbBands* = MaxAcousticProbeBands
  MaxWallPatches* = 64

type
  AcousticWallBoundaryKind* = enum
    awbAbsorption,     ## Energy absorption alpha(b) + scattering s(b) + phase sign (+1 rigid, -1 free surface)
    awbImpedance       ## Locally-reacting normal specific impedance Zw(b) -> exact Rp(theta, b)

  AcousticWallMaterial*[T: SomeFloat] = object
    kind*: AcousticWallBoundaryKind
    alpha*: array[MaxReverbBands, T]       ## Random-incidence energy absorption in [0, 1]
    scattering*: array[MaxReverbBands, T]  ## Specular->diffuse scattering coeff s in [0, 1]
    phaseSign*: T                          ## +1 rigid/hard wall, -1 pressure-release (water-air)
    zWall*: array[MaxReverbBands, T]       ## Normal specific acoustic impedance [Pa*s/m] for awbImpedance

  AcousticWallPatch*[T: SomeFloat] = object
    center*: Vec3[T]
    normal*: Vec3[T]      ## Unit inward-pointing normal
    tangentU*: Vec3[T]    ## Unit local U axis
    tangentV*: Vec3[T]    ## Unit local V axis
    hx*, hy*: T           ## Half-extents along U, V (area = 4*hx*hy)
    area*: T
    mat*: AcousticWallMaterial[T]
    occluderOnly*: bool   ## If true, blocks paths but does not generate image sources

  ShoeboxEnclosure*[T: SomeFloat] = object
    bMin*, bMax*: Vec3[T]
    ## Face order: 0=-X, 1=+X, 2=-Y, 3=+Y, 4=-Z, 5=+Z
    faces*: array[6, AcousticWallMaterial[T]]
    maxOrder*: int
    minAmpThreshold*: T
    diffuseEnabled*: bool

  ReverbBandMetrics* = object
    alphaBar*: float64
    scatterBar*: float64
    meanFreePath*: float64
    mVol*: float64             ## Volume energy attenuation 2*alpha_cloud [1/m]
    t60Sabine*: float64
    t60Eyring*: float64
    gammaDecay*: float64       ## Energy decay rate 6*ln(10)/T60_Eyring [1/s]
    roomConstant*: float64     ## R_room = (S*alpha_eff + 4*m*V) / (1 - alphaBar) [m^2]
    criticalDist*: float64     ## Hallradius r_c = sqrt(R_room / (16*pi)) [m]
    schroederFreqHz*: float64  ## Generalized f_S = sqrt(c^3 * T60 / (4*ln(10)*V)) [Hz]
    mixingTime*: float64       ## t_mix = sqrt(V) / c [s]

  SchroederDecayMetrics* = object
    edt*: float64    ## Early Decay Time (0 to -10 dB extrapolated to -60 dB)
    t20*: float64    ## T20 (-5 to -25 dB extrapolated to -60 dB)
    t30*: float64    ## T30 (-5 to -35 dB extrapolated to -60 dB)
    c80Db*: float64  ## Clarity C80 [dB]
    d50*: float64    ## Definition D50 in [0, 1]
    r2T20*: float64  ## Coefficient of determination for T20 linear fit

  DiffuseReverbTank* = object
    nBands*: int
    eTank*: array[MaxReverbBands, float64]      ## Current stored diffuse SEL energy [Pa^2*s]
    lambda*: array[MaxReverbBands, float64]     ## Per-bin decay factor exp(-gamma * dtBin)
    totalInjected*: array[MaxReverbBands, float64]
    totalDrained*: array[MaxReverbBands, float64]

func makeUniformWallMat*[T: SomeFloat](
  alpha, scattering: T;
  nBands: int;
  phaseSign: T = T(1);
): AcousticWallMaterial[T] =
  result.kind = awbAbsorption
  result.phaseSign = if phaseSign < T(0): T(-1) else: T(1)
  for b in 0 ..< min(nBands, MaxReverbBands):
    result.alpha[b] = clamp(alpha, T(0), T(1))
    result.scattering[b] = clamp(scattering, T(0), T(1))
    result.zWall[b] = T(0)

func makeImpedanceWallMat*[T: SomeFloat](
  zWall, scattering: T;
  nBands: int;
): AcousticWallMaterial[T] =
  result.kind = awbImpedance
  result.phaseSign = T(1)
  for b in 0 ..< min(nBands, MaxReverbBands):
    result.zWall[b] = max(zWall, T(0))
    result.scattering[b] = clamp(scattering, T(0), T(1))
    result.alpha[b] = T(0)

func evalWallPressureRefl*[T: SomeFloat](
  mat: AcousticWallMaterial[T];
  band: int;
  cosTheta: float64;
  zFluid: float64;
): tuple[rSpecSigned: float64, alphaEff: float64, sEff: float64] {.inline.} =
  ## Returns coherent specular amplitude reflection (signed for phase inversion),
  ## energy absorption alphaEff, and scattering coefficient sEff.
  let b = clamp(band, 0, MaxReverbBands - 1)
  let s = clamp(float64(mat.scattering[b]), 0.0, 1.0)
  if mat.kind == awbImpedance and zFluid > 0.0:
    let ct = clamp(abs(cosTheta), 0.0, 1.0)
    let zw = max(float64(mat.zWall[b]), 0.0)
    let denom = zw * ct + zFluid
    let rp = if denom > 1e-30: (zw * ct - zFluid) / denom else: -1.0
    let alphaLoc = clamp(1.0 - rp * rp, 0.0, 1.0)
    let rSpec = rp * sqrt(max(0.0, 1.0 - s))
    return (rSpec, alphaLoc, s)
  else:
    let al = clamp(float64(mat.alpha[b]), 0.0, 1.0)
    let mag = sqrt(max(0.0, (1.0 - al) * (1.0 - s)))
    let sgn = if mat.phaseSign < T(0): -1.0 else: 1.0
    return (sgn * mag, al, s)

func evalParisStatAbsorption*(zWall, zFluid: float64): float64 =
  ## Exact analytical Paris (1928) random-incidence absorption for real normal impedance
  ## r = Zw / Z0: Integral_0^1 (1 - |Rp(u)|^2) * 2u du
  ## = (8 / r^2) * [ (r + 1) - 1/(r + 1) - 2*ln(r + 1) ], with Taylor branch for r < 1e-3.
  if zFluid <= 0.0: return 0.0
  let r = zWall / zFluid
  if r <= 1e-12 or r >= 1e12: return 0.0
  if r < 1e-3:
    return clamp(8.0 * r * (1.0/3.0 - 0.5*r + 0.6*r*r - (2.0/3.0)*r*r*r), 0.0, 1.0)
  let rp1 = r + 1.0
  let val = (8.0 / (r * r)) * (rp1 - 1.0 / rp1 - 2.0 * ln(rp1))
  clamp(val, 0.0, 1.0)

func computeShoeboxReverbMetrics*[T: SomeFloat](
  enc: ShoeboxEnclosure[T];
  band: int;
  cSound: float64;
  zFluid: float64;
  mVol: float64 = 0.0;
): ReverbBandMetrics =
  let lx = max(float64(enc.bMax.x) - float64(enc.bMin.x), 1e-9)
  let ly = max(float64(enc.bMax.y) - float64(enc.bMin.y), 1e-9)
  let lz = max(float64(enc.bMax.z) - float64(enc.bMin.z), 1e-9)
  let V = lx * ly * lz
  let areas = [ly * lz, ly * lz, lx * lz, lx * lz, lx * ly, lx * ly]
  let S = 2.0 * (lx * ly + ly * lz + lz * lx)
  let mfp = 4.0 * V / S
  var sumAlphaA = 0.0
  var sumScatA = 0.0
  for f in 0 ..< 6:
    let mat = enc.faces[f]
    let al =
      if mat.kind == awbImpedance:
        evalParisStatAbsorption(float64(mat.zWall[band]), zFluid)
      else:
        clamp(float64(mat.alpha[band]), 0.0, 1.0)
    sumAlphaA += areas[f] * al
    sumScatA += areas[f] * clamp(float64(mat.scattering[band]), 0.0, 1.0)
  let aBar = clamp(sumAlphaA / S, 0.0, 1.0)
  let sBar = clamp(sumScatA / S, 0.0, 1.0)
  let ln10_24 = 24.0 * ln(10.0) # 55.2620422318571
  let ln10_6 = 6.0 * ln(10.0)   # 13.81551055796427
  let mEff = max(mVol, 0.0)
  let denomSab = S * aBar + 4.0 * mEff * V
  let t60Sab = if denomSab > 1e-30 and cSound > 0.0: ln10_24 * V / (cSound * denomSab) else: 0.0
  var t60Eyr = 0.0
  var gamma = 0.0
  var rRoom = 0.0
  var rCrit = 0.0
  if aBar >= 1.0 - 1e-12:
    t60Eyr = 0.0
    gamma = 1e30
    rRoom = 1e30
    rCrit = 1e15
  else:
    let alphaEff = -ln(1.0 - aBar)
    let denomEyr = S * alphaEff + 4.0 * mEff * V
    if denomEyr > 1e-30 and cSound > 0.0:
      t60Eyr = ln10_24 * V / (cSound * denomEyr)
      gamma = ln10_6 / t60Eyr
      rRoom = denomEyr / max(1.0 - aBar, 1e-12)
      rCrit = sqrt(rRoom / (16.0 * PI))
  let fSch =
    if t60Eyr > 0.0 and cSound > 0.0 and V > 0.0:
      sqrt((cSound * cSound * cSound * t60Eyr) / (4.0 * ln(10.0) * V))
    else:
      0.0
  let tMix = if cSound > 0.0: sqrt(V) / cSound else: 0.0
  ReverbBandMetrics(
    alphaBar: aBar,
    scatterBar: sBar,
    meanFreePath: mfp,
    mVol: mEff,
    t60Sabine: t60Sab,
    t60Eyring: t60Eyr,
    gammaDecay: gamma,
    roomConstant: rRoom,
    criticalDist: rCrit,
    schroederFreqHz: fSch,
    mixingTime: tMix,
  )

func initDiffuseReverbTank*(nBands: int; gammaArr: openArray[float64]; dtBin: float64): DiffuseReverbTank =
  result.nBands = clamp(nBands, 0, MaxReverbBands)
  for b in 0 ..< result.nBands:
    let g = max(gammaArr[b], 0.0)
    result.lambda[b] = if g >= 1e20: 0.0 else: exp(-g * dtBin)

func injectDiffuseEnergy*(tank: var DiffuseReverbTank; band: int; eSelTotal: float64) {.inline.} =
  ## Injects total time-integrated diffuse SEL energy [Pa^2*s] into band.
  ## Because drain yields (1 - lambda) * eTank per bin, sum_{k=0}^inf drain[k] == eSelTotal identically.
  if band >= 0 and band < tank.nBands and eSelTotal > 0.0:
    tank.eTank[band] += eSelTotal
    tank.totalInjected[band] += eSelTotal

func stepDiffuseTankBin*(tank: var DiffuseReverbTank; band: int): float64 {.inline.} =
  ## Advances 1 bin of exact impulse-invariant 1-pole decay, returning dSel for this bin.
  let e = tank.eTank[band]
  if e <= 0.0: return 0.0
  let lam = tank.lambda[band]
  let dSel = (1.0 - lam) * e
  tank.eTank[band] = lam * e
  tank.totalDrained[band] += dSel
  dSel

func mirrorCoord1D*(x, bMin, bMax: float64; n: int): float64 {.inline.} =
  ## Allen & Berkley (1979) exact 1D image coordinate for integer reflection index n.
  let L = bMax - bMin
  let u = x - bMin
  if (n and 1) == 0:
    bMin + float64(n) * L + u
  else:
    bMin + float64(n + 1) * L - u

func countFaceBounces1D*(n: int): tuple[nMin, nMax: int] {.inline.} =
  ## Exact count of bounces off bMin face vs bMax face for 1D image index n.
  if n == 0: return (0, 0)
  if n > 0:
    let nMax = (n + 1) div 2
    let nMin = n div 2
    return (nMin, nMax)
  else:
    let m = -n
    let nMin = (m + 1) div 2
    let nMax = m div 2
    return (nMin, nMax)

func depositShoeboxIsmEvent*[T: SomeFloat](
  pr: var AcousticProbe3D[T];
  enc: ShoeboxEnclosure[T];
  srcPos: Vec3[T];
  tEmit: float64;
  nBands: int;
  cSoundArr, zFluidArr, mVolArr, bandWeights: openArray[float64];
  acImpulseSigned, eAcoustic, sPeakPos: float64;
  tank: var DiffuseReverbTank;
  outImageCount: var int;
  outSpecEnergyFrac: var array[MaxReverbBands, float64];
) =
  ## Deposits direct path + Allen-Berkley specular image sources up to enc.maxOrder,
  ## then injects the exact remaining non-double-counted diffuse reverberation energy
  ## into tank (preserving exact energy conservation across scattering s in [0, 1]).
  let nb = min(nBands, MaxReverbBands)
  let K = max(enc.maxOrder, 0)
  let pPos = vec3(float64(pr.pos.x), float64(pr.pos.y), float64(pr.pos.z))
  let sPos = vec3(float64(srcPos.x), float64(srcPos.y), float64(srcPos.z))
  outImageCount = 0
  for b in 0 ..< nb: outSpecEnergyFrac[b] = 0.0

  var metrics: array[MaxReverbBands, ReverbBandMetrics]
  for b in 0 ..< nb:
    metrics[b] = computeShoeboxReverbMetrics(enc, b, cSoundArr[b], zFluidArr[b], mVolArr[b])

  for nx in -K .. K:
    let remX = K - abs(nx)
    let ix = mirrorCoord1D(sPos.x, float64(enc.bMin.x), float64(enc.bMax.x), nx)
    let (bxMin, bxMax) = countFaceBounces1D(nx)
    for ny in -remX .. remX:
      let remY = remX - abs(ny)
      let iy = mirrorCoord1D(sPos.y, float64(enc.bMin.y), float64(enc.bMax.y), ny)
      let (byMin, byMax) = countFaceBounces1D(ny)
      for nz in -remY .. remY:
        let order = abs(nx) + abs(ny) + abs(nz)
        let iz = mirrorCoord1D(sPos.z, float64(enc.bMin.z), float64(enc.bMax.z), nz)
        let (bzMin, bzMax) = countFaceBounces1D(nz)
        inc outImageCount

        let dx = pPos.x - ix
        let dy = pPos.y - iy
        let dz = pPos.z - iz
        let r = max(sqrt(dx * dx + dy * dy + dz * dz), pr.rMin)
        let invR = 1.0 / r
        let cosX = abs(dx) * invR
        let cosY = abs(dy) * invR
        let cosZ = abs(dz) * invR
        let invFourPiR2 = 1.0 / (4.0 * PI * r * r)
        let cap = int64(pr.mask + 1)

        var anyBand = false
        for b in 0 ..< nb:
          let wb = bandWeights[b]
          if wb <= 0.0: continue
          var rProd = 1.0
          if order > 0:
            if bxMin > 0:
              let (rs, _, _) = evalWallPressureRefl(enc.faces[0], b, cosX, zFluidArr[b])
              rProd *= pow(rs, float64(bxMin))
            if bxMax > 0:
              let (rs, _, _) = evalWallPressureRefl(enc.faces[1], b, cosX, zFluidArr[b])
              rProd *= pow(rs, float64(bxMax))
            if byMin > 0:
              let (rs, _, _) = evalWallPressureRefl(enc.faces[2], b, cosY, zFluidArr[b])
              rProd *= pow(rs, float64(byMin))
            if byMax > 0:
              let (rs, _, _) = evalWallPressureRefl(enc.faces[3], b, cosY, zFluidArr[b])
              rProd *= pow(rs, float64(byMax))
            if bzMin > 0:
              let (rs, _, _) = evalWallPressureRefl(enc.faces[4], b, cosZ, zFluidArr[b])
              rProd *= pow(rs, float64(bzMin))
            if bzMax > 0:
              let (rs, _, _) = evalWallPressureRefl(enc.faces[5], b, cosZ, zFluidArr[b])
              rProd *= pow(rs, float64(bzMax))
          let medAmp = if mVolArr[b] > 0.0: exp(-0.5 * mVolArr[b] * r) else: 1.0
          let ampSigned = rProd * medAmp
          let ampAbs = abs(ampSigned)
          if order > 0 and ampAbs < float64(enc.minAmpThreshold):
            continue

          let tau = if cSoundArr[b] > 0.0: r / cSoundArr[b] else: 0.0
          let tArr = tEmit + tau
          let binF = tArr / pr.dtBin
          let k0 = int64(floor(binF))
          let alpha = binF - float64(k0)
          let w0 = 1.0 - alpha
          let w1 = alpha
          if k0 < pr.baseBin or (k0 + 1 - pr.baseBin) >= cap:
            inc pr.overflowCount
            continue
          let idx0 = int(k0 and int64(pr.mask))
          let idx1 = int((k0 + 1) and int64(pr.mask))
          let dp = (wb * ampSigned * acImpulseSigned) / (r * pr.dtBin)
          pr.pWave[idx0] += w0 * dp
          pr.pWave[idx1] += w1 * dp
          let dSelB =
            if eAcoustic > 0.0 and zFluidArr[b] > 0.0:
              zFluidArr[b] * invFourPiR2 * (ampAbs * ampAbs) * (wb * eAcoustic)
            else:
              0.0
          pr.eSel[idx0] += w0 * dSelB
          pr.eSel[idx1] += w1 * dSelB
          pr.eSelBand[b] += dSelB
          if order > 0:
            outSpecEnergyFrac[b] += dSelB
          let pPkB = (sqrt(wb) * ampAbs * sPeakPos) / r
          if pPkB > pr.pPeakBand[b]: pr.pPeakBand[b] = pPkB
          if pPkB > pr.pPeak[idx0]: pr.pPeak[idx0] = pPkB
          if alpha > 0.0 and pPkB > pr.pPeak[idx1]: pr.pPeak[idx1] = pPkB
          anyBand = true
        if anyBand:
          inc pr.totalDeposited

  if enc.diffuseEnabled and eAcoustic > 0.0:
    for b in 0 ..< nb:
      let wb = bandWeights[b]
      if wb <= 0.0: continue
      let m = metrics[b]
      if m.alphaBar >= 1.0 - 1e-12 or m.roomConstant >= 1e29 or m.roomConstant <= 1e-30:
        continue
      let selRevTotal = (4.0 * zFluidArr[b] / m.roomConstant) * (wb * eAcoustic)
      let selDiffRem = max(0.0, selRevTotal - outSpecEnergyFrac[b])
      injectDiffuseEnergy(tank, b, selDiffRem)

func computeSchroederMetrics*(
  eBins: openArray[float64];
  dtBin: float64;
  startBin: int = 0;
): SchroederDecayMetrics =
  ## ISO 3382-1 Schroeder (1965) backward-integrated Energy Decay Curve (EDC)
  ## with exact least-squares linear regression for EDT, T20, T30, C80, D50.
  let n = eBins.len - startBin
  if n <= 2: return
  var edc = newSeq[float64](n)
  var acc = 0.0
  for i in countdown(n - 1, 0):
    acc += max(eBins[startBin + i], 0.0)
    edc[i] = acc
  let eTot = edc[0]
  if eTot <= 1e-60: return

  let bin50 = min(n - 1, int(round(0.050 / dtBin)))
  let bin80 = min(n - 1, int(round(0.080 / dtBin)))
  let eEarly50 = eTot - edc[bin50]
  let eEarly80 = eTot - edc[bin80]
  let eLate80 = max(edc[bin80], 1e-60)
  result.d50 = clamp(eEarly50 / eTot, 0.0, 1.0)
  result.c80Db = 10.0 * log10(max(eEarly80, 1e-60) / eLate80)

  proc fitDecayRange(dbHi, dbLo: float64): tuple[t60, r2: float64] =
    var sx, sy, sxx, sxy, syy = 0.0
    var cnt = 0
    for i in 0 ..< n:
      if edc[i] <= 1e-60: break
      let db = 10.0 * log10(edc[i] / eTot)
      if db <= dbHi and db >= dbLo:
        let t = float64(i) * dtBin
        sx += t; sy += db; sxx += t * t; sxy += t * db; syy += db * db
        inc cnt
    if cnt < 2: return (0.0, 0.0)
    let fn = float64(cnt)
    let denom = fn * sxx - sx * sx
    if abs(denom) <= 1e-30: return (0.0, 0.0)
    let slope = (fn * sxy - sx * sy) / denom
    if slope >= -1e-12: return (0.0, 0.0)
    let t60 = -60.0 / slope
    let numR = fn * sxy - sx * sy
    let denR = sqrt(max((fn * sxx - sx * sx) * (fn * syy - sy * sy), 1e-60))
    let r = numR / denR
    (t60, r * r)

  let (edt, _) = fitDecayRange(0.0, -10.0)
  let (t20, r2) = fitDecayRange(-5.0, -25.0)
  let (t30, _) = fitDecayRange(-5.0, -35.0)
  result.edt = edt
  result.t20 = t20
  result.t30 = t30
  result.r2T20 = r2

func rayIntersectsQuadPatch*[T: SomeFloat](
  p0, p1: Vec3[T];
  patch: AcousticWallPatch[T];
  tHit: var float64;
): bool {.inline.} =
  ## Exact segment-vs-oriented-quad intersection for Borish (1984) visibility & occlusion.
  let d = p1 - p0
  let denom = float64(dot(d, patch.normal))
  if abs(denom) <= 1e-12: return false
  let t = float64(dot(patch.center - p0, patch.normal)) / denom
  if t <= 1e-7 or t >= 1.0 - 1e-7: return false
  let hit = p0 + d * T(t)
  let rel = hit - patch.center
  let u = abs(float64(dot(rel, patch.tangentU)))
  let v = abs(float64(dot(rel, patch.tangentV)))
  if u <= float64(patch.hx) + 1e-9 and v <= float64(patch.hy) + 1e-9:
    tHit = t
    return true
  false

proc runSuite*[T: SomeFloat](label: string): uint64 =
  echo fmt"================ {label} ================"
  var h = initStateHasher()

  # --- EXP-1: Lloyd's Mirror Underwater Free-Surface Phase Inversion & Comb-Filter ---
  let cW = 1482.0
  let rhoW = 998.0
  let zW = rhoW * cW
  let zAir = 413.0
  let dtL = 1.0 / 400_000.0
  var prL = initAcousticProbe3D[T](vec3(T(0.80), T(0.0), T(0.30)), dtL, 4096, rMin = 1e-4)
  var encL: ShoeboxEnclosure[T]
  encL.bMin = vec3(T(-50.0), T(-50.0), T(0.0))
  encL.bMax = vec3(T(50.0), T(50.0), T(50.0))
  for f in 0 ..< 6: encL.faces[f] = makeUniformWallMat[T](T(1.0), T(0.0), 1)
  encL.faces[4] = makeImpedanceWallMat[T](T(zAir), T(0.0), 1)
  encL.maxOrder = 1
  encL.minAmpThreshold = T(1e-6)
  encL.diffuseEnabled = false
  var tankL = initDiffuseReverbTank(1, [0.0], dtL)
  var imgCntL = 0
  var specEL: array[MaxReverbBands, float64]
  let srcL = vec3(T(0.0), T(0.0), T(0.30))
  depositShoeboxIsmEvent(prL, encL, srcL, 0.001, 1, [cW], [zW], [0.0], [1.0], 1.0, 1e-3, 100.0, tankL, imgCntL, specEL)
  var signedSum = 0.0
  for k in 0 ..< 4096: signedSum += prL.pWave[k] * dtL
  let r1 = 0.80
  let r2 = 1.00
  let cosTh = 0.60 / r2
  let rpExact = (zAir * cosTh - zW) / (zAir * cosTh + zW)
  let expectedSum = 1.0 / r1 + rpExact / r2
  let sumErr = abs(signedSum - expectedSum)
  var waveBuf = newSeq[float64](4096)
  extractProbeWaveform(prL, 0, 4096, waveBuf)
  proc evalDftPower(x: openArray[float64]; dt, freq: float64): float64 =
    var re, im = 0.0
    let w = 2.0 * PI * freq * dt
    for k in 0 ..< x.len:
      let ang = w * float64(k)
      re += x[k] * cos(ang)
      im -= x[k] * sin(ang)
    (re * re + im * im) * dt * dt
  let pPeak = evalDftPower(waveBuf, dtL, 3705.0)
  let pNotch = evalDftPower(waveBuf, dtL, 7410.0)
  let combDb = 10.0 * log10(pPeak / max(pNotch, 1e-30))
  let theoRatio = ((1.0 / r1 - rpExact / r2) * (1.0 / r1 - rpExact / r2)) /
                  ((1.0 / r1 + rpExact / r2) * (1.0 / r1 + rpExact / r2))
  let theoCombDb = 10.0 * log10(theoRatio)
  echo fmt"[EXP-1 Lloyd's Mirror] Rp={rpExact:.6f} signedSumErr={sumErr:.3e} combPeak/Notch={combDb:.2f} dB (theory={theoCombDb:.2f} dB)"
  h.update(signedSum); h.update(combDb)

  # --- EXP-2: Rigid-Wall Pressure Doubling & Shoebox ISM vs Eyring RT60 ---
  var encR: ShoeboxEnclosure[T]
  encR.bMin = vec3(T(0.0), T(0.0), T(0.0))
  encR.bMax = vec3(T(4.0), T(5.0), T(3.0)) # V=60 m^3, S=94 m^2
  for f in 0 ..< 6: encR.faces[f] = makeUniformWallMat[T](T(0.20), T(0.0), 1, T(1.0))
  encR.maxOrder = 8
  encR.minAmpThreshold = T(1e-6)
  encR.diffuseEnabled = false
  let cAir = 343.0
  let zAirRoom = 1.225 * cAir
  let mRoom = computeShoeboxReverbMetrics(encR, 0, cAir, zAirRoom, 0.0)
  let dtR = 0.001
  var prR = initAcousticProbe3D[T](vec3(T(2.7), T(3.1), T(1.4)), dtR, 1024)
  var tankR = initDiffuseReverbTank(1, [mRoom.gammaDecay], dtR)
  var imgCntR = 0
  var specER: array[MaxReverbBands, float64]
  depositShoeboxIsmEvent(prR, encR, vec3(T(1.3), T(1.9), T(1.6)), 0.0, 1, [cAir], [zAirRoom], [0.0], [1.0], 1.0, 1.0, 10.0, tankR, imgCntR, specER)
  let expectedImg8 = (4 * 8 * 8 * 8 + 8 * 8) div 3 + 2 * 8 * 8 + 1
  let schTrunc = computeSchroederMetrics(prR.eSel, dtR, 0)
  var encHyb = encR
  encHyb.maxOrder = 3
  encHyb.diffuseEnabled = true
  var prHyb = initAcousticProbe3D[T](vec3(T(2.7), T(3.1), T(1.4)), dtR, 1024)
  var tankHyb = initDiffuseReverbTank(1, [mRoom.gammaDecay], dtR)
  var cntHyb = 0; var spHyb: array[MaxReverbBands, float64]
  depositShoeboxIsmEvent(prHyb, encHyb, vec3(T(1.3), T(1.9), T(1.6)), 0.0, 1, [cAir], [zAirRoom], [0.0], [1.0], 1.0, 1.0, 10.0, tankHyb, cntHyb, spHyb)
  let mixBin = min(1023, int(round(mRoom.mixingTime / dtR)))
  for k in mixBin ..< 1024:
    prHyb.eSel[k] += stepDiffuseTankBin(tankHyb, 0)
  let schHyb = computeSchroederMetrics(prHyb.eSel, dtR, 0)
  let relHybErr = abs(schHyb.t20 - mRoom.t60Eyring) / mRoom.t60Eyring
  var encWall = encL
  encWall.faces[4] = makeUniformWallMat[T](T(0.0), T(0.0), 1, T(1.0))
  var prWall = initAcousticProbe3D[T](vec3(T(0.0), T(0.0), T(1.0)), dtL, 4096, rMin = 1e-4)
  var tankW = initDiffuseReverbTank(1, [0.0], dtL)
  var cntW = 0; var spW: array[MaxReverbBands, float64]
  depositShoeboxIsmEvent(prWall, encWall, vec3(T(0.0), T(0.0), T(1e-4)), 0.001, 1, [cW], [zW], [0.0], [1.0], 1.0, 1e-3, 100.0, tankW, cntW, spW)
  var wallSum = 0.0
  for k in 0 ..< 4096: wallSum += prWall.pWave[k] * dtL
  let wallDoublingDb = 20.0 * log10(wallSum / (1.0 / 0.9999))
  echo fmt"[EXP-2 Shoebox ISM] K=8 imgs={imgCntR} (exact={expectedImg8}) T60_Sab={mRoom.t60Sabine:.4f}s T60_Eyr={mRoom.t60Eyring:.4f}s | Trunc(K=8) T20={schTrunc.t20:.4f}s | Hybrid(K=3+Diff) T20={schHyb.t20:.4f}s T30={schHyb.t30:.4f}s (R2={schHyb.r2T20:.6f}, relErr={relHybErr*100:.2f}%) | rigidWall=+{wallDoublingDb:.4f}dB f_S={mRoom.schroederFreqHz:.1f}Hz"
  h.update(mRoom.t60Eyring); h.update(schHyb.t20); h.update(wallDoublingDb); h.update(mRoom.schroederFreqHz)

  # --- EXP-3: Specular-Diffuse Conservation, Anechoic Limit & Critical Distance ---
  var maxTankConsErr = 0.0
  var totSelByS: array[5, float64]
  let scats = [0.0, 0.25, 0.50, 0.80, 1.0]
  for si, sc in scats:
    var encS = encR
    encS.maxOrder = 3
    encS.diffuseEnabled = true
    for f in 0 ..< 6: encS.faces[f] = makeUniformWallMat[T](T(0.20), T(sc), 1, T(1.0))
    let mS = computeShoeboxReverbMetrics(encS, 0, cAir, zAirRoom, 0.0)
    var prS = initAcousticProbe3D[T](vec3(T(2.7), T(3.1), T(1.4)), dtR, 1024)
    var tankS = initDiffuseReverbTank(1, [mS.gammaDecay], dtR)
    var cntS = 0
    var spS: array[MaxReverbBands, float64]
    depositShoeboxIsmEvent(prS, encS, vec3(T(1.3), T(1.9), T(1.6)), 0.0, 1, [cAir], [zAirRoom], [0.0], [1.0], 1.0, 1.0, 10.0, tankS, cntS, spS)
    for k in 0 ..< 5000:
      discard stepDiffuseTankBin(tankS, 0)
    let consErr = if tankS.totalInjected[0] > 0.0: abs(tankS.totalDrained[0] - tankS.totalInjected[0]) / tankS.totalInjected[0] else: 0.0
    if consErr > maxTankConsErr: maxTankConsErr = consErr
    totSelByS[si] = spS[0] + tankS.totalDrained[0]
  let theoRevSel = (4.0 * zAirRoom / mRoom.roomConstant) * 1.0
  let selDirRc = (zAirRoom / (4.0 * PI * mRoom.criticalDist * mRoom.criticalDist)) * 1.0
  let rcRelErr = abs(selDirRc - theoRevSel) / theoRevSel
  var encA = encR
  encA.maxOrder = 3
  encA.diffuseEnabled = true
  for f in 0 ..< 6: encA.faces[f] = makeUniformWallMat[T](T(1.0), T(0.5), 1, T(1.0))
  var prA = initAcousticProbe3D[T](vec3(T(2.7), T(3.1), T(1.4)), dtR, 1024)
  var tankA = initDiffuseReverbTank(1, [1e30], dtR)
  var cntA = 0; var spA: array[MaxReverbBands, float64]
  depositShoeboxIsmEvent(prA, encA, vec3(T(1.3), T(1.9), T(1.6)), 0.0, 1, [cAir], [zAirRoom], [0.0], [1.0], 1.0, 1.0, 10.0, tankA, cntA, spA)
  echo fmt"[EXP-3 Conservation] theoRevSEL={theoRevSel:.4f} s=0:{totSelByS[0]:.4f} s=0.5:{totSelByS[2]:.4f} s=1:{totSelByS[4]:.4f} maxTankConsErr={maxTankConsErr:.3e} r_c={mRoom.criticalDist:.4f}m (rcErr={rcRelErr:.3e}) anechoicSpec={spA[0]:.1e} anechoicDiff={tankA.totalInjected[0]:.1e}"
  h.update(totSelByS[2]); h.update(rcRelErr)

  # --- EXP-4: Multi-Band Bubble-Cloud Coupling in Reverberant Water Tank ---
  var encW: ShoeboxEnclosure[T]
  encW.bMin = vec3(T(0.0), T(0.0), T(0.0))
  encW.bMax = vec3(T(2.0), T(2.0), T(2.0))
  let freqs = [1000.0, 4000.0, 10000.0, 16300.0, 25000.0, 50000.0]
  let nB = freqs.len
  for f in 0 ..< 6: encW.faces[f] = makeUniformWallMat[T](T(0.05), T(0.30), nB, T(1.0))
  let cloudCfg = defaultBubbleCloudWater[T](enabled = true)
  var cClean, zClean, mClean, cCloud, zCloud, mCloud, wBand: array[6, float64]
  var t60Clean, t60Cloud: array[6, float64]
  for b in 0 ..< nB:
    wBand[b] = 1.0 / float64(nB)
    cClean[b] = cW; zClean[b] = zW; mClean[b] = 0.0
    let disp = evalBubbleCloudDispersion(cloudCfg, T(5e-4), T(200e-6), T(2.0 * PI * freqs[b]))
    cCloud[b] = float64(disp.cPhase)
    zCloud[b] = float64(disp.zProbe)
    mCloud[b] = 2.0 * float64(disp.alphaAtt)
    t60Clean[b] = computeShoeboxReverbMetrics(encW, b, cClean[b], zClean[b], 0.0).t60Eyring
    t60Cloud[b] = computeShoeboxReverbMetrics(encW, b, cCloud[b], zCloud[b], mCloud[b]).t60Eyring
  echo fmt"[EXP-4 Bubble-Cloud RT60] 1kHz: {t60Clean[0]:.4f}s->{t60Cloud[0]:.4f}s | 16.3kHz(f0): {t60Clean[3]:.4f}s->{t60Cloud[3]:.6f}s ({t60Clean[3]/max(t60Cloud[3],1e-12):.0f}x collapse) | 50kHz: {t60Clean[5]:.4f}s->{t60Cloud[5]:.4f}s"
  h.update(t60Cloud[0]); h.update(t60Cloud[3]); h.update(t60Cloud[5])

  # --- EXP-5: Borish (1984) Planar Patch Visibility & Baffle Occlusion ---
  let wall = AcousticWallPatch[T](
    center: vec3(T(0.0), T(0.0), T(0.0)),
    normal: vec3(T(0.0), T(0.0), T(1.0)),
    tangentU: vec3(T(1.0), T(0.0), T(0.0)),
    tangentV: vec3(T(0.0), T(1.0), T(0.0)),
    hx: T(2.0), hy: T(2.0), area: T(16.0),
    mat: makeUniformWallMat[T](T(0.1), T(0.0), 1),
    occluderOnly: false,
  )
  let baffle = AcousticWallPatch[T](
    center: vec3(T(0.25), T(0.0), T(0.5)),
    normal: vec3(T(1.0), T(0.0), T(0.0)),
    tangentU: vec3(T(0.0), T(1.0), T(0.0)),
    tangentV: vec3(T(0.0), T(0.0), T(1.0)),
    hx: T(2.0), hy: T(0.5), area: T(4.0),
    mat: makeUniformWallMat[T](T(1.0), T(0.0), 1),
    occluderOnly: true,
  )
  let sB = vec3(T(-1.0), T(0.0), T(0.4))
  let rB = vec3(T(1.0), T(0.0), T(0.4))
  let sImg = vec3(sB.x, sB.y, -sB.z)
  var tWall, tBaf = 0.0
  let hitsWall = rayIntersectsQuadPatch(sImg, rB, wall, tWall)
  let reflPt = sImg + (rB - sImg) * T(tWall)
  let blocked1 = rayIntersectsQuadPatch(sB, reflPt, baffle, tBaf)
  let blocked2 = rayIntersectsQuadPatch(reflPt, rB, baffle, tBaf)
  let rBOpen = vec3(T(-0.5), T(0.0), T(0.4))
  var tW2, tB2 = 0.0
  let hitsWall2 = rayIntersectsQuadPatch(sImg, rBOpen, wall, tW2)
  let reflPt2 = sImg + (rBOpen - sImg) * T(tW2)
  let openBlocked = rayIntersectsQuadPatch(sB, reflPt2, baffle, tB2) or rayIntersectsQuadPatch(reflPt2, rBOpen, baffle, tB2)
  echo fmt"[EXP-5 Borish Occlusion] baffledHitWall={hitsWall} blocked={blocked1 or blocked2} | openHitWall={hitsWall2} blocked={openBlocked}"

  # --- EXP-6: Steady-State Zero-Allocation Benchmark ---
  var prBench = initAcousticProbe3D[T](vec3(T(1.5), T(1.2), T(1.1)), 1e-4, 4096)
  encW.maxOrder = 2
  encW.diffuseEnabled = true
  var gammaArr: array[6, float64]
  for b in 0 ..< nB: gammaArr[b] = computeShoeboxReverbMetrics(encW, b, cCloud[b], zCloud[b], mCloud[b]).gammaDecay
  var tankBench = initDiffuseReverbTank(nB, gammaArr, 1e-4)
  var cntB = 0; var spB: array[MaxReverbBands, float64]
  depositShoeboxIsmEvent(prBench, encW, vec3(T(0.5), T(0.6), T(0.7)), 0.0, nB, cCloud, zCloud, mCloud, wBand, 1.0, 1e-3, 50.0, tankBench, cntB, spB)
  let memBefore = getOccupiedMem()
  let t0 = getMonoTime()
  for it in 0 ..< 1000:
    depositShoeboxIsmEvent(prBench, encW, vec3(T(0.5), T(0.6), T(0.7)), 0.0, nB, cCloud, zCloud, mCloud, wBand, 1.0, 1e-3, 50.0, tankBench, cntB, spB)
  let dtUs = float64((getMonoTime() - t0).inNanoseconds) / 1000.0
  let memAfter = getOccupiedMem()
  let dMem = memAfter - memBefore
  let finalHash = h.finish()
  echo fmt"[EXP-6 Alloc & Hash] 1000x(K=2, 25 imgs, 6 bands) {dtUs/1000.0:.2f} us/ev dOccupiedMem={dMem} bytes hash=0x{finalHash:016x}"
  finalHash

when isMainModule:
  let h64 = runSuite[float64]("float64")
  let h32 = runSuite[float32]("float32")
  echo fmt"FINAL_HASHES f64=0x{h64:016x} f32=0x{h32:016x}"
