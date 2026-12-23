## Pure-Nim, zero-dependency generic 3D reverberant enclosure acoustics engine.
## Parameterized over T: SomeFloat (float32 and float64).
## Zero widget-to-widget imports, zero global state, zero steady-state allocations.

import std/math

const
  MaxReverbBands* = 16
  MaxIsmOrder* = 8
  MaxFoldedWaypoints* = MaxIsmOrder + 2

type
  ReverbVec3*[T: SomeFloat] = object
    x*, y*, z*: T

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
    center*, normal*, tangentU*, tangentV*: ReverbVec3[T]
    halfU*, halfV*: T
    mat*: AcousticWallMaterial[T]
    occluderOnly*: bool

  ShoeboxEnclosure*[T: SomeFloat] = object
    bMin*, bMax*: ReverbVec3[T]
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

func reverbVec3*[T: SomeFloat](x, y, z: T): ReverbVec3[T] {.inline.} =
  ReverbVec3[T](x: x, y: y, z: z)

func `+`*[T: SomeFloat](a, b: ReverbVec3[T]): ReverbVec3[T] {.inline.} =
  ReverbVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: ReverbVec3[T]): ReverbVec3[T] {.inline.} =
  ReverbVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `*`*[T: SomeFloat](a: ReverbVec3[T]; s: T): ReverbVec3[T] {.inline.} =
  ReverbVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func rvDot*[T: SomeFloat](a, b: ReverbVec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func rvLen*[T: SomeFloat](a: ReverbVec3[T]): T {.inline.} =
  T(sqrt(float64(a.x) * float64(a.x) + float64(a.y) * float64(a.y) + float64(a.z) * float64(a.z)))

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
  ## Exact Paris (1928) random-incidence statistical absorption coefficient for
  ## locally reacting real wall impedance zWall in a fluid of impedance zFluid.
  if zFluid <= 0.0 or zWall <= 0.0: return 0.0
  let r = zWall / zFluid
  if r < 1e-4:
    return clamp(8.0 * r * (1.0 / 3.0 - 0.5 * r + 0.6 * r * r - (2.0 / 3.0) * r * r * r), 0.0, 1.0)
  if r > 1e8:
    return clamp(8.0 / r, 0.0, 1.0)
  let rp1 = r + 1.0
  clamp((8.0 / (r * r)) * (rp1 - 1.0 / rp1 - 2.0 * ln(rp1)), 0.0, 1.0)

func evalWallPressureRefl*[T: SomeFloat](
  mat: AcousticWallMaterial[T];
  band: int;
  cosTheta, zFluid: float64;
): tuple[rSpec: float64, alpha: float64, scatter: float64] {.inline.} =
  ## Evaluates coherent specular pressure reflection factor rSpec (signed),
  ## energy absorption alpha, and scattering coefficient scatter for a wall.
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
  ## Computes multi-band Sabine & Eyring-Norris RT60, decay rate gamma,
  ## room constant R, critical distance r_c, fluid-general Schroeder frequency f_S,
  ## and mixing time t_mix for a shoebox enclosure.
  let nb = clamp(nBands, 1, MaxReverbBands)
  result.nBands = nb
  let lx = max(float64(box.bMax.x) - float64(box.bMin.x), 1e-9)
  let ly = max(float64(box.bMax.y) - float64(box.bMin.y), 1e-9)
  let lz = max(float64(box.bMax.z) - float64(box.bMin.z), 1e-9)
  let vol = lx * ly * lz
  let areas = [ly * lz, ly * lz, lx * lz, lx * lz, lx * ly, lx * ly]
  let sTot = 2.0 * (lx * ly + ly * lz + lx * lz)
  let mfp = 4.0 * vol / sTot
  result.volume = vol
  result.surfaceArea = sTot
  result.meanFreePath = mfp
  let ln1e6 = ln(1.0e6)
  for b in 0 ..< nb:
    let cB = if b < cSoundArr.len: max(cSoundArr[b], 1.0) else: 343.0
    let zB = if b < zFluidArr.len: max(zFluidArr[b], 1.0) else: 413.0
    let mB = if b < mAttenArr.len: max(mAttenArr[b], 0.0) else: 0.0
    var aSum = 0.0
    for f in 0 ..< 6:
      let aF =
        if box.faces[f].kind == awbAbsorption:
          clamp(float64(box.faces[f].alphaBand[b]), 0.0, 1.0)
        else:
          evalParisStatAbsorption(float64(box.faces[f].zWallReal[b]), zB)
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
    result.roomConst[b] =
      if aEyrEff < 0.999999:
        (sTot * aEyring + 4.0 * mB * vol) / max(1.0 - aBar, 1e-9)
      else:
        1e30
    result.critDist[b] = sqrt(max(result.roomConst[b], 0.0) / (16.0 * PI))
    result.schroederHz[b] =
      if result.rt60Eyring[b] < 1e29:
        sqrt((cB * cB * cB * result.rt60Eyring[b]) / (4.0 * ln1e6 * vol))
      else:
        0.0
    result.mixingTime[b] = sqrt(vol) / max(cB, 1.0)

func initDiffuseReverbTank*(nBands: int; gammaArr: openArray[float64]; dtBin: float64): DiffuseReverbTank =
  let nb = clamp(nBands, 1, MaxReverbBands)
  result.nBands = nb
  result.dtBin = max(dtBin, 1e-12)
  result.lastDrainedBin = -1
  for b in 0 ..< nb:
    let g = if b < gammaArr.len: max(gammaArr[b], 0.0) else: 0.0
    result.decayFactor[b] = exp(-g * result.dtBin)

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

func imageSourceCount*(maxOrder: int): int {.inline.} =
  ## Exact count of 3D L1-ball shoebox image sources for |nx|+|ny|+|nz| <= K.
  let k = max(maxOrder, 0)
  (4 * k * k * k + 8 * k) div 3 + 2 * k * k + 1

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

func foldCoord1D*(u, bMin, bMax: float64): float64 {.inline.} =
  let l = bMax - bMin
  if l <= 0.0: return bMin
  let rel = (u - bMin) / l
  let cell = int(floor(rel))
  let frac = rel - float64(cell)
  if (cell and 1) == 0: bMin + frac * l else: bMax - frac * l

func buildShoeboxFoldedPath*[T: SomeFloat](
  srcPos, rcvPos, bMin, bMax: ReverbVec3[T];
  nx, ny, nz: int;
  pts: var array[MaxFoldedWaypoints, ReverbVec3[T]];
): int =
  ## Reconstructs the exact interior piecewise-linear reflection path
  ## P_0 (= srcPos) -> P_1 -> ... -> P_k -> P_{k+1} (= rcvPos) inside [bMin, bMax]
  ## for shoebox image index (nx, ny, nz). Returns the number of waypoints (k + 2).
  let sImgX = mirrorCoord1D(float64(srcPos.x), float64(bMin.x), float64(bMax.x), nx)
  let sImgY = mirrorCoord1D(float64(srcPos.y), float64(bMin.y), float64(bMax.y), ny)
  let sImgZ = mirrorCoord1D(float64(srcPos.z), float64(bMin.z), float64(bMax.z), nz)
  let dx = float64(rcvPos.x) - sImgX
  let dy = float64(rcvPos.y) - sImgY
  let dz = float64(rcvPos.z) - sImgZ
  let lx = max(float64(bMax.x) - float64(bMin.x), 1e-12)
  let ly = max(float64(bMax.y) - float64(bMin.y), 1e-12)
  let lz = max(float64(bMax.z) - float64(bMin.z), 1e-12)

  var ts: array[MaxIsmOrder, float64]
  var nCross = 0

  template collectAxis(nIdx: int; sImgA, dA, bMinA, lA: float64) =
    if nIdx != 0 and abs(dA) > 1e-15:
      let loM = if nIdx > 0: 1 else: nIdx + 1
      let hiM = if nIdx > 0: nIdx else: 0
      for m in loM .. hiM:
        if nCross < MaxIsmOrder:
          let planeA = bMinA + float64(m) * lA
          let t = (planeA - sImgA) / dA
          if t > 1e-9 and t < 1.0 - 1e-9:
            ts[nCross] = t
            inc nCross

  collectAxis(nx, sImgX, dx, float64(bMin.x), lx)
  collectAxis(ny, sImgY, dy, float64(bMin.y), ly)
  collectAxis(nz, sImgZ, dz, float64(bMin.z), lz)

  # Insertion sort ascending t in (0, 1)
  for i in 1 ..< nCross:
    let key = ts[i]
    var j = i - 1
    while j >= 0 and ts[j] > key:
      ts[j + 1] = ts[j]
      dec j
    ts[j + 1] = key

  pts[0] = srcPos
  var cnt = 1
  for i in 0 ..< nCross:
    let t = ts[i]
    let px = foldCoord1D(sImgX + t * dx, float64(bMin.x), float64(bMax.x))
    let py = foldCoord1D(sImgY + t * dy, float64(bMin.y), float64(bMax.y))
    let pz = foldCoord1D(sImgZ + t * dz, float64(bMin.z), float64(bMax.z))
    pts[cnt] = ReverbVec3[T](x: T(px), y: T(py), z: T(pz))
    inc cnt
  pts[cnt] = rcvPos
  cnt + 1

func rayIntersectsQuadPatch*[T: SomeFloat](
  a, b: ReverbVec3[T];
  patch: AcousticWallPatch[T];
  hitT: var float64;
  hitPos: var ReverbVec3[T];
): bool =
  ## Borish (1984) segment-quad intersection test with endpoint tolerance.
  let d = b - a
  let denom = float64(rvDot(d, patch.normal))
  if abs(denom) < 1e-12: return false
  let t = float64(rvDot(patch.center - a, patch.normal)) / denom
  if t <= 1e-7 or t >= 1.0 - 1e-7: return false
  let p = a + d * T(t)
  let rel = p - patch.center
  let u = float64(rvDot(rel, patch.tangentU))
  let v = float64(rvDot(rel, patch.tangentV))
  if abs(u) <= float64(patch.halfU) + 1e-9 and abs(v) <= float64(patch.halfV) + 1e-9:
    hitT = t
    hitPos = p
    return true
  false

func computeSchroederMetrics*(
  eSel: openArray[float64];
  dtBin: float64;
  directBin: int = 0;
): SchroederMetrics =
  ## ISO 3382-1 Schroeder (1965) backward-integrated Energy Decay Curve (EDC)
  ## returning EDT, T20, T30, C80 (dB), D50, and linear-regression R^2 values.
  let n = eSel.len
  if n <= directBin + 4 or dtBin <= 0.0: return
  let m = n - directBin
  var edc = newSeq[float64](m)
  var acc = 0.0
  for i in countdown(n - 1, directBin):
    acc += max(eSel[i], 0.0)
    edc[i - directBin] = acc
  let e0 = edc[0]
  if e0 <= 1e-60: return
  var db = newSeq[float64](m)
  for i in 0 ..< m:
    db[i] = if edc[i] > 1e-60: 10.0 * log10(edc[i] / e0) else: -300.0

  func fitRange(dbArr: openArray[float64]; dt, hiDb, loDb: float64): tuple[rt60: float64, r2: float64, ok: bool] =
    var cnt = 0
    var sx, sy, sxx, sxy, syy = 0.0
    for i in 0 ..< dbArr.len:
      if dbArr[i] <= hiDb and dbArr[i] >= loDb:
        let x = float64(i) * dt
        let y = dbArr[i]
        sx += x; sy += y; sxx += x * x; sxy += x * y; syy += y * y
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

  let fEdt = fitRange(db, dtBin, 0.0, -10.0)
  let f20 = fitRange(db, dtBin, -5.0, -25.0)
  let f30 = fitRange(db, dtBin, -5.0, -35.0)
  let k50 = min(m - 1, int(round(0.050 / dtBin)))
  let k80 = min(m - 1, int(round(0.080 / dtBin)))
  let eEarly50 = e0 - edc[k50]
  let eEarly80 = e0 - edc[k80]
  let eLate80 = max(edc[k80], 1e-60)
  result.edt = fEdt.rt60
  result.t20 = f20.rt60
  result.r2T20 = f20.r2
  result.t30 = f30.rt60
  result.r2T30 = f30.r2
  result.d50 = clamp(eEarly50 / e0, 0.0, 1.0)
  result.c80Db = 10.0 * log10(max(eEarly80, 1e-60) / eLate80)
  result.valid = f20.ok

# Slice 38 (v1.1.0): Optional Elastic-Wall Vibro-Acoustic Absorption
func evalEffectiveVibroWallAlpha*(alphaBase, tauField: float64): float64 {.inline.} =
  ## Effective wall absorption when an elastic wall transmits a fraction `tauField`
  ## of the incident diffuse sound energy (e.g. from field-incidence transmission loss):
  ##   alpha_eff = 1 - (1 - alpha_base) * (1 - tau_field)
  ## With tauField = 0 the base absorption is returned unchanged, so existing
  ## `computeShoeboxReverbMetrics` defaults are unaffected.
  let a = clamp(alphaBase, 0.0, 1.0)
  let t = clamp(tauField, 0.0, 1.0)
  clamp(1.0 - (1.0 - a) * (1.0 - t), 0.0, 1.0)
