## Cycle 116 (Slot 0) Live Prototype v2: Full 3D Multi-Band Non-Gray WSGGM
## Dynamic BVH + Single-Pass Multi-Band DDA (transCur -= segAbs) + Per-Band Hottel-Gebhart +
## Positive-Majorant SPD Picard + Per-Band Flux-Limited P1 + Alloc/Determinism Audit.

import std/[math, times, strformat]
import ../../src/nim_physics/math/[vec3, quat, transform, aabb]
import ../../src/nim_physics/collision/[broadphase, queries]
import ../../src/nim_physics/fluid/[rheology, view_factors]
import ../../src/nim_physics/parallel/pool
import ../../src/nim_physics/determinism

const
  MaxWsggBands* = 4
  MaxWsggTotalBands* = 5

type
  WsggPresetKind* = enum
    wpkSmithCO2, wpkSmithR1, wpkSmithR2, wpkSmithH2ODilute, wpkSmithH2O1Atm, wpkCustom

  WsggModel*[T: SomeFloat] = object
    nAbsBands*: int
    kPress*: array[MaxWsggBands, T]
    bCoeff*: array[MaxWsggBands, array[4, float64]]
    tMinClamp*, tMaxClamp*: float64
    refPressureAtm*: T

func initWsggPreset*[T: SomeFloat](kind: WsggPresetKind; refPressureAtm: T = T(1.0)): WsggModel[T] =
  result.nAbsBands = 3
  result.tMinClamp = 600.0
  result.tMaxClamp = 2400.0
  result.refPressureAtm = max(T(0), refPressureAtm)
  case kind
  of wpkSmithCO2:
    result.kPress = [T(0.3966), T(15.64), T(394.3), T(0)]
    result.bCoeff[0] = [ 0.4334e-1,  2.620e-4, -1.560e-7,  2.565e-11]
    result.bCoeff[1] = [-0.4814e-1,  2.822e-4, -1.794e-7,  3.274e-11]
    result.bCoeff[2] = [ 0.5492e-1,  0.1087e-4, -0.3500e-7, 0.9123e-11]
  of wpkSmithR1:
    result.kPress = [T(0.4303), T(7.055), T(178.1), T(0)]
    result.bCoeff[0] = [ 5.150e-1, -2.303e-4,  0.9779e-7, -1.494e-11]
    result.bCoeff[1] = [ 0.7749e-1,  3.399e-4, -2.297e-7,  3.770e-11]
    result.bCoeff[2] = [ 1.907e-1, -1.824e-4,  0.5608e-7, -0.5122e-11]
  of wpkSmithR2:
    result.kPress = [T(0.4201), T(6.516), T(131.9), T(0)]
    result.bCoeff[0] = [ 6.508e-1, -5.551e-4,  3.029e-7, -5.353e-11]
    result.bCoeff[1] = [-0.2504e-1,  6.112e-4, -3.882e-7,  6.528e-11]
    result.bCoeff[2] = [ 2.718e-1, -3.118e-4,  1.221e-7, -1.612e-11]
  of wpkSmithH2ODilute:
    result.kPress = [T(0.4098), T(6.325), T(120.5), T(0)]
    result.bCoeff[0] = [ 5.977e-1, -5.119e-4,  3.042e-7, -5.564e-11]
    result.bCoeff[1] = [ 0.5677e-1,  3.333e-4, -1.967e-7,  2.718e-11]
    result.bCoeff[2] = [ 1.800e-1, -2.334e-4,  1.008e-7, -1.454e-11]
  of wpkSmithH2O1Atm:
    result.kPress = [T(0.4496), T(7.113), T(119.7), T(0)]
    result.bCoeff[0] = [ 6.324e-1, -8.358e-4,  6.135e-7, -13.03e-11]
    result.bCoeff[1] = [-0.2016e-1,  7.145e-4, -5.212e-7,  9.868e-11]
    result.bCoeff[2] = [ 3.500e-1, -5.040e-4,  2.425e-7, -3.888e-11]
  of wpkCustom:
    result.nAbsBands = 1
    result.kPress = [T(1.0), T(0), T(0), T(0)]
    result.bCoeff[0] = [1.0, 0.0, 0.0, 0.0]

func initWsggGrayExact*[T: SomeFloat](kappaGray: T): WsggModel[T] =
  result.nAbsBands = 1
  result.tMinClamp = 1.0
  result.tMaxClamp = 1e9
  result.refPressureAtm = T(1.0)
  result.kPress[0] = kappaGray
  result.bCoeff[0] = [1.0, 0.0, 0.0, 0.0]

func evalWsggWeights*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggTotalBands, float64] {.inline.} =
  let tc = clamp(tempK, m.tMinClamp, m.tMaxClamp)
  var sumAbs = 0.0
  for k in 0 ..< m.nAbsBands:
    let c = m.bCoeff[k]
    let ak = max(0.0, ((c[3] * tc + c[2]) * tc + c[1]) * tc + c[0])
    result[k + 1] = ak
    sumAbs += ak
  if sumAbs > 1.0:
    let invS = 1.0 / sumAbs
    for k in 1 .. m.nAbsBands: result[k] *= invS
    result[0] = 0.0
  else:
    result[0] = 1.0 - sumAbs

func evalWsggWeightDeriv*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggTotalBands, float64] {.inline.} =
  if tempK <= m.tMinClamp or tempK >= m.tMaxClamp: return
  let tc = tempK
  var sumD = 0.0
  for k in 0 ..< m.nAbsBands:
    let c = m.bCoeff[k]
    let ak = ((c[3] * tc + c[2]) * tc + c[1]) * tc + c[0]
    let dak = if ak > 0.0: (3.0 * c[3] * tc + 2.0 * c[2]) * tc + c[1] else: 0.0
    result[k + 1] = dak
    sumD += dak
  result[0] = -sumD

func evalWsggBandEmissive*[T: SomeFloat](m: WsggModel[T]; tempK: float64): array[MaxWsggTotalBands, float64] {.inline.} =
  let w = evalWsggWeights(m, tempK)
  let t2 = tempK * tempK
  let eb = StefanBoltzmannSigma * t2 * t2
  for k in 0 .. m.nAbsBands: result[k] = w[k] * eb

func evalWsggEdgeLinearization*[T: SomeFloat](
  m: WsggModel[T]; wBand: openArray[float64]; ti, tj: float64;
): tuple[gEff: float64, defectIJ: float64, exactFluxIJ: float64, nonMonotoneCount: int] {.inline.} =
  let ei = evalWsggBandEmissive(m, ti)
  let ej = evalWsggBandEmissive(m, tj)
  let dT = ti - tj
  let hGray = StefanBoltzmannSigma * (ti + tj) * (ti * ti + tj * tj)
  let tm = 0.5 * (ti + tj)
  let wMid = evalWsggWeights(m, tm)
  for k in 0 .. m.nAbsBands:
    let wk = wBand[k]
    if wk <= 0.0: continue
    let dE = ei[k] - ej[k]
    result.exactFluxIJ += wk * dE
    var hk: float64
    if abs(dT) > 1e-9:
      hk = dE / dT
    else:
      let dw = evalWsggWeightDeriv(m, tm)
      let tm3 = tm * tm * tm
      hk = StefanBoltzmannSigma * (4.0 * wMid[k] * tm3 + dw[k] * tm3 * tm)
    if hk >= 0.0:
      result.gEff += wk * hk
    else:
      inc result.nonMonotoneCount
      result.gEff += wk * max(0.0, wMid[k] * hGray)
  result.defectIJ = result.exactFluxIJ - result.gEff * dT

# Fast Single-Pass Multi-Band DDA using algebraic transCur -= segAbs (zero exp() for thin voxels!)
proc ddaAccumulateRayMultiBandFast*[T: SomeFloat](
  g: VoxelMediaGrid[T]; orig, dir: Vec3[T]; tHit: T;
  kPress: array[MaxWsggBands, T]; nAbsBands: int; mZones: int;
  zoneAlpha: var array[MaxWsggBands, array[MaxParticipatingZones, float64]];
  bandTrans: var array[MaxWsggBands, float64];
  bandSumAlpha: var array[MaxWsggBands, float64];
) {.inline.} =
  for b in 0 ..< nAbsBands:
    bandTrans[b] = 1.0
    bandSumAlpha[b] = 0.0
    for z in 0 ..< mZones: zoneAlpha[b][z] = 0.0
  let invDx = if abs(dir.x) > T(1e-12): T(1) / dir.x else: T(1e12)
  let invDy = if abs(dir.y) > T(1e-12): T(1) / dir.y else: T(1e12)
  let invDz = if abs(dir.z) > T(1e-12): T(1) / dir.z else: T(1e12)
  let tx1 = (g.bMin.x - orig.x) * invDx
  let tx2 = (g.bMax.x - orig.x) * invDx
  var t0 = max(T(0), min(tx1, tx2))
  var t1 = min(tHit, max(tx1, tx2))
  let ty1 = (g.bMin.y - orig.y) * invDy
  let ty2 = (g.bMax.y - orig.y) * invDy
  t0 = max(t0, min(ty1, ty2))
  t1 = min(t1, max(ty1, ty2))
  let tz1 = (g.bMin.z - orig.z) * invDz
  let tz2 = (g.bMax.z - orig.z) * invDz
  t0 = max(t0, min(tz1, tz2))
  t1 = min(t1, max(tz1, tz2))
  if t1 <= t0: return

  let p0 = orig + dir * t0
  var ix = clamp(int(floor((p0.x - g.bMin.x) * g.invCell.x)), 0, g.nx - 1)
  var iy = clamp(int(floor((p0.y - g.bMin.y) * g.invCell.y)), 0, g.ny - 1)
  var iz = clamp(int(floor((p0.z - g.bMin.z) * g.invCell.z)), 0, g.nz - 1)
  let stepX = if dir.x >= T(0): 1 else: -1
  let stepY = if dir.y >= T(0): 1 else: -1
  let stepZ = if dir.z >= T(0): 1 else: -1
  let cellX = T(1) / g.invCell.x
  let cellY = T(1) / g.invCell.y
  let cellZ = T(1) / g.invCell.z
  let nbx = g.bMin.x + T(ix + (if stepX > 0: 1 else: 0)) * cellX
  let nby = g.bMin.y + T(iy + (if stepY > 0: 1 else: 0)) * cellY
  let nbz = g.bMin.z + T(iz + (if stepZ > 0: 1 else: 0)) * cellZ
  var tMaxX = if abs(dir.x) > T(1e-12): t0 + (nbx - p0.x) * invDx else: T(1e30)
  var tMaxY = if abs(dir.y) > T(1e-12): t0 + (nby - p0.y) * invDy else: T(1e30)
  var tMaxZ = if abs(dir.z) > T(1e-12): t0 + (nbz - p0.z) * invDz else: T(1e30)
  let tDeltaX = if abs(dir.x) > T(1e-12): cellX * abs(invDx) else: T(1e30)
  let tDeltaY = if abs(dir.y) > T(1e-12): cellY * abs(invDy) else: T(1e30)
  let tDeltaZ = if abs(dir.z) > T(1e-12): cellZ * abs(invDz) else: T(1e30)

  var tCur = t0
  while tCur < t1:
    let tNext = min(t1, min(tMaxX, min(tMaxY, tMaxZ)))
    let ds = float64(tNext - tCur)
    if ds > 0.0:
      let cIdx = (iz * g.ny + iy) * g.nx + ix
      let pLoc = float64(g.kappa[cIdx])
      if pLoc > 0.0:
        let zid = int(g.zoneId[cIdx])
        let pDs = pLoc * ds
        for b in 0 ..< nAbsBands:
          let tr = bandTrans[b]
          if tr > 0.0:
            let aSeg = float64(absorptanceSafe(float64(kPress[b]) * pDs))
            let segAbs = tr * aSeg
            if zid >= 0 and zid < mZones: zoneAlpha[b][zid] += segAbs
            bandSumAlpha[b] += segAbs
            bandTrans[b] = max(0.0, tr - segAbs)
    tCur = tNext
    if tCur >= t1: break
    if tMaxX <= tMaxY and tMaxX <= tMaxZ:
      ix += stepX; tMaxX += tDeltaX
      if ix < 0 or ix >= g.nx: break
    elif tMaxY <= tMaxZ:
      iy += stepY; tMaxY += tDeltaY
      if iy < 0 or iy >= g.ny: break
    else:
      iz += stepZ; tMaxZ += tDeltaZ
      if iz < 0 or iz >= g.nz: break

proc runNonMonoAndSpeed[T: SomeFloat](label: string) =
  echo fmt"=== [{label}] EXP A: Forced Non-Monotone Band k=3 Stress (wpkSmithH2O1Atm @ 2340..2390 K) ==="
  let m = initWsggPreset[T](wpkSmithH2O1Atm, T(1.0))
  let areas = @[T(1), T(1)]
  let ems = @[T(0.85), T(0.75)]
  var sc: HottelZoneScratch
  var wSS, wSG, wGG, wSA, wGA: array[MaxWsggTotalBands, seq[T]]
  for k in 0 .. 3:
    let tau = if k == 0: 1.0 else: exp(-float64(m.kPress[k - 1]) * 1.0 * 0.5)
    let alp = if k == 0: 0.0 else: float64(absorptanceSafe(float64(m.kPress[k - 1]) * 1.0 * 0.5))
    doAssert buildHottelGebhartZeroAlloc(areas, ems, @[T(0), T(tau), T(tau), T(0)],
      @[T(alp), T(alp)], @[T(0), T(0)], 2, 1, wSS[k], wSG[k], wGG[k], wSA[k], wGA[k], sc)

  let cap = [3000.0, 3000.0, 800.0]
  let dt = 0.05
  let Tinit = [2390.0, 2340.0, 2365.0]
  var Tnext = Tinit
  var nonMonoHits = 0
  var iters = 0
  for it in 0 ..< 25:
    iters = it + 1
    var w12, w1g, w2g: array[MaxWsggTotalBands, float64]
    for k in 0 .. 3:
      w12[k] = float64(wSS[k][1]); w1g[k] = float64(wSG[k][0]); w2g[k] = float64(wSG[k][1])
    let e12 = evalWsggEdgeLinearization(m, w12, Tnext[0], Tnext[1])
    let e1g = evalWsggEdgeLinearization(m, w1g, Tnext[0], Tnext[2])
    let e2g = evalWsggEdgeLinearization(m, w2g, Tnext[1], Tnext[2])
    nonMonoHits += e12.nonMonotoneCount + e1g.nonMonotoneCount + e2g.nonMonotoneCount
    var A: array[3, array[3, float64]]
    var b: array[3, float64]
    for i in 0 ..< 3:
      A[i][i] = cap[i] / dt
      b[i] = (cap[i] / dt) * Tinit[i]
    template addE(u, v: int; g, d: float64) =
      A[u][u] += g; A[v][v] += g; A[u][v] -= g; A[v][u] -= g
      b[u] -= d; b[v] += d
    addE(0, 1, e12.gEff, e12.defectIJ)
    addE(0, 2, e1g.gEff, e1g.defectIJ)
    addE(1, 2, e2g.gEff, e2g.defectIJ)
    var Lc: array[3, array[3, float64]]
    for i in 0 ..< 3:
      for j in 0 .. i:
        var s = A[i][j]
        for p in 0 ..< j: s -= Lc[i][p] * Lc[j][p]
        doAssert (i != j or s > 0.0), "SPD violated!"
        Lc[i][j] = if i == j: sqrt(s) else: s / Lc[j][j]
    var y, x: array[3, float64]
    for i in 0 ..< 3:
      var s = b[i]
      for j in 0 ..< i: s -= Lc[i][j] * y[j]
      y[i] = s / Lc[i][i]
    for i in countdown(2, 0):
      var s = y[i]
      for j in i + 1 ..< 3: s -= Lc[j][i] * x[j]
      x[i] = s / Lc[i][i]
    var md = 0.0
    for i in 0 ..< 3: md = max(md, abs(x[i] - Tnext[i])); Tnext[i] = x[i]
    if md < 1e-12: break
  let e0 = cap[0]*Tinit[0] + cap[1]*Tinit[1] + cap[2]*Tinit[2]
  let e1 = cap[0]*Tnext[0] + cap[1]*Tnext[1] + cap[2]*Tnext[2]
  # Isothermal check at 1500 K
  var w1g: array[MaxWsggTotalBands, float64]
  for k in 0 .. 3: w1g[k] = float64(wSG[k][0])
  let iso = evalWsggEdgeLinearization(m, w1g, 1500.0, 1500.0)
  echo fmt"  iters={iters} nonMonoHits={nonMonoHits} (SPD preserved!) relFirstLaw={abs(e1-e0)/e0:.3e} isoFlux={iso.exactFluxIJ:.3e} isoDefect={iso.defectIJ:.3e}"

  # Fast DDA benchmark + alloc check
  var grid = initVoxelMediaGrid[T](16, 16, 16, 4, vec3(T(0), T(0), T(0)), vec3(T(2), T(2), T(2)))
  for iz in 0 ..< 16:
    for iy in 0 ..< 16:
      for ix in 0 ..< 16:
        let idx = (iz * 16 + iy) * 16 + ix
        grid.kappa[idx] = T(0.2 + 0.6 * (float64(iy) / 15.0))
        grid.zoneId[idx] = int32(iz div 4)
  var zA: array[MaxWsggBands, array[MaxParticipatingZones, float64]]
  var bT, bS: array[MaxWsggBands, float64]
  var maxTele = 0.0
  var acc = 0.0
  when defined(nimAllocStats):
    let aBefore = getAllocStats()
  let t0 = cpuTime()
  for r in 0 ..< 50_000:
    let f = float64(r) / 50_000.0
    let orig = vec3(T(0.05 + 1.9 * f), T(0.05), T(0.05 + 1.9 * (1.0 - f)))
    let dir = normalize(vec3(T(0.3 - 0.6 * f), T(0.9), T(0.4 * f - 0.2)))
    ddaAccumulateRayMultiBandFast(grid, orig, dir, T(3.0), m.kPress, 3, 4, zA, bT, bS)
    for b in 0 ..< 3:
      maxTele = max(maxTele, abs(bT[b] + bS[b] - 1.0))
      acc += bT[b]
  let dtFast = (cpuTime() - t0) * 1000.0
  when defined(nimAllocStats):
    let aAfter = getAllocStats()
    echo fmt"  Fast 1-pass DDA (50k rays, 3 bands): {dtFast:.2f} ms, maxTele={maxTele:.3e}, steadyAllocs={aAfter - aBefore}"
  else:
    echo fmt"  Fast 1-pass DDA (50k rays, 3 bands): {dtFast:.2f} ms, maxTele={maxTele:.3e}"
  var h = initStateHasher()
  h.update(Tnext[0]); h.update(Tnext[1]); h.update(Tnext[2]); h.update(acc)
  echo fmt"  Hash[{label}]: 0x{h.finish():016x}"

runNonMonoAndSpeed[float64]("f64")
runNonMonoAndSpeed[float32]("f32")
