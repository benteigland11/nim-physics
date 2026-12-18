## Cycle 53 (Slot 1) Prototype 1B:
## Testing exact Neumann-consistent denominator S_i^Neumann = w_i * (grad_i . gradTilde_i) + sum_j w_j |grad_j|^2
## + Jacobi under-relaxation omega + layer-by-layer hydrostatic P(y) vs rho0 * g * (H - y).

import std/[math, monotimes, times, strformat]

type
  Vec3[T: SomeFloat] = object
    x, y, z: T

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func vadd[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func vsub[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func vmul[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func vdot[T: SomeFloat](a, b: Vec3[T]): T {.inline.} = a.x * b.x + a.y * b.y + a.z * b.z
func lenSq[T: SomeFloat](a: Vec3[T]): T {.inline.} = a.x * a.x + a.y * a.y + a.z * a.z
func vlen[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(a.lenSq)

type
  WendlandC2[T: SomeFloat] = object
    h, h2, invH, cW, cGradW: T

func initWendlandC2[T: SomeFloat](h: T): WendlandC2[T] =
  let piT = T(PI)
  let h2 = h * h
  let h3 = h2 * h
  let h5 = h3 * h2
  WendlandC2[T](
    h: h, h2: h2, invH: T(1) / h,
    cW: T(21) / (T(2) * piT * h3),
    cGradW: T(-210) / (piT * h5)
  )

func evalW[T: SomeFloat](k: WendlandC2[T]; r: T): T {.inline.} =
  let q = r * k.invH
  if q >= T(1): return T(0)
  let d = T(1) - q
  let d2 = d * d
  k.cW * (d2 * d2) * (T(1) + T(4) * q)

func evalGradW[T: SomeFloat](k: WendlandC2[T]; rVec: Vec3[T]; r: T): Vec3[T] {.inline.} =
  let q = r * k.invH
  if q >= T(1): return v3(T(0), T(0), T(0))
  let d = T(1) - q
  vmul(rVec, k.cGradW * d * d * d)

type
  HashGrid[T: SomeFloat] = object
    invH: T
    tableSize: int
    cellStarts, entries, cellIdx, seenStamp: seq[int32]
    curStamp: int32

func hashCell(ix, iy, iz, tableSize: int): int {.inline.} =
  let h = (ix * 92837111) xor (iy * 689287499) xor (iz * 283923481)
  let m = h mod tableSize
  if m < 0: m + tableSize else: m

func initHashGrid[T: SomeFloat](h: T; maxPts: int): HashGrid[T] =
  let tSize = max(512, maxPts * 2)
  result.invH = T(1) / h
  result.tableSize = tSize
  result.cellStarts = newSeq[int32](tSize + 1)
  result.entries = newSeq[int32](maxPts)
  result.cellIdx = newSeq[int32](maxPts)
  result.seenStamp = newSeq[int32](maxPts)

proc rebuildGrid[T: SomeFloat](g: var HashGrid[T]; pts: openArray[Vec3[T]]) =
  let n = pts.len
  let tSize = g.tableSize
  let invH = g.invH
  for i in 0 .. tSize: g.cellStarts[i] = 0'i32
  for i in 0 ..< n:
    let hc = hashCell(int(floor(pts[i].x * invH)), int(floor(pts[i].y * invH)), int(floor(pts[i].z * invH)), tSize)
    g.cellIdx[i] = int32(hc)
    inc g.cellStarts[hc]
  var sum = 0'i32
  for i in 0 ..< tSize:
    let c = g.cellStarts[i]
    g.cellStarts[i] = sum
    sum += c
  g.cellStarts[tSize] = sum
  for i in 0 ..< n:
    let hc = int(g.cellIdx[i])
    let p = int(g.cellStarts[hc])
    g.entries[p] = int32(i)
    inc g.cellStarts[hc]
  for i in countdown(tSize, 1): g.cellStarts[i] = g.cellStarts[i - 1]
  g.cellStarts[0] = 0'i32

proc queryNeighbors[T: SomeFloat](
  g: var HashGrid[T];
  queryPts, targetPts: openArray[Vec3[T]];
  h: T; skipSelf: bool;
  offsets, indices: var seq[int32]
) =
  let nq = queryPts.len
  let nt = targetPts.len
  let tSize = g.tableSize
  let invH = g.invH
  let h2 = h * h
  offsets.setLen(nq + 1)
  indices.setLen(0)
  for i in 0 ..< nq:
    offsets[i] = int32(indices.len)
    inc g.curStamp
    if g.curStamp == high(int32):
      for k in 0 ..< nt: g.seenStamp[k] = 0'i32
      g.curStamp = 1'i32
    let stamp = g.curStamp
    let pi = queryPts[i]
    let ix0 = int(floor(pi.x * invH))
    let iy0 = int(floor(pi.y * invH))
    let iz0 = int(floor(pi.z * invH))
    for dz in -1 .. 1:
      for dy in -1 .. 1:
        for dx in -1 .. 1:
          let hc = hashCell(ix0 + dx, iy0 + dy, iz0 + dz, tSize)
          let s = int(g.cellStarts[hc])
          let e = int(g.cellStarts[hc + 1])
          for idx in s ..< e:
            let j = int(g.entries[idx])
            if (skipSelf and j == i) or g.seenStamp[j] == stamp: continue
            let d = vsub(pi, targetPts[j])
            if d.lenSq < h2:
              g.seenStamp[j] = stamp
              indices.add(int32(j))
  offsets[nq] = int32(indices.len)

proc generateBoxBoundary(nx, ny, nz: int; sp: float64; layers: int = 2): seq[Vec3[float64]] =
  let lx = -layers ..< nx + layers
  let ly = -layers ..< ny + 2
  let lz = -layers ..< nz + layers
  for iy in ly:
    for iz in lz:
      for ix in lx:
        let inside = (ix >= 0 and ix < nx and iy >= 0 and iz >= 0 and iz < nz)
        if not inside:
          result.add(v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp))

type SolverMode = enum smJacobi, smGaussSeidel

proc runCase(label: string; mode: SolverMode; iters, substeps: int; omega: float64; mirrorBoundary: bool; printProfile: bool = false) =
  let nx = 8; let ny = 8; let nz = 8
  let sp = 0.05
  let rho0 = 1000.0
  let h = 2.1 * sp
  let kp = initWendlandC2(h)
  let m = rho0 * sp * sp * sp
  let invM = 1.0 / m
  let invRho0 = 1.0 / rho0
  let wSelf = kp.evalW(0.0)
  let bMult = if mirrorBoundary: 2.0 else: 1.0

  var pos, pred, vel, dp: seq[Vec3[float64]]
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        pos.add(v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp))
  let nf = pos.len
  pred = pos
  vel = newSeq[Vec3[float64]](nf)
  dp = newSeq[Vec3[float64]](nf)
  var lam = newSeq[float64](nf)
  var dLam = newSeq[float64](nf)
  var rho = newSeq[float64](nf)

  let bPos = generateBoxBoundary(nx, ny, nz, sp, layers = 2)
  let nb = bPos.len
  var bGrid = initHashGrid(h, nb)
  bGrid.rebuildGrid(bPos)
  var bPsi = newSeq[float64](nb)
  var bOff, bIdx: seq[int32]
  bGrid.queryNeighbors(bPos, bPos, h, skipSelf = false, bOff, bIdx)
  for i in 0 ..< nb:
    var wSum = 0.0
    for k in int(bOff[i]) ..< int(bOff[i + 1]):
      let j = int(bIdx[k])
      wSum += kp.evalW(vsub(bPos[i], bPos[j]).vlen)
    bPsi[i] = rho0 / wSum

  var fGrid = initHashGrid(h, nf)
  var ffOff, ffIdx, fbOff, fbIdx: seq[int32]
  let boxMin = v3(0.0, 0.0, 0.0)
  let boxMax = v3(float64(nx) * sp, 1.5, float64(nz) * sp)
  let gAcc = -9.81
  let dt = 1.0 / 60.0
  let subDt = dt / float64(substeps)
  let nFrames = 180

  let t0 = getMonoTime()
  for frame in 0 ..< nFrames:
    for sub in 0 ..< substeps:
      for i in 0 ..< nf:
        vel[i].y += gAcc * subDt
        pred[i] = vadd(pos[i], vmul(vel[i], subDt))
        if pred[i].x < boxMin.x: pred[i].x = boxMin.x
        elif pred[i].x > boxMax.x: pred[i].x = boxMax.x
        if pred[i].y < boxMin.y: pred[i].y = boxMin.y
        if pred[i].z < boxMin.z: pred[i].z = boxMin.z
        elif pred[i].z > boxMax.z: pred[i].z = boxMax.z

      fGrid.rebuildGrid(pred)
      fGrid.queryNeighbors(pred, pred, h, skipSelf = true, ffOff, ffIdx)
      bGrid.queryNeighbors(pred, bPos, h, skipSelf = false, fbOff, fbIdx)

      for i in 0 ..< nf: lam[i] = 0.0
      for it in 0 ..< iters:
        case mode
        of smJacobi:
          for i in 0 ..< nf:
            let pi = pred[i]
            var rhoI = m * wSelf
            var gradF = v3(0.0, 0.0, 0.0)
            var gradB = v3(0.0, 0.0, 0.0)
            var sumGradSq = 0.0
            for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
              let j = int(ffIdx[k])
              let rVec = vsub(pi, pred[j])
              let r = vlen(rVec)
              rhoI += m * kp.evalW(r)
              let g = vmul(kp.evalGradW(rVec, r), m * invRho0)
              gradF = vadd(gradF, g)
              sumGradSq += invM * g.lenSq
            for k in int(fbOff[i]) ..< int(fbOff[i + 1]):
              let b = int(fbIdx[k])
              let rVec = vsub(pi, bPos[b])
              let r = vlen(rVec)
              rhoI += bPsi[b] * kp.evalW(r)
              let g = vmul(kp.evalGradW(rVec, r), bPsi[b] * invRho0)
              gradB = vadd(gradB, g)
            let gradI = vadd(gradF, gradB)
            let gradTilde = vadd(gradF, vmul(gradB, bMult))
            # Exact first-order consistent denominator for Neumann boundary mirroring:
            sumGradSq += invM * max(gradI.lenSq, vdot(gradI, gradTilde))
            rho[i] = rhoI
            let ci = rhoI * invRho0 - 1.0
            if ci <= 0.0 and lam[i] >= 0.0:
              dLam[i] = 0.0
            else:
              let denom = sumGradSq + 1e-12
              var dl = -omega * ci / denom
              let newL = min(0.0, lam[i] + dl)
              dl = newL - lam[i]
              lam[i] = newL
              dLam[i] = dl

          for i in 0 ..< nf:
            let pi = pred[i]
            let li = dLam[i]
            var dpi = v3(0.0, 0.0, 0.0)
            for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
              let j = int(ffIdx[k])
              let rVec = vsub(pi, pred[j])
              let r = vlen(rVec)
              dpi = vadd(dpi, vmul(kp.evalGradW(rVec, r), (li + dLam[j]) * invRho0))
            for k in int(fbOff[i]) ..< int(fbOff[i + 1]):
              let b = int(fbIdx[k])
              let rVec = vsub(pi, bPos[b])
              let r = vlen(rVec)
              dpi = vadd(dpi, vmul(kp.evalGradW(rVec, r), bMult * li * bPsi[b] * invM * invRho0))
            dp[i] = dpi
          for i in 0 ..< nf: pred[i] = vadd(pred[i], dp[i])

        of smGaussSeidel:
          for i in 0 ..< nf:
            let pi = pred[i]
            var rhoI = m * wSelf
            var gradF = v3(0.0, 0.0, 0.0)
            var gradB = v3(0.0, 0.0, 0.0)
            var sumGradSq = 0.0
            for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
              let j = int(ffIdx[k])
              let rVec = vsub(pi, pred[j])
              let r = vlen(rVec)
              rhoI += m * kp.evalW(r)
              let g = vmul(kp.evalGradW(rVec, r), m * invRho0)
              gradF = vadd(gradF, g)
              sumGradSq += invM * g.lenSq
            for k in int(fbOff[i]) ..< int(fbOff[i + 1]):
              let b = int(fbIdx[k])
              let rVec = vsub(pi, bPos[b])
              let r = vlen(rVec)
              rhoI += bPsi[b] * kp.evalW(r)
              let g = vmul(kp.evalGradW(rVec, r), bPsi[b] * invRho0)
              gradB = vadd(gradB, g)
            let gradI = vadd(gradF, gradB)
            let gradTilde = vadd(gradF, vmul(gradB, bMult))
            sumGradSq += invM * max(gradI.lenSq, vdot(gradI, gradTilde))
            rho[i] = rhoI
            let ci = rhoI * invRho0 - 1.0
            if ci <= 0.0 and lam[i] >= 0.0: continue
            let denom = sumGradSq + 1e-12
            var dl = -omega * ci / denom
            let newL = min(0.0, lam[i] + dl)
            dl = newL - lam[i]
            lam[i] = newL
            if dl == 0.0: continue
            pred[i] = vadd(pred[i], vmul(gradTilde, invM * dl))
            for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
              let j = int(ffIdx[k])
              let rVec = vsub(pi, pred[j])
              let r = vlen(rVec)
              pred[j] = vadd(pred[j], vmul(kp.evalGradW(rVec, r), -dl * invRho0))

      let invDt = 1.0 / subDt
      for i in 0 ..< nf: vel[i] = vmul(vsub(pred[i], pos[i]), invDt)
      for i in 0 ..< nf:
        let pi = pred[i]
        let vi = vel[i]
        var dv = v3(0.0, 0.0, 0.0)
        for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
          let j = int(ffIdx[k])
          let rVec = vsub(pi, pred[j])
          let w = kp.evalW(vlen(rVec))
          dv = vadd(dv, vmul(vsub(vel[j], vi), m / max(rho[j], rho0 * 0.5) * w))
        dp[i] = vadd(vi, vmul(dv, 0.02))
      for i in 0 ..< nf:
        vel[i] = dp[i]
        pos[i] = pred[i]

  let elapsedMs = float64(inNanoseconds(getMonoTime() - t0)) / 1e6 / float64(nFrames)
  var maxY = 0.0; var sumRhoErr = 0.0; var nInt = 0; var ke = 0.0
  for i in 0 ..< nf:
    ke += 0.5 * m * vel[i].lenSq
    if pos[i].y > maxY: maxY = pos[i].y
    if pos[i].y > 0.05 and pos[i].y < 0.30:
      sumRhoErr += abs(rho[i] - rho0) / rho0
      inc nInt
  let meanErr = if nInt > 0: sumRhoErr / float64(nInt) else: 0.0
  let hSurface = maxY + 0.5 * sp
  var pErrInt = 0.0; var pRefInt = 0.0
  var pErrAll = 0.0; var pRefAll = 0.0
  var pBotSum = 0.0; var pBotRef = 0.0
  for i in 0 ..< nf:
    let pMeas = -rho0 * lam[i] / (m * subDt * subDt)
    let pRef = rho0 * 9.81 * max(0.0, hSurface - pos[i].y)
    if pos[i].y > 0.06 and pos[i].y < 0.28:
      pErrInt += abs(pMeas - pRef); pRefInt += pRef
    if pos[i].y > 0.01 and pos[i].y < 0.32:
      pErrAll += abs(pMeas - pRef); pRefAll += pRef
    if pos[i].y < 0.06:
      pBotSum += pMeas; pBotRef += pRef
  echo fmt"  {label:<38} | {elapsedMs:5.2f}ms | H={hSurface:.3f} | rho={meanErr*100:4.2f}% | KE={ke:.1e} | P_int={pErrInt/pRefInt*100:4.1f}% | P_all={pErrAll/pRefAll*100:4.1f}% | Pbot/ref={pBotSum/pBotRef:.2f}"
  if printProfile:
    echo "    Layer profile (y_bin -> P_meas vs P_ref = rho0*g*(H-y)):"
    for bin in 0 ..< 8:
      let yLo = float64(bin) * sp
      let yHi = yLo + sp
      var pm = 0.0; var pr = 0.0; var cnt = 0
      for i in 0 ..< nf:
        if pos[i].y >= yLo and pos[i].y < yHi:
          pm += -rho0 * lam[i] / (m * subDt * subDt)
          pr += rho0 * 9.81 * max(0.0, hSurface - pos[i].y)
          inc cnt
      if cnt > 0:
        pm /= float64(cnt); pr /= float64(cnt)
        echo fmt"      layer {bin} y~{yLo+0.5*sp:.3f}m (n={cnt:2}): P_meas={pm:7.1f} Pa | P_ref={pr:7.1f} Pa | ratio={pm/max(pr,1.0):.3f}"

when isMainModule:
  echo "=== Exact Neumann Denominator S_i^Neumann Hydrostatic Profile (8x8x8=512, f64, 3.0s) ==="
  runCase("Jacobi  6it 2sub w=0.50 lam_b=0",   smJacobi,       6, 2, 0.50, false)
  runCase("Jacobi 12it 2sub w=0.50 lam_b=0",   smJacobi,      12, 2, 0.50, false)
  runCase("Jacobi  6it 2sub w=0.50 lam_b=li",  smJacobi,       6, 2, 0.50, true)
  runCase("Jacobi 12it 2sub w=0.50 lam_b=li",  smJacobi,      12, 2, 0.50, true)
  runCase("Jacobi 24it 2sub w=0.50 lam_b=li",  smJacobi,      24, 2, 0.50, true,  printProfile = true)
  runCase("GS      6it 2sub w=1.00 lam_b=li",  smGaussSeidel,  6, 2, 1.00, true)
  runCase("GS     12it 2sub w=1.00 lam_b=li",  smGaussSeidel, 12, 2, 1.00, true)
  runCase("GS     24it 2sub w=1.00 lam_b=li",  smGaussSeidel, 24, 2, 1.00, true,  printProfile = true)
  runCase("GS     24it 2sub w=1.00 lam_b=0",   smGaussSeidel, 24, 2, 1.00, false, printProfile = true)
