## Cycle 52 (Slot 0) Follow-Up Prototype:
## Akinci et al. (2012) boundary-particle volume psi_b in 3D PBF & XPBD-PBF:
## verifying volume conservation (H = 0.50 m), zero wall-collapse (dMin/dx),
## hydrostatic pressure profile P(y) vs rho0*g*(H - y), and dt-invariance.

import std/[math, monotimes, times, strformat]

type
  Vec3[T: SomeFloat] = object
    x, y, z: T

  KernelKind = enum
    kkPoly6Spiky
    kkCubicSpline
    kkWendlandC2

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func vadd[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func vsub[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func vmul[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func lenSq[T: SomeFloat](a: Vec3[T]): T {.inline.} = a.x * a.x + a.y * a.y + a.z * a.z
func vlen[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(a.lenSq)

type
  KernelPrecomp[T: SomeFloat] = object
    h, h2, invH: T
    poly6C, spikyGradC: T
    cubicC, cubicGradC: T
    wendlandC, wendlandGradC: T

func initKernelPrecomp[T: SomeFloat](h: T): KernelPrecomp[T] =
  let piT = T(PI)
  let h2 = h * h
  let h3 = h2 * h
  let h5 = h3 * h2
  let h6 = h3 * h3
  let h9 = h6 * h3
  result.h = h
  result.h2 = h2
  result.invH = T(1) / h
  result.poly6C = T(315) / (T(64) * piT * h9)
  result.spikyGradC = T(-45) / (piT * h6)
  result.cubicC = T(8) / (piT * h3)
  result.cubicGradC = T(48) / (piT * h3 * h)
  result.wendlandC = T(21) / (T(2) * piT * h3)
  result.wendlandGradC = T(-210) / (piT * h5)

func evalW[T: SomeFloat](kp: KernelPrecomp[T]; kk: KernelKind; r2, r: T): T {.inline.} =
  case kk
  of kkPoly6Spiky:
    if r2 >= kp.h2: return T(0)
    let d = kp.h2 - r2
    kp.poly6C * d * d * d
  of kkCubicSpline:
    let q = r * kp.invH
    if q >= T(1): return T(0)
    if q <= T(0.5):
      let q2 = q * q
      kp.cubicC * (T(6) * (q2 * q - q2) + T(1))
    else:
      let d = T(1) - q
      kp.cubicC * (T(2) * d * d * d)
  of kkWendlandC2:
    let q = r * kp.invH
    if q >= T(1): return T(0)
    let d = T(1) - q
    let d2 = d * d
    kp.wendlandC * (d2 * d2) * (T(1) + T(4) * q)

func evalGradW[T: SomeFloat](kp: KernelPrecomp[T]; kk: KernelKind; rVec: Vec3[T]; r: T): Vec3[T] {.inline.} =
  case kk
  of kkPoly6Spiky:
    if r <= T(1e-12) or r >= kp.h: return v3(T(0), T(0), T(0))
    let d = kp.h - r
    vmul(rVec, kp.spikyGradC * d * d / r)
  of kkCubicSpline:
    let q = r * kp.invH
    if r <= T(1e-12) or q >= T(1): return v3(T(0), T(0), T(0))
    if q <= T(0.5): vmul(rVec, kp.cubicGradC * q * (T(3) * q - T(2)) / r)
    else:
      let d = T(1) - q
      vmul(rVec, kp.cubicGradC * (-(d * d)) / r)
  of kkWendlandC2:
    let q = r * kp.invH
    if q >= T(1): return v3(T(0), T(0), T(0))
    let d = T(1) - q
    vmul(rVec, kp.wendlandGradC * d * d * d)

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
  queryPts: openArray[Vec3[T]];
  targetPts: openArray[Vec3[T]];
  h: T;
  skipSelf: bool;
  offsets: var seq[int32];
  indices: var seq[int32];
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

proc generateBoxBoundaryParticles(nx, ny, nz: int; sp: float64; layers: int = 2): seq[Vec3[float64]] =
  ## Generates `layers` thick static boundary shell around [0, nx*sp] x [0, ny*sp] x [0, nz*sp] (open top).
  let lx = -layers ..< nx + layers
  let ly = -layers ..< ny + 2
  let lz = -layers ..< nz + layers
  for iy in ly:
    for iz in lz:
      for ix in lx:
        let inside = (ix >= 0 and ix < nx and iy >= 0 and iz >= 0 and iz < nz)
        if not inside:
          result.add(v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp))

proc runAkinciHydrostatic(kk: KernelKind; useXpbd: bool; dt: float64; substeps: int; label: string) =
  let nx = 8; let ny = 8; let nz = 8 # 512 fluid particles, H_target = 0.40 m
  let sp = 0.05
  let rho0 = 1000.0
  let h = 2.1 * sp
  let kp = initKernelPrecomp(h)
  let m = rho0 * sp * sp * sp
  let invRho0 = 1.0 / rho0
  let wSelf = kp.evalW(kk, 0.0, 0.0)

  # Fluid particles in [0, 0.4]^3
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

  # Akinci (2012) static boundary particles + precomputed boundary mass psi_b = rho0 / sum_k W(x_b - x_k)
  let bPos = generateBoxBoundaryParticles(nx, ny, nz, sp, layers = 2)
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
      let rVec = vsub(bPos[i], bPos[j])
      let r2 = rVec.lenSq
      wSum += kp.evalW(kk, r2, sqrt(r2))
    bPsi[i] = rho0 / wSum

  var fGrid = initHashGrid(h, nf)
  var ffOff, ffIdx, fbOff, fbIdx: seq[int32]
  let boxMin = v3(0.0, 0.0, 0.0)
  let boxMax = v3(float64(nx) * sp, 1.5, float64(nz) * sp)
  let gAcc = -9.81
  let iters = 6
  let compliance = 1e-8
  let eps = 50.0
  let subDt = dt / float64(substeps)
  let alphaTilde = compliance / (subDt * subDt)
  let nFrames = 180 # 3.0 seconds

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
        for i in 0 ..< nf:
          let pi = pred[i]
          var rhoI = m * wSelf
          var gradI = v3(0.0, 0.0, 0.0)
          var sumGradSq = 0.0
          # Fluid neighbors
          for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
            let j = int(ffIdx[k])
            let rVec = vsub(pi, pred[j])
            let r2 = rVec.lenSq
            let r = sqrt(r2)
            rhoI += m * kp.evalW(kk, r2, r)
            let g = vmul(kp.evalGradW(kk, rVec, r), m * invRho0)
            gradI = vadd(gradI, g)
            sumGradSq += g.lenSq
          # Akinci boundary neighbors (infinite mass => only contribute to grad_i, not grad_b!)
          for k in int(fbOff[i]) ..< int(fbOff[i + 1]):
            let b = int(fbIdx[k])
            let rVec = vsub(pi, bPos[b])
            let r2 = rVec.lenSq
            let r = sqrt(r2)
            rhoI += bPsi[b] * kp.evalW(kk, r2, r)
            let g = vmul(kp.evalGradW(kk, rVec, r), bPsi[b] * invRho0)
            gradI = vadd(gradI, g)
          sumGradSq += gradI.lenSq
          rho[i] = rhoI
          let ci = max(0.0, rhoI * invRho0 - 1.0)
          if not useXpbd:
            dLam[i] = -ci / (sumGradSq + eps)
            lam[i] += dLam[i]
          else:
            let denom = sumGradSq + alphaTilde + 1e-6
            var dl = -(ci + alphaTilde * lam[i]) / denom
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
            let r = sqrt(rVec.lenSq)
            dpi = vadd(dpi, vmul(kp.evalGradW(kk, rVec, r), (li + dLam[j]) * m * invRho0))
          for k in int(fbOff[i]) ..< int(fbOff[i + 1]):
            let b = int(fbIdx[k])
            let rVec = vsub(pi, bPos[b])
            let r = sqrt(rVec.lenSq)
            dpi = vadd(dpi, vmul(kp.evalGradW(kk, rVec, r), li * bPsi[b] * invRho0))
          dp[i] = dpi

        for i in 0 ..< nf:
          pred[i] = vadd(pred[i], dp[i])

      let invDt = 1.0 / subDt
      for i in 0 ..< nf: vel[i] = vmul(vsub(pred[i], pos[i]), invDt)
      # XSPH viscosity (c = 0.02)
      for i in 0 ..< nf:
        let pi = pred[i]
        let vi = vel[i]
        var dv = v3(0.0, 0.0, 0.0)
        for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
          let j = int(ffIdx[k])
          let rVec = vsub(pi, pred[j])
          let r2 = rVec.lenSq
          let w = kp.evalW(kk, r2, sqrt(r2))
          dv = vadd(dv, vmul(vsub(vel[j], vi), m / max(rho[j], rho0 * 0.5) * w))
        dp[i] = vadd(vi, vmul(dv, 0.02))
      for i in 0 ..< nf:
        vel[i] = dp[i]
        pos[i] = pred[i]

  # Diagnostics: H, interior rho err, dMin/dx, KE, and hydrostatic pressure P(y) = -rho0 * lam_total / subDt^2
  var maxY = 0.0; var sumRhoErr = 0.0; var maxRhoErr = 0.0; var nInt = 0
  var ke = 0.0; var minDist = 1e9
  for i in 0 ..< nf:
    ke += 0.5 * m * vel[i].lenSq
    if pos[i].y > maxY: maxY = pos[i].y
    if pos[i].y > 0.05 and pos[i].y < 0.30:
      let re = abs(rho[i] - rho0) / rho0
      sumRhoErr += re
      if re > maxRhoErr: maxRhoErr = re
      inc nInt
    for k in int(ffOff[i]) ..< int(ffOff[i + 1]):
      let j = int(ffIdx[k])
      let d = vsub(pos[i], pos[j]).vlen
      if d < minDist: minDist = d
  let meanErr = if nInt > 0: sumRhoErr / float64(nInt) else: 0.0
  # Hydrostatic pressure regression: P_i = -(m / V_0) * (lam_i / subDt^2) -> in PBF, delta_x = (m/rho0)*lam*gradW
  # Since a_i = -gradP / rho0 and delta_x = a_i * subDt^2 => P_i = -rho0 * lam_i / subDt^2 (with m/rho0 = V_0)
  # Actually exact PBF-to-pressure scaling: gradP/rho0 = -(1/subDt^2)*sum (lam_i+lam_j)*(m/rho0)*gradW => P_i = -rho0 * lam_i / subDt^2
  let hSurface = maxY + 0.5 * sp
  var pErrSum = 0.0; var pRefSum = 0.0; var nP = 0
  for i in 0 ..< nf:
    if pos[i].y > 0.06 and pos[i].y < 0.28:
      let pMeas = -rho0 * lam[i] / (subDt * subDt)
      let pRef = rho0 * 9.81 * (hSurface - pos[i].y)
      pErrSum += abs(pMeas - pRef)
      pRefSum += pRef
      inc nP
  let pRelErr = if pRefSum > 0.0: pErrSum / pRefSum else: 1.0
  echo fmt"  {label:<34} | H={hSurface:.3f}m (ref 0.400) | rhoErr={meanErr*100:4.2f}% (max {maxRhoErr*100:4.2f}%) | dMin/dx={minDist/sp:.3f} | KE={ke:.2e} | P_err={pRelErr*100:4.1f}%"

when isMainModule:
  echo "=== Akinci (2012) Boundary-Particle Hydrostatic Tank (8x8x8=512 fluid, 2-layer walls, f64, 3.0s) ==="
  runAkinciHydrostatic(kkPoly6Spiky, false, 1.0/60.0, 2, "Poly6+Spiky PBF (2 sub)")
  runAkinciHydrostatic(kkCubicSpline, false, 1.0/60.0, 2, "CubicSpline PBF (2 sub)")
  runAkinciHydrostatic(kkWendlandC2, false, 1.0/60.0, 2, "WendlandC2 PBF (2 sub)")
  runAkinciHydrostatic(kkWendlandC2, true,  1.0/60.0, 2, "WendlandC2 XPBD-PBF (2 sub,60Hz)")
  runAkinciHydrostatic(kkWendlandC2, true,  1.0/60.0, 4, "WendlandC2 XPBD-PBF (4 sub,60Hz)")
  runAkinciHydrostatic(kkCubicSpline, true, 1.0/60.0, 2, "CubicSpline XPBD-PBF (2 sub,60Hz)")