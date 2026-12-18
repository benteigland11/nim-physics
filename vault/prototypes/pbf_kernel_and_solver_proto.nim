## Cycle 52 (Slot 0) Prototype:
## 3D Position-Based Fluids (PBF) / XPBD-PBF kernel, hydrostatic, dam-break,
## and spatial-hash vs Morton-sorted CSR neighbor-search benchmark.

import std/[math, monotimes, times, strformat, algorithm]

type
  Vec3[T: SomeFloat] = object
    x, y, z: T

  KernelKind = enum
    kkPoly6Spiky
    kkPoly6SpikyScorr
    kkCubicSpline
    kkWendlandC2

  SolverKind = enum
    skPbfStandard
    skXpbdPbf

func v3[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} = Vec3[T](x: x, y: y, z: z)
func vadd[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x + b.x, a.y + b.y, a.z + b.z)
func vsub[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func vmul[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} = v3(a.x * s, a.y * s, a.z * s)
func lenSq[T: SomeFloat](a: Vec3[T]): T {.inline.} = a.x * a.x + a.y * a.y + a.z * a.z
func vlen[T: SomeFloat](a: Vec3[T]): T {.inline.} = sqrt(a.lenSq)

# --- 3D SPH Kernels (support radius H, normalized q = r / H in [0, 1]) ---

func wPoly6[T: SomeFloat](r2, h, h2, coeff: T): T {.inline.} =
  if r2 >= h2: return T(0)
  let d = h2 - r2
  coeff * d * d * d

func gradWSpiky[T: SomeFloat](rVec: Vec3[T]; r, h, coeff: T): Vec3[T] {.inline.} =
  if r <= T(1e-12) or r >= h: return v3(T(0), T(0), T(0))
  let d = h - r
  vmul(rVec, coeff * d * d / r)

func wCubic[T: SomeFloat](r, invH, coeff: T): T {.inline.} =
  let q = r * invH
  if q >= T(1): return T(0)
  if q <= T(0.5):
    let q2 = q * q
    return coeff * (T(6) * (q2 * q - q2) + T(1))
  else:
    let d = T(1) - q
    return coeff * (T(2) * d * d * d)

func gradWCubic[T: SomeFloat](rVec: Vec3[T]; r, invH, gradCoeff: T): Vec3[T] {.inline.} =
  let q = r * invH
  if r <= T(1e-12) or q >= T(1): return v3(T(0), T(0), T(0))
  if q <= T(0.5):
    return vmul(rVec, gradCoeff * q * (T(3) * q - T(2)) / r)
  else:
    let d = T(1) - q
    return vmul(rVec, gradCoeff * (-(d * d)) / r)

func wWendlandC2[T: SomeFloat](r, invH, coeff: T): T {.inline.} =
  let q = r * invH
  if q >= T(1): return T(0)
  let d = T(1) - q
  let d2 = d * d
  coeff * (d2 * d2) * (T(1) + T(4) * q)

func gradWWendlandC2[T: SomeFloat](rVec: Vec3[T]; r, invH, gradCoeff: T): Vec3[T] {.inline.} =
  let q = r * invH
  if q >= T(1): return v3(T(0), T(0), T(0))
  let d = T(1) - q
  vmul(rVec, gradCoeff * d * d * d)

type
  KernelPrecomp[T: SomeFloat] = object
    h, h2, invH: T
    poly6C, spikyGradC: T
    cubicC, cubicGradC: T
    wendlandC, wendlandGradC: T
    scorrInvWdq: T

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
  let dq = T(0.2) * h
  let wdq = wPoly6(dq * dq, h, h2, result.poly6C)
  result.scorrInvWdq = T(1) / wdq

func evalW[T: SomeFloat](kp: KernelPrecomp[T]; kk: KernelKind; r2, r: T): T {.inline.} =
  case kk
  of kkPoly6Spiky, kkPoly6SpikyScorr: wPoly6(r2, kp.h, kp.h2, kp.poly6C)
  of kkCubicSpline: wCubic(r, kp.invH, kp.cubicC)
  of kkWendlandC2: wWendlandC2(r, kp.invH, kp.wendlandC)

func evalGradW[T: SomeFloat](kp: KernelPrecomp[T]; kk: KernelKind; rVec: Vec3[T]; r: T): Vec3[T] {.inline.} =
  case kk
  of kkPoly6Spiky, kkPoly6SpikyScorr: gradWSpiky(rVec, r, kp.h, kp.spikyGradC)
  of kkCubicSpline: gradWCubic(rVec, r, kp.invH, kp.cubicGradC)
  of kkWendlandC2: gradWWendlandC2(rVec, r, kp.invH, kp.wendlandGradC)

proc testKernels[T: SomeFloat](label: string) =
  let h = T(0.25)
  let kp = initKernelPrecomp(h)
  let nInt = 2000
  let dr = h / T(nInt)
  echo fmt"=== Kernel Verification ({label}, H={h}) ==="
  for kk in [kkPoly6Spiky, kkCubicSpline, kkWendlandC2]:
    var integral = T(0)
    for i in 0 .. nInt:
      let r = T(i) * dr
      let weight = if i == 0 or i == nInt: T(1) elif (i and 1) == 1: T(4) else: T(2)
      let w = kp.evalW(kk, r * r, r)
      integral += weight * T(4) * T(PI) * r * r * w
    integral *= dr / T(3)
    var maxGradErr = T(0)
    let eps = when T is float64: T(1e-6) else: T(1e-4)
    for q in [T(0.15), T(0.45), T(0.75)]:
      let rVec = v3(q * h * T(0.6), q * h * T(0.8), T(0))
      let r = rVec.vlen
      let gAnalytic = kp.evalGradW(kk, rVec, r)
      var gFd = v3(T(0), T(0), T(0))
      for axis in 0 .. 2:
        var rp = rVec
        var rm = rVec
        if axis == 0: rp.x += eps; rm.x -= eps
        elif axis == 1: rp.y += eps; rm.y -= eps
        else: rp.z += eps; rm.z -= eps
        let wp =
          if kk == kkPoly6Spiky:
            let d = h - rp.vlen
            if d > T(0): (T(15) / (T(PI) * h * h * h * h * h * h)) * d * d * d else: T(0)
          else:
            kp.evalW(kk, rp.lenSq, rp.vlen)
        let wm =
          if kk == kkPoly6Spiky:
            let d = h - rm.vlen
            if d > T(0): (T(15) / (T(PI) * h * h * h * h * h * h)) * d * d * d else: T(0)
          else:
            kp.evalW(kk, rm.lenSq, rm.vlen)
        let deriv = (wp - wm) / (T(2) * eps)
        if axis == 0: gFd.x = deriv
        elif axis == 1: gFd.y = deriv
        else: gFd.z = deriv
      let err = vsub(gAnalytic, gFd).vlen / max(T(1), gAnalytic.vlen)
      if err > maxGradErr: maxGradErr = err
    echo fmt"  {kk}: integral={integral:.12f} (err={abs(integral - T(1)):.2e}), maxRelGradErr={maxGradErr:.2e}"

type
  CsrHashGrid[T: SomeFloat] = object
    invH: T
    tableSize: int
    cellStarts: seq[int32]
    entries: seq[int32]
    cellIdx: seq[int32]
    nbrOffsets: seq[int32]
    nbrIndices: seq[int32]
    seenStamp: seq[int32]
    curStamp: int32

func hashCell(ix, iy, iz, tableSize: int): int {.inline.} =
  let h = (ix * 92837111) xor (iy * 689287499) xor (iz * 283923481)
  let m = h mod tableSize
  if m < 0: m + tableSize else: m

func initCsrGrid[T: SomeFloat](h: T; n: int): CsrHashGrid[T] =
  let tSize = max(256, n * 2)
  result.invH = T(1) / h
  result.tableSize = tSize
  result.cellStarts = newSeq[int32](tSize + 1)
  result.entries = newSeq[int32](n)
  result.cellIdx = newSeq[int32](n)
  result.nbrOffsets = newSeq[int32](n + 1)
  result.nbrIndices = newSeqOfCap[int32](n * 48)
  result.seenStamp = newSeq[int32](n)
  result.curStamp = 0'i32

proc buildNeighbors[T: SomeFloat](g: var CsrHashGrid[T]; pos: openArray[Vec3[T]]; h: T) =
  let n = pos.len
  let tSize = g.tableSize
  let invH = g.invH
  let h2 = h * h
  for i in 0 .. tSize: g.cellStarts[i] = 0'i32
  for i in 0 ..< n:
    let ix = int(floor(pos[i].x * invH))
    let iy = int(floor(pos[i].y * invH))
    let iz = int(floor(pos[i].z * invH))
    let hc = hashCell(ix, iy, iz, tSize)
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
  for i in countdown(tSize, 1):
    g.cellStarts[i] = g.cellStarts[i - 1]
  g.cellStarts[0] = 0'i32
  g.nbrIndices.setLen(0)
  for i in 0 ..< n:
    g.nbrOffsets[i] = int32(g.nbrIndices.len)
    inc g.curStamp
    if g.curStamp == high(int32):
      for k in 0 ..< n: g.seenStamp[k] = 0'i32
      g.curStamp = 1'i32
    let stamp = g.curStamp
    let pi = pos[i]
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
            if j == i or g.seenStamp[j] == stamp: continue
            let d = vsub(pi, pos[j])
            if d.lenSq < h2:
              g.seenStamp[j] = stamp
              g.nbrIndices.add(int32(j))
  g.nbrOffsets[n] = int32(g.nbrIndices.len)

type
  PbfSim[T: SomeFloat] = object
    pos, pred, vel, dp: seq[Vec3[T]]
    lambda, dLambda, rho: seq[T]
    mass, rho0: T
    kp: KernelPrecomp[T]
    grid: CsrHashGrid[T]
    boxMin, boxMax: Vec3[T]
    kk: KernelKind
    sk: SolverKind
    eps, compliance, xsphC, scorrK: T
    iters: int

proc initTankSim[T: SomeFloat](
  nx, ny, nz: int; spacing: T; boxMax: Vec3[T];
  kk: KernelKind; sk: SolverKind;
  iters: int = 4; eps: T = T(100.0); compliance: T = T(1e-6); xsphC: T = T(0.01);
): PbfSim[T] =
  let n = nx * ny * nz
  let rho0 = T(1000.0)
  let h = T(2.1) * spacing
  let mass = rho0 * spacing * spacing * spacing
  result.pos = newSeq[Vec3[T]](n)
  result.pred = newSeq[Vec3[T]](n)
  result.vel = newSeq[Vec3[T]](n)
  result.dp = newSeq[Vec3[T]](n)
  result.lambda = newSeq[T](n)
  result.dLambda = newSeq[T](n)
  result.rho = newSeq[T](n)
  result.mass = mass
  result.rho0 = rho0
  result.kp = initKernelPrecomp(h)
  result.grid = initCsrGrid(h, n)
  result.boxMin = v3(T(0), T(0), T(0))
  result.boxMax = boxMax
  result.kk = kk
  result.sk = sk
  result.eps = eps
  result.compliance = compliance
  result.xsphC = xsphC
  result.iters = iters
  result.scorrK = T(0.001)
  var idx = 0
  let margin = T(0.5) * spacing
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        result.pos[idx] = v3(margin + T(ix) * spacing, margin + T(iy) * spacing, margin + T(iz) * spacing)
        result.pred[idx] = result.pos[idx]
        result.vel[idx] = v3(T(0), T(0), T(0))
        inc idx

proc clampBox[T: SomeFloat](p: var Vec3[T]; bMin, bMax: Vec3[T]; pad: T) {.inline.} =
  if p.x < bMin.x + pad: p.x = bMin.x + pad
  elif p.x > bMax.x - pad: p.x = bMax.x - pad
  if p.y < bMin.y + pad: p.y = bMin.y + pad
  elif p.y > bMax.y - pad: p.y = bMax.y - pad
  if p.z < bMin.z + pad: p.z = bMin.z + pad
  elif p.z > bMax.z - pad: p.z = bMax.z - pad

proc stepPbf[T: SomeFloat](sim: var PbfSim[T]; dt: T; gAcc: T = T(-9.81)) =
  let n = sim.pos.len
  let h = sim.kp.h
  let invRho0 = T(1) / sim.rho0
  let m = sim.mass
  let pad = T(0.005)
  let wSelf = sim.kp.evalW(sim.kk, T(0), T(0))
  for i in 0 ..< n:
    sim.vel[i].y += gAcc * dt
    sim.pred[i] = vadd(sim.pos[i], vmul(sim.vel[i], dt))
    clampBox(sim.pred[i], sim.boxMin, sim.boxMax, pad)
  sim.grid.buildNeighbors(sim.pred, h)
  if sim.sk == skXpbdPbf:
    for i in 0 ..< n: sim.lambda[i] = T(0)
  let alphaTilde = sim.compliance / (dt * dt)
  for it in 0 ..< sim.iters:
    for i in 0 ..< n:
      let pi = sim.pred[i]
      let s = int(sim.grid.nbrOffsets[i])
      let e = int(sim.grid.nbrOffsets[i + 1])
      var rhoI = m * wSelf
      var gradSum = v3(T(0), T(0), T(0))
      var sumGradSq = T(0)
      for k in s ..< e:
        let j = int(sim.grid.nbrIndices[k])
        let rVec = vsub(pi, sim.pred[j])
        let r2 = rVec.lenSq
        let r = sqrt(r2)
        rhoI += m * sim.kp.evalW(sim.kk, r2, r)
        let g = vmul(sim.kp.evalGradW(sim.kk, rVec, r), m * invRho0)
        gradSum = vadd(gradSum, g)
        sumGradSq += g.lenSq
      sumGradSq += gradSum.lenSq
      sim.rho[i] = rhoI
      let ci = max(T(0), rhoI * invRho0 - T(1))
      if sim.sk == skPbfStandard:
        sim.dLambda[i] = -ci / (sumGradSq + sim.eps)
        sim.lambda[i] = sim.dLambda[i]
      else:
        # XPBD-PBF: dLambda = -(C + alphaTilde * lambda) / (sum|gradC|^2 + alphaTilde)
        # clamp lambda <= 0 so unilateral constraint cannot pull
        let denom = sumGradSq + alphaTilde + T(1e-6)
        var dLam = -(ci + alphaTilde * sim.lambda[i]) / denom
        let newLam = min(T(0), sim.lambda[i] + dLam)
        dLam = newLam - sim.lambda[i]
        sim.lambda[i] = newLam
        sim.dLambda[i] = dLam
    for i in 0 ..< n:
      let pi = sim.pred[i]
      let li = sim.dLambda[i]
      let s = int(sim.grid.nbrOffsets[i])
      let e = int(sim.grid.nbrOffsets[i + 1])
      var dpi = v3(T(0), T(0), T(0))
      for k in s ..< e:
        let j = int(sim.grid.nbrIndices[k])
        let rVec = vsub(pi, sim.pred[j])
        let r2 = rVec.lenSq
        let r = sqrt(r2)
        var scorr = T(0)
        if sim.kk == kkPoly6SpikyScorr:
          let ratio = sim.kp.evalW(sim.kk, r2, r) * sim.kp.scorrInvWdq
          let r4 = ratio * ratio * ratio * ratio
          scorr = -sim.scorrK * r4
        let g = sim.kp.evalGradW(sim.kk, rVec, r)
        dpi = vadd(dpi, vmul(g, li + sim.dLambda[j] + scorr))
      sim.dp[i] = vmul(dpi, m * invRho0)
    for i in 0 ..< n:
      sim.pred[i] = vadd(sim.pred[i], sim.dp[i])
      clampBox(sim.pred[i], sim.boxMin, sim.boxMax, pad)
  let invDt = T(1) / dt
  for i in 0 ..< n:
    sim.vel[i] = vmul(vsub(sim.pred[i], sim.pos[i]), invDt)
  if sim.xsphC > T(0):
    for i in 0 ..< n:
      let pi = sim.pred[i]
      let vi = sim.vel[i]
      let s = int(sim.grid.nbrOffsets[i])
      let e = int(sim.grid.nbrOffsets[i + 1])
      var dv = v3(T(0), T(0), T(0))
      for k in s ..< e:
        let j = int(sim.grid.nbrIndices[k])
        let rVec = vsub(pi, sim.pred[j])
        let r2 = rVec.lenSq
        let r = sqrt(r2)
        let w = sim.kp.evalW(sim.kk, r2, r)
        dv = vadd(dv, vmul(vsub(sim.vel[j], vi), m / max(sim.rho[j], sim.rho0 * T(0.5)) * w))
      sim.dp[i] = vadd(vi, vmul(dv, sim.xsphC))
    for i in 0 ..< n:
      sim.vel[i] = sim.dp[i]
  for i in 0 ..< n:
    sim.pos[i] = sim.pred[i]

proc runHydrostaticComparison() =
  echo "\n=== Hydrostatic Tank Comparison (10x10x10 = 1000 particles, f64, 180 steps @ 60Hz) ==="
  let sp = 0.05
  let tankSize = v3(10.0 * sp, 1.5, 10.0 * sp)
  for (kk, sk, label) in [
    (kkPoly6Spiky, skPbfStandard, "Poly6+Spiky PBF(eps=100)"),
    (kkPoly6SpikyScorr, skPbfStandard, "Poly6+Spiky+scorr PBF(eps=100)"),
    (kkCubicSpline, skPbfStandard, "CubicSpline PBF(eps=100)"),
    (kkWendlandC2, skPbfStandard, "WendlandC2 PBF(eps=100)"),
    (kkWendlandC2, skXpbdPbf, "WendlandC2 XPBD-PBF(a=1e-6)"),
    (kkCubicSpline, skXpbdPbf, "CubicSpline XPBD-PBF(a=1e-6)"),
  ]:
    var sim = initTankSim[float64](10, 10, 10, sp, tankSize, kk, sk, iters = 6, eps = 100.0, compliance = 1e-6, xsphC = 0.02)
    let dt = 1.0 / 60.0
    let t0 = getMonoTime()
    for step in 0 ..< 180:
      sim.stepPbf(dt)
    let elapsedMs = float64(inNanoseconds(getMonoTime() - t0)) / 1e6
    var sumRhoErr = 0.0
    var maxRhoErr = 0.0
    var nInt = 0
    var ke = 0.0
    var minDist = 1e9
    var maxY = 0.0
    for i in 0 ..< sim.pos.len:
      ke += 0.5 * sim.mass * sim.vel[i].lenSq
      if sim.pos[i].y > maxY: maxY = sim.pos[i].y
      if sim.pos[i].y > 0.08 and sim.pos[i].y < 0.35 and
         sim.pos[i].x > 0.08 and sim.pos[i].x < 0.42 and
         sim.pos[i].z > 0.08 and sim.pos[i].z < 0.42:
        let relErr = abs(sim.rho[i] - sim.rho0) / sim.rho0
        sumRhoErr += relErr
        if relErr > maxRhoErr: maxRhoErr = relErr
        inc nInt
      let s = int(sim.grid.nbrOffsets[i])
      let e = int(sim.grid.nbrOffsets[i + 1])
      for k in s ..< e:
        let j = int(sim.grid.nbrIndices[k])
        let d = vsub(sim.pos[i], sim.pos[j]).vlen
        if d < minDist: minDist = d
    let meanErr = if nInt > 0: sumRhoErr / float64(nInt) else: 0.0
    echo fmt"  {label:<32} | ms/step={elapsedMs/180.0:5.2f} | intRhoErr={meanErr*100:5.2f}% (max {maxRhoErr*100:5.2f}%) | KE={ke:.3e} | dMin/dx={minDist/sp:.3f} | H={maxY:.3f}m"

proc runDamBreakBenchmark() =
  echo "\n=== 3D Dam Break Benchmark (Martin & Moyce 1952 comparison, a=0.4m, tank=1.6m, WendlandC2) ==="
  let sp = 0.05
  let a = 8.0 * sp
  let tank = v3(4.0 * a, 2.0 * a, 4.0 * sp)
  var sim = initTankSim[float64](8, 8, 4, sp, tank, kkWendlandC2, skPbfStandard, iters = 4, eps = 100.0, xsphC = 0.01)
  let dt = 1.0 / 120.0
  let g = 9.81
  let tScale = sqrt(g / a)
  let targetTimes = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
  var nextTarget = 0
  var t = 0.0
  for step in 1 .. 100:
    sim.stepPbf(dt, -g)
    t += dt
    let tDim = t * tScale
    if nextTarget < targetTimes.len and tDim >= targetTimes[nextTarget]:
      var xs = newSeq[float64](sim.pos.len)
      for i in 0 ..< sim.pos.len: xs[i] = sim.pos[i].x
      xs.sort()
      let xFront = xs[int(float64(xs.len) * 0.98)]
      let xMax = xs[^1]
      echo fmt"  t*sqrt(g/a) = {tDim:4.2f} | Z_98/a = {xFront/a:5.3f} | Z_max/a = {xMax/a:5.3f}"
      inc nextTarget

func expandBits(v: uint32): uint64 {.inline.} =
  var x = uint64(v and 0x1FFFFF'u32)
  x = (x or (x shl 32)) and 0x001F00000000FFFF'u64
  x = (x or (x shl 16)) and 0x001F0000FF0000FF'u64
  x = (x or (x shl 8))  and 0x100F00F00F00F00F'u64
  x = (x or (x shl 4))  and 0x10C30C30C30C30C3'u64
  x = (x or (x shl 2))  and 0x1249249249249249'u64
  x

func morton3D(ix, iy, iz: int): uint64 {.inline.} =
  let ux = uint32(ix + 1048576)
  let uy = uint32(iy + 1048576)
  let uz = uint32(iz + 1048576)
  (expandBits(ux) shl 2) or (expandBits(uy) shl 1) or expandBits(uz)

proc runMortonBench() =
  echo "\n=== Spatial Hash CSR vs Morton-Sorted CSR Benchmark (N=4096 particles, f32, 30 steps) ==="
  let sp = 0.05'f32
  let tank = v3(16.0'f32 * sp, 1.5'f32, 16.0'f32 * sp)
  var simUnsorted = initTankSim[float32](16, 16, 16, sp, tank, kkWendlandC2, skPbfStandard, iters = 4, eps = 100.0'f32, xsphC = 0.01'f32)
  for i in 0 ..< simUnsorted.pos.len:
    let j = (i * 2654435761) mod simUnsorted.pos.len
    swap(simUnsorted.pos[i], simUnsorted.pos[j])
    swap(simUnsorted.pred[i], simUnsorted.pred[j])
  var simMorton = simUnsorted
  let t0 = getMonoTime()
  for s in 0 ..< 30:
    simUnsorted.stepPbf(1.0'f32 / 60.0'f32)
  let msUnsorted = float64(inNanoseconds(getMonoTime() - t0)) / 1e6
  type KeyIdx = object
    key: uint64
    idx: int32
  var keys = newSeq[KeyIdx](simMorton.pos.len)
  var posTmp = newSeq[Vec3[float32]](simMorton.pos.len)
  var velTmp = newSeq[Vec3[float32]](simMorton.pos.len)
  let t1 = getMonoTime()
  for s in 0 ..< 30:
    if (s and 3) == 0:
      let invH = simMorton.kp.invH
      for i in 0 ..< simMorton.pos.len:
        let p = simMorton.pos[i]
        keys[i] = KeyIdx(
          key: morton3D(int(floor(p.x * invH)), int(floor(p.y * invH)), int(floor(p.z * invH))),
          idx: int32(i)
        )
      keys.sort(proc(a, b: KeyIdx): int = cmp(a.key, b.key))
      for i in 0 ..< simMorton.pos.len:
        let src = int(keys[i].idx)
        posTmp[i] = simMorton.pos[src]
        velTmp[i] = simMorton.vel[src]
      swap(simMorton.pos, posTmp)
      swap(simMorton.vel, velTmp)
    simMorton.stepPbf(1.0'f32 / 60.0'f32)
  let msMorton = float64(inNanoseconds(getMonoTime() - t1)) / 1e6
  echo fmt"  Scrambled Unsorted: {msUnsorted/30.0:6.2f} ms/step | Morton Z-order (every 4 steps): {msMorton/30.0:6.2f} ms/step (speedup: {msUnsorted/msMorton:.2f}x)"

when isMainModule:
  testKernels[float32]("f32")
  testKernels[float64]("f64")
  runHydrostaticComparison()
  runDamBreakBenchmark()
  runMortonBench()