## Self-contained generic 3D XPBD Position-Based Fluids (PBF) library over `T: SomeFloat`.
##
## Provides:
## - Normalized 3D SPH kernels: Wendland C2 (default), Cubic Spline (M4), Poly6+Spiky + s_corr
## - Power-of-two spatial hash grid with stack-27 bucket deduplication and 2-pass CSR queries
## - Akinci et al. (2012) effective boundary-mass `Psi_b` and deterministic 3D surface samplers
## - Variational unilateral XPBD-PBF solver (Jacobi and Gauss-Seidel modes)
## - XSPH viscosity, volume-scaled vorticity confinement, hydrostatic pressure, and FNV-1a state hash

import std/math

type
  PbfVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  FluidKernelKind* = enum
    fkWendlandC2
    fkCubicSpline
    fkPoly6Spiky

  FluidKernel*[T: SomeFloat] = object
    kind*: FluidKernelKind
    h*, h2*, invH*: T
    cW*, cGradW*, wZero*: T

  FluidHashGrid*[T: SomeFloat] = object
    invH*: T
    tableSize*: int
    mask*: uint32
    cellStarts*, entries*, cellIdx*: seq[int32]

  PbfSolverMode* = enum
    psmJacobi
    psmGaussSeidel

  PbfConfig*[T: SomeFloat] = object
    restDensity*: T
    particleSpacing*: T
    supportScale*: T
    kernelKind*: FluidKernelKind
    solverMode*: PbfSolverMode
    substeps*: int
    iterations*: int
    jacobiOmega*: T
    compliance*: T
    relaxationEps*: T
    xsphViscosity*: T
    vorticityEps*: T
    gravity*: PbfVec3[T]
    enableDomainClamp*: bool
    domainMin*, domainMax*: PbfVec3[T]
    mortonSortInterval*: int

  PbfScratch*[T: SomeFloat] = object
    pred*, dp*, vort*: seq[PbfVec3[T]]
    lam*, dLam*, rho*, vortMag*: seq[T]
    ffCounts*, ffOff*, ffIdx*: seq[int32]
    sbCounts*, sbOff*, sbIdx*: seq[int32]
    mortonEntries*: seq[tuple[key: uint64, idx: int32]]
    mortonRadixScratch*: seq[tuple[key: uint64, idx: int32]]
    mortonTmpPos*: seq[PbfVec3[T]]
    mortonTmpVel*: seq[PbfVec3[T]]
    mortonTmpIds*: seq[int32]

  PbfFluidSystem*[T: SomeFloat] = object
    cfg*: PbfConfig[T]
    kernel*: FluidKernel[T]
    particleMass*, invParticleMass*: T
    pos*, vel*: seq[PbfVec3[T]]
    staticBoundaryPos*: seq[PbfVec3[T]]
    staticBoundaryPsi*: seq[T]
    fluidGrid*, staticGrid*: FluidHashGrid[T]
    staticGridDirty*: bool
    scratch*: PbfScratch[T]
    particleIds*: seq[int32]
    stepCounter*: int

# --- 3D Vector Math ---

func pbfVec3*[T: SomeFloat](x, y, z: T): PbfVec3[T] {.inline.} =
  PbfVec3[T](x: x, y: y, z: z)

func zeroPbfVec3*[T: SomeFloat](): PbfVec3[T] {.inline.} =
  PbfVec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: PbfVec3[T]): PbfVec3[T] {.inline.} =
  PbfVec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: PbfVec3[T]): PbfVec3[T] {.inline.} =
  PbfVec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `*`*[T: SomeFloat](a: PbfVec3[T]; s: T): PbfVec3[T] {.inline.} =
  PbfVec3[T](x: a.x * s, y: a.y * s, z: a.z * s)

func lengthSq*[T: SomeFloat](a: PbfVec3[T]): T {.inline.} =
  a.x * a.x + a.y * a.y + a.z * a.z

func length*[T: SomeFloat](a: PbfVec3[T]): T {.inline.} =
  sqrt(lengthSq(a))

func cross*[T: SomeFloat](a, b: PbfVec3[T]): PbfVec3[T] {.inline.} =
  PbfVec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func isFinite*[T: SomeFloat](a: PbfVec3[T]): bool {.inline.} =
  classify(a.x) notin {fcNan, fcInf, fcNegInf} and
  classify(a.y) notin {fcNan, fcInf, fcNegInf} and
  classify(a.z) notin {fcNan, fcInf, fcNegInf}

# --- 3D SPH Kernels ---

func kernelNormEps[T: SomeFloat](): T {.inline.} =
  when T is float32: T(1e-6)
  else: T(1e-12)

func initFluidKernel*[T: SomeFloat](
  h: T;
  kind: FluidKernelKind = fkWendlandC2;
): FluidKernel[T] =
  assert h > T(0), "Support radius h must be positive"
  let piT = T(PI)
  let h2 = h * h
  let h3 = h2 * h
  let invH = T(1) / h
  var cW, cGradW, wZero: T
  case kind
  of fkWendlandC2:
    let h5 = h3 * h2
    cW = T(21) / (T(2) * piT * h3)
    cGradW = T(-210) / (piT * h5)
    wZero = cW
  of fkCubicSpline:
    let h4 = h3 * h
    cW = T(8) / (piT * h3)
    cGradW = T(48) / (piT * h4)
    wZero = cW
  of fkPoly6Spiky:
    let h6 = h3 * h3
    let h9 = h6 * h3
    cW = T(315) / (T(64) * piT * h9)
    cGradW = T(-45) / (piT * h6)
    wZero = cW * h6
  FluidKernel[T](kind: kind, h: h, h2: h2, invH: invH, cW: cW, cGradW: cGradW, wZero: wZero)

func evalW*[T: SomeFloat](k: FluidKernel[T]; r: T): T {.inline.} =
  if r >= k.h or r < T(0):
    return T(0)
  case k.kind
  of fkWendlandC2:
    let q = r * k.invH
    let d = T(1) - q
    let d2 = d * d
    k.cW * (d2 * d2) * (T(1) + T(4) * q)
  of fkCubicSpline:
    let q = r * k.invH
    if q <= T(0.5):
      let q2 = q * q
      k.cW * (T(6) * (q2 * q - q2) + T(1))
    else:
      let d = T(1) - q
      k.cW * (T(2) * d * d * d)
  of fkPoly6Spiky:
    let d = k.h2 - r * r
    if d <= T(0): return T(0)
    k.cW * d * d * d

func evalGradW*[T: SomeFloat](k: FluidKernel[T]; rVec: PbfVec3[T]; r: T): PbfVec3[T] {.inline.} =
  if r >= k.h or r < T(0):
    return zeroPbfVec3[T]()
  case k.kind
  of fkWendlandC2:
    let q = r * k.invH
    let d = T(1) - q
    rVec * (k.cGradW * d * d * d)
  of fkCubicSpline:
    if r <= kernelNormEps[T]():
      return zeroPbfVec3[T]()
    let q = r * k.invH
    if q <= T(0.5):
      rVec * (k.cGradW * q * (T(3) * q - T(2)) / r)
    else:
      let d = T(1) - q
      rVec * (k.cGradW * (-(d * d)) / r)
  of fkPoly6Spiky:
    if r <= kernelNormEps[T]():
      return zeroPbfVec3[T]()
    let d = k.h - r
    rVec * (k.cGradW * d * d / r)

func evalScorr*[T: SomeFloat](
  k: FluidKernel[T];
  r: T;
  kTensile: T;
  dqFrac: T = T(0.2);
  nExp: int = 4;
): T {.inline.} =
  if r >= k.h or kTensile <= T(0):
    return T(0)
  let wDq = evalW(k, dqFrac * k.h)
  if wDq <= kernelNormEps[T]():
    return T(0)
  let ratio = evalW(k, r) / wDq
  var p = T(1)
  for _ in 0 ..< nExp:
    p *= ratio
  -kTensile * p

# --- Power-of-Two Spatial Hash Grid & 2-Pass CSR Neighbor Search ---

func nextPow2(x: int): int {.inline.} =
  var p = 64
  while p < x:
    p = p shl 1
  p

func hashCellPow2(ix, iy, iz: int32; mask: uint32): int {.inline.} =
  let h = (uint32(ix) * 73856093'u32) xor
          (uint32(iy) * 19349663'u32) xor
          (uint32(iz) * 83492791'u32)
  int(h and mask)

func initFluidHashGrid*[T: SomeFloat](h: T; expectedPts: int = 256): FluidHashGrid[T] =
  assert h > T(0), "Cell size h must be positive"
  let tSize = nextPow2(max(512, expectedPts * 2))
  FluidHashGrid[T](
    invH: T(1) / h,
    tableSize: tSize,
    mask: uint32(tSize - 1),
    cellStarts: newSeq[int32](tSize + 1),
    entries: newSeq[int32](max(1, expectedPts)),
    cellIdx: newSeq[int32](max(1, expectedPts)),
  )

func rebuildFluidGrid*[T: SomeFloat](g: var FluidHashGrid[T]; pts: openArray[PbfVec3[T]]) =
  let n = pts.len
  if g.entries.len < n:
    g.entries.setLen(n)
    g.cellIdx.setLen(n)
  let tSize = g.tableSize
  let mask = g.mask
  let invH = g.invH
  for i in 0 .. tSize:
    g.cellStarts[i] = 0'i32
  for i in 0 ..< n:
    let hc = hashCellPow2(
      int32(floor(pts[i].x * invH)),
      int32(floor(pts[i].y * invH)),
      int32(floor(pts[i].z * invH)),
      mask,
    )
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

func queryFluidNeighbors*[T: SomeFloat](
  g: FluidHashGrid[T];
  qPts, sPts: openArray[PbfVec3[T]];
  h: T;
  excludeSelf: bool;
  counts, offsets, indices: var seq[int32];
) =
  let nq = qPts.len
  if counts.len < nq: counts.setLen(nq)
  if offsets.len != nq + 1: offsets.setLen(nq + 1)
  if nq == 0 or sPts.len == 0:
    for i in 0 .. nq: offsets[i] = 0'i32
    return
  let h2 = h * h
  let invH = g.invH
  let mask = g.mask

  # Pass 1: count
  for i in 0 ..< nq:
    let p = qPts[i]
    let cx = int32(floor(p.x * invH))
    let cy = int32(floor(p.y * invH))
    let cz = int32(floor(p.z * invH))
    var buckets: array[27, int32]
    var nb = 0
    var cnt = 0'i32
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup: continue
          buckets[nb] = hc
          inc nb
          for k in int(g.cellStarts[hc]) ..< int(g.cellStarts[hc + 1]):
            let j = g.entries[k]
            if excludeSelf and int(j) == i: continue
            if lengthSq(p - sPts[int(j)]) < h2:
              inc cnt
    counts[i] = cnt

  # Prefix sum
  var total = 0'i32
  for i in 0 ..< nq:
    offsets[i] = total
    total += counts[i]
  offsets[nq] = total
  if indices.len < int(total):
    indices.setLen(int(total))
  if total == 0'i32:
    return

  # Pass 2: fill
  for i in 0 ..< nq:
    let p = qPts[i]
    let cx = int32(floor(p.x * invH))
    let cy = int32(floor(p.y * invH))
    let cz = int32(floor(p.z * invH))
    var buckets: array[27, int32]
    var nb = 0
    var dst = int(offsets[i])
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup: continue
          buckets[nb] = hc
          inc nb
          for k in int(g.cellStarts[hc]) ..< int(g.cellStarts[hc + 1]):
            let j = g.entries[k]
            if excludeSelf and int(j) == i: continue
            if lengthSq(p - sPts[int(j)]) < h2:
              indices[dst] = j
              inc dst

# --- Akinci (2012) Boundary Mass & Surface Samplers ---

func computeAkinciPsi*[T: SomeFloat](
  pts: openArray[PbfVec3[T]];
  kernel: FluidKernel[T];
  restDensity: T;
): seq[T] =
  let n = pts.len
  result = newSeq[T](n)
  if n == 0:
    return
  var g = initFluidHashGrid[T](kernel.h, n)
  g.rebuildFluidGrid(pts)
  var counts = newSeq[int32](n)
  var off = newSeq[int32](n + 1)
  var idx = newSeqOfCap[int32](n * 32)
  g.queryFluidNeighbors(pts, pts, kernel.h, false, counts, off, idx)
  let minW = kernelNormEps[T]()
  for i in 0 ..< n:
    var wSum = T(0)
    for k in int(off[i]) ..< int(off[i + 1]):
      let j = int(idx[k])
      wSum += evalW(kernel, length(pts[i] - pts[j]))
    result[i] = restDensity / max(wSum, minW)

func sampleTankBoundary*[T: SomeFloat](
  minCorner, maxCorner: PbfVec3[T];
  spacing: T;
  layers: int = 2;
  openTop: bool = true;
): seq[PbfVec3[T]] =
  assert spacing > T(0)
  let nLay = max(1, layers)
  let nx = max(1, int(round((maxCorner.x - minCorner.x) / spacing)))
  let ny = max(1, int(round((maxCorner.y - minCorner.y) / spacing)))
  let nz = max(1, int(round((maxCorner.z - minCorner.z) / spacing)))
  let yHi = if openTop: ny else: ny + nLay
  for iy in -nLay ..< yHi:
    for iz in -nLay ..< nz + nLay:
      for ix in -nLay ..< nx + nLay:
        let insideX = ix >= 0 and ix < nx
        let insideY = iy >= 0 and (if openTop: true else: iy < ny)
        let insideZ = iz >= 0 and iz < nz
        if not (insideX and insideY and insideZ):
          result.add(pbfVec3(
            minCorner.x + (T(ix) + T(0.5)) * spacing,
            minCorner.y + (T(iy) + T(0.5)) * spacing,
            minCorner.z + (T(iz) + T(0.5)) * spacing,
          ))

func sampleSphereBoundary*[T: SomeFloat](
  radius, spacing: T;
  insetHalfSpacing: bool = true;
): seq[PbfVec3[T]] =
  assert radius > T(0) and spacing > T(0)
  let rEff =
    if insetHalfSpacing: max(T(0.1) * spacing, radius - T(0.5) * spacing)
    else: radius
  let area = T(4) * T(PI) * rEff * rEff
  let n = max(12, int(round(area / (spacing * spacing))))
  let goldenAngle = T(PI) * (T(3) - sqrt(T(5)))
  result = newSeq[PbfVec3[T]](n)
  for i in 0 ..< n:
    let y = T(1) - (T(2) * T(i) + T(1)) / T(n)
    let rRing = sqrt(max(T(0), T(1) - y * y))
    let theta = goldenAngle * T(i)
    result[i] = pbfVec3(rEff * rRing * cos(theta), rEff * y, rEff * rRing * sin(theta))

func sampleBoxBoundary*[T: SomeFloat](
  halfExtents: PbfVec3[T];
  spacing: T;
  insetHalfSpacing: bool = true;
): seq[PbfVec3[T]] =
  assert spacing > T(0)
  let inset = if insetHalfSpacing: T(0.5) * spacing else: T(0)
  let minExt = T(0.1) * spacing
  let hx = max(minExt, halfExtents.x - inset)
  let hy = max(minExt, halfExtents.y - inset)
  let hz = max(minExt, halfExtents.z - inset)
  let nx = max(2, int(round(T(2) * hx / spacing)) + 1)
  let ny = max(2, int(round(T(2) * hy / spacing)) + 1)
  let nz = max(2, int(round(T(2) * hz / spacing)) + 1)
  for iy in 0 ..< ny:
    let fy = -hy + T(2) * hy * T(iy) / T(ny - 1)
    for iz in 0 ..< nz:
      let fz = -hz + T(2) * hz * T(iz) / T(nz - 1)
      for ix in 0 ..< nx:
        if ix == 0 or ix == nx - 1 or iy == 0 or iy == ny - 1 or iz == 0 or iz == nz - 1:
          let fx = -hx + T(2) * hx * T(ix) / T(nx - 1)
          result.add(pbfVec3(fx, fy, fz))

func sampleCapsuleBoundary*[T: SomeFloat](
  halfHeight, radius, spacing: T;
  insetHalfSpacing: bool = true;
): seq[PbfVec3[T]] =
  assert radius > T(0) and spacing > T(0)
  let rEff =
    if insetHalfSpacing: max(T(0.1) * spacing, radius - T(0.5) * spacing)
    else: radius
  let hh = max(T(0), halfHeight)
  if hh > T(0):
    let cylH = T(2) * hh
    let nRows = max(2, int(round(cylH / spacing)) + 1)
    let nCirc = max(6, int(round(T(2) * T(PI) * rEff / spacing)))
    for ir in 0 ..< nRows:
      let y = -hh + cylH * T(ir) / T(nRows - 1)
      let phase = if (ir and 1) == 1: T(PI) / T(nCirc) else: T(0)
      for ic in 0 ..< nCirc:
        let theta = T(2) * T(PI) * T(ic) / T(nCirc) + phase
        result.add(pbfVec3(rEff * cos(theta), y, rEff * sin(theta)))
  let capPts = sampleSphereBoundary(rEff, spacing, insetHalfSpacing = false)
  let poleThresh = T(0.15) * spacing / max(rEff, T(1e-6))
  for p in capPts:
    if p.y > rEff * poleThresh:
      result.add(pbfVec3(p.x, p.y + hh, p.z))
    elif p.y < -rEff * poleThresh:
      result.add(pbfVec3(p.x, p.y - hh, p.z))
    elif hh == T(0):
      result.add(p)

# --- XPBD-PBF Solver ---

func defaultPbfConfig*[T: SomeFloat](particleSpacing: T = T(0.05)): PbfConfig[T] =
  let eps = kernelNormEps[T]()
  PbfConfig[T](
    restDensity: T(1000.0),
    particleSpacing: particleSpacing,
    supportScale: T(2.1),
    kernelKind: fkWendlandC2,
    solverMode: psmJacobi,
    substeps: 2,
    iterations: 6,
    jacobiOmega: T(0.50),
    compliance: T(0.0),
    relaxationEps: eps,
    xsphViscosity: T(0.02),
    vorticityEps: T(0.01),
    gravity: pbfVec3(T(0), T(-9.81), T(0)),
    enableDomainClamp: false,
    domainMin: pbfVec3(T(-1e6), T(-1e6), T(-1e6)),
    domainMax: pbfVec3(T(1e6), T(1e6), T(1e6)),
    mortonSortInterval: 0,
  )

func reserveFluidScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; maxFluid, maxStaticB: int) =
  let nf = max(16, maxFluid)
  let ns = max(16, maxStaticB)
  f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)
  f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(ns, f.staticBoundaryPos.len))
  f.staticGridDirty = true
  f.scratch.pred = newSeq[PbfVec3[T]](nf)
  f.scratch.dp = newSeq[PbfVec3[T]](nf)
  f.scratch.vort = newSeq[PbfVec3[T]](nf)
  f.scratch.lam = newSeq[T](nf)
  f.scratch.dLam = newSeq[T](nf)
  f.scratch.rho = newSeq[T](nf)
  f.scratch.vortMag = newSeq[T](nf)
  f.scratch.ffCounts = newSeq[int32](nf)
  f.scratch.ffOff = newSeq[int32](nf + 1)
  f.scratch.ffIdx = newSeqOfCap[int32](nf * 64)
  f.scratch.sbCounts = newSeq[int32](nf)
  f.scratch.sbOff = newSeq[int32](nf + 1)
  f.scratch.sbIdx = newSeqOfCap[int32](nf * 32)
  f.scratch.mortonEntries = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonRadixScratch = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonTmpPos = newSeqOfCap[PbfVec3[T]](nf)
  f.scratch.mortonTmpVel = newSeqOfCap[PbfVec3[T]](nf)
  f.scratch.mortonTmpIds = newSeqOfCap[int32](nf)

func initPbfFluid*[T: SomeFloat](
  cfg: PbfConfig[T] = defaultPbfConfig[T]();
  particleCap: int = 1024;
): PbfFluidSystem[T] =
  let h = cfg.supportScale * cfg.particleSpacing
  let k = initFluidKernel[T](h, cfg.kernelKind)
  let sp = cfg.particleSpacing
  let m = cfg.restDensity * sp * sp * sp
  let cap = max(16, particleCap)
  result = PbfFluidSystem[T](
    cfg: cfg,
    kernel: k,
    particleMass: m,
    invParticleMass: T(1) / m,
    pos: newSeqOfCap[PbfVec3[T]](cap),
    vel: newSeqOfCap[PbfVec3[T]](cap),
    staticBoundaryPos: @[],
    staticBoundaryPsi: @[],
    fluidGrid: initFluidHashGrid[T](h, cap),
    staticGrid: initFluidHashGrid[T](h, 256),
    staticGridDirty: true,
  )
  result.reserveFluidScratch(cap, 256)

func addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: PbfVec3[T];
  vel: PbfVec3[T] = zeroPbfVec3[T]();
) =
  f.pos.add(pos)
  f.vel.add(vel)

func addFluidBox*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  minCorner: PbfVec3[T];
  nx, ny, nz: int;
  vel: PbfVec3[T] = zeroPbfVec3[T]();
) =
  let sp = f.cfg.particleSpacing
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        f.addFluidParticle(
          pbfVec3(
            minCorner.x + (T(ix) + T(0.5)) * sp,
            minCorner.y + (T(iy) + T(0.5)) * sp,
            minCorner.z + (T(iz) + T(0.5)) * sp,
          ),
          vel,
        )

func setStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[PbfVec3[T]]) =
  f.staticBoundaryPos = @pts
  f.staticBoundaryPsi = computeAkinciPsi(f.staticBoundaryPos, f.kernel, f.cfg.restDensity)
  if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
    f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(256, f.staticBoundaryPos.len))
  f.staticGridDirty = true


# --- Self-Contained 21-bit 3D Morton Z-Order & 64-bit LSD Radix Sort ---

const
  PbfMortonMaxCoord = 0x1FFFFF'u32

func buildPbfMortonLut8(): array[256, uint32] =
  for v in 0 ..< 256:
    var outBits = 0'u32
    for b in 0 ..< 8:
      if ((v shr b) and 1) != 0:
        outBits = outBits or (1'u32 shl (3 * b))
    result[v] = outBits

const
  PbfMortonLut8 = buildPbfMortonLut8()

func pbfSplitBy3(v: uint32): uint64 {.inline.} =
  let u = v and PbfMortonMaxCoord
  uint64(PbfMortonLut8[u and 0xFF'u32]) or
    (uint64(PbfMortonLut8[(u shr 8) and 0xFF'u32]) shl 24) or
    (uint64(PbfMortonLut8[(u shr 16) and 0x1F'u32]) shl 48)

func pbfClampRel(v, minV: int32): uint32 {.inline.} =
  let diff = int64(v) - int64(minV)
  if diff <= 0'i64: 0'u32
  elif diff >= int64(PbfMortonMaxCoord): PbfMortonMaxCoord
  else: uint32(diff)

func pbfMortonCellKeyRel(ix, iy, iz, minX, minY, minZ: int32): uint64 {.inline.} =
  pbfSplitBy3(pbfClampRel(ix, minX)) or
    (pbfSplitBy3(pbfClampRel(iy, minY)) shl 1) or
    (pbfSplitBy3(pbfClampRel(iz, minZ)) shl 2)

func pbfRadixSortMorton(
  items: var seq[tuple[key: uint64, idx: int32]];
  scratch: var seq[tuple[key: uint64, idx: int32]];
) =
  let n = items.len
  if n <= 1:
    return
  var counts: array[8, array[256, int]]
  for i in 0 ..< n:
    let k = items[i].key
    inc counts[0][int(k and 0xFF'u64)]
    inc counts[1][int((k shr 8) and 0xFF'u64)]
    inc counts[2][int((k shr 16) and 0xFF'u64)]
    inc counts[3][int((k shr 24) and 0xFF'u64)]
    inc counts[4][int((k shr 32) and 0xFF'u64)]
    inc counts[5][int((k shr 40) and 0xFF'u64)]
    inc counts[6][int((k shr 48) and 0xFF'u64)]
    inc counts[7][int((k shr 56) and 0xFF'u64)]
  if scratch.len < n:
    scratch.setLen(n)
  let firstKey = items[0].key
  var srcIsItems = true
  for b in 0 ..< 8:
    let shift = b * 8
    let firstByte = int((firstKey shr shift) and 0xFF'u64)
    if counts[b][firstByte] == n:
      continue
    var offsets: array[256, int]
    var sum = 0
    for c in 0 ..< 256:
      offsets[c] = sum
      sum += counts[b][c]
    if srcIsItems:
      for i in 0 ..< n:
        let bucket = int((items[i].key shr shift) and 0xFF'u64)
        scratch[offsets[bucket]] = items[i]
        inc offsets[bucket]
    else:
      for i in 0 ..< n:
        let bucket = int((scratch[i].key shr shift) and 0xFF'u64)
        items[offsets[bucket]] = scratch[i]
        inc offsets[bucket]
    srcIsItems = not srcIsItems
  if not srcIsItems:
    for i in 0 ..< n:
      items[i] = scratch[i]

func sortParticlesMorton*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Reorders fluid particles (pos, vel, and optional particleIds) in 3D Morton Z-order
  ## using deterministic 64-bit LSD radix sort with zero steady-state allocations.
  let n = f.pos.len
  if n <= 1:
    return
  let invH = f.kernel.invH
  var minX = int32(floor(f.pos[0].x * invH))
  var minY = int32(floor(f.pos[0].y * invH))
  var minZ = int32(floor(f.pos[0].z * invH))
  for i in 1 ..< n:
    let ix = int32(floor(f.pos[i].x * invH))
    let iy = int32(floor(f.pos[i].y * invH))
    let iz = int32(floor(f.pos[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz
  if f.scratch.mortonEntries.len != n:
    f.scratch.mortonEntries.setLen(n)
  if f.scratch.mortonRadixScratch.len < n:
    f.scratch.mortonRadixScratch.setLen(n)
  if f.scratch.mortonTmpPos.len < n:
    f.scratch.mortonTmpPos.setLen(n)
  if f.scratch.mortonTmpVel.len < n:
    f.scratch.mortonTmpVel.setLen(n)
  for i in 0 ..< n:
    let ix = int32(floor(f.pos[i].x * invH))
    let iy = int32(floor(f.pos[i].y * invH))
    let iz = int32(floor(f.pos[i].z * invH))
    f.scratch.mortonEntries[i] = (pbfMortonCellKeyRel(ix, iy, iz, minX, minY, minZ), int32(i))
  pbfRadixSortMorton(f.scratch.mortonEntries, f.scratch.mortonRadixScratch)
  for i in 0 ..< n:
    let src = int(f.scratch.mortonEntries[i].idx)
    f.scratch.mortonTmpPos[i] = f.pos[src]
    f.scratch.mortonTmpVel[i] = f.vel[src]
  for i in 0 ..< n:
    f.pos[i] = f.scratch.mortonTmpPos[i]
    f.vel[i] = f.scratch.mortonTmpVel[i]
  if f.particleIds.len == n:
    if f.scratch.mortonTmpIds.len < n:
      f.scratch.mortonTmpIds.setLen(n)
    for i in 0 ..< n:
      let src = int(f.scratch.mortonEntries[i].idx)
      f.scratch.mortonTmpIds[i] = f.particleIds[src]
    for i in 0 ..< n:
      f.particleIds[i] = f.scratch.mortonTmpIds[i]

func sortStaticBoundariesMortonInternal[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.staticBoundaryPos.len
  if n <= 1:
    return
  let invH = f.kernel.invH
  var minX = int32(floor(f.staticBoundaryPos[0].x * invH))
  var minY = int32(floor(f.staticBoundaryPos[0].y * invH))
  var minZ = int32(floor(f.staticBoundaryPos[0].z * invH))
  for i in 1 ..< n:
    let ix = int32(floor(f.staticBoundaryPos[i].x * invH))
    let iy = int32(floor(f.staticBoundaryPos[i].y * invH))
    let iz = int32(floor(f.staticBoundaryPos[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz
  var entries = newSeq[tuple[key: uint64, idx: int32]](n)
  var scratch = newSeq[tuple[key: uint64, idx: int32]](n)
  for i in 0 ..< n:
    let ix = int32(floor(f.staticBoundaryPos[i].x * invH))
    let iy = int32(floor(f.staticBoundaryPos[i].y * invH))
    let iz = int32(floor(f.staticBoundaryPos[i].z * invH))
    entries[i] = (pbfMortonCellKeyRel(ix, iy, iz, minX, minY, minZ), int32(i))
  pbfRadixSortMorton(entries, scratch)
  var newPos = newSeq[PbfVec3[T]](n)
  var newPsi = newSeq[T](n)
  for i in 0 ..< n:
    let src = int(entries[i].idx)
    newPos[i] = f.staticBoundaryPos[src]
    newPsi[i] = f.staticBoundaryPsi[src]
  f.staticBoundaryPos = newPos
  f.staticBoundaryPsi = newPsi

func sortStaticBoundariesMorton*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Reorders static boundary particles in 3D Morton Z-order and marks the static grid dirty.
  sortStaticBoundariesMortonInternal(f)
  f.staticGridDirty = true

func ensureScratch[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let nf = f.pos.len
  if f.scratch.pred.len < nf: f.scratch.pred.setLen(nf)
  if f.scratch.dp.len < nf: f.scratch.dp.setLen(nf)
  if f.scratch.vort.len < nf: f.scratch.vort.setLen(nf)
  if f.scratch.lam.len < nf: f.scratch.lam.setLen(nf)
  if f.scratch.dLam.len < nf: f.scratch.dLam.setLen(nf)
  if f.scratch.rho.len < nf: f.scratch.rho.setLen(nf)
  if f.scratch.vortMag.len < nf: f.scratch.vortMag.setLen(nf)
  if f.scratch.ffCounts.len < nf: f.scratch.ffCounts.setLen(nf)
  if f.scratch.ffOff.len != nf + 1: f.scratch.ffOff.setLen(nf + 1)
  if f.scratch.sbCounts.len < nf: f.scratch.sbCounts.setLen(nf)
  if f.scratch.sbOff.len != nf + 1: f.scratch.sbOff.setLen(nf + 1)

func step*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T) =
  let nf = f.pos.len
  if nf == 0 or dt <= T(0):
    return
  f.ensureScratch()
  if f.staticGridDirty:
    if f.staticBoundaryPos.len > 0:
      if f.cfg.mortonSortInterval > 0:
        sortStaticBoundariesMortonInternal(f)
      if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
        f.staticGrid = initFluidHashGrid[T](f.kernel.h, f.staticBoundaryPos.len)
      f.staticGrid.rebuildFluidGrid(f.staticBoundaryPos)
    f.staticGridDirty = false
  if f.cfg.mortonSortInterval > 0 and (f.stepCounter mod f.cfg.mortonSortInterval) == 0:
    f.sortParticlesMorton()
  inc f.stepCounter
  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)

  let nSub = max(1, f.cfg.substeps)
  let nIter = max(1, f.cfg.iterations)
  let subDt = dt / T(nSub)
  let invSubDt = T(1) / subDt
  let m = f.particleMass
  let invM = f.invParticleMass
  let rho0 = f.cfg.restDensity
  let invRho0 = T(1) / rho0
  let wSelf = f.kernel.wZero
  let omega = f.cfg.jacobiOmega
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let relaxEps = f.cfg.relaxationEps
  let vol0 = m * invRho0
  let minRho = rho0 * T(0.5)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  let hasStatic = f.staticBoundaryPos.len > 0

  for _ in 0 ..< nSub:
    for i in 0 ..< nf:
      f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
      f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
    if f.cfg.enableDomainClamp:
      let dMin = f.cfg.domainMin
      let dMax = f.cfg.domainMax
      for i in 0 ..< nf:
        f.scratch.pred[i] = pbfVec3(
          clamp(f.scratch.pred[i].x, dMin.x, dMax.x),
          clamp(f.scratch.pred[i].y, dMin.y, dMax.y),
          clamp(f.scratch.pred[i].z, dMin.z, dMax.z),
        )

    f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))
    f.fluidGrid.queryFluidNeighbors(
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.kernel.h, true,
      f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
    )
    if hasStatic:
      f.staticGrid.queryFluidNeighbors(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.staticBoundaryPos,
        f.kernel.h, false,
        f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
      )
    else:
      for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32

    for i in 0 ..< nf:
      f.scratch.lam[i] = T(0)

    if f.cfg.solverMode == psmJacobi:
      for _ in 0 ..< nIter:
        for i in 0 ..< nf:
          let pi = f.scratch.pred[i]
          var rhoI = m * wSelf
          var gradI = zeroPbfVec3[T]()
          var sumG = T(0)
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            let r = length(rv)
            rhoI += m * evalW(f.kernel, r)
            let g = evalGradW(f.kernel, rv, r) * (m * invRho0)
            gradI = gradI + g
            sumG += invM * lengthSq(g)
          for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
            let b = int(f.scratch.sbIdx[k])
            let rv = pi - f.staticBoundaryPos[b]
            let r = length(rv)
            let psiB = f.staticBoundaryPsi[b]
            rhoI += psiB * evalW(f.kernel, r)
            gradI = gradI + evalGradW(f.kernel, rv, r) * (psiB * invRho0)
          sumG += invM * lengthSq(gradI)
          f.scratch.rho[i] = rhoI
          let ci = rhoI * invRho0 - T(1)
          if ci <= T(0) and f.scratch.lam[i] >= T(0):
            f.scratch.dLam[i] = T(0)
          else:
            var dl = -omega * (ci + alphaTilde * f.scratch.lam[i]) / (sumG + alphaTilde + relaxEps)
            let nl = min(T(0), f.scratch.lam[i] + dl)
            dl = nl - f.scratch.lam[i]
            f.scratch.lam[i] = nl
            f.scratch.dLam[i] = dl

        for i in 0 ..< nf:
          let pi = f.scratch.pred[i]
          let li = f.scratch.dLam[i]
          var dpi = zeroPbfVec3[T]()
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            dpi = dpi + evalGradW(f.kernel, rv, length(rv)) * ((li + f.scratch.dLam[j]) * invRho0)
          if li != T(0):
            for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
              let b = int(f.scratch.sbIdx[k])
              let rv = pi - f.staticBoundaryPos[b]
              dpi = dpi + evalGradW(f.kernel, rv, length(rv)) * (li * f.staticBoundaryPsi[b] * invM * invRho0)
          f.scratch.dp[i] = dpi

        for i in 0 ..< nf:
          f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]
    else:
      for _ in 0 ..< nIter:
        for i in 0 ..< nf:
          let pi = f.scratch.pred[i]
          var rhoI = m * wSelf
          var gradI = zeroPbfVec3[T]()
          var sumG = T(0)
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            let r = length(rv)
            rhoI += m * evalW(f.kernel, r)
            let g = evalGradW(f.kernel, rv, r) * (m * invRho0)
            gradI = gradI + g
            sumG += invM * lengthSq(g)
          for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
            let b = int(f.scratch.sbIdx[k])
            let rv = pi - f.staticBoundaryPos[b]
            let r = length(rv)
            let psiB = f.staticBoundaryPsi[b]
            rhoI += psiB * evalW(f.kernel, r)
            gradI = gradI + evalGradW(f.kernel, rv, r) * (psiB * invRho0)
          sumG += invM * lengthSq(gradI)
          f.scratch.rho[i] = rhoI
          let ci = rhoI * invRho0 - T(1)
          if ci <= T(0) and f.scratch.lam[i] >= T(0):
            continue
          var dl = -(ci + alphaTilde * f.scratch.lam[i]) / (sumG + alphaTilde + relaxEps)
          let nl = min(T(0), f.scratch.lam[i] + dl)
          dl = nl - f.scratch.lam[i]
          f.scratch.lam[i] = nl
          if dl == T(0): continue
          f.scratch.pred[i] = f.scratch.pred[i] + gradI * (invM * dl)
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            f.scratch.pred[j] = f.scratch.pred[j] + evalGradW(f.kernel, rv, length(rv)) * (-dl * invRho0)

    for i in 0 ..< nf:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt

    if f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
      if f.cfg.vorticityEps > T(0):
        for i in 0 ..< nf:
          let pi = f.scratch.pred[i]
          let vi = f.vel[i]
          var w = zeroPbfVec3[T]()
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            w = w + cross(f.vel[j] - vi, evalGradW(f.kernel, rv, length(rv)))
          w = w * vol0
          f.scratch.vort[i] = w
          f.scratch.vortMag[i] = length(w)
      for i in 0 ..< nf:
        let pi = f.scratch.pred[i]
        let vi = f.vel[i]
        var eta = zeroPbfVec3[T]()
        var dvXsph = zeroPbfVec3[T]()
        for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          let j = int(f.scratch.ffIdx[k])
          let rv = pi - f.scratch.pred[j]
          let r = length(rv)
          if f.cfg.xsphViscosity > T(0):
            dvXsph = dvXsph + (f.vel[j] - vi) * (m / max(f.scratch.rho[j], minRho) * evalW(f.kernel, r))
          if f.cfg.vorticityEps > T(0):
            eta = eta + evalGradW(f.kernel, rv, r) * (f.scratch.vortMag[j] * vol0)
        var vNew = vi + dvXsph * f.cfg.xsphViscosity
        if f.cfg.vorticityEps > T(0):
          let eLen = length(eta)
          if eLen > vortNormEps:
            vNew = vNew + cross(eta * (T(1) / eLen), f.scratch.vort[i]) * (f.cfg.vorticityEps * subDt)
        f.scratch.dp[i] = vNew
      for i in 0 ..< nf:
        f.vel[i] = f.scratch.dp[i]

    for i in 0 ..< nf:
      f.pos[i] = f.scratch.pred[i]

func fluidPressureAt*[T: SomeFloat](f: PbfFluidSystem[T]; i: int; subDt: T): T {.inline.} =
  if i < 0 or i >= f.scratch.lam.len or subDt <= T(0):
    return T(0)
  -f.cfg.restDensity * f.scratch.lam[i] / (f.particleMass * subDt * subDt)

# --- Canonical FNV-1a State Hash ---

const
  FnvOffsetBasis64 = 0xcbf29ce484222325'u64
  FnvPrime64 = 0x100000001b3'u64

func mixBytes(h: var uint64; bits: uint64; nBytes: static[int]) {.inline.} =
  var v = bits
  for _ in 0 ..< nBytes:
    h = h xor (v and 0xff'u64)
    h = h * FnvPrime64
    v = v shr 8

func hashFloat[T: SomeFloat](h: var uint64; v: T) {.inline.} =
  let clean = if v == T(0): T(0) else: v
  when sizeof(T) == 4:
    mixBytes(h, uint64(cast[uint32](clean)), 4)
  else:
    mixBytes(h, cast[uint64](clean), 8)

func fluidStateHash*[T: SomeFloat](f: PbfFluidSystem[T]): uint64 =
  var h = FnvOffsetBasis64
  mixBytes(h, uint64(f.pos.len), 8)
  for i in 0 ..< f.pos.len:
    hashFloat(h, f.pos[i].x)
    hashFloat(h, f.pos[i].y)
    hashFloat(h, f.pos[i].z)
    hashFloat(h, f.vel[i].x)
    hashFloat(h, f.vel[i].y)
    hashFloat(h, f.vel[i].z)
  h
