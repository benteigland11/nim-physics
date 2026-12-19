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
    posX*, posY*, posZ*: seq[T]

  FluidSlabNeighbors* = object
    maxSlab*: int32
    counts*, slab*: seq[int32]
    ovCounts*, ovOff*, ovIdx*: seq[int32]
    hasOverflow*: bool
    active*: bool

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
    useSlabSimd*: bool
    slabMaxPerParticle*: int32

  PbfScratch*[T: SomeFloat] = object
    pred*, dp*, vort*: seq[PbfVec3[T]]
    lam*, dLam*, rho*, vortMag*: seq[T]
    ffCounts*, ffOff*, ffIdx*: seq[int32]
    sbCounts*, sbOff*, sbIdx*: seq[int32]
    predX*, predY*, predZ*: seq[T]
    velX*, velY*, velZ*: seq[T]
    dpX*, dpY*, dpZ*: seq[T]
    vortX*, vortY*, vortZ*: seq[T]
    sbPosX*, sbPosY*, sbPosZ*: seq[T]
    ffSlab*, sbSlab*: FluidSlabNeighbors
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
  let cap = max(1, expectedPts)
  FluidHashGrid[T](
    invH: T(1) / h,
    tableSize: tSize,
    mask: uint32(tSize - 1),
    cellStarts: newSeq[int32](tSize + 1),
    entries: newSeq[int32](cap),
    cellIdx: newSeq[int32](cap),
    posX: newSeq[T](cap),
    posY: newSeq[T](cap),
    posZ: newSeq[T](cap),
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


func rebuildFluidGridSoa*[T: SomeFloat](g: var FluidHashGrid[T]; px, py, pz: openArray[T]) =
  ## Rebuilds the counting-sort spatial hash grid in O(N) and packs bucket-contiguous
  ## SoA coordinates (posX, posY, posZ) for 4-wide ContigSlab neighbor queries.
  let n = px.len
  if g.entries.len < n:
    g.entries.setLen(n)
    g.cellIdx.setLen(n)
  if g.posX.len < n:
    g.posX.setLen(n); g.posY.setLen(n); g.posZ.setLen(n)
  let tSize = g.tableSize
  let mask = g.mask
  let invH = g.invH
  for b in 0 .. tSize: g.cellStarts[b] = 0'i32
  for i in 0 ..< n:
    let hc = hashCellPow2(
      int32(floor(px[i] * invH)),
      int32(floor(py[i] * invH)),
      int32(floor(pz[i] * invH)),
      mask,
    )
    g.cellIdx[i] = int32(hc)
    inc g.cellStarts[hc]
  var sum = 0'i32
  for b in 0 ..< tSize:
    let c = g.cellStarts[b]
    g.cellStarts[b] = sum
    sum += c
  g.cellStarts[tSize] = sum
  for i in 0 ..< n:
    let b = int(g.cellIdx[i])
    let dst = int(g.cellStarts[b])
    g.entries[dst] = int32(i)
    g.posX[dst] = px[i]
    g.posY[dst] = py[i]
    g.posZ[dst] = pz[i]
    g.cellStarts[b] = int32(dst + 1)
  for b in countdown(tSize, 1):
    g.cellStarts[b] = g.cellStarts[b - 1]
  g.cellStarts[0] = 0'i32

# --- Portable 4-Wide SIMD Primitives (Self-Contained, Zero Cross-Widget Imports) ---

type PbfF4[T: SomeFloat] = array[4, T]

func pbfSplat4[T: SomeFloat](x: T): PbfF4[T] {.inline.} = [x, x, x, x]
func pbfSet4[T: SomeFloat](a, b, c, d: T): PbfF4[T] {.inline.} = [a, b, c, d]
func pbfAdd4[T: SomeFloat](a, b: PbfF4[T]): PbfF4[T] {.inline.} = [a[0]+b[0], a[1]+b[1], a[2]+b[2], a[3]+b[3]]
func pbfSub4[T: SomeFloat](a, b: PbfF4[T]): PbfF4[T] {.inline.} = [a[0]-b[0], a[1]-b[1], a[2]-b[2], a[3]-b[3]]
func pbfMul4[T: SomeFloat](a, b: PbfF4[T]): PbfF4[T] {.inline.} = [a[0]*b[0], a[1]*b[1], a[2]*b[2], a[3]*b[3]]
func pbfDiv4[T: SomeFloat](a, b: PbfF4[T]): PbfF4[T] {.inline.} = [a[0]/b[0], a[1]/b[1], a[2]/b[2], a[3]/b[3]]
func pbfSqrt4[T: SomeFloat](a: PbfF4[T]): PbfF4[T] {.inline.} = [sqrt(a[0]), sqrt(a[1]), sqrt(a[2]), sqrt(a[3])]
func pbfMax4[T: SomeFloat](a, b: PbfF4[T]): PbfF4[T] {.inline.} = [max(a[0], b[0]), max(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3])]
func pbfHsum4[T: SomeFloat](a: PbfF4[T]): T {.inline.} = ((a[0] + a[1]) + (a[2] + a[3]))

# --- Single-Pass ContigSlab Neighbor Search with Deterministic Overflow CSR Fallback ---

func reserveSlab*(s: var FluidSlabNeighbors; n: int; maxSlab: int32 = 96'i32) =
  let ms = max(1'i32, maxSlab)
  s.maxSlab = ms
  if s.counts.len < n: s.counts.setLen(n)
  if s.ovCounts.len < n: s.ovCounts.setLen(n)
  if s.ovOff.len < n + 1: s.ovOff.setLen(n + 1)
  let slabLen = n * int(ms)
  if s.slab.len < slabLen: s.slab.setLen(slabLen)

func queryFluidNeighborsSlab*[T: SomeFloat](
  g: FluidHashGrid[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var FluidSlabNeighbors;
) =
  ## Single-pass ContigSlab neighbor query with Morton cell-cache, empty-bucket skip,
  ## 4-wide distance filtering, and deterministic 2nd-pass CSR overflow fallback.
  let nq = qx.len
  s.hasOverflow = false
  s.active = true
  if nq == 0: return
  let ms = if s.maxSlab > 0'i32: s.maxSlab else: 96'i32
  s.reserveSlab(nq, ms)
  if g.cellStarts[g.tableSize] == 0'i32:
    for i in 0 ..< nq:
      s.counts[i] = 0'i32; s.ovCounts[i] = 0'i32; s.ovOff[i] = 0'i32
    s.ovOff[nq] = 0'i32
    return

  let invH = g.invH
  let h2 = h * h
  let mask = g.mask
  let maxSlab = s.maxSlab
  var prevIx = low(int32); var prevIy = low(int32); var prevIz = low(int32)
  var nNonEmpty = 0
  var cachedStarts, cachedEnds: array[27, int32]

  for i in 0 ..< nq:
    let qxi = qx[i]; let qyi = qy[i]; let qzi = qz[i]
    let ix = int32(floor(qxi * invH))
    let iy = int32(floor(qyi * invH))
    let iz = int32(floor(qzi * invH))
    if ix != prevIx or iy != prevIy or iz != prevIz:
      prevIx = ix; prevIy = iy; prevIz = iz
      var seen: array[27, int32]
      var nSeen = 0
      nNonEmpty = 0
      for dx in -1'i32 .. 1'i32:
        for dy in -1'i32 .. 1'i32:
          for dz in -1'i32 .. 1'i32:
            let b = int32(hashCellPow2(ix + dx, iy + dy, iz + dz, mask))
            let bs = g.cellStarts[b]; let be = g.cellStarts[b + 1]
            if bs == be: continue
            var dup = false
            for u in 0 ..< nSeen:
              if seen[u] == b: dup = true; break
            if dup: continue
            seen[nSeen] = b; inc nSeen
            cachedStarts[nNonEmpty] = bs; cachedEnds[nNonEmpty] = be
            inc nNonEmpty

    let qxv = pbfSplat4(qxi); let qyv = pbfSplat4(qyi); let qzv = pbfSplat4(qzi)
    let baseOff = i * int(maxSlab)
    var cnt = 0'i32; var ov = 0'i32
    let i32 = int32(i)
    for bi in 0 ..< nNonEmpty:
      var k = int(cachedStarts[bi])
      let kEnd = int(cachedEnds[bi])
      while k + 4 <= kEnd:
        let dxv = pbfSub4(qxv, pbfSet4(g.posX[k], g.posX[k+1], g.posX[k+2], g.posX[k+3]))
        let dyv = pbfSub4(qyv, pbfSet4(g.posY[k], g.posY[k+1], g.posY[k+2], g.posY[k+3]))
        let dzv = pbfSub4(qzv, pbfSet4(g.posZ[k], g.posZ[k+1], g.posZ[k+2], g.posZ[k+3]))
        let d2v = pbfAdd4(pbfAdd4(pbfMul4(dxv, dxv), pbfMul4(dyv, dyv)), pbfMul4(dzv, dzv))
        for lane in 0 ..< 4:
          if d2v[lane] < h2:
            let j = g.entries[k + lane]
            if (not excludeSelf) or (j != i32):
              if cnt < maxSlab:
                s.slab[baseOff + int(cnt)] = j
                inc cnt
              else:
                inc ov
        k += 4
      while k < kEnd:
        let dx = qxi - g.posX[k]; let dy = qyi - g.posY[k]; let dz = qzi - g.posZ[k]
        if dx * dx + dy * dy + dz * dz < h2:
          let j = g.entries[k]
          if (not excludeSelf) or (j != i32):
            if cnt < maxSlab:
              s.slab[baseOff + int(cnt)] = j
              inc cnt
            else:
              inc ov
        inc k
    s.counts[i] = cnt
    s.ovCounts[i] = ov

  var totalOv = 0'i32
  for i in 0 ..< nq:
    s.ovOff[i] = totalOv
    totalOv += s.ovCounts[i]
  s.ovOff[nq] = totalOv
  if totalOv > 0'i32:
    s.hasOverflow = true
    if s.ovIdx.len < int(totalOv):
      s.ovIdx.setLen(max(int(totalOv), max(256, s.ovIdx.len * 2)))
    for i in 0 ..< nq:
      if s.ovCounts[i] == 0'i32: continue
      let qxi = qx[i]; let qyi = qy[i]; let qzi = qz[i]
      let ix = int32(floor(qxi * invH))
      let iy = int32(floor(qyi * invH))
      let iz = int32(floor(qzi * invH))
      var seen: array[27, int32]
      var nSeen = 0
      var seenValid = 0'i32
      var writePos = int(s.ovOff[i])
      let i32 = int32(i)
      for dx in -1'i32 .. 1'i32:
        for dy in -1'i32 .. 1'i32:
          for dz in -1'i32 .. 1'i32:
            let b = int32(hashCellPow2(ix + dx, iy + dy, iz + dz, mask))
            let bs = g.cellStarts[b]; let be = g.cellStarts[b + 1]
            if bs == be: continue
            var dup = false
            for u in 0 ..< nSeen:
              if seen[u] == b: dup = true; break
            if dup: continue
            seen[nSeen] = b; inc nSeen
            for k in int(bs) ..< int(be):
              let ddx = qxi - g.posX[k]; let ddy = qyi - g.posY[k]; let ddz = qzi - g.posZ[k]
              if ddx * ddx + ddy * ddy + ddz * ddz < h2:
                let j = g.entries[k]
                if (not excludeSelf) or (j != i32):
                  if seenValid >= maxSlab:
                    s.ovIdx[writePos] = j
                    inc writePos
                  inc seenValid

iterator fluidNeighbors*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): int32 =
  ## Unified iterator over fluid-fluid neighbor indices of particle `i` from the most
  ## recent substep (works transparently for both ContigSlab and legacy CSR paths).
  if f.scratch.ffSlab.active:
    let baseOff = i * int(f.scratch.ffSlab.maxSlab)
    let cnt = int(f.scratch.ffSlab.counts[i])
    for k in 0 ..< cnt:
      yield f.scratch.ffSlab.slab[baseOff + k]
    if f.scratch.ffSlab.hasOverflow:
      for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
        yield f.scratch.ffSlab.ovIdx[e]
  else:
    for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      yield f.scratch.ffIdx[k]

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
    useSlabSimd: true,
    slabMaxPerParticle: 96'i32,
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
  let ms = max(1'i32, f.cfg.slabMaxPerParticle)
  f.scratch.predX = newSeq[T](nf); f.scratch.predY = newSeq[T](nf); f.scratch.predZ = newSeq[T](nf)
  f.scratch.velX = newSeq[T](nf); f.scratch.velY = newSeq[T](nf); f.scratch.velZ = newSeq[T](nf)
  f.scratch.dpX = newSeq[T](nf); f.scratch.dpY = newSeq[T](nf); f.scratch.dpZ = newSeq[T](nf)
  f.scratch.vortX = newSeq[T](nf); f.scratch.vortY = newSeq[T](nf); f.scratch.vortZ = newSeq[T](nf)
  let sbCap = max(ns, f.staticBoundaryPos.len)
  f.scratch.sbPosX = newSeq[T](sbCap); f.scratch.sbPosY = newSeq[T](sbCap); f.scratch.sbPosZ = newSeq[T](sbCap)
  f.scratch.ffSlab.reserveSlab(nf, ms)
  f.scratch.sbSlab.reserveSlab(nf, ms)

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
  if f.scratch.predX.len < nf:
    f.scratch.predX.setLen(nf); f.scratch.predY.setLen(nf); f.scratch.predZ.setLen(nf)
  if f.scratch.velX.len < nf:
    f.scratch.velX.setLen(nf); f.scratch.velY.setLen(nf); f.scratch.velZ.setLen(nf)
  if f.scratch.dpX.len < nf:
    f.scratch.dpX.setLen(nf); f.scratch.dpY.setLen(nf); f.scratch.dpZ.setLen(nf)
  if f.scratch.vortX.len < nf:
    f.scratch.vortX.setLen(nf); f.scratch.vortY.setLen(nf); f.scratch.vortZ.setLen(nf)
  if f.cfg.useSlabSimd:
    let ms = max(1'i32, f.cfg.slabMaxPerParticle)
    f.scratch.ffSlab.reserveSlab(nf, ms)
    f.scratch.sbSlab.reserveSlab(nf, ms)

func step*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T) =
  let nf = f.pos.len
  if nf == 0 or dt <= T(0):
    return
  f.ensureScratch()
  if f.staticGridDirty:
    let ns = f.staticBoundaryPos.len
    if ns > 0:
      if f.cfg.mortonSortInterval > 0:
        sortStaticBoundariesMortonInternal(f)
      if f.staticGrid.tableSize < ns * 2:
        f.staticGrid = initFluidHashGrid[T](f.kernel.h, ns)
      if f.scratch.sbPosX.len < ns:
        f.scratch.sbPosX.setLen(ns); f.scratch.sbPosY.setLen(ns); f.scratch.sbPosZ.setLen(ns)
      for b in 0 ..< ns:
        f.scratch.sbPosX[b] = f.staticBoundaryPos[b].x
        f.scratch.sbPosY[b] = f.staticBoundaryPos[b].y
        f.scratch.sbPosZ[b] = f.staticBoundaryPos[b].z
      f.staticGrid.rebuildFluidGridSoa(
        f.scratch.sbPosX.toOpenArray(0, ns - 1),
        f.scratch.sbPosY.toOpenArray(0, ns - 1),
        f.scratch.sbPosZ.toOpenArray(0, ns - 1),
      )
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

  if f.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi:
    let ms = max(1'i32, f.cfg.slabMaxPerParticle)
    f.scratch.ffSlab.maxSlab = ms
    f.scratch.sbSlab.maxSlab = ms
    let cW = f.kernel.cW
    let cGradW = f.kernel.cGradW
    let invH = f.kernel.invH
    let h2 = f.kernel.h2
    let one4 = pbfSplat4(T(1))
    let zero4 = pbfSplat4(T(0))
    let four4 = pbfSplat4(T(4))
    let invH4 = pbfSplat4(invH)
    let cW4 = pbfSplat4(cW)
    let cG4 = pbfSplat4(cGradW)
    let m4 = pbfSplat4(m)
    let mInvRho0 = m * invRho0
    let mInvRho4 = pbfSplat4(mInvRho0)
    let invRho4 = pbfSplat4(invRho0)
    let cGInvRho4 = pbfSplat4(cGradW * invRho0)
    let minRho4 = pbfSplat4(minRho)
    let vol04 = pbfSplat4(vol0)
    let doXsph = f.cfg.xsphViscosity > T(0)
    let doVort = f.cfg.vorticityEps > T(0)

    for _ in 0 ..< nSub:
      if f.cfg.enableDomainClamp:
        let dMin = f.cfg.domainMin; let dMax = f.cfg.domainMax
        for i in 0 ..< nf:
          f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
          let p = f.pos[i] + f.vel[i] * subDt
          f.scratch.predX[i] = clamp(p.x, dMin.x, dMax.x)
          f.scratch.predY[i] = clamp(p.y, dMin.y, dMax.y)
          f.scratch.predZ[i] = clamp(p.z, dMin.z, dMax.z)
      else:
        for i in 0 ..< nf:
          f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
          let p = f.pos[i] + f.vel[i] * subDt
          f.scratch.predX[i] = p.x; f.scratch.predY[i] = p.y; f.scratch.predZ[i] = p.z

      f.fluidGrid.rebuildFluidGridSoa(
        f.scratch.predX.toOpenArray(0, nf - 1),
        f.scratch.predY.toOpenArray(0, nf - 1),
        f.scratch.predZ.toOpenArray(0, nf - 1),
      )
      f.fluidGrid.queryFluidNeighborsSlab(
        f.scratch.predX.toOpenArray(0, nf - 1),
        f.scratch.predY.toOpenArray(0, nf - 1),
        f.scratch.predZ.toOpenArray(0, nf - 1),
        f.kernel.h, true, f.scratch.ffSlab,
      )
      if hasStatic:
        f.staticGrid.queryFluidNeighborsSlab(
          f.scratch.predX.toOpenArray(0, nf - 1),
          f.scratch.predY.toOpenArray(0, nf - 1),
          f.scratch.predZ.toOpenArray(0, nf - 1),
          f.kernel.h, false, f.scratch.sbSlab,
        )
      else:
        f.scratch.sbSlab.active = false
        f.scratch.sbSlab.hasOverflow = false

      for i in 0 ..< nf: f.scratch.lam[i] = T(0)

      let ffMax = int(f.scratch.ffSlab.maxSlab)
      let sbMax = int(f.scratch.sbSlab.maxSlab)
      let ffHasOv = f.scratch.ffSlab.hasOverflow
      let sbHasOv = hasStatic and f.scratch.sbSlab.hasOverflow

      for _ in 0 ..< nIter:
        # Pass A: density + lambda
        for i in 0 ..< nf:
          let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
          let pxv = pbfSplat4(pxi); let pyv = pbfSplat4(pyi); let pzv = pbfSplat4(pzi)
          var rhoAcc = zero4; var gxAcc = zero4; var gyAcc = zero4; var gzAcc = zero4; var sumGAcc = zero4
          let fCnt = int(f.scratch.ffSlab.counts[i])
          let fBase = i * ffMax
          var k = 0
          while k + 4 <= fCnt:
            let j0 = f.scratch.ffSlab.slab[fBase + k]
            let j1 = f.scratch.ffSlab.slab[fBase + k + 1]
            let j2 = f.scratch.ffSlab.slab[fBase + k + 2]
            let j3 = f.scratch.ffSlab.slab[fBase + k + 3]
            let rx = pbfSub4(pxv, pbfSet4(f.scratch.predX[j0], f.scratch.predX[j1], f.scratch.predX[j2], f.scratch.predX[j3]))
            let ry = pbfSub4(pyv, pbfSet4(f.scratch.predY[j0], f.scratch.predY[j1], f.scratch.predY[j2], f.scratch.predY[j3]))
            let rz = pbfSub4(pzv, pbfSet4(f.scratch.predZ[j0], f.scratch.predZ[j1], f.scratch.predZ[j2], f.scratch.predZ[j3]))
            let r = pbfSqrt4(pbfAdd4(pbfAdd4(pbfMul4(rx, rx), pbfMul4(ry, ry)), pbfMul4(rz, rz)))
            let q = pbfMul4(r, invH4)
            let d = pbfMax4(zero4, pbfSub4(one4, q))
            let d2 = pbfMul4(d, d)
            let d3 = pbfMul4(d2, d)
            rhoAcc = pbfAdd4(rhoAcc, pbfMul4(pbfMul4(m4, cW4), pbfMul4(pbfMul4(d2, d2), pbfAdd4(one4, pbfMul4(four4, q)))))
            let gs = pbfMul4(pbfMul4(cG4, d3), mInvRho4)
            let gx = pbfMul4(rx, gs); let gy = pbfMul4(ry, gs); let gz = pbfMul4(rz, gs)
            gxAcc = pbfAdd4(gxAcc, gx); gyAcc = pbfAdd4(gyAcc, gy); gzAcc = pbfAdd4(gzAcc, gz)
            sumGAcc = pbfAdd4(sumGAcc, pbfAdd4(pbfAdd4(pbfMul4(gx, gx), pbfMul4(gy, gy)), pbfMul4(gz, gz)))
            k += 4
          var rhoI = m * wSelf + pbfHsum4(rhoAcc)
          var gxI = pbfHsum4(gxAcc); var gyI = pbfHsum4(gyAcc); var gzI = pbfHsum4(gzAcc)
          var sumG = invM * pbfHsum4(sumGAcc)
          template accF(jIdx: int32) =
            let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let q = sqrt(r2) * invH
              let d = T(1) - q
              let d2 = d * d
              rhoI += m * cW * (d2 * d2) * (T(1) + T(4) * q)
              let gs = cGradW * d2 * d * mInvRho0
              let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
              gxI += gx; gyI += gy; gzI += gz
              sumG += invM * (gx * gx + gy * gy + gz * gz)
          while k < fCnt: accF(f.scratch.ffSlab.slab[fBase + k]); inc k
          if ffHasOv:
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
              accF(f.scratch.ffSlab.ovIdx[e])

          if hasStatic:
            var sRho = zero4; var sgx = zero4; var sgy = zero4; var sgz = zero4
            let sCnt = int(f.scratch.sbSlab.counts[i])
            let sBase = i * sbMax
            var ks = 0
            while ks + 4 <= sCnt:
              let b0 = f.scratch.sbSlab.slab[sBase + ks]
              let b1 = f.scratch.sbSlab.slab[sBase + ks + 1]
              let b2 = f.scratch.sbSlab.slab[sBase + ks + 2]
              let b3 = f.scratch.sbSlab.slab[sBase + ks + 3]
              let rx = pbfSub4(pxv, pbfSet4(f.scratch.sbPosX[b0], f.scratch.sbPosX[b1], f.scratch.sbPosX[b2], f.scratch.sbPosX[b3]))
              let ry = pbfSub4(pyv, pbfSet4(f.scratch.sbPosY[b0], f.scratch.sbPosY[b1], f.scratch.sbPosY[b2], f.scratch.sbPosY[b3]))
              let rz = pbfSub4(pzv, pbfSet4(f.scratch.sbPosZ[b0], f.scratch.sbPosZ[b1], f.scratch.sbPosZ[b2], f.scratch.sbPosZ[b3]))
              let psi = pbfSet4(f.staticBoundaryPsi[b0], f.staticBoundaryPsi[b1], f.staticBoundaryPsi[b2], f.staticBoundaryPsi[b3])
              let r = pbfSqrt4(pbfAdd4(pbfAdd4(pbfMul4(rx, rx), pbfMul4(ry, ry)), pbfMul4(rz, rz)))
              let q = pbfMul4(r, invH4)
              let d = pbfMax4(zero4, pbfSub4(one4, q))
              let d2 = pbfMul4(d, d)
              sRho = pbfAdd4(sRho, pbfMul4(pbfMul4(psi, cW4), pbfMul4(pbfMul4(d2, d2), pbfAdd4(one4, pbfMul4(four4, q)))))
              let gs = pbfMul4(pbfMul4(cG4, pbfMul4(d2, d)), pbfMul4(psi, invRho4))
              sgx = pbfAdd4(sgx, pbfMul4(rx, gs)); sgy = pbfAdd4(sgy, pbfMul4(ry, gs)); sgz = pbfAdd4(sgz, pbfMul4(rz, gs))
              ks += 4
            rhoI += pbfHsum4(sRho)
            gxI += pbfHsum4(sgx); gyI += pbfHsum4(sgy); gzI += pbfHsum4(sgz)
            template accS(bIdx: int32) =
              let rx = pxi - f.scratch.sbPosX[bIdx]; let ry = pyi - f.scratch.sbPosY[bIdx]; let rz = pzi - f.scratch.sbPosZ[bIdx]
              let r2 = rx * rx + ry * ry + rz * rz
              if r2 < h2:
                let q = sqrt(r2) * invH
                let d = T(1) - q
                let d2 = d * d
                let psiB = f.staticBoundaryPsi[bIdx]
                rhoI += psiB * cW * (d2 * d2) * (T(1) + T(4) * q)
                let gs = cGradW * d2 * d * psiB * invRho0
                gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
            while ks < sCnt: accS(f.scratch.sbSlab.slab[sBase + ks]); inc ks
            if sbHasOv:
              for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
                accS(f.scratch.sbSlab.ovIdx[e])

          sumG += invM * (gxI * gxI + gyI * gyI + gzI * gzI)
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

        # Pass B: delta p
        for i in 0 ..< nf:
          let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
          let pxv = pbfSplat4(pxi); let pyv = pbfSplat4(pyi); let pzv = pbfSplat4(pzi)
          let li = f.scratch.dLam[i]; let liv = pbfSplat4(li)
          var dxA = zero4; var dyA = zero4; var dzA = zero4
          let fCnt = int(f.scratch.ffSlab.counts[i])
          let fBase = i * ffMax
          var k = 0
          while k + 4 <= fCnt:
            let j0 = f.scratch.ffSlab.slab[fBase + k]
            let j1 = f.scratch.ffSlab.slab[fBase + k + 1]
            let j2 = f.scratch.ffSlab.slab[fBase + k + 2]
            let j3 = f.scratch.ffSlab.slab[fBase + k + 3]
            let rx = pbfSub4(pxv, pbfSet4(f.scratch.predX[j0], f.scratch.predX[j1], f.scratch.predX[j2], f.scratch.predX[j3]))
            let ry = pbfSub4(pyv, pbfSet4(f.scratch.predY[j0], f.scratch.predY[j1], f.scratch.predY[j2], f.scratch.predY[j3]))
            let rz = pbfSub4(pzv, pbfSet4(f.scratch.predZ[j0], f.scratch.predZ[j1], f.scratch.predZ[j2], f.scratch.predZ[j3]))
            let r = pbfSqrt4(pbfAdd4(pbfAdd4(pbfMul4(rx, rx), pbfMul4(ry, ry)), pbfMul4(rz, rz)))
            let d = pbfMax4(zero4, pbfSub4(one4, pbfMul4(r, invH4)))
            let lj = pbfSet4(f.scratch.dLam[j0], f.scratch.dLam[j1], f.scratch.dLam[j2], f.scratch.dLam[j3])
            let s = pbfMul4(pbfMul4(cGInvRho4, pbfMul4(pbfMul4(d, d), d)), pbfAdd4(liv, lj))
            dxA = pbfAdd4(dxA, pbfMul4(rx, s)); dyA = pbfAdd4(dyA, pbfMul4(ry, s)); dzA = pbfAdd4(dzA, pbfMul4(rz, s))
            k += 4
          var dpx = pbfHsum4(dxA); var dpy = pbfHsum4(dyA); var dpz = pbfHsum4(dzA)
          template accBF(jIdx: int32) =
            let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let d = T(1) - sqrt(r2) * invH
              let s = cGradW * (d * d * d) * ((li + f.scratch.dLam[jIdx]) * invRho0)
              dpx += rx * s; dpy += ry * s; dpz += rz * s
          while k < fCnt: accBF(f.scratch.ffSlab.slab[fBase + k]); inc k
          if ffHasOv:
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]):
              accBF(f.scratch.ffSlab.ovIdx[e])

          if hasStatic and li != T(0):
            let sScale = cGradW * li * invM * invRho0
            let sScale4 = pbfSplat4(sScale)
            var sdx = zero4; var sdy = zero4; var sdz = zero4
            let sCnt = int(f.scratch.sbSlab.counts[i])
            let sBase = i * sbMax
            var ks = 0
            while ks + 4 <= sCnt:
              let b0 = f.scratch.sbSlab.slab[sBase + ks]
              let b1 = f.scratch.sbSlab.slab[sBase + ks + 1]
              let b2 = f.scratch.sbSlab.slab[sBase + ks + 2]
              let b3 = f.scratch.sbSlab.slab[sBase + ks + 3]
              let rx = pbfSub4(pxv, pbfSet4(f.scratch.sbPosX[b0], f.scratch.sbPosX[b1], f.scratch.sbPosX[b2], f.scratch.sbPosX[b3]))
              let ry = pbfSub4(pyv, pbfSet4(f.scratch.sbPosY[b0], f.scratch.sbPosY[b1], f.scratch.sbPosY[b2], f.scratch.sbPosY[b3]))
              let rz = pbfSub4(pzv, pbfSet4(f.scratch.sbPosZ[b0], f.scratch.sbPosZ[b1], f.scratch.sbPosZ[b2], f.scratch.sbPosZ[b3]))
              let psi = pbfSet4(f.staticBoundaryPsi[b0], f.staticBoundaryPsi[b1], f.staticBoundaryPsi[b2], f.staticBoundaryPsi[b3])
              let r = pbfSqrt4(pbfAdd4(pbfAdd4(pbfMul4(rx, rx), pbfMul4(ry, ry)), pbfMul4(rz, rz)))
              let d = pbfMax4(zero4, pbfSub4(one4, pbfMul4(r, invH4)))
              let s = pbfMul4(pbfMul4(sScale4, pbfMul4(pbfMul4(d, d), d)), psi)
              sdx = pbfAdd4(sdx, pbfMul4(rx, s)); sdy = pbfAdd4(sdy, pbfMul4(ry, s)); sdz = pbfAdd4(sdz, pbfMul4(rz, s))
              ks += 4
            dpx += pbfHsum4(sdx); dpy += pbfHsum4(sdy); dpz += pbfHsum4(sdz)
            template accBS(bIdx: int32) =
              let rx = pxi - f.scratch.sbPosX[bIdx]; let ry = pyi - f.scratch.sbPosY[bIdx]; let rz = pzi - f.scratch.sbPosZ[bIdx]
              let r2 = rx * rx + ry * ry + rz * rz
              if r2 < h2:
                let d = T(1) - sqrt(r2) * invH
                let s = sScale * (d * d * d) * f.staticBoundaryPsi[bIdx]
                dpx += rx * s; dpy += ry * s; dpz += rz * s
            while ks < sCnt: accBS(f.scratch.sbSlab.slab[sBase + ks]); inc ks
            if sbHasOv:
              for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]):
                accBS(f.scratch.sbSlab.ovIdx[e])

          f.scratch.dpX[i] = dpx; f.scratch.dpY[i] = dpy; f.scratch.dpZ[i] = dpz

        for i in 0 ..< nf:
          f.scratch.predX[i] += f.scratch.dpX[i]
          f.scratch.predY[i] += f.scratch.dpY[i]
          f.scratch.predZ[i] += f.scratch.dpZ[i]

      for i in 0 ..< nf:
        let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
        f.scratch.velX[i] = (pxi - f.pos[i].x) * invSubDt
        f.scratch.velY[i] = (pyi - f.pos[i].y) * invSubDt
        f.scratch.velZ[i] = (pzi - f.pos[i].z) * invSubDt
        f.pos[i] = pbfVec3(pxi, pyi, pzi)

      if doVort:
        for i in 0 ..< nf:
          let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
          let vxi = f.scratch.velX[i]; let vyi = f.scratch.velY[i]; let vzi = f.scratch.velZ[i]
          let pxv = pbfSplat4(pxi); let pyv = pbfSplat4(pyi); let pzv = pbfSplat4(pzi)
          let vxv = pbfSplat4(vxi); let vyv = pbfSplat4(vyi); let vzv = pbfSplat4(vzi)
          var wxA = zero4; var wyA = zero4; var wzA = zero4
          let fCnt = int(f.scratch.ffSlab.counts[i]); let fBase = i * ffMax
          var k = 0
          while k + 4 <= fCnt:
            let j0 = f.scratch.ffSlab.slab[fBase + k]; let j1 = f.scratch.ffSlab.slab[fBase + k + 1]
            let j2 = f.scratch.ffSlab.slab[fBase + k + 2]; let j3 = f.scratch.ffSlab.slab[fBase + k + 3]
            let rx = pbfSub4(pxv, pbfSet4(f.scratch.predX[j0], f.scratch.predX[j1], f.scratch.predX[j2], f.scratch.predX[j3]))
            let ry = pbfSub4(pyv, pbfSet4(f.scratch.predY[j0], f.scratch.predY[j1], f.scratch.predY[j2], f.scratch.predY[j3]))
            let rz = pbfSub4(pzv, pbfSet4(f.scratch.predZ[j0], f.scratch.predZ[j1], f.scratch.predZ[j2], f.scratch.predZ[j3]))
            let r = pbfSqrt4(pbfAdd4(pbfAdd4(pbfMul4(rx, rx), pbfMul4(ry, ry)), pbfMul4(rz, rz)))
            let d = pbfMax4(zero4, pbfSub4(one4, pbfMul4(r, invH4)))
            let gs = pbfMul4(cG4, pbfMul4(pbfMul4(d, d), d))
            let gx = pbfMul4(rx, gs); let gy = pbfMul4(ry, gs); let gz = pbfMul4(rz, gs)
            let dvx = pbfSub4(pbfSet4(f.scratch.velX[j0], f.scratch.velX[j1], f.scratch.velX[j2], f.scratch.velX[j3]), vxv)
            let dvy = pbfSub4(pbfSet4(f.scratch.velY[j0], f.scratch.velY[j1], f.scratch.velY[j2], f.scratch.velY[j3]), vyv)
            let dvz = pbfSub4(pbfSet4(f.scratch.velZ[j0], f.scratch.velZ[j1], f.scratch.velZ[j2], f.scratch.velZ[j3]), vzv)
            wxA = pbfAdd4(wxA, pbfSub4(pbfMul4(dvy, gz), pbfMul4(dvz, gy)))
            wyA = pbfAdd4(wyA, pbfSub4(pbfMul4(dvz, gx), pbfMul4(dvx, gz)))
            wzA = pbfAdd4(wzA, pbfSub4(pbfMul4(dvx, gy), pbfMul4(dvy, gx)))
            k += 4
          var wx = pbfHsum4(wxA); var wy = pbfHsum4(wyA); var wz = pbfHsum4(wzA)
          template accVC(jIdx: int32) =
            let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let d = T(1) - sqrt(r2) * invH
              let gs = cGradW * (d * d * d)
              let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
              let dvx = f.scratch.velX[jIdx] - vxi; let dvy = f.scratch.velY[jIdx] - vyi; let dvz = f.scratch.velZ[jIdx] - vzi
              wx += dvy * gz - dvz * gy; wy += dvz * gx - dvx * gz; wz += dvx * gy - dvy * gx
          while k < fCnt: accVC(f.scratch.ffSlab.slab[fBase + k]); inc k
          if ffHasOv:
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accVC(f.scratch.ffSlab.ovIdx[e])
          wx *= vol0; wy *= vol0; wz *= vol0
          f.scratch.vortX[i] = wx; f.scratch.vortY[i] = wy; f.scratch.vortZ[i] = wz
          f.scratch.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

      if doXsph or doVort:
        for i in 0 ..< nf:
          let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
          let vxi = f.scratch.velX[i]; let vyi = f.scratch.velY[i]; let vzi = f.scratch.velZ[i]
          let pxv = pbfSplat4(pxi); let pyv = pbfSplat4(pyi); let pzv = pbfSplat4(pzi)
          let vxv = pbfSplat4(vxi); let vyv = pbfSplat4(vyi); let vzv = pbfSplat4(vzi)
          var dxA = zero4; var dyA = zero4; var dzA = zero4
          var exA = zero4; var eyA = zero4; var ezA = zero4
          let fCnt = int(f.scratch.ffSlab.counts[i]); let fBase = i * ffMax
          var k = 0
          while k + 4 <= fCnt:
            let j0 = f.scratch.ffSlab.slab[fBase + k]; let j1 = f.scratch.ffSlab.slab[fBase + k + 1]
            let j2 = f.scratch.ffSlab.slab[fBase + k + 2]; let j3 = f.scratch.ffSlab.slab[fBase + k + 3]
            let rx = pbfSub4(pxv, pbfSet4(f.scratch.predX[j0], f.scratch.predX[j1], f.scratch.predX[j2], f.scratch.predX[j3]))
            let ry = pbfSub4(pyv, pbfSet4(f.scratch.predY[j0], f.scratch.predY[j1], f.scratch.predY[j2], f.scratch.predY[j3]))
            let rz = pbfSub4(pzv, pbfSet4(f.scratch.predZ[j0], f.scratch.predZ[j1], f.scratch.predZ[j2], f.scratch.predZ[j3]))
            let r = pbfSqrt4(pbfAdd4(pbfAdd4(pbfMul4(rx, rx), pbfMul4(ry, ry)), pbfMul4(rz, rz)))
            let q = pbfMul4(r, invH4)
            let d = pbfMax4(zero4, pbfSub4(one4, q))
            let d2 = pbfMul4(d, d)
            if doXsph:
              let w = pbfMul4(cW4, pbfMul4(pbfMul4(d2, d2), pbfAdd4(one4, pbfMul4(four4, q))))
              let rhoJ = pbfMax4(pbfSet4(f.scratch.rho[j0], f.scratch.rho[j1], f.scratch.rho[j2], f.scratch.rho[j3]), minRho4)
              let s = pbfMul4(pbfDiv4(m4, rhoJ), w)
              dxA = pbfAdd4(dxA, pbfMul4(pbfSub4(pbfSet4(f.scratch.velX[j0], f.scratch.velX[j1], f.scratch.velX[j2], f.scratch.velX[j3]), vxv), s))
              dyA = pbfAdd4(dyA, pbfMul4(pbfSub4(pbfSet4(f.scratch.velY[j0], f.scratch.velY[j1], f.scratch.velY[j2], f.scratch.velY[j3]), vyv), s))
              dzA = pbfAdd4(dzA, pbfMul4(pbfSub4(pbfSet4(f.scratch.velZ[j0], f.scratch.velZ[j1], f.scratch.velZ[j2], f.scratch.velZ[j3]), vzv), s))
            if doVort:
              let vm = pbfSet4(f.scratch.vortMag[j0], f.scratch.vortMag[j1], f.scratch.vortMag[j2], f.scratch.vortMag[j3])
              let gs = pbfMul4(pbfMul4(cG4, pbfMul4(d2, d)), pbfMul4(vm, vol04))
              exA = pbfAdd4(exA, pbfMul4(rx, gs)); eyA = pbfAdd4(eyA, pbfMul4(ry, gs)); ezA = pbfAdd4(ezA, pbfMul4(rz, gs))
            k += 4
          var dvx = pbfHsum4(dxA); var dvy = pbfHsum4(dyA); var dvz = pbfHsum4(dzA)
          var ex = pbfHsum4(exA); var ey = pbfHsum4(eyA); var ez = pbfHsum4(ezA)
          template accVX(jIdx: int32) =
            let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let q = sqrt(r2) * invH
              let d = T(1) - q
              let d2 = d * d
              if doXsph:
                let w = cW * (d2 * d2) * (T(1) + T(4) * q)
                let s = (m / max(f.scratch.rho[jIdx], minRho)) * w
                dvx += (f.scratch.velX[jIdx] - vxi) * s
                dvy += (f.scratch.velY[jIdx] - vyi) * s
                dvz += (f.scratch.velZ[jIdx] - vzi) * s
              if doVort:
                let gs = cGradW * (d2 * d) * f.scratch.vortMag[jIdx] * vol0
                ex += rx * gs; ey += ry * gs; ez += rz * gs
          while k < fCnt: accVX(f.scratch.ffSlab.slab[fBase + k]); inc k
          if ffHasOv:
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accVX(f.scratch.ffSlab.ovIdx[e])
          var vnx = vxi + dvx * f.cfg.xsphViscosity
          var vny = vyi + dvy * f.cfg.xsphViscosity
          var vnz = vzi + dvz * f.cfg.xsphViscosity
          if doVort:
            let eLen = sqrt(ex * ex + ey * ey + ez * ez)
            if eLen > vortNormEps:
              let invE = T(1) / eLen
              let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
              let wx = f.scratch.vortX[i]; let wy = f.scratch.vortY[i]; let wz = f.scratch.vortZ[i]
              vnx += (ny * wz - nz * wy) * f.cfg.vorticityEps * subDt
              vny += (nz * wx - nx * wz) * f.cfg.vorticityEps * subDt
              vnz += (nx * wy - ny * wx) * f.cfg.vorticityEps * subDt
          f.vel[i] = pbfVec3(vnx, vny, vnz)
      else:
        for i in 0 ..< nf:
          f.vel[i] = pbfVec3(f.scratch.velX[i], f.scratch.velY[i], f.scratch.velZ[i])
    return

  f.scratch.ffSlab.active = false
  f.scratch.sbSlab.active = false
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
