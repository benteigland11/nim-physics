## Zero-allocation 3D XPBD-PBF Fluid Solver parameterized over `T: SomeFloat`.
##
## Features:
## - Power-of-two bitmask `FluidHashGrid[T]` with:
##   - Single-pass `ContigSlab` (`FluidSlabNeighbors`) + bucket-contiguous SoA +
##     Morton cell-cache + 4-wide `Simd4` distance filter + deterministic overflow CSR
##   - Thread-safe 2-pass parallel CSR neighbor search (legacy/coupling path)
## - Fused r-cancelled Wendland C2 `Simd4` workers (Pass A, Pass B, VortCurl, VortXSPH)
##   with canonical binary-tree `hsum4` reduction (`SSE2 == AVX2 == ORC`)
## - Variational unilateral XPBD-PBF (`lambda_b = 0`, zero warm-start) in Jacobi
##   (`omega = 0.50`, default, bitwise-exact `T = 1..8`) and opt-in serial Gauss-Seidel
## - XSPH viscosity + volume-scaled Macklin & Muller (2013) vorticity confinement
## - Bitwise-identical `step` and `stepParallel` via Cartograph `ForkJoinPool`
## - Canonical `fluidStateHash` via `determinism.nim` `StateHasher`

import std/math
import ../math/[vec3, morton3d, simd4]
import ../determinism
import ../parallel/[pool, radix_sort]
import ./kernels
import ./boundary

type
  PbfSolverMode* = enum
    psmJacobi        ## Default: variational XPBD Jacobi (omega = 0.50), bitwise-exact T=1..8
    psmGaussSeidel   ## Opt-in serial Gauss-Seidel (omega = 1.0)

  PbfCflMode* = enum
    pcmFrameLevel    ## Design A (default): nSub = clamp(ceil(dt / dtCfl), minSub, maxSub), uniform subDt
    pcmMidFrame      ## Design B (opt-in): dynamic tRem loop recomputing dtCfl before each substep

  FluidPhaseDef*[T: SomeFloat] = object
    restDensity*: T        ## e.g. 1000.0 (water), 500.0 (oil), 5000.0 (heavy liquid)
    xsphViscosity*: T      ## Per-phase XSPH coefficient c_p >= 0
    vorticityEps*: T       ## Per-phase vorticity confinement eps_p >= 0

  PbfConfig*[T: SomeFloat] = object
    restDensity*: T           ## Default: 1000.0 kg/m^3
    particleSpacing*: T       ## Default: 0.05 m
    supportScale*: T          ## Default: 2.1 (H = supportScale * particleSpacing)
    kernelKind*: FluidKernelKind  ## Default: fkWendlandC2
    solverMode*: PbfSolverMode    ## Default: psmJacobi
    substeps*: int            ## Default: 2
    iterations*: int          ## Default: 6
    jacobiOmega*: T           ## Default: 0.50
    compliance*: T            ## Default: 0.0 (incompressible XPBD-PBF)
    relaxationEps*: T         ## Default: 1e-6 (f32) / 1e-12 (f64)
    xsphViscosity*: T         ## Default: 0.02
    vorticityEps*: T          ## Default: 0.01 (0 disables vorticity confinement)
    gravity*: Vec3[T]         ## Default: (0, -9.81, 0)
    enableDomainClamp*: bool  ## Optional safety AABB clamp (default: false)
    domainMin*, domainMax*: Vec3[T]
    mortonSortInterval*: int  ## Default: 0 (disabled). Recommended: 8 for N >= 4,096.
    useSlabSimd*: bool        ## Default: true (ContigSlab + fused Wendland C2 Simd4 fast path)
    slabMaxPerParticle*: int32 ## Default: 96 (fixed-stride slab width before CSR overflow)
    enableCfl*: bool          ## Default: false (opt-in deterministic CFL adaptive substepping)
    cflFactor*: T             ## Default: 0.45
    cflMinSubsteps*: int      ## Default: 1
    cflMaxSubsteps*: int      ## Default: 16
    cflMode*: PbfCflMode      ## Default: pcmFrameLevel

  FluidHashGrid*[T: SomeFloat] = object
    invH*: T
    tableSize*: int
    mask*: uint32
    cellStarts*: seq[int32]
    entries*: seq[int32]
    cellIdx*: seq[int32]
    posX*, posY*, posZ*: seq[T]  ## Bucket-contiguous SoA coordinates (populated by rebuildFluidGridSoa)

  FluidSlabNeighbors* = object
    maxSlab*: int32
    counts*, slab*: seq[int32]
    ovCounts*, ovOff*, ovIdx*: seq[int32]
    hasOverflow*: bool
    active*: bool

  PbfScratch*[T: SomeFloat] = object
    pred*, dp*, vort*: seq[Vec3[T]]
    lam*, dLam*, rho*, vortMag*: seq[T]
    ffCounts*, ffOff*, ffIdx*: seq[int32]
    sbCounts*, sbOff*, sbIdx*: seq[int32]
    dbCounts*, dbOff*, dbIdx*: seq[int32]
    # ContigSlab + SoA scratch (Slice 17)
    predX*, predY*, predZ*: seq[T]
    velX*, velY*, velZ*: seq[T]
    dpX*, dpY*, dpZ*: seq[T]
    vortX*, vortY*, vortZ*: seq[T]
    sbPosX*, sbPosY*, sbPosZ*: seq[T]
    ffSlab*, sbSlab*: FluidSlabNeighbors
    # Morton sort scratch
    mortonEntries*: seq[tuple[key: uint64, idx: int32]]
    mortonRadixScratch*: seq[tuple[key: uint64, idx: int32]]
    mortonTmpPos*: seq[Vec3[T]]
    mortonTmpVel*: seq[Vec3[T]]
    mortonTmpIds*: seq[int32]
    mortonTmpPhaseId*: seq[uint16]
    mortonTmpMass*: seq[T]
    mortonTmpInvMass*: seq[T]

  PbfFluidSystem*[T: SomeFloat] = object
    cfg*: PbfConfig[T]
    kernel*: FluidKernel[T]
    particleMass*: T
    invParticleMass*: T
    pos*, vel*: seq[Vec3[T]]
    staticBoundaryPos*: seq[Vec3[T]]
    staticBoundaryPsi*: seq[T]
    fluidGrid*: FluidHashGrid[T]
    staticGrid*: FluidHashGrid[T]
    staticGridDirty*: bool
    scratch*: PbfScratch[T]
    particleIds*: seq[int32]  ## Optional; permuted alongside pos/vel if len == pos.len
    stepCounter*: int         ## Incremented once per top-level step
    isMultiphase*: bool       ## Default: false (zero-overhead single-phase fast path)
    phases*: seq[FluidPhaseDef[T]]
    cohesionMatrix*: seq[T]   ## Flattened P x P symmetric matrix gamma[p * P + q]
    phaseId*: seq[uint16]     ## Per-particle phase index (len == pos.len when isMultiphase)
    pMass*: seq[T]            ## Per-particle mass m_i = rho_{0,p} * sp^3
    pInvMass*: seq[T]         ## Per-particle inverse mass w_i = 1 / m_i
    lastSubsteps*: int        ## Number of substeps executed in most recent step/stepParallel

func defaultPbfConfig*[T: SomeFloat](particleSpacing: T = T(0.05)): PbfConfig[T] =
  let eps = when T is float32: T(1e-6) else: T(1e-12)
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
    gravity: vec3(T(0), T(-9.81), T(0)),
    enableDomainClamp: false,
    domainMin: vec3(T(-1e6), T(-1e6), T(-1e6)),
    domainMax: vec3(T(1e6), T(1e6), T(1e6)),
    mortonSortInterval: 0,
    useSlabSimd: true,
    slabMaxPerParticle: 96'i32,
    enableCfl: false,
    cflFactor: T(0.45),
    cflMinSubsteps: 1,
    cflMaxSubsteps: 16,
    cflMode: pcmFrameLevel,
  )

func nextPow2Fluid(x: int): int {.inline.} =
  var p = 64
  while p < x:
    p = p shl 1
  p

func hashCellPow2(ix, iy, iz: int32; mask: uint32): int {.inline.} =
  let h = (uint32(ix) * 73856093'u32) xor
          (uint32(iy) * 19349663'u32) xor
          (uint32(iz) * 83492791'u32)
  int(h and mask)

proc initFluidHashGrid*[T: SomeFloat](h: T; expectedPts: int = 256): FluidHashGrid[T] =
  assert h > T(0), "FluidHashGrid cell size h must be positive"
  let tSize = nextPow2Fluid(max(512, expectedPts * 2))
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

proc rebuildFluidGrid*[T: SomeFloat](g: var FluidHashGrid[T]; pts: openArray[Vec3[T]]) =
  ## Rebuilds the counting-sort spatial hash grid in O(N) with zero steady-state allocations.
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

proc rebuildFluidGridSoa*[T: SomeFloat](g: var FluidHashGrid[T]; px, py, pz: openArray[T]) =
  ## Rebuilds the counting-sort spatial hash grid in O(N) and packs bucket-contiguous
  ## SoA coordinates (`posX`, `posY`, `posZ`) for 4-wide `Simd4` slab neighbor queries.
  ## Preserves identical `cellStarts` and `entries` layout to `rebuildFluidGrid`.
  let n = px.len
  if g.entries.len < n:
    g.entries.setLen(n)
    g.cellIdx.setLen(n)
  if g.posX.len < n:
    g.posX.setLen(n)
    g.posY.setLen(n)
    g.posZ.setLen(n)
  let tSize = g.tableSize
  let mask = g.mask
  let invH = g.invH

  for b in 0 .. tSize:
    g.cellStarts[b] = 0'i32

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

# --- Single-Pass ContigSlab + Simd4 Neighbor Search with Deterministic Overflow Fallback ---

proc reserveSlab*(s: var FluidSlabNeighbors; n: int; maxSlab: int32 = 96'i32) =
  let ms = max(1'i32, maxSlab)
  s.maxSlab = ms
  if s.counts.len < n: s.counts.setLen(n)
  if s.ovCounts.len < n: s.ovCounts.setLen(n)
  if s.ovOff.len < n + 1: s.ovOff.setLen(n + 1)
  let slabLen = n * int(ms)
  if s.slab.len < slabLen: s.slab.setLen(slabLen)

type
  SlabQueryCtx[T: SomeFloat] = object
    nQuery: int
    invH, h2: T
    mask: uint32
    excludeSelf: bool
    maxSlab: int32
    qx, qy, qz: ptr UncheckedArray[T]
    cellStarts, entries: ptr UncheckedArray[int32]
    gx, gy, gz: ptr UncheckedArray[T]
    counts, slab, ovCounts, ovOff, ovIdx: ptr UncheckedArray[int32]

proc slabQueryPass1Worker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SlabQueryCtx[T]](rawCtx)
  let invH = c.invH
  let h2 = c.h2
  let mask = c.mask
  let excl = c.excludeSelf
  let maxSlab = c.maxSlab

  var prevIx = low(int32)
  var prevIy = low(int32)
  var prevIz = low(int32)
  var nNonEmpty = 0
  var cachedStarts: array[27, int32]
  var cachedEnds: array[27, int32]

  for i in startIdx ..< endIdx:
    let qxi = c.qx[i]
    let qyi = c.qy[i]
    let qzi = c.qz[i]
    let ix = int32(floor(qxi * invH))
    let iy = int32(floor(qyi * invH))
    let iz = int32(floor(qzi * invH))

    if ix != prevIx or iy != prevIy or iz != prevIz:
      prevIx = ix; prevIy = iy; prevIz = iz
      var seen: array[27, int32]
      var nSeen = 0
      nNonEmpty = 0
      for dz in -1'i32 .. 1'i32:
        for dy in -1'i32 .. 1'i32:
          for dx in -1'i32 .. 1'i32:
            let b = int32(hashCellPow2(ix + dx, iy + dy, iz + dz, mask))
            let bs = c.cellStarts[b]
            let be = c.cellStarts[b + 1]
            if bs == be: continue
            var dup = false
            for s in 0 ..< nSeen:
              if seen[s] == b:
                dup = true; break
            if dup: continue
            seen[nSeen] = b; inc nSeen
            cachedStarts[nNonEmpty] = bs
            cachedEnds[nNonEmpty] = be
            inc nNonEmpty

    let qxv = splat4(qxi)
    let qyv = splat4(qyi)
    let qzv = splat4(qzi)
    let baseOff = i * int(maxSlab)
    var cnt = 0'i32
    var ov = 0'i32
    let i32 = int32(i)

    for bi in 0 ..< nNonEmpty:
      var k = int(cachedStarts[bi])
      let kEnd = int(cachedEnds[bi])
      while k + 4 <= kEnd:
        let dxv = qxv - set4(c.gx[k], c.gx[k+1], c.gx[k+2], c.gx[k+3])
        let dyv = qyv - set4(c.gy[k], c.gy[k+1], c.gy[k+2], c.gy[k+3])
        let dzv = qzv - set4(c.gz[k], c.gz[k+1], c.gz[k+2], c.gz[k+3])
        let d2v = dxv * dxv + dyv * dyv + dzv * dzv
        let d2a = unpack4(d2v)
        for lane in 0 ..< 4:
          if d2a[lane] < h2:
            let j = c.entries[k + lane]
            if (not excl) or (j != i32):
              if cnt < maxSlab:
                c.slab[baseOff + int(cnt)] = j
                inc cnt
              else:
                inc ov
        k += 4
      while k < kEnd:
        let dx = qxi - c.gx[k]
        let dy = qyi - c.gy[k]
        let dz = qzi - c.gz[k]
        if dx * dx + dy * dy + dz * dz < h2:
          let j = c.entries[k]
          if (not excl) or (j != i32):
            if cnt < maxSlab:
              c.slab[baseOff + int(cnt)] = j
              inc cnt
            else:
              inc ov
        inc k

    c.counts[i] = cnt
    c.ovCounts[i] = ov

proc slabQueryOverflowWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SlabQueryCtx[T]](rawCtx)
  let invH = c.invH
  let h2 = c.h2
  let mask = c.mask
  let excl = c.excludeSelf
  let maxSlab = c.maxSlab
  for i in startIdx ..< endIdx:
    if c.ovCounts[i] == 0'i32: continue
    let qxi = c.qx[i]; let qyi = c.qy[i]; let qzi = c.qz[i]
    let ix = int32(floor(qxi * invH))
    let iy = int32(floor(qyi * invH))
    let iz = int32(floor(qzi * invH))
    var seen: array[27, int32]
    var nSeen = 0
    var seenValid = 0'i32
    var writePos = int(c.ovOff[i])
    let i32 = int32(i)
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let b = int32(hashCellPow2(ix + dx, iy + dy, iz + dz, mask))
          let bs = c.cellStarts[b]
          let be = c.cellStarts[b + 1]
          if bs == be: continue
          var dup = false
          for s in 0 ..< nSeen:
            if seen[s] == b: dup = true; break
          if dup: continue
          seen[nSeen] = b; inc nSeen
          for k in int(bs) ..< int(be):
            let ddx = qxi - c.gx[k]
            let ddy = qyi - c.gy[k]
            let ddz = qzi - c.gz[k]
            if ddx * ddx + ddy * ddy + ddz * ddz < h2:
              let j = c.entries[k]
              if (not excl) or (j != i32):
                if seenValid >= maxSlab:
                  c.ovIdx[writePos] = j
                  inc writePos
                inc seenValid

proc queryFluidNeighborsSlabImpl[T: SomeFloat](
  g: FluidHashGrid[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var FluidSlabNeighbors;
  poolPtr: ptr ForkJoinPool;
) =
  let nq = qx.len
  s.hasOverflow = false
  s.active = true
  if nq == 0:
    return
  let ms = if s.maxSlab > 0'i32: s.maxSlab else: 96'i32
  s.reserveSlab(nq, ms)
  if g.cellStarts[g.tableSize] == 0'i32:
    for i in 0 ..< nq:
      s.counts[i] = 0'i32
      s.ovCounts[i] = 0'i32
      s.ovOff[i] = 0'i32
    s.ovOff[nq] = 0'i32
    return
  var ctx = SlabQueryCtx[T](
    nQuery: nq, invH: g.invH, h2: h * h, mask: g.mask,
    excludeSelf: excludeSelf, maxSlab: s.maxSlab,
    qx: cast[ptr UncheckedArray[T]](unsafeAddr qx[0]),
    qy: cast[ptr UncheckedArray[T]](unsafeAddr qy[0]),
    qz: cast[ptr UncheckedArray[T]](unsafeAddr qz[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    gx: cast[ptr UncheckedArray[T]](unsafeAddr g.posX[0]),
    gy: cast[ptr UncheckedArray[T]](unsafeAddr g.posY[0]),
    gz: cast[ptr UncheckedArray[T]](unsafeAddr g.posZ[0]),
    counts: cast[ptr UncheckedArray[int32]](addr s.counts[0]),
    slab: cast[ptr UncheckedArray[int32]](addr s.slab[0]),
    ovCounts: cast[ptr UncheckedArray[int32]](addr s.ovCounts[0]),
    ovOff: cast[ptr UncheckedArray[int32]](addr s.ovOff[0]),
    ovIdx: nil,
  )
  if poolPtr != nil:
    poolPtr[].parallelFor(nq, 64, slabQueryPass1Worker[T], addr ctx)
  else:
    slabQueryPass1Worker[T](0, nq, addr ctx)

  var totalOv = 0'i32
  for i in 0 ..< nq:
    s.ovOff[i] = totalOv
    totalOv += s.ovCounts[i]
  s.ovOff[nq] = totalOv
  if totalOv > 0'i32:
    s.hasOverflow = true
    if s.ovIdx.len < int(totalOv):
      s.ovIdx.setLen(max(int(totalOv), max(256, s.ovIdx.len * 2)))
    ctx.ovIdx = cast[ptr UncheckedArray[int32]](addr s.ovIdx[0])
    if poolPtr != nil:
      poolPtr[].parallelFor(nq, 64, slabQueryOverflowWorker[T], addr ctx)
    else:
      slabQueryOverflowWorker[T](0, nq, addr ctx)

proc queryFluidNeighborsSlab*[T: SomeFloat](
  g: FluidHashGrid[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var FluidSlabNeighbors;
) =
  ## Serial single-pass ContigSlab neighbor query (bitwise-identical to `queryFluidNeighborsSlabParallel`).
  queryFluidNeighborsSlabImpl(g, qx, qy, qz, h, excludeSelf, s, nil)

proc queryFluidNeighborsSlabParallel*[T: SomeFloat](
  g: FluidHashGrid[T];
  qx, qy, qz: openArray[T];
  h: T;
  excludeSelf: bool;
  s: var FluidSlabNeighbors;
  pool: var ForkJoinPool;
) =
  ## Parallel single-pass ContigSlab neighbor query (bitwise-identical across `T = 1..8` and serial).
  queryFluidNeighborsSlabImpl(g, qx, qy, qz, h, excludeSelf, s, addr pool)

iterator fluidNeighbors*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): int32 =
  ## Unified iterator over fluid-fluid neighbor indices of particle `i` from the most
  ## recent substep (works identically whether `useSlabSimd` or legacy CSR ran).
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

# --- Thread-Safe 2-Pass Parallel CSR Neighbor Search (Trap #1, Legacy & Coupling Path) ---

type
  CsrQueryCtx[T: SomeFloat] = object
    nQuery: int
    h2, invH: T
    mask: uint32
    excludeSelf: bool
    qPts, sPts: ptr UncheckedArray[Vec3[T]]
    cellStarts, entries: ptr UncheckedArray[int32]
    counts, offsets, indices: ptr UncheckedArray[int32]

proc csrCountWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CsrQueryCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let p = c.qPts[i]
    let cx = int32(floor(p.x * c.invH))
    let cy = int32(floor(p.y * c.invH))
    let cz = int32(floor(p.z * c.invH))
    var buckets: array[27, int32]
    var nb = 0
    var cnt = 0'i32
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, c.mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup:
            continue
          buckets[nb] = hc
          inc nb
          for k in int(c.cellStarts[hc]) ..< int(c.cellStarts[hc + 1]):
            let j = c.entries[k]
            if c.excludeSelf and int(j) == i:
              continue
            if lengthSq(p - c.sPts[j]) < c.h2:
              inc cnt
    c.counts[i] = cnt

proc csrFillWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CsrQueryCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let p = c.qPts[i]
    let cx = int32(floor(p.x * c.invH))
    let cy = int32(floor(p.y * c.invH))
    let cz = int32(floor(p.z * c.invH))
    var buckets: array[27, int32]
    var nb = 0
    var dst = int(c.offsets[i])
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, c.mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup:
            continue
          buckets[nb] = hc
          inc nb
          for k in int(c.cellStarts[hc]) ..< int(c.cellStarts[hc + 1]):
            let j = c.entries[k]
            if c.excludeSelf and int(j) == i:
              continue
            if lengthSq(p - c.sPts[j]) < c.h2:
              c.indices[dst] = j
              inc dst

proc queryFluidNeighbors*[T: SomeFloat](
  g: FluidHashGrid[T];
  qPts, sPts: openArray[Vec3[T]];
  h: T;
  excludeSelf: bool;
  counts, offsets, indices: var seq[int32];
) =
  ## Serial 2-pass CSR neighbor query (bitwise-identical to `queryFluidNeighborsParallel`).
  let nq = qPts.len
  if counts.len < nq: counts.setLen(nq)
  if offsets.len != nq + 1: offsets.setLen(nq + 1)
  if nq == 0 or sPts.len == 0:
    for i in 0 .. nq:
      offsets[i] = 0'i32
    return
  var ctx = CsrQueryCtx[T](
    nQuery: nq,
    h2: h * h,
    invH: g.invH,
    mask: g.mask,
    excludeSelf: excludeSelf,
    qPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr qPts[0]),
    sPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr sPts[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    counts: cast[ptr UncheckedArray[int32]](addr counts[0]),
    offsets: cast[ptr UncheckedArray[int32]](addr offsets[0]),
    indices: nil,
  )
  csrCountWorker[T](0, nq, addr ctx)
  var total = 0'i32
  for i in 0 ..< nq:
    offsets[i] = total
    total += counts[i]
  offsets[nq] = total
  if indices.len < int(total):
    indices.setLen(int(total))
  if total > 0:
    ctx.indices = cast[ptr UncheckedArray[int32]](addr indices[0])
    csrFillWorker[T](0, nq, addr ctx)

proc queryFluidNeighborsParallel*[T: SomeFloat](
  g: FluidHashGrid[T];
  qPts, sPts: openArray[Vec3[T]];
  h: T;
  excludeSelf: bool;
  counts, offsets, indices: var seq[int32];
  pool: var ForkJoinPool;
) =
  ## Parallel 2-pass CSR neighbor query (bitwise-identical across `T = 1..8` and serial).
  let nq = qPts.len
  if counts.len < nq: counts.setLen(nq)
  if offsets.len != nq + 1: offsets.setLen(nq + 1)
  if nq == 0 or sPts.len == 0:
    for i in 0 .. nq:
      offsets[i] = 0'i32
    return
  var ctx = CsrQueryCtx[T](
    nQuery: nq,
    h2: h * h,
    invH: g.invH,
    mask: g.mask,
    excludeSelf: excludeSelf,
    qPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr qPts[0]),
    sPts: cast[ptr UncheckedArray[Vec3[T]]](unsafeAddr sPts[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    counts: cast[ptr UncheckedArray[int32]](addr counts[0]),
    offsets: cast[ptr UncheckedArray[int32]](addr offsets[0]),
    indices: nil,
  )
  pool.parallelFor(nq, 64, csrCountWorker[T], addr ctx)
  var total = 0'i32
  for i in 0 ..< nq:
    offsets[i] = total
    total += counts[i]
  offsets[nq] = total
  if indices.len < int(total):
    indices.setLen(int(total))
  if total > 0:
    ctx.indices = cast[ptr UncheckedArray[int32]](addr indices[0])
    pool.parallelFor(nq, 64, csrFillWorker[T], addr ctx)

# --- PbfFluidSystem Setup & Scratch Management ---

proc ensureFluidScratch*[T: SomeFloat](f: var PbfFluidSystem[T]) =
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
  if f.scratch.dbCounts.len < nf: f.scratch.dbCounts.setLen(nf)
  if f.scratch.dbOff.len != nf + 1: f.scratch.dbOff.setLen(nf + 1)
  if f.scratch.predX.len < nf:
    f.scratch.predX.setLen(nf); f.scratch.predY.setLen(nf); f.scratch.predZ.setLen(nf)
  if f.scratch.velX.len < nf:
    f.scratch.velX.setLen(nf); f.scratch.velY.setLen(nf); f.scratch.velZ.setLen(nf)
  if f.scratch.dpX.len < nf:
    f.scratch.dpX.setLen(nf); f.scratch.dpY.setLen(nf); f.scratch.dpZ.setLen(nf)
  if f.scratch.vortX.len < nf:
    f.scratch.vortX.setLen(nf); f.scratch.vortY.setLen(nf); f.scratch.vortZ.setLen(nf)
  let ms = max(1'i32, f.cfg.slabMaxPerParticle)
  if f.cfg.useSlabSimd:
    f.scratch.ffSlab.reserveSlab(nf, ms)
    f.scratch.sbSlab.reserveSlab(nf, ms)

proc reserveFluidScratch*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  maxFluid, maxStaticB, maxDynB: int;
) =
  ## Pre-reserves all transient PBF, CSR, and ContigSlab/SoA buffers so steady-state
  ## stepping performs zero heap allocations.
  let nf = max(16, maxFluid)
  let ns = max(16, maxStaticB)
  let nd = max(16, maxDynB)
  let ms = max(1'i32, f.cfg.slabMaxPerParticle)
  f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)
  f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(ns, f.staticBoundaryPos.len))
  f.staticGridDirty = true

  f.scratch.pred = newSeq[Vec3[T]](nf)
  f.scratch.dp = newSeq[Vec3[T]](nf)
  f.scratch.vort = newSeq[Vec3[T]](nf)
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

  f.scratch.dbCounts = newSeq[int32](nf)
  f.scratch.dbOff = newSeq[int32](nf + 1)
  f.scratch.dbIdx = newSeqOfCap[int32](min(nf * 32, nf * nd))

  f.scratch.predX = newSeq[T](nf)
  f.scratch.predY = newSeq[T](nf)
  f.scratch.predZ = newSeq[T](nf)
  f.scratch.velX = newSeq[T](nf)
  f.scratch.velY = newSeq[T](nf)
  f.scratch.velZ = newSeq[T](nf)
  f.scratch.dpX = newSeq[T](nf)
  f.scratch.dpY = newSeq[T](nf)
  f.scratch.dpZ = newSeq[T](nf)
  f.scratch.vortX = newSeq[T](nf)
  f.scratch.vortY = newSeq[T](nf)
  f.scratch.vortZ = newSeq[T](nf)
  let sbCap = max(ns, f.staticBoundaryPos.len)
  f.scratch.sbPosX = newSeq[T](sbCap)
  f.scratch.sbPosY = newSeq[T](sbCap)
  f.scratch.sbPosZ = newSeq[T](sbCap)
  f.scratch.ffSlab.reserveSlab(nf, ms)
  f.scratch.sbSlab.reserveSlab(nf, ms)

  f.scratch.mortonEntries = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonRadixScratch = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonTmpPos = newSeqOfCap[Vec3[T]](nf)
  f.scratch.mortonTmpVel = newSeqOfCap[Vec3[T]](nf)
  f.scratch.mortonTmpIds = newSeqOfCap[int32](nf)
  f.scratch.mortonTmpPhaseId = newSeqOfCap[uint16](nf)
  f.scratch.mortonTmpMass = newSeqOfCap[T](nf)
  f.scratch.mortonTmpInvMass = newSeqOfCap[T](nf)

proc initPbfFluid*[T: SomeFloat](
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
    pos: newSeqOfCap[Vec3[T]](cap),
    vel: newSeqOfCap[Vec3[T]](cap),
    staticBoundaryPos: @[],
    staticBoundaryPsi: @[],
    fluidGrid: initFluidHashGrid[T](h, cap),
    staticGrid: initFluidHashGrid[T](h, 256),
    staticGridDirty: true,
  )
  result.reserveFluidScratch(cap, 256, 64)

proc backfillMultiphaseParticles[T: SomeFloat](f: var PbfFluidSystem[T]) =
  let n = f.pos.len
  if f.phaseId.len < n:
    let sp = f.cfg.particleSpacing
    let vol0 = sp * sp * sp
    let rho0 = if f.phases.len > 0: f.phases[0].restDensity else: f.cfg.restDensity
    let m0 = rho0 * vol0
    let invM0 = T(1) / m0
    let oldLen = f.phaseId.len
    f.phaseId.setLen(n)
    f.pMass.setLen(n)
    f.pInvMass.setLen(n)
    for i in oldLen ..< n:
      f.phaseId[i] = 0'u16
      f.pMass[i] = m0
      f.pInvMass[i] = invM0

proc addFluidPhase*[T: SomeFloat](f: var PbfFluidSystem[T]; def: FluidPhaseDef[T]): uint16 =
  ## Registers a fluid material phase and enables volume-fraction multiphase mode.
  ## Backfills any existing particles to phase 0 with `f.cfg.restDensity` if needed,
  ## and resizes `cohesionMatrix` (if non-empty) preserving existing entries.
  assert def.restDensity > T(0), "FluidPhaseDef.restDensity must be positive"
  let oldP = f.phases.len
  if oldP == 0 and f.pos.len > 0:
    # Backfill existing single-phase particles with f.cfg.restDensity
    let n = f.pos.len
    let sp = f.cfg.particleSpacing
    let m0 = f.cfg.restDensity * sp * sp * sp
    let invM0 = T(1) / m0
    f.phaseId.setLen(n)
    f.pMass.setLen(n)
    f.pInvMass.setLen(n)
    for i in 0 ..< n:
      f.phaseId[i] = 0'u16
      f.pMass[i] = m0
      f.pInvMass[i] = invM0
  f.phases.add(def)
  f.isMultiphase = true
  let newP = f.phases.len
  if f.cohesionMatrix.len > 0 and oldP > 0:
    var newMat = newSeq[T](newP * newP)
    for r in 0 ..< oldP:
      for c in 0 ..< oldP:
        newMat[r * newP + c] = f.cohesionMatrix[r * oldP + c]
    f.cohesionMatrix = newMat
  result = uint16(newP - 1)

proc setPhaseCohesion*[T: SomeFloat](f: var PbfFluidSystem[T]; p, q: uint16; gamma: T) =
  ## Sets symmetric Akinci (2013) inter-phase cohesion coefficient `gamma[p, q] = gamma[q, p] = gamma`.
  let nP = f.phases.len
  assert int(p) < nP and int(q) < nP, "Phase index out of range"
  if f.cohesionMatrix.len != nP * nP:
    f.cohesionMatrix = newSeq[T](nP * nP)
  f.cohesionMatrix[int(p) * nP + int(q)] = gamma
  f.cohesionMatrix[int(q) * nP + int(p)] = gamma

proc addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: Vec3[T];
  vel: Vec3[T] = zeroVec3[T]();
) =
  f.pos.add(pos)
  f.vel.add(vel)
  if f.isMultiphase:
    let sp = f.cfg.particleSpacing
    let rho0 = if f.phases.len > 0: f.phases[0].restDensity else: f.cfg.restDensity
    let m0 = rho0 * sp * sp * sp
    f.phaseId.add(0'u16)
    f.pMass.add(m0)
    f.pInvMass.add(T(1) / m0)

proc addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: Vec3[T];
  vel: Vec3[T];
  phase: uint16;
) =
  assert int(phase) < f.phases.len, "Phase index out of range; call addFluidPhase first"
  f.isMultiphase = true
  f.backfillMultiphaseParticles()
  let sp = f.cfg.particleSpacing
  let m = f.phases[int(phase)].restDensity * sp * sp * sp
  f.pos.add(pos)
  f.vel.add(vel)
  f.phaseId.add(phase)
  f.pMass.add(m)
  f.pInvMass.add(T(1) / m)

proc addFluidBox*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  minCorner: Vec3[T];
  nx, ny, nz: int;
  vel: Vec3[T] = zeroVec3[T]();
) =
  let sp = f.cfg.particleSpacing
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        f.addFluidParticle(
          vec3(
            minCorner.x + (T(ix) + T(0.5)) * sp,
            minCorner.y + (T(iy) + T(0.5)) * sp,
            minCorner.z + (T(iz) + T(0.5)) * sp,
          ),
          vel,
        )

proc addFluidBox*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  minCorner: Vec3[T];
  nx, ny, nz: int;
  phase: uint16;
  vel: Vec3[T] = zeroVec3[T]();
) =
  let sp = f.cfg.particleSpacing
  for iy in 0 ..< ny:
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        f.addFluidParticle(
          vec3(
            minCorner.x + (T(ix) + T(0.5)) * sp,
            minCorner.y + (T(iy) + T(0.5)) * sp,
            minCorner.z + (T(iz) + T(0.5)) * sp,
          ),
          vel,
          phase,
        )

proc computeCflSubsteps*[T: SomeFloat](
  f: PbfFluidSystem[T];
  dt: T;
  extraMaxSpeed: T = T(0);
): int =
  ## Deterministic IEEE-754 max-speed CFL substep estimator.
  ## Bitwise-identical regardless of thread count because max over IEEE-754 floats is associative.
  let minSub = max(1, f.cfg.cflMinSubsteps)
  let maxSub = max(minSub, f.cfg.cflMaxSubsteps)
  if dt <= T(0):
    return minSub
  let dx = f.cfg.particleSpacing
  let cfl = if f.cfg.cflFactor > T(0): f.cfg.cflFactor else: T(0.45)
  var maxV2 = T(0)
  for i in 0 ..< f.vel.len:
    let v2 = lengthSq(f.vel[i])
    if v2 > maxV2:
      maxV2 = v2
  let vFluid = sqrt(maxV2)
  let gMag = length(f.cfg.gravity)
  let vBase = max(vFluid, extraMaxSpeed) + gMag * dt
  let vGravChar = sqrt(dx * gMag)
  let vMax = max(vBase, vGravChar)
  let denom = cfl * dx
  if vMax <= T(1e-12) or denom <= T(1e-12):
    return minSub
  let nEst = int(ceil((dt * vMax) / denom))
  clamp(nEst, minSub, maxSub)

proc setStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[Vec3[T]]) =
  f.staticBoundaryPos = @pts
  f.staticBoundaryPsi = computeAkinciPsi(f.staticBoundaryPos, f.kernel, f.cfg.restDensity)
  if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
    f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(256, f.staticBoundaryPos.len))
  f.staticGridDirty = true

proc appendStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[Vec3[T]]) =
  for p in pts:
    f.staticBoundaryPos.add(p)
  f.staticBoundaryPsi = computeAkinciPsi(f.staticBoundaryPos, f.kernel, f.cfg.restDensity)
  if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
    f.staticGrid = initFluidHashGrid[T](f.kernel.h, max(256, f.staticBoundaryPos.len))
  f.staticGridDirty = true

func mortonEntryKey(item: tuple[key: uint64, idx: int32]): uint64 {.nimcall, gcsafe.} =
  item.key

proc sortParticlesMorton*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Reorders fluid particles (`pos`, `vel`, and optional `particleIds`) along a
  ## 3D Morton Z-order curve using cell coordinates relative to the current AABB minimum.
  ## Uses deterministic 64-bit LSD radix sort with zero steady-state allocations.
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
    f.scratch.mortonEntries[i] = (mortonCellKeyRelative(ix, iy, iz, minX, minY, minZ), int32(i))

  radixSortByKey(f.scratch.mortonEntries, f.scratch.mortonRadixScratch, mortonEntryKey)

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

  if f.isMultiphase and f.phaseId.len == n:
    if f.scratch.mortonTmpPhaseId.len < n:
      f.scratch.mortonTmpPhaseId.setLen(n)
    if f.scratch.mortonTmpMass.len < n:
      f.scratch.mortonTmpMass.setLen(n)
    if f.scratch.mortonTmpInvMass.len < n:
      f.scratch.mortonTmpInvMass.setLen(n)
    for i in 0 ..< n:
      let src = int(f.scratch.mortonEntries[i].idx)
      f.scratch.mortonTmpPhaseId[i] = f.phaseId[src]
      f.scratch.mortonTmpMass[i] = f.pMass[src]
      f.scratch.mortonTmpInvMass[i] = f.pInvMass[src]
    for i in 0 ..< n:
      f.phaseId[i] = f.scratch.mortonTmpPhaseId[i]
      f.pMass[i] = f.scratch.mortonTmpMass[i]
      f.pInvMass[i] = f.scratch.mortonTmpInvMass[i]

proc sortStaticBoundariesMortonInternal[T: SomeFloat](f: var PbfFluidSystem[T]) =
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
    entries[i] = (mortonCellKeyRelative(ix, iy, iz, minX, minY, minZ), int32(i))

  radixSortByKey(entries, scratch, mortonEntryKey)

  var newPos = newSeq[Vec3[T]](n)
  var newPsi = newSeq[T](n)
  for i in 0 ..< n:
    let src = int(entries[i].idx)
    newPos[i] = f.staticBoundaryPos[src]
    newPsi[i] = f.staticBoundaryPsi[src]
  f.staticBoundaryPos = newPos
  f.staticBoundaryPsi = newPsi

proc sortStaticBoundariesMorton*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  ## Reorders static boundary particles (`staticBoundaryPos` and `staticBoundaryPsi`)
  ## along a 3D Morton Z-order curve and marks the static grid dirty.
  sortStaticBoundariesMortonInternal(f)
  f.staticGridDirty = true

proc refreshStaticGridIfDirty*[T: SomeFloat](f: var PbfFluidSystem[T]) =
  if f.staticGridDirty:
    let ns = f.staticBoundaryPos.len
    if ns > 0:
      if f.cfg.mortonSortInterval > 0:
        sortStaticBoundariesMortonInternal(f)
      if f.staticGrid.tableSize < ns * 2:
        f.staticGrid = initFluidHashGrid[T](f.kernel.h, ns)
      if f.scratch.sbPosX.len < ns:
        f.scratch.sbPosX.setLen(ns)
        f.scratch.sbPosY.setLen(ns)
        f.scratch.sbPosZ.setLen(ns)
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

# --- Fused r-Cancelled Wendland C2 Simd4 Workers (ContigSlab Fast Path) ---

type
  SimdPbfCtx[T: SomeFloat] = object
    m, invM, rho0, invRho0, wSelf, omega, alphaTilde, relaxEps: T
    xsphC, vortEps, subDt: T
    cW, cGradW, invH, h2: T
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    vortX, vortY, vortZ, vortMag: ptr UncheckedArray[T]
    lam, dLam, rho: ptr UncheckedArray[T]
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    hasStatic: bool
    ffMax, sbMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv: bool

func hsum4[T: SomeFloat](v: Float4[T]): T {.inline.} =
  ## Canonical binary-tree horizontal reduction for SSE2 == AVX2 == ORC bitwise determinism.
  let a = unpack4(v)
  ((a[0] + a[1]) + (a[2] + a[3]))

proc simdPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let m4 = splat4(c.m)
  let mInvRho0 = c.m * c.invRho0
  let mInvRho4 = splat4(mInvRho0)
  let invRho4 = splat4(c.invRho0)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var rhoAcc = splat4(T(0))
    var gxAcc = splat4(T(0)); var gyAcc = splat4(T(0)); var gzAcc = splat4(T(0))
    var sumGAcc = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let q = r * invH4
      let d = max4(zero4, one4 - q)
      let d2 = d * d
      let d3 = d2 * d
      rhoAcc = rhoAcc + m4 * cW4 * (d2 * d2) * (one4 + four4 * q)
      let gScale = cG4 * d3 * mInvRho4
      let gx = rx * gScale
      let gy = ry * gScale
      let gz = rz * gScale
      gxAcc = gxAcc + gx; gyAcc = gyAcc + gy; gzAcc = gzAcc + gz
      sumGAcc = sumGAcc + (gx * gx + gy * gy + gz * gz)
      k += 4

    var rhoI = c.m * c.wSelf + hsum4(rhoAcc)
    var gxI = hsum4(gxAcc); var gyI = hsum4(gyAcc); var gzI = hsum4(gzAcc)
    var sumG = c.invM * hsum4(sumGAcc)

    template accumFluidScalar(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        rhoI += c.m * c.cW * (d2 * d2) * (T(1) + T(4) * q)
        let gs = c.cGradW * d2 * d * mInvRho0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        gxI += gx; gyI += gy; gzI += gz
        sumG += c.invM * (gx * gx + gy * gy + gz * gz)

    while k < fCnt:
      accumFluidScalar(c.ffSlab[fBase + k])
      inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumFluidScalar(c.ffOvIdx[e])

    if c.hasStatic:
      var sRho = splat4(T(0))
      var sgx = splat4(T(0)); var sgy = splat4(T(0)); var sgz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let psi = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let q = r * invH4
        let d = max4(zero4, one4 - q)
        let d2 = d * d
        sRho = sRho + psi * cW4 * (d2 * d2) * (one4 + four4 * q)
        let gs = cG4 * (d2 * d) * psi * invRho4
        sgx = sgx + rx * gs; sgy = sgy + ry * gs; sgz = sgz + rz * gs
        ks += 4
      rhoI += hsum4(sRho)
      gxI += hsum4(sgx); gyI += hsum4(sgy); gzI += hsum4(sgz)
      template accumStaticScalar(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2)
          let q = r * c.invH
          let d = T(1) - q
          let d2 = d * d
          let psiB = c.sbPsi[bIdx]
          rhoI += psiB * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * d2 * d * psiB * c.invRho0
          gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
      while ks < sCnt:
        accumStaticScalar(c.sbSlab[sBase + ks])
        inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumStaticScalar(c.sbOvIdx[e])

    sumG += c.invM * (gxI * gxI + gyI * gyI + gzI * gzI)
    c.rho[i] = rhoI
    let ci = rhoI * c.invRho0 - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc simdPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW * c.invRho0)
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let li = c.dLam[i]
    let liv = splat4(li)
    var dxAcc = splat4(T(0)); var dyAcc = splat4(T(0)); var dzAcc = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(zero4, one4 - r * invH4)
      let lj = set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let s = cG4 * (d * d * d) * (liv + lj)
      dxAcc = dxAcc + rx * s; dyAcc = dyAcc + ry * s; dzAcc = dzAcc + rz * s
      k += 4

    var dpx = hsum4(dxAcc); var dpy = hsum4(dyAcc); var dpz = hsum4(dzAcc)
    template accumF(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let s = c.cGradW * (d * d * d) * ((li + c.dLam[jIdx]) * c.invRho0)
        dpx += rx * s; dpy += ry * s; dpz += rz * s
    while k < fCnt:
      accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumF(c.ffOvIdx[e])

    if c.hasStatic and li != T(0):
      let sScale = c.cGradW * li * c.invM * c.invRho0
      let sScale4 = splat4(sScale)
      var sdx = splat4(T(0)); var sdy = splat4(T(0)); var sdz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let psi = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let s = sScale4 * (d * d * d) * psi
        sdx = sdx + rx * s; sdy = sdy + ry * s; sdz = sdz + rz * s
        ks += 4
      dpx += hsum4(sdx); dpy += hsum4(sdy); dpz += hsum4(sdz)
      template accumS(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let s = sScale * (d * d * d) * c.sbPsi[bIdx]
          dpx += rx * s; dpy += ry * s; dpz += rz * s
      while ks < sCnt:
        accumS(c.sbSlab[sBase + ks]); inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumS(c.sbOvIdx[e])

    c.dpx[i] = dpx; c.dpy[i] = dpy; c.dpz[i] = dpz

proc simdApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.px[i] += c.dpx[i]; c.py[i] += c.dpy[i]; c.pz[i] += c.dpz[i]

proc simdVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW)
  let vol0 = c.m * c.invRho0
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let vxv = splat4(vxi); let vyv = splat4(vyi); let vzv = splat4(vzi)
    var wxA = splat4(T(0)); var wyA = splat4(T(0)); var wzA = splat4(T(0))
    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(zero4, one4 - r * invH4)
      let gs = cG4 * (d * d * d)
      let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
      let dvx = set4(c.vx[j0], c.vx[j1], c.vx[j2], c.vx[j3]) - vxv
      let dvy = set4(c.vy[j0], c.vy[j1], c.vy[j2], c.vy[j3]) - vyv
      let dvz = set4(c.vz[j0], c.vz[j1], c.vz[j2], c.vz[j3]) - vzv
      wxA = wxA + (dvy * gz - dvz * gy)
      wyA = wyA + (dvz * gx - dvx * gz)
      wzA = wzA + (dvx * gy - dvy * gx)
      k += 4
    var wx = hsum4(wxA); var wy = hsum4(wyA); var wz = hsum4(wzA)
    template accumV(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let gs = c.cGradW * (d * d * d)
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        let dvx = c.vx[jIdx] - vxi; let dvy = c.vy[jIdx] - vyi; let dvz = c.vz[jIdx] - vzi
        wx += dvy * gz - dvz * gy
        wy += dvz * gx - dvx * gz
        wz += dvx * gy - dvy * gx
    while k < fCnt: accumV(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumV(c.ffOvIdx[e])
    wx *= vol0; wy *= vol0; wz *= vol0
    c.vortX[i] = wx; c.vortY[i] = wy; c.vortZ[i] = wz
    c.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

proc simdVortXsphWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let minRho = c.rho0 * T(0.5)
  let minRho4 = splat4(minRho)
  let m4 = splat4(c.m)
  let vol0 = c.m * c.invRho0
  let vol04 = splat4(vol0)
  let doXsph = c.xsphC > T(0)
  let doVort = c.vortEps > T(0)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let vxv = splat4(vxi); let vyv = splat4(vyi); let vzv = splat4(vzi)
    var dxA = splat4(T(0)); var dyA = splat4(T(0)); var dzA = splat4(T(0))
    var exA = splat4(T(0)); var eyA = splat4(T(0)); var ezA = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let q = r * invH4
      let d = max4(zero4, one4 - q)
      let d2 = d * d
      if doXsph:
        let w = cW4 * (d2 * d2) * (one4 + four4 * q)
        let rhoJ = max4(set4(c.rho[j0], c.rho[j1], c.rho[j2], c.rho[j3]), minRho4)
        let s = (m4 / rhoJ) * w
        dxA = dxA + (set4(c.vx[j0], c.vx[j1], c.vx[j2], c.vx[j3]) - vxv) * s
        dyA = dyA + (set4(c.vy[j0], c.vy[j1], c.vy[j2], c.vy[j3]) - vyv) * s
        dzA = dzA + (set4(c.vz[j0], c.vz[j1], c.vz[j2], c.vz[j3]) - vzv) * s
      if doVort:
        let vm = set4(c.vortMag[j0], c.vortMag[j1], c.vortMag[j2], c.vortMag[j3])
        let gs = cG4 * (d2 * d) * vm * vol04
        exA = exA + rx * gs; eyA = eyA + ry * gs; ezA = ezA + rz * gs
      k += 4

    var dvx = hsum4(dxA); var dvy = hsum4(dyA); var dvz = hsum4(dzA)
    var ex = hsum4(exA); var ey = hsum4(eyA); var ez = hsum4(ezA)

    template accumVX(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        if doXsph:
          let w = c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let s = (c.m / max(c.rho[jIdx], minRho)) * w
          dvx += (c.vx[jIdx] - vxi) * s
          dvy += (c.vy[jIdx] - vyi) * s
          dvz += (c.vz[jIdx] - vzi) * s
        if doVort:
          let gs = c.cGradW * (d2 * d) * c.vortMag[jIdx] * vol0
          ex += rx * gs; ey += ry * gs; ez += rz * gs

    while k < fCnt: accumVX(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumVX(c.ffOvIdx[e])

    var vnx = vxi + dvx * c.xsphC
    var vny = vyi + dvy * c.xsphC
    var vnz = vzi + dvz * c.xsphC
    if doVort:
      let eLen = sqrt(ex * ex + ey * ey + ez * ez)
      if eLen > vortNormEps:
        let invE = T(1) / eLen
        let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
        let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
        vnx += (ny * wz - nz * wy) * c.vortEps * c.subDt
        vny += (nz * wx - nx * wz) * c.vortEps * c.subDt
        vnz += (nx * wy - ny * wx) * c.vortEps * c.subDt
    c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz


# --- Multiphase Volume-Fraction ContigSlab + Simd4 Workers (Slice 18) ---

type
  SimdMpPbfCtx[T: SomeFloat] = object
    vol0, invRho0Ref, wSelf, omega, alphaTilde, relaxEps, subDt: T
    cW, cGradW, invH, h, h2, normEps: T
    px, py, pz: ptr UncheckedArray[T]
    vx, vy, vz: ptr UncheckedArray[T]
    dpx, dpy, dpz: ptr UncheckedArray[T]
    vortX, vortY, vortZ, vortMag: ptr UncheckedArray[T]
    lam, dLam, rho: ptr UncheckedArray[T]
    pMass, pInvMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    nPhases: int
    cohesionMat: ptr UncheckedArray[T]
    hasCohesion: bool
    sbx, sby, sbz, sbPsi: ptr UncheckedArray[T]
    hasStatic: bool
    ffMax, sbMax: int32
    ffCnt, ffSlab, ffOvOff, ffOvIdx: ptr UncheckedArray[int32]
    sbCnt, sbSlab, sbOvOff, sbOvIdx: ptr UncheckedArray[int32]
    ffHasOv, sbHasOv: bool

proc simdMultiphasePassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let four4 = splat4(T(4))
  let invH4 = splat4(c.invH)
  let cW4 = splat4(c.cW)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho0Ref4 = splat4(c.invRho0Ref)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    var phiA = splat4(T(0))
    var gxA = splat4(T(0)); var gyA = splat4(T(0)); var gzA = splat4(T(0))
    var sJ = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let q = r * invH4
      let d = max4(zero4, one4 - q)
      let d2 = d * d
      phiA = phiA + cW4 * (d2 * d2) * (one4 + four4 * q) * vol04
      let gs = cG4 * (d2 * d) * vol04
      let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
      gxA = gxA + gx; gyA = gyA + gy; gzA = gzA + gz
      let wj = set4(c.pInvMass[j0], c.pInvMass[j1], c.pInvMass[j2], c.pInvMass[j3])
      sJ = sJ + wj * (gx * gx + gy * gy + gz * gz)
      k += 4

    var phi = c.vol0 * c.wSelf + hsum4(phiA)
    var gxI = hsum4(gxA); var gyI = hsum4(gyA); var gzI = hsum4(gzA)
    var sumG = hsum4(sJ)

    template accumF(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        phi += c.vol0 * c.cW * (d2 * d2) * (T(1) + T(4) * q)
        let gs = c.cGradW * (d2 * d) * c.vol0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        gxI += gx; gyI += gy; gzI += gz
        sumG += c.pInvMass[jIdx] * (gx * gx + gy * gy + gz * gz)

    while k < fCnt:
      accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumF(c.ffOvIdx[e])

    if c.hasStatic:
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      var sPhi = splat4(T(0))
      var sgx = splat4(T(0)); var sgy = splat4(T(0)); var sgz = splat4(T(0))
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let q = r * invH4
        let d = max4(zero4, one4 - q)
        let d2 = d * d
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho0Ref4
        sPhi = sPhi + cW4 * (d2 * d2) * (one4 + four4 * q) * vb
        let gs = cG4 * (d2 * d) * vb
        sgx = sgx + rx * gs; sgy = sgy + ry * gs; sgz = sgz + rz * gs
        ks += 4
      phi += hsum4(sPhi)
      gxI += hsum4(sgx); gyI += hsum4(sgy); gzI += hsum4(sgz)
      template accumS(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let r = sqrt(r2); let q = r * c.invH; let d = T(1) - q; let d2 = d * d
          let vb = c.sbPsi[bIdx] * c.invRho0Ref
          phi += vb * c.cW * (d2 * d2) * (T(1) + T(4) * q)
          let gs = c.cGradW * (d2 * d) * vb
          gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
      while ks < sCnt:
        accumS(c.sbSlab[sBase + ks]); inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumS(c.sbOvIdx[e])

    sumG += c.pInvMass[i] * (gxI * gxI + gyI * gyI + gzI * gzI)
    c.rho[i] = phi * c.phases[int(c.phaseId[i])].restDensity
    let ci = phi - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc simdMultiphasePassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  let one4 = splat4(T(1))
  let zero4 = splat4(T(0))
  let invH4 = splat4(c.invH)
  let cG4 = splat4(c.cGradW)
  let vol04 = splat4(c.vol0)
  let invRho0Ref4 = splat4(c.invRho0Ref)

  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let pxv = splat4(pxi); let pyv = splat4(pyi); let pzv = splat4(pzi)
    let li = c.dLam[i]
    let liv = splat4(li)
    var dxA = splat4(T(0)); var dyA = splat4(T(0)); var dzA = splat4(T(0))

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    var k = 0
    while k + 4 <= fCnt:
      let j0 = c.ffSlab[fBase + k]
      let j1 = c.ffSlab[fBase + k + 1]
      let j2 = c.ffSlab[fBase + k + 2]
      let j3 = c.ffSlab[fBase + k + 3]
      let rx = pxv - set4(c.px[j0], c.px[j1], c.px[j2], c.px[j3])
      let ry = pyv - set4(c.py[j0], c.py[j1], c.py[j2], c.py[j3])
      let rz = pzv - set4(c.pz[j0], c.pz[j1], c.pz[j2], c.pz[j3])
      let r = sqrt4(rx * rx + ry * ry + rz * rz)
      let d = max4(zero4, one4 - r * invH4)
      let lj = set4(c.dLam[j0], c.dLam[j1], c.dLam[j2], c.dLam[j3])
      let s = cG4 * (d * d * d) * vol04 * (liv + lj)
      dxA = dxA + rx * s; dyA = dyA + ry * s; dzA = dzA + rz * s
      k += 4

    var dpx = hsum4(dxA); var dpy = hsum4(dyA); var dpz = hsum4(dzA)
    template accumF(jIdx: int32) =
      let dlSum = li + c.dLam[jIdx]
      if dlSum != T(0):
        let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let s = c.cGradW * (d * d * d) * c.vol0 * dlSum
          dpx += rx * s; dpy += ry * s; dpz += rz * s
    while k < fCnt:
      accumF(c.ffSlab[fBase + k]); inc k
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]):
        accumF(c.ffOvIdx[e])

    if c.hasStatic and li != T(0):
      var sdx = splat4(T(0)); var sdy = splat4(T(0)); var sdz = splat4(T(0))
      let sCnt = int(c.sbCnt[i])
      let sBase = i * int(c.sbMax)
      var ks = 0
      while ks + 4 <= sCnt:
        let b0 = c.sbSlab[sBase + ks]
        let b1 = c.sbSlab[sBase + ks + 1]
        let b2 = c.sbSlab[sBase + ks + 2]
        let b3 = c.sbSlab[sBase + ks + 3]
        let rx = pxv - set4(c.sbx[b0], c.sbx[b1], c.sbx[b2], c.sbx[b3])
        let ry = pyv - set4(c.sby[b0], c.sby[b1], c.sby[b2], c.sby[b3])
        let rz = pzv - set4(c.sbz[b0], c.sbz[b1], c.sbz[b2], c.sbz[b3])
        let r = sqrt4(rx * rx + ry * ry + rz * rz)
        let d = max4(zero4, one4 - r * invH4)
        let vb = set4(c.sbPsi[b0], c.sbPsi[b1], c.sbPsi[b2], c.sbPsi[b3]) * invRho0Ref4
        let s = cG4 * (d * d * d) * vb * liv
        sdx = sdx + rx * s; sdy = sdy + ry * s; sdz = sdz + rz * s
        ks += 4
      dpx += hsum4(sdx); dpy += hsum4(sdy); dpz += hsum4(sdz)
      template accumS(bIdx: int32) =
        let rx = pxi - c.sbx[bIdx]; let ry = pyi - c.sby[bIdx]; let rz = pzi - c.sbz[bIdx]
        let r2 = rx * rx + ry * ry + rz * rz
        if r2 < c.h2:
          let d = T(1) - sqrt(r2) * c.invH
          let s = c.cGradW * (d * d * d) * (c.sbPsi[bIdx] * c.invRho0Ref) * li
          dpx += rx * s; dpy += ry * s; dpz += rz * s
      while ks < sCnt:
        accumS(c.sbSlab[sBase + ks]); inc ks
      if c.sbHasOv:
        for e in int(c.sbOvOff[i]) ..< int(c.sbOvOff[i + 1]):
          accumS(c.sbOvIdx[e])

    let invMi = c.pInvMass[i]
    c.dpx[i] = dpx * invMi; c.dpy[i] = dpy * invMi; c.dpz[i] = dpz * invMi

proc simdMpApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.px[i] = c.px[i] + c.dpx[i]
    c.py[i] = c.py[i] + c.dpy[i]
    c.pz[i] = c.pz[i] + c.dpz[i]

proc simdMpVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    var wx = T(0); var wy = T(0); var wz = T(0)
    template accumCurl(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let d = T(1) - sqrt(r2) * c.invH
        let gs = c.cGradW * (d * d * d) * c.vol0
        let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
        let dvx = c.vx[jIdx] - vxi; let dvy = c.vy[jIdx] - vyi; let dvz = c.vz[jIdx] - vzi
        wx += dvy * gz - dvz * gy
        wy += dvz * gx - dvx * gz
        wz += dvx * gy - dvy * gx
    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    for k in 0 ..< fCnt: accumCurl(c.ffSlab[fBase + k])
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumCurl(c.ffOvIdx[e])
    c.vortX[i] = wx; c.vortY[i] = wy; c.vortZ[i] = wz
    c.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

proc simdMpVortXsphCohesionWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## Cleary (1998) harmonic-mean momentum-conserving multiphase XSPH +
  ## Akinci (2013) central symmetric inter-phase cohesion + per-phase vorticity confinement.
  let c = cast[ptr SimdMpPbfCtx[T]](rawCtx)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  for i in startIdx ..< endIdx:
    let pxi = c.px[i]; let pyi = c.py[i]; let pzi = c.pz[i]
    let vxi = c.vx[i]; let vyi = c.vy[i]; let vzi = c.vz[i]
    let pi = int(c.phaseId[i])
    let mi = c.pMass[i]
    let phI = c.phases[pi]
    let ci = phI.xsphViscosity
    let vortEpsI = phI.vorticityEps
    let phiI = max(c.rho[i] / phI.restDensity, T(0.5))
    var dvx = T(0); var dvy = T(0); var dvz = T(0)
    var ex = T(0); var ey = T(0); var ez = T(0)

    template accumNbr(jIdx: int32) =
      let rx = pxi - c.px[jIdx]; let ry = pyi - c.py[jIdx]; let rz = pzi - c.pz[jIdx]
      let r2 = rx * rx + ry * ry + rz * rz
      if r2 < c.h2:
        let r = sqrt(r2)
        let q = r * c.invH
        let d = T(1) - q
        let d2 = d * d
        let pj = int(c.phaseId[jIdx])
        let mj = c.pMass[jIdx]
        if ci > T(0):
          let phJ = c.phases[pj]
          let cj = phJ.xsphViscosity
          if cj > T(0):
            let cIJ = (T(2) * ci * cj) / (ci + cj)
            let phiJ = max(c.rho[jIdx] / phJ.restDensity, T(0.5))
            let w = c.cW * (d2 * d2) * (T(1) + T(4) * q)
            let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * c.vol0 / (phiI + phiJ)) * w
            dvx += (c.vx[jIdx] - vxi) * s
            dvy += (c.vy[jIdx] - vyi) * s
            dvz += (c.vz[jIdx] - vzi) * s
        if c.hasCohesion and r > c.normEps:
          let gam = c.cohesionMat[pi * c.nPhases + pj]
          if gam != T(0):
            let cVal = evalCohesionC(r, c.h)
            if cVal != T(0):
              let scale = -gam * mj * cVal * c.subDt / r
              dvx += rx * scale; dvy += ry * scale; dvz += rz * scale
        if vortEpsI > T(0):
          let gs = c.cGradW * (d2 * d) * c.vortMag[jIdx] * c.vol0
          ex += rx * gs; ey += ry * gs; ez += rz * gs

    let fCnt = int(c.ffCnt[i])
    let fBase = i * int(c.ffMax)
    for k in 0 ..< fCnt: accumNbr(c.ffSlab[fBase + k])
    if c.ffHasOv:
      for e in int(c.ffOvOff[i]) ..< int(c.ffOvOff[i + 1]): accumNbr(c.ffOvIdx[e])

    var vnx = vxi + dvx
    var vny = vyi + dvy
    var vnz = vzi + dvz
    if vortEpsI > T(0):
      let eLen = sqrt(ex * ex + ey * ey + ez * ez)
      if eLen > vortNormEps:
        let invE = T(1) / eLen
        let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
        let wx = c.vortX[i]; let wy = c.vortY[i]; let wz = c.vortZ[i]
        vnx += (ny * wz - nz * wy) * vortEpsI * c.subDt
        vny += (nz * wx - nx * wz) * vortEpsI * c.subDt
        vnz += (nx * wy - ny * wx) * vortEpsI * c.subDt
    c.dpx[i] = vnx; c.dpy[i] = vny; c.dpz[i] = vnz

# --- Legacy Parallel / Serial CSR XPBD-PBF Worker Passes ---

type
  PbfWorkerCtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, wSelf: T
    omega, alphaTilde, relaxEps: T
    subDt, invSubDt, xsphC, vortEps, normEps: T
    kernel: FluidKernel[T]
    pos, pred, vel, dp, vort: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho, vortMag: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    # Multiphase CSR fields (Slice 18)
    vol0: T
    pMass, pInvMass: ptr UncheckedArray[T]
    phaseId: ptr UncheckedArray[uint16]
    phases: ptr UncheckedArray[FluidPhaseDef[T]]
    nPhases: int
    cohesionMat: ptr UncheckedArray[T]
    hasCohesion: bool

proc pbfPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    var rhoI = c.m * c.wSelf
    var gradI = zeroVec3[T]()
    var sumG = T(0)

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      rhoI += c.m * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * (c.m * c.invRho0)
      gradI = gradI + g
      sumG += c.invM * lengthSq(g)

    for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[k])
      let rv = pi - c.sbPos[b]
      let r = length(rv)
      let psiB = c.sbPsi[b]
      rhoI += psiB * evalW(c.kernel, r)
      gradI = gradI + evalGradW(c.kernel, rv, r) * (psiB * c.invRho0)

    sumG += c.invM * lengthSq(gradI)
    c.rho[i] = rhoI

    let ci = rhoI * c.invRho0 - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc pbfPassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let li = c.dLam[i]
    var dpi = zeroVec3[T]()

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * ((li + c.dLam[j]) * c.invRho0)

    if li != T(0):
      for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
        let b = int(c.sbIdx[k])
        let rv = pi - c.sbPos[b]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (li * c.sbPsi[b] * c.invM * c.invRho0)

    c.dp[i] = dpi

proc pbfApplyDpWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    c.pred[i] = c.pred[i] + c.dp[i]

proc pbfVortCurlWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  let vol0 = c.m * c.invRho0
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let vi = c.vel[i]
    var w = zeroVec3[T]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let gw = evalGradW(c.kernel, rv, length(rv))
      w = w + cross(c.vel[j] - vi, gw)
    w = w * vol0
    c.vort[i] = w
    c.vortMag[i] = length(w)

proc pbfVortXsphWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  let minRho = c.rho0 * T(0.5)
  let vol0 = c.m * c.invRho0
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let vi = c.vel[i]
    var eta = zeroVec3[T]()
    var dvXsph = zeroVec3[T]()
    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      if c.xsphC > T(0):
        let w = evalW(c.kernel, r)
        dvXsph = dvXsph + (c.vel[j] - vi) * (c.m / max(c.rho[j], minRho) * w)
      if c.vortEps > T(0):
        eta = eta + evalGradW(c.kernel, rv, r) * (c.vortMag[j] * vol0)
    var vNew = vi + dvXsph * c.xsphC
    if c.vortEps > T(0):
      let eLen = length(eta)
      if eLen > vortNormEps:
        let nVec = eta * (T(1) / eLen)
        let fVort = cross(nVec, c.vort[i]) * c.vortEps
        vNew = vNew + fVort * c.subDt
    c.dp[i] = vNew


proc pbfMultiphasePassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    var phi = c.vol0 * c.wSelf
    var gradI = zeroVec3[T]()
    var sumG = T(0)

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = pi - c.pred[j]
      let r = length(rv)
      phi += c.vol0 * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * c.vol0
      gradI = gradI + g
      sumG += c.pInvMass[j] * lengthSq(g)

    for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
      let b = int(c.sbIdx[k])
      let rv = pi - c.sbPos[b]
      let r = length(rv)
      let vb = c.sbPsi[b] * c.invRho0
      phi += vb * evalW(c.kernel, r)
      gradI = gradI + evalGradW(c.kernel, rv, r) * vb

    sumG += c.pInvMass[i] * lengthSq(gradI)
    c.rho[i] = phi * c.phases[int(c.phaseId[i])].restDensity

    let ci = phi - T(1)
    if ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
    else:
      var dl = -c.omega * (ci + c.alphaTilde * c.lam[i]) / (sumG + c.alphaTilde + c.relaxEps)
      let nl = min(T(0), c.lam[i] + dl)
      dl = nl - c.lam[i]
      c.lam[i] = nl
      c.dLam[i] = dl

proc pbfMultiphasePassBWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let pi = c.pred[i]
    let li = c.dLam[i]
    var dpi = zeroVec3[T]()

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let dlSum = li + c.dLam[j]
      if dlSum != T(0):
        let rv = pi - c.pred[j]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (c.vol0 * dlSum)

    if li != T(0):
      for k in int(c.sbOff[i]) ..< int(c.sbOff[i + 1]):
        let b = int(c.sbIdx[k])
        let rv = pi - c.sbPos[b]
        dpi = dpi + evalGradW(c.kernel, rv, length(rv)) * (li * c.sbPsi[b] * c.invRho0)

    c.dp[i] = dpi * c.pInvMass[i]

proc pbfMpVortXsphCohesionWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr PbfWorkerCtx[T]](rawCtx)
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  for i in startIdx ..< endIdx:
    let xi = c.pred[i]
    let vi = c.vel[i]
    let pi = int(c.phaseId[i])
    let mi = c.pMass[i]
    let phI = c.phases[pi]
    let ci = phI.xsphViscosity
    let vortEpsI = phI.vorticityEps
    let phiI = max(c.rho[i] / phI.restDensity, T(0.5))
    var dv = zeroVec3[T]()
    var eta = zeroVec3[T]()

    for k in int(c.ffOff[i]) ..< int(c.ffOff[i + 1]):
      let j = int(c.ffIdx[k])
      let rv = xi - c.pred[j]
      let r = length(rv)
      if r < c.kernel.h:
        let pj = int(c.phaseId[j])
        let mj = c.pMass[j]
        if ci > T(0):
          let phJ = c.phases[pj]
          let cj = phJ.xsphViscosity
          if cj > T(0):
            let cIJ = (T(2) * ci * cj) / (ci + cj)
            let phiJ = max(c.rho[j] / phJ.restDensity, T(0.5))
            let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * c.vol0 / (phiI + phiJ)) * evalW(c.kernel, r)
            dv = dv + (c.vel[j] - vi) * s
        if c.hasCohesion and r > c.normEps:
          let gam = c.cohesionMat[pi * c.nPhases + pj]
          if gam != T(0):
            let cVal = evalCohesionC(r, c.kernel.h)
            if cVal != T(0):
              dv = dv + rv * (-gam * mj * cVal * c.subDt / r)
        if vortEpsI > T(0):
          eta = eta + evalGradW(c.kernel, rv, r) * (c.vortMag[j] * c.vol0)

    var vNew = vi + dv
    if vortEpsI > T(0):
      let eLen = length(eta)
      if eLen > vortNormEps:
        vNew = vNew + cross(eta * (T(1) / eLen), c.vort[i]) * (vortEpsI * c.subDt)
    c.dp[i] = vNew

proc solveGaussSeidelIter[T: SomeFloat](f: var PbfFluidSystem[T]; alphaTilde: T) =
  let nf = f.pos.len
  let m = f.particleMass
  let invM = f.invParticleMass
  let invRho0 = T(1) / f.cfg.restDensity
  let wSelf = f.kernel.wZero
  let relaxEps = f.cfg.relaxationEps
  for i in 0 ..< nf:
    let pi = f.scratch.pred[i]
    var rhoI = m * wSelf
    var gradI = zeroVec3[T]()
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
    if dl == T(0):
      continue

    f.scratch.pred[i] = f.scratch.pred[i] + gradI * (invM * dl)
    for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[k])
      let rv = pi - f.scratch.pred[j]
      f.scratch.pred[j] = f.scratch.pred[j] + evalGradW(f.kernel, rv, length(rv)) * (-dl * invRho0)

proc clampPredictedPositions[T: SomeFloat](f: var PbfFluidSystem[T]) {.inline.} =
  if not f.cfg.enableDomainClamp:
    return
  let dMin = f.cfg.domainMin
  let dMax = f.cfg.domainMax
  for i in 0 ..< f.pos.len:
    f.scratch.pred[i] = vec3(
      clamp(f.scratch.pred[i].x, dMin.x, dMax.x),
      clamp(f.scratch.pred[i].y, dMin.y, dMax.y),
      clamp(f.scratch.pred[i].z, dMin.z, dMax.z),
    )

proc stepSubstepSlab[T: SomeFloat](
  f: var PbfFluidSystem[T];
  subDt: T;
  poolPtr: ptr ForkJoinPool;
) =
  let nf = f.pos.len
  let nIter = max(1, f.cfg.iterations)
  let invSubDt = T(1) / subDt
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let normEps = when T is float32: T(1e-6) else: T(1e-12)
  let hasStatic = f.staticBoundaryPos.len > 0

  # 1. Symplectic velocity prediction & SoA position prediction
  if f.cfg.enableDomainClamp:
    let dMin = f.cfg.domainMin
    let dMax = f.cfg.domainMax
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
      f.scratch.predX[i] = p.x
      f.scratch.predY[i] = p.y
      f.scratch.predZ[i] = p.z

  # 2. Rebuild fluid SoA hash grid & ContigSlab neighbor queries
  f.fluidGrid.rebuildFluidGridSoa(
    f.scratch.predX.toOpenArray(0, nf - 1),
    f.scratch.predY.toOpenArray(0, nf - 1),
    f.scratch.predZ.toOpenArray(0, nf - 1),
  )
  queryFluidNeighborsSlabImpl(
    f.fluidGrid,
    f.scratch.predX.toOpenArray(0, nf - 1),
    f.scratch.predY.toOpenArray(0, nf - 1),
    f.scratch.predZ.toOpenArray(0, nf - 1),
    f.kernel.h, true, f.scratch.ffSlab, poolPtr,
  )
  if hasStatic:
    queryFluidNeighborsSlabImpl(
      f.staticGrid,
      f.scratch.predX.toOpenArray(0, nf - 1),
      f.scratch.predY.toOpenArray(0, nf - 1),
      f.scratch.predZ.toOpenArray(0, nf - 1),
      f.kernel.h, false, f.scratch.sbSlab, poolPtr,
    )
  else:
    f.scratch.sbSlab.active = false
    f.scratch.sbSlab.hasOverflow = false

  # 3. Zero warm-start Lagrange multipliers
  for i in 0 ..< nf:
    f.scratch.lam[i] = T(0)

  if not f.isMultiphase:
    # Zero-overhead single-phase fast path
    var ctx = SimdPbfCtx[T](
      m: f.particleMass, invM: f.invParticleMass,
      rho0: f.cfg.restDensity, invRho0: T(1) / f.cfg.restDensity,
      wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
      xsphC: f.cfg.xsphViscosity, vortEps: f.cfg.vorticityEps, subDt: subDt,
      cW: f.kernel.cW, cGradW: f.kernel.cGradW, invH: f.kernel.invH, h2: f.kernel.h2,
      px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
      py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
      pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
      vx: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]),
      vy: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]),
      vz: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]),
      dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
      dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
      dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
      vortX: cast[ptr UncheckedArray[T]](addr f.scratch.vortX[0]),
      vortY: cast[ptr UncheckedArray[T]](addr f.scratch.vortY[0]),
      vortZ: cast[ptr UncheckedArray[T]](addr f.scratch.vortZ[0]),
      vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
      sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
      sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      hasStatic: hasStatic,
      ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
      ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
      ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
      ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
      ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
      sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
      sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
      sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
      sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
      ffHasOv: f.scratch.ffSlab.hasOverflow, sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
    )

    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, simdPassAWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 64, simdPassBWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 128, simdApplyDpWorker[T], addr ctx)
      else:
        simdPassAWorker[T](0, nf, addr ctx)
        simdPassBWorker[T](0, nf, addr ctx)
        simdApplyDpWorker[T](0, nf, addr ctx)

    for i in 0 ..< nf:
      let pxi = f.scratch.predX[i]
      let pyi = f.scratch.predY[i]
      let pzi = f.scratch.predZ[i]
      f.scratch.velX[i] = (pxi - f.pos[i].x) * invSubDt
      f.scratch.velY[i] = (pyi - f.pos[i].y) * invSubDt
      f.scratch.velZ[i] = (pzi - f.pos[i].z) * invSubDt
      f.pos[i] = vec3(pxi, pyi, pzi)

    if f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
      if f.cfg.vorticityEps > T(0):
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, simdVortCurlWorker[T], addr ctx)
        else:
          simdVortCurlWorker[T](0, nf, addr ctx)
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, simdVortXsphWorker[T], addr ctx)
      else:
        simdVortXsphWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])
    else:
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.velX[i], f.scratch.velY[i], f.scratch.velZ[i])
  else:
    # Multiphase volume-fraction ContigSlab + Simd4 path
    let sp = f.cfg.particleSpacing
    let vol0 = sp * sp * sp
    let hasCohesion = f.cohesionMatrix.len == f.phases.len * f.phases.len and f.phases.len > 0
    var anyXsph = false
    var anyVort = false
    for p in 0 ..< f.phases.len:
      if f.phases[p].xsphViscosity > T(0): anyXsph = true
      if f.phases[p].vorticityEps > T(0): anyVort = true

    var ctx = SimdMpPbfCtx[T](
      vol0: vol0, invRho0Ref: T(1) / f.cfg.restDensity,
      wSelf: f.kernel.wZero, omega: f.cfg.jacobiOmega,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps, subDt: subDt,
      cW: f.kernel.cW, cGradW: f.kernel.cGradW, invH: f.kernel.invH,
      h: f.kernel.h, h2: f.kernel.h2, normEps: normEps,
      px: cast[ptr UncheckedArray[T]](addr f.scratch.predX[0]),
      py: cast[ptr UncheckedArray[T]](addr f.scratch.predY[0]),
      pz: cast[ptr UncheckedArray[T]](addr f.scratch.predZ[0]),
      vx: cast[ptr UncheckedArray[T]](addr f.scratch.velX[0]),
      vy: cast[ptr UncheckedArray[T]](addr f.scratch.velY[0]),
      vz: cast[ptr UncheckedArray[T]](addr f.scratch.velZ[0]),
      dpx: cast[ptr UncheckedArray[T]](addr f.scratch.dpX[0]),
      dpy: cast[ptr UncheckedArray[T]](addr f.scratch.dpY[0]),
      dpz: cast[ptr UncheckedArray[T]](addr f.scratch.dpZ[0]),
      vortX: cast[ptr UncheckedArray[T]](addr f.scratch.vortX[0]),
      vortY: cast[ptr UncheckedArray[T]](addr f.scratch.vortY[0]),
      vortZ: cast[ptr UncheckedArray[T]](addr f.scratch.vortZ[0]),
      vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      pMass: cast[ptr UncheckedArray[T]](addr f.pMass[0]),
      pInvMass: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]),
      phaseId: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]),
      phases: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]),
      nPhases: f.phases.len,
      cohesionMat: if hasCohesion: cast[ptr UncheckedArray[T]](addr f.cohesionMatrix[0]) else: nil,
      hasCohesion: hasCohesion,
      sbx: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosX[0]) else: nil,
      sby: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosY[0]) else: nil,
      sbz: if hasStatic: cast[ptr UncheckedArray[T]](addr f.scratch.sbPosZ[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      hasStatic: hasStatic,
      ffMax: f.scratch.ffSlab.maxSlab, sbMax: f.scratch.sbSlab.maxSlab,
      ffCnt: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.counts[0]),
      ffSlab: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.slab[0]),
      ffOvOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovOff[0]),
      ffOvIdx: if f.scratch.ffSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffSlab.ovIdx[0]) else: nil,
      sbCnt: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.counts[0]) else: nil,
      sbSlab: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.slab[0]) else: nil,
      sbOvOff: if hasStatic: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovOff[0]) else: nil,
      sbOvIdx: if hasStatic and f.scratch.sbSlab.ovIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbSlab.ovIdx[0]) else: nil,
      ffHasOv: f.scratch.ffSlab.hasOverflow, sbHasOv: hasStatic and f.scratch.sbSlab.hasOverflow,
    )

    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, simdMultiphasePassAWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 64, simdMultiphasePassBWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 128, simdMpApplyDpWorker[T], addr ctx)
      else:
        simdMultiphasePassAWorker[T](0, nf, addr ctx)
        simdMultiphasePassBWorker[T](0, nf, addr ctx)
        simdMpApplyDpWorker[T](0, nf, addr ctx)

    for i in 0 ..< nf:
      let pxi = f.scratch.predX[i]
      let pyi = f.scratch.predY[i]
      let pzi = f.scratch.predZ[i]
      f.scratch.velX[i] = (pxi - f.pos[i].x) * invSubDt
      f.scratch.velY[i] = (pyi - f.pos[i].y) * invSubDt
      f.scratch.velZ[i] = (pzi - f.pos[i].z) * invSubDt
      f.pos[i] = vec3(pxi, pyi, pzi)

    if anyXsph or anyVort or hasCohesion:
      if anyVort:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, simdMpVortCurlWorker[T], addr ctx)
        else:
          simdMpVortCurlWorker[T](0, nf, addr ctx)
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, simdMpVortXsphCohesionWorker[T], addr ctx)
      else:
        simdMpVortXsphCohesionWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])
    else:
      for i in 0 ..< nf:
        f.vel[i] = vec3(f.scratch.velX[i], f.scratch.velY[i], f.scratch.velZ[i])

proc stepSubstepCsr[T: SomeFloat](
  f: var PbfFluidSystem[T];
  subDt: T;
  poolPtr: ptr ForkJoinPool;
) =
  let nf = f.pos.len
  let nIter = max(1, f.cfg.iterations)
  let invSubDt = T(1) / subDt
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let normEps = when T is float32: T(1e-6) else: T(1e-12)
  let hasStatic = f.staticBoundaryPos.len > 0

  # 1. Symplectic velocity prediction & position prediction
  for i in 0 ..< nf:
    f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
    f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
  f.clampPredictedPositions()

  # 2. Rebuild fluid hash grid & 2-pass CSR neighbor queries
  f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))
  if poolPtr != nil:
    f.fluidGrid.queryFluidNeighborsParallel(
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.scratch.pred.toOpenArray(0, nf - 1),
      f.kernel.h, true,
      f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
      poolPtr[],
    )
    if hasStatic:
      f.staticGrid.queryFluidNeighborsParallel(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.staticBoundaryPos,
        f.kernel.h, false,
        f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
        poolPtr[],
      )
    else:
      for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
  else:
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

  # 3. Zero warm-start Lagrange multipliers
  for i in 0 ..< nf:
    f.scratch.lam[i] = T(0)

  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let hasCohesion = f.isMultiphase and f.cohesionMatrix.len == f.phases.len * f.phases.len and f.phases.len > 0

  var ctx = PbfWorkerCtx[T](
    n: nf,
    m: f.particleMass,
    invM: f.invParticleMass,
    rho0: f.cfg.restDensity,
    invRho0: T(1) / f.cfg.restDensity,
    wSelf: f.kernel.wZero,
    omega: f.cfg.jacobiOmega,
    alphaTilde: alphaTilde,
    relaxEps: f.cfg.relaxationEps,
    subDt: subDt,
    invSubDt: invSubDt,
    xsphC: f.cfg.xsphViscosity,
    vortEps: f.cfg.vorticityEps,
    normEps: normEps,
    kernel: f.kernel,
    pos: cast[ptr UncheckedArray[Vec3[T]]](addr f.pos[0]),
    pred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
    vel: cast[ptr UncheckedArray[Vec3[T]]](addr f.vel[0]),
    dp: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.dp[0]),
    vort: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.vort[0]),
    lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
    dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
    rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
    vortMag: cast[ptr UncheckedArray[T]](addr f.scratch.vortMag[0]),
    ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
    ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
    sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
    sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
    sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
    sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
    vol0: vol0,
    pMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pMass[0]) else: nil,
    pInvMass: if f.isMultiphase: cast[ptr UncheckedArray[T]](addr f.pInvMass[0]) else: nil,
    phaseId: if f.isMultiphase: cast[ptr UncheckedArray[uint16]](addr f.phaseId[0]) else: nil,
    phases: if f.isMultiphase: cast[ptr UncheckedArray[FluidPhaseDef[T]]](addr f.phases[0]) else: nil,
    nPhases: f.phases.len,
    cohesionMat: if hasCohesion: cast[ptr UncheckedArray[T]](addr f.cohesionMatrix[0]) else: nil,
    hasCohesion: hasCohesion,
  )

  # 4. XPBD-PBF density constraint iterations
  if f.isMultiphase:
    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfMultiphasePassAWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 64, pbfMultiphasePassBWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 128, pbfApplyDpWorker[T], addr ctx)
      else:
        pbfMultiphasePassAWorker[T](0, nf, addr ctx)
        pbfMultiphasePassBWorker[T](0, nf, addr ctx)
        pbfApplyDpWorker[T](0, nf, addr ctx)
  elif f.cfg.solverMode == psmJacobi:
    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfPassAWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 64, pbfPassBWorker[T], addr ctx)
        poolPtr[].parallelFor(nf, 128, pbfApplyDpWorker[T], addr ctx)
      else:
        pbfPassAWorker[T](0, nf, addr ctx)
        pbfPassBWorker[T](0, nf, addr ctx)
        pbfApplyDpWorker[T](0, nf, addr ctx)
  else:
    for _ in 0 ..< nIter:
      f.solveGaussSeidelIter(alphaTilde)

  # 5. Velocity update from constrained positions
  for i in 0 ..< nf:
    f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt

  # 6. Vorticity confinement + XSPH viscosity (+ inter-phase cohesion)
  if f.isMultiphase:
    var anyXsph = false
    var anyVort = false
    for p in 0 ..< f.phases.len:
      if f.phases[p].xsphViscosity > T(0): anyXsph = true
      if f.phases[p].vorticityEps > T(0): anyVort = true
    if anyXsph or anyVort or hasCohesion:
      if anyVort:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, pbfVortCurlWorker[T], addr ctx)
        else:
          pbfVortCurlWorker[T](0, nf, addr ctx)
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfMpVortXsphCohesionWorker[T], addr ctx)
      else:
        pbfMpVortXsphCohesionWorker[T](0, nf, addr ctx)
      for i in 0 ..< nf:
        f.vel[i] = f.scratch.dp[i]
  elif f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
    if f.cfg.vorticityEps > T(0):
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, pbfVortCurlWorker[T], addr ctx)
      else:
        pbfVortCurlWorker[T](0, nf, addr ctx)
    if poolPtr != nil:
      poolPtr[].parallelFor(nf, 64, pbfVortXsphWorker[T], addr ctx)
    else:
      pbfVortXsphWorker[T](0, nf, addr ctx)
    for i in 0 ..< nf:
      f.vel[i] = f.scratch.dp[i]

  # 7. Commit positions
  for i in 0 ..< nf:
    f.pos[i] = f.scratch.pred[i]

proc stepImpl[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; poolPtr: ptr ForkJoinPool) =
  let nf = f.pos.len
  if nf == 0 or dt <= T(0):
    f.lastSubsteps = 0
    return

  f.ensureFluidScratch()
  f.refreshStaticGridIfDirty()
  if f.cfg.mortonSortInterval > 0 and (f.stepCounter mod f.cfg.mortonSortInterval) == 0:
    f.sortParticlesMorton()
  inc f.stepCounter
  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)

  let useSlab = f.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi
  if useSlab:
    let ms = max(1'i32, f.cfg.slabMaxPerParticle)
    f.scratch.ffSlab.maxSlab = ms
    f.scratch.sbSlab.maxSlab = ms
  else:
    f.scratch.ffSlab.active = false
    f.scratch.sbSlab.active = false

  if f.cfg.enableCfl and f.cfg.cflMode == pcmMidFrame:
    # Design B: mid-frame dynamic CFL substepping
    let minSub = max(1, f.cfg.cflMinSubsteps)
    let maxSub = max(minSub, f.cfg.cflMaxSubsteps)
    let dx = f.cfg.particleSpacing
    let cfl = if f.cfg.cflFactor > T(0): f.cfg.cflFactor else: T(0.45)
    let gMag = length(f.cfg.gravity)
    let vGravChar = sqrt(dx * gMag)
    let dtMin = dt / T(maxSub)
    let dtMax = dt / T(minSub)
    let tEps = dt * T(1e-6)
    var tRem = dt
    var steps = 0
    while tRem > tEps and steps < maxSub:
      var maxV2 = T(0)
      for i in 0 ..< nf:
        let v2 = lengthSq(f.vel[i])
        if v2 > maxV2: maxV2 = v2
      let vMax = max(sqrt(maxV2) + gMag * min(tRem, dtMax), vGravChar)
      var subDt = if vMax > T(1e-12): (cfl * dx) / vMax else: dtMax
      subDt = clamp(subDt, dtMin, dtMax)
      if steps + 1 == maxSub or subDt >= tRem * T(0.999999):
        subDt = tRem
      if useSlab:
        stepSubstepSlab(f, subDt, poolPtr)
      else:
        stepSubstepCsr(f, subDt, poolPtr)
      tRem -= subDt
      inc steps
    f.lastSubsteps = steps
  else:
    let nSub = if f.cfg.enableCfl: computeCflSubsteps(f, dt) else: max(1, f.cfg.substeps)
    let subDt = dt / T(nSub)
    for _ in 0 ..< nSub:
      if useSlab:
        stepSubstepSlab(f, subDt, poolPtr)
      else:
        stepSubstepCsr(f, subDt, poolPtr)
    f.lastSubsteps = nSub

proc step*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T) =
  ## Advances the fluid system serially by `dt` seconds.
  ## Bitwise-identical to `stepParallel` in `psmJacobi` mode.
  stepImpl(f, dt, nil)

proc stepParallel*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; pool: var ForkJoinPool) =
  ## Advances the fluid system by `dt` seconds using `pool`.
  ## Bitwise-identical across `T = 1..8` and serial `step` in `psmJacobi` mode.
  stepImpl(f, dt, addr pool)

func fluidPressureAt*[T: SomeFloat](f: PbfFluidSystem[T]; i: int; subDt: T): T {.inline.} =
  ## Returns physical hydrostatic/dynamic pressure (Pa) at particle `i` from the
  ## XPBD Lagrange multiplier: `P_i = -rho_0 * lambda_i / (m * subDt^2)`.
  if i < 0 or i >= f.scratch.lam.len or subDt <= T(0):
    return T(0)
  -f.cfg.restDensity * f.scratch.lam[i] / (f.particleMass * subDt * subDt)

func fluidStateHash*[T: SomeFloat](f: PbfFluidSystem[T]): uint64 =
  ## Computes a canonical 64-bit FNV-1a hash over all fluid particle positions and velocities.
  var h = initStateHasher()
  h.updateUint64(uint64(f.pos.len))
  if f.isMultiphase and f.phaseId.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      h.update(f.pos[i])
      h.update(f.vel[i])
      h.updateUint64(uint64(f.phaseId[i]))
  else:
    for i in 0 ..< f.pos.len:
      h.update(f.pos[i])
      h.update(f.vel[i])
  h.finish()
