## Zero-allocation 3D XPBD-PBF Fluid Solver parameterized over `T: SomeFloat`.
##
## Features:
## - Power-of-two bitmask `FluidHashGrid[T]` with thread-safe 2-pass parallel CSR
##   neighbor search (stack-allocated `array[27, int32]` bucket dedup, zero `seenStamp`)
## - Variational unilateral XPBD-PBF (`lambda_b = 0`, zero warm-start) in Jacobi
##   (`omega = 0.50`, default, bitwise-exact `T = 1..8`) and opt-in serial Gauss-Seidel
## - XSPH viscosity + volume-scaled Macklin & Muller (2013) vorticity confinement
## - Bitwise-identical `step` and `stepParallel` via Cartograph `ForkJoinPool`
## - Canonical `fluidStateHash` via `determinism.nim` `StateHasher`

import std/math
import ../math/[vec3, morton3d]
import ../determinism
import ../parallel/[pool, radix_sort]
import ./kernels
import ./boundary

type
  PbfSolverMode* = enum
    psmJacobi        ## Default: variational XPBD Jacobi (omega = 0.50), bitwise-exact T=1..8
    psmGaussSeidel   ## Opt-in serial Gauss-Seidel (omega = 1.0)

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

  FluidHashGrid*[T: SomeFloat] = object
    invH*: T
    tableSize*: int
    mask*: uint32
    cellStarts*: seq[int32]
    entries*: seq[int32]
    cellIdx*: seq[int32]

  PbfScratch*[T: SomeFloat] = object
    pred*, dp*, vort*: seq[Vec3[T]]
    lam*, dLam*, rho*, vortMag*: seq[T]
    ffCounts*, ffOff*, ffIdx*: seq[int32]
    sbCounts*, sbOff*, sbIdx*: seq[int32]
    dbCounts*, dbOff*, dbIdx*: seq[int32]
    mortonEntries*: seq[tuple[key: uint64, idx: int32]]
    mortonRadixScratch*: seq[tuple[key: uint64, idx: int32]]
    mortonTmpPos*: seq[Vec3[T]]
    mortonTmpVel*: seq[Vec3[T]]
    mortonTmpIds*: seq[int32]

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
  FluidHashGrid[T](
    invH: T(1) / h,
    tableSize: tSize,
    mask: uint32(tSize - 1),
    cellStarts: newSeq[int32](tSize + 1),
    entries: newSeq[int32](max(1, expectedPts)),
    cellIdx: newSeq[int32](max(1, expectedPts)),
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

# --- Thread-Safe 2-Pass Parallel CSR Neighbor Search (Trap #1) ---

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

proc reserveFluidScratch*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  maxFluid, maxStaticB, maxDynB: int;
) =
  ## Pre-reserves all transient PBF and CSR buffers so steady-state stepping
  ## performs zero heap allocations (Trap #9).
  let nf = max(16, maxFluid)
  let ns = max(16, maxStaticB)
  let nd = max(16, maxDynB)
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

  f.scratch.mortonEntries = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonRadixScratch = newSeqOfCap[tuple[key: uint64, idx: int32]](nf)
  f.scratch.mortonTmpPos = newSeqOfCap[Vec3[T]](nf)
  f.scratch.mortonTmpVel = newSeqOfCap[Vec3[T]](nf)
  f.scratch.mortonTmpIds = newSeqOfCap[int32](nf)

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

proc addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: Vec3[T];
  vel: Vec3[T] = zeroVec3[T]();
) =
  f.pos.add(pos)
  f.vel.add(vel)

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
    if f.staticBoundaryPos.len > 0:
      if f.cfg.mortonSortInterval > 0:
        sortStaticBoundariesMortonInternal(f)
      if f.staticGrid.tableSize < f.staticBoundaryPos.len * 2:
        f.staticGrid = initFluidHashGrid[T](f.kernel.h, f.staticBoundaryPos.len)
      f.staticGrid.rebuildFluidGrid(f.staticBoundaryPos)
    f.staticGridDirty = false

# --- Parallel / Serial XPBD-PBF Worker Passes ---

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

proc stepImpl[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T; poolPtr: ptr ForkJoinPool) =
  let nf = f.pos.len
  if nf == 0 or dt <= T(0):
    return

  f.ensureFluidScratch()
  f.refreshStaticGridIfDirty()
  if f.cfg.mortonSortInterval > 0 and (f.stepCounter mod f.cfg.mortonSortInterval) == 0:
    f.sortParticlesMorton()
  inc f.stepCounter
  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)

  let nSub = max(1, f.cfg.substeps)
  let nIter = max(1, f.cfg.iterations)
  let subDt = dt / T(nSub)
  let invSubDt = T(1) / subDt
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let normEps = when T is float32: T(1e-6) else: T(1e-12)
  let hasStatic = f.staticBoundaryPos.len > 0

  for _ in 0 ..< nSub:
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

    # 3. Zero warm-start Lagrange multipliers (prevents artificial buoyancy/cohesion)
    for i in 0 ..< nf:
      f.scratch.lam[i] = T(0)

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
    )

    # 4. XPBD-PBF density constraint iterations
    if f.cfg.solverMode == psmJacobi:
      for _ in 0 ..< nIter:
        if poolPtr != nil:
          poolPtr[].parallelFor(nf, 64, pbfPassAWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 64, pbfPassBWorker[T], addr ctx)
          poolPtr[].parallelFor(nf, 64, pbfApplyDpWorker[T], addr ctx)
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

    # 6. Vorticity confinement + XSPH viscosity
    if f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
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
  for i in 0 ..< f.pos.len:
    h.update(f.pos[i])
    h.update(f.vel[i])
  h.finish()
