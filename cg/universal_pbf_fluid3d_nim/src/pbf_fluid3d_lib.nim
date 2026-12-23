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

  PbfCflMode* = enum
    pcmFrameLevel
    pcmMidFrame

  FluidRheologyKind* = enum
    rkNone
    rkNewtonian
    rkPowerLaw
    rkBingham
    rkHerschelBulkley
    rkDruckerPrager

  FluidRheologyDef*[T: SomeFloat] = object
    kind*: FluidRheologyKind
    viscosity*: T
    consistencyK*: T
    flowIndexN*: T
    yieldStress*: T
    frictionMuS*: T
    frictionMu2*: T
    inertialI0*: T
    regM*: T
    muMin*: T
    muMax*: T
    boundarySlip*: T

  GranularFrictionDef*[T: SomeFloat] = object
    enabled*: bool
    muStatic*: T
    muKinetic*: T
    grainDiameter*: T
    iterations*: int
    omega*: T

  SymMat3*[T: SomeFloat] = object
    xx*, xy*, xz*, yy*, yz*, zz*: T

  FluidPhaseDef*[T: SomeFloat] = object
    restDensity*: T
    xsphViscosity*: T
    vorticityEps*: T
    rheology*: FluidRheologyDef[T]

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
    enableCfl*: bool
    cflFactor*: T
    cflMinSubsteps*: int
    cflMaxSubsteps*: int
    cflMode*: PbfCflMode
    rheology*: FluidRheologyDef[T]
    rheologyMaxIters*: int
    rheologyTol*: T
    granular*: GranularFrictionDef[T]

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
    mortonTmpPhaseId*: seq[uint16]
    mortonTmpMass*: seq[T]
    mortonTmpInvMass*: seq[T]
    rheoGdot*, rheoMuEff*, rheoVol*: seq[T]
    rheoDiagInv*: seq[SymMat3[T]]
    pcgVx*, pcgVy*, pcgVz*: seq[T]
    pcgBx*, pcgBy*, pcgBz*: seq[T]
    pcgRx*, pcgRy*, pcgRz*: seq[T]
    pcgZx*, pcgZy*, pcgZz*: seq[T]
    pcgPx*, pcgPy*, pcgPz*: seq[T]
    pcgApx*, pcgApy*, pcgApz*: seq[T]
    pcgChunkSums*: seq[T]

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
    isMultiphase*: bool
    phases*: seq[FluidPhaseDef[T]]
    cohesionMatrix*: seq[T]
    phaseId*: seq[uint16]
    pMass*: seq[T]
    pInvMass*: seq[T]
    lastSubsteps*: int
    lastRheologyIters*: int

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

func evalCohesionC*[T: SomeFloat](r, h: T): T {.inline.} =
  ## Akinci, Akinci & Teschner (2013) Eq. (1) 3D spline cohesion kernel C(r, h).
  if r >= h or r <= T(0):
    return T(0)
  let h3 = h * h * h
  let h6 = h3 * h3
  let h9 = h6 * h3
  let norm = T(32) / (T(PI) * h9)
  let d = h - r
  let d3r3 = (d * d * d) * (r * r * r)
  if T(2) * r > h:
    norm * d3r3
  else:
    norm * (T(2) * d3r3 - h6 / T(64))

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

func defaultRheology*[T: SomeFloat](): FluidRheologyDef[T] =
  FluidRheologyDef[T](
    kind: rkNone, viscosity: T(0), consistencyK: T(0), flowIndexN: T(1),
    yieldStress: T(0), frictionMuS: T(0), frictionMu2: T(0),
    inertialI0: T(0.279), regM: T(100.0), muMin: T(0), muMax: T(1e4),
    boundarySlip: T(1.0),
  )

func defaultGranularFriction*[T: SomeFloat](): GranularFrictionDef[T] =
  GranularFrictionDef[T](
    enabled: false, muStatic: T(0.5), muKinetic: T(0.4),
    grainDiameter: T(0), iterations: 2, omega: T(0.5),
  )

func papFactor*[T: SomeFloat](m, gdot: T): T {.inline.} =
  if m <= T(0): return T(0)
  let gd = max(gdot, T(0))
  let x = m * gd
  if x < T(1e-4): m * (T(1) - x * (T(0.5) - x * T(1.0 / 6.0)))
  elif x > T(40.0): T(1) / gd
  else: (T(1) - exp(-x)) / gd

func evalEffectiveViscosity*[T: SomeFloat](
  r: FluidRheologyDef[T]; gdot, pressure, restDensity, particleSpacing: T
): T {.inline.} =
  let raw =
    case r.kind
    of rkNone: return T(0)
    of rkNewtonian: r.viscosity
    of rkPowerLaw: r.consistencyK * pow(max(gdot, T(1e-4)), r.flowIndexN - T(1))
    of rkBingham: r.viscosity + r.yieldStress * papFactor(r.regM, gdot)
    of rkHerschelBulkley:
      r.consistencyK * pow(max(gdot, T(1e-4)), r.flowIndexN - T(1)) +
        r.yieldStress * papFactor(r.regM, gdot)
    of rkDruckerPrager:
      let pPos = max(pressure, T(0))
      var muF = r.frictionMuS
      if r.frictionMu2 > r.frictionMuS and r.inertialI0 > T(0) and gdot > T(0) and restDensity > T(0):
        let inert = gdot * particleSpacing / sqrt(max(pPos, T(1.0)) / restDensity)
        muF = r.frictionMuS + (r.frictionMu2 - r.frictionMuS) * inert / (r.inertialI0 + inert)
      r.viscosity + (r.yieldStress + muF * pPos) * papFactor(r.regM, gdot)
  let lo = max(T(0), r.muMin)
  clamp(raw, lo, max(lo, r.muMax))

func evalStrainRateInvariant*[T: SomeFloat](
  l00, l01, l02, l10, l11, l12, l20, l21, l22: T
): T {.inline.} =
  let tr3 = (l00 + l11 + l22) * T(1.0 / 3.0)
  let d00 = l00 - tr3; let d11 = l11 - tr3; let d22 = l22 - tr3
  let d01 = T(0.5) * (l01 + l10); let d02 = T(0.5) * (l02 + l20); let d12 = T(0.5) * (l12 + l21)
  sqrt(max(T(0), T(2) * (d00 * d00 + d11 * d11 + d22 * d22 + T(2) * (d01 * d01 + d02 * d02 + d12 * d12))))

func invertSymMat3*[T: SomeFloat](a: SymMat3[T]): SymMat3[T] {.inline.} =
  let c00 = a.yy * a.zz - a.yz * a.yz
  let c01 = -(a.xy * a.zz - a.xz * a.yz)
  let c02 = a.xy * a.yz - a.xz * a.yy
  let c11 = a.xx * a.zz - a.xz * a.xz
  let c12 = -(a.xx * a.yz - a.xy * a.xz)
  let c22 = a.xx * a.yy - a.xy * a.xy
  let det = a.xx * c00 + a.xy * c01 + a.xz * c02
  if abs(det) < T(1e-30):
    return SymMat3[T](
      xx: if a.xx > T(1e-24): T(1) / a.xx else: T(0),
      yy: if a.yy > T(1e-24): T(1) / a.yy else: T(0),
      zz: if a.zz > T(1e-24): T(1) / a.zz else: T(0),
    )
  let invD = T(1) / det
  SymMat3[T](xx: c00 * invD, xy: c01 * invD, xz: c02 * invD, yy: c11 * invD, yz: c12 * invD, zz: c22 * invD)

func evalMacklinGranularPair*[T: SomeFloat](
  dx, dy, dz, relDispX, relDispY, relDispZ: T;
  dGrain, wI, wJ, muStatic, muKinetic: T
): tuple[hasContact: bool; dpIx, dpIy, dpIz: T] {.inline.} =
  let r2 = dx * dx + dy * dy + dz * dz
  if r2 <= T(1e-20) or r2 >= dGrain * dGrain: return (false, T(0), T(0), T(0))
  let wSum = wI + wJ
  if wSum <= T(1e-24): return (false, T(0), T(0), T(0))
  let r = sqrt(r2); let pen = dGrain - r; let invR = T(1) / r
  let nx = dx * invR; let ny = dy * invR; let nz = dz * invR
  let wShare = wI / wSum
  var dpx = nx * (wShare * pen); var dpy = ny * (wShare * pen); var dpz = nz * (wShare * pen)
  let rn = relDispX * nx + relDispY * ny + relDispZ * nz
  let tx = relDispX - rn * nx; let ty = relDispY - rn * ny; let tz = relDispZ - rn * nz
  let tLen = sqrt(tx * tx + ty * ty + tz * tz)
  if tLen > T(1e-12):
    if tLen <= muStatic * pen:
      dpx -= tx * wShare; dpy -= ty * wShare; dpz -= tz * wShare
    else:
      let s = wShare * min((muKinetic * pen) / tLen, T(1))
      dpx -= tx * s; dpy -= ty * s; dpz -= tz * s
  (true, dpx, dpy, dpz)

func hasActiveRheology*[T: SomeFloat](f: PbfFluidSystem[T]): bool {.inline.} =
  if f.isMultiphase and f.phases.len > 0:
    for i in 0 ..< f.phases.len:
      if f.phases[i].rheology.kind != rkNone: return true
    return false
  f.cfg.rheology.kind != rkNone

func ensureRheologyScratch*[T: SomeFloat](f: var PbfFluidSystem[T]; n: int) =
  let c = max(16, n)
  let nc = (c + 63) div 64
  if f.scratch.rheoGdot.len < c:
    f.scratch.rheoGdot.setLen(c); f.scratch.rheoMuEff.setLen(c); f.scratch.rheoVol.setLen(c)
    f.scratch.rheoDiagInv.setLen(c)
    f.scratch.pcgVx.setLen(c); f.scratch.pcgVy.setLen(c); f.scratch.pcgVz.setLen(c)
    f.scratch.pcgBx.setLen(c); f.scratch.pcgBy.setLen(c); f.scratch.pcgBz.setLen(c)
    f.scratch.pcgRx.setLen(c); f.scratch.pcgRy.setLen(c); f.scratch.pcgRz.setLen(c)
    f.scratch.pcgZx.setLen(c); f.scratch.pcgZy.setLen(c); f.scratch.pcgZz.setLen(c)
    f.scratch.pcgPx.setLen(c); f.scratch.pcgPy.setLen(c); f.scratch.pcgPz.setLen(c)
    f.scratch.pcgApx.setLen(c); f.scratch.pcgApy.setLen(c); f.scratch.pcgApz.setLen(c)
  if f.scratch.pcgChunkSums.len < nc:
    f.scratch.pcgChunkSums.setLen(nc)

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
    enableCfl: false,
    cflFactor: T(0.45),
    cflMinSubsteps: 1,
    cflMaxSubsteps: 16,
    cflMode: pcmFrameLevel,
    rheology: defaultRheology[T](),
    rheologyMaxIters: 40,
    rheologyTol: when T is float32: T(1e-5) else: T(1e-9),
    granular: defaultGranularFriction[T](),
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
  f.scratch.mortonTmpPhaseId = newSeqOfCap[uint16](nf)
  f.scratch.mortonTmpMass = newSeqOfCap[T](nf)
  f.scratch.mortonTmpInvMass = newSeqOfCap[T](nf)
  if f.hasActiveRheology():
    f.ensureRheologyScratch(nf)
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

func backfillMultiphaseParticles[T: SomeFloat](f: var PbfFluidSystem[T]) =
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

func addFluidPhase*[T: SomeFloat](f: var PbfFluidSystem[T]; def: FluidPhaseDef[T]): uint16 =
  assert def.restDensity > T(0), "FluidPhaseDef.restDensity must be positive"
  let oldP = f.phases.len
  if oldP == 0 and f.pos.len > 0:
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
  if def.rheology.kind != rkNone:
    f.ensureRheologyScratch(max(16, max(f.pos.len, f.scratch.predX.len)))
  let newP = f.phases.len
  if f.cohesionMatrix.len > 0 and oldP > 0:
    var newMat = newSeq[T](newP * newP)
    for r in 0 ..< oldP:
      for c in 0 ..< oldP:
        newMat[r * newP + c] = f.cohesionMatrix[r * oldP + c]
    f.cohesionMatrix = newMat
  result = uint16(newP - 1)

func setPhaseCohesion*[T: SomeFloat](f: var PbfFluidSystem[T]; p, q: uint16; gamma: T) =
  let nP = f.phases.len
  assert int(p) < nP and int(q) < nP, "Phase index out of range"
  if f.cohesionMatrix.len != nP * nP:
    f.cohesionMatrix = newSeq[T](nP * nP)
  f.cohesionMatrix[int(p) * nP + int(q)] = gamma
  f.cohesionMatrix[int(q) * nP + int(p)] = gamma

func addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: PbfVec3[T];
  vel: PbfVec3[T] = zeroPbfVec3[T]();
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

func addFluidParticle*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  pos: PbfVec3[T];
  vel: PbfVec3[T];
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

func addFluidBox*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  minCorner: PbfVec3[T];
  nx, ny, nz: int;
  phase: uint16;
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
          phase,
        )

func computeCflSubsteps*[T: SomeFloat](
  f: PbfFluidSystem[T];
  dt: T;
  extraMaxSpeed: T = T(0);
): int =
  let minSub = max(1, f.cfg.cflMinSubsteps)
  let maxSub = max(minSub, f.cfg.cflMaxSubsteps)
  if dt <= T(0):
    return minSub
  let dx = f.cfg.particleSpacing
  let cfl = if f.cfg.cflFactor > T(0): f.cfg.cflFactor else: T(0.45)
  var maxV2 = T(0)
  for i in 0 ..< f.vel.len:
    let v2 = lengthSq(f.vel[i])
    if v2 > maxV2: maxV2 = v2
  let vFluid = sqrt(maxV2)
  let gMag = length(f.cfg.gravity)
  let vMax = max(max(vFluid, extraMaxSpeed) + gMag * dt, sqrt(dx * gMag))
  let denom = cfl * dx
  if vMax <= T(1e-12) or denom <= T(1e-12):
    return minSub
  clamp(int(ceil((dt * vMax) / denom)), minSub, maxSub)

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
  if f.isMultiphase and f.phaseId.len == n:
    if f.scratch.mortonTmpPhaseId.len < n: f.scratch.mortonTmpPhaseId.setLen(n)
    if f.scratch.mortonTmpMass.len < n: f.scratch.mortonTmpMass.setLen(n)
    if f.scratch.mortonTmpInvMass.len < n: f.scratch.mortonTmpInvMass.setLen(n)
    for i in 0 ..< n:
      let src = int(f.scratch.mortonEntries[i].idx)
      f.scratch.mortonTmpPhaseId[i] = f.phaseId[src]
      f.scratch.mortonTmpMass[i] = f.pMass[src]
      f.scratch.mortonTmpInvMass[i] = f.pInvMass[src]
    for i in 0 ..< n:
      f.phaseId[i] = f.scratch.mortonTmpPhaseId[i]
      f.pMass[i] = f.scratch.mortonTmpMass[i]
      f.pInvMass[i] = f.scratch.mortonTmpInvMass[i]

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

func rheoWPrimeOverR[T: SomeFloat](k: FluidKernel[T]; r2: T): T {.inline.} =
  if k.kind == fkWendlandC2:
    let omq = T(1) - sqrt(r2) * k.invH
    k.cGradW * omq * omq * omq
  else:
    let r = sqrt(r2)
    evalGradW(k, pbfVec3(r, T(0), T(0)), r).x / r

func detChunkDot[T: SomeFloat](
  ax, ay, az, bx, by, bz: openArray[T]; chunks: var seq[T]; n: int
): T =
  let nc = (n + 63) div 64
  for c in 0 ..< nc:
    let s = c shl 6
    let e = min(s + 64, n)
    var acc = T(0)
    for i in s ..< e:
      acc += ax[i] * bx[i] + ay[i] * by[i] + az[i] * bz[i]
    chunks[c] = acc
  var sum = T(0)
  for c in 0 ..< nc: sum += chunks[c]
  sum

func applyRheologyImplicitPcg*[T: SomeFloat](
  f: var PbfFluidSystem[T]; subDt: T; useSlab: bool
): int =
  ## Matrix-free Weiler et al. (2018) 3x3 Block-Jacobi PCG implicit viscoplasticity
  ## over either ContigSlab or CSR neighbor graphs.
  let nf = f.pos.len
  if nf == 0 or subDt <= T(0) or not f.hasActiveRheology(): return 0
  let nc = (nf + 63) div 64
  if f.scratch.rheoGdot.len < nf or f.scratch.pcgChunkSums.len < nc:
    f.ensureRheologyScratch(nf)

  for i in 0 ..< nf:
    f.scratch.predX[i] = f.pos[i].x; f.scratch.predY[i] = f.pos[i].y; f.scratch.predZ[i] = f.pos[i].z
    let vxi = f.vel[i].x; let vyi = f.vel[i].y; let vzi = f.vel[i].z
    f.scratch.pcgVx[i] = vxi; f.scratch.pcgVy[i] = vyi; f.scratch.pcgVz[i] = vzi
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    f.scratch.pcgBx[i] = mi * vxi; f.scratch.pcgBy[i] = mi * vyi; f.scratch.pcgBz[i] = mi * vzi

  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let invVol0Dt2 = T(1) / (vol0 * subDt * subDt)
  let invRho0Ref = T(1) / f.cfg.restDensity
  let h2 = f.kernel.h2
  let eps2 = T(0.01) * h2
  let tenDt = T(10) * subDt
  let hasStatic = f.staticBoundaryPos.len > 0
  let ffMax = int(f.scratch.ffSlab.maxSlab)
  let sbMax = int(f.scratch.sbSlab.maxSlab)
  let ffHasOv = useSlab and f.scratch.ffSlab.hasOverflow
  let sbHasOv = useSlab and hasStatic and f.scratch.sbSlab.hasOverflow

  # Pass 1: strain-rate invariant & effective viscosity
  for i in 0 ..< nf:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let rho0i = if f.isMultiphase: f.phases[int(f.phaseId[i])].restDensity else: f.cfg.restDensity
    f.scratch.rheoVol[i] = mi / max(f.scratch.rho[i], T(0.25) * rho0i)
    let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
    let xi = f.scratch.predX[i]; let yi = f.scratch.predY[i]; let zi = f.scratch.predZ[i]
    let vxi = f.scratch.pcgVx[i]; let vyi = f.scratch.pcgVy[i]; let vzi = f.scratch.pcgVz[i]
    var l00, l01, l02, l10, l11, l12, l20, l21, l22 = T(0)
    template accGrad(xj, yj, zj, vxj, vyj, vzj, vj: T) =
      let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
      let r2 = dx * dx + dy * dy + dz * dz
      if r2 < h2 and r2 > T(1e-24):
        let wpr = rheoWPrimeOverR(f.kernel, r2) * vj
        let gx = wpr * dx; let gy = wpr * dy; let gz = wpr * dz
        let dvx = vxj - vxi; let dvy = vyj - vyi; let dvz = vzj - vzi
        l00 += dvx * gx; l01 += dvx * gy; l02 += dvx * gz
        l10 += dvy * gx; l11 += dvy * gy; l12 += dvy * gz
        l20 += dvz * gx; l21 += dvz * gy; l22 += dvz * gz
    template accF(jIdx: int32) =
      let j = int(jIdx)
      let mj = if f.isMultiphase: f.pMass[j] else: f.particleMass
      let rho0j = if f.isMultiphase: f.phases[int(f.phaseId[j])].restDensity else: f.cfg.restDensity
      accGrad(f.scratch.predX[j], f.scratch.predY[j], f.scratch.predZ[j],
              f.scratch.pcgVx[j], f.scratch.pcgVy[j], f.scratch.pcgVz[j],
              mj / max(f.scratch.rho[j], T(0.25) * rho0j))
    if useSlab:
      let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * ffMax
      for k in 0 ..< min(cnt, ffMax): accF(f.scratch.ffSlab.slab[base + k])
      if ffHasOv and cnt > ffMax:
        for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accF(f.scratch.ffSlab.ovIdx[e])
    else:
      for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): accF(f.scratch.ffIdx[e])
    if hasStatic and rDef.boundarySlip > T(0):
      template accW(bIdx: int32) =
        let b = int(bIdx)
        accGrad(f.scratch.sbPosX[b], f.scratch.sbPosY[b], f.scratch.sbPosZ[b],
                T(0), T(0), T(0), f.staticBoundaryPsi[b] * invRho0Ref * rDef.boundarySlip)
      if useSlab:
        let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * sbMax
        for k in 0 ..< min(scnt, sbMax): accW(f.scratch.sbSlab.slab[sbase + k])
        if sbHasOv and scnt > sbMax:
          for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accW(f.scratch.sbSlab.ovIdx[e])
      else:
        for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): accW(f.scratch.sbIdx[e])
    let gd = evalStrainRateInvariant(l00, l01, l02, l10, l11, l12, l20, l21, l22)
    f.scratch.rheoGdot[i] = gd
    f.scratch.rheoMuEff[i] = evalEffectiveViscosity(rDef, gd, -f.scratch.lam[i] * invVol0Dt2, rho0i, sp)

  # Pass 2: 3x3 Block-Jacobi diagonal preconditioner
  for i in 0 ..< nf:
    let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
    let vi = f.scratch.rheoVol[i]; let mui = f.scratch.rheoMuEff[i]
    let xi = f.scratch.predX[i]; let yi = f.scratch.predY[i]; let zi = f.scratch.predZ[i]
    var a = SymMat3[T](xx: mi, yy: mi, zz: mi)
    if mui > T(0):
      template accD(xj, yj, zj, vj, muP: T) =
        let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
        let r2 = dx * dx + dy * dy + dz * dz
        if r2 < h2 and r2 > T(1e-24):
          let c = tenDt * vi * vj * muP * (-rheoWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
          a.xx += c * dx * dx; a.xy += c * dx * dy; a.xz += c * dx * dz
          a.yy += c * dy * dy; a.yz += c * dy * dz; a.zz += c * dz * dz
      template accDF(jIdx: int32) =
        let j = int(jIdx); let muj = f.scratch.rheoMuEff[j]
        if muj > T(0):
          accD(f.scratch.predX[j], f.scratch.predY[j], f.scratch.predZ[j], f.scratch.rheoVol[j], (T(2) * mui * muj) / (mui + muj))
      if useSlab:
        let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * ffMax
        for k in 0 ..< min(cnt, ffMax): accDF(f.scratch.ffSlab.slab[base + k])
        if ffHasOv and cnt > ffMax:
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accDF(f.scratch.ffSlab.ovIdx[e])
      else:
        for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): accDF(f.scratch.ffIdx[e])
      if hasStatic:
        let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
        let muW = mui * rDef.boundarySlip
        if muW > T(0):
          template accDW(bIdx: int32) =
            let b = int(bIdx)
            accD(f.scratch.sbPosX[b], f.scratch.sbPosY[b], f.scratch.sbPosZ[b], f.staticBoundaryPsi[b] * invRho0Ref, muW)
          if useSlab:
            let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * sbMax
            for k in 0 ..< min(scnt, sbMax): accDW(f.scratch.sbSlab.slab[sbase + k])
            if sbHasOv and scnt > sbMax:
              for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accDW(f.scratch.sbSlab.ovIdx[e])
          else:
            for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): accDW(f.scratch.sbIdx[e])
    f.scratch.rheoDiagInv[i] = invertSymMat3(a)

  template runSpmv(inX, inY, inZ, outX, outY, outZ: seq[T]) =
    for i in 0 ..< nf:
      let mi = if f.isMultiphase: f.pMass[i] else: f.particleMass
      let vi = f.scratch.rheoVol[i]; let mui = f.scratch.rheoMuEff[i]
      let xi = f.scratch.predX[i]; let yi = f.scratch.predY[i]; let zi = f.scratch.predZ[i]
      let uxi = inX[i]; let uyi = inY[i]; let uzi = inZ[i]
      var ax = mi * uxi; var ay = mi * uyi; var az = mi * uzi
      if mui > T(0):
        template accS(xj, yj, zj, uxj, uyj, uzj, vj, muP: T) =
          let dx = xi - xj; let dy = yi - yj; let dz = zi - zj
          let r2 = dx * dx + dy * dy + dz * dz
          if r2 < h2 and r2 > T(1e-24):
            let c = tenDt * vi * vj * muP * (-rheoWPrimeOverR(f.kernel, r2)) / (r2 + eps2)
            let s = c * ((uxi - uxj) * dx + (uyi - uyj) * dy + (uzi - uzj) * dz)
            ax += s * dx; ay += s * dy; az += s * dz
        template accSF(jIdx: int32) =
          let j = int(jIdx); let muj = f.scratch.rheoMuEff[j]
          if muj > T(0):
            accS(f.scratch.predX[j], f.scratch.predY[j], f.scratch.predZ[j],
                 inX[j], inY[j], inZ[j], f.scratch.rheoVol[j], (T(2) * mui * muj) / (mui + muj))
        if useSlab:
          let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * ffMax
          for k in 0 ..< min(cnt, ffMax): accSF(f.scratch.ffSlab.slab[base + k])
          if ffHasOv and cnt > ffMax:
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accSF(f.scratch.ffSlab.ovIdx[e])
        else:
          for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): accSF(f.scratch.ffIdx[e])
        if hasStatic:
          let rDef = if f.isMultiphase: f.phases[int(f.phaseId[i])].rheology else: f.cfg.rheology
          let muW = mui * rDef.boundarySlip
          if muW > T(0):
            template accSW(bIdx: int32) =
              let b = int(bIdx)
              accS(f.scratch.sbPosX[b], f.scratch.sbPosY[b], f.scratch.sbPosZ[b],
                   T(0), T(0), T(0), f.staticBoundaryPsi[b] * invRho0Ref, muW)
            if useSlab:
              let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * sbMax
              for k in 0 ..< min(scnt, sbMax): accSW(f.scratch.sbSlab.slab[sbase + k])
              if sbHasOv and scnt > sbMax:
                for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accSW(f.scratch.sbSlab.ovIdx[e])
            else:
              for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): accSW(f.scratch.sbIdx[e])
      outX[i] = ax; outY[i] = ay; outZ[i] = az

  runSpmv(f.scratch.pcgVx, f.scratch.pcgVy, f.scratch.pcgVz, f.scratch.pcgApx, f.scratch.pcgApy, f.scratch.pcgApz)
  for i in 0 ..< nf:
    let rx = f.scratch.pcgBx[i] - f.scratch.pcgApx[i]
    let ry = f.scratch.pcgBy[i] - f.scratch.pcgApy[i]
    let rz = f.scratch.pcgBz[i] - f.scratch.pcgApz[i]
    f.scratch.pcgRx[i] = rx; f.scratch.pcgRy[i] = ry; f.scratch.pcgRz[i] = rz
    let d = f.scratch.rheoDiagInv[i]
    let zx = d.xx * rx + d.xy * ry + d.xz * rz
    let zy = d.xy * rx + d.yy * ry + d.yz * rz
    let zz = d.xz * rx + d.yz * ry + d.zz * rz
    f.scratch.pcgZx[i] = zx; f.scratch.pcgZy[i] = zy; f.scratch.pcgZz[i] = zz
    f.scratch.pcgPx[i] = zx; f.scratch.pcgPy[i] = zy; f.scratch.pcgPz[i] = zz

  let bNorm2 = detChunkDot(f.scratch.pcgBx, f.scratch.pcgBy, f.scratch.pcgBz, f.scratch.pcgBx, f.scratch.pcgBy, f.scratch.pcgBz, f.scratch.pcgChunkSums, nf)
  let rInit2 = detChunkDot(f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz, f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz, f.scratch.pcgChunkSums, nf)
  let tol = if f.cfg.rheologyTol > T(0): f.cfg.rheologyTol else: (when T is float32: T(1e-5) else: T(1e-9))
  let tol2 = tol * tol * max(bNorm2, T(1e-24))
  if rInit2 <= tol2: return 0

  var rzOld = detChunkDot(f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz, f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz, f.scratch.pcgChunkSums, nf)
  var iters = 0
  for it in 1 .. max(1, f.cfg.rheologyMaxIters):
    iters = it
    runSpmv(f.scratch.pcgPx, f.scratch.pcgPy, f.scratch.pcgPz, f.scratch.pcgApx, f.scratch.pcgApy, f.scratch.pcgApz)
    let pAp = detChunkDot(f.scratch.pcgPx, f.scratch.pcgPy, f.scratch.pcgPz, f.scratch.pcgApx, f.scratch.pcgApy, f.scratch.pcgApz, f.scratch.pcgChunkSums, nf)
    if pAp <= T(1e-30): break
    let alpha = rzOld / pAp
    for i in 0 ..< nf:
      f.scratch.pcgVx[i] += alpha * f.scratch.pcgPx[i]
      f.scratch.pcgVy[i] += alpha * f.scratch.pcgPy[i]
      f.scratch.pcgVz[i] += alpha * f.scratch.pcgPz[i]
      f.scratch.pcgRx[i] -= alpha * f.scratch.pcgApx[i]
      f.scratch.pcgRy[i] -= alpha * f.scratch.pcgApy[i]
      f.scratch.pcgRz[i] -= alpha * f.scratch.pcgApz[i]
    let r2 = detChunkDot(f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz, f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz, f.scratch.pcgChunkSums, nf)
    if r2 <= tol2: break
    for i in 0 ..< nf:
      let d = f.scratch.rheoDiagInv[i]
      let rx = f.scratch.pcgRx[i]; let ry = f.scratch.pcgRy[i]; let rz = f.scratch.pcgRz[i]
      f.scratch.pcgZx[i] = d.xx * rx + d.xy * ry + d.xz * rz
      f.scratch.pcgZy[i] = d.xy * rx + d.yy * ry + d.yz * rz
      f.scratch.pcgZz[i] = d.xz * rx + d.yz * ry + d.zz * rz
    let rzNew = detChunkDot(f.scratch.pcgRx, f.scratch.pcgRy, f.scratch.pcgRz, f.scratch.pcgZx, f.scratch.pcgZy, f.scratch.pcgZz, f.scratch.pcgChunkSums, nf)
    let beta = rzNew / max(rzOld, T(1e-30))
    for i in 0 ..< nf:
      f.scratch.pcgPx[i] = f.scratch.pcgZx[i] + beta * f.scratch.pcgPx[i]
      f.scratch.pcgPy[i] = f.scratch.pcgZy[i] + beta * f.scratch.pcgPy[i]
      f.scratch.pcgPz[i] = f.scratch.pcgZz[i] + beta * f.scratch.pcgPz[i]
    rzOld = rzNew

  for i in 0 ..< nf:
    f.vel[i] = pbfVec3(f.scratch.pcgVx[i], f.scratch.pcgVy[i], f.scratch.pcgVz[i])
  iters

func applyMacklinGranularFriction*[T: SomeFloat](f: var PbfFluidSystem[T]; useSlab: bool) =
  if not f.cfg.granular.enabled: return
  let nf = f.pos.len
  if nf == 0: return
  let dGrain = if f.cfg.granular.grainDiameter > T(0): f.cfg.granular.grainDiameter else: f.cfg.particleSpacing
  let muS = max(T(0), f.cfg.granular.muStatic)
  let muK = max(T(0), min(f.cfg.granular.muKinetic, muS))
  let omega = if f.cfg.granular.omega > T(0): f.cfg.granular.omega else: T(0.5)
  let hasStatic = f.staticBoundaryPos.len > 0
  let ffMax = int(f.scratch.ffSlab.maxSlab); let sbMax = int(f.scratch.sbSlab.maxSlab)
  let ffHasOv = useSlab and f.scratch.ffSlab.hasOverflow
  let sbHasOv = useSlab and hasStatic and f.scratch.sbSlab.hasOverflow
  for _ in 0 ..< max(1, f.cfg.granular.iterations):
    for i in 0 ..< nf:
      let xi = if useSlab: f.scratch.predX[i] else: f.scratch.pred[i].x
      let yi = if useSlab: f.scratch.predY[i] else: f.scratch.pred[i].y
      let zi = if useSlab: f.scratch.predZ[i] else: f.scratch.pred[i].z
      let dxi0 = xi - f.pos[i].x; let dyi0 = yi - f.pos[i].y; let dzi0 = zi - f.pos[i].z
      let wI = if f.isMultiphase: f.pInvMass[i] else: f.invParticleMass
      var ax = T(0); var ay = T(0); var az = T(0)
      template accGF(jIdx: int32) =
        let j = int(jIdx)
        if j != i:
          let xj = if useSlab: f.scratch.predX[j] else: f.scratch.pred[j].x
          let yj = if useSlab: f.scratch.predY[j] else: f.scratch.pred[j].y
          let zj = if useSlab: f.scratch.predZ[j] else: f.scratch.pred[j].z
          let wJ = if f.isMultiphase: f.pInvMass[j] else: f.invParticleMass
          let r = evalMacklinGranularPair(xi - xj, yi - yj, zi - zj,
            dxi0 - (xj - f.pos[j].x), dyi0 - (yj - f.pos[j].y), dzi0 - (zj - f.pos[j].z),
            dGrain, wI, wJ, muS, muK)
          if r.hasContact: ax += r.dpIx; ay += r.dpIy; az += r.dpIz
      if useSlab:
        let cnt = int(f.scratch.ffSlab.counts[i]); let base = i * ffMax
        for k in 0 ..< min(cnt, ffMax): accGF(f.scratch.ffSlab.slab[base + k])
        if ffHasOv and cnt > ffMax:
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accGF(f.scratch.ffSlab.ovIdx[e])
      else:
        for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]): accGF(f.scratch.ffIdx[e])
      if hasStatic:
        template accGW(bIdx: int32) =
          let b = int(bIdx)
          let r = evalMacklinGranularPair(xi - f.scratch.sbPosX[b], yi - f.scratch.sbPosY[b], zi - f.scratch.sbPosZ[b],
            dxi0, dyi0, dzi0, dGrain, wI, T(0), muS, muK)
          if r.hasContact: ax += r.dpIx; ay += r.dpIy; az += r.dpIz
        if useSlab:
          let scnt = int(f.scratch.sbSlab.counts[i]); let sbase = i * sbMax
          for k in 0 ..< min(scnt, sbMax): accGW(f.scratch.sbSlab.slab[sbase + k])
          if sbHasOv and scnt > sbMax:
            for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accGW(f.scratch.sbSlab.ovIdx[e])
        else:
          for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]): accGW(f.scratch.sbIdx[e])
      if useSlab:
        f.scratch.dpX[i] = ax * omega; f.scratch.dpY[i] = ay * omega; f.scratch.dpZ[i] = az * omega
      else:
        f.scratch.dp[i] = pbfVec3(ax * omega, ay * omega, az * omega)
    if useSlab:
      for i in 0 ..< nf:
        f.scratch.predX[i] += f.scratch.dpX[i]; f.scratch.predY[i] += f.scratch.dpY[i]; f.scratch.predZ[i] += f.scratch.dpZ[i]
    else:
      for i in 0 ..< nf: f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

func stepOneSubstepSingle[T: SomeFloat](f: var PbfFluidSystem[T]; subDt: T) =
  let nf = f.pos.len
  let nIter = max(1, f.cfg.iterations)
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

    block:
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

      if f.cfg.granular.enabled:
        applyMacklinGranularFriction(f, true)

      for i in 0 ..< nf:
        let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
        let vxi = (pxi - f.pos[i].x) * invSubDt; let vyi = (pyi - f.pos[i].y) * invSubDt; let vzi = (pzi - f.pos[i].z) * invSubDt
        f.scratch.velX[i] = vxi; f.scratch.velY[i] = vyi; f.scratch.velZ[i] = vzi
        f.pos[i] = pbfVec3(pxi, pyi, pzi)
        f.vel[i] = pbfVec3(vxi, vyi, vzi)

      if f.hasActiveRheology():
        f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, true)
        for i in 0 ..< nf:
          f.scratch.velX[i] = f.vel[i].x; f.scratch.velY[i] = f.vel[i].y; f.scratch.velZ[i] = f.vel[i].z
      else:
        f.lastRheologyIters = 0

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
  block:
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

    if f.cfg.granular.enabled:
      applyMacklinGranularFriction(f, false)

    for i in 0 ..< nf:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
      f.pos[i] = f.scratch.pred[i]

    if f.hasActiveRheology():
      f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, false)
    else:
      f.lastRheologyIters = 0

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



func stepOneSubstepMultiphase[T: SomeFloat](f: var PbfFluidSystem[T]; subDt: T) =
  let nf = f.pos.len
  let nIter = max(1, f.cfg.iterations)
  let invSubDt = T(1) / subDt
  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let invRho0Ref = T(1) / f.cfg.restDensity
  let wSelf = f.kernel.wZero
  let omega = f.cfg.jacobiOmega
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let relaxEps = f.cfg.relaxationEps
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)
  let normEps = when T is float32: T(1e-6) else: T(1e-12)
  let hasStatic = f.staticBoundaryPos.len > 0
  let nP = f.phases.len
  let hasCohesion = f.cohesionMatrix.len == nP * nP and nP > 0
  var anyXsph = false
  var anyVort = false
  for p in 0 ..< nP:
    if f.phases[p].xsphViscosity > T(0): anyXsph = true
    if f.phases[p].vorticityEps > T(0): anyVort = true

  if f.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi:
    let ms = max(1'i32, f.cfg.slabMaxPerParticle)
    f.scratch.ffSlab.maxSlab = ms
    f.scratch.sbSlab.maxSlab = ms
    let invH = f.kernel.invH
    let h = f.kernel.h
    let h2 = f.kernel.h2
    let cW = f.kernel.cW
    let cGradW = f.kernel.cGradW
    let one4 = pbfSplat4(T(1))
    let zero4 = pbfSplat4(T(0))
    let four4 = pbfSplat4(T(4))
    let invH4 = pbfSplat4(invH)
    let cW4 = pbfSplat4(cW)
    let cG4 = pbfSplat4(cGradW)
    let vol04 = pbfSplat4(vol0)
    let invRho04 = pbfSplat4(invRho0Ref)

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
      h, true, f.scratch.ffSlab,
    )
    if hasStatic:
      f.staticGrid.queryFluidNeighborsSlab(
        f.scratch.predX.toOpenArray(0, nf - 1),
        f.scratch.predY.toOpenArray(0, nf - 1),
        f.scratch.predZ.toOpenArray(0, nf - 1),
        h, false, f.scratch.sbSlab,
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
      # Pass A
      for i in 0 ..< nf:
        let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
        let pxv = pbfSplat4(pxi); let pyv = pbfSplat4(pyi); let pzv = pbfSplat4(pzi)
        var phiA = pbfSplat4(T(0))
        var gxA = pbfSplat4(T(0)); var gyA = pbfSplat4(T(0)); var gzA = pbfSplat4(T(0))
        var sJA = pbfSplat4(T(0))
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
          phiA = pbfAdd4(phiA, pbfMul4(pbfMul4(cW4, pbfMul4(d2, d2)), pbfMul4(pbfAdd4(one4, pbfMul4(four4, q)), vol04)))
          let gs = pbfMul4(pbfMul4(cG4, pbfMul4(d2, d)), vol04)
          let gx = pbfMul4(rx, gs); let gy = pbfMul4(ry, gs); let gz = pbfMul4(rz, gs)
          gxA = pbfAdd4(gxA, gx); gyA = pbfAdd4(gyA, gy); gzA = pbfAdd4(gzA, gz)
          let wj = pbfSet4(f.pInvMass[j0], f.pInvMass[j1], f.pInvMass[j2], f.pInvMass[j3])
          sJA = pbfAdd4(sJA, pbfMul4(wj, pbfAdd4(pbfAdd4(pbfMul4(gx, gx), pbfMul4(gy, gy)), pbfMul4(gz, gz))))
          k += 4
        var phi = vol0 * wSelf + pbfHsum4(phiA)
        var gxI = pbfHsum4(gxA); var gyI = pbfHsum4(gyA); var gzI = pbfHsum4(gzA)
        var sumG = pbfHsum4(sJA)
        template accumF(jIdx: int32) =
          let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
          let r2 = rx * rx + ry * ry + rz * rz
          if r2 < h2:
            let r = sqrt(r2); let q = r * invH; let d = T(1) - q; let d2 = d * d
            phi += vol0 * cW * (d2 * d2) * (T(1) + T(4) * q)
            let gs = cGradW * (d2 * d) * vol0
            let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
            gxI += gx; gyI += gy; gzI += gz
            sumG += f.pInvMass[jIdx] * (gx * gx + gy * gy + gz * gz)
        while k < fCnt: accumF(f.scratch.ffSlab.slab[fBase + k]); inc k
        if ffHasOv:
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accumF(f.scratch.ffSlab.ovIdx[e])
        if hasStatic:
          let sCnt = int(f.scratch.sbSlab.counts[i])
          let sBase = i * sbMax
          var ks = 0
          var sPhi = pbfSplat4(T(0)); var sgx = pbfSplat4(T(0)); var sgy = pbfSplat4(T(0)); var sgz = pbfSplat4(T(0))
          while ks + 4 <= sCnt:
            let b0 = f.scratch.sbSlab.slab[sBase + ks]
            let b1 = f.scratch.sbSlab.slab[sBase + ks + 1]
            let b2 = f.scratch.sbSlab.slab[sBase + ks + 2]
            let b3 = f.scratch.sbSlab.slab[sBase + ks + 3]
            let rx = pbfSub4(pxv, pbfSet4(f.scratch.sbPosX[b0], f.scratch.sbPosX[b1], f.scratch.sbPosX[b2], f.scratch.sbPosX[b3]))
            let ry = pbfSub4(pyv, pbfSet4(f.scratch.sbPosY[b0], f.scratch.sbPosY[b1], f.scratch.sbPosY[b2], f.scratch.sbPosY[b3]))
            let rz = pbfSub4(pzv, pbfSet4(f.scratch.sbPosZ[b0], f.scratch.sbPosZ[b1], f.scratch.sbPosZ[b2], f.scratch.sbPosZ[b3]))
            let r = pbfSqrt4(pbfAdd4(pbfAdd4(pbfMul4(rx, rx), pbfMul4(ry, ry)), pbfMul4(rz, rz)))
            let q = pbfMul4(r, invH4)
            let d = pbfMax4(zero4, pbfSub4(one4, q))
            let d2 = pbfMul4(d, d)
            let vb = pbfMul4(pbfSet4(f.staticBoundaryPsi[b0], f.staticBoundaryPsi[b1], f.staticBoundaryPsi[b2], f.staticBoundaryPsi[b3]), invRho04)
            sPhi = pbfAdd4(sPhi, pbfMul4(pbfMul4(cW4, pbfMul4(d2, d2)), pbfMul4(pbfAdd4(one4, pbfMul4(four4, q)), vb)))
            let gs = pbfMul4(pbfMul4(cG4, pbfMul4(d2, d)), vb)
            sgx = pbfAdd4(sgx, pbfMul4(rx, gs)); sgy = pbfAdd4(sgy, pbfMul4(ry, gs)); sgz = pbfAdd4(sgz, pbfMul4(rz, gs))
            ks += 4
          phi += pbfHsum4(sPhi); gxI += pbfHsum4(sgx); gyI += pbfHsum4(sgy); gzI += pbfHsum4(sgz)
          template accumS(bIdx: int32) =
            let rx = pxi - f.scratch.sbPosX[bIdx]; let ry = pyi - f.scratch.sbPosY[bIdx]; let rz = pzi - f.scratch.sbPosZ[bIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let r = sqrt(r2); let q = r * invH; let d = T(1) - q; let d2 = d * d
              let vb = f.staticBoundaryPsi[bIdx] * invRho0Ref
              phi += vb * cW * (d2 * d2) * (T(1) + T(4) * q)
              let gs = cGradW * (d2 * d) * vb
              gxI += rx * gs; gyI += ry * gs; gzI += rz * gs
          while ks < sCnt: accumS(f.scratch.sbSlab.slab[sBase + ks]); inc ks
          if sbHasOv:
            for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accumS(f.scratch.sbSlab.ovIdx[e])
        sumG += f.pInvMass[i] * (gxI * gxI + gyI * gyI + gzI * gzI)
        f.scratch.rho[i] = phi * f.phases[int(f.phaseId[i])].restDensity
        let ci = phi - T(1)
        if ci <= T(0) and f.scratch.lam[i] >= T(0):
          f.scratch.dLam[i] = T(0)
        else:
          var dl = -omega * (ci + alphaTilde * f.scratch.lam[i]) / (sumG + alphaTilde + relaxEps)
          let nl = min(T(0), f.scratch.lam[i] + dl)
          dl = nl - f.scratch.lam[i]
          f.scratch.lam[i] = nl
          f.scratch.dLam[i] = dl

      # Pass B
      for i in 0 ..< nf:
        let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
        let pxv = pbfSplat4(pxi); let pyv = pbfSplat4(pyi); let pzv = pbfSplat4(pzi)
        let li = f.scratch.dLam[i]
        let liv = pbfSplat4(li)
        var dxA = pbfSplat4(T(0)); var dyA = pbfSplat4(T(0)); var dzA = pbfSplat4(T(0))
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
          let s = pbfMul4(pbfMul4(cG4, pbfMul4(d, pbfMul4(d, d))), pbfMul4(vol04, pbfAdd4(liv, lj)))
          dxA = pbfAdd4(dxA, pbfMul4(rx, s)); dyA = pbfAdd4(dyA, pbfMul4(ry, s)); dzA = pbfAdd4(dzA, pbfMul4(rz, s))
          k += 4
        var dpx = pbfHsum4(dxA); var dpy = pbfHsum4(dyA); var dpz = pbfHsum4(dzA)
        template accumFB(jIdx: int32) =
          let dlSum = li + f.scratch.dLam[jIdx]
          if dlSum != T(0):
            let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let d = T(1) - sqrt(r2) * invH
              let s = cGradW * (d * d * d) * vol0 * dlSum
              dpx += rx * s; dpy += ry * s; dpz += rz * s
        while k < fCnt: accumFB(f.scratch.ffSlab.slab[fBase + k]); inc k
        if ffHasOv:
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accumFB(f.scratch.ffSlab.ovIdx[e])
        if hasStatic and li != T(0):
          let sCnt = int(f.scratch.sbSlab.counts[i])
          let sBase = i * sbMax
          var ks = 0
          template accumSB(bIdx: int32) =
            let rx = pxi - f.scratch.sbPosX[bIdx]; let ry = pyi - f.scratch.sbPosY[bIdx]; let rz = pzi - f.scratch.sbPosZ[bIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let d = T(1) - sqrt(r2) * invH
              let s = cGradW * (d * d * d) * (f.staticBoundaryPsi[bIdx] * invRho0Ref) * li
              dpx += rx * s; dpy += ry * s; dpz += rz * s
          while ks < sCnt: accumSB(f.scratch.sbSlab.slab[sBase + ks]); inc ks
          if sbHasOv:
            for e in int(f.scratch.sbSlab.ovOff[i]) ..< int(f.scratch.sbSlab.ovOff[i + 1]): accumSB(f.scratch.sbSlab.ovIdx[e])
        let invMi = f.pInvMass[i]
        f.scratch.dpX[i] = dpx * invMi; f.scratch.dpY[i] = dpy * invMi; f.scratch.dpZ[i] = dpz * invMi
      for i in 0 ..< nf:
        f.scratch.predX[i] += f.scratch.dpX[i]
        f.scratch.predY[i] += f.scratch.dpY[i]
        f.scratch.predZ[i] += f.scratch.dpZ[i]

    if f.cfg.granular.enabled:
      applyMacklinGranularFriction(f, true)

    for i in 0 ..< nf:
      let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
      let vxi = (pxi - f.pos[i].x) * invSubDt; let vyi = (pyi - f.pos[i].y) * invSubDt; let vzi = (pzi - f.pos[i].z) * invSubDt
      f.scratch.velX[i] = vxi; f.scratch.velY[i] = vyi; f.scratch.velZ[i] = vzi
      f.pos[i] = pbfVec3(pxi, pyi, pzi)
      f.vel[i] = pbfVec3(vxi, vyi, vzi)

    if f.hasActiveRheology():
      f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, true)
      for i in 0 ..< nf:
        f.scratch.velX[i] = f.vel[i].x; f.scratch.velY[i] = f.vel[i].y; f.scratch.velZ[i] = f.vel[i].z
    else:
      f.lastRheologyIters = 0

    if anyXsph or anyVort or hasCohesion:
      if anyVort:
        for i in 0 ..< nf:
          let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
          let vxi = f.scratch.velX[i]; let vyi = f.scratch.velY[i]; let vzi = f.scratch.velZ[i]
          var wx = T(0); var wy = T(0); var wz = T(0)
          template accC(jIdx: int32) =
            let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
            let r2 = rx * rx + ry * ry + rz * rz
            if r2 < h2:
              let d = T(1) - sqrt(r2) * invH
              let gs = cGradW * (d * d * d) * vol0
              let gx = rx * gs; let gy = ry * gs; let gz = rz * gs
              let dvx = f.scratch.velX[jIdx] - vxi; let dvy = f.scratch.velY[jIdx] - vyi; let dvz = f.scratch.velZ[jIdx] - vzi
              wx += dvy * gz - dvz * gy; wy += dvz * gx - dvx * gz; wz += dvx * gy - dvy * gx
          let fCnt = int(f.scratch.ffSlab.counts[i]); let fBase = i * ffMax
          for k in 0 ..< fCnt: accC(f.scratch.ffSlab.slab[fBase + k])
          if ffHasOv:
            for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accC(f.scratch.ffSlab.ovIdx[e])
          f.scratch.vortX[i] = wx; f.scratch.vortY[i] = wy; f.scratch.vortZ[i] = wz
          f.scratch.vortMag[i] = sqrt(wx * wx + wy * wy + wz * wz)

      for i in 0 ..< nf:
        let pxi = f.scratch.predX[i]; let pyi = f.scratch.predY[i]; let pzi = f.scratch.predZ[i]
        let vxi = f.scratch.velX[i]; let vyi = f.scratch.velY[i]; let vzi = f.scratch.velZ[i]
        let pi = int(f.phaseId[i]); let mi = f.pMass[i]
        let phI = f.phases[pi]; let ci = phI.xsphViscosity; let veI = phI.vorticityEps
        let phiI = max(f.scratch.rho[i] / phI.restDensity, T(0.5))
        var dvx = T(0); var dvy = T(0); var dvz = T(0)
        var ex = T(0); var ey = T(0); var ez = T(0)
        template accVX(jIdx: int32) =
          let rx = pxi - f.scratch.predX[jIdx]; let ry = pyi - f.scratch.predY[jIdx]; let rz = pzi - f.scratch.predZ[jIdx]
          let r2 = rx * rx + ry * ry + rz * rz
          if r2 < h2:
            let r = sqrt(r2); let q = r * invH; let d = T(1) - q; let d2 = d * d
            let pj = int(f.phaseId[jIdx]); let mj = f.pMass[jIdx]
            if ci > T(0):
              let phJ = f.phases[pj]; let cj = phJ.xsphViscosity
              if cj > T(0):
                let cIJ = (T(2) * ci * cj) / (ci + cj)
                let phiJ = max(f.scratch.rho[jIdx] / phJ.restDensity, T(0.5))
                let w = cW * (d2 * d2) * (T(1) + T(4) * q)
                let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * vol0 / (phiI + phiJ)) * w
                dvx += (f.scratch.velX[jIdx] - vxi) * s
                dvy += (f.scratch.velY[jIdx] - vyi) * s
                dvz += (f.scratch.velZ[jIdx] - vzi) * s
            if hasCohesion and r > normEps:
              let gam = f.cohesionMatrix[pi * nP + pj]
              if gam != T(0):
                let cVal = evalCohesionC(r, h)
                if cVal != T(0):
                  let scale = -gam * mj * cVal * subDt / r
                  dvx += rx * scale; dvy += ry * scale; dvz += rz * scale
            if veI > T(0):
              let gs = cGradW * (d2 * d) * f.scratch.vortMag[jIdx] * vol0
              ex += rx * gs; ey += ry * gs; ez += rz * gs
        let fCnt = int(f.scratch.ffSlab.counts[i]); let fBase = i * ffMax
        for k in 0 ..< fCnt: accVX(f.scratch.ffSlab.slab[fBase + k])
        if ffHasOv:
          for e in int(f.scratch.ffSlab.ovOff[i]) ..< int(f.scratch.ffSlab.ovOff[i + 1]): accVX(f.scratch.ffSlab.ovIdx[e])
        var vnx = vxi + dvx; var vny = vyi + dvy; var vnz = vzi + dvz
        if veI > T(0):
          let eLen = sqrt(ex * ex + ey * ey + ez * ez)
          if eLen > vortNormEps:
            let invE = T(1) / eLen
            let nx = ex * invE; let ny = ey * invE; let nz = ez * invE
            let wx = f.scratch.vortX[i]; let wy = f.scratch.vortY[i]; let wz = f.scratch.vortZ[i]
            vnx += (ny * wz - nz * wy) * veI * subDt
            vny += (nz * wx - nx * wz) * veI * subDt
            vnz += (nx * wy - ny * wx) * veI * subDt
        f.scratch.dpX[i] = vnx; f.scratch.dpY[i] = vny; f.scratch.dpZ[i] = vnz
      for i in 0 ..< nf:
        f.vel[i] = pbfVec3(f.scratch.dpX[i], f.scratch.dpY[i], f.scratch.dpZ[i])
    else:
      for i in 0 ..< nf:
        f.vel[i] = pbfVec3(f.scratch.velX[i], f.scratch.velY[i], f.scratch.velZ[i])
    return

  # CSR multiphase fallback
  f.scratch.ffSlab.active = false
  f.scratch.sbSlab.active = false
  for i in 0 ..< nf:
    f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
    f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
    if f.cfg.enableDomainClamp:
      f.scratch.pred[i].x = clamp(f.scratch.pred[i].x, f.cfg.domainMin.x, f.cfg.domainMax.x)
      f.scratch.pred[i].y = clamp(f.scratch.pred[i].y, f.cfg.domainMin.y, f.cfg.domainMax.y)
      f.scratch.pred[i].z = clamp(f.scratch.pred[i].z, f.cfg.domainMin.z, f.cfg.domainMax.z)
  f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))
  f.fluidGrid.queryFluidNeighbors(f.scratch.pred.toOpenArray(0, nf - 1), f.scratch.pred.toOpenArray(0, nf - 1), f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
  if hasStatic:
    f.staticGrid.queryFluidNeighbors(f.scratch.pred.toOpenArray(0, nf - 1), f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)
  else:
    for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
  for i in 0 ..< nf: f.scratch.lam[i] = T(0)

  for _ in 0 ..< nIter:
    for i in 0 ..< nf:
      let pi = f.scratch.pred[i]
      var phi = vol0 * wSelf
      var gradI = zeroPbfVec3[T]()
      var sumG = T(0)
      for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
        let j = int(f.scratch.ffIdx[k])
        let rv = pi - f.scratch.pred[j]
        let r = length(rv)
        phi += vol0 * evalW(f.kernel, r)
        let g = evalGradW(f.kernel, rv, r) * vol0
        gradI = gradI + g
        sumG += f.pInvMass[j] * lengthSq(g)
      for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        let b = int(f.scratch.sbIdx[k])
        let rv = pi - f.staticBoundaryPos[b]
        let r = length(rv)
        let vb = f.staticBoundaryPsi[b] * invRho0Ref
        phi += vb * evalW(f.kernel, r)
        gradI = gradI + evalGradW(f.kernel, rv, r) * vb
      sumG += f.pInvMass[i] * lengthSq(gradI)
      f.scratch.rho[i] = phi * f.phases[int(f.phaseId[i])].restDensity
      let ci = phi - T(1)
      if ci <= T(0) and f.scratch.lam[i] >= T(0):
        f.scratch.dLam[i] = T(0)
      else:
        var dl = -omega * (ci + alphaTilde * f.scratch.lam[i]) / (sumG + alphaTilde + relaxEps)
        let nl = min(T(0), f.scratch.lam[i] + dl)
        dl = nl - f.scratch.lam[i]
        f.scratch.lam[i] = nl
        f.scratch.dLam[i] = dl
    for i in 0 ..< nf:
      let pi = f.scratch.pred[i]; let li = f.scratch.dLam[i]
      var dpi = zeroPbfVec3[T]()
      for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
        let j = int(f.scratch.ffIdx[k])
        let rv = pi - f.scratch.pred[j]
        dpi = dpi + evalGradW(f.kernel, rv, length(rv)) * (vol0 * (li + f.scratch.dLam[j]))
      if li != T(0):
        for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
          let b = int(f.scratch.sbIdx[k])
          let rv = pi - f.staticBoundaryPos[b]
          dpi = dpi + evalGradW(f.kernel, rv, length(rv)) * (li * f.staticBoundaryPsi[b] * invRho0Ref)
      f.scratch.dp[i] = dpi * f.pInvMass[i]
    for i in 0 ..< nf: f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

  if f.cfg.granular.enabled:
    applyMacklinGranularFriction(f, false)

  for i in 0 ..< nf:
    f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt
    f.pos[i] = f.scratch.pred[i]

  if f.hasActiveRheology():
    f.lastRheologyIters = applyRheologyImplicitPcg(f, subDt, false)
  else:
    f.lastRheologyIters = 0

  if anyXsph or anyVort or hasCohesion:
    if anyVort:
      for i in 0 ..< nf:
        let pi = f.scratch.pred[i]; let vi = f.vel[i]
        var w = zeroPbfVec3[T]()
        for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          let j = int(f.scratch.ffIdx[k])
          let rv = pi - f.scratch.pred[j]
          w = w + cross(f.vel[j] - vi, evalGradW(f.kernel, rv, length(rv)) * vol0)
        f.scratch.vort[i] = w; f.scratch.vortMag[i] = length(w)
    for i in 0 ..< nf:
      let xi = f.scratch.pred[i]; let vi = f.vel[i]
      let pi = int(f.phaseId[i]); let mi = f.pMass[i]
      let phI = f.phases[pi]; let ci = phI.xsphViscosity; let veI = phI.vorticityEps
      let phiI = max(f.scratch.rho[i] / phI.restDensity, T(0.5))
      var dv = zeroPbfVec3[T](); var eta = zeroPbfVec3[T]()
      for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
        let j = int(f.scratch.ffIdx[k])
        let rv = xi - f.scratch.pred[j]
        let r = length(rv)
        if r < f.kernel.h:
          let pj = int(f.phaseId[j]); let mj = f.pMass[j]
          if ci > T(0):
            let phJ = f.phases[pj]; let cj = phJ.xsphViscosity
            if cj > T(0):
              let cIJ = (T(2) * ci * cj) / (ci + cj)
              let phiJ = max(f.scratch.rho[j] / phJ.restDensity, T(0.5))
              let s = cIJ * (T(2) * mj / (mi + mj)) * (T(2) * vol0 / (phiI + phiJ)) * evalW(f.kernel, r)
              dv = dv + (f.vel[j] - vi) * s
          if hasCohesion and r > normEps:
            let gam = f.cohesionMatrix[pi * nP + pj]
            if gam != T(0):
              let cVal = evalCohesionC(r, f.kernel.h)
              if cVal != T(0):
                dv = dv + rv * (-gam * mj * cVal * subDt / r)
          if veI > T(0):
            eta = eta + evalGradW(f.kernel, rv, r) * (f.scratch.vortMag[j] * vol0)
      var vNew = vi + dv
      if veI > T(0):
        let eLen = length(eta)
        if eLen > vortNormEps:
          vNew = vNew + cross(eta * (T(1) / eLen), f.scratch.vort[i]) * (veI * subDt)
      f.scratch.dp[i] = vNew
    for i in 0 ..< nf: f.vel[i] = f.scratch.dp[i]
  for i in 0 ..< nf: f.pos[i] = f.scratch.pred[i]

func step*[T: SomeFloat](f: var PbfFluidSystem[T]; dt: T) =
  let nf = f.pos.len
  if nf == 0 or dt <= T(0):
    f.lastSubsteps = 0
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

  if f.cfg.enableCfl and f.cfg.cflMode == pcmMidFrame:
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
      if f.isMultiphase: stepOneSubstepMultiphase(f, subDt)
      else: stepOneSubstepSingle(f, subDt)
      tRem -= subDt
      inc steps
    f.lastSubsteps = steps
  else:
    let nSub = if f.cfg.enableCfl: computeCflSubsteps(f, dt) else: max(1, f.cfg.substeps)
    let subDt = dt / T(nSub)
    for _ in 0 ..< nSub:
      if f.isMultiphase: stepOneSubstepMultiphase(f, subDt)
      else: stepOneSubstepSingle(f, subDt)
    f.lastSubsteps = nSub

func fluidPressureAt*[T: SomeFloat](f: PbfFluidSystem[T]; i: int; subDt: T): T {.inline.} =
  if i < 0 or i >= f.scratch.lam.len or subDt <= T(0):
    return T(0)
  let sp = f.cfg.particleSpacing
  -f.scratch.lam[i] / (sp * sp * sp * subDt * subDt)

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
  if f.isMultiphase and f.phaseId.len == f.pos.len:
    for i in 0 ..< f.pos.len:
      hashFloat(h, f.pos[i].x)
      hashFloat(h, f.pos[i].y)
      hashFloat(h, f.pos[i].z)
      hashFloat(h, f.vel[i].x)
      hashFloat(h, f.vel[i].y)
      hashFloat(h, f.vel[i].z)
      mixBytes(h, uint64(f.phaseId[i]), 8)
  else:
    for i in 0 ..< f.pos.len:
      hashFloat(h, f.pos[i].x)
      hashFloat(h, f.pos[i].y)
      hashFloat(h, f.pos[i].z)
      hashFloat(h, f.vel[i].x)
      hashFloat(h, f.vel[i].y)
      hashFloat(h, f.vel[i].z)
  h


# ============================================================================
# Slice 20 (v1.5.0): Implicit Cleary-Monaghan Delta-T PCG + Voller-Prakash Latent Heat
# ============================================================================

type
  PbfThermalPhaseDef*[T: SomeFloat] = object
    conductivity*: T       ## Thermal conductivity k (W/(m*K))
    specificHeat*: T       ## Specific heat c_p (J/(kg*K))
    latentHeat*: T         ## Specific latent heat L (J/kg), 0 = sensible only
    tSolidus*: T           ## Solidus temperature T_s (K)
    tLiquidus*: T          ## Liquidus temperature T_l (K)

  PbfThermalState*[T: SomeFloat] = object
    temp*: seq[T]          ## Particle temperatures T_i (K)
    enthalpy*: seq[T]      ## Particle specific enthalpies H_i (J/kg)
    liquidFrac*: seq[T]    ## Particle liquid fractions f_l in [0, 1]
    dT*, r*, z*, p*, ap*, invDiag*, cEff*, hOld*, tBase*: seq[T]

func defaultPbfThermalPhase*[T: SomeFloat](): PbfThermalPhaseDef[T] =
  PbfThermalPhaseDef[T](
    conductivity: T(0.6),
    specificHeat: T(4184.0),
    latentHeat: T(0),
    tSolidus: T(272.0),
    tLiquidus: T(274.0),
  )

func pbfEnthalpyFromTemp*[T: SomeFloat](tp: PbfThermalPhaseDef[T]; temp: T): T {.inline.} =
  let cp = max(tp.specificHeat, T(1e-12))
  if tp.latentHeat <= T(0) or tp.tLiquidus <= tp.tSolidus:
    return cp * temp
  let fl = clamp((temp - tp.tSolidus) / (tp.tLiquidus - tp.tSolidus), T(0), T(1))
  cp * temp + tp.latentHeat * fl

func pbfEvalEnthalpy*[T: SomeFloat](
  tp: PbfThermalPhaseDef[T]; H: T
): tuple[temp, liquidFrac, cEff: T] {.inline.} =
  let cp = max(tp.specificHeat, T(1e-12))
  if tp.latentHeat <= T(0) or tp.tLiquidus <= tp.tSolidus:
    return (H / cp, T(1), cp)
  let hS = cp * tp.tSolidus
  let hL = cp * tp.tLiquidus + tp.latentHeat
  if H <= hS: (H / cp, T(0), cp)
  elif H >= hL: ((H - tp.latentHeat) / cp, T(1), cp)
  else:
    let dT = tp.tLiquidus - tp.tSolidus
    let fl = (H - hS) / (hL - hS)
    (tp.tSolidus + fl * dT, fl, cp + tp.latentHeat / dT)

proc initPbfThermalState*[T: SomeFloat](
  f: PbfFluidSystem[T]; tp: PbfThermalPhaseDef[T]; initTemp: T
): PbfThermalState[T] =
  let n = f.pos.len
  result.temp = newSeq[T](n)
  result.enthalpy = newSeq[T](n)
  result.liquidFrac = newSeq[T](n)
  let h0 = pbfEnthalpyFromTemp(tp, initTemp)
  let st = pbfEvalEnthalpy(tp, h0)
  for i in 0 ..< n:
    result.temp[i] = st.temp
    result.enthalpy[i] = h0
    result.liquidFrac[i] = st.liquidFrac

proc applyPbfThermalImplicitPcg*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  ts: var PbfThermalState[T];
  tp: PbfThermalPhaseDef[T];
  dt: T;
  maxIters = 60;
  tol = T(1e-9);
  maxLatentIters = 8;
): int =
  ## Unconditionally-stable implicit Cleary-Monaghan (1999) heat conduction in Delta-T
  ## increment form + Voller-Prakash (1987) conservative Newton-Picard latent-heat loop.
  ## Preserves the Discrete Maximum Principle (M-matrix) and exact total enthalpy.
  let n = f.pos.len
  if n == 0 or dt <= T(0) or tp.conductivity <= T(0): return 0
  let h = f.kernel.h
  let epsH2 = T(0.01) * h * h
  let rho0 = f.cfg.restDensity
  let sp = f.cfg.particleSpacing; let m0 = rho0 * sp * sp * sp

  # Build fluid neighbor list on current positions
  if f.fluidGrid.tableSize < n * 2:
    f.fluidGrid = initFluidHashGrid[T](h, n)
  f.fluidGrid.rebuildFluidGrid(f.pos.toOpenArray(0, n - 1))
  f.fluidGrid.queryFluidNeighbors(f.pos.toOpenArray(0, n - 1), f.pos.toOpenArray(0, n - 1), h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
  if f.scratch.rho.len < n: f.scratch.rho.setLen(n)
  for i in 0 ..< n:
    var r = m0 * f.kernel.wZero
    for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[k])
      if j == i: continue
      let d = f.pos[i] - f.pos[j]
      let r2 = d.x * d.x + d.y * d.y + d.z * d.z
      if r2 < f.kernel.h2: r += m0 * evalW(f.kernel, sqrt(r2))
    f.scratch.rho[i] = max(r, rho0 * T(0.5))

  if ts.dT.len < n:
    ts.dT.setLen(n); ts.r.setLen(n); ts.z.setLen(n); ts.p.setLen(n)
    ts.ap.setLen(n); ts.invDiag.setLen(n); ts.cEff.setLen(n)
    ts.hOld.setLen(n); ts.tBase.setLen(n)
  for i in 0 ..< n:
    ts.hOld[i] = ts.enthalpy[i]
    ts.tBase[i] = ts.temp[i]

  let hasLatent = tp.latentHeat > T(0) and tp.tLiquidus > tp.tSolidus
  let nOuter = if hasLatent: max(1, maxLatentIters) else: 1
  var totalIters = 0

  for outer in 0 ..< nOuter:
    var bNorm2 = T(0)
    for i in 0 ..< n:
      let st = pbfEvalEnthalpy(tp, ts.enthalpy[i])
      ts.cEff[i] = st.cEff
      let rhoI = f.scratch.rho[i]
      var diag = m0 * st.cEff
      var rhs = m0 * (ts.hOld[i] - ts.enthalpy[i])
      for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
        let j = int(f.scratch.ffIdx[k])
        if j == i: continue
        let d = f.pos[i] - f.pos[j]
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z
        if r2 <= T(1e-20) or r2 >= f.kernel.h2: continue
        let rLen = sqrt(r2)
        let gW = evalGradW(f.kernel, d, rLen)
        let rDotG = d.x * gW.x + d.y * gW.y + d.z * gW.z
        if rDotG >= T(0): continue
        let gIJ = (m0 * m0) / (rhoI * f.scratch.rho[j]) * (T(2) * tp.conductivity) * (-rDotG) / (r2 + epsH2)
        diag += dt * gIJ
        rhs += dt * gIJ * (ts.temp[j] - ts.temp[i])
      ts.invDiag[i] = if diag > T(1e-24): T(1) / diag else: T(0)
      ts.dT[i] = T(0)
      ts.r[i] = rhs
      ts.z[i] = rhs * ts.invDiag[i]
      ts.p[i] = ts.z[i]
      bNorm2 += rhs * rhs

    let tol2 = tol * tol * max(bNorm2, T(1e-24))
    var rzOld = T(0)
    for i in 0 ..< n: rzOld += ts.r[i] * ts.z[i]
    for it in 0 ..< maxIters:
      var r2Sum = T(0)
      for i in 0 ..< n: r2Sum += ts.r[i] * ts.r[i]
      if r2Sum <= tol2 or rzOld <= T(1e-36): break
      inc totalIters
      var pAp = T(0)
      for i in 0 ..< n:
        let rhoI = f.scratch.rho[i]
        let pi = ts.p[i]
        var ax = m0 * ts.cEff[i] * pi
        for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          let j = int(f.scratch.ffIdx[k])
          if j == i: continue
          let d = f.pos[i] - f.pos[j]
          let r2 = d.x * d.x + d.y * d.y + d.z * d.z
          if r2 <= T(1e-20) or r2 >= f.kernel.h2: continue
          let rLen = sqrt(r2)
          let gW = evalGradW(f.kernel, d, rLen)
          let rDotG = d.x * gW.x + d.y * gW.y + d.z * gW.z
          if rDotG >= T(0): continue
          let gIJ = (m0 * m0) / (rhoI * f.scratch.rho[j]) * (T(2) * tp.conductivity) * (-rDotG) / (r2 + epsH2)
          ax += dt * gIJ * (pi - ts.p[j])
        ts.ap[i] = ax
        pAp += pi * ax
      if pAp <= T(1e-36): break
      let alpha = rzOld / pAp
      var rzNew = T(0)
      for i in 0 ..< n:
        ts.dT[i] += alpha * ts.p[i]
        ts.r[i] -= alpha * ts.ap[i]
        ts.z[i] = ts.r[i] * ts.invDiag[i]
        rzNew += ts.r[i] * ts.z[i]
      let beta = rzNew / rzOld
      for i in 0 ..< n: ts.p[i] = ts.z[i] + beta * ts.p[i]
      rzOld = rzNew

    var maxStep = T(0)
    for i in 0 ..< n:
      ts.tBase[i] = ts.temp[i] + ts.dT[i]
      maxStep = max(maxStep, abs(ts.dT[i]))
    # Exact conservative enthalpy flux update
    for i in 0 ..< n:
      let rhoI = f.scratch.rho[i]
      var flux = T(0)
      for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
        let j = int(f.scratch.ffIdx[k])
        if j == i: continue
        let d = f.pos[i] - f.pos[j]
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z
        if r2 <= T(1e-20) or r2 >= f.kernel.h2: continue
        let rLen = sqrt(r2)
        let gW = evalGradW(f.kernel, d, rLen)
        let rDotG = d.x * gW.x + d.y * gW.y + d.z * gW.z
        if rDotG >= T(0): continue
        let gIJ = (m0 * m0) / (rhoI * f.scratch.rho[j]) * (T(2) * tp.conductivity) * (-rDotG) / (r2 + epsH2)
        flux += dt * gIJ * (ts.tBase[j] - ts.tBase[i])
      ts.enthalpy[i] = ts.hOld[i] + flux / m0
      let st = pbfEvalEnthalpy(tp, ts.enthalpy[i])
      ts.temp[i] = st.temp
      ts.liquidFrac[i] = st.liquidFrac
    if (not hasLatent) or maxStep <= T(1e-6): break
  totalIters

# ============================================================================
# v1.6.0: Thermal Buoyancy (Boussinesq + Symmetric Non-Boussinesq Expansion),
#         Conservative CSS Marangoni & Free-Surface Thermal BCs (Robin/Rad/Flux)
# ============================================================================

type
  PbfBuoyancyKind* = enum
    pbkNone
    pbkBoussinesq
    pbkThermalExpansion

  PbfBuoyancyDef*[T: SomeFloat] = object
    kind*: PbfBuoyancyKind
    beta*: T
    tRef*: T
    minDensityScale*: T
    maxDensityScale*: T

  PbfMarangoniDef*[T: SomeFloat] = object
    enabled*: bool
    sigmaT*: T
    tRef*: T
    deltaXi*: T
    surfaceGradMin*: T

  PbfThermalSurfaceBcDef*[T: SomeFloat] = object
    enabled*: bool
    hConv*: T
    emissivity*: T
    tAmbient*: T
    surfaceHeatFlux*: T
    stefanBoltzmann*: T
    deltaXi*: T
    surfaceGradMin*: T

  PbfSymMat3*[T: SomeFloat] = object
    xx*, xy*, xz*, yy*, yz*, zz*: T

  PbfSurfaceState*[T: SomeFloat] = object
    grad1*: seq[PbfVec3[T]]
    delta*: seq[T]
    marPi*: seq[PbfSymMat3[T]]
    thermVol0*: seq[T]

func defaultPbfBuoyancy*[T: SomeFloat](): PbfBuoyancyDef[T] =
  PbfBuoyancyDef[T](kind: pbkNone, beta: T(0), tRef: T(293.15), minDensityScale: T(0.5), maxDensityScale: T(2.0))

func defaultPbfMarangoni*[T: SomeFloat](): PbfMarangoniDef[T] =
  PbfMarangoniDef[T](enabled: false, sigmaT: T(0), tRef: T(293.15), deltaXi: T(1.0), surfaceGradMin: T(0.05))

func defaultPbfThermalSurfaceBc*[T: SomeFloat](): PbfThermalSurfaceBcDef[T] =
  PbfThermalSurfaceBcDef[T](
    enabled: false, hConv: T(0), emissivity: T(0), tAmbient: T(293.15),
    surfaceHeatFlux: T(0), stefanBoltzmann: T(5.670374419e-8),
    deltaXi: T(1.0), surfaceGradMin: T(0.05),
  )

proc initPbfSurfaceState*[T: SomeFloat](n: int): PbfSurfaceState[T] =
  PbfSurfaceState[T](
    grad1: newSeq[PbfVec3[T]](n),
    delta: newSeq[T](n),
    marPi: newSeq[PbfSymMat3[T]](n),
    thermVol0: newSeq[T](n),
  )

func mulPbfSymMat3[T: SomeFloat](m: PbfSymMat3[T]; v: PbfVec3[T]): PbfVec3[T] {.inline.} =
  pbfVec3(
    m.xx * v.x + m.xy * v.y + m.xz * v.z,
    m.xy * v.x + m.yy * v.y + m.yz * v.z,
    m.xz * v.x + m.yz * v.y + m.zz * v.z,
  )

proc applyPbfBoussinesqBuoyancy*[T: SomeFloat](
  f: var PbfFluidSystem[T]; ts: PbfThermalState[T]; buoy: PbfBuoyancyDef[T]; dt: T
) =
  ## Applies Boussinesq buoyancy velocity impulse a_b * dt = -beta * (T - tRef) * gravity * dt.
  if buoy.kind != pbkBoussinesq or buoy.beta == T(0): return
  let n = f.pos.len
  for i in 0 ..< n:
    let s = -buoy.beta * (ts.temp[i] - buoy.tRef) * dt
    f.vel[i] = f.vel[i] + f.cfg.gravity * s

proc applyPbfThermalExpansionIter*[T: SomeFloat](
  f: var PbfFluidSystem[T]; ts: PbfThermalState[T]; surf: var PbfSurfaceState[T];
  buoy: PbfBuoyancyDef[T]; alphaTilde: T = T(0)
) =
  ## Runs one symmetric volume-fraction XPBD-PBF iteration with thermally expanded rest volumes
  ## V_{0,i}(T_i) = V_{0,ref} * clamp(1 + beta*(T_i - tRef), minScale, maxScale) and geometric V_b.
  ## Exact pairwise linear and angular momentum conservation for non-uniform T_i != T_j.
  let n = f.pos.len
  if n == 0 or buoy.kind != pbkThermalExpansion: return
  if surf.thermVol0.len < n: surf.thermVol0.setLen(n)
  let sp = f.cfg.particleSpacing
  let vol0Ref = sp * sp * sp
  let invM = f.invParticleMass
  let invRho0Ref = T(1) / f.cfg.restDensity
  let lo = if buoy.minDensityScale > T(0): buoy.minDensityScale else: T(0.5)
  let hi = max(lo, if buoy.maxDensityScale > T(0): buoy.maxDensityScale else: T(2.0))
  for i in 0 ..< n:
    let sc = clamp(T(1) + buoy.beta * (ts.temp[i] - buoy.tRef), lo, hi)
    surf.thermVol0[i] = vol0Ref * sc

  if f.scratch.ffOff.len < n + 1: f.reserveFluidScratch(n, max(16, f.staticBoundaryPos.len))
  f.fluidGrid.rebuildFluidGrid(f.pos)
  f.fluidGrid.queryFluidNeighbors(f.pos, f.pos, f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
  let hasStatic = f.staticBoundaryPos.len > 0
  if hasStatic:
    if f.staticGridDirty: f.staticGrid.rebuildFluidGrid(f.staticBoundaryPos); f.staticGridDirty = false
    f.staticGrid.queryFluidNeighbors(f.pos, f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)

  # Pass A
  for i in 0 ..< n:
    let pi = f.pos[i]
    var phi = surf.thermVol0[i] * f.kernel.wZero
    var gI = zeroPbfVec3[T]()
    var sumG = T(0)
    for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[e])
      if j == i: continue
      let d = pi - f.pos[j]
      let r2 = d.x * d.x + d.y * d.y + d.z * d.z
      if r2 < f.kernel.h2:
        let r = sqrt(r2)
        let v0j = surf.thermVol0[j]
        phi += v0j * evalW(f.kernel, r)
        let g = evalGradW(f.kernel, d, r) * v0j
        gI = gI + g
        sumG += invM * (g.x * g.x + g.y * g.y + g.z * g.z)
    if hasStatic:
      for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        let b = int(f.scratch.sbIdx[e])
        let d = pi - f.staticBoundaryPos[b]
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z
        if r2 < f.kernel.h2:
          let r = sqrt(r2)
          let vb = f.staticBoundaryPsi[b] * invRho0Ref
          phi += vb * evalW(f.kernel, r)
          gI = gI + evalGradW(f.kernel, d, r) * vb
    sumG += invM * (gI.x * gI.x + gI.y * gI.y + gI.z * gI.z)
    let ci = phi - T(1)
    if ci <= T(0):
      f.scratch.dLam[i] = T(0)
    else:
      f.scratch.dLam[i] = -ci / (sumG + alphaTilde + f.cfg.relaxationEps)

  # Pass B (symmetric)
  let omega = f.cfg.jacobiOmega
  for i in 0 ..< n:
    let pi = f.pos[i]
    let dli = f.scratch.dLam[i]
    let v0i = surf.thermVol0[i]
    var dp = zeroPbfVec3[T]()
    for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[e])
      if j == i: continue
      let symW = dli * surf.thermVol0[j] + f.scratch.dLam[j] * v0i
      if symW != T(0):
        let d = pi - f.pos[j]
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z
        if r2 < f.kernel.h2:
          dp = dp + evalGradW(f.kernel, d, sqrt(r2)) * symW
    if hasStatic and dli != T(0):
      for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        let b = int(f.scratch.sbIdx[e])
        let d = pi - f.staticBoundaryPos[b]
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z
        if r2 < f.kernel.h2:
          dp = dp + evalGradW(f.kernel, d, sqrt(r2)) * (f.staticBoundaryPsi[b] * invRho0Ref * dli)
    f.scratch.dp[i] = dp * (omega * invM)
  for i in 0 ..< n:
    f.pos[i] = f.pos[i] + f.scratch.dp[i]

proc computePbfSurfaceUnityGrad*[T: SomeFloat](
  f: var PbfFluidSystem[T]; surf: var PbfSurfaceState[T];
  xi1: T = T(1.0); gradMin: T = T(0.05)
) =
  ## Computes boundary-masked surface unity gradient grad1_i and delta_i = 2*|grad1_i|/xi1.
  let n = f.pos.len
  if n == 0: return
  if surf.grad1.len < n: surf.grad1.setLen(n)
  if surf.delta.len < n: surf.delta.setLen(n)
  let sp = f.cfg.particleSpacing
  let vol0 = sp * sp * sp
  let invRho0Ref = T(1) / f.cfg.restDensity
  if f.scratch.ffOff.len < n + 1: f.reserveFluidScratch(n, max(16, f.staticBoundaryPos.len))
  f.fluidGrid.rebuildFluidGrid(f.pos)
  f.fluidGrid.queryFluidNeighbors(f.pos, f.pos, f.kernel.h, true, f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx)
  let hasStatic = f.staticBoundaryPos.len > 0
  if hasStatic:
    if f.staticGridDirty: f.staticGrid.rebuildFluidGrid(f.staticBoundaryPos); f.staticGridDirty = false
    f.staticGrid.queryFluidNeighbors(f.pos, f.staticBoundaryPos, f.kernel.h, false, f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx)

  for i in 0 ..< n:
    let pi = f.pos[i]
    var g1 = zeroPbfVec3[T]()
    var rSum = f.particleMass * f.kernel.wZero
    for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[e])
      if j == i: continue
      let d = pi - f.pos[j]
      let r2 = d.x * d.x + d.y * d.y + d.z * d.z
      if r2 < f.kernel.h2 and r2 > T(1e-24):
        let r = sqrt(r2)
        rSum += f.particleMass * evalW(f.kernel, r)
        g1 = g1 + evalGradW(f.kernel, d, r) * vol0
    if hasStatic:
      for e in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
        let b = int(f.scratch.sbIdx[e])
        let d = pi - f.staticBoundaryPos[b]
        let r2 = d.x * d.x + d.y * d.y + d.z * d.z
        if r2 < f.kernel.h2 and r2 > T(1e-24):
          let r = sqrt(r2)
          rSum += f.staticBoundaryPsi[b] * evalW(f.kernel, r)
          g1 = g1 + evalGradW(f.kernel, d, r) * (f.staticBoundaryPsi[b] * invRho0Ref)
    f.scratch.rho[i] = max(rSum, T(0.25) * f.cfg.restDensity)
    surf.grad1[i] = g1
    let gLen = sqrt(g1.x * g1.x + g1.y * g1.y + g1.z * g1.z)
    surf.delta[i] = if gLen * f.kernel.h >= gradMin: (T(2) * gLen) / max(xi1, T(1e-12)) else: T(0)

proc applyPbfMarangoniCss*[T: SomeFloat](
  f: var PbfFluidSystem[T]; ts: PbfThermalState[T]; surf: var PbfSurfaceState[T];
  mar: PbfMarangoniDef[T]; dt: T
) =
  ## Applies pairwise-antisymmetric Conservative CSS Marangoni velocity impulses.
  let n = f.pos.len
  if n == 0 or not mar.enabled or mar.sigmaT == T(0) or dt <= T(0): return
  if surf.marPi.len < n: surf.marPi.setLen(n)
  let xi1 = if mar.deltaXi > T(0): mar.deltaXi else: T(1.0)
  let gMin = if mar.surfaceGradMin > T(0): mar.surfaceGradMin else: T(0.05)
  for i in 0 ..< n:
    let g1 = surf.grad1[i]
    let gLen = sqrt(g1.x * g1.x + g1.y * g1.y + g1.z * g1.z)
    let dSig = mar.sigmaT * (ts.temp[i] - mar.tRef)
    if gLen * f.kernel.h < gMin or gLen <= T(1e-24) or dSig == T(0):
      surf.marPi[i] = PbfSymMat3[T]()
    else:
      let invG = T(1) / gLen
      let nx = -g1.x * invG; let ny = -g1.y * invG; let nz = -g1.z * invG
      let s = dSig * ((T(2) * gLen) / xi1)
      surf.marPi[i] = PbfSymMat3[T](
        xx: s * (T(1) - nx * nx), xy: -s * nx * ny, xz: -s * nx * nz,
        yy: s * (T(1) - ny * ny), yz: -s * ny * nz, zz: s * (T(1) - nz * nz),
      )
  let m0 = f.particleMass
  for i in 0 ..< n:
    let pi = f.pos[i]
    let invRhoI2 = T(1) / (f.scratch.rho[i] * f.scratch.rho[i])
    var acc = zeroPbfVec3[T]()
    for e in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
      let j = int(f.scratch.ffIdx[e])
      if j == i: continue
      let d = pi - f.pos[j]
      let r2 = d.x * d.x + d.y * d.y + d.z * d.z
      if r2 < f.kernel.h2 and r2 > T(1e-24):
        let gw = evalGradW(f.kernel, d, sqrt(r2))
        let invRhoJ2 = T(1) / (f.scratch.rho[j] * f.scratch.rho[j])
        acc = acc + (mulPbfSymMat3(surf.marPi[i], gw) * invRhoI2 + mulPbfSymMat3(surf.marPi[j], gw) * invRhoJ2) * m0
    f.vel[i] = f.vel[i] + acc * dt

proc applyPbfThermalSurfaceBcStep*[T: SomeFloat](
  f: var PbfFluidSystem[T]; ts: var PbfThermalState[T]; tp: PbfThermalPhaseDef[T];
  surf: PbfSurfaceState[T]; sbc: PbfThermalSurfaceBcDef[T]; dt: T
): int =
  ## Implicit Newton-Picard step for lumped/surface Robin + Stefan-Boltzmann + flux thermal BCs
  ## with exact conservative enthalpy commit. Returns max Newton iterations used.
  let n = f.pos.len
  if n == 0 or not sbc.enabled or dt <= T(0): return 0
  let m0 = f.particleMass
  let vol0 = f.cfg.particleSpacing * f.cfg.particleSpacing * f.cfg.particleSpacing
  let eps = clamp(sbc.emissivity, T(0), T(1))
  let taSafe = max(sbc.tAmbient, T(0))
  let ta4 = taSafe * taSafe * taSafe * taSafe
  let rTol = when T is float32: T(1e-5) else: T(1e-10)
  var maxIt = 0
  for i in 0 ..< n:
    let di = surf.delta[i]
    if di <= T(0): continue
    let h0 = ts.enthalpy[i]
    var tStar = ts.temp[i]
    let dtVd = dt * vol0 * di
    var it = 0
    while it < 16:
      inc it
      let hStar = pbfEnthalpyFromTemp(tp, tStar)
      let cEff = pbfEvalEnthalpy(tp, hStar).cEff
      let tSafe = max(tStar, T(0))
      let t2 = tSafe * tSafe
      let qSurf = sbc.surfaceHeatFlux + sbc.hConv * (sbc.tAmbient - tStar) + eps * sbc.stefanBoltzmann * (ta4 - t2 * t2)
      let dqNeg = sbc.hConv + T(4) * eps * sbc.stefanBoltzmann * t2 * tSafe
      let dti = (-m0 * (hStar - h0) + dtVd * qSurf) / max(m0 * cEff + dtVd * dqNeg, T(1e-30))
      tStar += dti
      if abs(dti) <= rTol * max(abs(tStar), T(1)):
        break
    if it > maxIt: maxIt = it
    let tSafe = max(tStar, T(0))
    let t2 = tSafe * tSafe
    let qFinal = sbc.surfaceHeatFlux + sbc.hConv * (sbc.tAmbient - tStar) + eps * sbc.stefanBoltzmann * (ta4 - t2 * t2)
    ts.enthalpy[i] = h0 + (dtVd * qFinal) / m0
    let st = pbfEvalEnthalpy(tp, ts.enthalpy[i])
    ts.temp[i] = st.temp
    ts.liquidFrac[i] = st.liquidFrac
  maxIt

# ============================================================================
# Interfacial Hu-Adams CSS, Darcy-Brinkman Arrest & Multi-Physics CFL (v1.7.0)
# ============================================================================

type
  PbfInterfacialPairDef*[T: SomeFloat] = object
    sigma0*, sigmaT*, tRef*: T

  PbfQuat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  PbfDarcyKind* = enum
    pdkNone
    pdkMushyCarmanKozeny
    pdkConstantPorous
    pdkAnisotropicPorous

  PbfDarcyDef*[T: SomeFloat] = object
    kind*: PbfDarcyKind
    mushyCoeff*, mushyEps*, permeability*, forchheimer*: T
    permPrincipal*: PbfVec3[T]
    permOrientation*: PbfQuat[T]

  PbfMultiPhysicsCflDef*[T: SomeFloat] = object
    enableCapillary*, enableMarangoni*, enableBuoyancy*: bool
    cCap*: T

func defaultPbfInterfacialPair*[T: SomeFloat](): PbfInterfacialPairDef[T] =
  PbfInterfacialPairDef[T](sigma0: T(0), sigmaT: T(0), tRef: T(293.15))

func defaultPbfDarcy*[T: SomeFloat](): PbfDarcyDef[T] =
  PbfDarcyDef[T](
    kind: pdkNone, mushyCoeff: T(1.6e6), mushyEps: T(1e-3), permeability: T(1e-6), forchheimer: T(0),
    permPrincipal: pbfVec3(T(1e-6), T(1e-6), T(1e-6)),
    permOrientation: PbfQuat[T](x: T(0), y: T(0), z: T(0), w: T(1)),
  )

func defaultPbfMultiPhysicsCfl*[T: SomeFloat](): PbfMultiPhysicsCflDef[T] =
  PbfMultiPhysicsCflDef[T](enableCapillary: false, enableMarangoni: false, enableBuoyancy: false, cCap: T(0.25))

proc applyPbfInterfacialCss*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  phaseId: openArray[uint16];
  pMass: openArray[T];
  phaseRho0: openArray[T];
  pairMatrix: openArray[PbfInterfacialPairDef[T]];
  temp: openArray[T];
  dt: T;
  xi1: T = T(1.0);
  gMin: T = T(0.05);
) =
  ## Density-ratio-invariant Hu-Adams volume-weighted multi-phase interfacial CSS
  ## F_i = sum_j (V_i^2 Pi_i + V_j^2 Pi_j) gradW_ij with exact linear momentum conservation.
  let nf = f.pos.len
  let nP = phaseRho0.len
  if nf == 0 or nP < 2 or dt <= T(0) or pairMatrix.len != nP * nP:
    return
  let h = f.kernel.h
  let h2 = f.kernel.h2
  var vol = newSeq[T](nf)
  for i in 0 ..< nf:
    let rho0i = phaseRho0[int(phaseId[i])]
    let rhoi = if i < f.scratch.rho.len and f.scratch.rho[i] > T(0): max(f.scratch.rho[i], T(0.25) * rho0i) else: rho0i
    vol[i] = pMass[i] / rhoi
  var piArr = newSeq[PbfSymMat3[T]](nf)
  let xiSafe = if xi1 > T(0): xi1 else: T(1.0)
  for i in 0 ..< nf:
    let phaseI = int(phaseId[i])
    var pi = PbfSymMat3[T]()
    for beta in 0 ..< nP:
      if beta == phaseI: continue
      let pair = pairMatrix[phaseI * nP + beta]
      if pair.sigma0 == T(0) and pair.sigmaT == T(0): continue
      var g = zeroPbfVec3[T]()
      for j in 0 ..< nf:
        if j != i and int(phaseId[j]) == beta:
          let rv = f.pos[i] - f.pos[j]
          let r2 = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
          if r2 < h2 and r2 > T(1e-24):
            g = g + evalGradW(f.kernel, rv, sqrt(r2)) * vol[j]
      let gLen = length(g)
      if gLen * h >= gMin and gLen > T(1e-24):
        let sig = max(T(0), pair.sigma0 + pair.sigmaT * (temp[i] - pair.tRef))
        if sig > T(0):
          let invG = T(1) / gLen
          let nx = g.x * invG; let ny = g.y * invG; let nz = g.z * invG
          let s = sig * (gLen / xiSafe)
          pi.xx += s * (T(1) - nx * nx); pi.xy -= s * nx * ny; pi.xz -= s * nx * nz
          pi.yy += s * (T(1) - ny * ny); pi.yz -= s * ny * nz; pi.zz += s * (T(1) - nz * nz)
    piArr[i] = pi
  for i in 0 ..< nf:
    var fi = zeroPbfVec3[T]()
    let vi2 = vol[i] * vol[i]
    for j in 0 ..< nf:
      if j != i:
        let rv = f.pos[i] - f.pos[j]
        let r2 = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
        if r2 < h2 and r2 > T(1e-24):
          let gw = evalGradW(f.kernel, rv, sqrt(r2))
          let tI = piArr[i]; let tJ = piArr[j]
          let pI = pbfVec3(tI.xx * gw.x + tI.xy * gw.y + tI.xz * gw.z, tI.xy * gw.x + tI.yy * gw.y + tI.yz * gw.z, tI.xz * gw.x + tI.yz * gw.y + tI.zz * gw.z)
          let pJ = pbfVec3(tJ.xx * gw.x + tJ.xy * gw.y + tJ.xz * gw.z, tJ.xy * gw.x + tJ.yy * gw.y + tJ.yz * gw.z, tJ.xz * gw.x + tJ.yz * gw.y + tJ.zz * gw.z)
          fi = fi + pI * vi2 + pJ * (vol[j] * vol[j])
    f.vel[i] = f.vel[i] + fi * (dt / pMass[i])

proc applyPbfDarcyArrest*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  darcy: PbfDarcyDef[T];
  liquidFrac: openArray[T];
  rho0Rest, muFluid, dt: T;
) =
  ## Unconditionally stable Citardauq implicit Darcy-Forchheimer arrest using physical rho0Rest.
  if darcy.kind == pdkNone or dt <= T(0) or rho0Rest <= T(0):
    return
  for i in 0 ..< f.vel.len:
    var alphaD = T(0); var betaF = T(0)
    if darcy.kind == pdkMushyCarmanKozeny:
      let fl = if i < liquidFrac.len: clamp(liquidFrac[i], T(0), T(1)) else: T(0)
      let om = T(1) - fl
      let eps = if darcy.mushyEps > T(0): darcy.mushyEps else: T(1e-3)
      alphaD = (darcy.mushyCoeff / rho0Rest) * (om * om) / (fl * fl * fl + eps)
    elif darcy.kind == pdkConstantPorous and darcy.permeability > T(0):
      if muFluid > T(0): alphaD = muFluid / (rho0Rest * darcy.permeability)
      if darcy.forchheimer > T(0): betaF = darcy.forchheimer / sqrt(darcy.permeability)
    let u = f.vel[i]
    let s0 = length(u)
    if s0 > T(1e-24) and (alphaD > T(0) or betaF > T(0)):
      let a = T(1) + dt * alphaD
      let b = dt * betaF
      let s1 = if b <= T(0): s0 / a else: (T(2) * s0) / (a + sqrt(a * a + T(4) * b * s0))
      f.vel[i] = u * (s1 / s0)

proc computePbfMultiPhysicsCflSubsteps*[T: SomeFloat](
  dt, dx, h, vMax, gMag, betaMax, dTMax, rhoMin, sigmaMax, sigmaTMax: T;
  cfl: T; minSub, maxSub: int; mp: PbfMultiPhysicsCflDef[T];
): int =
  let loS = max(1, minSub); let hiS = max(loS, maxSub)
  if dt <= T(0): return loS
  let denom = (if cfl > T(0): cfl else: T(0.45)) * dx
  if denom <= T(1e-12): return loS
  if not (mp.enableCapillary or mp.enableMarangoni or mp.enableBuoyancy):
    let vEff = max(vMax + gMag * dt, sqrt(dx * gMag))
    if vEff <= T(1e-12): return loS
    return clamp(int(ceil((dt * vEff) / denom)), loS, hiS)
  let gEff = if mp.enableBuoyancy and betaMax > T(0) and dTMax > T(0): gMag * (T(1) + betaMax * dTMax) else: gMag
  let vEff = max(vMax + gEff * dt, sqrt(dx * gEff))
  var dtLim = if vEff > T(1e-12): denom / vEff else: dt
  let cCap = if mp.cCap > T(0): mp.cCap else: T(0.25)
  if mp.enableCapillary and sigmaMax > T(0) and rhoMin > T(0) and h > T(0):
    dtLim = min(dtLim, cCap * sqrt((rhoMin * h * h * h) / (T(2) * T(PI) * sigmaMax)))
  if mp.enableMarangoni and sigmaTMax > T(0) and dTMax > T(0) and rhoMin > T(0) and h > T(0):
    dtLim = min(dtLim, cCap * sqrt((rhoMin * h * h * h) / (sigmaTMax * dTMax)))
  clamp(int(ceil(dt / max(dtLim, T(1e-18)))), loS, hiS)

# ==============================================================================
# v1.8.0: Triple-Line Wetting (TL-CSS), Heterogeneous Thermal Walls &
#         Lockstep Static-Boundary Morton Sorting
# ==============================================================================

const
  PbfXiWallTripleLineWendlandC2* = 0.848080
  PbfXiWallFluxDirectedWendlandC2* = 0.491153
  PbfXiWallFluxIsotropicWendlandC2* = 0.592824

type
  PbfWettingModel*[T: SomeFloat] = object
    enabled*: bool
    sigma0*: T
    contactAngleRad*: T
    xiWallTl*: T
    xi1*: T
    gradEps*: T
    # v1.9.0: dynamic wetting (hysteresis, Cox-Voinov, thermocapillary)
    thetaRecRad*: T
    thetaAdvRad*: T
    hysteresisVelScale*: T
    coxVoinovLogRatio*: T
    coxVoinovViscosity*: T
    sigmaT*: T
    tRef*: T
    sigmaMin*: T
    thetaT*: T

func initPbfWettingModel*[T: SomeFloat](
  sigma0, contactAngleRad: T;
  xiWallTl: T = T(PbfXiWallTripleLineWendlandC2);
  xi1: T = T(1.0017);
  gradEps: T = T(1e-6);
): PbfWettingModel[T] {.inline.} =
  PbfWettingModel[T](
    enabled: sigma0 > T(0),
    sigma0: sigma0,
    contactAngleRad: contactAngleRad,
    xiWallTl: if xiWallTl > T(0): xiWallTl else: T(PbfXiWallTripleLineWendlandC2),
    xi1: if xi1 > T(0): xi1 else: T(1.0017),
    gradEps: if gradEps > T(0): gradEps else: T(1e-6),
  )

func evalPbfTripleLineYoungForce*[T: SomeFloat](
  vol, sigma, cosTheta, deltaSurf, xiWallTl: T;
  nOut, gWall: PbfVec3[T];
): PbfVec3[T] {.inline.} =
  if abs(cosTheta) <= T(1e-12) or sigma <= T(0) or deltaSurf <= T(0) or vol <= T(0):
    return zeroPbfVec3[T]()
  let gwLen = length(gWall)
  if gwLen <= T(1e-12):
    return zeroPbfVec3[T]()
  let nw = gWall * (T(1) / gwLen)
  let tRaw = nOut - nw * (nOut.x * nw.x + nOut.y * nw.y + nOut.z * nw.z)
  let xiW = if xiWallTl > T(0): xiWallTl else: T(PbfXiWallTripleLineWendlandC2)
  tRaw * (vol * sigma * cosTheta * deltaSurf * ((T(2) * gwLen) / xiW))

func evalPbfRobinWallConductance*[T: SomeFloat](
  kFluid, kWall, hRobin, areaEff, gBase: T
): T {.inline.} =
  if kFluid <= T(0) or gBase <= T(0): return T(0)
  let gCond =
    if kWall > T(0): gBase * ((T(4) * kFluid * kWall) / max(kFluid + kWall, T(1e-30)))
    elif hRobin > T(0): gBase * (T(4) * kFluid)
    else: T(0)
  if hRobin <= T(0): return gCond
  let gRob = areaEff * hRobin
  if gCond <= T(0) or gRob <= T(0): return T(0)
  (gCond * gRob) / (gCond + gRob)

proc applyPbfTripleLineWetting*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  w: PbfWettingModel[T];
  dt: T;
  outTlForce: var seq[PbfVec3[T]];
) =
  ## Computes free-surface TL-CSS Young's wetting forces and applies velocity impulses.
  let nf = f.pos.len
  outTlForce.setLen(nf)
  for i in 0 ..< nf: outTlForce[i] = zeroPbfVec3[T]()
  if nf == 0 or dt <= T(0) or not w.enabled or w.sigma0 <= T(0) or f.staticBoundaryPos.len == 0:
    return
  let h = f.kernel.h; let h2 = f.kernel.h2
  let sp = f.cfg.particleSpacing; let vol0 = sp * sp * sp
  let invRho0 = T(1) / f.cfg.restDensity
  let cosTh = cos(w.contactAngleRad)
  let xi1 = if w.xi1 > T(0): w.xi1 else: T(1.0017)
  let gEps = if w.gradEps > T(0): w.gradEps else: T(1e-6)
  for i in 0 ..< nf:
    let pi = f.pos[i]
    var g1 = zeroPbfVec3[T]()
    var gw = zeroPbfVec3[T]()
    var wsum = T(0)
    for j in 0 ..< nf:
      if j != i:
        let rv = pi - f.pos[j]; let r2 = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
        if r2 < h2 and r2 > T(1e-24):
          g1 = g1 + evalGradW(f.kernel, rv, sqrt(r2)) * vol0
    for b in 0 ..< f.staticBoundaryPos.len:
      let rv = pi - f.staticBoundaryPos[b]; let r2 = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
      if r2 < h2 and r2 > T(1e-24):
        let r = sqrt(r2); let vb = f.staticBoundaryPsi[b] * invRho0
        let g = evalGradW(f.kernel, rv, r) * vb
        g1 = g1 + g; gw = gw - g; wsum += vb * evalW(f.kernel, r)
    let gLen = length(g1)
    if wsum > T(0) and gLen * h >= T(0.05) and gLen > gEps:
      let nOut = g1 * (T(-1) / gLen)
      let fTl = evalPbfTripleLineYoungForce(vol0, w.sigma0, cosTh, (T(2) * gLen) / xi1, w.xiWallTl, nOut, gw)
      outTlForce[i] = fTl
      f.vel[i] = f.vel[i] + fTl * (dt * f.invParticleMass)

proc sortPbfStaticBoundariesMortonLockstep*[T: SomeFloat](
  pos: var seq[PbfVec3[T]];
  psi: var seq[T];
  temp: var seq[T];
  cond: var seq[T];
  robinH: var seq[T];
  imposedFlux: var seq[T];
  normal: var seq[PbfVec3[T]];
  cellSize: T;
) =
  ## Lockstep-permutes static boundary positions, psi, and all optional per-particle thermal arrays
  ## along a 3D Morton Z-order curve (preserving index bijection).
  let n = pos.len
  if n <= 1 or cellSize <= T(0): return
  let invH = T(1) / cellSize
  var minX = int32(floor(pos[0].x * invH))
  var minY = int32(floor(pos[0].y * invH))
  var minZ = int32(floor(pos[0].z * invH))
  for i in 1 ..< n:
    let ix = int32(floor(pos[i].x * invH)); let iy = int32(floor(pos[i].y * invH)); let iz = int32(floor(pos[i].z * invH))
    if ix < minX: minX = ix
    if iy < minY: minY = iy
    if iz < minZ: minZ = iz
  var order = newSeq[tuple[key: uint64, idx: int]](n)
  for i in 0 ..< n:
    let ix = uint64(int32(floor(pos[i].x * invH)) - minX)
    let iy = uint64(int32(floor(pos[i].y * invH)) - minY)
    let iz = uint64(int32(floor(pos[i].z * invH)) - minZ)
    var code = 0'u64
    for bit in 0 ..< 21:
      code = code or (((ix shr bit) and 1'u64) shl (3 * bit))
      code = code or (((iy shr bit) and 1'u64) shl (3 * bit + 1))
      code = code or (((iz shr bit) and 1'u64) shl (3 * bit + 2))
    order[i] = (code, i)
  # Simple insertion/merge sort for zero-dependency widget
  for i in 1 ..< n:
    let cur = order[i]
    var j = i - 1
    while j >= 0 and order[j].key > cur.key:
      order[j + 1] = order[j]
      dec j
    order[j + 1] = cur
  let hasT = temp.len == n; let hasK = cond.len == n; let hasH = robinH.len == n
  let hasQ = imposedFlux.len == n; let hasN = normal.len == n
  var nPos = newSeq[PbfVec3[T]](n); var nPsi = newSeq[T](n)
  var nT = if hasT: newSeq[T](n) else: @[]
  var nK = if hasK: newSeq[T](n) else: @[]
  var nH = if hasH: newSeq[T](n) else: @[]
  var nQ = if hasQ: newSeq[T](n) else: @[]
  var nN = if hasN: newSeq[PbfVec3[T]](n) else: @[]
  for i in 0 ..< n:
    let s = order[i].idx
    nPos[i] = pos[s]; nPsi[i] = psi[s]
    if hasT: nT[i] = temp[s]
    if hasK: nK[i] = cond[s]
    if hasH: nH[i] = robinH[s]
    if hasQ: nQ[i] = imposedFlux[s]
    if hasN: nN[i] = normal[s]
  pos = nPos; psi = nPsi
  if hasT: temp = nT
  if hasK: cond = nK
  if hasH: robinH = nH
  if hasQ: imposedFlux = nQ
  if hasN: normal = nN

# ==============================================================================
# v1.9.0: Dynamic Wetting (Hysteresis, Cox-Voinov, Thermocapillary) &
#         Kernel-Weighted Moving-Wall Galilean Invariance
# ==============================================================================

func evalPbfWettingSigmaAndAngles*[T: SomeFloat](
  m: PbfWettingModel[T]; temp: T; hasTemp: bool
): tuple[sigma, thetaEq, thetaRec, thetaAdv: T] {.inline.} =
  const thMin = T(0.05)
  const thMax = T(PI) - T(0.05)
  let dT = if hasTemp: temp - m.tRef else: T(0)
  let sMin = if m.sigmaMin > T(0): m.sigmaMin else: T(1e-6)
  let sigma =
    if hasTemp and m.sigmaT != T(0): max(sMin, m.sigma0 + m.sigmaT * dT)
    else: m.sigma0
  let thShift = if hasTemp and m.thetaT != T(0): m.thetaT * dT else: T(0)
  let thEq =
    if thShift != T(0): clamp(m.contactAngleRad + thShift, thMin, thMax)
    else: m.contactAngleRad
  let hasHys = m.thetaAdvRad > m.thetaRecRad and m.hysteresisVelScale > T(0)
  if hasHys:
    let thRec = clamp(min(m.thetaRecRad + thShift, thEq), thMin, thMax)
    let thAdv = clamp(max(m.thetaAdvRad + thShift, thEq), thMin, thMax)
    (sigma, thEq, thRec, thAdv)
  else:
    (sigma, thEq, thEq, thEq)

func evalPbfDynamicWettingCosTheta*[T: SomeFloat](
  m: PbfWettingModel[T];
  sigma, thetaEq, thetaRec, thetaAdv, uCl, muFluid, aStiff: T
): T {.inline.} =
  const thMin = T(0.05)
  const thMax = T(PI) - T(0.05)
  let cEq = cos(thetaEq)
  let hasHys = thetaAdv > thetaRec and m.hysteresisVelScale > T(0)
  let mu = if m.coxVoinovViscosity > T(0): m.coxVoinovViscosity else: muFluid
  let hasCv = m.coxVoinovLogRatio > T(0) and mu > T(0) and sigma > T(0)
  if (not hasHys) and (not hasCv):
    return cEq
  var cHys = cEq
  var hysSlope = T(0)
  if hasHys:
    if uCl >= T(0):
      let dc = cos(thetaAdv) - cEq
      cHys = cEq + dc * tanh(uCl / m.hysteresisVelScale)
      hysSlope = abs(dc) / m.hysteresisVelScale
    else:
      let dc = cos(thetaRec) - cEq
      cHys = cEq + dc * tanh((-uCl) / m.hysteresisVelScale)
      hysSlope = abs(dc) / m.hysteresisVelScale
  let thHys = arccos(clamp(cHys, T(-1), T(1)))
  var thD = thHys
  var cvSlope = T(0)
  if hasCv:
    let ca = (mu * uCl) / sigma
    let rhs = thHys * thHys * thHys + T(9) * m.coxVoinovLogRatio * ca
    thD = cbrt(clamp(rhs, thMin * thMin * thMin, thMax * thMax * thMax))
    let thRef = max(thHys, thMin)
    cvSlope = (T(3) * m.coxVoinovLogRatio * mu * sin(thRef)) / (sigma * thRef * thRef)
  let dcDyn = cos(thD) - cEq
  if aStiff <= T(0) or abs(dcDyn) <= T(0):
    return cEq + dcDyn
  let uSmall = when T is float32: T(1e-4) else: T(1e-9)
  let s = if abs(uCl) > uSmall: abs(dcDyn) / abs(uCl) else: hysSlope + cvSlope
  var dcImp = dcDyn / (T(1) + aStiff * s)
  if abs(uCl) > T(0):
    let maxDc = abs(uCl) / aStiff
    if abs(dcImp) > maxDc:
      dcImp = (if dcImp >= T(0): maxDc else: -maxDc)
  cEq + dcImp

proc applyPbfDynamicTripleLineWetting*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  w: PbfWettingModel[T];
  dynPos: openArray[PbfVec3[T]];
  dynPsi: openArray[T];
  dynVel: openArray[PbfVec3[T]];
  temp: openArray[T];
  muFluid, dt: T;
  outTlForce: var seq[PbfVec3[T]];
) =
  ## Galilean-invariant dynamic TL-CSS wetting with kernel-weighted moving wall velocity,
  ## velocity-regularized hysteresis, Cox-Voinov cubic law, thermocapillary sigma(T)/theta(T),
  ## and unconditionally passive secant damping.
  let nf = f.pos.len
  outTlForce.setLen(nf)
  for i in 0 ..< nf: outTlForce[i] = zeroPbfVec3[T]()
  if nf == 0 or dt <= T(0) or not w.enabled or w.sigma0 <= T(0):
    return
  let nStat = f.staticBoundaryPos.len
  let nDyn = min(dynPos.len, min(dynPsi.len, dynVel.len))
  if nStat == 0 and nDyn == 0:
    return
  let h = f.kernel.h; let h2 = f.kernel.h2
  let sp = f.cfg.particleSpacing; let vol0 = sp * sp * sp
  let invRho0 = T(1) / f.cfg.restDensity
  let xi1 = if w.xi1 > T(0): w.xi1 else: T(1.0017)
  let xiW = if w.xiWallTl > T(0): w.xiWallTl else: T(PbfXiWallTripleLineWendlandC2)
  let gEps = if w.gradEps > T(0): w.gradEps else: T(1e-6)
  let hasTemp = temp.len == nf
  for i in 0 ..< nf:
    let pi = f.pos[i]
    var g1 = zeroPbfVec3[T]()
    var gw = zeroPbfVec3[T]()
    var wsum = T(0)
    var wvel = zeroPbfVec3[T]()
    for j in 0 ..< nf:
      if j != i:
        let rv = pi - f.pos[j]; let r2 = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
        if r2 < h2 and r2 > T(1e-24):
          g1 = g1 + evalGradW(f.kernel, rv, sqrt(r2)) * vol0
    for b in 0 ..< nStat:
      let rv = pi - f.staticBoundaryPos[b]; let r2 = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
      if r2 < h2 and r2 > T(1e-24):
        let r = sqrt(r2); let vb = f.staticBoundaryPsi[b] * invRho0
        let g = evalGradW(f.kernel, rv, r) * vb
        g1 = g1 + g; gw = gw - g; wsum += vb * evalW(f.kernel, r)
    for b in 0 ..< nDyn:
      let rv = pi - dynPos[b]; let r2 = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
      if r2 < h2 and r2 > T(1e-24):
        let r = sqrt(r2); let vb = dynPsi[b] * invRho0
        let g = evalGradW(f.kernel, rv, r) * vb
        let ww = vb * evalW(f.kernel, r)
        g1 = g1 + g; gw = gw - g; wsum += ww
        wvel = wvel + dynVel[b] * ww
    let gLen = length(g1)
    let gwLen = length(gw)
    if wsum > T(0) and gLen * h >= T(0.05) and gLen > gEps and gwLen > T(1e-12):
      let nOut = g1 * (T(-1) / gLen)
      let nw = gw * (T(1) / gwLen)
      let tRaw = nOut - nw * (nOut.x * nw.x + nOut.y * nw.y + nOut.z * nw.z)
      let tLen = length(tRaw)
      if tLen > T(1e-12):
        let tHat = tRaw * (T(1) / tLen)
        let vw = wvel * (T(1) / wsum)
        let vRel = f.vel[i] - vw
        let uCl = vRel.x * tHat.x + vRel.y * tHat.y + vRel.z * tHat.z
        let deltaSurf = (T(2) * gLen) / xi1
        let sa = evalPbfWettingSigmaAndAngles(w, if hasTemp: temp[i] else: T(0), hasTemp)
        let aStiff = (dt * f.invParticleMass) * vol0 * sa.sigma * deltaSurf * ((T(2) * gwLen) / xiW) * tLen
        let cosTh = evalPbfDynamicWettingCosTheta(w, sa.sigma, sa.thetaEq, sa.thetaRec, sa.thetaAdv, uCl, muFluid, aStiff)
        let fTl = evalPbfTripleLineYoungForce(vol0, sa.sigma, cosTh, deltaSurf, w.xiWallTl, nOut, gw)
        outTlForce[i] = fTl
        f.vel[i] = f.vel[i] + fTl * (dt * f.invParticleMass)

# ==============================================================================
# v1.10.0: Anisotropic SPD Darcy-Forchheimer Arrest (Knupp-Lage 1995) &
#          Implicit 3x3 SPD Block Darcy-Brinkman Step
# ==============================================================================

func pbfSymMat3FromPrincipal*[T: SomeFloat](q: PbfQuat[T]; d1, d2, d3: T): PbfSymMat3[T] {.inline.} =
  let qx = float64(q.x); let qy = float64(q.y); let qz = float64(q.z); let qw = float64(q.w)
  let n2 = qx * qx + qy * qy + qz * qz + qw * qw
  var c0x = 1.0; var c0y = 0.0; var c0z = 0.0
  var c1x = 0.0; var c1y = 1.0; var c1z = 0.0
  var c2x = 0.0; var c2y = 0.0; var c2z = 1.0
  if n2 > 1e-24:
    let invN = 1.0 / sqrt(n2)
    let x = qx * invN; let y = qy * invN; let z = qz * invN; let w = qw * invN
    let xx = x * x; let yy = y * y; let zz = z * z
    let xy = x * y; let xz = x * z; let yz = y * z
    let wx = w * x; let wy = w * y; let wz = w * z
    c0x = 1.0 - 2.0 * (yy + zz); c0y = 2.0 * (xy + wz);       c0z = 2.0 * (xz - wy)
    c1x = 2.0 * (xy - wz);       c1y = 1.0 - 2.0 * (xx + zz); c1z = 2.0 * (yz + wx)
    c2x = 2.0 * (xz + wy);       c2y = 2.0 * (yz - wx);       c2z = 1.0 - 2.0 * (xx + yy)
  let a1 = float64(d1); let a2 = float64(d2); let a3 = float64(d3)
  PbfSymMat3[T](
    xx: T(a1 * c0x * c0x + a2 * c1x * c1x + a3 * c2x * c2x),
    xy: T(a1 * c0x * c0y + a2 * c1x * c1y + a3 * c2x * c2y),
    xz: T(a1 * c0x * c0z + a2 * c1x * c1z + a3 * c2x * c2z),
    yy: T(a1 * c0y * c0y + a2 * c1y * c1y + a3 * c2y * c2y),
    yz: T(a1 * c0y * c0z + a2 * c1y * c1z + a3 * c2y * c2z),
    zz: T(a1 * c0z * c0z + a2 * c1z * c1z + a3 * c2z * c2z),
  )

func pbfCholSolve3x3F64(a00, a01, a02, a11, a12, a22, bx, by, bz: float64): tuple[x, y, z: float64] {.inline.} =
  let l00 = sqrt(max(1e-30, a00))
  let l10 = a01 / l00
  let l20 = a02 / l00
  let l11 = sqrt(max(1e-30, a11 - l10 * l10))
  let l21 = (a12 - l20 * l10) / l11
  let l22 = sqrt(max(1e-30, a22 - l20 * l20 - l21 * l21))
  let y0 = bx / l00
  let y1 = (by - l10 * y0) / l11
  let y2 = (bz - l20 * y0 - l21 * y1) / l22
  let x2 = y2 / l22
  let x1 = (y1 - l21 * x2) / l11
  let x0 = (y0 - l10 * x1 - l20 * x2) / l00
  (x0, x1, x2)

proc applyPbfAnisoDarcyArrest*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  darcy: PbfDarcyDef[T];
  rho0Rest, muFluid, dt: T;
  maxIters: int = 16;
) =
  ## Unconditionally stable implicit Newton-Cholesky anisotropic SPD Darcy-Forchheimer arrest.
  ## Solves (I + dt * alpha_D + dt * C_F * ||u||_G * G) u = u0 in float64 precision.
  if darcy.kind != pdkAnisotropicPorous or dt <= T(0) or rho0Rest <= T(0):
    return
  let k1 = max(1e-30, float64(darcy.permPrincipal.x))
  let k2 = max(1e-30, float64(darcy.permPrincipal.y))
  let k3 = max(1e-30, float64(darcy.permPrincipal.z))
  let muOverRho = max(0.0, float64(muFluid) / float64(rho0Rest))
  let qd = PbfQuat[float64](
    x: float64(darcy.permOrientation.x), y: float64(darcy.permOrientation.y),
    z: float64(darcy.permOrientation.z), w: float64(darcy.permOrientation.w),
  )
  let aD = pbfSymMat3FromPrincipal[float64](qd, muOverRho / k1, muOverRho / k2, muOverRho / k3)
  let dtD = float64(dt)
  let cfD = dtD * max(0.0, float64(darcy.forchheimer))
  let gM =
    if cfD > 0.0:
      pbfSymMat3FromPrincipal[float64](qd, pow(k1, -1.0 / 3.0), pow(k2, -1.0 / 3.0), pow(k3, -1.0 / 3.0))
    else:
      PbfSymMat3[float64]()
  let a00 = 1.0 + dtD * aD.xx; let a01 = dtD * aD.xy; let a02 = dtD * aD.xz
  let a11 = 1.0 + dtD * aD.yy; let a12 = dtD * aD.yz; let a22 = 1.0 + dtD * aD.zz
  for i in 0 ..< f.vel.len:
    let u0x = float64(f.vel[i].x); let u0y = float64(f.vel[i].y); let u0z = float64(f.vel[i].z)
    let rhsNorm = sqrt(u0x * u0x + u0y * u0y + u0z * u0z)
    if rhsNorm <= 1e-30: continue
    let (lx, ly, lz) = pbfCholSolve3x3F64(a00, a01, a02, a11, a12, a22, u0x, u0y, u0z)
    if cfD <= 0.0:
      f.vel[i] = pbfVec3(T(lx), T(ly), T(lz))
      continue
    let p = lx * u0x + ly * u0y + lz * u0z
    let glX = gM.xx * lx + gM.xy * ly + gM.xz * lz
    let glY = gM.xy * lx + gM.yy * ly + gM.yz * lz
    let glZ = gM.xz * lx + gM.yz * ly + gM.zz * lz
    let qG = max(0.0, lx * glX + ly * glY + lz * glZ)
    let q = cfD * qG * sqrt(qG)
    let tStar = if p > 1e-30 and q > 0.0: 2.0 / (1.0 + sqrt(1.0 + 4.0 * q / p)) else: 1.0
    var ux = tStar * lx; var uy = tStar * ly; var uz = tStar * lz
    for _ in 0 ..< maxIters:
      let gux = gM.xx * ux + gM.xy * uy + gM.xz * uz
      let guy = gM.xy * ux + gM.yy * uy + gM.yz * uz
      let guz = gM.xz * ux + gM.yz * uy + gM.zz * uz
      let sG = sqrt(max(0.0, ux * gux + uy * guy + uz * guz))
      let rx = (a00 * ux + a01 * uy + a02 * uz) + cfD * sG * gux - u0x
      let ry = (a01 * ux + a11 * uy + a12 * uz) + cfD * sG * guy - u0y
      let rz = (a02 * ux + a12 * uy + a22 * uz) + cfD * sG * guz - u0z
      if sqrt(rx * rx + ry * ry + rz * rz) <= 1e-13 * rhsNorm: break
      var h00 = a00 + cfD * sG * gM.xx; var h01 = a01 + cfD * sG * gM.xy; var h02 = a02 + cfD * sG * gM.xz
      var h11 = a11 + cfD * sG * gM.yy; var h12 = a12 + cfD * sG * gM.yz; var h22 = a22 + cfD * sG * gM.zz
      if sG > 1e-30:
        let invS = cfD / sG
        h00 += invS * gux * gux; h01 += invS * gux * guy; h02 += invS * gux * guz
        h11 += invS * guy * guy; h12 += invS * guy * guz; h22 += invS * guz * guz
      let (dx, dy, dz) = pbfCholSolve3x3F64(h00, h01, h02, h11, h12, h22, -rx, -ry, -rz)
      ux += dx; uy += dy; uz += dz
      if sqrt(dx * dx + dy * dy + dz * dz) <= 1e-13 * max(1e-15, sqrt(ux * ux + uy * uy + uz * uz)):
        break
    f.vel[i] = pbfVec3(T(ux), T(uy), T(uz))

# --- v1.11.0: Conservative P1/Rosseland T^4 Participating-Media Fluid Radiation ---

type
  PbfParticipatingMediaKind* = enum
    pbfPmkNone, pbfPmkGrayUniform, pbfPmkGrayVoxelDda, pbfPmkP1Diffusion

  PbfParticipatingMediaDef*[T: SomeFloat] = object
    kind*: PbfParticipatingMediaKind
    absorptionKappa*: T
    extinctionBeta*: T
    enableP1FluidDiffusion*: bool
    enableFluxLimiter*: bool

func defaultPbfParticipatingMedia*[T: SomeFloat](): PbfParticipatingMediaDef[T] {.inline.} =
  PbfParticipatingMediaDef[T](kind: pbfPmkNone, absorptionKappa: T(0), extinctionBeta: T(0), enableP1FluidDiffusion: false)

func hasPbfParticipatingP1*[T: SomeFloat](pm: PbfParticipatingMediaDef[T]): bool {.inline.} =
  pm.enableP1FluidDiffusion and pm.extinctionBeta > T(0) and pm.kind != pbfPmkNone

func evalPbfP1PairExchange*[T: SomeFloat](betaI, betaJ, volI, volJ, negDWr, rSq, epsSq: T): T {.inline.} =
  ## Conservative P1/Rosseland pair radiative conductance factor W_ij^diff (m^2).
  let bSum = betaI + betaJ
  if bSum <= T(0) or negDWr <= T(0) or volI <= T(0) or volJ <= T(0):
    return T(0)
  (T(4) / T(3)) * (T(2) / bSum) * volI * volJ * negDWr * (rSq / (rSq + epsSq))

func evalPbfP1FluxAndMajorant*[T: SomeFloat](
  wDiff, tI, tJ: T;
  sigma: T = T(5.670374419e-8);
): tuple[qIJ: T, jMaj: T] {.inline.} =
  ## Factored antisymmetric T^4 radiative flux q_ij = sigma * W_ij * (T_i^4 - T_j^4)
  ## and Symmetric Max-Tangent Majorant 4 * sigma * W_ij * max(T_i, T_j)^3.
  if wDiff <= T(0):
    return (T(0), T(0))
  let ti = max(T(0), tI)
  let tj = max(T(0), tJ)
  let dT4 = (ti - tj) * (ti + tj) * (ti * ti + tj * tj)
  let tMax = max(ti, tj)
  (sigma * wDiff * dT4, T(4) * sigma * wDiff * tMax * tMax * tMax)

# --- v1.12.0 (Slice 29): Vapor-Plume Buoyancy, Semi-Implicit Drag, Ranz-Marshall Condensation & Flux-Limited P1 ---

type
  PbfVaporBuoyancyKind* = enum
    pbfVbkNone, pbfVbkMixtureBoussinesq, pbfVbkVirtualMass

  PbfVaporPlumeDef*[T: SomeFloat] = object
    buoyancyKind*: PbfVaporBuoyancyKind
    rhoL*, rhoV*, muL*, sigma*: T
    slipRatio*, virtualMassCvm*, bubbleDiameter*: T
    enableDrag*, enablePairwiseDrag*, enableCondensation*: bool
    kL*, cpL*, tSat*: T

func defaultPbfVaporPlume*[T: SomeFloat](): PbfVaporPlumeDef[T] =
  PbfVaporPlumeDef[T](
    buoyancyKind: pbfVbkNone, rhoL: T(958.4), rhoV: T(0.5977), muL: T(2.82e-4),
    sigma: T(0.0589), slipRatio: T(1.0), virtualMassCvm: T(0.5), bubbleDiameter: T(0.002),
    enableDrag: false, enablePairwiseDrag: false, enableCondensation: false,
    kL: T(0.679), cpL: T(4216.0), tSat: T(373.15),
  )

func evalPbfVoidFraction*[T: SomeFloat](fv, rhoL, rhoV, slipRatio: T): T {.inline.} =
  let f = clamp(fv, T(0), T(1))
  if f <= T(0): return T(0)
  if f >= T(1): return T(1)
  let s = max(slipRatio, T(1e-6))
  let num = float64(f) / max(float64(rhoV), 1e-12)
  let den = num + float64(s) * (1.0 - float64(f)) / max(float64(rhoL), 1e-12)
  T(clamp(num / max(den, 1e-30), 0.0, 1.0))

func evalPbfVaporBuoyancyAccel*[T: SomeFloat](
  vp: PbfVaporPlumeDef[T]; fv: T; gravity: PbfVec3[T]
): PbfVec3[T] {.inline.} =
  if vp.buoyancyKind == pbfVbkNone or fv <= T(0): return pbfVec3(T(0), T(0), T(0))
  let aV = evalPbfVoidFraction(fv, vp.rhoL, vp.rhoV, vp.slipRatio)
  let dRho = max(vp.rhoL - vp.rhoV, T(0))
  let coeff = case vp.buoyancyKind
    of pbfVbkNone: T(0)
    of pbfVbkMixtureBoussinesq: aV * dRho / max(vp.rhoL, T(1e-12))
    of pbfVbkVirtualMass: aV * dRho / max(vp.rhoV + max(vp.virtualMassCvm, T(0.1)) * vp.rhoL, T(1e-12))
  pbfVec3(-coeff * gravity.x, -coeff * gravity.y, -coeff * gravity.z)

func evalPbfHarmathyTerminalVel*[T: SomeFloat](vp: PbfVaporPlumeDef[T]; gMag: T): T {.inline.} =
  let dRho = max(float64(vp.rhoL) - float64(vp.rhoV), 0.0)
  if dRho <= 0.0 or gMag <= T(0): return T(0)
  T(1.53 * pow(float64(gMag) * float64(vp.sigma) * dRho / (float64(vp.rhoL) * float64(vp.rhoL)), 0.25))

func evalPbfSemiImplicitDragFactor*[T: SomeFloat](
  vp: PbfVaporPlumeDef[T]; fv: T; uRelMag, gMag, dt: T
): T {.inline.} =
  if not vp.enableDrag or fv <= T(0) or dt <= T(0): return T(1)
  let db = max(float64(vp.bubbleDiameter), 1e-6)
  let rhoL = max(float64(vp.rhoL), 1e-12)
  let muL = max(float64(vp.muL), 1e-12)
  let uRel = max(float64(uRelMag), 1e-6)
  let re = rhoL * uRel * db / muL
  let cdSN = (24.0 / max(re, 1e-6)) * (1.0 + 0.15 * pow(re, 0.687))
  let vHarm = max(float64(evalPbfHarmathyTerminalVel(vp, gMag)), 1e-6)
  let cdHarm = (4.0 / 3.0) * float64(gMag) * db * max(rhoL - float64(vp.rhoV), 0.0) / (rhoL * vHarm * vHarm)
  let cd = max(cdSN, cdHarm)
  let mEff = float64(vp.rhoV) + max(float64(vp.virtualMassCvm), 0.1) * rhoL
  T(1.0 / (1.0 + float64(dt) * (0.75 * cd * rhoL * uRel) / (db * mEff)))

func evalPbfRanzMarshallCondConductance*[T: SomeFloat](
  vp: PbfVaporPlumeDef[T]; fvI, fvJ, volI, volJ, uRelMag: T
): T {.inline.} =
  if not vp.enableCondensation: return T(0)
  let fvMax = max(fvI, fvJ)
  if fvMax <= T(0): return T(0)
  let aV = evalPbfVoidFraction(fvMax, vp.rhoL, vp.rhoV, vp.slipRatio)
  if aV <= T(0): return T(0)
  let db = max(float64(vp.bubbleDiameter), 1e-6)
  let rhoL = max(float64(vp.rhoL), 1e-12)
  let muL = max(float64(vp.muL), 1e-12)
  let kL = max(float64(vp.kL), 1e-12)
  let cpL = max(float64(vp.cpL), 1e-12)
  let re = rhoL * float64(uRelMag) * db / muL
  let pr = cpL * muL / kL
  let nu = 2.0 + 0.6 * sqrt(max(re, 0.0)) * cbrt(max(pr, 0.0))
  T((nu * kL / db) * (6.0 * float64(aV) / db) * min(float64(volI), float64(volJ)) * 0.25)

func evalPbfFluxLimitedP1Weight*[T: SomeFloat](
  wDiff, volI, volJ: T; enableFluxLimiter: bool
): T {.inline.} =
  if not enableFluxLimiter: return wDiff
  T(min(float64(wDiff), pow(float64(min(volI, volJ)), 2.0 / 3.0)))

# --- v1.13.0: Multi-Species NCG Diffusion & Pressure-Driven Cavitation PBF Helpers ---

func evalPbfSpeciesWendlandGradOverR*[T: SomeFloat](r2, h: T): T {.inline.} =
  ## Negative Wendland C2 radial kernel derivative (-W'(r)/r) for conservative M-matrix SPD species PCG.
  let h64 = float64(h)
  if h64 <= 0.0: return T(0)
  let r = sqrt(max(float64(r2), 0.0))
  let q = r / h64
  if q >= 1.0: return T(0)
  let oneMinusQ = 1.0 - q
  let c = 210.0 / (2.0 * PI * h64 * h64 * h64 * h64 * h64)
  T(c * oneMinusQ * oneMinusQ * oneMinusQ)

func evalPbfSpeciesPairConductance*[T: SomeFloat](
  r2, h, volI, volJ, dEff: T; epsFrac: T = T(0.01)
): T {.inline.} =
  ## Symmetric non-negative SPH species diffusion conductance g_ij >= 0 (guarantees M-matrix SPD).
  if dEff <= T(0): return T(0)
  let gOverR = evalPbfSpeciesWendlandGradOverR(r2, h)
  if gOverR <= T(0): return T(0)
  let eps2 = (epsFrac * h) * (epsFrac * h)
  T(float64(volI) * float64(volJ) * float64(dEff) * float64(gOverR) * float64(r2) / (float64(r2) + float64(eps2)))

func evalPbfLocalCavPressure*[T: SomeFloat](
  lamI, vol0, subDt, pRef, pMin, rhoL, uRef, betaDyn: T;
  velI, uFrame: PbfVec3[T];
): T {.inline.} =
  ## Suction-clamped PBF + Bernoulli pressure reconstruction (zero stagnation double-counting).
  let pPbf = if subDt > T(0) and vol0 > T(0): max(T(0), -lamI / (vol0 * subDt * subDt)) else: T(0)
  let dvx = velI.x - uFrame.x
  let dvy = velI.y - uFrame.y
  let dvz = velI.z - uFrame.z
  let vRelSq = dvx * dvx + dvy * dvy + dvz * dvz
  let suction = betaDyn * min(T(0), T(0.5) * rhoL * (uRef * uRef - vRelSq))
  max(pMin, pRef + pPbf + suction)

func evalPbfSchnerrSauerLogistic*[T: SomeFloat](
  fvIn, pLocal, pV, alphaNucSeed, rhoL, rhoV, cVap, cCond, nBubbles, dt: T
): tuple[fv, alphaV: T] {.inline.} =
  ## Exact 4-substep logistic Schnerr-Sauer (2001) cavitation mass transfer (no alpha_v=1 lockup).
  let rL = max(float64(rhoL), 1e-6)
  let rV = max(float64(rhoV), 1e-9)
  let dt64 = max(float64(dt), 0.0)
  let dp = float64(pV) - float64(pLocal)
  var fv = clamp(float64(fvIn), 0.0, 1.0)
  var av = (fv * rL) / max(fv * rL + (1.0 - fv) * rV, 1e-30)
  if dt64 <= 0.0 or abs(dp) <= 1e-12:
    return (T(fv), T(av))
  let subDt = dt64 * 0.25
  let nB = max(float64(nBubbles), 1.0)
  let seed = clamp(float64(alphaNucSeed), 1e-9, 1e-2)
  let speed = sqrt((2.0 / 3.0) * abs(dp) / rL)
  let cRate = if dp > 0.0: max(float64(cVap), 0.0) else: max(float64(cCond), 0.0)
  for _ in 0 ..< 4:
    let avEff = if dp > 0.0: max(av, seed) else: av
    if dp < 0.0 and avEff <= 1e-12:
      av = 0.0
      break
    let denom = max(1.0 - avEff, 1e-9)
    let rB = max(cbrt((3.0 * avEff) / (4.0 * PI * nB * denom)), 1e-9)
    let rhoM = avEff * rV + (1.0 - avEff) * rL
    let kRate = cRate * (rL * rV / max(rhoM, 1e-12)) * (3.0 / rB) * speed / rV
    let z = clamp(kRate * subDt, 0.0, 50.0)
    if dp > 0.0:
      let eNeg = exp(-z)
      av = clamp(avEff / max(avEff + (1.0 - avEff) * eNeg, 1e-30), 0.0, 1.0 - 1e-6)
    else:
      let eNeg = exp(-z)
      let avNew = (avEff * eNeg) / max(1.0 - avEff + avEff * eNeg, 1e-30)
      av = if avNew < 1e-12: 0.0 else: clamp(avNew, 0.0, 1.0)
  fv = clamp((av * rV) / max(av * rV + (1.0 - av) * rL, 1e-30), 0.0, 1.0)
  (T(fv), T(av))


# ==============================================================================
# v1.14.0: Slice 32 Soot Kinetics (Exponential Euler) & Combustion Heat Release
# ==============================================================================

type
  PbfSootKineticsDef*[T: SomeFloat] = object
    enabled*: bool
    fvMax*: T
    aForm*, tActForm*: T
    aOx*, tActOx*: T
    aComb*, tActComb*: T
    heatOfCombustion*, stoichOxFuel*: T

func defaultPbfSootKinetics*[T: SomeFloat](): PbfSootKineticsDef[T] {.inline.} =
  PbfSootKineticsDef[T](
    enabled: false, fvMax: T(1e-4),
    aForm: T(5.0e-3), tActForm: T(12000.0),
    aOx: T(2.0e2), tActOx: T(16000.0),
    aComb: T(1.5e3), tActComb: T(10000.0),
    heatOfCombustion: T(5.0e7), stoichOxFuel: T(4.0),
  )

func stepPbfSootAndCombustion*[T: SomeFloat](
  so: PbfSootKineticsDef[T];
  fv, yFuel, yOx, tempK, massKg, dt: T
): tuple[fvNew, yFuelNew, yOxNew, qCombJ: T] {.inline.} =
  ## Unconditionally bounded exponential-Euler soot kinetics + 1-step exothermic combustion.
  if not so.enabled or dt <= T(0) or tempK <= T(0):
    return (fv, yFuel, yOx, T(0))
  let tk = max(1.0, float64(tempK))
  let dtF = float64(dt)
  let fvMax = max(1e-12, float64(so.fvMax))
  let yf0 = clamp(float64(yFuel), 0.0, 1.0)
  let yo0 = clamp(float64(yOx), 0.0, 1.0)
  let fv0 = clamp(float64(fv), 0.0, fvMax)
  let s = max(1e-6, float64(so.stoichOxFuel))
  let yfAvail = min(yf0, yo0 / s)
  let kComb = max(0.0, float64(so.aComb)) * exp(-max(0.0, float64(so.tActComb)) / tk) * yo0
  let dYf = yfAvail * (if kComb * dtF < 1e-6: kComb * dtF * (1.0 - 0.5 * kComb * dtF) else: 1.0 - exp(-kComb * dtF))
  let yf1 = max(0.0, yf0 - dYf)
  let yo1 = max(0.0, yo0 - s * dYf)
  let qComb = max(0.0, float64(massKg) * max(0.0, float64(so.heatOfCombustion)) * dYf)
  let rf = max(0.0, float64(so.aForm)) * yf0 * exp(-max(0.0, float64(so.tActForm)) / tk)
  let rox = max(0.0, float64(so.aOx)) * yo0 * exp(-max(0.0, float64(so.tActOx)) / tk)
  let rTot = rf + rox
  let fv1 =
    if rTot <= 1e-30: fv0
    else: clamp(fvMax * (rf / rTot) + (fv0 - fvMax * (rf / rTot)) * exp(-rTot * dtF), 0.0, fvMax)
  (T(fv1), T(yf1), T(yo1), T(qComb))


# ==============================================================================
# v1.15.0: Slice 33 Lazy Cavitation Acoustic Telemetry SoA & Morton Permutation
# ==============================================================================

type
  PbfCavitationTelemetry*[T: SomeFloat] = object
    acImpulseSigned*: seq[T]
    eAcoustic*: seq[T]
    sPeak*: seq[T]
    tPeakRel*: seq[T]
    tmpAcImpulseSigned*: seq[T]
    tmpEAcoustic*: seq[T]
    tmpSPeak*: seq[T]
    tmpTPeakRel*: seq[T]

func ensurePbfCavitationTelemetry*[T: SomeFloat](
  tel: var PbfCavitationTelemetry[T];
  n: int;
) =
  ## Lazily allocates and zero-initializes per-particle cavitation acoustic telemetry arrays.
  if tel.acImpulseSigned.len != n:
    let old = tel.acImpulseSigned.len
    tel.acImpulseSigned.setLen(n)
    tel.eAcoustic.setLen(n)
    tel.sPeak.setLen(n)
    tel.tPeakRel.setLen(n)
    for i in old ..< n:
      tel.acImpulseSigned[i] = T(0)
      tel.eAcoustic[i] = T(0)
      tel.sPeak[i] = T(0)
      tel.tPeakRel[i] = T(0)

func clearPbfCavitationTelemetry*[T: SomeFloat](tel: var PbfCavitationTelemetry[T]) {.inline.} =
  for i in 0 ..< tel.acImpulseSigned.len:
    tel.acImpulseSigned[i] = T(0)
    tel.eAcoustic[i] = T(0)
    tel.sPeak[i] = T(0)
    tel.tPeakRel[i] = T(0)

func permutePbfCavitationTelemetry*[T: SomeFloat](
  tel: var PbfCavitationTelemetry[T];
  order: openArray[int];
) =
  ## Zero-steady-state-alloc Morton permutation of per-particle acoustic telemetry arrays.
  let n = tel.acImpulseSigned.len
  if n == 0 or order.len < n: return
  if tel.tmpAcImpulseSigned.len < n: tel.tmpAcImpulseSigned.setLen(n)
  if tel.tmpEAcoustic.len < n: tel.tmpEAcoustic.setLen(n)
  if tel.tmpSPeak.len < n: tel.tmpSPeak.setLen(n)
  if tel.tmpTPeakRel.len < n: tel.tmpTPeakRel.setLen(n)
  for i in 0 ..< n:
    let src = order[i]
    tel.tmpAcImpulseSigned[i] = tel.acImpulseSigned[src]
    tel.tmpEAcoustic[i] = tel.eAcoustic[src]
    tel.tmpSPeak[i] = tel.sPeak[src]
    tel.tmpTPeakRel[i] = tel.tPeakRel[src]
  for i in 0 ..< n:
    tel.acImpulseSigned[i] = tel.tmpAcImpulseSigned[i]
    tel.eAcoustic[i] = tel.tmpEAcoustic[i]
    tel.sPeak[i] = tel.tmpSPeak[i]
    tel.tPeakRel[i] = tel.tmpTPeakRel[i]


# ==============================================================================
# Slice 34: Lazy Morton-Permuted 2-Step Species SoA & Deterministic 2-Pass
#           Flux-Limited Upwind Soot Thermophoresis Kernel
# ==============================================================================

type
  PbfTwoStepSpeciesSoa*[T: SomeFloat] = object
    fuelFrac*, oxFrac*, coFrac*, co2Frac*, h2oFrac*, combHeatJ*: seq[T]
    tmpFuel*, tmpOx*, tmpCo*, tmpCo2*, tmpH2o*, tmpCombHeatJ*: seq[T]

  PbfThermophoresisScratch*[T: SomeFloat] = object
    phi*, fvNext*: seq[T]

proc ensurePbfTwoStepSpecies*[T: SomeFloat](s: var PbfTwoStepSpeciesSoa[T]; n: int) =
  template growZero(a: var seq[T]) =
    if a.len != n:
      let old = a.len
      a.setLen(n)
      for i in old ..< n: a[i] = T(0)
  growZero(s.fuelFrac); growZero(s.oxFrac)
  growZero(s.coFrac); growZero(s.co2Frac); growZero(s.h2oFrac)
  growZero(s.combHeatJ)

proc permutePbfTwoStepSpecies*[T: SomeFloat](s: var PbfTwoStepSpeciesSoa[T]; order: openArray[int]) =
  let n = order.len
  if s.coFrac.len != n: return
  template perm(a, tmp: var seq[T]) =
    if tmp.len < n: tmp.setLen(n)
    for i in 0 ..< n: tmp[i] = a[order[i]]
    for i in 0 ..< n: a[i] = tmp[i]
  perm(s.fuelFrac, s.tmpFuel)
  perm(s.oxFrac, s.tmpOx)
  perm(s.coFrac, s.tmpCo)
  perm(s.co2Frac, s.tmpCo2)
  perm(s.h2oFrac, s.tmpH2o)
  perm(s.combHeatJ, s.tmpCombHeatJ)

proc stepPbfFluxLimitedUpwindThermophoresis*[T: SomeFloat](
  fv: var openArray[T];
  vol: openArray[T];
  csrOff, csrIdx: openArray[int32];
  pairRateU: openArray[T];
  wallOutRate: openArray[T];
  dt: T;
  scratch: var PbfThermophoresisScratch[T];
  wallFoulVol: var openArray[T];
) =
  ## Deterministic 2-pass flux-limited upwind update guaranteeing unconditional fv >= 0
  ## and exact discrete soot volume conservation: sum(vol * fv) + sum(wallFoulVol) == const.
  let n = fv.len
  if n == 0 or dt <= T(0): return
  if scratch.phi.len < n: scratch.phi.setLen(n)
  if scratch.fvNext.len < n: scratch.fvNext.setLen(n)
  let dt64 = float64(dt)
  for i in 0 ..< n:
    var outRate = 0.0
    for e in int(csrOff[i]) ..< int(csrOff[i + 1]):
      let u = float64(pairRateU[e])
      if u > 0.0: outRate += u
    if i < wallOutRate.len and wallOutRate[i] > T(0):
      outRate += float64(wallOutRate[i])
    let denom = dt64 * outRate
    let vi = max(float64(vol[i]), 1e-30)
    scratch.phi[i] = if denom > vi: T(vi / denom) else: T(1)
  for i in 0 ..< n:
    var netVol = 0.0
    for e in int(csrOff[i]) ..< int(csrOff[i + 1]):
      let j = int(csrIdx[e])
      let u = float64(pairRateU[e])
      if u > 0.0:
        netVol -= dt64 * float64(scratch.phi[i]) * u * float64(fv[i])
      elif u < 0.0:
        netVol -= dt64 * float64(scratch.phi[j]) * u * float64(fv[j])
    if i < wallOutRate.len and wallOutRate[i] > T(0):
      let dep = dt64 * float64(scratch.phi[i]) * float64(wallOutRate[i]) * float64(fv[i])
      netVol -= dep
      if i < wallFoulVol.len:
        wallFoulVol[i] = wallFoulVol[i] + T(dep)
    let vi = max(float64(vol[i]), 1e-30)
    scratch.fvNext[i] = T(max(0.0, float64(fv[i]) + netVol / vi))
  for i in 0 ..< n:
    fv[i] = scratch.fvNext[i]

# ==============================================================================
# Slice 35 (v1.17.0): Bjerknes Lazy Morton-Permuted SoA & 2-Pass Wall Burn-Off
# ==============================================================================

type
  PbfBjerknesSoa*[T: SomeFloat] = object
    cavVdotMean*, cavSMeanPrev*: seq[T]
    tmpVdot*, tmpSMean*: seq[T]

  PbfWallBurnOffScratch* = object
    wWsum*, wYO2*, wMO2Avail*, wDmReq*, fPhi*: seq[float64]

proc ensurePbfBjerknesSoa*[T: SomeFloat](s: var PbfBjerknesSoa[T]; n: int) =
  template growZero(a: var seq[T]) =
    if a.len != n:
      let old = a.len
      a.setLen(n)
      for i in old ..< n: a[i] = T(0)
  growZero(s.cavVdotMean)
  growZero(s.cavSMeanPrev)

proc permutePbfBjerknesSoa*[T: SomeFloat](s: var PbfBjerknesSoa[T]; order: openArray[int]) =
  let n = order.len
  if s.cavVdotMean.len != n: return
  template perm(a, tmp: var seq[T]) =
    if tmp.len < n: tmp.setLen(n)
    for i in 0 ..< n: tmp[i] = a[order[i]]
    for i in 0 ..< n: a[i] = tmp[i]
  perm(s.cavVdotMean, s.tmpVdot)
  perm(s.cavSMeanPrev, s.tmpSMean)

proc stepPbfTwoPassWallBurnOff*[T: SomeFloat](
  fMass: openArray[T];
  fYO2: var openArray[T];
  fCo: var openArray[T];
  fCo2: var openArray[T];
  fCombHeatJ: var openArray[T];
  sbOff, sbIdx: openArray[int32];
  sbW: openArray[float64];
  wFoulVol: var openArray[T];
  wMDotRaw: openArray[float64];
  wNuO2, wNuCo, wNuCo2, wDhOx: openArray[float64];
  rhoCarbon, dt: float64;
  scratch: var PbfWallBurnOffScratch;
) =
  ## Deterministic 2-pass i -> b wall soot burn-off with exact C/O/energy conservation
  ## and unconditional O2 & soot positivity (zero steady-state allocations).
  let nf = fMass.len
  let ns = wFoulVol.len
  if nf == 0 or ns == 0 or dt <= 0.0: return
  template ensureLen(a: var seq[float64]; n: int) =
    if a.len != n: a.setLen(n)
  ensureLen(scratch.wWsum, ns)
  ensureLen(scratch.wYO2, ns)
  ensureLen(scratch.wMO2Avail, ns)
  ensureLen(scratch.wDmReq, ns)
  ensureLen(scratch.fPhi, nf)
  for b in 0 ..< ns:
    scratch.wWsum[b] = 0.0; scratch.wYO2[b] = 0.0; scratch.wMO2Avail[b] = 0.0
  for i in 0 ..< nf:
    let yO = max(float64(fYO2[i]), 0.0)
    let mO = float64(fMass[i]) * yO
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      scratch.wWsum[b] += sbW[e]
      scratch.wYO2[b] += sbW[e] * yO
      scratch.wMO2Avail[b] += mO
  let rhoC = max(rhoCarbon, 1.0)
  for b in 0 ..< ns:
    let vS = float64(wFoulVol[b])
    if vS <= 0.0 or scratch.wWsum[b] <= 1e-30 or wMDotRaw[b] <= 0.0 or scratch.wMO2Avail[b] <= 1e-30:
      scratch.wDmReq[b] = 0.0
    else:
      let x = (wNuO2[b] * wMDotRaw[b] / scratch.wMO2Avail[b]) * dt
      let fac = if x < 1e-6: 1.0 - 0.5 * x else: (if x > 700.0: 1.0 / x else: (1.0 - exp(-x)) / x)
      scratch.wDmReq[b] = min(rhoC * vS, max(wMDotRaw[b] * dt * fac, 0.0))
  for i in 0 ..< nf:
    var drawO2 = 0.0
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      if scratch.wWsum[b] > 1e-30 and scratch.wDmReq[b] > 0.0:
        drawO2 += (sbW[e] / scratch.wWsum[b]) * scratch.wDmReq[b] * wNuO2[b]
    let mO2I = float64(fMass[i]) * max(float64(fYO2[i]), 0.0)
    scratch.fPhi[i] = if drawO2 > mO2I and drawO2 > 1e-30: mO2I / drawO2 else: 1.0
  let invRhoC = 1.0 / rhoC
  for i in 0 ..< nf:
    let phiI = scratch.fPhi[i]
    let invM = 1.0 / max(float64(fMass[i]), 1e-30)
    var dO2 = 0.0; var dCo = 0.0; var dCo2 = 0.0; var qJ = 0.0
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      if scratch.wWsum[b] > 1e-30 and scratch.wDmReq[b] > 0.0:
        let dmC = (sbW[e] / scratch.wWsum[b]) * scratch.wDmReq[b] * phiI
        dO2 += dmC * wNuO2[b]; dCo += dmC * wNuCo[b]; dCo2 += dmC * wNuCo2[b]; qJ += dmC * wDhOx[b]
        wFoulVol[b] = T(max(0.0, float64(wFoulVol[b]) - dmC * invRhoC))
    if dO2 > 0.0 or qJ > 0.0:
      fYO2[i] = T(max(0.0, float64(fYO2[i]) - dO2 * invM))
      fCo[i] = T(float64(fCo[i]) + dCo * invM)
      fCo2[i] = T(float64(fCo2[i]) + dCo2 * invM)
      fCombHeatJ[i] = T(float64(fCombHeatJ[i]) + qJ)

# ============================================================================
# Slice 36 (v1.18.0): Deterministic 2-Pass Wall-Cake Spallation & Re-Entrainment
# ============================================================================

type
  PbfWallSpallationScratch* = object
    wWsum*: seq[float64]
    fPhi*: seq[float64]

func applyPbfWallSpallationExchange*[T: SomeFloat](
  fMass, fVol: openArray[T];
  fVel: var openArray[PbfVec3[T]];
  fSootFv, fPartFv: var openArray[T];
  wFoulVol: var openArray[T];
  sbOff, sbIdx: openArray[int32];
  sbW: openArray[float64];
  wDvSootReq, wDvPartReq: openArray[float64];
  rhoCarbon, fvCap: float64;
  applyDragImpulse: bool;
  scratch: var PbfWallSpallationScratch;
) =
  ## Deterministic 2-pass i -> b wall-cake spallation re-entrainment with fvCap
  ## capacity limiting, exact discrete solid-volume conservation, and full
  ## pre-step inertial-mass entrainment drag (zero steady-state allocations).
  let nf = fMass.len
  let ns = wFoulVol.len
  if nf == 0 or ns == 0: return
  if scratch.wWsum.len != ns: scratch.wWsum.setLen(ns)
  if scratch.fPhi.len != nf: scratch.fPhi.setLen(nf)
  for b in 0 ..< ns: scratch.wWsum[b] = 0.0
  for i in 0 ..< nf:
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      scratch.wWsum[b] += sbW[e]
  let capClamped = clamp(fvCap, 1e-6, 0.999)
  let hasPart = fPartFv.len == nf
  for i in 0 ..< nf:
    var inTot = 0.0
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      let ws = scratch.wWsum[b]
      if ws > 1e-30:
        inTot += (sbW[e] / ws) * (max(wDvSootReq[b], 0.0) + max(wDvPartReq[b], 0.0))
    if inTot <= 0.0:
      scratch.fPhi[i] = 1.0
    else:
      let curFv = float64(fSootFv[i]) + (if hasPart: float64(fPartFv[i]) else: 0.0)
      let vi = max(float64(fVol[i]), 1e-18)
      scratch.fPhi[i] = min(1.0, (vi * max(0.0, capClamped - curFv)) / inTot)
  let rhoC = max(rhoCarbon, 1.0)
  for i in 0 ..< nf:
    let phi = scratch.fPhi[i]
    if phi <= 0.0: continue
    var dS = 0.0; var dP = 0.0
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      let ws = scratch.wWsum[b]
      if ws > 1e-30:
        let frac = (sbW[e] / ws) * phi
        let dsB = frac * max(wDvSootReq[b], 0.0)
        let dpB = frac * max(wDvPartReq[b], 0.0)
        dS += dsB; dP += dpB
        wFoulVol[b] = T(max(0.0, float64(wFoulVol[b]) - (dsB + dpB)))
    let dTot = dS + dP
    if dTot <= 0.0: continue
    let vi = max(float64(fVol[i]), 1e-18)
    let mi = max(float64(fMass[i]), 1e-18)
    let curFv = float64(fSootFv[i]) + (if hasPart: float64(fPartFv[i]) else: 0.0)
    let mOld = mi + rhoC * vi * curFv
    fSootFv[i] = T(float64(fSootFv[i]) + dS / vi)
    if hasPart:
      fPartFv[i] = T(float64(fPartFv[i]) + dP / vi)
    else:
      fSootFv[i] = T(float64(fSootFv[i]) + dP / vi)
    if applyDragImpulse:
      let scale = T(mOld / (mOld + rhoC * dTot))
      fVel[i] = fVel[i] * scale

# =============================================================================
# Slice 37 (v1.19.0): Deterministic 2-Pass Upwind SPH Flake Drift & Re-Deposition
# =============================================================================

type
  PbfFlakeDriftScratch* = object
    scale*: seq[float64]
    wallDepI*: seq[float64]
    newAlpha*: seq[float64]

func pbfWendlandC2W(r2, h: float64): float64 {.inline.} =
  let h2 = h * h
  if r2 >= h2 or h <= 0.0: return 0.0
  let q = sqrt(r2) / h
  let omq = 1.0 - q
  let omq2 = omq * omq
  (21.0 / (2.0 * PI * h * h * h)) * omq2 * omq2 * (1.0 + 4.0 * q)

func pbfWendlandC2GradOverR(r2, h: float64): float64 {.inline.} =
  let h2 = h * h
  if r2 >= h2 or r2 <= 1e-24 or h <= 0.0: return 0.0
  let q = sqrt(r2) / h
  let omq = 1.0 - q
  let sigma = 21.0 / (2.0 * PI * h * h * h)
  sigma * (20.0 * omq * omq * omq) / (h * h)

func applyPbfFlakeDriftExchange*[T: SomeFloat](
  fPos: openArray[PbfVec3[T]];
  fVol: openArray[T];
  vpm: openArray[PbfVec3[T]];
  alpha: var openArray[T];
  wPos, wNormal: openArray[PbfVec3[T]];
  wArea: openArray[T];
  wTurbDepVel, wStickProb: openArray[float64];
  wFoulVol: var openArray[T];
  ffOff, ffIdx, sbOff, sbIdx: openArray[int32];
  h, dt: float64;
  enableRedeposition: bool;
  scratch: var PbfFlakeDriftScratch;
) =
  ## Deterministic 2-pass upwind SPH drift-flux & wall re-deposition operator
  ## with a single unified positivity-preserving flux limiter over fluid-fluid
  ## and fluid-wall outflows (exact discrete volume conservation, 0 B steady-state allocs).
  let nf = fPos.len
  let ns = wPos.len
  if nf == 0 or dt <= 0.0 or h <= 0.0: return
  if scratch.scale.len != nf: scratch.scale.setLen(nf)
  if scratch.wallDepI.len != nf: scratch.wallDepI.setLen(nf)
  if scratch.newAlpha.len != nf: scratch.newAlpha.setLen(nf)

  # Pass 1: total fluid-fluid + fluid-wall outflow & unified positivity limiter
  for i in 0 ..< nf:
    let ai = max(float64(alpha[i]), 0.0)
    let vi = max(float64(fVol[i]), 1e-18)
    if ai <= 0.0:
      scratch.scale[i] = 1.0
      scratch.wallDepI[i] = 0.0
      continue
    var outFluid = 0.0
    for e in int(ffOff[i]) ..< int(ffOff[i + 1]):
      let j = int(ffIdx[e])
      let dx = float64(fPos[j].x) - float64(fPos[i].x)
      let dy = float64(fPos[j].y) - float64(fPos[i].y)
      let dz = float64(fPos[j].z) - float64(fPos[i].z)
      let wgr = pbfWendlandC2GradOverR(dx * dx + dy * dy + dz * dz, h)
      if wgr <= 0.0: continue
      let vx = 0.5 * (float64(vpm[i].x) + float64(vpm[j].x))
      let vy = 0.5 * (float64(vpm[i].y) + float64(vpm[j].y))
      let vz = 0.5 * (float64(vpm[i].z) + float64(vpm[j].z))
      let uij = 2.0 * vi * float64(fVol[j]) * wgr * (vx * dx + vy * dy + vz * dz)
      if uij > 0.0:
        outFluid += uij * ai
    var outWall = 0.0
    if enableRedeposition and ns > 0 and sbOff.len == nf + 1:
      var wSum = 0.0
      for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
        let b = int(sbIdx[e])
        let dx = float64(wPos[b].x) - float64(fPos[i].x)
        let dy = float64(wPos[b].y) - float64(fPos[i].y)
        let dz = float64(wPos[b].z) - float64(fPos[i].z)
        wSum += pbfWendlandC2W(dx * dx + dy * dy + dz * dz, h)
      if wSum > 1e-30:
        for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
          let b = int(sbIdx[e])
          let dx = float64(wPos[b].x) - float64(fPos[i].x)
          let dy = float64(wPos[b].y) - float64(fPos[i].y)
          let dz = float64(wPos[b].z) - float64(fPos[i].z)
          let w = pbfWendlandC2W(dx * dx + dy * dy + dz * dz, h)
          if w <= 0.0: continue
          let vn = -(float64(vpm[i].x) * float64(wNormal[b].x) +
                     float64(vpm[i].y) * float64(wNormal[b].y) +
                     float64(vpm[i].z) * float64(wNormal[b].z))
          let vDep = max(vn, 0.0) + max(wTurbDepVel[b], 0.0)
          outWall += (w / wSum) * float64(wArea[b]) * vDep * clamp(wStickProb[b], 0.0, 1.0) * ai
    let outTot = outFluid + outWall
    let capVol = vi * ai
    let sc = if dt * outTot > capVol and outTot > 1e-30: capVol / (dt * outTot) else: 1.0
    scratch.scale[i] = sc
    scratch.wallDepI[i] = dt * outWall * sc

  # Pass 2a: conservative fluid-fluid upwind update
  for i in 0 ..< nf:
    let ai = max(float64(alpha[i]), 0.0)
    let vi = max(float64(fVol[i]), 1e-18)
    var netVol = -scratch.wallDepI[i]
    for e in int(ffOff[i]) ..< int(ffOff[i + 1]):
      let j = int(ffIdx[e])
      let dx = float64(fPos[j].x) - float64(fPos[i].x)
      let dy = float64(fPos[j].y) - float64(fPos[i].y)
      let dz = float64(fPos[j].z) - float64(fPos[i].z)
      let wgr = pbfWendlandC2GradOverR(dx * dx + dy * dy + dz * dz, h)
      if wgr <= 0.0: continue
      let vx = 0.5 * (float64(vpm[i].x) + float64(vpm[j].x))
      let vy = 0.5 * (float64(vpm[i].y) + float64(vpm[j].y))
      let vz = 0.5 * (float64(vpm[i].z) + float64(vpm[j].z))
      let uij = 2.0 * vi * float64(fVol[j]) * wgr * (vx * dx + vy * dy + vz * dz)
      if uij > 0.0:
        netVol -= dt * uij * ai * scratch.scale[i]
      elif uij < 0.0:
        let aj = max(float64(alpha[j]), 0.0)
        netVol += dt * (-uij) * aj * scratch.scale[j]
    scratch.newAlpha[i] = max(0.0, ai + netVol / vi)

  for i in 0 ..< nf:
    alpha[i] = T(scratch.newAlpha[i])

  # Pass 2b: canonical deterministic wall scatter into wFoulVol
  if enableRedeposition and ns > 0 and sbOff.len == nf + 1:
    for i in 0 ..< nf:
      let dW = scratch.wallDepI[i]
      if dW <= 0.0: continue
      var wSum = 0.0
      for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
        let b = int(sbIdx[e])
        let dx = float64(wPos[b].x) - float64(fPos[i].x)
        let dy = float64(wPos[b].y) - float64(fPos[i].y)
        let dz = float64(wPos[b].z) - float64(fPos[i].z)
        wSum += pbfWendlandC2W(dx * dx + dy * dy + dz * dz, h)
      if wSum <= 1e-30: continue
      var depSum = 0.0
      for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
        let b = int(sbIdx[e])
        let dx = float64(wPos[b].x) - float64(fPos[i].x)
        let dy = float64(wPos[b].y) - float64(fPos[i].y)
        let dz = float64(wPos[b].z) - float64(fPos[i].z)
        let w = pbfWendlandC2W(dx * dx + dy * dy + dz * dz, h)
        if w <= 0.0: continue
        let vn = -(float64(vpm[i].x) * float64(wNormal[b].x) +
                   float64(vpm[i].y) * float64(wNormal[b].y) +
                   float64(vpm[i].z) * float64(wNormal[b].z))
        let vDep = max(vn, 0.0) + max(wTurbDepVel[b], 0.0)
        depSum += (w / wSum) * float64(wArea[b]) * vDep * clamp(wStickProb[b], 0.0, 1.0)
      if depSum <= 1e-30: continue
      for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
        let b = int(sbIdx[e])
        let dx = float64(wPos[b].x) - float64(fPos[i].x)
        let dy = float64(wPos[b].y) - float64(fPos[i].y)
        let dz = float64(wPos[b].z) - float64(fPos[i].z)
        let w = pbfWendlandC2W(dx * dx + dy * dy + dz * dz, h)
        if w <= 0.0: continue
        let vn = -(float64(vpm[i].x) * float64(wNormal[b].x) +
                   float64(vpm[i].y) * float64(wNormal[b].y) +
                   float64(vpm[i].z) * float64(wNormal[b].z))
        let vDep = max(vn, 0.0) + max(wTurbDepVel[b], 0.0)
        let contrib = (w / wSum) * float64(wArea[b]) * vDep * clamp(wStickProb[b], 0.0, 1.0)
        wFoulVol[b] = T(float64(wFoulVol[b]) + dW * (contrib / depSum))

# =============================================================================
# Slice 38 (v1.20.0): Deterministic 2-Pass Packing-Limited Shields Bed Resuspension
# =============================================================================

const PbfMaxBedBins* = 4

type
  PbfBedResuspensionScratch* = object
    wWsum*: seq[float64]
    fReqSum*: seq[float64]
    fScale*: seq[float64]

func applyPbfShieldsBedPickup*[T: SomeFloat](
  fVol: openArray[T];
  fAlpha: var openArray[T];
  fAlphaBins: var openArray[array[PbfMaxBedBins, T]];
  bedBins: var openArray[array[PbfMaxBedBins, T]];
  bedTotal: var openArray[T];
  bedReq: openArray[array[PbfMaxBedBins, float64]];
  sbOff, sbIdx: openArray[int32];
  sbW: openArray[float64];
  nBins: int;
  alphaPack: float64;
  scratch: var PbfBedResuspensionScratch;
) =
  ## Deterministic 2-pass bed -> fluid pickup in canonical fluid order.
  ## `bedReq[b][k]` is the requested pickup solid volume for boundary patch b, bin k.
  ## Pass 1 accumulates kernel-weighted requests per fluid particle and computes a
  ## packing-headroom scale so fAlpha stays <= alphaPack; pass 2 transfers the exact
  ## scaled volume out of `bedBins` / `bedTotal` into `fAlphaBins` / `fAlpha`.
  ## Supports nBins == 1 (updates fAlpha only) and nBins >= 2 (updates bins too).
  let nf = fAlpha.len
  let ns = bedBins.len
  let nb = clamp(nBins, 1, PbfMaxBedBins)
  if nf == 0 or ns == 0 or sbOff.len != nf + 1: return
  if scratch.wWsum.len != ns: scratch.wWsum.setLen(ns)
  if scratch.fReqSum.len != nf: scratch.fReqSum.setLen(nf)
  if scratch.fScale.len != nf: scratch.fScale.setLen(nf)
  for b in 0 ..< ns: scratch.wWsum[b] = 0.0
  for i in 0 ..< nf:
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      scratch.wWsum[int(sbIdx[e])] += sbW[e]
  let useBins = nb > 1 and fAlphaBins.len == nf
  let cap = clamp(alphaPack, 1e-6, 0.999)
  for i in 0 ..< nf:
    var req = 0.0
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      let ws = scratch.wWsum[b]
      if ws > 1e-30:
        var reqB = 0.0
        for k in 0 ..< nb: reqB += max(bedReq[b][k], 0.0)
        req += (sbW[e] / ws) * reqB
    scratch.fReqSum[i] = req
    let vi = max(float64(fVol[i]), 1e-18)
    let headroom = max(0.0, (cap - max(float64(fAlpha[i]), 0.0)) * vi)
    scratch.fScale[i] = if req > headroom and req > 1e-30: headroom / req else: 1.0
  for i in 0 ..< nf:
    let vi = max(float64(fVol[i]), 1e-18)
    var dvTot = 0.0
    for e in int(sbOff[i]) ..< int(sbOff[i + 1]):
      let b = int(sbIdx[e])
      let ws = scratch.wWsum[b]
      if ws <= 1e-30: continue
      let frac = (sbW[e] / ws) * scratch.fScale[i]
      for k in 0 ..< nb:
        let avail = max(float64(bedBins[b][k]), 0.0)
        let dv = min(max(bedReq[b][k], 0.0) * frac, avail)
        if dv <= 0.0: continue
        bedBins[b][k] = T(avail - dv)
        if bedTotal.len == ns:
          bedTotal[b] = T(max(0.0, float64(bedTotal[b]) - dv))
        if useBins:
          fAlphaBins[i][k] = T(float64(fAlphaBins[i][k]) + dv / vi)
        dvTot += dv
    if dvTot > 0.0:
      fAlpha[i] = T(float64(fAlpha[i]) + dvTot / vi)
