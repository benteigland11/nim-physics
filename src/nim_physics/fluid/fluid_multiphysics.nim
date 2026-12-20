## Layer 6 Multi-Physics Fluid Coupling:
## - Two-way XPBD-PBF Fluid <-> Soft Body (tet meshes & cloth) coupling
## - Two-way XPBD-PBF Fluid <-> Articulation (Featherstone ABA) coupling
##
## Features:
## - Barycentric Akinci boundary sampling on deformable surfaces (triangle centroid or vertex)
## - Configurable hydrodynamic inset policy (default 0.5 * particleSpacing for volumetric
##   tet meshes and rigid/articulated links; 0.0 for thin cloth shells)
## - Thread-safe read-only precomputed 6x6 K_L and full LxL cross-link K_{b,a} spatial
##   inverse inertia for Articulation[T]
## - Bitwise-identical serial vs T = 1, 2, 4, 8 parallel execution via ForkJoinPool
## - Zero steady-state heap allocations under ARC and ORC

import std/[math, algorithm]
import ../math/[vec3, quat, transform]
import ../parallel/pool
import ../dynamics/[spatial, articulation]
import ../soft/[soft_body, xpbd]
import ./kernels
import ./boundary
import ./pbf_solver

# ===========================================================================
# Part 1: Two-Way Fluid <-> Soft Body Coupling
# ===========================================================================

type
  SoftSampleKind* = enum
    sskTriCentroid    ## Default: 1 sample per surface triangle (weights 1/3, 1/3, 1/3)
    sskVertex         ## 1 sample per surface vertex

  SoftFluidBinding*[T: SomeFloat] = object
    kind*: SoftSampleKind
    triVerts*: seq[array[3, int32]]   ## Surface vertex indices per sample
    baryWeights*: seq[array[3, T]]    ## Barycentric weights summing to 1
    restPsi*: seq[T]                  ## Akinci rest boundary mass Psi_b
    insetDistance*: T                 ## Default: 0.5 * particleSpacing (tet) or 0.0 (cloth)
    sampleTetIdx*: seq[int32]         ## Slice 25: owning tet index in sb.tets (-1 for cloth/shells)

  FluidSoftCoupler*[T: SomeFloat] = object
    bindings*: seq[SoftFluidBinding[T]]
    dbPos*: seq[Vec3[T]]
    dbPsi*: seq[T]
    dbBodyIdx*: seq[int32]
    dbSampleIdx*: seq[int32]
    dynGrid*: FluidHashGrid[T]
    dynGridInit*: bool

  SoftBodyView[T: SomeFloat] = object
    invMass: ptr UncheckedArray[T]
    triVerts: ptr UncheckedArray[array[3, int32]]
    baryWeights: ptr UncheckedArray[array[3, T]]

  SoftPassACtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, wSelf: T
    alphaTilde, relaxEps: T
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]
    dbBodyIdx: ptr UncheckedArray[int32]
    dbSampleIdx: ptr UncheckedArray[int32]
    bodyViews: ptr UncheckedArray[SoftBodyView[T]]

proc initFluidSoftCoupler*[T: SomeFloat](): FluidSoftCoupler[T] =
  FluidSoftCoupler[T](
    bindings: @[],
    dbPos: @[],
    dbPsi: @[],
    dbBodyIdx: @[],
    dbSampleIdx: @[],
    dynGridInit: false,
  )

func computeSoftCentroid[T: SomeFloat](sb: SoftBody[T]): Vec3[T] {.inline.} =
  if sb.localPos.len == 0:
    return sb.origin
  var acc = zeroVec3[T]()
  for i in 0 ..< sb.localPos.len:
    acc = acc + sb.localPos[i]
  sb.origin + acc * (T(1) / T(sb.localPos.len))

func computeTriInsetOffset[T: SomeFloat](
  p0, p1, p2, centroid: Vec3[T];
  insetDistance: T;
): Vec3[T] {.inline.} =
  if insetDistance <= T(0):
    return zeroVec3[T]()
  let nRaw = cross(p1 - p0, p2 - p0)
  let nLen = length(nRaw)
  let epsN = when T is float32: T(1e-7) else: T(1e-12)
  if nLen <= epsN:
    return zeroVec3[T]()
  var nUnit = nRaw * (T(1) / nLen)
  let mid = (p0 + p1 + p2) * (T(1) / T(3))
  # Ensure nUnit points outward from centroid so -nUnit points inward
  if dot(nUnit, mid - centroid) < T(0):
    nUnit = -nUnit
  -nUnit * insetDistance

func extractTetSurfaceTris[T: SomeFloat](sb: SoftBody[T]): seq[array[3, int32]] =
  ## Extracts exterior boundary surface triangles from a tetrahedral mesh (faces belonging
  ## to exactly one tetrahedron). Used automatically when `sb.tris` is empty.
  let nTets = sb.tets.len
  if nTets == 0:
    return @[]
  type FaceRec = object
    k0, k1, k2: int32
    tri: array[3, int32]
  var faces = newSeqOfCap[FaceRec](nTets * 4)
  for ti in 0 ..< nTets:
    let v = sb.tets[ti].v
    const localFaces = [
      [0, 2, 1],
      [0, 1, 3],
      [1, 2, 3],
      [0, 3, 2],
    ]
    for lf in localFaces:
      let a = v[lf[0]]
      let b = v[lf[1]]
      let c = v[lf[2]]
      var s0 = a
      var s1 = b
      var s2 = c
      if s0 > s1: swap(s0, s1)
      if s1 > s2: swap(s1, s2)
      if s0 > s1: swap(s0, s1)
      faces.add(FaceRec(k0: s0, k1: s1, k2: s2, tri: [a, b, c]))
  # Sort lexicographically by (k0, k1, k2)
  faces.sort(proc(x, y: FaceRec): int =
    if x.k0 != y.k0: return cmp(x.k0, y.k0)
    if x.k1 != y.k1: return cmp(x.k1, y.k1)
    cmp(x.k2, y.k2)
  )
  result = @[]
  var i = 0
  while i < faces.len:
    var j = i + 1
    while j < faces.len and
          faces[j].k0 == faces[i].k0 and
          faces[j].k1 == faces[i].k1 and
          faces[j].k2 == faces[i].k2:
      inc j
    if j - i == 1:
      result.add(faces[i].tri)
    i = j

proc buildSoftFluidBinding*[T: SomeFloat](
  sb: SoftBody[T];
  fluid: PbfFluidSystem[T];
  kind: SoftSampleKind = sskTriCentroid;
  insetDistance: T = T(-1);
): SoftFluidBinding[T] =
  ## Builds a barycentric Akinci surface binding for a volumetric tet-mesh or thin cloth
  ## `SoftBody[T]`. When `insetDistance < 0`, defaults to `0.5 * particleSpacing` for
  ## volumetric tet meshes and `0.0` for thin cloth shells.
  let effInset =
    if insetDistance >= T(0):
      insetDistance
    elif sb.tets.len > 0:
      T(0.5) * fluid.cfg.particleSpacing
    else:
      T(0)

  result.kind = kind
  result.insetDistance = effInset
  result.triVerts = @[]
  result.baryWeights = @[]
  result.sampleTetIdx = @[]

  let centroid = computeSoftCentroid(sb)
  var restPts: seq[Vec3[T]] = @[]

  let surfTris = if sb.tris.len > 0: sb.tris else: extractTetSurfaceTris(sb)

  case kind
  of sskTriCentroid:
    let third = T(1) / T(3)
    result.triVerts.setLen(surfTris.len)
    result.baryWeights.setLen(surfTris.len)
    restPts.setLen(surfTris.len)
    for t in 0 ..< surfTris.len:
      let tr = surfTris[t]
      result.triVerts[t] = tr
      result.baryWeights[t] = [third, third, third]
      let p0 = sb.origin + sb.localPos[tr[0]]
      let p1 = sb.origin + sb.localPos[tr[1]]
      let p2 = sb.origin + sb.localPos[tr[2]]
      let mid = (p0 + p1 + p2) * third
      let off = computeTriInsetOffset(p0, p1, p2, centroid, effInset)
      restPts[t] = mid + off
    result.sampleTetIdx.setLen(surfTris.len)
    for t in 0 ..< surfTris.len:
      result.sampleTetIdx[t] = -1'i32
    if sb.tets.len > 0:
      for t in 0 ..< surfTris.len:
        let tr = surfTris[t]
        let a = tr[0]; let b = tr[1]; let c = tr[2]
        for ti in 0 ..< sb.tets.len:
          let tv = sb.tets[ti].v
          let hasA = tv[0] == a or tv[1] == a or tv[2] == a or tv[3] == a
          let hasB = tv[0] == b or tv[1] == b or tv[2] == b or tv[3] == b
          let hasC = tv[0] == c or tv[1] == c or tv[2] == c or tv[3] == c
          if hasA and hasB and hasC:
            result.sampleTetIdx[t] = int32(ti)
            break
  of sskVertex:
    var seen = newSeq[bool](sb.localPos.len)
    var surfVerts: seq[int32] = @[]
    if surfTris.len > 0:
      for t in 0 ..< surfTris.len:
        let tr = surfTris[t]
        for k in 0 ..< 3:
          let vi = int(tr[k])
          if vi >= 0 and vi < seen.len and not seen[vi]:
            seen[vi] = true
            surfVerts.add(tr[k])
    else:
      for vi in 0 ..< sb.localPos.len:
        surfVerts.add(int32(vi))
    result.triVerts.setLen(surfVerts.len)
    result.baryWeights.setLen(surfVerts.len)
    restPts.setLen(surfVerts.len)
    for i in 0 ..< surfVerts.len:
      let vi = surfVerts[i]
      result.triVerts[i] = [vi, vi, vi]
      result.baryWeights[i] = [T(1), T(0), T(0)]
      var p = sb.origin + sb.localPos[vi]
      if effInset > T(0):
        let d = p - centroid
        let dl = length(d)
        if dl > effInset:
          p = p - d * (effInset / dl)
      restPts[i] = p
    result.sampleTetIdx.setLen(surfVerts.len)
    for i in 0 ..< surfVerts.len:
      result.sampleTetIdx[i] = -1'i32
    if sb.tets.len > 0:
      for i in 0 ..< surfVerts.len:
        let vi = surfVerts[i]
        for ti in 0 ..< sb.tets.len:
          let tv = sb.tets[ti].v
          if tv[0] == vi or tv[1] == vi or tv[2] == vi or tv[3] == vi:
            result.sampleTetIdx[i] = int32(ti)
            break

  result.restPsi = computeAkinciPsi(restPts, fluid.kernel, fluid.cfg.restDensity)

proc registerSoftBody*[T: SomeFloat](
  c: var FluidSoftCoupler[T];
  binding: SoftFluidBinding[T];
): int =
  ## Registers a soft-body binding with the coupler and pre-sizes flat dynamic boundary buffers.
  result = c.bindings.len
  c.bindings.add(binding)
  var total = 0
  for bi in 0 ..< c.bindings.len:
    total += c.bindings[bi].triVerts.len
  c.dbPos.setLen(total)
  c.dbPsi.setLen(total)
  c.dbBodyIdx.setLen(total)
  c.dbSampleIdx.setLen(total)

proc updateSoftDbPositions[T: SomeFloat](
  c: var FluidSoftCoupler[T];
  bodies: openArray[SoftBody[T]];
) =
  var flat = 0
  let nB = min(c.bindings.len, bodies.len)
  for bi in 0 ..< nB:
    let nS = c.bindings[bi].triVerts.len
    let inset = c.bindings[bi].insetDistance
    let kind = c.bindings[bi].kind
    let centroid = if inset > T(0): computeSoftCentroid(bodies[bi]) else: zeroVec3[T]()
    let orig = bodies[bi].origin
    for si in 0 ..< nS:
      let tr = c.bindings[bi].triVerts[si]
      let bw = c.bindings[bi].baryWeights[si]
      let p0 = orig + bodies[bi].localPos[tr[0]]
      let p1 = orig + bodies[bi].localPos[tr[1]]
      let p2 = orig + bodies[bi].localPos[tr[2]]
      var pos = p0 * bw[0] + p1 * bw[1] + p2 * bw[2]
      if inset > T(0):
        if kind == sskTriCentroid:
          pos = pos + computeTriInsetOffset(p0, p1, p2, centroid, inset)
        else:
          let d = pos - centroid
          let dl = length(d)
          if dl > inset:
            pos = pos - d * (inset / dl)
      c.dbPos[flat] = pos
      c.dbPsi[flat] = c.bindings[bi].restPsi[si]
      c.dbBodyIdx[flat] = int32(bi)
      c.dbSampleIdx[flat] = int32(si)
      inc flat

proc softPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## Thread-safe read-only Pass A computing density rho_i, exact shared-vertex generalized
  ## inverse mass S_i, and unilateral Lagrange multiplier delta dLam_i.
  let c = cast[ptr SoftPassACtx[T]](rawCtx)
  const MaxTouchedVerts = 32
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

    # Accumulate exact shared-vertex gradients g_{bi, v} on the stack (zero alloc)
    var tBody: array[MaxTouchedVerts, int32]
    var tVert: array[MaxTouchedVerts, int32]
    var tGrad: array[MaxTouchedVerts, Vec3[T]]
    var nTouched = 0

    for k in int(c.dbOff[i]) ..< int(c.dbOff[i + 1]):
      let b = int(c.dbIdx[k])
      let pb = c.dbPos[b]
      let rv = pi - pb
      let r = length(rv)
      let psiB = c.dbPsi[b]
      rhoI += psiB * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * (psiB * c.invRho0)
      gradI = gradI + g

      let bi = c.dbBodyIdx[b]
      let si = int(c.dbSampleIdx[b])
      let view = c.bodyViews[bi]
      let tr = view.triVerts[si]
      let bw = view.baryWeights[si]
      for mIdx in 0 ..< 3:
        let wv = bw[mIdx]
        if wv <= T(0):
          continue
        let vi = tr[mIdx]
        let invMv = view.invMass[vi]
        if invMv <= T(0):
          continue
        let gv = g * (-wv)
        var found = -1
        for t in 0 ..< nTouched:
          if tBody[t] == bi and tVert[t] == vi:
            found = t
            break
        if found >= 0:
          tGrad[found] = tGrad[found] + gv
        elif nTouched < MaxTouchedVerts:
          tBody[nTouched] = bi
          tVert[nTouched] = vi
          tGrad[nTouched] = gv
          inc nTouched
        else:
          sumG += invMv * lengthSq(gv)

    for t in 0 ..< nTouched:
      let invMv = c.bodyViews[tBody[t]].invMass[tVert[t]]
      sumG += invMv * lengthSq(tGrad[t])

    c.rho[i] = rhoI
    let Ci = rhoI * c.invRho0 - T(1)
    if Ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
      continue

    sumG += c.invM * lengthSq(gradI)
    let denom = sumG + c.alphaTilde + c.relaxEps
    var dl = -(Ci + c.alphaTilde * c.lam[i]) / denom
    if c.lam[i] + dl > T(0):
      dl = -c.lam[i]
    c.dLam[i] = dl

proc stepFluidWithSoftBodiesImpl[T: SomeFloat](
  f: var PbfFluidSystem[T];
  bodies: var openArray[SoftBody[T]];
  c: var FluidSoftCoupler[T];
  dt: T;
  poolPtr: ptr ForkJoinPool;
  useDihedralBend: bool;
) =
  let nf = f.pos.len
  if dt <= T(0):
    return
  let nB = min(c.bindings.len, bodies.len)
  if nf == 0:
    for bi in 0 ..< nB:
      var sCfg = defaultSoftSolverConfig[T]()
      sCfg.substeps = max(1, f.cfg.substeps)
      sCfg.useDihedralBend = useDihedralBend
      stepSoftBody(bodies[bi], dt, gravity = f.cfg.gravity, cfg = sCfg)
    return

  # Exact length sizing (Trap #1: prevent ghost particles in fluidGrid)
  if f.scratch.pred.len != nf:
    f.scratch.pred.setLen(nf)
    f.scratch.dp.setLen(nf)
    f.scratch.vort.setLen(nf)
    f.scratch.lam.setLen(nf)
    f.scratch.dLam.setLen(nf)
    f.scratch.rho.setLen(nf)
    f.scratch.vortMag.setLen(nf)
    f.scratch.ffCounts.setLen(nf)
    f.scratch.ffOff.setLen(nf + 1)
    f.scratch.sbCounts.setLen(nf)
    f.scratch.sbOff.setLen(nf + 1)
    f.scratch.dbCounts.setLen(nf)
    f.scratch.dbOff.setLen(nf + 1)

  f.refreshStaticGridIfDirty()
  if f.cfg.mortonSortInterval > 0 and (f.stepCounter mod f.cfg.mortonSortInterval) == 0:
    f.sortParticlesMorton()
  inc f.stepCounter

  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)
  let totalDb = c.dbPos.len
  if not c.dynGridInit or c.dynGrid.tableSize < max(256, totalDb * 2):
    c.dynGrid = initFluidHashGrid[T](f.kernel.h, max(256, totalDb))
    c.dynGridInit = true

  let nSub = max(1, f.cfg.substeps)
  let nIter = max(1, f.cfg.iterations)
  let subDt = dt / T(nSub)
  let invSubDt = T(1) / subDt
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let m = f.particleMass
  let invM = f.invParticleMass
  let rho0 = f.cfg.restDensity
  let invRho0 = T(1) / rho0
  let wSelf = f.kernel.wZero
  let omega = f.cfg.jacobiOmega
  let hasStatic = f.staticBoundaryPos.len > 0
  let hasDyn = totalDb > 0
  let h = f.kernel.h
  let minRho = rho0 * T(0.5)
  let vol0 = m * invRho0
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)

  # Stack-allocated views for up to 64 soft bodies (zero heap allocation)
  const MaxStackBodies = 64
  var stackViews: array[MaxStackBodies, SoftBodyView[T]]
  var heapViews: seq[SoftBodyView[T]]
  var viewsPtr: ptr UncheckedArray[SoftBodyView[T]] = nil
  if nB > 0:
    if nB <= MaxStackBodies:
      for bi in 0 ..< nB:
        stackViews[bi] = SoftBodyView[T](
          invMass: if bodies[bi].invMass.len > 0: cast[ptr UncheckedArray[T]](addr bodies[bi].invMass[0]) else: nil,
          triVerts: if c.bindings[bi].triVerts.len > 0: cast[ptr UncheckedArray[array[3, int32]]](addr c.bindings[bi].triVerts[0]) else: nil,
          baryWeights: if c.bindings[bi].baryWeights.len > 0: cast[ptr UncheckedArray[array[3, T]]](addr c.bindings[bi].baryWeights[0]) else: nil,
        )
      viewsPtr = cast[ptr UncheckedArray[SoftBodyView[T]]](addr stackViews[0])
    else:
      heapViews.setLen(nB)
      for bi in 0 ..< nB:
        heapViews[bi] = SoftBodyView[T](
          invMass: if bodies[bi].invMass.len > 0: cast[ptr UncheckedArray[T]](addr bodies[bi].invMass[0]) else: nil,
          triVerts: if c.bindings[bi].triVerts.len > 0: cast[ptr UncheckedArray[array[3, int32]]](addr c.bindings[bi].triVerts[0]) else: nil,
          baryWeights: if c.bindings[bi].baryWeights.len > 0: cast[ptr UncheckedArray[array[3, T]]](addr c.bindings[bi].baryWeights[0]) else: nil,
        )
      viewsPtr = cast[ptr UncheckedArray[SoftBodyView[T]]](addr heapViews[0])

  for _ in 0 ..< nSub:
    # 1. Predict fluid & soft-body positions
    for i in 0 ..< nf:
      f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
      f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
      f.scratch.lam[i] = T(0)
    if f.cfg.enableDomainClamp:
      let dMin = f.cfg.domainMin
      let dMax = f.cfg.domainMax
      for i in 0 ..< nf:
        f.scratch.pred[i] = vec3(
          clamp(f.scratch.pred[i].x, dMin.x, dMax.x),
          clamp(f.scratch.pred[i].y, dMin.y, dMax.y),
          clamp(f.scratch.pred[i].z, dMin.z, dMax.z),
        )

    for bi in 0 ..< nB:
      let nv = bodies[bi].localPos.len
      for v in 0 ..< nv:
        bodies[bi].prevLocalPos[v] = bodies[bi].localPos[v]
        if bodies[bi].invMass[v] > T(0):
          let acc = f.cfg.gravity + bodies[bi].extAccel[v]
          bodies[bi].vel[v] = bodies[bi].vel[v] + acc * subDt
          bodies[bi].localPos[v] = bodies[bi].localPos[v] + bodies[bi].vel[v] * subDt

    # 2. Update dynamic boundary positions & build CSR neighbor lists
    if hasDyn:
      updateSoftDbPositions(c, bodies)
      c.dynGrid.rebuildFluidGrid(c.dbPos)
    f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))

    if poolPtr != nil:
      f.fluidGrid.queryFluidNeighborsParallel(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.scratch.pred.toOpenArray(0, nf - 1),
        h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
        poolPtr[],
      )
      if hasStatic:
        f.staticGrid.queryFluidNeighborsParallel(
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.staticBoundaryPos,
          h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
          poolPtr[],
        )
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
      if hasDyn:
        c.dynGrid.queryFluidNeighborsParallel(
          f.scratch.pred.toOpenArray(0, nf - 1),
          c.dbPos,
          h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx,
          poolPtr[],
        )
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0'i32
    else:
      f.fluidGrid.queryFluidNeighbors(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.scratch.pred.toOpenArray(0, nf - 1),
        h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
      )
      if hasStatic:
        f.staticGrid.queryFluidNeighbors(
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.staticBoundaryPos,
          h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
        )
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
      if hasDyn:
        c.dynGrid.queryFluidNeighbors(
          f.scratch.pred.toOpenArray(0, nf - 1),
          c.dbPos,
          h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx,
        )
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0'i32

    # 3. Coupled XPBD-PBF Jacobi iterations
    var ctx = SoftPassACtx[T](
      n: nf,
      m: m, invM: invM, rho0: rho0, invRho0: invRho0, wSelf: wSelf,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
      kernel: f.kernel,
      pred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
      ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
      sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
      sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
      dbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]),
      dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
      sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      dbPos: if hasDyn: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
      dbPsi: if hasDyn: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
      dbBodyIdx: if hasDyn: cast[ptr UncheckedArray[int32]](addr c.dbBodyIdx[0]) else: nil,
      dbSampleIdx: if hasDyn: cast[ptr UncheckedArray[int32]](addr c.dbSampleIdx[0]) else: nil,
      bodyViews: viewsPtr,
    )

    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, softPassAWorker[T], addr ctx)
      else:
        softPassAWorker[T](0, nf, addr ctx)

      # Canonical ascending-i Pass B: fluid position deltas + exact barycentric soft-body reactions
      for i in 0 ..< nf:
        let dl = f.scratch.dLam[i]
        f.scratch.lam[i] += dl
        let pi = f.scratch.pred[i]
        var dpI = zeroVec3[T]()
        for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          let j = int(f.scratch.ffIdx[k])
          let rv = pi - f.scratch.pred[j]
          let r = length(rv)
          dpI = dpI + evalGradW(f.kernel, rv, r) * ((dl + f.scratch.dLam[j]) * m * invRho0 * invM)
        for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
          let b = int(f.scratch.sbIdx[k])
          let rv = pi - f.staticBoundaryPos[b]
          let r = length(rv)
          dpI = dpI + evalGradW(f.kernel, rv, r) * (dl * f.staticBoundaryPsi[b] * invRho0 * invM)
        for k in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
          let b = int(f.scratch.dbIdx[k])
          let pb = c.dbPos[b]
          let rv = pi - pb
          let r = length(rv)
          let gw = evalGradW(f.kernel, rv, r)
          let psiB = c.dbPsi[b]
          dpI = dpI + gw * (dl * psiB * invRho0 * invM)
          let dPsoft = gw * (-omega * dl * psiB * invRho0)
          let bi = int(c.dbBodyIdx[b])
          let si = int(c.dbSampleIdx[b])
          let tr = c.bindings[bi].triVerts[si]
          let bw = c.bindings[bi].baryWeights[si]
          for mIdx in 0 ..< 3:
            let wv = bw[mIdx]
            if wv > T(0):
              let vi = tr[mIdx]
              let invMv = bodies[bi].invMass[vi]
              if invMv > T(0):
                bodies[bi].localPos[vi] = bodies[bi].localPos[vi] + dPsoft * (wv * invMv)
        f.scratch.dp[i] = dpI * omega

      for i in 0 ..< nf:
        f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]
      if hasDyn:
        updateSoftDbPositions(c, bodies)

    # 4. Solve internal soft-body XPBD constraints (SNH tets, stretch, bend, LRA)
    for bi in 0 ..< nB:
      bodies[bi].solveConstraintsOnce(subDt, useDihedralBend = useDihedralBend)

    # 5. Update fluid velocities & optional vorticity/XSPH
    for i in 0 ..< nf:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt

    if f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
      if f.cfg.vorticityEps > T(0):
        for i in 0 ..< nf:
          let pi = f.scratch.pred[i]
          let vi = f.vel[i]
          var curl = zeroVec3[T]()
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            let r = length(rv)
            curl = curl + cross(f.vel[j] - vi, evalGradW(f.kernel, rv, r)) * vol0
          f.scratch.vort[i] = curl
          f.scratch.vortMag[i] = length(curl)
      for i in 0 ..< nf:
        let pi = f.scratch.pred[i]
        let vi = f.vel[i]
        var eta = zeroVec3[T]()
        var dvXsph = zeroVec3[T]()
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

    # 6. Commit fluid & soft-body positions / velocities
    for i in 0 ..< nf:
      f.pos[i] = f.scratch.pred[i]
    for bi in 0 ..< nB:
      let nv = bodies[bi].localPos.len
      for v in 0 ..< nv:
        if bodies[bi].invMass[v] > T(0):
          bodies[bi].vel[v] = (bodies[bi].localPos[v] - bodies[bi].prevLocalPos[v]) * invSubDt

proc stepFluidWithSoftBodies*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  bodies: var openArray[SoftBody[T]];
  c: var FluidSoftCoupler[T];
  dt: T;
  useDihedralBend: bool = true;
) =
  ## Serially advances the coupled fluid + soft-body system by `dt` seconds.
  ## Bitwise-identical to `stepFluidWithSoftBodiesParallel`.
  stepFluidWithSoftBodiesImpl(f, bodies, c, dt, nil, useDihedralBend)

proc stepFluidWithSoftBodiesParallel*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  bodies: var openArray[SoftBody[T]];
  c: var FluidSoftCoupler[T];
  dt: T;
  pool: var ForkJoinPool;
  useDihedralBend: bool = true;
) =
  ## Advances the coupled fluid + soft-body system by `dt` seconds using `pool`.
  ## Bitwise-identical across `T = 1, 2, 4, 8` and serial `stepFluidWithSoftBodies`.
  stepFluidWithSoftBodiesImpl(f, bodies, c, dt, addr pool, useDihedralBend)

# ===========================================================================
# Part 2: Two-Way Fluid <-> Articulation Coupling
# ===========================================================================

type
  ArtLinkBoundary*[T: SomeFloat] = object
    linkIdx*: int32
    localPts*: seq[Vec3[T]]
    psi*: seq[T]

  ArtFluidBinding*[T: SomeFloat] = object
    links*: seq[ArtLinkBoundary[T]]
    insetDistance*: T
    useCrossLinks*: bool              ## Default: true (exact LxL K_{b,a} for L <= 16)

  FluidArticulationCoupler*[T: SomeFloat] = object
    bindings*: seq[ArtFluidBinding[T]]
    kDiag*: seq[seq[Mat6[T]]]
    kFull*: seq[seq[Mat6[T]]]
    dvBuf*: seq[seq[SpatialVec[T]]]
    ddqBuf*: seq[seq[T]]
    linkImpAccum*: seq[seq[SpatialVec[T]]]
    dbPos*: seq[Vec3[T]]
    dbPsi*: seq[T]
    dbArtIdx*: seq[int32]
    dbLinkIdx*: seq[int32]
    dynGrid*: FluidHashGrid[T]
    dynGridInit*: bool

  ArtView[T: SomeFloat] = object
    nLinks: int
    useCrossLinks: bool
    xWorld: ptr UncheckedArray[SpatialTransform[T]]
    qWorld: ptr UncheckedArray[Quat[T]]
    kDiag: ptr UncheckedArray[Mat6[T]]
    kFull: ptr UncheckedArray[Mat6[T]]

  ArtPassACtx[T: SomeFloat] = object
    n: int
    m, invM, rho0, invRho0, wSelf: T
    alphaTilde, relaxEps: T
    kernel: FluidKernel[T]
    pred: ptr UncheckedArray[Vec3[T]]
    lam, dLam, rho: ptr UncheckedArray[T]
    ffOff, ffIdx, sbOff, sbIdx, dbOff, dbIdx: ptr UncheckedArray[int32]
    sbPos: ptr UncheckedArray[Vec3[T]]
    sbPsi: ptr UncheckedArray[T]
    dbPos: ptr UncheckedArray[Vec3[T]]
    dbPsi: ptr UncheckedArray[T]
    dbArtIdx: ptr UncheckedArray[int32]
    dbLinkIdx: ptr UncheckedArray[int32]
    artViews: ptr UncheckedArray[ArtView[T]]

proc initFluidArticulationCoupler*[T: SomeFloat](): FluidArticulationCoupler[T] =
  FluidArticulationCoupler[T](
    bindings: @[],
    kDiag: @[],
    kFull: @[],
    dvBuf: @[],
    ddqBuf: @[],
    linkImpAccum: @[],
    dbPos: @[],
    dbPsi: @[],
    dbArtIdx: @[],
    dbLinkIdx: @[],
    dynGridInit: false,
  )

proc registerArticulationBinding*[T: SomeFloat](
  c: var FluidArticulationCoupler[T];
  art: Articulation[T];
  binding: ArtFluidBinding[T];
): int =
  ## Registers an articulation with a pre-built `ArtFluidBinding[T]` and pre-allocates
  ## all ABA/Pass-A/impulse-accumulation buffers for zero steady-state allocations.
  result = c.bindings.len
  c.bindings.add(binding)
  let nL = art.links.len
  c.kDiag.add(newSeq[Mat6[T]](nL))
  c.kFull.add(if binding.useCrossLinks: newSeq[Mat6[T]](nL * nL) else: @[])
  c.dvBuf.add(newSeq[SpatialVec[T]](nL))
  c.ddqBuf.add(newSeq[T](art.dq.len))
  c.linkImpAccum.add(newSeq[SpatialVec[T]](nL))

  var totalPts = 0
  for ai in 0 ..< c.bindings.len:
    for li in 0 ..< c.bindings[ai].links.len:
      totalPts += c.bindings[ai].links[li].localPts.len
  c.dbPos.setLen(totalPts)
  c.dbPsi.setLen(totalPts)
  c.dbArtIdx.setLen(totalPts)
  c.dbLinkIdx.setLen(totalPts)

proc registerArticulation*[T: SomeFloat](
  c: var FluidArticulationCoupler[T];
  art: Articulation[T];
  fluid: PbfFluidSystem[T];
  insetHalfSpacing: bool = true;
  useCrossLinks: bool = true;
): int =
  ## Automatically samples Akinci boundary particles on every link of `art` that has
  ## `hasCollider == true` (transformed by `colliderOffset`) and registers the articulation.
  let sp = fluid.cfg.particleSpacing
  var binding = ArtFluidBinding[T](
    links: @[],
    insetDistance: if insetHalfSpacing: T(0.5) * sp else: T(0),
    useCrossLinks: useCrossLinks,
  )
  for L in 0 ..< art.links.len:
    if not art.links[L].hasCollider:
      continue
    let rawPts = sampleConvexShapeBoundary(art.links[L].shape, sp, insetHalfSpacing)
    if rawPts.len == 0:
      continue
    var localPts = newSeq[Vec3[T]](rawPts.len)
    let xOff = art.links[L].colliderOffset
    for k in 0 ..< rawPts.len:
      localPts[k] = transformPoint(xOff, rawPts[k])
    let psi = computeAkinciPsi(localPts, fluid.kernel, fluid.cfg.restDensity)
    binding.links.add(ArtLinkBoundary[T](
      linkIdx: int32(L),
      localPts: localPts,
      psi: psi,
    ))
  registerArticulationBinding(c, art, binding)

proc updateArtDbPositions[T: SomeFloat](
  c: var FluidArticulationCoupler[T];
  arts: openArray[Articulation[T]];
) =
  ## Updates flat dynamic boundary arrays directly without copying inner seqs (Trap #2).
  var idx = 0
  let nA = min(c.bindings.len, arts.len)
  for ai in 0 ..< nA:
    let nBnd = c.bindings[ai].links.len
    for li in 0 ..< nBnd:
      let L = int(c.bindings[ai].links[li].linkIdx)
      let lp = arts[ai].xWorld[L].r
      let lr = arts[ai].qWorld[L]
      let nPts = c.bindings[ai].links[li].localPts.len
      for k in 0 ..< nPts:
        c.dbPos[idx] = lp + rotate(lr, c.bindings[ai].links[li].localPts[k])
        c.dbPsi[idx] = c.bindings[ai].links[li].psi[k]
        c.dbArtIdx[idx] = int32(ai)
        c.dbLinkIdx[idx] = int32(L)
        inc idx

proc artPassAWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  ## 100% read-only Pass A over precomputed K_L and K_{b,a} across all articulations.
  ## Bitwise-exact across serial and T = 1, 2, 4, 8 workers with zero heap allocations.
  let c = cast[ptr ArtPassACtx[T]](rawCtx)
  const MaxTouched = 16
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

    var touchedArt: array[MaxTouched, int32]
    var touchedLink: array[MaxTouched, int32]
    var touchedWrench: array[MaxTouched, SpatialVec[T]]
    var nTouched = 0

    for k in int(c.dbOff[i]) ..< int(c.dbOff[i + 1]):
      let b = int(c.dbIdx[k])
      let pb = c.dbPos[b]
      let rv = pi - pb
      let r = length(rv)
      let psiB = c.dbPsi[b]
      rhoI += psiB * evalW(c.kernel, r)
      let g = evalGradW(c.kernel, rv, r) * (psiB * c.invRho0)
      gradI = gradI + g

      let ai = c.dbArtIdx[b]
      let L = c.dbLinkIdx[b]
      let view = c.artViews[ai]
      let rWorld = pb - view.xWorld[L].r
      let qInv = conj(view.qWorld[L])
      let wL = spatialVec(rotate(qInv, cross(rWorld, -g)), rotate(qInv, -g))
      var found = -1
      for t in 0 ..< nTouched:
        if touchedArt[t] == ai and touchedLink[t] == L:
          found = t
          break
      if found >= 0:
        touchedWrench[found] = touchedWrench[found] + wL
      elif nTouched < MaxTouched:
        touchedArt[nTouched] = ai
        touchedLink[nTouched] = L
        touchedWrench[nTouched] = wL
        inc nTouched

    c.rho[i] = rhoI
    let Ci = rhoI * c.invRho0 - T(1)
    if Ci <= T(0) and c.lam[i] >= T(0):
      c.dLam[i] = T(0)
      continue

    sumG += c.invM * lengthSq(gradI)

    if nTouched > 0:
      for a in 0 ..< nTouched:
        let ai = touchedArt[a]
        let la = int(touchedLink[a])
        let wa = touchedWrench[a]
        let view = c.artViews[ai]
        if view.useCrossLinks:
          let nL = view.nLinks
          let qDiag = quadFormMat6(view.kFull[la * nL + la], wa)
          if qDiag > T(0):
            sumG += qDiag
          for b in a + 1 ..< nTouched:
            if touchedArt[b] == ai:
              let lb = int(touchedLink[b])
              sumG += T(2) * crossQuadFormMat6(view.kFull[la * nL + lb], wa, touchedWrench[b])
        else:
          let qDiag = quadFormMat6(view.kDiag[la], wa)
          if qDiag > T(0):
            sumG += qDiag

    let denom = sumG + c.alphaTilde + c.relaxEps
    var dl = -(Ci + c.alphaTilde * c.lam[i]) / denom
    if c.lam[i] + dl > T(0):
      dl = -c.lam[i]
    c.dLam[i] = dl

proc stepFluidWithArticulationsImpl[T: SomeFloat](
  f: var PbfFluidSystem[T];
  arts: var openArray[Articulation[T]];
  c: var FluidArticulationCoupler[T];
  dt: T;
  poolPtr: ptr ForkJoinPool;
) =
  let nf = f.pos.len
  if dt <= T(0):
    return
  let nA = min(c.bindings.len, arts.len)
  let nSub = max(1, f.cfg.substeps)
  let subDt = dt / T(nSub)

  if nf == 0:
    for _ in 0 ..< nSub:
      for ai in 0 ..< nA:
        arts[ai].stepArticulationSE(f.cfg.gravity, subDt)
    return

  # Exact length sizing (Trap #1)
  if f.scratch.pred.len != nf:
    f.scratch.pred.setLen(nf)
    f.scratch.dp.setLen(nf)
    f.scratch.vort.setLen(nf)
    f.scratch.lam.setLen(nf)
    f.scratch.dLam.setLen(nf)
    f.scratch.rho.setLen(nf)
    f.scratch.vortMag.setLen(nf)
    f.scratch.ffCounts.setLen(nf)
    f.scratch.ffOff.setLen(nf + 1)
    f.scratch.sbCounts.setLen(nf)
    f.scratch.sbOff.setLen(nf + 1)
    f.scratch.dbCounts.setLen(nf)
    f.scratch.dbOff.setLen(nf + 1)

  f.refreshStaticGridIfDirty()
  if f.cfg.mortonSortInterval > 0 and (f.stepCounter mod f.cfg.mortonSortInterval) == 0:
    f.sortParticlesMorton()
  inc f.stepCounter

  if f.fluidGrid.tableSize < nf * 2:
    f.fluidGrid = initFluidHashGrid[T](f.kernel.h, nf)
  let totalDb = c.dbPos.len
  if not c.dynGridInit or c.dynGrid.tableSize < max(256, totalDb * 2):
    c.dynGrid = initFluidHashGrid[T](f.kernel.h, max(256, totalDb))
    c.dynGridInit = true

  let nIter = max(1, f.cfg.iterations)
  let invSubDt = T(1) / subDt
  let alphaTilde = f.cfg.compliance / (subDt * subDt)
  let m = f.particleMass
  let invM = f.invParticleMass
  let rho0 = f.cfg.restDensity
  let invRho0 = T(1) / rho0
  let wSelf = f.kernel.wZero
  let omega = f.cfg.jacobiOmega
  let hasStatic = f.staticBoundaryPos.len > 0
  let hasDyn = totalDb > 0
  let h = f.kernel.h
  let minRho = rho0 * T(0.5)
  let vol0 = m * invRho0
  let vortNormEps = when T is float32: T(1e-5) else: T(1e-8)

  const MaxStackArts = 32
  var stackViews: array[MaxStackArts, ArtView[T]]
  var heapViews: seq[ArtView[T]]
  var viewsPtr: ptr UncheckedArray[ArtView[T]] = nil
  if nA > 0:
    if nA <= MaxStackArts:
      viewsPtr = cast[ptr UncheckedArray[ArtView[T]]](addr stackViews[0])
    else:
      heapViews.setLen(nA)
      viewsPtr = cast[ptr UncheckedArray[ArtView[T]]](addr heapViews[0])

  for _ in 0 ..< nSub:
    # 1. Predict fluid positions
    for i in 0 ..< nf:
      f.vel[i] = f.vel[i] + f.cfg.gravity * subDt
      f.scratch.pred[i] = f.pos[i] + f.vel[i] * subDt
      f.scratch.lam[i] = T(0)
    if f.cfg.enableDomainClamp:
      let dMin = f.cfg.domainMin
      let dMax = f.cfg.domainMax
      for i in 0 ..< nf:
        f.scratch.pred[i] = vec3(
          clamp(f.scratch.pred[i].x, dMin.x, dMax.x),
          clamp(f.scratch.pred[i].y, dMin.y, dMax.y),
          clamp(f.scratch.pred[i].z, dMin.z, dMax.z),
        )

    # 2. Advance articulations via ABA semi-implicit Euler & precompute K_L / K_{b,a}
    for ai in 0 ..< nA:
      arts[ai].stepArticulationSE(f.cfg.gravity, subDt)
      var baseAcc: SpatialVec[T]
      arts[ai].computeAba(f.cfg.gravity, baseAcc, c.ddqBuf[ai])
      precomputeSpatialInvInertia(
        arts[ai], c.kDiag[ai], c.kFull[ai], c.dvBuf[ai],
        computeCrossLinks = c.bindings[ai].useCrossLinks,
      )
      viewsPtr[ai] = ArtView[T](
        nLinks: arts[ai].links.len,
        useCrossLinks: c.bindings[ai].useCrossLinks,
        xWorld: cast[ptr UncheckedArray[SpatialTransform[T]]](addr arts[ai].xWorld[0]),
        qWorld: cast[ptr UncheckedArray[Quat[T]]](addr arts[ai].qWorld[0]),
        kDiag: cast[ptr UncheckedArray[Mat6[T]]](addr c.kDiag[ai][0]),
        kFull: if c.kFull[ai].len > 0: cast[ptr UncheckedArray[Mat6[T]]](addr c.kFull[ai][0]) else: nil,
      )

    # 3. Update dynamic boundary points & build CSR grids
    if hasDyn:
      updateArtDbPositions(c, arts)
      c.dynGrid.rebuildFluidGrid(c.dbPos)
    f.fluidGrid.rebuildFluidGrid(f.scratch.pred.toOpenArray(0, nf - 1))

    if poolPtr != nil:
      f.fluidGrid.queryFluidNeighborsParallel(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.scratch.pred.toOpenArray(0, nf - 1),
        h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
        poolPtr[],
      )
      if hasStatic:
        f.staticGrid.queryFluidNeighborsParallel(
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.staticBoundaryPos,
          h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
          poolPtr[],
        )
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
      if hasDyn:
        c.dynGrid.queryFluidNeighborsParallel(
          f.scratch.pred.toOpenArray(0, nf - 1),
          c.dbPos,
          h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx,
          poolPtr[],
        )
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0'i32
    else:
      f.fluidGrid.queryFluidNeighbors(
        f.scratch.pred.toOpenArray(0, nf - 1),
        f.scratch.pred.toOpenArray(0, nf - 1),
        h, true,
        f.scratch.ffCounts, f.scratch.ffOff, f.scratch.ffIdx,
      )
      if hasStatic:
        f.staticGrid.queryFluidNeighbors(
          f.scratch.pred.toOpenArray(0, nf - 1),
          f.staticBoundaryPos,
          h, false,
          f.scratch.sbCounts, f.scratch.sbOff, f.scratch.sbIdx,
        )
      else:
        for i in 0 .. nf: f.scratch.sbOff[i] = 0'i32
      if hasDyn:
        c.dynGrid.queryFluidNeighbors(
          f.scratch.pred.toOpenArray(0, nf - 1),
          c.dbPos,
          h, false,
          f.scratch.dbCounts, f.scratch.dbOff, f.scratch.dbIdx,
        )
      else:
        for i in 0 .. nf: f.scratch.dbOff[i] = 0'i32

    # 4. Coupled Jacobi iterations
    var ctx = ArtPassACtx[T](
      n: nf,
      m: m, invM: invM, rho0: rho0, invRho0: invRho0, wSelf: wSelf,
      alphaTilde: alphaTilde, relaxEps: f.cfg.relaxationEps,
      kernel: f.kernel,
      pred: cast[ptr UncheckedArray[Vec3[T]]](addr f.scratch.pred[0]),
      lam: cast[ptr UncheckedArray[T]](addr f.scratch.lam[0]),
      dLam: cast[ptr UncheckedArray[T]](addr f.scratch.dLam[0]),
      rho: cast[ptr UncheckedArray[T]](addr f.scratch.rho[0]),
      ffOff: cast[ptr UncheckedArray[int32]](addr f.scratch.ffOff[0]),
      ffIdx: if f.scratch.ffIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.ffIdx[0]) else: nil,
      sbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.sbOff[0]),
      sbIdx: if f.scratch.sbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.sbIdx[0]) else: nil,
      dbOff: cast[ptr UncheckedArray[int32]](addr f.scratch.dbOff[0]),
      dbIdx: if f.scratch.dbIdx.len > 0: cast[ptr UncheckedArray[int32]](addr f.scratch.dbIdx[0]) else: nil,
      sbPos: if hasStatic: cast[ptr UncheckedArray[Vec3[T]]](addr f.staticBoundaryPos[0]) else: nil,
      sbPsi: if hasStatic: cast[ptr UncheckedArray[T]](addr f.staticBoundaryPsi[0]) else: nil,
      dbPos: if hasDyn: cast[ptr UncheckedArray[Vec3[T]]](addr c.dbPos[0]) else: nil,
      dbPsi: if hasDyn: cast[ptr UncheckedArray[T]](addr c.dbPsi[0]) else: nil,
      dbArtIdx: if hasDyn: cast[ptr UncheckedArray[int32]](addr c.dbArtIdx[0]) else: nil,
      dbLinkIdx: if hasDyn: cast[ptr UncheckedArray[int32]](addr c.dbLinkIdx[0]) else: nil,
      artViews: viewsPtr,
    )

    for _ in 0 ..< nIter:
      if poolPtr != nil:
        poolPtr[].parallelFor(nf, 64, artPassAWorker[T], addr ctx)
      else:
        artPassAWorker[T](0, nf, addr ctx)

      for ai in 0 ..< nA:
        for L in 0 ..< c.linkImpAccum[ai].len:
          c.linkImpAccum[ai][L] = zeroSpatialVec[T]()

      # Canonical ascending-i Pass B: fluid position deltas + per-link spatial impulse accumulation
      for i in 0 ..< nf:
        let dl = f.scratch.dLam[i]
        f.scratch.lam[i] += dl
        let pi = f.scratch.pred[i]
        var dpI = zeroVec3[T]()
        for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
          let j = int(f.scratch.ffIdx[k])
          let rv = pi - f.scratch.pred[j]
          let r = length(rv)
          dpI = dpI + evalGradW(f.kernel, rv, r) * ((dl + f.scratch.dLam[j]) * m * invRho0 * invM)
        for k in int(f.scratch.sbOff[i]) ..< int(f.scratch.sbOff[i + 1]):
          let b = int(f.scratch.sbIdx[k])
          let rv = pi - f.staticBoundaryPos[b]
          let r = length(rv)
          dpI = dpI + evalGradW(f.kernel, rv, r) * (dl * f.staticBoundaryPsi[b] * invRho0 * invM)
        for k in int(f.scratch.dbOff[i]) ..< int(f.scratch.dbOff[i + 1]):
          let b = int(f.scratch.dbIdx[k])
          let pb = c.dbPos[b]
          let rv = pi - pb
          let r = length(rv)
          let gw = evalGradW(f.kernel, rv, r)
          let psiB = c.dbPsi[b]
          let dPfluid = gw * (omega * dl * psiB * invRho0)
          dpI = dpI + gw * (dl * psiB * invRho0 * invM)
          let ai = int(c.dbArtIdx[b])
          let L = int(c.dbLinkIdx[b])
          let wL = worldPointWrenchInLink(arts[ai], L, pb, -dPfluid * invSubDt)
          c.linkImpAccum[ai][L] = c.linkImpAccum[ai][L] + wL
        f.scratch.dp[i] = dpI * omega

      for i in 0 ..< nf:
        f.scratch.pred[i] = f.scratch.pred[i] + f.scratch.dp[i]

      for ai in 0 ..< nA:
        for L in 0 ..< c.linkImpAccum[ai].len:
          let w = c.linkImpAccum[ai][L]
          if lengthSq(w.lin) > T(0) or lengthSq(w.ang) > T(0):
            arts[ai].applyImpulseFullTree(L, w)

    # 5. Update fluid velocities & optional vorticity/XSPH
    for i in 0 ..< nf:
      f.vel[i] = (f.scratch.pred[i] - f.pos[i]) * invSubDt

    if f.cfg.vorticityEps > T(0) or f.cfg.xsphViscosity > T(0):
      if f.cfg.vorticityEps > T(0):
        for i in 0 ..< nf:
          let pi = f.scratch.pred[i]
          let vi = f.vel[i]
          var curl = zeroVec3[T]()
          for k in int(f.scratch.ffOff[i]) ..< int(f.scratch.ffOff[i + 1]):
            let j = int(f.scratch.ffIdx[k])
            let rv = pi - f.scratch.pred[j]
            let r = length(rv)
            curl = curl + cross(f.vel[j] - vi, evalGradW(f.kernel, rv, r)) * vol0
          f.scratch.vort[i] = curl
          f.scratch.vortMag[i] = length(curl)
      for i in 0 ..< nf:
        let pi = f.scratch.pred[i]
        let vi = f.vel[i]
        var eta = zeroVec3[T]()
        var dvXsph = zeroVec3[T]()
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

    # 6. Commit fluid positions
    for i in 0 ..< nf:
      f.pos[i] = f.scratch.pred[i]

proc stepFluidWithArticulations*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  arts: var openArray[Articulation[T]];
  c: var FluidArticulationCoupler[T];
  dt: T;
) =
  ## Serially advances the coupled fluid + articulation system by `dt` seconds.
  ## Bitwise-identical to `stepFluidWithArticulationsParallel`.
  stepFluidWithArticulationsImpl(f, arts, c, dt, nil)

proc stepFluidWithArticulationsParallel*[T: SomeFloat](
  f: var PbfFluidSystem[T];
  arts: var openArray[Articulation[T]];
  c: var FluidArticulationCoupler[T];
  dt: T;
  pool: var ForkJoinPool;
) =
  ## Advances the coupled fluid + articulation system by `dt` seconds using `pool`.
  ## Bitwise-identical across `T = 1, 2, 4, 8` and serial `stepFluidWithArticulations`.
  stepFluidWithArticulationsImpl(f, arts, c, dt, addr pool)
