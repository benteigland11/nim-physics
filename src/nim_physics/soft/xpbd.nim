## Layer 5: Small-Steps XPBD Soft-Body Solver parameterized over `T: SomeFloat`.
##
## Implements Macklin et al. (2019) "Small Steps in Physics Simulation" and
## Mueller et al. (2020) §3.5 positional Coulomb friction with interleaved
## elasticity + contact projection passes, deterministic SpatialHash3D self-collision,
## zero steady-state allocations, and deterministic hypergraph-colored parallel stepping.

import std/math
import ../math/[vec3, aabb]
import ../collision/broadphase
import ../parallel/[pool, radix_sort]
import ./spatial_hash
import ./constraints
import ./thin_shell_ccd
import ./xpbd_simd
import ./soft_body

type
  SoftPlane*[T: SomeFloat] = object
    ## Half-space plane dot(normal, p) >= offset.
    normal*: Vec3[T]
    offset*: T
    friction*: T

  SoftSolverConfig*[T: SomeFloat] = object
    substeps*: int
    contactPasses*: int
    velDamping*: T
    enableSelfCollision*: bool
    friction*: T
    useDihedralBend*: bool
    enableSweptCcd*: bool
    ccdGapFactor*: T
    ccdMaxIters*: int
    useSimdSnh*: bool

func defaultSoftSolverConfig*[T: SomeFloat](): SoftSolverConfig[T] {.inline.} =
  SoftSolverConfig[T](
    substeps: 10,
    contactPasses: 2,
    velDamping: T(0),
    enableSelfCollision: false,
    friction: T(0.5),
    useDihedralBend: false,
    enableSweptCcd: false,
    ccdGapFactor: T(0.1),
    ccdMaxIters: 64,
    useSimdSnh: false,
  )

func softPlane*[T: SomeFloat](normal: Vec3[T]; offset: T; friction: T = T(0.5)): SoftPlane[T] {.inline.} =
  SoftPlane[T](normal: normalize(normal), offset: offset, friction: max(T(0), friction))

proc solveConstraintsOnce*[T: SomeFloat](
  sb: var SoftBody[T];
  h: T;
  useDihedralBend: bool = false;
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) =
  ## Runs one Gauss-Seidel sweep over distance, bending, LRA, and Coupled 2x2 SNH tet constraints.
  for i in 0 ..< sb.edges.len:
    let e = sb.edges[i]
    solveDistance(sb.localPos, sb.invMass, e.a, e.b, e.restLen, e.compliance, h)

  if useDihedralBend:
    for i in 0 ..< sb.hinges.len:
      solveDihedralBend(sb.localPos, sb.invMass, sb.hinges[i], h)
  else:
    for i in 0 ..< sb.hinges.len:
      if sb.hinges[i].isoValid:
        solveIsometricBend(sb.localPos, sb.invMass, sb.hinges[i], h)
      else:
        solveDihedralBend(sb.localPos, sb.invMass, sb.hinges[i], h)

  for i in 0 ..< sb.lra.len:
    solveLra(sb.localPos, sb.invMass, sb.lra[i])

  for i in 0 ..< sb.tets.len:
    solveStableNeoHookeanCoupled(sb.localPos, sb.invMass, sb.tets[i], sb.snhGamma, h, invStiffScale, invThermalStretch)

proc applyPositionalFriction*[T: SomeFloat](
  pos: var Vec3[T];
  prevPos: Vec3[T];
  normal: Vec3[T];
  normalPen: T;
  mu: T;
) {.inline.} =
  ## Mueller et al. (2020) §3.5 positional Coulomb friction.
  if normalPen <= T(0) or mu <= T(0):
    return
  let dx = pos - prevPos
  let dxT = dx - normal * dot(dx, normal)
  let dxTLen = length(dxT)
  if dxTLen <= T(1e-12):
    return
  let maxStatic = mu * normalPen
  if dxTLen <= maxStatic:
    pos = pos - dxT
  else:
    pos = pos - dxT * (maxStatic / dxTLen)

func defaultEarthGravity[T: SomeFloat](): Vec3[T] {.inline.} = vec3(T(0), T(-9.81), T(0))

proc sortInt32InPlace(arr: var seq[int32]) {.inline.} =
  ## In-place insertion sort for small candidate lists (0 heap allocations, deterministic).
  for i in 1 ..< arr.len:
    let key = arr[i]
    var j = i - 1
    while j >= 0 and arr[j] > key:
      arr[j + 1] = arr[j]
      dec j
    arr[j + 1] = key

func sweptVertAabb[T: SomeFloat](p0, p1: Vec3[T]; pad: T): Aabb[T] {.inline.} =
  let padV = vec3(pad, pad, pad)
  aabb(
    vec3(min(p0.x, p1.x), min(p0.y, p1.y), min(p0.z, p1.z)) - padV,
    vec3(max(p0.x, p1.x), max(p0.y, p1.y), max(p0.z, p1.z)) + padV,
  )

func sweptTriAabb[T: SomeFloat](
  prevPos, curPos: openArray[Vec3[T]];
  tri: array[3, int32];
  pad: T;
): Aabb[T] {.inline.} =
  let i0 = tri[0]; let i1 = tri[1]; let i2 = tri[2]
  var lo = prevPos[i0]
  var hi = lo
  template grow(p: Vec3[T]) =
    if p.x < lo.x: lo.x = p.x
    if p.y < lo.y: lo.y = p.y
    if p.z < lo.z: lo.z = p.z
    if p.x > hi.x: hi.x = p.x
    if p.y > hi.y: hi.y = p.y
    if p.z > hi.z: hi.z = p.z
  grow(prevPos[i1]); grow(prevPos[i2])
  grow(curPos[i0]); grow(curPos[i1]); grow(curPos[i2])
  let padV = vec3(pad, pad, pad)
  aabb(lo - padV, hi + padV)

func sweptEdgeAabb[T: SomeFloat](
  prevPos, curPos: openArray[Vec3[T]];
  edge: array[2, int32];
  pad: T;
): Aabb[T] {.inline.} =
  let i0 = edge[0]; let i1 = edge[1]
  var lo = prevPos[i0]
  var hi = lo
  template grow(p: Vec3[T]) =
    if p.x < lo.x: lo.x = p.x
    if p.y < lo.y: lo.y = p.y
    if p.z < lo.z: lo.z = p.z
    if p.x > hi.x: hi.x = p.x
    if p.y > hi.y: hi.y = p.y
    if p.z > hi.z: hi.z = p.z
  grow(prevPos[i1]); grow(curPos[i0]); grow(curPos[i1])
  let padV = vec3(pad, pad, pad)
  aabb(lo - padV, hi + padV)

proc ensureSoftScratch[T: SomeFloat](
  sb: var SoftBody[T];
  n: int;
  hasPlanes, doSelf, doSweptCcd: bool;
) =
  if hasPlanes:
    if sb.scratch.penAccum.len < n:
      sb.scratch.penAccum.setLen(n)
      sb.scratch.penNormal.setLen(n)
      sb.scratch.penMu.setLen(n)
  if doSelf:
    let cell = T(2) * sb.vertexRadius
    if not sb.scratch.shInitialized or sb.scratch.shCellSize != cell:
      sb.scratch.shGrid = initSpatialHash3D[T](cell, n)
      sb.scratch.shInitialized = true
      sb.scratch.shCellSize = cell
  if doSweptCcd:
    let nT = sb.tris.len
    let nE = sb.surfEdges.len
    let xi = max(T(0), T(2) * sb.vertexRadius)
    if not sb.scratch.ccdBvhReady or
       sb.scratch.triProxies.len != nT or
       sb.scratch.edgeProxies.len != nE:
      sb.scratch.triBvh = initDynamicBvh[T](max(16, nT * 2), fatMargin = max(xi, T(1e-3)))
      sb.scratch.edgeBvh = initDynamicBvh[T](max(16, nE * 2), fatMargin = max(xi, T(1e-3)))
      sb.scratch.triProxies.setLen(nT)
      sb.scratch.edgeProxies.setLen(nE)
      for ti in 0 ..< nT:
        let ab = sweptTriAabb(sb.prevLocalPos, sb.localPos, sb.tris[ti], xi)
        sb.scratch.triProxies[ti] = sb.scratch.triBvh.insert(int32(ti), ab)
      for ei in 0 ..< nE:
        let ab = sweptEdgeAabb(sb.prevLocalPos, sb.localPos, sb.surfEdges[ei], xi)
        sb.scratch.edgeProxies[ei] = sb.scratch.edgeBvh.insert(int32(ei), ab)
      if sb.scratch.ccdBvhStack.len == 0:
        sb.scratch.ccdBvhStack = newSeqOfCap[int32](128)
      if sb.scratch.ccdTriCandidates.len == 0:
        sb.scratch.ccdTriCandidates = newSeqOfCap[int32](64)
      if sb.scratch.ccdEdgePairs.len == 0:
        sb.scratch.ccdEdgePairs = newSeqOfCap[BodyPair](max(64, nE))
      sb.scratch.ccdBvhReady = true

func ccdVfHitKey[T: SomeFloat](h: CcdVfHit[T]): uint64 {.nimcall, gcsafe.} =
  (uint64(uint32(h.vi)) shl 32) or uint64(uint32(h.ti))

proc projectVfHits[T: SomeFloat](sb: var SoftBody[T]; xi, mu, epsW: T) {.inline.} =
  for hi in 0 ..< sb.scratch.ccdVfHits.len:
    let h = sb.scratch.ccdVfHits[hi]
    let vi = int(h.vi)
    let tri = sb.tris[int(h.ti)]
    let ia = int(tri[0]); let ib = int(tri[1]); let ic = int(tri[2])
    let wV = sb.invMass[vi]
    let wA = sb.invMass[ia]; let wB = sb.invMass[ib]; let wC = sb.invMass[ic]
    let nHat = h.normal
    let b0 = h.bary[0]; let b1 = h.bary[1]; let b2 = h.bary[2]
    let q1 = sb.localPos[ia] * b0 + sb.localPos[ib] * b1 + sb.localPos[ic] * b2
    let sd = dot(sb.localPos[vi] - q1, nHat) - xi
    if sd < T(0):
      let pen = -sd
      let denom = wV + wA * b0 * b0 + wB * b1 * b1 + wC * b2 * b2
      if denom > epsW:
        let lam = pen / denom
        sb.localPos[vi] = sb.localPos[vi] + nHat * (wV * lam)
        sb.localPos[ia] = sb.localPos[ia] - nHat * (wA * b0 * lam)
        sb.localPos[ib] = sb.localPos[ib] - nHat * (wB * b1 * lam)
        sb.localPos[ic] = sb.localPos[ic] - nHat * (wC * b2 * lam)
        if mu > T(0):
          let dv = sb.localPos[vi] - sb.prevLocalPos[vi]
          let df = (sb.localPos[ia] - sb.prevLocalPos[ia]) * b0 +
                   (sb.localPos[ib] - sb.prevLocalPos[ib]) * b1 +
                   (sb.localPos[ic] - sb.prevLocalPos[ic]) * b2
          let dxRel = dv - df
          let dxT = dxRel - nHat * dot(dxRel, nHat)
          let dxTLen = length(dxT)
          if dxTLen > T(1e-12):
            let scale = min(T(1), mu * pen / dxTLen)
            let corrT = dxT * (scale / denom)
            sb.localPos[vi] = sb.localPos[vi] - corrT * wV
            sb.localPos[ia] = sb.localPos[ia] + corrT * (wA * b0)
            sb.localPos[ib] = sb.localPos[ib] + corrT * (wB * b1)
            sb.localPos[ic] = sb.localPos[ic] + corrT * (wC * b2)

proc projectEeHits[T: SomeFloat](sb: var SoftBody[T]; xi, mu, epsW: T) {.inline.} =
  for hi in 0 ..< sb.scratch.ccdEeHits.len:
    let h = sb.scratch.ccdEeHits[hi]
    let eA = sb.surfEdges[int(h.pair.a)]
    let eB = sb.surfEdges[int(h.pair.b)]
    let i0 = int(eA[0]); let i1 = int(eA[1])
    let j0 = int(eB[0]); let j1 = int(eB[1])
    let w0 = sb.invMass[i0]; let w1 = sb.invMass[i1]
    let w2 = sb.invMass[j0]; let w3 = sb.invMass[j1]
    let nHat = h.normal
    let s = h.s; let s0 = T(1) - s
    let t = h.t; let t0 = T(1) - t
    let pA1 = sb.localPos[i0] * s0 + sb.localPos[i1] * s
    let pB1 = sb.localPos[j0] * t0 + sb.localPos[j1] * t
    let sd = dot(pA1 - pB1, nHat) - xi
    if sd < T(0):
      let pen = -sd
      let denom = w0 * s0 * s0 + w1 * s * s + w2 * t0 * t0 + w3 * t * t
      if denom > epsW:
        let lam = pen / denom
        sb.localPos[i0] = sb.localPos[i0] + nHat * (w0 * s0 * lam)
        sb.localPos[i1] = sb.localPos[i1] + nHat * (w1 * s * lam)
        sb.localPos[j0] = sb.localPos[j0] - nHat * (w2 * t0 * lam)
        sb.localPos[j1] = sb.localPos[j1] - nHat * (w3 * t * lam)
        if mu > T(0):
          let dA = (sb.localPos[i0] - sb.prevLocalPos[i0]) * s0 +
                   (sb.localPos[i1] - sb.prevLocalPos[i1]) * s
          let dB = (sb.localPos[j0] - sb.prevLocalPos[j0]) * t0 +
                   (sb.localPos[j1] - sb.prevLocalPos[j1]) * t
          let dxRel = dA - dB
          let dxT = dxRel - nHat * dot(dxRel, nHat)
          let dxTLen = length(dxT)
          if dxTLen > T(1e-12):
            let scale = min(T(1), mu * pen / dxTLen)
            let corrT = dxT * (scale / denom)
            sb.localPos[i0] = sb.localPos[i0] - corrT * (w0 * s0)
            sb.localPos[i1] = sb.localPos[i1] - corrT * (w1 * s)
            sb.localPos[j0] = sb.localPos[j0] + corrT * (w2 * t0)
            sb.localPos[j1] = sb.localPos[j1] + corrT * (w3 * t)

type
  CcdTeamCtx[T: SomeFloat] = object
    sb: ptr SoftBody[T]
    xi: T
    gapFactor: T
    maxIters: int
    poolLen: int

proc ccdVfTeamWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CcdTeamCtx[T]](ctx)
  let sb = c.sb
  let n = sb[].localPos.len
  let vLo = (tid * n) div numThreads
  let vHi = ((tid + 1) * n) div numThreads
  sb[].scratch.ccdThreadVfHits[tid].setLen(0)
  for vi in vLo ..< vHi:
    let vAabb = sweptVertAabb(sb[].prevLocalPos[vi], sb[].localPos[vi], c.xi)
    queryAabb(sb[].scratch.triBvh, vAabb, sb[].scratch.ccdThreadTriCands[tid], sb[].scratch.ccdThreadBvhStacks[tid])
    let wV = sb[].invMass[vi]
    for ci in 0 ..< sb[].scratch.ccdThreadTriCands[tid].len:
      let ti = int(sb[].scratch.ccdThreadTriCands[tid][ci])
      let tri = sb[].tris[ti]
      let ia = int(tri[0]); let ib = int(tri[1]); let ic = int(tri[2])
      if vi == ia or vi == ib or vi == ic:
        continue
      if wV + sb[].invMass[ia] + sb[].invMass[ib] + sb[].invMass[ic] <= T(0):
        continue
      let hit = accdVertexFace(
        sb[].prevLocalPos[vi], sb[].prevLocalPos[ia], sb[].prevLocalPos[ib], sb[].prevLocalPos[ic],
        sb[].localPos[vi], sb[].localPos[ia], sb[].localPos[ib], sb[].localPos[ic],
        c.xi, c.gapFactor, T(1e-4), c.maxIters,
      )
      if hit.hit:
        sb[].scratch.ccdThreadVfHits[tid].add(CcdVfHit[T](
          vi: int32(vi), ti: int32(ti), normal: hit.normal, bary: hit.bary,
        ))

proc ccdEdgeBpTeamWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CcdTeamCtx[T]](ctx)
  let sb = c.sb
  let lo = int32((tid * c.poolLen) div numThreads)
  let hi = int32(((tid + 1) * c.poolLen) div numThreads)
  sb[].scratch.edgeBvh.queryLeafRange(lo, hi, sb[].scratch.ccdThreadEdgePairs[tid], sb[].scratch.ccdThreadBvhStacks[tid])

proc ccdEeTeamWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CcdTeamCtx[T]](ctx)
  let sb = c.sb
  let nPairs = sb[].scratch.ccdEdgePairs.len
  let pLo = (tid * nPairs) div numThreads
  let pHi = ((tid + 1) * nPairs) div numThreads
  sb[].scratch.ccdThreadEeHits[tid].setLen(0)
  for pi in pLo ..< pHi:
    let pair = sb[].scratch.ccdEdgePairs[pi]
    let eA = sb[].surfEdges[int(pair.a)]
    let eB = sb[].surfEdges[int(pair.b)]
    let i0 = int(eA[0]); let i1 = int(eA[1])
    let j0 = int(eB[0]); let j1 = int(eB[1])
    if i0 == j0 or i0 == j1 or i1 == j0 or i1 == j1:
      continue
    if sb[].invMass[i0] + sb[].invMass[i1] + sb[].invMass[j0] + sb[].invMass[j1] <= T(0):
      continue
    let hit = accdEdgeEdge(
      sb[].prevLocalPos[i0], sb[].prevLocalPos[i1], sb[].prevLocalPos[j0], sb[].prevLocalPos[j1],
      sb[].localPos[i0], sb[].localPos[i1], sb[].localPos[j0], sb[].localPos[j1],
      c.xi, c.gapFactor, T(1e-4), c.maxIters,
    )
    if hit.hit:
      sb[].scratch.ccdThreadEeHits[tid].add(CcdEeHit[T](
        pair: pair, normal: hit.normal, s: hit.s, t: hit.t,
      ))

proc resolveSweptThinShellCcd*[T: SomeFloat](
  sb: var SoftBody[T];
  cfg: SoftSolverConfig[T];
) =
  ## Deterministic two-phase (detect-then-project) zero-allocation swept thin-shell
  ## VF & EE CCD resolution using capped-gap ACCD and Mueller (2020) §3.5 friction.
  ## Bitwise identical to `resolveSweptThinShellCcdParallel` across all thread counts.
  let n = sb.localPos.len
  let nT = sb.tris.len
  let nE = sb.surfEdges.len
  if n == 0 or (nT == 0 and nE == 0):
    return
  let xi = max(T(0), T(2) * sb.vertexRadius)
  let gapFactor = if cfg.ccdGapFactor > T(0): cfg.ccdGapFactor else: T(0.1)
  let maxIters = if cfg.ccdMaxIters > 0: cfg.ccdMaxIters else: 64
  let mu = max(T(0), cfg.friction)
  let epsW = when T is float32: T(1e-12) else: T(1e-24)

  # 1. Update swept triangle & edge BVHs (0 allocs)
  for ti in 0 ..< nT:
    let ab = sweptTriAabb(sb.prevLocalPos, sb.localPos, sb.tris[ti], xi)
    discard sb.scratch.triBvh.update(sb.scratch.triProxies[ti], ab)
  for ei in 0 ..< nE:
    let ab = sweptEdgeAabb(sb.prevLocalPos, sb.localPos, sb.surfEdges[ei], xi)
    discard sb.scratch.edgeBvh.update(sb.scratch.edgeProxies[ei], ab)

  # 2. Swept Vertex-Face (VF): Phase 1 read-only detect + canonical LSD radix sort -> Phase 2 project
  if nT > 0:
    sb.scratch.ccdVfHits.setLen(0)
    for vi in 0 ..< n:
      let vAabb = sweptVertAabb(sb.prevLocalPos[vi], sb.localPos[vi], xi)
      queryAabb(sb.scratch.triBvh, vAabb, sb.scratch.ccdTriCandidates, sb.scratch.ccdBvhStack)
      let wV = sb.invMass[vi]
      for ci in 0 ..< sb.scratch.ccdTriCandidates.len:
        let ti = int(sb.scratch.ccdTriCandidates[ci])
        let tri = sb.tris[ti]
        let ia = int(tri[0]); let ib = int(tri[1]); let ic = int(tri[2])
        if vi == ia or vi == ib or vi == ic:
          continue
        if wV + sb.invMass[ia] + sb.invMass[ib] + sb.invMass[ic] <= T(0):
          continue
        let hit = accdVertexFace(
          sb.prevLocalPos[vi], sb.prevLocalPos[ia], sb.prevLocalPos[ib], sb.prevLocalPos[ic],
          sb.localPos[vi], sb.localPos[ia], sb.localPos[ib], sb.localPos[ic],
          xi, gapFactor, T(1e-4), maxIters,
        )
        if hit.hit:
          sb.scratch.ccdVfHits.add(CcdVfHit[T](
            vi: int32(vi), ti: int32(ti), normal: hit.normal, bary: hit.bary,
          ))
    radixSortByKey(sb.scratch.ccdVfHits, sb.scratch.ccdVfRadixBuf, ccdVfHitKey[T])
    projectVfHits(sb, xi, mu, epsW)

  # 3. Swept Edge-Edge (EE): Phase 1 read-only detect in canonical pair order -> Phase 2 project
  if nE > 1:
    sb.scratch.edgeBvh.queryPairs(sb.scratch.ccdEdgePairs, sb.scratch.ccdBvhStack, sb.scratch.ccdEdgeRadixBuf)
    sb.scratch.ccdEeHits.setLen(0)
    for pi in 0 ..< sb.scratch.ccdEdgePairs.len:
      let pair = sb.scratch.ccdEdgePairs[pi]
      let eA = sb.surfEdges[int(pair.a)]
      let eB = sb.surfEdges[int(pair.b)]
      let i0 = int(eA[0]); let i1 = int(eA[1])
      let j0 = int(eB[0]); let j1 = int(eB[1])
      if i0 == j0 or i0 == j1 or i1 == j0 or i1 == j1:
        continue
      if sb.invMass[i0] + sb.invMass[i1] + sb.invMass[j0] + sb.invMass[j1] <= T(0):
        continue
      let hit = accdEdgeEdge(
        sb.prevLocalPos[i0], sb.prevLocalPos[i1], sb.prevLocalPos[j0], sb.prevLocalPos[j1],
        sb.localPos[i0], sb.localPos[i1], sb.localPos[j0], sb.localPos[j1],
        xi, gapFactor, T(1e-4), maxIters,
      )
      if hit.hit:
        sb.scratch.ccdEeHits.add(CcdEeHit[T](
          pair: pair, normal: hit.normal, s: hit.s, t: hit.t,
        ))
    projectEeHits(sb, xi, mu, epsW)

proc resolveSweptThinShellCcdParallel*[T: SomeFloat](
  sb: var SoftBody[T];
  cfg: SoftSolverConfig[T];
  pool: var ForkJoinPool;
) =
  ## Deterministic two-phase multi-threaded swept thin-shell VF & EE CCD.
  ## Produces 100% bitwise-identical vertex positions to serial `resolveSweptThinShellCcd`
  ## across all thread counts T = 1, 2, 4, 8.
  let nThreads = pool.threadCount()
  if nThreads <= 1:
    resolveSweptThinShellCcd(sb, cfg)
    return

  let n = sb.localPos.len
  let nT = sb.tris.len
  let nE = sb.surfEdges.len
  if n == 0 or (nT == 0 and nE == 0):
    return
  let xi = max(T(0), T(2) * sb.vertexRadius)
  let gapFactor = if cfg.ccdGapFactor > T(0): cfg.ccdGapFactor else: T(0.1)
  let maxIters = if cfg.ccdMaxIters > 0: cfg.ccdMaxIters else: 64
  let mu = max(T(0), cfg.friction)
  let epsW = when T is float32: T(1e-12) else: T(1e-24)

  if sb.scratch.ccdThreadVfHits.len < nThreads:
    sb.scratch.ccdThreadVfHits.setLen(nThreads)
  if sb.scratch.ccdThreadBvhStacks.len < nThreads:
    sb.scratch.ccdThreadBvhStacks.setLen(nThreads)
  if sb.scratch.ccdThreadTriCands.len < nThreads:
    sb.scratch.ccdThreadTriCands.setLen(nThreads)
  if sb.scratch.ccdThreadEdgePairs.len < nThreads:
    sb.scratch.ccdThreadEdgePairs.setLen(nThreads)
  if sb.scratch.ccdThreadEeHits.len < nThreads:
    sb.scratch.ccdThreadEeHits.setLen(nThreads)

  # 1. Update swept triangle & edge BVHs (0 allocs)
  for ti in 0 ..< nT:
    let ab = sweptTriAabb(sb.prevLocalPos, sb.localPos, sb.tris[ti], xi)
    discard sb.scratch.triBvh.update(sb.scratch.triProxies[ti], ab)
  for ei in 0 ..< nE:
    let ab = sweptEdgeAabb(sb.prevLocalPos, sb.localPos, sb.surfEdges[ei], xi)
    discard sb.scratch.edgeBvh.update(sb.scratch.edgeProxies[ei], ab)

  var ctx = CcdTeamCtx[T](
    sb: addr sb,
    xi: xi,
    gapFactor: gapFactor,
    maxIters: maxIters,
    poolLen: int(sb.scratch.edgeBvh.nodePoolLen()),
  )

  # 2. Parallel VF detection -> deterministic LSD radix sort -> serial XPBD projection
  if nT > 0:
    pool.parallelTeam(ccdVfTeamWorker[T], addr ctx)
    var totalVf = 0
    for t in 0 ..< nThreads:
      totalVf += sb.scratch.ccdThreadVfHits[t].len
    sb.scratch.ccdVfHits.setLen(totalVf)
    var dst = 0
    for t in 0 ..< nThreads:
      let srcLen = sb.scratch.ccdThreadVfHits[t].len
      for k in 0 ..< srcLen:
        sb.scratch.ccdVfHits[dst] = sb.scratch.ccdThreadVfHits[t][k]
        inc dst
    radixSortByKey(sb.scratch.ccdVfHits, sb.scratch.ccdVfRadixBuf, ccdVfHitKey[T])
    projectVfHits(sb, xi, mu, epsW)

  # 3. Parallel EE broadphase + LSD radix sort + parallel ACCD -> serial XPBD projection
  if nE > 1:
    ctx.poolLen = int(sb.scratch.edgeBvh.nodePoolLen())
    pool.parallelTeam(ccdEdgeBpTeamWorker[T], addr ctx)
    var totalPairs = 0
    for t in 0 ..< nThreads:
      totalPairs += sb.scratch.ccdThreadEdgePairs[t].len
    sb.scratch.ccdEdgePairs.setLen(totalPairs)
    var dstP = 0
    for t in 0 ..< nThreads:
      let srcLen = sb.scratch.ccdThreadEdgePairs[t].len
      for k in 0 ..< srcLen:
        sb.scratch.ccdEdgePairs[dstP] = sb.scratch.ccdThreadEdgePairs[t][k]
        inc dstP
    sortBodyPairsRadix(sb.scratch.ccdEdgePairs, sb.scratch.ccdEdgeRadixBuf)

    if sb.scratch.ccdEdgePairs.len > 0:
      pool.parallelTeam(ccdEeTeamWorker[T], addr ctx)
      var totalEe = 0
      for t in 0 ..< nThreads:
        totalEe += sb.scratch.ccdThreadEeHits[t].len
      sb.scratch.ccdEeHits.setLen(totalEe)
      var dstE = 0
      for t in 0 ..< nThreads:
        let srcLen = sb.scratch.ccdThreadEeHits[t].len
        for k in 0 ..< srcLen:
          sb.scratch.ccdEeHits[dstE] = sb.scratch.ccdThreadEeHits[t][k]
          inc dstE
      projectEeHits(sb, xi, mu, epsW)


proc stepSoftBody*[T: SomeFloat](
  sb: var SoftBody[T];
  dt: T;
  gravity: Vec3[T] = defaultEarthGravity[T]();
  planes: openArray[SoftPlane[T]] = [];
  cfg: SoftSolverConfig[T] = defaultSoftSolverConfig[T]();
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) =
  ## Advances sb by dt using cfg.substeps Small-Steps XPBD substeps (zero steady-state allocs).
  let n = sb.localPos.len
  if n == 0 or dt <= T(0):
    return
  let substeps = max(1, cfg.substeps)
  let passes = max(1, cfg.contactPasses)
  let h = dt / T(substeps)
  let hasPlanes = planes.len > 0
  let doSelf = cfg.enableSelfCollision and sb.vertexRadius > T(0)
  let doSweptCcd = cfg.enableSweptCcd and (sb.tris.len > 0 or sb.surfEdges.len > 0)
  if cfg.useSimdSnh and sb.tets.len > 0:
    sb.packTetColorsWide4()

  ensureSoftScratch(sb, n, hasPlanes, doSelf, doSweptCcd)

  for _ in 0 ..< substeps:
    # 1. Semi-implicit prediction
    for i in 0 ..< n:
      sb.prevLocalPos[i] = sb.localPos[i]
      if sb.invMass[i] > T(0):
        let acc = gravity + sb.extAccel[i]
        sb.vel[i] = sb.vel[i] + acc * h
        sb.localPos[i] = sb.localPos[i] + sb.vel[i] * h

    if hasPlanes:
      for i in 0 ..< n:
        sb.scratch.penAccum[i] = T(0)

    # 2. Interleaved elasticity + plane-contact projection passes
    for _ in 0 ..< passes:
      if cfg.useSimdSnh and sb.tets.len > 0:
        for i in 0 ..< sb.edges.len:
          let e = sb.edges[i]
          solveDistance(sb.localPos, sb.invMass, e.a, e.b, e.restLen, e.compliance, h)
        if cfg.useDihedralBend:
          for i in 0 ..< sb.hinges.len:
            solveDihedralBend(sb.localPos, sb.invMass, sb.hinges[i], h)
        else:
          for i in 0 ..< sb.hinges.len:
            if sb.hinges[i].isoValid:
              solveIsometricBend(sb.localPos, sb.invMass, sb.hinges[i], h)
            else:
              solveDihedralBend(sb.localPos, sb.invMass, sb.hinges[i], h)
        for i in 0 ..< sb.lra.len:
          solveLra(sb.localPos, sb.invMass, sb.lra[i])
        for c in 0 ..< sb.tetColors.buckets.len:
          let chStart = int(sb.tetWide4ColorOffsets[c])
          let chEnd = int(sb.tetWide4ColorOffsets[c + 1])
          for ch in chStart ..< chEnd:
            solveTetChunkWide4(sb.localPos, sb.invMass, sb.tetWide4[ch], sb.snhGamma, h, invStiffScale, invThermalStretch)
          let tStart = int(sb.tetWide4TailStart[c])
          let bLen = sb.tetColors.buckets[c].len
          for k in tStart ..< bLen:
            let ti = int(sb.tetColors.buckets[c][k])
            solveStableNeoHookeanCoupled(sb.localPos, sb.invMass, sb.tets[ti], sb.snhGamma, h, invStiffScale, invThermalStretch)
      else:
        solveConstraintsOnce(sb, h, cfg.useDihedralBend, invStiffScale, invThermalStretch)
      if hasPlanes:
        for pi in 0 ..< planes.len:
          let pl = planes[pi]
          let mu = max(T(0), min(pl.friction, cfg.friction))
          for i in 0 ..< n:
            if sb.invMass[i] <= T(0):
              continue
            let pw = sb.origin + sb.localPos[i]
            let sd = dot(pl.normal, pw) - pl.offset - sb.vertexRadius
            if sd < T(0):
              let pen = -sd
              sb.localPos[i] = sb.localPos[i] + pl.normal * pen
              sb.scratch.penAccum[i] += pen
              sb.scratch.penNormal[i] = pl.normal
              sb.scratch.penMu[i] = mu

    # 3. Positional Coulomb friction
    if hasPlanes:
      for i in 0 ..< n:
        if sb.invMass[i] > T(0) and sb.scratch.penAccum[i] > T(0):
          applyPositionalFriction(
            sb.localPos[i],
            sb.prevLocalPos[i],
            sb.scratch.penNormal[i],
            sb.scratch.penAccum[i],
            sb.scratch.penMu[i],
          )

    # 4. Self-collision repulsion via deterministic SpatialHash3D
    if doSelf:
      let minDist = T(2) * sb.vertexRadius
      sb.scratch.shGrid.rebuild(sb.localPos, minDist)
      sb.scratch.shGrid.queryPairs(sb.localPos, minDist, sb.scratch.shPairs)
      for k in 0 ..< sb.scratch.shPairs.len:
        let pair = sb.scratch.shPairs[k]
        let a = pair.a
        let b = pair.b
        let wa = sb.invMass[a]
        let wb = sb.invMass[b]
        let wSum = wa + wb
        if wSum <= T(0):
          continue
        let delta = sb.localPos[b] - sb.localPos[a]
        let dSq = lengthSq(delta)
        if dSq > T(1e-24) and dSq < minDist * minDist:
          let d = sqrt(dSq)
          let corr = (minDist - d) / (d * wSum)
          sb.localPos[a] = sb.localPos[a] - delta * (wa * corr)
          sb.localPos[b] = sb.localPos[b] + delta * (wb * corr)

    # 4b. Swept thin-shell VF & EE CCD
    if doSweptCcd:
      resolveSweptThinShellCcd(sb, cfg)

    # 5. Velocity derivation & damping
    let invH = T(1) / h
    let dampFactor = if cfg.velDamping > T(0): max(T(0), T(1) - cfg.velDamping * h) else: T(1)
    for i in 0 ..< n:
      if sb.invMass[i] > T(0):
        sb.vel[i] = (sb.localPos[i] - sb.prevLocalPos[i]) * invH * dampFactor
      else:
        sb.vel[i] = zeroVec3[T]()

# --- Deterministic Hypergraph-Colored Parallel XPBD Solver ---

type
  SoftBucketCtx[T: SomeFloat] = object
    sb: ptr SoftBody[T]
    bucket: ptr UncheckedArray[int32]
    h: T
    invStiffScale: T
    invThermalStretch: T
    useDihedral: bool

proc edgeBucketWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SoftBucketCtx[T]](ctx)
  let sb = c.sb
  let h = c.h
  for k in startIdx ..< endIdx:
    let ei = int(c.bucket[k])
    let e = sb[].edges[ei]
    solveDistance(sb[].localPos, sb[].invMass, e.a, e.b, e.restLen, e.compliance, h)

proc hingeBucketWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SoftBucketCtx[T]](ctx)
  let sb = c.sb
  let h = c.h
  let useDih = c.useDihedral
  for k in startIdx ..< endIdx:
    let hi = int(c.bucket[k])
    if useDih:
      solveDihedralBend(sb[].localPos, sb[].invMass, sb[].hinges[hi], h)
    else:
      if sb[].hinges[hi].isoValid:
        solveIsometricBend(sb[].localPos, sb[].invMass, sb[].hinges[hi], h)
      else:
        solveDihedralBend(sb[].localPos, sb[].invMass, sb[].hinges[hi], h)

proc tetBucketWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SoftBucketCtx[T]](ctx)
  let sb = c.sb
  let h = c.h
  let invS = c.invStiffScale
  let invTh = c.invThermalStretch
  let gamma = sb[].snhGamma
  for k in startIdx ..< endIdx:
    let ti = int(c.bucket[k])
    solveStableNeoHookeanCoupled(sb[].localPos, sb[].invMass, sb[].tets[ti], gamma, h, invS, invTh)

type
  TetWide4BucketCtx[T: SomeFloat] = object
    sb: ptr SoftBody[T]
    chunkStart: int
    h: T
    invStiffScale: T
    invThermalStretch: T

proc tetWide4BucketWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr TetWide4BucketCtx[T]](ctx)
  let sb = c.sb
  let h = c.h
  let invS = c.invStiffScale
  let invTh = c.invThermalStretch
  let gamma = sb[].snhGamma
  let base = c.chunkStart
  for k in startIdx ..< endIdx:
    solveTetChunkWide4(sb[].localPos, sb[].invMass, sb[].tetWide4[base + k], gamma, h, invS, invTh)

proc solveConstraintsColoredParallel[T: SomeFloat](
  sb: var SoftBody[T];
  h: T;
  useDihedralBend: bool;
  useSimdSnh: bool;
  pool: var ForkJoinPool;
  minParallelBucket: int;
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) =
  let sbPtr = addr sb
  let parEnabled = pool.threadCount() > 1
  let chunk = 32

  for c in 0 ..< sb.edgeColors.buckets.len:
    let bLen = sb.edgeColors.buckets[c].len
    if bLen == 0:
      continue
    if parEnabled and bLen >= minParallelBucket:
      var ctx = SoftBucketCtx[T](
        sb: sbPtr,
        bucket: cast[ptr UncheckedArray[int32]](addr sb.edgeColors.buckets[c][0]),
        h: h,
      )
      pool.parallelFor(bLen, chunk, edgeBucketWorker[T], addr ctx)
    else:
      for k in 0 ..< bLen:
        let e = sb.edges[int(sb.edgeColors.buckets[c][k])]
        solveDistance(sb.localPos, sb.invMass, e.a, e.b, e.restLen, e.compliance, h)

  for c in 0 ..< sb.hingeColors.buckets.len:
    let bLen = sb.hingeColors.buckets[c].len
    if bLen == 0:
      continue
    if parEnabled and bLen >= minParallelBucket:
      var ctx = SoftBucketCtx[T](
        sb: sbPtr,
        bucket: cast[ptr UncheckedArray[int32]](addr sb.hingeColors.buckets[c][0]),
        h: h,
        useDihedral: useDihedralBend,
      )
      pool.parallelFor(bLen, chunk, hingeBucketWorker[T], addr ctx)
    else:
      for k in 0 ..< bLen:
        let hi = int(sb.hingeColors.buckets[c][k])
        if useDihedralBend:
          solveDihedralBend(sb.localPos, sb.invMass, sb.hinges[hi], h)
        else:
          if sb.hinges[hi].isoValid:
            solveIsometricBend(sb.localPos, sb.invMass, sb.hinges[hi], h)
          else:
            solveDihedralBend(sb.localPos, sb.invMass, sb.hinges[hi], h)

  for i in 0 ..< sb.lra.len:
    solveLra(sb.localPos, sb.invMass, sb.lra[i])

  if useSimdSnh:
    for c in 0 ..< sb.tetColors.buckets.len:
      let chStart = int(sb.tetWide4ColorOffsets[c])
      let chEnd = int(sb.tetWide4ColorOffsets[c + 1])
      let chCount = chEnd - chStart
      let bLen = sb.tetColors.buckets[c].len
      if chCount > 0:
        if parEnabled and bLen >= minParallelBucket and chCount >= 4:
          let grain = max(1, chCount div (pool.threadCount() * 2))
          var ctx = TetWide4BucketCtx[T](sb: sbPtr, chunkStart: chStart, h: h, invStiffScale: invStiffScale, invThermalStretch: invThermalStretch)
          pool.parallelFor(chCount, grain, tetWide4BucketWorker[T], addr ctx)
        else:
          for ch in chStart ..< chEnd:
            solveTetChunkWide4(sb.localPos, sb.invMass, sb.tetWide4[ch], sb.snhGamma, h, invStiffScale, invThermalStretch)
      let tStart = int(sb.tetWide4TailStart[c])
      for k in tStart ..< bLen:
        let ti = int(sb.tetColors.buckets[c][k])
        solveStableNeoHookeanCoupled(sb.localPos, sb.invMass, sb.tets[ti], sb.snhGamma, h, invStiffScale, invThermalStretch)
  else:
    for c in 0 ..< sb.tetColors.buckets.len:
      let bLen = sb.tetColors.buckets[c].len
      if bLen == 0:
        continue
      if parEnabled and bLen >= minParallelBucket:
        var ctx = SoftBucketCtx[T](
          sb: sbPtr,
          bucket: cast[ptr UncheckedArray[int32]](addr sb.tetColors.buckets[c][0]),
          h: h,
          invStiffScale: invStiffScale,
          invThermalStretch: invThermalStretch,
        )
        pool.parallelFor(bLen, chunk, tetBucketWorker[T], addr ctx)
      else:
        for k in 0 ..< bLen:
          let ti = int(sb.tetColors.buckets[c][k])
          solveStableNeoHookeanCoupled(sb.localPos, sb.invMass, sb.tets[ti], sb.snhGamma, h, invStiffScale, invThermalStretch)

type
  SoftTetTeamCtx[T: SomeFloat] = object
    sb: ptr SoftBody[T]
    bar: ptr SenseBarrier
    gravity: Vec3[T]
    planes: ptr UncheckedArray[SoftPlane[T]]
    nPlanes: int
    friction: T
    velDamping: T
    substeps: int
    passes: int
    h: T
    useSimdSnh: bool
    invStiffScale: T
    invThermalStretch: T

proc stepSoftBodyTetTeamWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  ## Fused single-parallelTeam XPBD tet-mesh solver: runs all substeps, color buckets,
  ## plane collisions, positional friction, and velocity update inside 1 parallelTeam epoch
  ## with 100% bitwise parity against serial and parallelFor paths.
  let c = cast[ptr SoftTetTeamCtx[T]](ctx)
  let sb = c.sb
  let bar = c.bar
  let n = sb[].localPos.len
  let h = c.h
  let invH = T(1) / h
  let dampFactor = if c.velDamping > T(0): max(T(0), T(1) - c.velDamping * h) else: T(1)
  let hasPlanes = c.nPlanes > 0
  let vLo = (tid * n) div numThreads
  let vHi = ((tid + 1) * n) div numThreads
  let nColors = sb[].tetColors.buckets.len
  var sense = false

  for _ in 0 ..< c.substeps:
    for i in vLo ..< vHi:
      sb[].prevLocalPos[i] = sb[].localPos[i]
      if sb[].invMass[i] > T(0):
        let acc = c.gravity + sb[].extAccel[i]
        sb[].vel[i] = sb[].vel[i] + acc * h
        sb[].localPos[i] = sb[].localPos[i] + sb[].vel[i] * h
      if hasPlanes:
        sb[].scratch.penAccum[i] = T(0)
    bar[].wait(sense)

    for _ in 0 ..< c.passes:
      if c.useSimdSnh:
        for col in 0 ..< nColors:
          let chStart = int(sb[].tetWide4ColorOffsets[col])
          let chEnd = int(sb[].tetWide4ColorOffsets[col + 1])
          let chCount = chEnd - chStart
          let bLen = sb[].tetColors.buckets[col].len
          if chCount > 0:
            let cLo = (tid * chCount) div numThreads
            let cHi = ((tid + 1) * chCount) div numThreads
            for k in cLo ..< cHi:
              solveTetChunkWide4(sb[].localPos, sb[].invMass, sb[].tetWide4[chStart + k], sb[].snhGamma, h, c.invStiffScale, c.invThermalStretch)
          let tStart = int(sb[].tetWide4TailStart[col])
          let tCount = bLen - tStart
          if tCount > 0:
            let tLo = (tid * tCount) div numThreads
            let tHi = ((tid + 1) * tCount) div numThreads
            for k in tLo ..< tHi:
              let ti = int(sb[].tetColors.buckets[col][tStart + k])
              solveStableNeoHookeanCoupled(sb[].localPos, sb[].invMass, sb[].tets[ti], sb[].snhGamma, h, c.invStiffScale, c.invThermalStretch)
          bar[].wait(sense)
      else:
        for col in 0 ..< nColors:
          let bLen = sb[].tetColors.buckets[col].len
          if bLen == 0:
            continue
          let kLo = (tid * bLen) div numThreads
          let kHi = ((tid + 1) * bLen) div numThreads
          for k in kLo ..< kHi:
            let ti = int(sb[].tetColors.buckets[col][k])
            solveStableNeoHookeanCoupled(sb[].localPos, sb[].invMass, sb[].tets[ti], sb[].snhGamma, h, c.invStiffScale, c.invThermalStretch)
          bar[].wait(sense)

      if hasPlanes:
        for pi in 0 ..< c.nPlanes:
          let pl = c.planes[pi]
          let mu = max(T(0), min(pl.friction, c.friction))
          for i in vLo ..< vHi:
            if sb[].invMass[i] <= T(0):
              continue
            let pw = sb[].origin + sb[].localPos[i]
            let sd = dot(pl.normal, pw) - pl.offset - sb[].vertexRadius
            if sd < T(0):
              let pen = -sd
              sb[].localPos[i] = sb[].localPos[i] + pl.normal * pen
              sb[].scratch.penAccum[i] += pen
              sb[].scratch.penNormal[i] = pl.normal
              sb[].scratch.penMu[i] = mu
        bar[].wait(sense)

    if hasPlanes:
      for i in vLo ..< vHi:
        if sb[].invMass[i] > T(0) and sb[].scratch.penAccum[i] > T(0):
          applyPositionalFriction(
            sb[].localPos[i],
            sb[].prevLocalPos[i],
            sb[].scratch.penNormal[i],
            sb[].scratch.penAccum[i],
            sb[].scratch.penMu[i],
          )

    for i in vLo ..< vHi:
      if sb[].invMass[i] > T(0):
        sb[].vel[i] = (sb[].localPos[i] - sb[].prevLocalPos[i]) * invH * dampFactor
      else:
        sb[].vel[i] = zeroVec3[T]()
    bar[].wait(sense)

proc stepSoftBodyParallel*[T: SomeFloat](
  sb: var SoftBody[T];
  dt: T;
  pool: var ForkJoinPool;
  gravity: Vec3[T] = defaultEarthGravity[T]();
  planes: openArray[SoftPlane[T]] = [];
  cfg: SoftSolverConfig[T] = defaultSoftSolverConfig[T]();
  minParallelBucket: int = 128;
  invStiffScale: T = T(1);
  invThermalStretch: T = T(1);
) =
  ## Deterministic multi-threaded XPBD solver using vertex-disjoint hypergraph color buckets.
  ## Produces 100% bitwise-identical hashSoftBody across all thread counts T = 1, 2, 4, 8.
  let n = sb.localPos.len
  if n == 0 or dt <= T(0):
    return
  sb.ensureColors()
  let substeps = max(1, cfg.substeps)
  let passes = max(1, cfg.contactPasses)
  let h = dt / T(substeps)
  let hasPlanes = planes.len > 0
  let doSelf = cfg.enableSelfCollision and sb.vertexRadius > T(0)
  let doSweptCcd = cfg.enableSweptCcd and (sb.tris.len > 0 or sb.surfEdges.len > 0)
  if cfg.useSimdSnh and sb.tets.len > 0:
    sb.packTetColorsWide4()

  ensureSoftScratch(sb, n, hasPlanes, doSelf, doSweptCcd)

  if pool.threadCount() > 1 and sb.tets.len > 0 and sb.edges.len == 0 and
     sb.hinges.len == 0 and sb.lra.len == 0 and not doSelf and not doSweptCcd:
    let barPtr = pool.teamBarrier()
    var tCtx = SoftTetTeamCtx[T](
      sb: addr sb,
      bar: barPtr,
      gravity: gravity,
      planes: if hasPlanes: cast[ptr UncheckedArray[SoftPlane[T]]](unsafeAddr planes[0]) else: nil,
      nPlanes: planes.len,
      friction: cfg.friction,
      velDamping: cfg.velDamping,
      substeps: substeps,
      passes: passes,
      h: h,
      useSimdSnh: cfg.useSimdSnh,
      invStiffScale: invStiffScale,
      invThermalStretch: invThermalStretch,
    )
    pool.parallelTeam(stepSoftBodyTetTeamWorker[T], addr tCtx)
    return

  for _ in 0 ..< substeps:
    for i in 0 ..< n:
      sb.prevLocalPos[i] = sb.localPos[i]
      if sb.invMass[i] > T(0):
        let acc = gravity + sb.extAccel[i]
        sb.vel[i] = sb.vel[i] + acc * h
        sb.localPos[i] = sb.localPos[i] + sb.vel[i] * h

    if hasPlanes:
      for i in 0 ..< n:
        sb.scratch.penAccum[i] = T(0)

    for _ in 0 ..< passes:
      solveConstraintsColoredParallel(sb, h, cfg.useDihedralBend, cfg.useSimdSnh, pool, minParallelBucket, invStiffScale, invThermalStretch)
      if hasPlanes:
        for pi in 0 ..< planes.len:
          let pl = planes[pi]
          let mu = max(T(0), min(pl.friction, cfg.friction))
          for i in 0 ..< n:
            if sb.invMass[i] <= T(0):
              continue
            let pw = sb.origin + sb.localPos[i]
            let sd = dot(pl.normal, pw) - pl.offset - sb.vertexRadius
            if sd < T(0):
              let pen = -sd
              sb.localPos[i] = sb.localPos[i] + pl.normal * pen
              sb.scratch.penAccum[i] += pen
              sb.scratch.penNormal[i] = pl.normal
              sb.scratch.penMu[i] = mu

    if hasPlanes:
      for i in 0 ..< n:
        if sb.invMass[i] > T(0) and sb.scratch.penAccum[i] > T(0):
          applyPositionalFriction(
            sb.localPos[i],
            sb.prevLocalPos[i],
            sb.scratch.penNormal[i],
            sb.scratch.penAccum[i],
            sb.scratch.penMu[i],
          )

    if doSelf:
      let minDist = T(2) * sb.vertexRadius
      sb.scratch.shGrid.rebuild(sb.localPos, minDist)
      sb.scratch.shGrid.queryPairs(sb.localPos, minDist, sb.scratch.shPairs)
      for k in 0 ..< sb.scratch.shPairs.len:
        let pair = sb.scratch.shPairs[k]
        let a = pair.a
        let b = pair.b
        let wa = sb.invMass[a]
        let wb = sb.invMass[b]
        let wSum = wa + wb
        if wSum <= T(0):
          continue
        let delta = sb.localPos[b] - sb.localPos[a]
        let dSq = lengthSq(delta)
        if dSq > T(1e-24) and dSq < minDist * minDist:
          let d = sqrt(dSq)
          let corr = (minDist - d) / (d * wSum)
          sb.localPos[a] = sb.localPos[a] - delta * (wa * corr)
          sb.localPos[b] = sb.localPos[b] + delta * (wb * corr)

    if doSweptCcd:
      resolveSweptThinShellCcdParallel(sb, cfg, pool)

    let invH = T(1) / h
    let dampFactor = if cfg.velDamping > T(0): max(T(0), T(1) - cfg.velDamping * h) else: T(1)
    for i in 0 ..< n:
      if sb.invMass[i] > T(0):
        sb.vel[i] = (sb.localPos[i] - sb.prevLocalPos[i]) * invH * dampFactor
      else:
        sb.vel[i] = zeroVec3[T]()
