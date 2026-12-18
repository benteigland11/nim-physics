## Layer 5: Small-Steps XPBD Soft-Body Solver parameterized over `T: SomeFloat`.
##
## Implements Macklin et al. (2019) "Small Steps in Physics Simulation" and
## Mueller et al. (2020) §3.5 positional Coulomb friction with interleaved
## elasticity + contact projection passes, deterministic SpatialHash3D self-collision,
## zero steady-state allocations, and deterministic hypergraph-colored parallel stepping.

import std/math
import ../math/vec3
import ../parallel/pool
import ./spatial_hash
import ./constraints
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

func defaultSoftSolverConfig*[T: SomeFloat](): SoftSolverConfig[T] {.inline.} =
  SoftSolverConfig[T](
    substeps: 10,
    contactPasses: 2,
    velDamping: T(0),
    enableSelfCollision: false,
    friction: T(0.5),
    useDihedralBend: false,
  )

func softPlane*[T: SomeFloat](normal: Vec3[T]; offset: T; friction: T = T(0.5)): SoftPlane[T] {.inline.} =
  SoftPlane[T](normal: normalize(normal), offset: offset, friction: max(T(0), friction))

proc solveConstraintsOnce*[T: SomeFloat](
  sb: var SoftBody[T];
  h: T;
  useDihedralBend: bool = false;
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
    solveStableNeoHookeanCoupled(sb.localPos, sb.invMass, sb.tets[i], sb.snhGamma, h)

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

proc ensureSoftScratch[T: SomeFloat](
  sb: var SoftBody[T];
  n: int;
  hasPlanes, doSelf: bool;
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

proc stepSoftBody*[T: SomeFloat](
  sb: var SoftBody[T];
  dt: T;
  gravity: Vec3[T] = defaultEarthGravity[T]();
  planes: openArray[SoftPlane[T]] = [];
  cfg: SoftSolverConfig[T] = defaultSoftSolverConfig[T]();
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

  ensureSoftScratch(sb, n, hasPlanes, doSelf)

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
      solveConstraintsOnce(sb, h, cfg.useDihedralBend)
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
  let gamma = sb[].snhGamma
  for k in startIdx ..< endIdx:
    let ti = int(c.bucket[k])
    solveStableNeoHookeanCoupled(sb[].localPos, sb[].invMass, sb[].tets[ti], gamma, h)

proc solveConstraintsColoredParallel[T: SomeFloat](
  sb: var SoftBody[T];
  h: T;
  useDihedralBend: bool;
  pool: var ForkJoinPool;
  minParallelBucket: int;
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

  for c in 0 ..< sb.tetColors.buckets.len:
    let bLen = sb.tetColors.buckets[c].len
    if bLen == 0:
      continue
    if parEnabled and bLen >= minParallelBucket:
      var ctx = SoftBucketCtx[T](
        sb: sbPtr,
        bucket: cast[ptr UncheckedArray[int32]](addr sb.tetColors.buckets[c][0]),
        h: h,
      )
      pool.parallelFor(bLen, chunk, tetBucketWorker[T], addr ctx)
    else:
      for k in 0 ..< bLen:
        let ti = int(sb.tetColors.buckets[c][k])
        solveStableNeoHookeanCoupled(sb.localPos, sb.invMass, sb.tets[ti], sb.snhGamma, h)

proc stepSoftBodyParallel*[T: SomeFloat](
  sb: var SoftBody[T];
  dt: T;
  pool: var ForkJoinPool;
  gravity: Vec3[T] = defaultEarthGravity[T]();
  planes: openArray[SoftPlane[T]] = [];
  cfg: SoftSolverConfig[T] = defaultSoftSolverConfig[T]();
  minParallelBucket: int = 128;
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

  ensureSoftScratch(sb, n, hasPlanes, doSelf)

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
      solveConstraintsColoredParallel(sb, h, cfg.useDihedralBend, pool, minParallelBucket)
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

    let invH = T(1) / h
    let dampFactor = if cfg.velDamping > T(0): max(T(0), T(1) - cfg.velDamping * h) else: T(1)
    for i in 0 ..< n:
      if sb.invMass[i] > T(0):
        sb.vel[i] = (sb.localPos[i] - sb.prevLocalPos[i]) * invH * dampFactor
      else:
        sb.vel[i] = zeroVec3[T]()
