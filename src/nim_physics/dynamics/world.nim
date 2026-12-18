## High-Level Deterministic 3D Rigid-Body Physics World parameterized over `T: SomeFloat`.
##
## Integrates:
## - Layer 0 Math & Layer 1 Rotational Dynamics (implicit gyroscopic Euler / splitting)
## - Layer 2 Dynamic AABB Tree Broadphase, Narrowphase (Analytic + GJK/EPA), Queries & CCD
## - Layer 3 BodyArena, ContactCache, Islands, Graph Coloring, Sleeping, Joints & TGS_Soft Solver
## - Deterministic Multi-Threaded Island & Narrowphase Execution via ForkJoinPool

import std/math
import ../math/[scalar, vec3, mat3, quat, transform, aabb, simd4]
import ../rotation_dynamics
import ../determinism
import ../collision/[shapes, broadphase, manifold, gjk_epa, analytic, queries]
import ../parallel/pool
import ./arena
import ./islands
import ./graph_color
import ./sleeping
import ./contact_cache
import ./solver
import ./solver_simd
import ./joints

type
  WorldRayHit*[T: SomeFloat] = object
    hit*: bool
    body*: BodyHandle
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  WorldSweepHit*[T: SomeFloat] = object
    hit*: bool
    body*: BodyHandle
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  ParallelWorldConfig* = object
    minParallelPairs*: int
    narrowphaseChunk*: int
    minParallelIslands*: int
    minIntraIslandContacts*: int
    minColorBucketParallel*: int
    minParallelBroadphaseLeaves*: int
    substepBarrierSpinIters*: int

  WorldScratch*[T: SomeFloat] = object
    pairs*: seq[BodyPair]
    bvhStack*: seq[int32]
    contacts*: seq[SolverContact[T]]
    islandEdges*: seq[tuple[a, b: int32]]
    colorEdges*: seq[tuple[a, b: int32]]
    ufParent*: seq[int32]
    ufRank*: seq[uint8]
    rootToIsland*: seq[int32]
    bodyMask*: seq[uint64]
    pairRadixBuf*: seq[BodyPair]
    bpThreadPairs*: seq[seq[BodyPair]]
    bpThreadStacks*: seq[seq[int32]]
    narrowManifolds*: seq[ContactManifold[T]]
    narrowContacts*: seq[SolverContact[T]]
    narrowValid*: seq[bool]
    islandContacts*: seq[seq[int32]]
    islandJoints*: seq[seq[int32]]
    activeIslands*: seq[int32]
    islandWork*: seq[int32]
    simdScratch*: ColoredSimdScratch[T]

  PhysicsWorld*[T: SomeFloat] = object
    cfg*: SolverConfig[T]
    sleepCfg*: SleepConfig[T]
    arena*: BodyArena[T]
    bvh*: DynamicBvh[T]
    cache*: ContactCache[T]
    joints*: seq[JointState[T]]
    sleepTrackers: seq[SleepTracker[T]]
    lastIslands*: IslandResult
    lastColors*: GraphColorResult
    scratch*: WorldScratch[T]

func defaultParallelWorldConfig*(): ParallelWorldConfig {.inline.} =
  ParallelWorldConfig(
    minParallelPairs: 128,
    narrowphaseChunk: 16,
    minParallelIslands: 2,
    minIntraIslandContacts: 128,
    minColorBucketParallel: 32,
    minParallelBroadphaseLeaves: 128,
    substepBarrierSpinIters: 2_000,
  )

proc initWorld*[T: SomeFloat](
  cfg: SolverConfig[T] = defaultSolverConfig[T]();
  sleepCfg: SleepConfig[T] = defaultSleepConfig[T]();
  initialBodyCap: int = 64;
): PhysicsWorld[T] =
  PhysicsWorld[T](
    cfg: cfg,
    sleepCfg: sleepCfg,
    arena: initBodyArena[T](initialBodyCap),
    bvh: initDynamicBvh[T](max(16, initialBodyCap * 2)),
    cache: initContactCache[T](initialBodyCap),
    joints: @[],
    sleepTrackers: newSeqOfCap[SleepTracker[T]](initialBodyCap),
  )

proc bodyCount*[T: SomeFloat](w: PhysicsWorld[T]): int {.inline.} =
  w.arena.len

proc createBody*[T: SomeFloat](w: var PhysicsWorld[T]; def: BodyDef[T]): BodyHandle =
  result = w.arena.createBody(def)
  let dIdx = int(w.arena.denseIndex(result))
  let xf = transform(w.arena.sims[dIdx].rot, w.arena.sims[dIdx].pos)
  let ab = computeAabb(w.arena.sims[dIdx].shape, xf)
  w.arena.metas[dIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.add(SleepTracker[T]())

proc destroyBody*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle): bool =
  if not w.arena.isAlive(h):
    return false
  let dIdx = int(w.arena.denseIndex(h))
  let lastIdx = w.arena.len - 1

  if w.arena.metas[dIdx].proxyId != NullProxy:
    w.bvh.remove(w.arena.metas[dIdx].proxyId)

  if dIdx != lastIdx:
    w.sleepTrackers[dIdx] = w.sleepTrackers[lastIdx]
    let movedProxy = w.arena.metas[lastIdx].proxyId
    if movedProxy != NullProxy:
      w.bvh.remove(movedProxy)
    let xf = transform(w.arena.sims[lastIdx].rot, w.arena.sims[lastIdx].pos)
    let ab = computeAabb(w.arena.sims[lastIdx].shape, xf)
    w.arena.metas[lastIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.setLen(lastIdx)

  for ji in 0 ..< w.joints.len:
    if w.joints[ji].alive and (w.joints[ji].def.bodyA == h or w.joints[ji].def.bodyB == h):
      w.joints[ji].alive = false

  w.arena.destroyBody(h)

proc wakeIslandOf*[T: SomeFloat](w: var PhysicsWorld[T]; denseIdx: int) =
  if denseIdx < 0 or denseIdx >= w.arena.len:
    return
  let targetIsland = w.arena.metas[denseIdx].islandId
  w.arena.setAwake(denseIdx)
  w.sleepTrackers[denseIdx].resetSleepTracker()
  if targetIsland >= 0:
    for i in 0 ..< w.arena.len:
      if w.arena.metas[i].islandId == targetIsland and w.arena.sims[i].kind == btDynamic:
        w.arena.setAwake(i)
        w.sleepTrackers[i].resetSleepTracker()

proc wakeBody*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0:
    w.wakeIslandOf(dIdx)

proc applyForce*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; force: Vec3[T]) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0 and w.arena.sims[dIdx].kind == btDynamic:
    w.wakeIslandOf(dIdx)
    w.arena.sims[dIdx].force = w.arena.sims[dIdx].force + force

proc applyImpulse*[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: BodyHandle;
  impulse: Vec3[T];
  worldPoint: Vec3[T];
) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0 and w.arena.sims[dIdx].kind == btDynamic:
    w.wakeIslandOf(dIdx)
    let im = w.arena.states[dIdx].invMass
    let iI = w.arena.sims[dIdx].invInertiaWorld
    let r = worldPoint - w.arena.sims[dIdx].pos
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impulse * im
    w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + (iI * cross(r, impulse))

proc applyImpulse*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; impulse: Vec3[T]) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0 and w.arena.sims[dIdx].kind == btDynamic:
    w.wakeIslandOf(dIdx)
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impulse * w.arena.states[dIdx].invMass

proc addJoint*[T: SomeFloat](w: var PhysicsWorld[T]; def: JointDef[T]): JointHandle =
  for i in 0 ..< w.joints.len:
    if not w.joints[i].alive:
      let nextGen = if w.joints[i].gen == high(uint32): 1'u32 else: w.joints[i].gen + 1'u32
      w.joints[i] = JointState[T](alive: true, gen: nextGen, def: def, idxA: -1, idxB: -1)
      w.wakeBody(def.bodyA)
      w.wakeBody(def.bodyB)
      return JointHandle(index: uint32(i), gen: nextGen)

  let idx = uint32(w.joints.len)
  w.joints.add(JointState[T](alive: true, gen: 1'u32, def: def, idxA: -1, idxB: -1))
  w.wakeBody(def.bodyA)
  w.wakeBody(def.bodyB)
  JointHandle(index: idx, gen: 1'u32)

proc removeJoint*[T: SomeFloat](w: var PhysicsWorld[T]; h: JointHandle): bool =
  let idx = int(h.index)
  if idx < 0 or idx >= w.joints.len or not w.joints[idx].alive or w.joints[idx].gen != h.gen:
    return false
  w.joints[idx].alive = false
  true

proc collideWithSpeculative[T: SomeFloat](
  sA: ConvexShape[T]; xfA: Transform[T];
  sB: ConvexShape[T]; xfB: Transform[T];
  specMargin: T;
): ContactManifold[T] =
  result = collideShapes(sA, xfA, sB, xfB)
  if result.count > 0 or specMargin <= T(0):
    return
  let origin = xfA.translation
  let xfALoc = transform(xfA.rotation, zeroVec3[T]())
  let xfBLoc = transform(xfB.rotation, xfB.translation - origin)
  let gjk = gjkClosestShapes(sA, xfALoc, sB, xfBLoc)
  if not gjk.intersecting and gjk.distance <= specMargin and gjk.distance > T(0):
    let pA = gjk.pointA + origin
    let pB = gjk.pointB + origin
    let diff = pB - pA
    let dLen = length(diff)
    if dLen > eps[T]():
      let n = diff * (T(1) / dLen)
      result.normal = n
      result.count = 1
      result.points[0] = ContactPoint[T](
        worldA: pA,
        worldB: pB,
        localA: transformPoint(inverse(xfA), pA),
        localB: transformPoint(inverse(xfB), pB),
        penetration: -gjk.distance,
        featureId: 0x2000'u64,
      )

proc raycast*[T: SomeFloat](
  w: PhysicsWorld[T];
  origin, dir: Vec3[T];
  maxFraction: T = T(1);
  ignoreBody: BodyHandle = InvalidBodyHandle;
): WorldRayHit[T] =
  var best = WorldRayHit[T](hit: false, body: InvalidBodyHandle, fraction: maxFraction)
  let worldPtr = unsafeAddr w
  w.bvh.raycastAabb(origin, dir, maxFraction, proc(userId: int32; curMax: T): T =
    let idx = int(userId)
    let sim = worldPtr[].arena.sims[idx]
    if sim.handle == ignoreBody:
      return curMax
    let xf = transform(sim.rot, sim.pos)
    let h = raycastShape(sim.shape, xf, origin, dir, curMax)
    if h.hit and h.fraction < best.fraction:
      best = WorldRayHit[T](
        hit: true,
        body: sim.handle,
        fraction: h.fraction,
        point: h.point,
        normal: h.normal,
      )
      return h.fraction
    curMax
  )
  best

proc sweepShape*[T: SomeFloat](
  w: PhysicsWorld[T];
  shape: ConvexShape[T];
  xf: Transform[T];
  disp: Vec3[T];
  maxFraction: T = T(1);
  ignoreBody: BodyHandle = InvalidBodyHandle;
): WorldSweepHit[T] =
  var best = WorldSweepHit[T](hit: false, body: InvalidBodyHandle, fraction: maxFraction)
  let bounds = computeAabb(shape, xf)
  let worldPtr = unsafeAddr w
  w.bvh.sweepAabb(bounds, disp, maxFraction, proc(userId: int32; curMax: T): T =
    let idx = int(userId)
    let sim = worldPtr[].arena.sims[idx]
    if sim.handle == ignoreBody:
      return curMax
    let xfB = transform(sim.rot, sim.pos)
    let h = castShape(shape, xf, disp * curMax, sim.shape, xfB, zeroVec3[T]())
    if h.hit:
      let f = h.fraction * curMax
      if f < best.fraction:
        best = WorldSweepHit[T](
          hit: true,
          body: sim.handle,
          fraction: f,
          point: h.point,
          normal: h.normal,
        )
        return f
    curMax
  )
  best

# --- Shared Single-Body Helpers (Guarantee Bitwise Equality Across Serial & Parallel) ---

proc integrateBodyForces*[T: SomeFloat](w: var PhysicsWorld[T]; i: int; h: T) {.inline.} =
  if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
    return
  let im = w.arena.states[i].invMass
  let acc = w.cfg.gravity * w.arena.sims[i].gravityScale + w.arena.sims[i].force * im
  w.arena.states[i].linVel = w.arena.states[i].linVel + acc * h
  if lengthSq(w.arena.sims[i].torque) > T(0):
    w.arena.states[i].angVel = w.arena.states[i].angVel + (w.arena.sims[i].invInertiaWorld * w.arena.sims[i].torque) * h

  if w.cfg.gyroMode != gmNone and lengthSq(w.arena.states[i].angVel) > T(0):
    let dInv = w.arena.sims[i].invInertiaBody
    if dInv.x > T(0) and dInv.y > T(0) and dInv.z > T(0):
      let iBody = vec3(T(1) / dInv.x, T(1) / dInv.y, T(1) / dInv.z)
      let qCur =
        if lengthSq(w.arena.states[i].deltaRotVec) > T(0):
          normalize(quatFromRotationVector(w.arena.states[i].deltaRotVec) * w.arena.sims[i].rot)
        else:
          w.arena.sims[i].rot
      let wBody = rotate(conj(qCur), w.arena.states[i].angVel)
      let wBodyNext =
        case w.cfg.gyroMode
        of gmImplicitEuler: gyroImplicitEulerBody(wBody, iBody, h, 1)
        of gmSplitting: (var qt = qCur; var wt = wBody; freeRigidSplitStep(qt, wt, iBody, h); wt)
        of gmNone: wBody
      w.arena.states[i].angVel = rotate(qCur, wBodyNext)

  if w.arena.sims[i].linDamping > T(0):
    w.arena.states[i].linVel = w.arena.states[i].linVel * (T(1) / (T(1) + h * w.arena.sims[i].linDamping))
  if w.arena.sims[i].angDamping > T(0):
    w.arena.states[i].angVel = w.arena.states[i].angVel * (T(1) / (T(1) + h * w.arena.sims[i].angDamping))

proc integrateBodyPosition*[T: SomeFloat](w: var PhysicsWorld[T]; i: int; h: T) {.inline.} =
  if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
    return
  w.arena.states[i].deltaPos = w.arena.states[i].deltaPos + w.arena.states[i].linVel * h
  w.arena.states[i].deltaRotVec = w.arena.states[i].deltaRotVec + w.arena.states[i].angVel * h

proc refreshBroadphase[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  let nBodies = w.arena.len
  let m = w.cfg.speculativeMargin
  for i in 0 ..< nBodies:
    if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
      continue
    let proxy = w.arena.metas[i].proxyId
    if proxy == NullProxy:
      continue
    let xf = transform(w.arena.sims[i].rot, w.arena.sims[i].pos)
    var ab = computeAabb(w.arena.sims[i].shape, xf)
    if m > T(0):
      ab.min = ab.min - vec3(m, m, m)
      ab.max = ab.max + vec3(m, m, m)
    let disp = w.arena.states[i].linVel * dt
    ab = merge(ab, Aabb[T](min: ab.min + disp, max: ab.max + disp))
    discard w.bvh.update(proxy, ab, disp)

  w.bvh.queryPairs(w.scratch.pairs, w.scratch.bvhStack, w.scratch.pairRadixBuf)

proc evalNarrowPair[T: SomeFloat](
  w: ptr PhysicsWorld[T];
  pairIdx: int;
  dt: T;
  outManifold: var ContactManifold[T];
): bool {.inline, gcsafe.} =
  let p = w[].scratch.pairs[pairIdx]
  let ia = p.a
  let ib = p.b
  let dynA = w[].arena.sims[ia].kind == btDynamic
  let dynB = w[].arena.sims[ib].kind == btDynamic
  if not dynA and not dynB:
    return false
  if (not dynA or w[].arena.isSleeping(ia)) and (not dynB or w[].arena.isSleeping(ib)):
    return false

  let hA = w[].arena.sims[ia].handle
  let hB = w[].arena.sims[ib].handle
  for ji in 0 ..< w[].joints.len:
    if w[].joints[ji].alive and not w[].joints[ji].def.collideConnected:
      let ja = w[].joints[ji].def.bodyA
      let jb = w[].joints[ji].def.bodyB
      if (ja == hA and jb == hB) or (ja == hB and jb == hA):
        return false

  let xfA = transform(w[].arena.sims[ia].rot, w[].arena.sims[ia].pos)
  let xfB = transform(w[].arena.sims[ib].rot, w[].arena.sims[ib].pos)
  let relDisp = length(w[].arena.states[ib].linVel - w[].arena.states[ia].linVel) * dt
  let pairSpec = if w[].cfg.speculativeMargin > T(0): max(w[].cfg.speculativeMargin, relDisp) else: T(0)

  outManifold = collideWithSpeculative(w[].arena.sims[ia].shape, xfA, w[].arena.sims[ib].shape, xfB, pairSpec)
  outManifold.count > 0

proc finishStepPostSolve[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  let nBodies = w.arena.len

  # 4. Opt-in Linear-Cast CCD clamp for fast bodies with ccdEnabled
  for i in 0 ..< nBodies:
    if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i) or not w.arena.metas[i].ccdEnabled:
      continue
    let disp = w.arena.states[i].deltaPos
    if lengthSq(disp) > eps[T]() * eps[T]():
      let xf = transform(w.arena.sims[i].rot, w.arena.sims[i].pos)
      let hit = w.sweepShape(w.arena.sims[i].shape, xf, disp, T(1), w.arena.sims[i].handle)
      if hit.hit and hit.fraction < T(1):
        w.arena.states[i].deltaPos = disp * max(T(0), hit.fraction - T(1e-3))
        let vn = dot(w.arena.states[i].linVel, hit.normal)
        if vn < T(0):
          w.arena.states[i].linVel = w.arena.states[i].linVel - hit.normal * vn

  # 5. Commit positions, rotations, world inertia, clear forces, update persistent BVH
  let m = w.cfg.speculativeMargin
  for i in 0 ..< nBodies:
    if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
      w.arena.sims[i].force = zeroVec3[T]()
      w.arena.sims[i].torque = zeroVec3[T]()
      continue
    let disp = w.arena.states[i].deltaPos
    w.arena.sims[i].pos = w.arena.sims[i].pos + disp
    let dTheta = w.arena.states[i].deltaRotVec
    if lengthSq(dTheta) > T(0):
      let dq = quatFromRotationVector(dTheta)
      w.arena.sims[i].rot = normalize(dq * w.arena.sims[i].rot)
    w.arena.sims[i].updateWorldInertia()
    w.arena.sims[i].force = zeroVec3[T]()
    w.arena.sims[i].torque = zeroVec3[T]()
    let xf = transform(w.arena.sims[i].rot, w.arena.sims[i].pos)
    var ab = computeAabb(w.arena.sims[i].shape, xf)
    if m > T(0):
      ab.min = ab.min - vec3(m, m, m)
      ab.max = ab.max + vec3(m, m, m)
    if w.arena.metas[i].proxyId != NullProxy:
      discard w.bvh.update(w.arena.metas[i].proxyId, ab, disp)

  # 6. Store solved impulses back into contact cache & swap buffers
  for ci in 0 ..< w.scratch.contacts.len:
    let cIdx = w.scratch.contacts[ci].cacheIdx
    for pi in 0 ..< w.scratch.contacts[ci].count:
      w.cache.curr[cIdx].manifold.points[pi].normalImpulse = w.scratch.contacts[ci].points[pi].normalImpulse
      w.cache.curr[cIdx].manifold.points[pi].tangentImpulse1 = w.scratch.contacts[ci].points[pi].tImpulse1
      w.cache.curr[cIdx].manifold.points[pi].tangentImpulse2 = w.scratch.contacts[ci].points[pi].tImpulse2
  w.cache.endFrame()

  # 7. Per-island Jolt 3-point bounding-sphere sleeping
  if w.cfg.enableSleeping:
    for isl in 0 ..< w.lastIslands.islandCount:
      var hasAwakeDyn = false
      var islandCanSleep = true
      for k in 0 ..< w.lastIslands.members[isl].len:
        let i = int(w.lastIslands.members[isl][k])
        if w.arena.sims[i].kind != btDynamic:
          continue
        if w.arena.isSleeping(i):
          continue
        hasAwakeDyn = true
        let canSleep = updateBodySleep(
          w.sleepTrackers[i],
          w.arena.sims[i].pos,
          w.arena.sims[i].rot,
          dt,
          w.sleepCfg,
        )
        w.arena.metas[i].sleepTime = float64(w.sleepTrackers[i].sleepTime)
        w.arena.metas[i].sleepSpheresInit = w.sleepTrackers[i].initialized
        if not canSleep:
          islandCanSleep = false
      if hasAwakeDyn and islandCanSleep:
        for k in 0 ..< w.lastIslands.members[isl].len:
          let i = int(w.lastIslands.members[isl][k])
          if w.arena.sims[i].kind == btDynamic:
            w.arena.setSleeping(i)


# --- Graph-Colored Scalar & Wide-4 SIMD Contact Dispatch Helpers ---

type
  ColorPhase = enum
    cpWarmStart
    cpSolveBias
    cpSolveRelax
    cpRestitution

  ColorScalarTaskCtx[T: SomeFloat] = object
    world: ptr PhysicsWorld[T]
    bucket: ptr UncheckedArray[int32]
    soft: SoftCoeffs[T]
    h: T
    maxPenBias: T
    phase: ColorPhase

  ColorSimdTaskCtx[T: SomeFloat] = object
    world: ptr PhysicsWorld[T]
    chunkStart: int
    soft: SoftCoeffs[T]
    h: T
    maxPenBias: T
    phase: ColorPhase

proc colorScalarWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ColorScalarTaskCtx[T]](ctx)
  let w = c.world
  case c.phase
  of cpWarmStart:
    for k in startIdx ..< endIdx:
      let ci = int(c.bucket[k])
      warmStartOneContact(w[].arena, w[].scratch.contacts[ci])
  of cpSolveBias:
    for k in startIdx ..< endIdx:
      let ci = int(c.bucket[k])
      solveOneContact(w[].arena, w[].scratch.contacts[ci], c.soft, c.h, c.maxPenBias, true)
  of cpSolveRelax:
    for k in startIdx ..< endIdx:
      let ci = int(c.bucket[k])
      solveOneContact(w[].arena, w[].scratch.contacts[ci], c.soft, c.h, c.maxPenBias, false)
  of cpRestitution:
    for k in startIdx ..< endIdx:
      let ci = int(c.bucket[k])
      applyRestitutionOneContact(w[].arena, w[].scratch.contacts[ci])

proc colorSimdWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr ColorSimdTaskCtx[T]](ctx)
  let w = c.world
  let base = c.chunkStart
  case c.phase
  of cpWarmStart:
    for k in startIdx ..< endIdx:
      warmStartColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[base + k])
  of cpSolveBias:
    for k in startIdx ..< endIdx:
      solveColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[base + k], c.soft, c.h, c.maxPenBias, true)
  of cpSolveRelax:
    for k in startIdx ..< endIdx:
      solveColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[base + k], c.soft, c.h, c.maxPenBias, false)
  of cpRestitution:
    for k in startIdx ..< endIdx:
      applyRestitutionColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[base + k])

proc runColorPhaseScalarSerial[T: SomeFloat](
  w: var PhysicsWorld[T];
  soft: SoftCoeffs[T];
  h: T;
  phase: ColorPhase;
) =
  let nColors = w.lastColors.numColors
  let maxPen = w.cfg.maxPenetrationBias
  for c in 0 ..< nColors:
    let bLen = w.lastColors.buckets[c].len
    case phase
    of cpWarmStart:
      for k in 0 ..< bLen:
        warmStartOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])
    of cpSolveBias:
      for k in 0 ..< bLen:
        solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, true)
    of cpSolveRelax:
      for k in 0 ..< bLen:
        solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, false)
    of cpRestitution:
      for k in 0 ..< bLen:
        applyRestitutionOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])

proc runColorPhaseSimdSerial[T: SomeFloat](
  w: var PhysicsWorld[T];
  soft: SoftCoeffs[T];
  h: T;
  phase: ColorPhase;
) =
  let ov = w.lastColors.overflowColor
  let maxPen = w.cfg.maxPenetrationBias
  for c in 0 ..< ov:
    let chStart = int(w.scratch.simdScratch.colorChunkStart[c])
    let chCount = int(w.scratch.simdScratch.colorChunkCount[c])
    let tStart = int(w.scratch.simdScratch.colorTailStart[c])
    let tCount = int(w.scratch.simdScratch.colorTailCount[c])
    case phase
    of cpWarmStart:
      for k in 0 ..< chCount:
        warmStartColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k])
      for k in tStart ..< tStart + tCount:
        warmStartOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])
    of cpSolveBias:
      for k in 0 ..< chCount:
        solveColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k], soft, h, maxPen, true)
      for k in tStart ..< tStart + tCount:
        solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, true)
    of cpSolveRelax:
      for k in 0 ..< chCount:
        solveColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k], soft, h, maxPen, false)
      for k in tStart ..< tStart + tCount:
        solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, false)
    of cpRestitution:
      for k in 0 ..< chCount:
        applyRestitutionColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k])
      for k in tStart ..< tStart + tCount:
        applyRestitutionOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])

  # Overflow color is always executed serially in scalar order
  let ovLen = w.lastColors.buckets[ov].len
  case phase
  of cpWarmStart:
    for k in 0 ..< ovLen:
      warmStartOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])])
  of cpSolveBias:
    for k in 0 ..< ovLen:
      solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])], soft, h, maxPen, true)
  of cpSolveRelax:
    for k in 0 ..< ovLen:
      solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])], soft, h, maxPen, false)
  of cpRestitution:
    for k in 0 ..< ovLen:
      applyRestitutionOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])])

proc runColorPhaseParallel[T: SomeFloat](
  w: var PhysicsWorld[T];
  soft: SoftCoeffs[T];
  h: T;
  phase: ColorPhase;
  pool: var ForkJoinPool;
  pCfg: ParallelWorldConfig;
) =
  let useSimd = (w.cfg.solveOrder == soColoredSimd) and useWide4Kernel(T)
  let canPar = pool.threadCount() > 1 and w.scratch.contacts.len >= pCfg.minIntraIslandContacts
  if not canPar:
    if useSimd:
      runColorPhaseSimdSerial(w, soft, h, phase)
    else:
      runColorPhaseScalarSerial(w, soft, h, phase)
    return

  let ov = w.lastColors.overflowColor
  let maxPen = w.cfg.maxPenetrationBias
  let wPtr = addr w
  let minPar = max(4, pCfg.minColorBucketParallel)
  let nThreads = max(1, pool.threadCount())

  if useSimd:
    for c in 0 ..< ov:
      let bLen = w.lastColors.buckets[c].len
      let chStart = int(w.scratch.simdScratch.colorChunkStart[c])
      let chCount = int(w.scratch.simdScratch.colorChunkCount[c])
      let tStart = int(w.scratch.simdScratch.colorTailStart[c])
      let tCount = int(w.scratch.simdScratch.colorTailCount[c])
      if chCount > 0:
        if bLen >= minPar and chCount >= 4:
          let grain = max(1, chCount div (nThreads * 2))
          var ctx = ColorSimdTaskCtx[T](
            world: wPtr,
            chunkStart: chStart,
            soft: soft,
            h: h,
            maxPenBias: maxPen,
            phase: phase,
          )
          pool.parallelFor(chCount, grain, colorSimdWorker[T], addr ctx)
        else:
          case phase
          of cpWarmStart:
            for k in 0 ..< chCount:
              warmStartColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k])
          of cpSolveBias:
            for k in 0 ..< chCount:
              solveColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k], soft, h, maxPen, true)
          of cpSolveRelax:
            for k in 0 ..< chCount:
              solveColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k], soft, h, maxPen, false)
          of cpRestitution:
            for k in 0 ..< chCount:
              applyRestitutionColorChunkWide4(w.arena, w.scratch.simdScratch.chunks[chStart + k])
      if tCount > 0:
        case phase
        of cpWarmStart:
          for k in tStart ..< tStart + tCount:
            warmStartOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])
        of cpSolveBias:
          for k in tStart ..< tStart + tCount:
            solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, true)
        of cpSolveRelax:
          for k in tStart ..< tStart + tCount:
            solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, false)
        of cpRestitution:
          for k in tStart ..< tStart + tCount:
            applyRestitutionOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])
  else:
    for c in 0 ..< ov:
      let bLen = w.lastColors.buckets[c].len
      if bLen == 0:
        continue
      if bLen >= minPar:
        let grain = max(1, bLen div (nThreads * 2))
        var ctx = ColorScalarTaskCtx[T](
          world: wPtr,
          bucket: cast[ptr UncheckedArray[int32]](addr w.lastColors.buckets[c][0]),
          soft: soft,
          h: h,
          maxPenBias: maxPen,
          phase: phase,
        )
        pool.parallelFor(bLen, grain, colorScalarWorker[T], addr ctx)
      else:
        case phase
        of cpWarmStart:
          for k in 0 ..< bLen:
            warmStartOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])
        of cpSolveBias:
          for k in 0 ..< bLen:
            solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, true)
        of cpSolveRelax:
          for k in 0 ..< bLen:
            solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])], soft, h, maxPen, false)
        of cpRestitution:
          for k in 0 ..< bLen:
            applyRestitutionOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[c][k])])

  # Overflow color serially
  let ovLen = w.lastColors.buckets[ov].len
  case phase
  of cpWarmStart:
    for k in 0 ..< ovLen:
      warmStartOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])])
  of cpSolveBias:
    for k in 0 ..< ovLen:
      solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])], soft, h, maxPen, true)
  of cpSolveRelax:
    for k in 0 ..< ovLen:
      solveOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])], soft, h, maxPen, false)
  of cpRestitution:
    for k in 0 ..< ovLen:
      applyRestitutionOneContact(w.arena, w.scratch.contacts[int(w.lastColors.buckets[ov][k])])

proc step*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  ## Advances the rigid-body world by dt seconds using TGS_Soft (zero steady-state allocs).
  if dt <= T(0):
    return

  let nBodies = w.arena.len
  let substeps = max(1, w.cfg.substeps)
  let velIters = max(1, w.cfg.velocityIterations)
  let h = dt / T(substeps)
  let soft = computeSoftCoeffs(w.cfg.contactHertz, w.cfg.contactDampingRatio, h)

  # 1. Incremental persistent BVH broadphase update & zero-alloc sorted pairs
  w.refreshBroadphase(dt)

  # 2. Narrowphase + sorted-merge contact cache + waking across contact edges
  w.cache.beginFrame()
  w.scratch.contacts.setLen(0)
  w.scratch.islandEdges.setLen(0)
  w.scratch.colorEdges.setLen(0)

  let wPtr = addr w
  for k in 0 ..< w.scratch.pairs.len:
    var m: ContactManifold[T]
    if not evalNarrowPair(wPtr, k, dt, m):
      continue
    let ia = w.scratch.pairs[k].a
    let ib = w.scratch.pairs[k].b
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic

    if dynA and dynB:
      if w.arena.isSleeping(ia) != w.arena.isSleeping(ib):
        w.arena.setAwake(ia)
        w.sleepTrackers[ia].resetSleepTracker()
        w.arena.setAwake(ib)
        w.sleepTrackers[ib].resetSleepTracker()
      w.scratch.islandEdges.add((ia, ib))
      w.scratch.colorEdges.add((ia, ib))
    else:
      let ca = if dynA: ia else: -1'i32
      let cb = if dynB: ib else: -1'i32
      w.scratch.colorEdges.add((ca, cb))

    let key = makePairKey(ia, ib)
    var cIdx: int
    if w.cfg.enableWarmStarting:
      cIdx = w.cache.transferWarmStart(key, m)
    else:
      cIdx = w.cache.curr.len
      w.cache.curr.add(CachedContact[T](key: key, normal: m.normal, manifold: m))

    w.scratch.contacts.add(buildSolverContact(w.arena, ia, ib, m, cIdx, w.cfg))

  prepareJoints(w.arena, w.joints)
  for ji in 0 ..< w.joints.len:
    if not w.joints[ji].alive or w.joints[ji].idxA < 0 or w.joints[ji].idxB < 0:
      continue
    let ia = w.joints[ji].idxA
    let ib = w.joints[ji].idxB
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    if dynA and dynB:
      if w.arena.isSleeping(ia) != w.arena.isSleeping(ib):
        w.arena.setAwake(ia)
        w.sleepTrackers[ia].resetSleepTracker()
        w.arena.setAwake(ib)
        w.sleepTrackers[ib].resetSleepTracker()
      w.scratch.islandEdges.add((ia, ib))

  buildIslandsInto(
    nBodies,
    w.scratch.islandEdges,
    w.lastIslands,
    w.scratch.ufParent,
    w.scratch.ufRank,
    w.scratch.rootToIsland,
  )
  for i in 0 ..< nBodies:
    w.arena.metas[i].islandId = w.lastIslands.islandOf[i]
  colorConstraintsInto(nBodies, w.scratch.colorEdges, w.lastColors, w.scratch.bodyMask)

  for i in 0 ..< nBodies:
    w.arena.states[i].deltaPos = zeroVec3[T]()
    w.arena.states[i].deltaRotVec = zeroVec3[T]()

  # 3. TGS_Soft Substep Loop
  case w.cfg.solveOrder
  of soCanonical:
    for s in 0 ..< substeps:
      for i in 0 ..< nBodies:
        integrateBodyForces(w, i, h)

      if w.cfg.enableWarmStarting:
        warmStartContacts(w.arena, w.scratch.contacts)
        warmStartJoints(w.arena, w.joints)

      for iter in 0 ..< velIters:
        solveContacts(w.arena, w.scratch.contacts, soft, h, w.cfg.maxPenetrationBias, true)
        solveJoints(w.arena, w.joints, h, true)

      for i in 0 ..< nBodies:
        integrateBodyPosition(w, i, h)

      if w.cfg.enableRelaxation:
        solveContacts(w.arena, w.scratch.contacts, soft, h, w.cfg.maxPenetrationBias, false)
        solveJoints(w.arena, w.joints, h, false)

    applyRestitution(w.arena, w.scratch.contacts)
  of soColoredScalar:
    for s in 0 ..< substeps:
      for i in 0 ..< nBodies:
        integrateBodyForces(w, i, h)

      if w.cfg.enableWarmStarting:
        runColorPhaseScalarSerial(w, soft, h, cpWarmStart)
        warmStartJoints(w.arena, w.joints)

      for iter in 0 ..< velIters:
        runColorPhaseScalarSerial(w, soft, h, cpSolveBias)
        solveJoints(w.arena, w.joints, h, true)

      for i in 0 ..< nBodies:
        integrateBodyPosition(w, i, h)

      if w.cfg.enableRelaxation:
        runColorPhaseScalarSerial(w, soft, h, cpSolveRelax)
        solveJoints(w.arena, w.joints, h, false)

    runColorPhaseScalarSerial(w, soft, h, cpRestitution)
  of soColoredSimd:
    if useWide4Kernel(T):
      packColorBucketsWide4(w.arena, w.scratch.contacts, w.lastColors, w.scratch.simdScratch)
      for s in 0 ..< substeps:
        for i in 0 ..< nBodies:
          integrateBodyForces(w, i, h)

        if w.cfg.enableWarmStarting:
          runColorPhaseSimdSerial(w, soft, h, cpWarmStart)
          warmStartJoints(w.arena, w.joints)

        for iter in 0 ..< velIters:
          runColorPhaseSimdSerial(w, soft, h, cpSolveBias)
          solveJoints(w.arena, w.joints, h, true)

        for i in 0 ..< nBodies:
          integrateBodyPosition(w, i, h)

        if w.cfg.enableRelaxation:
          runColorPhaseSimdSerial(w, soft, h, cpSolveRelax)
          solveJoints(w.arena, w.joints, h, false)

      runColorPhaseSimdSerial(w, soft, h, cpRestitution)
      unpackColorBucketsWide4(w.scratch.contacts, w.scratch.simdScratch)
    else:
      for s in 0 ..< substeps:
        for i in 0 ..< nBodies:
          integrateBodyForces(w, i, h)

        if w.cfg.enableWarmStarting:
          runColorPhaseScalarSerial(w, soft, h, cpWarmStart)
          warmStartJoints(w.arena, w.joints)

        for iter in 0 ..< velIters:
          runColorPhaseScalarSerial(w, soft, h, cpSolveBias)
          solveJoints(w.arena, w.joints, h, true)

        for i in 0 ..< nBodies:
          integrateBodyPosition(w, i, h)

        if w.cfg.enableRelaxation:
          runColorPhaseScalarSerial(w, soft, h, cpSolveRelax)
          solveJoints(w.arena, w.joints, h, false)

      runColorPhaseScalarSerial(w, soft, h, cpRestitution)

  w.finishStepPostSolve(dt)

# --- Deterministic Parallel World Step (Bitwise Identical to Serial step) ---

type
  BroadphaseTeamCtx[T: SomeFloat] = object
    world: ptr PhysicsWorld[T]
    poolLen: int

  NarrowTaskCtx[T: SomeFloat] = object
    world: ptr PhysicsWorld[T]
    dt: T

  SubstepTeamCtx[T: SomeFloat] = object
    world: ptr PhysicsWorld[T]
    barrier: ptr SenseBarrier
    soft: SoftCoeffs[T]
    h: T
    velIters: int
    useWide4: bool

  IslandTaskCtx[T: SomeFloat] = object
    world: ptr PhysicsWorld[T]
    substeps: int
    velIters: int
    h: T
    soft: SoftCoeffs[T]

proc broadphaseTeamWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr BroadphaseTeamCtx[T]](ctx)
  let w = c.world
  let lo = int32((tid * c.poolLen) div numThreads)
  let hi = int32(((tid + 1) * c.poolLen) div numThreads)
  w[].bvh.queryLeafRange(lo, hi, w[].scratch.bpThreadPairs[tid], w[].scratch.bpThreadStacks[tid])

proc refreshBroadphaseParallel[T: SomeFloat](
  w: var PhysicsWorld[T];
  dt: T;
  pool: var ForkJoinPool;
  pCfg: ParallelWorldConfig;
) =
  let nBodies = w.arena.len
  let m = w.cfg.speculativeMargin
  for i in 0 ..< nBodies:
    if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
      continue
    let proxy = w.arena.metas[i].proxyId
    if proxy == NullProxy:
      continue
    let xf = transform(w.arena.sims[i].rot, w.arena.sims[i].pos)
    var ab = computeAabb(w.arena.sims[i].shape, xf)
    if m > T(0):
      ab.min = ab.min - vec3(m, m, m)
      ab.max = ab.max + vec3(m, m, m)
    let disp = w.arena.states[i].linVel * dt
    ab = merge(ab, Aabb[T](min: ab.min + disp, max: ab.max + disp))
    discard w.bvh.update(proxy, ab, disp)

  let nThreads = pool.threadCount()
  if nThreads > 1 and w.bvh.leafCount >= pCfg.minParallelBroadphaseLeaves:
    if w.scratch.bpThreadPairs.len < nThreads:
      w.scratch.bpThreadPairs.setLen(nThreads)
    if w.scratch.bpThreadStacks.len < nThreads:
      w.scratch.bpThreadStacks.setLen(nThreads)
    var bpCtx = BroadphaseTeamCtx[T](world: addr w, poolLen: int(w.bvh.nodePoolLen()))
    pool.parallelTeam(broadphaseTeamWorker[T], addr bpCtx)

    var totalPairs = 0
    for t in 0 ..< nThreads:
      totalPairs += w.scratch.bpThreadPairs[t].len
    w.scratch.pairs.setLen(totalPairs)
    var dst = 0
    for t in 0 ..< nThreads:
      let srcLen = w.scratch.bpThreadPairs[t].len
      for k in 0 ..< srcLen:
        w.scratch.pairs[dst] = w.scratch.bpThreadPairs[t][k]
        inc dst
    sortBodyPairsRadix(w.scratch.pairs, w.scratch.pairRadixBuf)
  else:
    w.bvh.queryPairs(w.scratch.pairs, w.scratch.bvhStack, w.scratch.pairRadixBuf)

proc narrowTaskWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr NarrowTaskCtx[T]](ctx)
  let w = c.world
  let dt = c.dt
  let warm = w[].cfg.enableWarmStarting
  for k in startIdx ..< endIdx:
    let valid = evalNarrowPair(w, k, dt, w[].scratch.narrowManifolds[k])
    w[].scratch.narrowValid[k] = valid
    if valid:
      let ia = w[].scratch.pairs[k].a
      let ib = w[].scratch.pairs[k].b
      if warm:
        let prevIdx = w[].cache.lookupPrevIndex(makePairKey(ia, ib))
        if prevIdx >= 0:
          applyWarmStartFromEntry(w[].cache.prev[prevIdx], w[].scratch.narrowManifolds[k])
      w[].scratch.narrowContacts[k] = buildSolverContact(
        w[].arena, ia, ib, w[].scratch.narrowManifolds[k], 0, w[].cfg
      )

proc runSubstepColorPhase[T: SomeFloat](
  w: ptr PhysicsWorld[T];
  tid, numThreads: int;
  soft: SoftCoeffs[T];
  h: T;
  maxPen: T;
  phase: ColorPhase;
  useWide4: bool;
  bar: ptr SenseBarrier;
  sense: var bool;
) {.inline, gcsafe.} =
  let ov = w[].lastColors.overflowColor
  if useWide4:
    for c in 0 ..< ov:
      let chStart = int(w[].scratch.simdScratch.colorChunkStart[c])
      let chCount = int(w[].scratch.simdScratch.colorChunkCount[c])
      let tStart = int(w[].scratch.simdScratch.colorTailStart[c])
      let tCount = int(w[].scratch.simdScratch.colorTailCount[c])
      if chCount == 0 and tCount == 0:
        continue
      let cLo = (tid * chCount) div numThreads
      let cHi = ((tid + 1) * chCount) div numThreads
      case phase
      of cpWarmStart:
        for k in cLo ..< cHi:
          warmStartColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[chStart + k])
        if tid == 0 and tCount > 0:
          for k in 0 ..< tCount:
            warmStartOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][tStart + k])])
      of cpSolveBias:
        for k in cLo ..< cHi:
          solveColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[chStart + k], soft, h, maxPen, true)
        if tid == 0 and tCount > 0:
          for k in 0 ..< tCount:
            solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][tStart + k])], soft, h, maxPen, true)
      of cpSolveRelax:
        for k in cLo ..< cHi:
          solveColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[chStart + k], soft, h, maxPen, false)
        if tid == 0 and tCount > 0:
          for k in 0 ..< tCount:
            solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][tStart + k])], soft, h, maxPen, false)
      of cpRestitution:
        for k in cLo ..< cHi:
          applyRestitutionColorChunkWide4(w[].arena, w[].scratch.simdScratch.chunks[chStart + k])
        if tid == 0 and tCount > 0:
          for k in 0 ..< tCount:
            applyRestitutionOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][tStart + k])])
      bar[].wait(sense)
  else:
    for c in 0 ..< ov:
      let bLen = w[].lastColors.buckets[c].len
      if bLen == 0:
        continue
      let kLo = (tid * bLen) div numThreads
      let kHi = ((tid + 1) * bLen) div numThreads
      case phase
      of cpWarmStart:
        for k in kLo ..< kHi:
          warmStartOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][k])])
      of cpSolveBias:
        for k in kLo ..< kHi:
          solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][k])], soft, h, maxPen, true)
      of cpSolveRelax:
        for k in kLo ..< kHi:
          solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][k])], soft, h, maxPen, false)
      of cpRestitution:
        for k in kLo ..< kHi:
          applyRestitutionOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[c][k])])
      bar[].wait(sense)

proc substepTeamWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr SubstepTeamCtx[T]](ctx)
  let w = c.world
  let bar = c.barrier
  let soft = c.soft
  let h = c.h
  let maxPen = w[].cfg.maxPenetrationBias
  let useWide4 = c.useWide4
  let nBodies = w[].arena.len
  let ov = w[].lastColors.overflowColor
  let ovLen = w[].lastColors.buckets[ov].len
  var sense = false

  let bLo = (tid * nBodies) div numThreads
  let bHi = ((tid + 1) * nBodies) div numThreads

  for i in bLo ..< bHi:
    integrateBodyForces(w[], i, h)
  bar[].wait(sense)

  if w[].cfg.enableWarmStarting:
    runSubstepColorPhase(w, tid, numThreads, soft, h, maxPen, cpWarmStart, useWide4, bar, sense)
    if tid == 0:
      for k in 0 ..< ovLen:
        warmStartOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])])
      warmStartJoints(w[].arena, w[].joints)
    bar[].wait(sense)

  for iter in 0 ..< c.velIters:
    runSubstepColorPhase(w, tid, numThreads, soft, h, maxPen, cpSolveBias, useWide4, bar, sense)
    if tid == 0:
      for k in 0 ..< ovLen:
        solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])], soft, h, maxPen, true)
      solveJoints(w[].arena, w[].joints, h, true)
    bar[].wait(sense)

  for i in bLo ..< bHi:
    integrateBodyPosition(w[], i, h)
  bar[].wait(sense)

  if w[].cfg.enableRelaxation:
    runSubstepColorPhase(w, tid, numThreads, soft, h, maxPen, cpSolveRelax, useWide4, bar, sense)
    if tid == 0:
      for k in 0 ..< ovLen:
        solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])], soft, h, maxPen, false)
      solveJoints(w[].arena, w[].joints, h, false)
    bar[].wait(sense)

proc islandTaskWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr IslandTaskCtx[T]](ctx)
  let w = c.world
  let substeps = c.substeps
  let velIters = c.velIters
  let h = c.h
  let soft = c.soft
  let maxPenBias = w[].cfg.maxPenetrationBias
  let warmStart = w[].cfg.enableWarmStarting
  let relax = w[].cfg.enableRelaxation

  for taskIdx in startIdx ..< endIdx:
    let isl = int(w[].scratch.activeIslands[taskIdx])
    let nMem = w[].lastIslands.members[isl].len
    let nCon = w[].scratch.islandContacts[isl].len
    let nJnt = w[].scratch.islandJoints[isl].len

    for s in 0 ..< substeps:
      for m in 0 ..< nMem:
        integrateBodyForces(w[], int(w[].lastIslands.members[isl][m]), h)

      if warmStart:
        for k in 0 ..< nCon:
          let ci = int(w[].scratch.islandContacts[isl][k])
          warmStartOneContact(w[].arena, w[].scratch.contacts[ci])
        for k in 0 ..< nJnt:
          let ji = int(w[].scratch.islandJoints[isl][k])
          warmStartOneJoint(w[].arena, w[].joints[ji])

      for iter in 0 ..< velIters:
        for k in 0 ..< nCon:
          let ci = int(w[].scratch.islandContacts[isl][k])
          solveOneContact(w[].arena, w[].scratch.contacts[ci], soft, h, maxPenBias, true)
        for k in 0 ..< nJnt:
          let ji = int(w[].scratch.islandJoints[isl][k])
          solveOneJoint(w[].arena, w[].joints[ji], h, true)

      for m in 0 ..< nMem:
        integrateBodyPosition(w[], int(w[].lastIslands.members[isl][m]), h)

      if relax:
        for k in 0 ..< nCon:
          let ci = int(w[].scratch.islandContacts[isl][k])
          solveOneContact(w[].arena, w[].scratch.contacts[ci], soft, h, maxPenBias, false)
        for k in 0 ..< nJnt:
          let ji = int(w[].scratch.islandJoints[isl][k])
          solveOneJoint(w[].arena, w[].joints[ji], h, false)

    for k in 0 ..< nCon:
      let ci = int(w[].scratch.islandContacts[isl][k])
      applyRestitutionOneContact(w[].arena, w[].scratch.contacts[ci])

proc sortActiveIslandsLpt(active: var seq[int32]; work: seq[int32]) =
  ## In-place insertion sort descending by island work (LPT scheduling, 0 allocs).
  for i in 1 ..< active.len:
    let key = active[i]
    let keyW = work[int(key)]
    var j = i - 1
    while j >= 0:
      let aj = active[j]
      let wj = work[int(aj)]
      if wj < keyW or (wj == keyW and aj > key):
        active[j + 1] = aj
        dec j
      else:
        break
    active[j + 1] = key

proc stepParallel*[T: SomeFloat](
  w: var PhysicsWorld[T];
  dt: T;
  pool: var ForkJoinPool;
  pCfg: ParallelWorldConfig = defaultParallelWorldConfig();
) =
  ## Deterministic multi-threaded TGS_Soft step producing 100% bitwise-identical
  ## worldStateHash to serial step(w, dt) across all thread counts.
  if dt <= T(0):
    return

  let nBodies = w.arena.len
  let substeps = max(1, w.cfg.substeps)
  let velIters = max(1, w.cfg.velocityIterations)
  let h = dt / T(substeps)
  let soft = computeSoftCoeffs(w.cfg.contactHertz, w.cfg.contactDampingRatio, h)

  # 1. Broadphase (parallel read-only BVH leaf-range extraction + LSD radix merge)
  w.refreshBroadphaseParallel(dt, pool, pCfg)

  # 2. Parallel narrowphase (or inline below threshold)
  let nPairs = w.scratch.pairs.len
  w.cache.beginFrame()
  w.scratch.contacts.setLen(0)
  w.scratch.islandEdges.setLen(0)
  w.scratch.colorEdges.setLen(0)

  let wPtr = addr w
  if nPairs > 0:
    if nPairs >= pCfg.minParallelPairs and pool.threadCount() > 1:
      if w.scratch.narrowManifolds.len < nPairs:
        w.scratch.narrowManifolds.setLen(nPairs)
      if w.scratch.narrowContacts.len < nPairs:
        w.scratch.narrowContacts.setLen(nPairs)
      if w.scratch.narrowValid.len < nPairs:
        w.scratch.narrowValid.setLen(nPairs)
      var nCtx = NarrowTaskCtx[T](world: wPtr, dt: dt)
      pool.parallelFor(nPairs, max(1, pCfg.narrowphaseChunk), narrowTaskWorker[T], addr nCtx)

      # Deterministic serial merge in canonical pair order (warm-start & SolverContact pre-built in workers)
      for k in 0 ..< nPairs:
        if not w.scratch.narrowValid[k]:
          continue
        let ia = w.scratch.pairs[k].a
        let ib = w.scratch.pairs[k].b
        let dynA = w.arena.sims[ia].kind == btDynamic
        let dynB = w.arena.sims[ib].kind == btDynamic
        if dynA and dynB:
          if w.arena.isSleeping(ia) != w.arena.isSleeping(ib):
            w.arena.setAwake(ia)
            w.sleepTrackers[ia].resetSleepTracker()
            w.arena.setAwake(ib)
            w.sleepTrackers[ib].resetSleepTracker()
          w.scratch.islandEdges.add((ia, ib))
          w.scratch.colorEdges.add((ia, ib))
        else:
          let ca = if dynA: ia else: -1'i32
          let cb = if dynB: ib else: -1'i32
          w.scratch.colorEdges.add((ca, cb))

        let key = makePairKey(ia, ib)
        let cIdx = w.cache.curr.len
        w.cache.curr.add(CachedContact[T](
          key: key,
          normal: w.scratch.narrowManifolds[k].normal,
          manifold: w.scratch.narrowManifolds[k],
        ))
        w.scratch.narrowContacts[k].cacheIdx = cIdx
        w.scratch.contacts.add(w.scratch.narrowContacts[k])
    else:
      for k in 0 ..< nPairs:
        var m: ContactManifold[T]
        if not evalNarrowPair(wPtr, k, dt, m):
          continue
        let ia = w.scratch.pairs[k].a
        let ib = w.scratch.pairs[k].b
        let dynA = w.arena.sims[ia].kind == btDynamic
        let dynB = w.arena.sims[ib].kind == btDynamic
        if dynA and dynB:
          if w.arena.isSleeping(ia) != w.arena.isSleeping(ib):
            w.arena.setAwake(ia)
            w.sleepTrackers[ia].resetSleepTracker()
            w.arena.setAwake(ib)
            w.sleepTrackers[ib].resetSleepTracker()
          w.scratch.islandEdges.add((ia, ib))
          w.scratch.colorEdges.add((ia, ib))
        else:
          let ca = if dynA: ia else: -1'i32
          let cb = if dynB: ib else: -1'i32
          w.scratch.colorEdges.add((ca, cb))

        let key = makePairKey(ia, ib)
        var cIdx: int
        if w.cfg.enableWarmStarting:
          cIdx = w.cache.transferWarmStart(key, m)
        else:
          cIdx = w.cache.curr.len
          w.cache.curr.add(CachedContact[T](key: key, normal: m.normal, manifold: m))
        w.scratch.contacts.add(buildSolverContact(w.arena, ia, ib, m, cIdx, w.cfg))

  prepareJoints(w.arena, w.joints)
  for ji in 0 ..< w.joints.len:
    if not w.joints[ji].alive or w.joints[ji].idxA < 0 or w.joints[ji].idxB < 0:
      continue
    let ia = w.joints[ji].idxA
    let ib = w.joints[ji].idxB
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    if dynA and dynB:
      if w.arena.isSleeping(ia) != w.arena.isSleeping(ib):
        w.arena.setAwake(ia)
        w.sleepTrackers[ia].resetSleepTracker()
        w.arena.setAwake(ib)
        w.sleepTrackers[ib].resetSleepTracker()
      w.scratch.islandEdges.add((ia, ib))

  buildIslandsInto(
    nBodies,
    w.scratch.islandEdges,
    w.lastIslands,
    w.scratch.ufParent,
    w.scratch.ufRank,
    w.scratch.rootToIsland,
  )
  for i in 0 ..< nBodies:
    w.arena.metas[i].islandId = w.lastIslands.islandOf[i]
  colorConstraintsInto(nBodies, w.scratch.colorEdges, w.lastColors, w.scratch.bodyMask)

  for i in 0 ..< nBodies:
    w.arena.states[i].deltaPos = zeroVec3[T]()
    w.arena.states[i].deltaRotVec = zeroVec3[T]()

  # 3. Partition contacts & joints by island and dispatch active islands in parallel
  let nIsl = w.lastIslands.islandCount
  if w.scratch.islandContacts.len < nIsl:
    w.scratch.islandContacts.setLen(nIsl)
  if w.scratch.islandJoints.len < nIsl:
    w.scratch.islandJoints.setLen(nIsl)
  if w.scratch.islandWork.len < nIsl:
    w.scratch.islandWork.setLen(nIsl)
  for isl in 0 ..< nIsl:
    w.scratch.islandContacts[isl].setLen(0)
    w.scratch.islandJoints[isl].setLen(0)
    w.scratch.islandWork[isl] = 0'i32

  if w.cfg.solveOrder == soCanonical:
    for ci in 0 ..< w.scratch.contacts.len:
      let ia = w.scratch.contacts[ci].bodyA
      let ib = w.scratch.contacts[ci].bodyB
      let dynA = w.arena.sims[ia].kind == btDynamic
      let isl = if dynA: int(w.lastIslands.islandOf[ia]) else: int(w.lastIslands.islandOf[ib])
      w.scratch.islandContacts[isl].add(int32(ci))
  else:
    for c in 0 ..< w.lastColors.numColors:
      let bLen = w.lastColors.buckets[c].len
      for k in 0 ..< bLen:
        let ci = int(w.lastColors.buckets[c][k])
        let ia = w.scratch.contacts[ci].bodyA
        let ib = w.scratch.contacts[ci].bodyB
        let dynA = w.arena.sims[ia].kind == btDynamic
        let isl = if dynA: int(w.lastIslands.islandOf[ia]) else: int(w.lastIslands.islandOf[ib])
        w.scratch.islandContacts[isl].add(int32(ci))

  for ji in 0 ..< w.joints.len:
    if not w.joints[ji].alive or w.joints[ji].idxA < 0 or w.joints[ji].idxB < 0:
      continue
    let ia = w.joints[ji].idxA
    let ib = w.joints[ji].idxB
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    if not dynA and not dynB:
      continue
    let isl = if dynA: int(w.lastIslands.islandOf[ia]) else: int(w.lastIslands.islandOf[ib])
    w.scratch.islandJoints[isl].add(int32(ji))

  w.scratch.activeIslands.setLen(0)
  for isl in 0 ..< nIsl:
    var hasAwakeDyn = false
    for m in 0 ..< w.lastIslands.members[isl].len:
      let i = int(w.lastIslands.members[isl][m])
      if w.arena.sims[i].kind == btDynamic and not w.arena.isSleeping(i):
        hasAwakeDyn = true
        break
    if hasAwakeDyn:
      w.scratch.activeIslands.add(int32(isl))
      w.scratch.islandWork[isl] = int32(
        w.scratch.islandContacts[isl].len * 4 +
        w.scratch.islandJoints[isl].len * 4 +
        w.lastIslands.members[isl].len
      )

  if w.scratch.activeIslands.len >= pCfg.minParallelIslands and pool.threadCount() > 1:
    sortActiveIslandsLpt(w.scratch.activeIslands, w.scratch.islandWork)
    var iCtx = IslandTaskCtx[T](
      world: wPtr,
      substeps: substeps,
      velIters: velIters,
      h: h,
      soft: soft,
    )
    pool.parallelFor(w.scratch.activeIslands.len, 1, islandTaskWorker[T], addr iCtx)
  else:
    case w.cfg.solveOrder
    of soCanonical:
      for s in 0 ..< substeps:
        for i in 0 ..< nBodies:
          integrateBodyForces(w, i, h)
        if w.cfg.enableWarmStarting:
          warmStartContacts(w.arena, w.scratch.contacts)
          warmStartJoints(w.arena, w.joints)
        for iter in 0 ..< velIters:
          solveContacts(w.arena, w.scratch.contacts, soft, h, w.cfg.maxPenetrationBias, true)
          solveJoints(w.arena, w.joints, h, true)
        for i in 0 ..< nBodies:
          integrateBodyPosition(w, i, h)
        if w.cfg.enableRelaxation:
          solveContacts(w.arena, w.scratch.contacts, soft, h, w.cfg.maxPenetrationBias, false)
          solveJoints(w.arena, w.joints, h, false)
      applyRestitution(w.arena, w.scratch.contacts)
    of soColoredScalar, soColoredSimd:
      let useWide4 = (w.cfg.solveOrder == soColoredSimd) and useWide4Kernel(T)
      if useWide4:
        packColorBucketsWide4(w.arena, w.scratch.contacts, w.lastColors, w.scratch.simdScratch)
      let canIntraPar = pool.threadCount() > 1 and w.scratch.contacts.len >= pCfg.minIntraIslandContacts
      if canIntraPar:
        let barPtr = pool.teamBarrier(pCfg.substepBarrierSpinIters)
        var sCtx = SubstepTeamCtx[T](
          world: wPtr,
          barrier: barPtr,
          soft: soft,
          h: h,
          velIters: velIters,
          useWide4: useWide4,
        )
        for s in 0 ..< substeps:
          barPtr[].reset()
          pool.parallelTeam(substepTeamWorker[T], addr sCtx)
        runColorPhaseParallel(w, soft, h, cpRestitution, pool, pCfg)
      else:
        for s in 0 ..< substeps:
          for i in 0 ..< nBodies:
            integrateBodyForces(w, i, h)
          if w.cfg.enableWarmStarting:
            if useWide4:
              runColorPhaseSimdSerial(w, soft, h, cpWarmStart)
            else:
              runColorPhaseScalarSerial(w, soft, h, cpWarmStart)
            warmStartJoints(w.arena, w.joints)
          for iter in 0 ..< velIters:
            if useWide4:
              runColorPhaseSimdSerial(w, soft, h, cpSolveBias)
            else:
              runColorPhaseScalarSerial(w, soft, h, cpSolveBias)
            solveJoints(w.arena, w.joints, h, true)
          for i in 0 ..< nBodies:
            integrateBodyPosition(w, i, h)
          if w.cfg.enableRelaxation:
            if useWide4:
              runColorPhaseSimdSerial(w, soft, h, cpSolveRelax)
            else:
              runColorPhaseScalarSerial(w, soft, h, cpSolveRelax)
            solveJoints(w.arena, w.joints, h, false)
        if useWide4:
          runColorPhaseSimdSerial(w, soft, h, cpRestitution)
        else:
          runColorPhaseScalarSerial(w, soft, h, cpRestitution)
      if useWide4:
        unpackColorBucketsWide4(w.scratch.contacts, w.scratch.simdScratch)

  w.finishStepPostSolve(dt)

func worldStateHash*[T: SomeFloat](w: PhysicsWorld[T]): uint64 =
  ## Canonical 64-bit FNV-1a hash of all body poses and velocities for
  ## bitwise determinism checks across runs and compiler flag profiles.
  var h = initStateHasher()
  h.updateUint64(uint64(w.arena.len))
  for i in 0 ..< w.arena.len:
    h.update(w.arena.sims[i].pos)
    h.update(w.arena.sims[i].rot)
    h.update(w.arena.states[i].linVel)
    h.update(w.arena.states[i].angVel)
  h.finish()
