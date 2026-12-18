## High-Level Deterministic 3D Rigid-Body Physics World parameterized over `T: SomeFloat`.
##
## Integrates:
## - Layer 0 Math & Layer 1 Rotational Dynamics (implicit gyroscopic Euler / splitting)
## - Layer 2 Dynamic AABB Tree Broadphase, Narrowphase (Analytic + GJK/EPA), Queries & CCD
## - Layer 3 BodyArena, ContactCache, Islands, Graph Coloring, Sleeping, Joints & TGS_Soft Solver

import std/[math, algorithm]
import ../math/[scalar, vec3, mat3, quat, transform, aabb]
import ../rotation_dynamics
import ../determinism
import ../collision/[shapes, broadphase, manifold, gjk_epa, analytic, queries]
import ./arena
import ./islands
import ./graph_color
import ./sleeping
import ./contact_cache
import ./solver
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

  # Remove proxy for destroyed body
  if w.arena.metas[dIdx].proxyId != NullProxy:
    w.bvh.remove(w.arena.metas[dIdx].proxyId)

  # Swap-remove sleep tracker to stay aligned with arena dense arrays
  if dIdx != lastIdx:
    w.sleepTrackers[dIdx] = w.sleepTrackers[lastIdx]
    # Re-insert moved body's proxy with updated userId = dIdx
    let movedProxy = w.arena.metas[lastIdx].proxyId
    if movedProxy != NullProxy:
      w.bvh.remove(movedProxy)
    let xf = transform(w.arena.sims[lastIdx].rot, w.arena.sims[lastIdx].pos)
    let ab = computeAabb(w.arena.sims[lastIdx].shape, xf)
    w.arena.metas[lastIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.setLen(lastIdx)

  # Invalidate any joints referencing this body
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
    let im = w.arena.states[dIdx].invMass
    w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + impulse * im

proc addJoint*[T: SomeFloat](w: var PhysicsWorld[T]; def: JointDef[T]): JointHandle =
  for i in 0 ..< w.joints.len:
    if not w.joints[i].alive:
      inc w.joints[i].gen
      if w.joints[i].gen == 0'u32: w.joints[i].gen = 1'u32
      w.joints[i] = JointState[T](alive: true, gen: w.joints[i].gen, def: def, idxA: -1, idxB: -1)
      w.wakeBody(def.bodyA)
      w.wakeBody(def.bodyB)
      return JointHandle(index: uint32(i), gen: w.joints[i].gen)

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
  let suppA: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = supportWorld(sA, xfALoc, d)
  let suppB: SupportFn[T] = proc(d: Vec3[T]): Vec3[T] = supportWorld(sB, xfBLoc, d)
  let gjk = gjkClosestPoints(suppA, suppB)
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
): WorldRayHit[T] =
  ## Finds the closest rigid body hit by the ray `origin + dir * t`, `t in [0, maxFraction]`.
  var best = WorldRayHit[T](hit: false, body: InvalidBodyHandle, fraction: maxFraction)
  let worldPtr = unsafeAddr w
  w.bvh.raycast(origin, dir, maxFraction, proc(userId: int32; curMax: T): T =
    let idx = int(userId)
    let sim = worldPtr[].arena.sims[idx]
    let xf = transform(sim.rot, sim.pos)
    let h = raycastShape(origin, dir, sim.shape, xf, curMax)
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
  ## Sweeps `shape` starting at `xf` along `disp * t` for `t in [0, maxFraction]`.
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

proc step*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  ## Advances the rigid-body world by `dt` seconds using `TGS_Soft`.
  if dt <= T(0):
    return

  let nBodies = w.arena.len
  let substeps = max(1, w.cfg.substeps)
  let velIters = max(1, w.cfg.velocityIterations)
  let h = dt / T(substeps)
  let soft = computeSoftCoeffs(w.cfg.contactHertz, w.cfg.contactDampingRatio, h)

  # 1. Refresh broadphase AABBs with speculative margin & velocity lookahead
  var pairs: seq[BodyPair] = @[]
  var frameBvh = initDynamicBvh[T](max(16, nBodies * 2))
  for i in 0 ..< nBodies:
    let xf = transform(w.arena.sims[i].rot, w.arena.sims[i].pos)
    var ab = computeAabb(w.arena.sims[i].shape, xf)
    let m = w.cfg.speculativeMargin
    if m > T(0):
      ab.min = ab.min - vec3(m, m, m)
      ab.max = ab.max + vec3(m, m, m)
    if w.arena.sims[i].kind == btDynamic:
      let disp = w.arena.states[i].linVel * dt
      ab = merge(ab, Aabb[T](min: ab.min + disp, max: ab.max + disp))
    discard frameBvh.insert(int32(i), ab)

  frameBvh.queryPairs(pairs)
  pairs.sort(proc(x, y: BodyPair): int =
    if x.a != y.a: cmp(x.a, y.a) else: cmp(x.b, y.b)
  )

  # 2. Narrowphase + sorted-merge contact cache + waking across contact edges
  w.cache.beginFrame()
  var contacts: seq[SolverContact[T]] = @[]
  var islandEdges: seq[tuple[a, b: int32]] = @[]
  var colorEdges: seq[tuple[a, b: int32]] = @[]

  for p in pairs:
    let ia = p.a
    let ib = p.b
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    if not dynA and not dynB:
      continue
    if (not dynA or w.arena.isSleeping(ia)) and (not dynB or w.arena.isSleeping(ib)):
      continue

    var skipConnected = false
    let hA = w.arena.sims[ia].handle
    let hB = w.arena.sims[ib].handle
    for ji in 0 ..< w.joints.len:
      if w.joints[ji].alive and not w.joints[ji].def.collideConnected:
        let ja = w.joints[ji].def.bodyA
        let jb = w.joints[ji].def.bodyB
        if (ja == hA and jb == hB) or (ja == hB and jb == hA):
          skipConnected = true
          break
    if skipConnected:
      continue

    let xfA = transform(w.arena.sims[ia].rot, w.arena.sims[ia].pos)
    let xfB = transform(w.arena.sims[ib].rot, w.arena.sims[ib].pos)
    let relDisp = length(w.arena.states[ib].linVel - w.arena.states[ia].linVel) * dt
    let pairSpec = if w.cfg.speculativeMargin > T(0): max(w.cfg.speculativeMargin, relDisp) else: T(0)

    var m = collideWithSpeculative(w.arena.sims[ia].shape, xfA, w.arena.sims[ib].shape, xfB, pairSpec)
    if m.count == 0:
      continue

    # Wake sleeping partner on contact with an awake dynamic body
    if dynA and dynB:
      if w.arena.isSleeping(ia) != w.arena.isSleeping(ib):
        w.arena.setAwake(ia)
        w.sleepTrackers[ia].resetSleepTracker()
        w.arena.setAwake(ib)
        w.sleepTrackers[ib].resetSleepTracker()
      islandEdges.add((ia, ib))
      colorEdges.add((ia, ib))
    else:
      let ca = if dynA: ia else: -1'i32
      let cb = if dynB: ib else: -1'i32
      colorEdges.add((ca, cb))

    let key = makePairKey(ia, ib)
    var cIdx: int
    if w.cfg.enableWarmStarting:
      cIdx = w.cache.transferWarmStart(key, m)
    else:
      cIdx = w.cache.curr.len
      w.cache.curr.add(CachedContact[T](key: key, normal: m.normal, manifold: m))

    contacts.add(buildSolverContact(w.arena, ia, ib, m, cIdx, w.cfg))

  # Prepare joints & include joint edges in island / coloring graphs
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
      islandEdges.add((ia, ib))

  # Build canonical islands & constraint graph coloring
  w.lastIslands = buildIslands(nBodies, islandEdges)
  for i in 0 ..< nBodies:
    w.arena.metas[i].islandId = w.lastIslands.islandOf[i]
  w.lastColors = colorConstraints(nBodies, colorEdges)

  # Reset per-frame delta accumulators
  for i in 0 ..< nBodies:
    w.arena.states[i].deltaPos = zeroVec3[T]()
    w.arena.states[i].deltaRotVec = zeroVec3[T]()

  # 3. TGS_Soft Substep Loop
  for s in 0 ..< substeps:
    # 3a. Integrate external forces, gravity, gyroscopic term & damping
    for i in 0 ..< nBodies:
      if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
        continue
      let im = w.arena.states[i].invMass
      let acc = w.cfg.gravity * w.arena.sims[i].gravityScale + w.arena.sims[i].force * im
      w.arena.states[i].linVel = w.arena.states[i].linVel + acc * h
      if lengthSq(w.arena.sims[i].torque) > T(0):
        w.arena.states[i].angVel = w.arena.states[i].angVel + (w.arena.sims[i].invInertiaWorld * w.arena.sims[i].torque) * h

      # Gyroscopic torque integration (optional)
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

    # 3a-bis. Per-substep warm-start
    if w.cfg.enableWarmStarting:
      warmStartContacts(w.arena, contacts)
      warmStartJoints(w.arena, w.joints)

    # 3b. Velocity constraint iterations (contacts + joints)
    for iter in 0 ..< velIters:
      solveContacts(w.arena, contacts, soft, h, w.cfg.maxPenetrationBias, true)
      solveJoints(w.arena, w.joints, h, true)

    # 3c. Integrate substep positions into deltaPos / deltaRotVec
    for i in 0 ..< nBodies:
      if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
        continue
      w.arena.states[i].deltaPos = w.arena.states[i].deltaPos + w.arena.states[i].linVel * h
      w.arena.states[i].deltaRotVec = w.arena.states[i].deltaRotVec + w.arena.states[i].angVel * h

    # 3d. Velocity-only relaxation pass
    if w.cfg.enableRelaxation:
      solveContacts(w.arena, contacts, soft, h, w.cfg.maxPenetrationBias, false)
      solveJoints(w.arena, w.joints, h, false)

  # 3e. Post-substep single-shot restitution
  applyRestitution(w.arena, contacts)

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
    let ab = computeAabb(w.arena.sims[i].shape, xf)
    if w.arena.metas[i].proxyId != NullProxy:
      discard w.bvh.update(w.arena.metas[i].proxyId, ab, disp)

  # 6. Store solved impulses back into contact cache & swap buffers
  for ci in 0 ..< contacts.len:
    let cIdx = contacts[ci].cacheIdx
    for pi in 0 ..< contacts[ci].count:
      w.cache.curr[cIdx].manifold.points[pi].normalImpulse = contacts[ci].points[pi].normalImpulse
      w.cache.curr[cIdx].manifold.points[pi].tangentImpulse1 = contacts[ci].points[pi].tImpulse1
      w.cache.curr[cIdx].manifold.points[pi].tangentImpulse2 = contacts[ci].points[pi].tImpulse2
  w.cache.endFrame()

  # 7. Per-island Jolt 3-point bounding-sphere sleeping
  if w.cfg.enableSleeping:
    for isl in 0 ..< w.lastIslands.islandCount:
      let members = w.lastIslands.members[isl]
      var hasAwakeDyn = false
      var islandCanSleep = true
      for mIdx in members:
        let i = int(mIdx)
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
        for mIdx in members:
          let i = int(mIdx)
          if w.arena.sims[i].kind == btDynamic:
            w.arena.setSleeping(i)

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
