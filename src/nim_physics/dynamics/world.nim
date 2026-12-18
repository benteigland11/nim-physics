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
import ../collision/[shapes, broadphase, manifold, gjk_epa, analytic, queries, static_bvh, heightfield, tri_narrowphase, compound, compound_narrowphase]
import ../parallel/pool
import ./arena
import ./islands
import ./graph_color
import ./sleeping
import ./contact_cache
import ./solver
import ./solver_simd
import ./joints
import ./spatial
import ./articulation

type
  WorldRayHit*[T: SomeFloat] = object
    hit*: bool
    body*: BodyHandle
    subShapeIdx*: int32
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  WorldSweepHit*[T: SomeFloat] = object
    hit*: bool
    body*: BodyHandle
    subShapeIdx*: int32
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

  ArtContactKind* = enum
    ackWorldBody       ## Articulated link vs PhysicsWorld body (static/kinematic/dynamic)
    ackArtPair         ## Articulated link vs link on same or another articulation

  ArtContact*[T: SomeFloat] = object
    kind*: ArtContactKind
    artA*: int32       ## Articulation index for link A (or -1 if ackWorldBody)
    linkA*: int32      ## Link index A (or dense bodyIdx in w.arena if ackWorldBody)
    artB*: int32       ## Articulation index for link B
    linkB*: int32      ## Link index B
    point*: Vec3[T]    ## World contact point
    normal*: Vec3[T]   ## Unit normal pointing A -> B
    t1*, t2*: Vec3[T]  ## Duff 2017 ONB tangent basis
    penetration*: T
    vn0*: T            ## Pre-solve normal velocity (for restitution)
    friction*: T
    restitution*: T
    jn*, jt1*, jt2*: T ## Accumulated impulses
    effMassN*, effMassT1*, effMassT2*: T
    wNA*, wNB*, wT1A*, wT1B*, wT2A*, wT2B*: SpatialVec[T]
    rA*: Vec3[T]

  ArtLimitRow*[T: SomeFloat] = object
    artIdx*: int32
    linkIdx*: int32
    isSpherical*: bool
    jBody*: Vec3[T]    ## Unit-scaled body-frame angular Jacobian (spherical) or +/-1 in x (1-DOF)
    violation*: T      ## >= 0 when violated
    baumgarte*: T
    jAccum*: T
    effMass*: T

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
    narrowCounts*: seq[uint8]
    islandContacts*: seq[seq[int32]]
    islandJoints*: seq[seq[int32]]
    activeIslands*: seq[int32]
    islandWork*: seq[int32]
    simdScratch*: ColoredSimdScratch[T]
    artContacts*: seq[ArtContact[T]]
    artLimits*: seq[ArtLimitRow[T]]
    artBvhIds*: seq[int32]
    artBvhStack*: seq[int32]
    artDdq*: seq[T]

  PhysicsWorld*[T: SomeFloat] = object
    cfg*: SolverConfig[T]
    sleepCfg*: SleepConfig[T]
    arena*: BodyArena[T]
    bvh*: DynamicBvh[T]
    cache*: ContactCache[T]
    staticMeshes*: seq[StaticTriMesh[T]]
    heightFields*: seq[HeightField[T]]
    compounds*: seq[CompoundShape[T]]
    joints*: seq[JointState[T]]
    lastBrokenJoints*: seq[JointHandle]
    sleepTrackers: seq[SleepTracker[T]]
    lastIslands*: IslandResult
    lastColors*: GraphColorResult
    scratch*: WorldScratch[T]
    articulations*: seq[Articulation[T]]
    artGenCounter: uint32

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

proc reserveScratch*[T: SomeFloat](
  w: var PhysicsWorld[T];
  maxBodies: int;
  maxPairs: int;
  maxContacts: int;
) =
  ## Pre-reserves all transient WorldScratch, ContactCache, IslandResult, and
  ## GraphColorResult buffers so steady-state stepping performs zero heap allocs.
  let bCap = max(16, maxBodies)
  let pCap = max(16, maxPairs)
  let cCap = max(16, maxContacts)
  w.scratch.pairs = newSeqOfCap[BodyPair](pCap)
  w.scratch.bvhStack = newSeqOfCap[int32](max(64, bCap * 2))
  w.scratch.contacts = newSeqOfCap[SolverContact[T]](cCap)
  w.scratch.islandEdges = newSeqOfCap[tuple[a, b: int32]](cCap)
  w.scratch.colorEdges = newSeqOfCap[tuple[a, b: int32]](cCap)
  w.scratch.ufParent = newSeqOfCap[int32](bCap)
  w.scratch.ufRank = newSeqOfCap[uint8](bCap)
  w.scratch.rootToIsland = newSeqOfCap[int32](bCap)
  w.scratch.bodyMask = newSeqOfCap[uint64](bCap)
  w.scratch.pairRadixBuf = newSeqOfCap[BodyPair](pCap)
  w.scratch.narrowManifolds = newSeqOfCap[ContactManifold[T]](pCap * MaxTerrainManifolds)
  w.scratch.narrowContacts = newSeqOfCap[SolverContact[T]](pCap * MaxTerrainManifolds)
  w.scratch.narrowCounts = newSeqOfCap[uint8](pCap)
  w.scratch.activeIslands = newSeqOfCap[int32](bCap)
  w.scratch.islandWork = newSeqOfCap[int32](bCap)
  w.lastBrokenJoints = newSeqOfCap[JointHandle](max(16, bCap))

  w.cache.prev = newSeqOfCap[CachedContact[T]](cCap)
  w.cache.curr = newSeqOfCap[CachedContact[T]](cCap)

  w.lastIslands.islandOf = newSeqOfCap[int32](bCap)
  let islCap = max(8, min(bCap, 64))
  w.lastIslands.members = newSeq[seq[int32]](islCap)
  w.scratch.islandContacts = newSeq[seq[int32]](islCap)
  w.scratch.islandJoints = newSeq[seq[int32]](islCap)
  for i in 0 ..< islCap:
    w.lastIslands.members[i] = newSeqOfCap[int32](max(16, bCap div 4))
    w.scratch.islandContacts[i] = newSeqOfCap[int32](max(16, cCap div 4))
    w.scratch.islandJoints[i] = newSeqOfCap[int32](max(16, bCap div 4))

  w.lastColors.colorOf = newSeqOfCap[int32](cCap)
  w.lastColors.buckets = newSeq[seq[int32]](24)
  for i in 0 ..< 24:
    w.lastColors.buckets[i] = newSeqOfCap[int32](max(16, cCap div 4))

  w.scratch.artContacts = newSeqOfCap[ArtContact[T]](max(64, cCap))
  w.scratch.artLimits = newSeqOfCap[ArtLimitRow[T]](max(64, bCap * 2))
  w.scratch.artBvhIds = newSeqOfCap[int32](max(64, bCap))
  w.scratch.artBvhStack = newSeqOfCap[int32](max(64, bCap * 2))
  w.scratch.artDdq = newSeqOfCap[T](max(64, bCap))

proc initWorld*[T: SomeFloat](
  cfg: SolverConfig[T] = defaultSolverConfig[T]();
  sleepCfg: SleepConfig[T] = defaultSleepConfig[T]();
  initialBodyCap: int = 64;
): PhysicsWorld[T] =
  result = PhysicsWorld[T](
    cfg: cfg,
    sleepCfg: sleepCfg,
    arena: initBodyArena[T](initialBodyCap),
    bvh: initDynamicBvh[T](max(16, initialBodyCap * 2)),
    cache: initContactCache[T](initialBodyCap),
    staticMeshes: @[],
    heightFields: @[],
    compounds: @[],
    joints: @[],
    lastBrokenJoints: @[],
    sleepTrackers: newSeqOfCap[SleepTracker[T]](initialBodyCap),
    articulations: @[],
    artGenCounter: 1'u32,
  )
  result.reserveScratch(initialBodyCap, initialBodyCap * 4, initialBodyCap * 4)

proc bodyCount*[T: SomeFloat](w: PhysicsWorld[T]): int {.inline.} =
  w.arena.len

func computeBodyAabb*[T: SomeFloat](w: PhysicsWorld[T]; denseIdx: int): Aabb[T] {.inline, gcsafe.} =
  let sim = w.arena.sims[denseIdx]
  let xf = transform(sim.rot, sim.pos)
  case sim.colliderKind
  of ckConvex:
    computeAabb(sim.shape, xf)
  of ckTriMesh:
    transformed(w.staticMeshes[int(sim.staticColliderIdx)].bounds, xf)
  of ckHeightField:
    transformed(w.heightFields[int(sim.staticColliderIdx)].bounds, xf)
  of ckCompound:
    computeCompoundAabb(w.compounds[int(sim.staticColliderIdx)], xf)

proc createBody*[T: SomeFloat](w: var PhysicsWorld[T]; def: BodyDef[T]): BodyHandle =
  result = w.arena.createBody(def)
  let dIdx = int(w.arena.denseIndex(result))
  let ab = w.computeBodyAabb(dIdx)
  w.arena.metas[dIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.add(SleepTracker[T]())

proc createStaticTriMeshBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  mesh: StaticTriMesh[T];
  pos: Vec3[T] = zeroVec3[T]();
  rot: Quat[T] = identityQuat[T]();
  friction: T = T(0.5);
  restitution: T = T(0.0);
  userData: uint64 = 0'u64;
): BodyHandle =
  ## Creates a static body backed by a StaticTriMesh[T] terrain collider.
  var def = defaultBodyDef[T](sphereShape(T(0.01)), btStatic, pos = pos, rot = rot, mass = T(0))
  def.friction = friction
  def.restitution = restitution
  def.userData = userData
  result = w.arena.createBody(def)
  let meshIdx = int32(w.staticMeshes.len)
  w.staticMeshes.add(mesh)
  let dIdx = int(w.arena.denseIndex(result))
  w.arena.sims[dIdx].colliderKind = ckTriMesh
  w.arena.sims[dIdx].staticColliderIdx = meshIdx
  let ab = w.computeBodyAabb(dIdx)
  w.arena.metas[dIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.add(SleepTracker[T]())

proc createHeightFieldBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  hf: HeightField[T];
  pos: Vec3[T] = zeroVec3[T]();
  rot: Quat[T] = identityQuat[T]();
  friction: T = T(0.5);
  restitution: T = T(0.0);
  userData: uint64 = 0'u64;
): BodyHandle =
  ## Creates a static body backed by a HeightField[T] terrain collider.
  var def = defaultBodyDef[T](sphereShape(T(0.01)), btStatic, pos = pos, rot = rot, mass = T(0))
  def.friction = friction
  def.restitution = restitution
  def.userData = userData
  result = w.arena.createBody(def)
  let hfIdx = int32(w.heightFields.len)
  w.heightFields.add(hf)
  let dIdx = int(w.arena.denseIndex(result))
  w.arena.sims[dIdx].colliderKind = ckHeightField
  w.arena.sims[dIdx].staticColliderIdx = hfIdx
  let ab = w.computeBodyAabb(dIdx)
  w.arena.metas[dIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.add(SleepTracker[T]())

proc createCompoundBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  built: CompoundBuildResult[T];
  kind: BodyType = btDynamic;
  authoringPos: Vec3[T] = zeroVec3[T]();
  authoringRot: Quat[T] = identityQuat[T]();
  linVel: Vec3[T] = zeroVec3[T]();
  angVel: Vec3[T] = zeroVec3[T]();
  friction: T = T(0.5);
  restitution: T = T(0.0);
  linDamping: T = T(0.0);
  angDamping: T = T(0.0);
  gravityScale: T = T(1.0);
  userData: uint64 = 0'u64;
  ccdEnabled: bool = false;
): BodyHandle =
  ## Creates a rigid body backed by a pre-built CompoundBuildResult[T].
  ## Automatically shifts authoring (pos, rot) into COM/principal-axis frame via
  ## compoundWorldTransform, installs exact diagonal invInertiaBody from
  ## built.massProps.principalInertia, stores built.compound in w.compounds,
  ## and inserts a tight computeBodyAabb proxy into w.bvh.
  let authXf = transform(normalize(authoringRot), authoringPos)
  let bodyXf =
    if built.recentered:
      compoundWorldTransform(authXf, built.massProps)
    else:
      authXf
  var def = defaultBodyDef[T](
    sphereShape(T(0.01)),
    kind = kind,
    pos = bodyXf.translation,
    rot = bodyXf.rotation,
    mass = if kind == btDynamic: built.massProps.mass else: T(0),
  )
  def.linVel = linVel
  def.angVel = angVel
  def.friction = friction
  def.restitution = restitution
  def.linDamping = linDamping
  def.angDamping = angDamping
  def.gravityScale = gravityScale
  def.userData = userData
  def.ccdEnabled = ccdEnabled
  result = w.arena.createBody(def)
  let cmpIdx = int32(w.compounds.len)
  w.compounds.add(built.compound)
  let dIdx = int(w.arena.denseIndex(result))
  w.arena.sims[dIdx].colliderKind = ckCompound
  w.arena.sims[dIdx].staticColliderIdx = cmpIdx
  if kind == btDynamic:
    w.arena.setBodyMassProperties(dIdx, built.massProps.mass, built.massProps.principalInertia)
  let ab = w.computeBodyAabb(dIdx)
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
    let ab = w.computeBodyAabb(lastIdx)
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
  var resolvedDef = def
  if resolvedDef.autoRefRot:
    let ia = w.arena.denseIndex(resolvedDef.bodyA)
    let ib = w.arena.denseIndex(resolvedDef.bodyB)
    if ia >= 0 and ib >= 0:
      let cA = w.arena.sims[ia].rot * resolvedDef.localFrameA
      let cB = w.arena.sims[ib].rot * resolvedDef.localFrameB
      resolvedDef.refRot = normalize(conj(cA) * cB)
    resolvedDef.autoRefRot = false

  for i in 0 ..< w.joints.len:
    if not w.joints[i].alive:
      let nextGen = if w.joints[i].gen == high(uint32): 1'u32 else: w.joints[i].gen + 1'u32
      w.joints[i] = JointState[T](alive: true, broken: false, gen: nextGen, def: resolvedDef, idxA: -1, idxB: -1)
      w.wakeBody(resolvedDef.bodyA)
      w.wakeBody(resolvedDef.bodyB)
      return JointHandle(index: uint32(i), gen: nextGen)

  let idx = uint32(w.joints.len)
  w.joints.add(JointState[T](alive: true, broken: false, gen: 1'u32, def: resolvedDef, idxA: -1, idxB: -1))
  w.wakeBody(resolvedDef.bodyA)
  w.wakeBody(resolvedDef.bodyB)
  JointHandle(index: idx, gen: 1'u32)

proc removeJoint*[T: SomeFloat](w: var PhysicsWorld[T]; h: JointHandle): bool =
  let idx = int(h.index)
  if idx < 0 or idx >= w.joints.len or not w.joints[idx].alive or w.joints[idx].gen != h.gen:
    return false
  w.joints[idx].alive = false
  w.wakeBody(w.joints[idx].def.bodyA)
  w.wakeBody(w.joints[idx].def.bodyB)
  true

func isJointAlive*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): bool {.inline.} =
  let idx = int(h.index)
  idx >= 0 and idx < w.joints.len and w.joints[idx].alive and w.joints[idx].gen == h.gen

func isJointBroken*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): bool {.inline.} =
  let idx = int(h.index)
  idx >= 0 and idx < w.joints.len and w.joints[idx].broken and w.joints[idx].gen == h.gen

func jointForce*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): T {.inline.} =
  let idx = int(h.index)
  if idx >= 0 and idx < w.joints.len and w.joints[idx].gen == h.gen:
    return w.joints[idx].lastForce
  T(0)

func jointTorque*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): T {.inline.} =
  let idx = int(h.index)
  if idx >= 0 and idx < w.joints.len and w.joints[idx].gen == h.gen:
    return w.joints[idx].lastTorque
  T(0)

proc setJointMotor*[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: JointHandle;
  enable: bool;
  speed: T;
  maxEffort: T;
): bool =
  let idx = int(h.index)
  if idx < 0 or idx >= w.joints.len or not w.joints[idx].alive or w.joints[idx].gen != h.gen:
    return false
  w.joints[idx].def.enableMotor = enable
  w.joints[idx].def.motorMode = jmmVelocity
  w.joints[idx].def.motorSpeed = speed
  w.joints[idx].def.maxMotorTorque = maxEffort
  w.joints[idx].def.maxMotorForce = maxEffort
  w.wakeBody(w.joints[idx].def.bodyA)
  w.wakeBody(w.joints[idx].def.bodyB)
  true

proc setJointServo*[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: JointHandle;
  enable: bool;
  target: T;
  maxEffort: T;
  hertz: T = T(5.0);
  dampingRatio: T = T(1.0);
): bool =
  let idx = int(h.index)
  if idx < 0 or idx >= w.joints.len or not w.joints[idx].alive or w.joints[idx].gen != h.gen:
    return false
  w.joints[idx].def.enableMotor = enable
  w.joints[idx].def.motorMode = jmmServo
  w.joints[idx].def.motorTarget = target
  w.joints[idx].def.maxMotorTorque = maxEffort
  w.joints[idx].def.maxMotorForce = maxEffort
  w.joints[idx].def.servoHertz = hertz
  w.joints[idx].def.servoDampingRatio = dampingRatio
  w.wakeBody(w.joints[idx].def.bodyA)
  w.wakeBody(w.joints[idx].def.bodyB)
  true

proc setJointLimits*[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: JointHandle;
  enable: bool;
  lower, upper: T;
): bool =
  let idx = int(h.index)
  if idx < 0 or idx >= w.joints.len or not w.joints[idx].alive or w.joints[idx].gen != h.gen:
    return false
  case w.joints[idx].def.kind
  of jkPrismatic:
    w.joints[idx].def.enableLimit = enable
    w.joints[idx].def.lowerTranslation = lower
    w.joints[idx].def.upperTranslation = upper
  of jkHinge:
    w.joints[idx].def.enableLimit = enable
    w.joints[idx].def.lowerAngle = lower
    w.joints[idx].def.upperAngle = upper
  of jkSwingTwist:
    w.joints[idx].def.enableTwistLimit = enable
    w.joints[idx].def.twistMin = lower
    w.joints[idx].def.twistMax = upper
  else:
    w.joints[idx].def.enableLimit = enable
  w.wakeBody(w.joints[idx].def.bodyA)
  w.wakeBody(w.joints[idx].def.bodyB)
  true

proc setJointBreakThresholds*[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: JointHandle;
  breakForce, breakTorque: T;
): bool =
  let idx = int(h.index)
  if idx < 0 or idx >= w.joints.len or not w.joints[idx].alive or w.joints[idx].gen != h.gen:
    return false
  w.joints[idx].def.breakForce = breakForce
  w.joints[idx].def.breakTorque = breakTorque
  w.wakeBody(w.joints[idx].def.bodyA)
  w.wakeBody(w.joints[idx].def.bodyB)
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
  var best = WorldRayHit[T](hit: false, body: InvalidBodyHandle, subShapeIdx: -1'i32, fraction: maxFraction)
  let worldPtr = unsafeAddr w
  queries.raycast(w.bvh, origin, dir, maxFraction, proc(userId: int32; curMax: T): T =
    let idx = int(userId)
    let sim = worldPtr[].arena.sims[idx]
    if sim.handle == ignoreBody:
      return curMax
    let xf = transform(sim.rot, sim.pos)
    case sim.colliderKind
    of ckConvex:
      let h = raycastShape(origin, dir, sim.shape, xf, curMax)
      if h.hit and h.fraction < best.fraction:
        best = WorldRayHit[T](
          hit: true,
          body: sim.handle,
          subShapeIdx: -1'i32,
          fraction: h.fraction,
          point: h.point,
          normal: h.normal,
        )
        return h.fraction
    of ckTriMesh:
      let invXf = inverse(xf)
      let lOrig = transformPoint(invXf, origin)
      let lDir = transformVector(invXf, dir)
      let h = raycastTriMesh(worldPtr[].staticMeshes[int(sim.staticColliderIdx)], lOrig, lDir, curMax)
      if h.hit and h.fraction < best.fraction:
        best = WorldRayHit[T](
          hit: true,
          body: sim.handle,
          subShapeIdx: -1'i32,
          fraction: h.fraction,
          point: transformPoint(xf, h.point),
          normal: normalizeSafe(transformVector(xf, h.normal)),
        )
        return h.fraction
    of ckHeightField:
      let invXf = inverse(xf)
      let lOrig = transformPoint(invXf, origin)
      let lDir = transformVector(invXf, dir)
      let h = raycastHeightField(worldPtr[].heightFields[int(sim.staticColliderIdx)], lOrig, lDir, curMax)
      if h.hit and h.fraction < best.fraction:
        best = WorldRayHit[T](
          hit: true,
          body: sim.handle,
          subShapeIdx: -1'i32,
          fraction: h.fraction,
          point: transformPoint(xf, h.point),
          normal: normalizeSafe(transformVector(xf, h.normal)),
        )
        return h.fraction
    of ckCompound:
      let h = raycastCompound(worldPtr[].compounds[int(sim.staticColliderIdx)], xf, origin, dir, curMax)
      if h.hit and h.fraction < best.fraction:
        best = WorldRayHit[T](
          hit: true,
          body: sim.handle,
          subShapeIdx: h.subShapeIdx,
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
  var best = WorldSweepHit[T](hit: false, body: InvalidBodyHandle, subShapeIdx: -1'i32, fraction: maxFraction)
  let bounds = computeAabb(shape, xf)
  let worldPtr = unsafeAddr w
  w.bvh.sweepAabb(bounds, disp, maxFraction, proc(userId: int32; curMax: T): T =
    let idx = int(userId)
    let sim = worldPtr[].arena.sims[idx]
    if sim.handle == ignoreBody:
      return curMax
    let xfB = transform(sim.rot, sim.pos)
    case sim.colliderKind
    of ckConvex:
      let h = castShape(shape, xf, disp * curMax, sim.shape, xfB, zeroVec3[T]())
      if h.hit:
        let f = h.fraction * curMax
        if f < best.fraction:
          best = WorldSweepHit[T](
            hit: true,
            body: sim.handle,
            subShapeIdx: -1'i32,
            fraction: f,
            point: h.point,
            normal: h.normal,
          )
          return f
    of ckTriMesh:
      let invB = inverse(xfB)
      let xfRel = invB * xf
      let dispRel = transformVector(invB, disp * curMax)
      let a0 = computeAabb(shape, xfRel)
      let sweptLocal = merge(a0, aabb(a0.min + dispRel, a0.max + dispRel))
      var candTris: array[MaxCandidateTris, int32]
      let mesh = worldPtr[].staticMeshes[int(sim.staticColliderIdx)]
      let nCand = queryAabbInto(mesh, sweptLocal, candTris)
      var localMax = curMax
      for ci in 0 ..< nCand:
        let tid = int(candTris[ci])
        let tri = mesh.indices[tid]
        let triShape = convexHullShape([mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]]], T(0))
        let h = castShape(shape, xf, disp * localMax, triShape, xfB, zeroVec3[T]())
        if h.hit:
          let f = h.fraction * localMax
          if f < best.fraction:
            best = WorldSweepHit[T](
              hit: true,
              body: sim.handle,
              subShapeIdx: -1'i32,
              fraction: f,
              point: h.point,
              normal: h.normal,
            )
            localMax = f
      return localMax
    of ckHeightField:
      let invB = inverse(xfB)
      let xfRel = invB * xf
      let dispRel = transformVector(invB, disp * curMax)
      let a0 = computeAabb(shape, xfRel)
      let sweptLocal = merge(a0, aabb(a0.min + dispRel, a0.max + dispRel))
      let hf = worldPtr[].heightFields[int(sim.staticColliderIdx)]
      let q = queryAabbCells(hf, sweptLocal)
      var localMax = curMax
      if q.valid:
        for cz in q.minCz .. q.maxCz:
          for cx in q.minCx .. q.maxCx:
            for uIdx in 0 .. 1:
              let tri = cellTriangles(hf, cx, cz, uIdx == 1)
              let triShape = convexHullShape([tri[0], tri[1], tri[2]], T(0))
              let h = castShape(shape, xf, disp * localMax, triShape, xfB, zeroVec3[T]())
              if h.hit:
                let f = h.fraction * localMax
                if f < best.fraction:
                  best = WorldSweepHit[T](
                    hit: true,
                    body: sim.handle,
                    subShapeIdx: -1'i32,
                    fraction: f,
                    point: h.point,
                    normal: h.normal,
                  )
                  localMax = f
      return localMax
    of ckCompound:
      let invB = inverse(xfB)
      let xfRel = invB * xf
      let dispRel = transformVector(invB, disp * curMax)
      let a0 = computeAabb(shape, xfRel)
      let sweptLocal = merge(a0, aabb(a0.min + dispRel, a0.max + dispRel))
      var cands: array[MaxCandidateChildren, int32]
      let cmp = worldPtr[].compounds[int(sim.staticColliderIdx)]
      let nCand = queryCompoundAabbInto(cmp, sweptLocal, cands)
      var localMax = curMax
      for ci in 0 ..< nCand:
        let cid = int(cands[ci])
        let childXfW = xfB * cmp.children[cid].localXf
        let h = castShape(shape, xf, disp * localMax, cmp.children[cid].shape, childXfW, zeroVec3[T]())
        if h.hit:
          let f = h.fraction * localMax
          if f < best.fraction:
            best = WorldSweepHit[T](
              hit: true,
              body: sim.handle,
              subShapeIdx: int32(cid),
              fraction: f,
              point: h.point,
              normal: h.normal,
            )
            localMax = f
      return localMax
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
        of gmSplitting:
          var qt = qCur
          var lBody = vec3(iBody.x * wBody.x, iBody.y * wBody.y, iBody.z * wBody.z)
          freeRigidSplitStep(qt, lBody, iBody, h)
          vec3(lBody.x * dInv.x, lBody.y * dInv.y, lBody.z * dInv.z)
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
    var ab = w.computeBodyAabb(i)
    if m > T(0):
      ab.min = ab.min - vec3(m, m, m)
      ab.max = ab.max + vec3(m, m, m)
    let disp = w.arena.states[i].linVel * dt
    ab = merge(ab, Aabb[T](min: ab.min + disp, max: ab.max + disp))
    discard w.bvh.update(proxy, ab, disp)

  w.bvh.queryPairs(w.scratch.pairs, w.scratch.bvhStack, w.scratch.pairRadixBuf)

func flipManifoldAB[T: SomeFloat](m: var ContactManifold[T]) {.inline, gcsafe.} =
  m.normal = -m.normal
  for i in 0 ..< m.count:
    swap(m.points[i].worldA, m.points[i].worldB)
    swap(m.points[i].localA, m.points[i].localB)

proc evalNarrowPairMulti[T: SomeFloat](
  w: ptr PhysicsWorld[T];
  pairIdx: int;
  dt: T;
  outManifolds: var array[MaxTerrainManifolds, ContactManifold[T]];
): int {.inline, gcsafe.} =
  let p = w[].scratch.pairs[pairIdx]
  let ia = p.a
  let ib = p.b
  let dynA = w[].arena.sims[ia].kind == btDynamic
  let dynB = w[].arena.sims[ib].kind == btDynamic
  if not dynA and not dynB:
    return 0
  if (not dynA or w[].arena.isSleeping(ia)) and (not dynB or w[].arena.isSleeping(ib)):
    return 0

  let hA = w[].arena.sims[ia].handle
  let hB = w[].arena.sims[ib].handle
  for ji in 0 ..< w[].joints.len:
    if w[].joints[ji].alive and not w[].joints[ji].def.collideConnected:
      let ja = w[].joints[ji].def.bodyA
      let jb = w[].joints[ji].def.bodyB
      if (ja == hA and jb == hB) or (ja == hB and jb == hA):
        return 0

  let xfA = transform(w[].arena.sims[ia].rot, w[].arena.sims[ia].pos)
  let xfB = transform(w[].arena.sims[ib].rot, w[].arena.sims[ib].pos)
  let relDisp = length(w[].arena.states[ib].linVel - w[].arena.states[ia].linVel) * dt
  let pairSpec = if w[].cfg.speculativeMargin > T(0): max(w[].cfg.speculativeMargin, relDisp) else: T(0)

  let ckA = w[].arena.sims[ia].colliderKind
  let ckB = w[].arena.sims[ib].colliderKind

  if ckA == ckConvex and ckB == ckConvex:
    let m = collideWithSpeculative(w[].arena.sims[ia].shape, xfA, w[].arena.sims[ib].shape, xfB, pairSpec)
    if m.count > 0:
      outManifolds[0] = m
      return 1
    return 0

  if ckA == ckTriMesh and ckB == ckConvex:
    return collideConvexVsTriMesh(
      w[].arena.sims[ib].shape, xfB,
      w[].staticMeshes[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      pairSpec, outManifolds,
    )
  if ckA == ckConvex and ckB == ckTriMesh:
    let n = collideConvexVsTriMesh(
      w[].arena.sims[ia].shape, xfA,
      w[].staticMeshes[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      pairSpec, outManifolds,
    )
    for c in 0 ..< n:
      flipManifoldAB(outManifolds[c])
    return n
  if ckA == ckHeightField and ckB == ckConvex:
    return collideConvexVsHeightField(
      w[].arena.sims[ib].shape, xfB,
      w[].heightFields[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      pairSpec, outManifolds,
    )
  if ckA == ckConvex and ckB == ckHeightField:
    let n = collideConvexVsHeightField(
      w[].arena.sims[ia].shape, xfA,
      w[].heightFields[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      pairSpec, outManifolds,
    )
    for c in 0 ..< n:
      flipManifoldAB(outManifolds[c])
    return n

  # Compound narrowphase (enforcing A -> B normal sign invariant)
  if ckA == ckCompound and ckB == ckConvex:
    return collideCompoundVsConvex(
      w[].compounds[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      w[].arena.sims[ib].shape, xfB,
      pairSpec, outManifolds,
    )
  if ckA == ckConvex and ckB == ckCompound:
    let n = collideCompoundVsConvex(
      w[].compounds[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      w[].arena.sims[ia].shape, xfA,
      pairSpec, outManifolds,
    )
    for c in 0 ..< n:
      flipManifoldAB(outManifolds[c])
    return n
  if ckA == ckCompound and ckB == ckCompound:
    return collideCompoundVsCompound(
      w[].compounds[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      w[].compounds[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      pairSpec, outManifolds,
    )
  if ckA == ckTriMesh and ckB == ckCompound:
    return collideCompoundVsTriMesh(
      w[].compounds[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      w[].staticMeshes[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      pairSpec, outManifolds,
    )
  if ckA == ckCompound and ckB == ckTriMesh:
    let n = collideCompoundVsTriMesh(
      w[].compounds[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      w[].staticMeshes[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      pairSpec, outManifolds,
    )
    for c in 0 ..< n:
      flipManifoldAB(outManifolds[c])
    return n
  if ckA == ckHeightField and ckB == ckCompound:
    return collideCompoundVsHeightField(
      w[].compounds[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      w[].heightFields[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      pairSpec, outManifolds,
    )
  if ckA == ckCompound and ckB == ckHeightField:
    let n = collideCompoundVsHeightField(
      w[].compounds[int(w[].arena.sims[ia].staticColliderIdx)], xfA,
      w[].heightFields[int(w[].arena.sims[ib].staticColliderIdx)], xfB,
      pairSpec, outManifolds,
    )
    for c in 0 ..< n:
      flipManifoldAB(outManifolds[c])
    return n
  0

proc finishStepPostSolve[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  let nBodies = w.arena.len

  # 4. Opt-in Linear-Cast CCD clamp for fast bodies with ccdEnabled
  for i in 0 ..< nBodies:
    if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i) or not w.arena.metas[i].ccdEnabled:
      continue
    let disp = w.arena.states[i].deltaPos
    if lengthSq(disp) > eps[T]() * eps[T]():
      let xf = transform(w.arena.sims[i].rot, w.arena.sims[i].pos)
      var hit = WorldSweepHit[T](hit: false, body: InvalidBodyHandle, subShapeIdx: -1'i32, fraction: T(1))
      if w.arena.sims[i].colliderKind == ckCompound:
        let cmpIdx = int(w.arena.sims[i].staticColliderIdx)
        for ci in 0 ..< w.compounds[cmpIdx].children.len:
          let childXfW = xf * w.compounds[cmpIdx].children[ci].localXf
          let ch = w.sweepShape(w.compounds[cmpIdx].children[ci].shape, childXfW, disp, hit.fraction, w.arena.sims[i].handle)
          if ch.hit and ch.fraction < hit.fraction:
            hit = ch
      else:
        hit = w.sweepShape(w.arena.sims[i].shape, xf, disp, T(1), w.arena.sims[i].handle)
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
    var ab = w.computeBodyAabb(i)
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

  # 6b. Evaluate substep-invariant breakable joints (|sum_s lambda_s| / dt)
  let invDt = if dt > eps[T](): T(1) / dt else: T(0)
  for ji in 0 ..< w.joints.len:
    if not w.joints[ji].alive:
      continue
    let ia = w.joints[ji].idxA
    let ib = w.joints[ji].idxB
    if ia < 0 or ib < 0:
      continue
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    if (not dynA or w.arena.isSleeping(ia)) and (not dynB or w.arena.isSleeping(ib)):
      continue
    let f = length(w.joints[ji].frameLinImpulse) * invDt
    let tq = length(w.joints[ji].frameAngImpulse) * invDt
    w.joints[ji].lastForce = f
    w.joints[ji].lastTorque = tq
    let bf = w.joints[ji].def.breakForce
    let bt = w.joints[ji].def.breakTorque
    if (bf > T(0) and f > bf) or (bt > T(0) and tq > bt):
      w.joints[ji].broken = true
      w.joints[ji].alive = false
      w.lastBrokenJoints.add(JointHandle(index: uint32(ji), gen: w.joints[ji].gen))
      w.wakeBody(w.joints[ji].def.bodyA)
      w.wakeBody(w.joints[ji].def.bodyB)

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


# --- Reduced-Coordinate Articulation Management & Substep Coupling ---

proc addArticulation*[T: SomeFloat](
  w: var PhysicsWorld[T];
  art: sink Articulation[T];
): ArtHandle =
  ## Registers a reduced-coordinate articulation in the world, pre-allocating
  ## all scratch buffers for zero steady-state allocations.
  var a = art
  a.finalizeArticulation()
  if w.artGenCounter == 0'u32:
    w.artGenCounter = 1'u32
  let gen = w.artGenCounter
  inc w.artGenCounter
  let idx = uint32(w.articulations.len)
  let h = ArtHandle(index: idx, gen: gen)
  a.handle = h
  a.alive = true
  if w.scratch.artDdq.len < a.nV:
    w.scratch.artDdq.setLen(a.nV)
  w.articulations.add(a)
  h

proc getArticulationIdx*[T: SomeFloat](w: PhysicsWorld[T]; h: ArtHandle): int {.inline.} =
  ## Returns the dense index into `w.articulations`, or -1 if invalid/destroyed.
  let idx = int(h.index)
  if idx < 0 or idx >= w.articulations.len:
    return -1
  if not w.articulations[idx].alive or w.articulations[idx].handle.gen != h.gen:
    return -1
  idx

proc destroyArticulation*[T: SomeFloat](w: var PhysicsWorld[T]; h: ArtHandle): bool =
  ## Marks an articulation handle as destroyed (returns false if already invalid).
  let idx = w.getArticulationIdx(h)
  if idx < 0:
    return false
  w.articulations[idx].alive = false
  true

proc insertionSortInt32(a: var seq[int32]) {.inline.} =
  for i in 1 ..< a.len:
    let key = a[i]
    var j = i - 1
    while j >= 0 and a[j] > key:
      a[j + 1] = a[j]
      dec j
    a[j + 1] = key

func bodySubstepTransform[T: SomeFloat](w: PhysicsWorld[T]; ib: int): Transform[T] {.inline.} =
  let sim = w.arena.sims[ib]
  let st = w.arena.states[ib]
  let pos = sim.pos + st.deltaPos
  let rot =
    if lengthSq(st.deltaRotVec) > T(0):
      normalize(quatFromRotationVector(st.deltaRotVec) * sim.rot)
    else:
      sim.rot
  transform(rot, pos)

func bodyPointVelocity[T: SomeFloat](w: PhysicsWorld[T]; ib: int; pointWorld: Vec3[T]): Vec3[T] {.inline.} =
  if w.arena.sims[ib].kind == btStatic:
    return zeroVec3[T]()
  let pos = w.arena.sims[ib].pos + w.arena.states[ib].deltaPos
  let r = pointWorld - pos
  w.arena.states[ib].linVel + cross(w.arena.states[ib].angVel, r)

func bodyPointInvMass[T: SomeFloat](w: PhysicsWorld[T]; ib: int; r: Vec3[T]; dir: Vec3[T]): T {.inline.} =
  if w.arena.sims[ib].kind != btDynamic:
    return T(0)
  let rn = cross(r, dir)
  w.arena.sims[ib].invMass + dot(rn, w.arena.sims[ib].invInertiaWorld * rn)

proc applyBodyWorldImpulse[T: SomeFloat](w: var PhysicsWorld[T]; ib: int; r: Vec3[T]; imp: Vec3[T]) {.inline.} =
  if w.arena.sims[ib].kind != btDynamic:
    return
  w.arena.states[ib].linVel = w.arena.states[ib].linVel + imp * w.arena.sims[ib].invMass
  w.arena.states[ib].angVel = w.arena.states[ib].angVel + w.arena.sims[ib].invInertiaWorld * cross(r, imp)

proc collideArtConvex[T: SomeFloat](
  sA: ConvexShape[T]; xfA: Transform[T];
  sB: ConvexShape[T]; xfB: Transform[T];
  specMargin: T;
): ContactManifold[T] =
  result = collideWithSpeculative(sA, xfA, sB, xfB, specMargin)
  if result.count > 0 or specMargin <= T(0):
    return
  # Guard against the exact-grazing dead zone (dist == 0 where collideShapes < 0 and GJK > 0 both miss)
  let nudge = min(specMargin, when T is float32: T(2e-3) else: T(1e-5))
  var sB2 = sB
  case sB2.kind
  of skSphere: sB2.radius += nudge
  of skCapsule: sB2.capsuleRadius += nudge
  of skBox: sB2.halfExtents = sB2.halfExtents + vec3(nudge, nudge, nudge)
  of skConvexHull: sB2.convexRadius += nudge
  result = collideShapes(sA, xfA, sB2, xfB)
  for i in 0 ..< result.count:
    result.points[i].penetration -= nudge

proc stepArticulationsSubstep[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: T;
  velIters: int;
) =
  ## Advances all alive reduced-coordinate articulations by one substep `h`:
  ## 1. Pass 1-3 Featherstone ABA (with implicit PD `dtImplicit = h`) + velocity integration
  ## 2. Deterministic broadphase/narrowphase against all 4 world collider kinds + art pairs
  ## 3. 1-DOF & 3-DOF spherical swing-twist joint limit gathering
  ## 4. Coupled Gauss-Seidel impulse pass (normal + restitution + 2x2 Coulomb disk + limits)
  ## 5. Generalized coordinate integration
  let nArt = w.articulations.len
  if nArt == 0:
    return

  # 1. ABA forward dynamics + velocity integration (caches M_tilde^-1 factors in art)
  for ai in 0 ..< nArt:
    if not w.articulations[ai].alive or w.articulations[ai].links.len == 0:
      continue
    var baseAcc = zeroSpatialVec[T]()
    computeAba(w.articulations[ai], w.cfg.gravity, baseAcc, w.scratch.artDdq, dtImplicit = h)
    if w.articulations[ai].floatingBase:
      w.articulations[ai].baseVel = w.articulations[ai].baseVel + baseAcc * h
    for j in 0 ..< w.articulations[ai].nV:
      w.articulations[ai].dq[j] += w.scratch.artDdq[j] * h
    w.articulations[ai].recomputeLinkVelocities()

  # 2. Gather articulation contacts (world bodies + art-vs-art / self-collision)
  w.scratch.artContacts.setLen(0)
  let spec = w.cfg.speculativeMargin
  let invMassTol = when T is float32: T(1e-5) else: T(1e-10)
  var ms: array[MaxTerrainManifolds, ContactManifold[T]]

  for ai in 0 ..< nArt:
    if not w.articulations[ai].alive:
      continue
    let nLinksA = w.articulations[ai].links.len
    for li in 0 ..< nLinksA:
      if not w.articulations[ai].links[li].hasCollider:
        continue
      let linkXf = linkColliderTransform(w.articulations[ai], li)
      let linkSpeed = length(w.articulations[ai].v[li].lin)
      let linkSpec = if spec > T(0): max(spec, linkSpeed * h * T(1.5)) else: T(0)
      var linkAb = computeAabb(w.articulations[ai].links[li].shape, linkXf)
      if linkSpec > T(0):
        linkAb.min = linkAb.min - vec3(linkSpec, linkSpec, linkSpec)
        linkAb.max = linkAb.max + vec3(linkSpec, linkSpec, linkSpec)

      # 2a. World bodies via read-only DynamicBvh query (canonical sorted order)
      w.scratch.artBvhIds.setLen(0)
      w.bvh.queryAabb(linkAb, w.scratch.artBvhIds, w.scratch.artBvhStack)
      insertionSortInt32(w.scratch.artBvhIds)

      let linkShape = w.articulations[ai].links[li].shape
      let linkFric = w.articulations[ai].links[li].friction
      let linkRest = w.articulations[ai].links[li].restitution

      for bi in 0 ..< w.scratch.artBvhIds.len:
        let ib = int(w.scratch.artBvhIds[bi])
        if ib < 0 or ib >= w.arena.len:
          continue
        let bodyXf = w.bodySubstepTransform(ib)
        let ck = w.arena.sims[ib].colliderKind
        var nM = 0
        case ck
        of ckConvex:
          let m = collideArtConvex(w.arena.sims[ib].shape, bodyXf, linkShape, linkXf, linkSpec)
          if m.count > 0:
            ms[0] = m
            nM = 1
        of ckTriMesh:
          nM = collideConvexVsTriMesh(
            linkShape, linkXf,
            w.staticMeshes[int(w.arena.sims[ib].staticColliderIdx)], bodyXf,
            linkSpec, ms,
          )
        of ckHeightField:
          nM = collideConvexVsHeightField(
            linkShape, linkXf,
            w.heightFields[int(w.arena.sims[ib].staticColliderIdx)], bodyXf,
            linkSpec, ms,
          )
        of ckCompound:
          nM = collideCompoundVsConvex(
            w.compounds[int(w.arena.sims[ib].staticColliderIdx)], bodyXf,
            linkShape, linkXf,
            linkSpec, ms,
          )

        if nM == 0:
          continue

        if w.arena.sims[ib].kind == btDynamic and w.arena.isSleeping(ib):
          w.arena.setAwake(ib)
          w.sleepTrackers[ib].resetSleepTracker()

        let fric = sqrt(max(T(0), w.arena.sims[ib].friction * linkFric))
        let rest = max(w.arena.sims[ib].restitution, linkRest)
        let bodyPosCur = w.arena.sims[ib].pos + w.arena.states[ib].deltaPos

        for cIdx in 0 ..< nM:
          let m = ms[cIdx]
          let n = m.normal
          let (t1, t2) = duffOnb(n)
          for pi in 0 ..< m.count:
            let cp = m.points[pi]
            let pt = (cp.worldA + cp.worldB) * T(0.5)
            let rA = pt - bodyPosCur
            let vA = w.bodyPointVelocity(ib, pt)
            let vB = linkWorldPointVel(w.articulations[ai], li, pt)
            let vn0 = dot(vB - vA, n)

            let wNB = worldPointWrenchInLink(w.articulations[ai], li, pt, n)
            let wT1B = worldPointWrenchInLink(w.articulations[ai], li, pt, t1)
            let wT2B = worldPointWrenchInLink(w.articulations[ai], li, pt, t2)

            let kNA = w.bodyPointInvMass(ib, rA, n)
            let kNB = dot(wNB, querySpatialImpulseResponse(w.articulations[ai], li, wNB))
            let kT1A = w.bodyPointInvMass(ib, rA, t1)
            let kT1B = dot(wT1B, querySpatialImpulseResponse(w.articulations[ai], li, wT1B))
            let kT2A = w.bodyPointInvMass(ib, rA, t2)
            let kT2B = dot(wT2B, querySpatialImpulseResponse(w.articulations[ai], li, wT2B))

            w.scratch.artContacts.add(ArtContact[T](
              kind: ackWorldBody,
              artA: -1'i32,
              linkA: int32(ib),
              artB: int32(ai),
              linkB: int32(li),
              point: pt,
              normal: n,
              t1: t1,
              t2: t2,
              penetration: cp.penetration,
              vn0: vn0,
              friction: fric,
              restitution: rest,
              jn: T(0),
              jt1: T(0),
              jt2: T(0),
              effMassN: if kNA + kNB > invMassTol: T(1) / (kNA + kNB) else: T(0),
              effMassT1: if kT1A + kT1B > invMassTol: T(1) / (kT1A + kT1B) else: T(0),
              effMassT2: if kT2A + kT2B > invMassTol: T(1) / (kT2A + kT2B) else: T(0),
              wNB: wNB,
              wT1B: wT1B,
              wT2B: wT2B,
              rA: rA,
            ))

      # 2b. Articulation-vs-Articulation & Self-Collision pairs
      for aj in ai ..< nArt:
        if not w.articulations[aj].alive:
          continue
        let startLj = if aj == ai: li + 1 else: 0
        let nLinksB = w.articulations[aj].links.len
        for lj in startLj ..< nLinksB:
          if not w.articulations[aj].links[lj].hasCollider:
            continue
          if aj == ai:
            if not (w.articulations[ai].links[li].selfCollide and w.articulations[aj].links[lj].selfCollide):
              continue
            if w.articulations[aj].links[lj].parent == int32(li) or w.articulations[ai].links[li].parent == int32(lj):
              continue
          let xfB = linkColliderTransform(w.articulations[aj], lj)
          var abB = computeAabb(w.articulations[aj].links[lj].shape, xfB)
          if spec > T(0):
            abB.min = abB.min - vec3(spec, spec, spec)
            abB.max = abB.max + vec3(spec, spec, spec)
          if not overlaps(linkAb, abB):
            continue
          let m = collideArtConvex(linkShape, linkXf, w.articulations[aj].links[lj].shape, xfB, linkSpec)
          if m.count == 0:
            continue
          let n = m.normal
          let (t1, t2) = duffOnb(n)
          let fric = sqrt(max(T(0), linkFric * w.articulations[aj].links[lj].friction))
          let rest = max(linkRest, w.articulations[aj].links[lj].restitution)
          for pi in 0 ..< m.count:
            let cp = m.points[pi]
            let pt = (cp.worldA + cp.worldB) * T(0.5)
            let vA = linkWorldPointVel(w.articulations[ai], li, pt)
            let vB = linkWorldPointVel(w.articulations[aj], lj, pt)
            let vn0 = dot(vB - vA, n)

            let wNA = worldPointWrenchInLink(w.articulations[ai], li, pt, n)
            let wNB = worldPointWrenchInLink(w.articulations[aj], lj, pt, n)
            let wT1A = worldPointWrenchInLink(w.articulations[ai], li, pt, t1)
            let wT1B = worldPointWrenchInLink(w.articulations[aj], lj, pt, t1)
            let wT2A = worldPointWrenchInLink(w.articulations[ai], li, pt, t2)
            let wT2B = worldPointWrenchInLink(w.articulations[aj], lj, pt, t2)

            var kN, kT1, kT2: T
            if aj == ai:
              kN = queryPairSpatialInvMass(w.articulations[ai], li, wNA, lj, wNB)
              kT1 = queryPairSpatialInvMass(w.articulations[ai], li, wT1A, lj, wT1B)
              kT2 = queryPairSpatialInvMass(w.articulations[ai], li, wT2A, lj, wT2B)
            else:
              kN = dot(wNA, querySpatialImpulseResponse(w.articulations[ai], li, wNA)) +
                   dot(wNB, querySpatialImpulseResponse(w.articulations[aj], lj, wNB))
              kT1 = dot(wT1A, querySpatialImpulseResponse(w.articulations[ai], li, wT1A)) +
                    dot(wT1B, querySpatialImpulseResponse(w.articulations[aj], lj, wT1B))
              kT2 = dot(wT2A, querySpatialImpulseResponse(w.articulations[ai], li, wT2A)) +
                    dot(wT2B, querySpatialImpulseResponse(w.articulations[aj], lj, wT2B))

            w.scratch.artContacts.add(ArtContact[T](
              kind: ackArtPair,
              artA: int32(ai),
              linkA: int32(li),
              artB: int32(aj),
              linkB: int32(lj),
              point: pt,
              normal: n,
              t1: t1,
              t2: t2,
              penetration: cp.penetration,
              vn0: vn0,
              friction: fric,
              restitution: rest,
              jn: T(0),
              jt1: T(0),
              jt2: T(0),
              effMassN: if kN > invMassTol: T(1) / kN else: T(0),
              effMassT1: if kT1 > invMassTol: T(1) / kT1 else: T(0),
              effMassT2: if kT2 > invMassTol: T(1) / kT2 else: T(0),
              wNA: wNA,
              wNB: wNB,
              wT1A: wT1A,
              wT1B: wT1B,
              wT2A: wT2A,
              wT2B: wT2B,
            ))

  # 3. Gather active 1-DOF & 3-DOF spherical swing-twist joint limits
  w.scratch.artLimits.setLen(0)
  let limMargin = T(0.05)
  for ai in 0 ..< nArt:
    if not w.articulations[ai].alive:
      continue
    let nLinks = w.articulations[ai].links.len
    for li in 0 ..< nLinks:
      if li == 0 and w.articulations[ai].floatingBase:
        continue
      let lim = w.articulations[ai].links[li].limit
      if not lim.enabled:
        continue
      let jk = w.articulations[ai].links[li].jointKind
      if jk in {ajRevolute, ajPrismatic} and lim.upper > lim.lower:
        let qv = w.articulations[ai].q[w.articulations[ai].qOffset[li]]
        if qv < lim.lower + limMargin:
          let kL = queryJointInvMass1(w.articulations[ai], li)
          w.scratch.artLimits.add(ArtLimitRow[T](
            artIdx: int32(ai),
            linkIdx: int32(li),
            isSpherical: false,
            jBody: vec3(T(1), T(0), T(0)),
            violation: lim.lower - qv,
            baumgarte: lim.baumgarte,
            jAccum: T(0),
            effMass: if kL > eps[T](): T(1) / kL else: T(0),
          ))
        elif qv > lim.upper - limMargin:
          let kL = queryJointInvMass1(w.articulations[ai], li)
          w.scratch.artLimits.add(ArtLimitRow[T](
            artIdx: int32(ai),
            linkIdx: int32(li),
            isSpherical: false,
            jBody: vec3(T(-1), T(0), T(0)),
            violation: qv - lim.upper,
            baumgarte: lim.baumgarte,
            jAccum: T(0),
            effMass: if kL > eps[T](): T(1) / kL else: T(0),
          ))
      elif jk == ajSpherical:
        let qOff = w.articulations[ai].qOffset[li]
        let qi = quat(
          w.articulations[ai].q[qOff],
          w.articulations[ai].q[qOff + 1],
          w.articulations[ai].q[qOff + 2],
          w.articulations[ai].q[qOff + 3],
        )
        let ev = evalSphericalLimits(qi, lim, limMargin)
        if ev.swingActive:
          let kL = queryJointInvMass3(w.articulations[ai], li, ev.swingJBody)
          w.scratch.artLimits.add(ArtLimitRow[T](
            artIdx: int32(ai),
            linkIdx: int32(li),
            isSpherical: true,
            jBody: ev.swingJBody,
            violation: ev.swingViolation,
            baumgarte: lim.baumgarte,
            jAccum: T(0),
            effMass: if kL > eps[T](): T(1) / kL else: T(0),
          ))
        if ev.twistLowerActive:
          let kL = queryJointInvMass3(w.articulations[ai], li, ev.twistJBody)
          w.scratch.artLimits.add(ArtLimitRow[T](
            artIdx: int32(ai),
            linkIdx: int32(li),
            isSpherical: true,
            jBody: ev.twistJBody,
            violation: lim.twistLower - ev.twistAngle,
            baumgarte: lim.baumgarte,
            jAccum: T(0),
            effMass: if kL > eps[T](): T(1) / kL else: T(0),
          ))
        elif ev.twistUpperActive:
          let jNeg = -ev.twistJBody
          let kL = queryJointInvMass3(w.articulations[ai], li, jNeg)
          w.scratch.artLimits.add(ArtLimitRow[T](
            artIdx: int32(ai),
            linkIdx: int32(li),
            isSpherical: true,
            jBody: jNeg,
            violation: ev.twistAngle - lim.twistUpper,
            baumgarte: lim.baumgarte,
            jAccum: T(0),
            effMass: if kL > eps[T](): T(1) / kL else: T(0),
          ))

  # 4. Coupled Gauss-Seidel impulse pass (limits + normal/restitution + 2x2 Coulomb disk friction)
  let maxPenBias = w.cfg.maxPenetrationBias
  let restThresh = w.cfg.restitutionThreshold
  for iter in 0 ..< velIters:
    for ri in 0 ..< w.scratch.artLimits.len:
      let ai = int(w.scratch.artLimits[ri].artIdx)
      let li = int(w.scratch.artLimits[ri].linkIdx)
      let effM = w.scratch.artLimits[ri].effMass
      if effM <= T(0):
        continue
      let vOff = w.articulations[ai].vOffset[li]
      let vRel =
        if w.scratch.artLimits[ri].isSpherical:
          let wB = vec3(
            w.articulations[ai].dq[vOff],
            w.articulations[ai].dq[vOff + 1],
            w.articulations[ai].dq[vOff + 2],
          )
          dot(w.scratch.artLimits[ri].jBody, wB)
        else:
          w.scratch.artLimits[ri].jBody.x * w.articulations[ai].dq[vOff]
      let viol = w.scratch.artLimits[ri].violation
      let bias =
        if viol > T(0):
          -min(w.scratch.artLimits[ri].baumgarte * viol / h, T(10.0))
        else:
          -viol / h
      var dJ = -effM * (vRel + bias)
      let newJ = max(w.scratch.artLimits[ri].jAccum + dJ, T(0))
      dJ = newJ - w.scratch.artLimits[ri].jAccum
      w.scratch.artLimits[ri].jAccum = newJ
      if dJ != T(0):
        if w.scratch.artLimits[ri].isSpherical:
          applyJointImpulse3(w.articulations[ai], li, w.scratch.artLimits[ri].jBody * dJ)
        else:
          applyJointImpulse1(w.articulations[ai], li, w.scratch.artLimits[ri].jBody.x * dJ)

    for ci in 0 ..< w.scratch.artContacts.len:
      let kind = w.scratch.artContacts[ci].kind
      let ai = int(w.scratch.artContacts[ci].artA)
      let liA = int(w.scratch.artContacts[ci].linkA)
      let aj = int(w.scratch.artContacts[ci].artB)
      let liB = int(w.scratch.artContacts[ci].linkB)
      let pt = w.scratch.artContacts[ci].point
      let n = w.scratch.artContacts[ci].normal

      # 2x2 Coulomb disk friction (solved before normal so non-penetration holds at end of iter)
      let fric = w.scratch.artContacts[ci].friction
      let maxF = fric * w.scratch.artContacts[ci].jn
      if maxF > T(0) or w.scratch.artContacts[ci].jt1 != T(0) or w.scratch.artContacts[ci].jt2 != T(0):
        let vA =
          if kind == ackWorldBody: w.bodyPointVelocity(liA, pt)
          else: linkWorldPointVel(w.articulations[ai], liA, pt)
        let vB = linkWorldPointVel(w.articulations[aj], liB, pt)
        let vRel = vB - vA
        let t1 = w.scratch.artContacts[ci].t1
        let t2 = w.scratch.artContacts[ci].t2
        var cand1 = w.scratch.artContacts[ci].jt1 - w.scratch.artContacts[ci].effMassT1 * dot(vRel, t1)
        var cand2 = w.scratch.artContacts[ci].jt2 - w.scratch.artContacts[ci].effMassT2 * dot(vRel, t2)
        let magSq = cand1 * cand1 + cand2 * cand2
        if magSq > maxF * maxF:
          if maxF <= T(0):
            cand1 = T(0)
            cand2 = T(0)
          else:
            let sc = maxF / sqrt(magSq)
            cand1 *= sc
            cand2 *= sc
        let dJt1 = cand1 - w.scratch.artContacts[ci].jt1
        let dJt2 = cand2 - w.scratch.artContacts[ci].jt2
        w.scratch.artContacts[ci].jt1 = cand1
        w.scratch.artContacts[ci].jt2 = cand2
        if dJt1 != T(0) or dJt2 != T(0):
          let wTB = w.scratch.artContacts[ci].wT1B * dJt1 + w.scratch.artContacts[ci].wT2B * dJt2
          applyImpulseFullTree(w.articulations[aj], liB, wTB)
          if kind == ackWorldBody:
            let impT = t1 * dJt1 + t2 * dJt2
            w.applyBodyWorldImpulse(liA, w.scratch.artContacts[ci].rA, -impT)
          else:
            let wTA = w.scratch.artContacts[ci].wT1A * dJt1 + w.scratch.artContacts[ci].wT2A * dJt2
            applyImpulseFullTree(w.articulations[ai], liA, -wTA)

      # Normal impulse (solved second so vn + bias >= 0 holds after friction coupling)
      let effMN = w.scratch.artContacts[ci].effMassN
      if effMN > T(0):
        let vA =
          if kind == ackWorldBody: w.bodyPointVelocity(liA, pt)
          else: linkWorldPointVel(w.articulations[ai], liA, pt)
        let vB = linkWorldPointVel(w.articulations[aj], liB, pt)
        let vn = dot(vB - vA, n)
        let pen = w.scratch.artContacts[ci].penetration
        let rest = w.scratch.artContacts[ci].restitution
        let vn0 = w.scratch.artContacts[ci].vn0
        let bias =
          if pen > T(0):
            if rest > T(0) and vn0 < -restThresh:
              rest * vn0
            else:
              -min(T(0.2) * pen / h, maxPenBias)
          else:
            -pen / h
        var dJn = -effMN * (vn + bias)
        let newJn = max(w.scratch.artContacts[ci].jn + dJn, T(0))
        dJn = newJn - w.scratch.artContacts[ci].jn
        w.scratch.artContacts[ci].jn = newJn
        if dJn != T(0):
          applyImpulseFullTree(w.articulations[aj], liB, w.scratch.artContacts[ci].wNB * dJn)
          if kind == ackWorldBody:
            w.applyBodyWorldImpulse(liA, w.scratch.artContacts[ci].rA, -n * dJn)
          else:
            applyImpulseFullTree(w.articulations[ai], liA, w.scratch.artContacts[ci].wNA * (-dJn))

  # 5. Position integration
  for ai in 0 ..< nArt:
    if not w.articulations[ai].alive or w.articulations[ai].links.len == 0:
      continue
    w.articulations[ai].integrateArticulationPositions(h)

proc step*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  ## Advances the rigid-body world by dt seconds using TGS_Soft (zero steady-state allocs).
  if dt <= T(0):
    return
  w.lastBrokenJoints.setLen(0)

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
    var ms: array[MaxTerrainManifolds, ContactManifold[T]]
    let nM = evalNarrowPairMulti(wPtr, k, dt, ms)
    if nM == 0:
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

    for c in 0 ..< nM:
      if dynA and dynB:
        w.scratch.colorEdges.add((ia, ib))
      else:
        let ca = if dynA: ia else: -1'i32
        let cb = if dynB: ib else: -1'i32
        w.scratch.colorEdges.add((ca, cb))

      let key = makePairKey(ia, ib, uint8(c))
      var cIdx: int
      if w.cfg.enableWarmStarting:
        cIdx = w.cache.transferWarmStart(key, ms[c])
      else:
        cIdx = w.cache.curr.len
        w.cache.curr.add(CachedContact[T](key: key, normal: ms[c].normal, manifold: ms[c]))

      w.scratch.contacts.add(buildSolverContact(w.arena, ia, ib, ms[c], cIdx, w.cfg))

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

      accumulateJointSubstepImpulses(w.arena, w.joints)
      if w.articulations.len > 0:
        w.stepArticulationsSubstep(h, velIters)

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

      accumulateJointSubstepImpulses(w.arena, w.joints)
      if w.articulations.len > 0:
        w.stepArticulationsSubstep(h, velIters)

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

        accumulateJointSubstepImpulses(w.arena, w.joints)
        if w.articulations.len > 0:
          w.stepArticulationsSubstep(h, velIters)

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

        accumulateJointSubstepImpulses(w.arena, w.joints)
        if w.articulations.len > 0:
          w.stepArticulationsSubstep(h, velIters)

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
    var ab = w.computeBodyAabb(i)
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
    var ms: array[MaxTerrainManifolds, ContactManifold[T]]
    let nM = evalNarrowPairMulti(w, k, dt, ms)
    w[].scratch.narrowCounts[k] = uint8(nM)
    if nM > 0:
      let ia = w[].scratch.pairs[k].a
      let ib = w[].scratch.pairs[k].b
      let baseSlot = k * MaxTerrainManifolds
      for ci in 0 ..< nM:
        if warm:
          let prevIdx = w[].cache.lookupPrevIndex(makePairKey(ia, ib, uint8(ci)))
          if prevIdx >= 0:
            applyWarmStartFromEntry(w[].cache.prev[prevIdx], ms[ci])
        w[].scratch.narrowManifolds[baseSlot + ci] = ms[ci]
        w[].scratch.narrowContacts[baseSlot + ci] = buildSolverContact(
          w[].arena, ia, ib, ms[ci], 0, w[].cfg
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

  if tid == 0:
    accumulateJointSubstepImpulses(w[].arena, w[].joints)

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

      for k in 0 ..< nJnt:
        let ji = int(w[].scratch.islandJoints[isl][k])
        accumulateOneJointSubstepImpulse(w[].arena, w[].joints[ji])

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
  w.lastBrokenJoints.setLen(0)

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
      let neededSlots = nPairs * MaxTerrainManifolds
      if w.scratch.narrowManifolds.len < neededSlots:
        w.scratch.narrowManifolds.setLen(neededSlots)
      if w.scratch.narrowContacts.len < neededSlots:
        w.scratch.narrowContacts.setLen(neededSlots)
      if w.scratch.narrowCounts.len < nPairs:
        w.scratch.narrowCounts.setLen(nPairs)
      var nCtx = NarrowTaskCtx[T](world: wPtr, dt: dt)
      pool.parallelFor(nPairs, max(1, pCfg.narrowphaseChunk), narrowTaskWorker[T], addr nCtx)

      # Deterministic serial merge in canonical pair order (warm-start & SolverContact pre-built in workers)
      for k in 0 ..< nPairs:
        let nM = int(w.scratch.narrowCounts[k])
        if nM == 0:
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

        let baseSlot = k * MaxTerrainManifolds
        for c in 0 ..< nM:
          if dynA and dynB:
            w.scratch.colorEdges.add((ia, ib))
          else:
            let ca = if dynA: ia else: -1'i32
            let cb = if dynB: ib else: -1'i32
            w.scratch.colorEdges.add((ca, cb))

          let key = makePairKey(ia, ib, uint8(c))
          let slot = baseSlot + c
          let cIdx = w.cache.curr.len
          w.cache.curr.add(CachedContact[T](
            key: key,
            normal: w.scratch.narrowManifolds[slot].normal,
            manifold: w.scratch.narrowManifolds[slot],
          ))
          w.scratch.narrowContacts[slot].cacheIdx = cIdx
          w.scratch.contacts.add(w.scratch.narrowContacts[slot])
    else:
      for k in 0 ..< nPairs:
        var ms: array[MaxTerrainManifolds, ContactManifold[T]]
        let nM = evalNarrowPairMulti(wPtr, k, dt, ms)
        if nM == 0:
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

        for c in 0 ..< nM:
          if dynA and dynB:
            w.scratch.colorEdges.add((ia, ib))
          else:
            let ca = if dynA: ia else: -1'i32
            let cb = if dynB: ib else: -1'i32
            w.scratch.colorEdges.add((ca, cb))

          let key = makePairKey(ia, ib, uint8(c))
          var cIdx: int
          if w.cfg.enableWarmStarting:
            cIdx = w.cache.transferWarmStart(key, ms[c])
          else:
            cIdx = w.cache.curr.len
            w.cache.curr.add(CachedContact[T](key: key, normal: ms[c].normal, manifold: ms[c]))
          w.scratch.contacts.add(buildSolverContact(w.arena, ia, ib, ms[c], cIdx, w.cfg))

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

  if w.articulations.len == 0 and w.scratch.activeIslands.len >= pCfg.minParallelIslands and pool.threadCount() > 1:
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
        accumulateJointSubstepImpulses(w.arena, w.joints)
        if w.articulations.len > 0:
          w.stepArticulationsSubstep(h, velIters)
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
          if w.articulations.len > 0:
            w.stepArticulationsSubstep(h, velIters)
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
          accumulateJointSubstepImpulses(w.arena, w.joints)
          if w.articulations.len > 0:
            w.stepArticulationsSubstep(h, velIters)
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
  if w.articulations.len > 0:
    h.updateUint64(uint64(w.articulations.len))
    for i in 0 ..< w.articulations.len:
      hashArticulation(h, w.articulations[i])
  h.finish()
