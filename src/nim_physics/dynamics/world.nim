## High-Level Deterministic 3D Rigid-Body Physics World parameterized over `T: SomeFloat`.
##
## Integrates:
## - Layer 0 Math & Layer 1 Rotational Dynamics (implicit gyroscopic Euler / splitting)
## - Layer 2 Dynamic AABB Tree Broadphase, Narrowphase (Analytic + GJK/EPA), Queries & CCD
## - Layer 3 BodyArena, ContactCache, Islands, Graph Coloring, Sleeping, Joints & TGS_Soft Solver
## - Deterministic Multi-Threaded Island & Narrowphase Execution via ForkJoinPool

import std/math
import ../math/[scalar, vec3, mat3, quat, transform, aabb, simd4, inertia]
import ../rotation_dynamics
import ../determinism
import ../collision/[shapes, broadphase, manifold, gjk_epa, analytic, queries, static_bvh, heightfield, tri_narrowphase, compound, compound_narrowphase, rotational_ccd]
import ../parallel/pool
import ../numerical_validation
import std/atomics
export numerical_validation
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
import ./vehicle
import ./tracked
export tracked
import cg/universal_aerodynamics3d_nim/src/aerodynamics3d_lib as vehicleAero
import ./variable_mass
export variable_mass
import ./tendon
export tendon
import ./hydraulic
export hydraulic
import ../flex/flex_body
export flex_body
import ../flight/[f16_data, flight_state]
export f16_data, flight_state
from cg/universal_fluid_power_nim/src/fluid_power_lib as fp import nil
import ../soft/cosserat_rod
import ../soft/mls_mpm
import ../granular/dem
import ../fluid/eulerian_grid
import cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib as fsMarine
# Slice 68: cgSolveOp resolves these via mixin at the outermost instantiation scope, so modules that
# import world (but not eulerian_grid) must still see the coupled operator hooks.
export eulerian_grid.applyExtra, eulerian_grid.constantNullSpace
import ../fields/electromagnetics
import ../fields/aerodynamics
import ../fields/orbital
import ../fields/marine
import ../fields/mooring
import ../fields/propulsion
import ../fracture/brittle_fracture
import cg/universal_pair_events_nim/src/pair_events_lib
import std/options
import ../collision/pressure_field
import ./hydroelastic
import ./thermal
import ../fluid/cfd_dem
export cfd_dem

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

  ContactEvent*[T: SomeFloat] = object
    bodyA*, bodyB*: BodyHandle
    normal*: Vec3[T]            ## Unit normal pointing bodyA -> bodyB (canonical packBodyHandle(A) <= packBodyHandle(B))
    point*: Vec3[T]             ## Impulse-weighted (or deepest) world contact point
    maxPenetration*: T
    totalNormalImpulse*: T
    pointCount*: uint8
    isSensor*: bool

  ContactHitEvent*[T: SomeFloat] = object
    bodyA*, bodyB*: BodyHandle
    normal*: Vec3[T]            ## Unit normal pointing bodyA -> bodyB
    point*: Vec3[T]
    approachSpeed*: T           ## Pre-solve closing speed >= w.cfg.hitEventThreshold
    totalNormalImpulse*: T

  ContactEventBuffers*[T: SomeFloat] = object
    beginEvents*: seq[ContactEvent[T]]
    persistEvents*: seq[ContactEvent[T]]
    endEvents*: seq[ContactEvent[T]]
    hitEvents*: seq[ContactHitEvent[T]]

  QueryFilter* = object
    layerMask*: uint32          ## Bitmask tested against body.collisionLayer (default: 0xFFFF_FFFF'u32)
    ignoreBody*: BodyHandle     ## Optional body handle to exclude (default: InvalidBodyHandle)
    includeSensors*: bool       ## Whether to include isSensor=true bodies (default: true)

  OverlapHit* = object
    body*: BodyHandle
    subShapeIdx*: int32         ## -1 for non-compound; child index for ckCompound

  SensorContact*[T: SomeFloat] = object
    bodyA*, bodyB*: int32
    normal*: Vec3[T]
    point*: Vec3[T]
    maxPenetration*: T
    pointCount*: uint8

  ContactPairPayload*[T: SomeFloat] = object
    normal*: Vec3[T]
    point*: Vec3[T]
    maxPenetration*: T
    totalNormalImpulse*: T
    approachSpeed*: T
    weightSum*: T
    pointCount*: uint8
    isSensor*: bool

  ParallelWorldConfig* = object
    minParallelPairs*: int
    narrowphaseChunk*: int
    minParallelIslands*: int
    minIntraIslandContacts*: int
    minColorBucketParallel*: int  ## Retained for API compatibility (Slice 55 removed the legacy per-color parallel restitution dispatch)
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

  CcdHit*[T: SomeFloat] = object
    toi*: T
    bodyA*, bodyB*: int32
    subA*, subB*: int32
    normal*: Vec3[T]   ## Unit normal pointing A -> B
    pointA*, pointB*: Vec3[T]
    overlapping*: bool ## start-of-interval overlap hit (evalOverlappingCcdHit); its normal is a separation guess

  WorldScratch*[T: SomeFloat] = object
    pairs*: seq[BodyPair]
    bvhStack*: seq[int32]
    contacts*: seq[SolverContact[T]]
    sensorContacts*: seq[SensorContact[T]]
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
    islandTendons*: seq[seq[int32]]
    activeIslands*: seq[int32]
    islandWork*: seq[int32]
    simdScratch*: ColoredSimdScratch[T]
    artContacts*: seq[ArtContact[T]]
    artLimits*: seq[ArtLimitRow[T]]
    artBvhIds*: seq[int32]
    artBvhStack*: seq[int32]
    artDdq*: seq[T]
    ccdTriggered*: seq[int32]
    ccdFastDyn*: seq[int32]
    ccdSweptAabbs*: seq[Aabb[T]]
    ccdBodyToi*: seq[T]
    ccdBodyClamped*: seq[uint8]
    ccdBvhIds*: seq[int32]
    ccdPairs*: seq[BodyPair]
    ccdHits*: seq[CcdHit[T]]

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
    windRegistry: seq[WindRegistryEntry[T]]  ## Slice 63: named wind callbacks (process config, never serialized)
    cosseratRods*: seq[CosseratRod3D[T]]
    mpmSystems*: seq[MlsMpmSystem[T]]
    granularSystems*: seq[GranularSystem[T]]
    eulerianFluids*: seq[EulerianFluid[T]]  ## Slice 66: MAC-grid fluids (rigid bodies are one-way kinematic solids)
    emSystem*: EmSystem[T]
    aeroSystem*: AeroSystem[T]
    vehicleSystem*: VehicleSystem[T]
    trackedSystem*: TrackedSystem[T]
    orbitalSystem*: OrbitalSystem[T]
    marineSystem*: MarineSystem[T]
    mooringSystem*: MooringSystem[T]
    propulsionSystem*: PropulsionSystem[T]
    fractureSystem*: BrittleFractureSystem[T]
    variableMassSystem*: VariableMassSystem[T]  ## Slice 72: variable-mass compound bodies (engines, tanks, slosh)
    tendonSystem: TendonSystem[T]  ## Slice 74: tendons, pulleys, winches and muscles
    flex: FlexSystem[T]  ## Slice 88: floating-frame reduced beams
    flight: FlightSystem[T]  ## DF-1: six-degree-of-freedom aircraft
    hydraulics: HydraulicSystem[T]  ## Slice 86: valve-driven hydraulic cylinders
    hydro*: HydroSystem[T]  ## Slice 76: hydroelastic (pressure-field) materials, patches and soft rows
    thermal*: ThermalSystem[T]  ## Slice 78: thermal rigid bodies (lumped temperatures, heat ledger)
    cfdDemLinks*: seq[int32]  ## Slice 80: CfdDemHandle -> fluid index holding the coupling
    pairEventTracker*: PairEventTracker[ContactPairPayload[T]]
    lastContactEvents*: ContactEventBuffers[T]
    lastActiveContacts*: seq[ContactEvent[T]]
    pairFrictionOverride*: proc(ia, ib: int32; muA, muB: T; userPtr: pointer): T {.nimcall, gcsafe.}
    pairFrictionUserPtr*: pointer
    numerical: NumericalState[T]

func defaultParallelWorldConfig*(): ParallelWorldConfig {.inline.} =
  ParallelWorldConfig(
    minParallelPairs: 128,
    narrowphaseChunk: 16,
    minParallelIslands: 2,
    minIntraIslandContacts: 128,
    minColorBucketParallel: 32,
    minParallelBroadphaseLeaves: 128,
    substepBarrierSpinIters: -1,
  )


# Slice 74 lifecycle hooks; implementations are included later in world_tendon.nim.
proc tdDestroyBody[T](w: var PhysicsWorld[T]; h: BodyHandle)
proc tdRemoveJoint[T](w: var PhysicsWorld[T]; h: JointHandle)
proc tdTeleport[T](w: var PhysicsWorld[T]; h: BodyHandle)
proc tdKinematicChanged[T](w: var PhysicsWorld[T]; h: BodyHandle)
proc reserveTendonScratch[T: SomeFloat](w: var PhysicsWorld[T])
proc tdFinishFrame[T](w: var PhysicsWorld[T]; dt: T)
func tdIslandDriven[T](w: PhysicsWorld[T]; isl: int): bool
# Slice 78 thermal hooks; implementations in world_thermal.nim.
proc beginFlexSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc stepFlexSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc finishFlexFrame[T: SomeFloat](w: var PhysicsWorld[T])
proc fxDestroyBody[T](w: var PhysicsWorld[T]; h: BodyHandle)
proc fxKinematicChanged[T](w: var PhysicsWorld[T]; h: BodyHandle)
proc hashFlex[T](hs: var StateHasher; w: PhysicsWorld[T])
func hasActivePostSolveSubsystems[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.}
func flightDiagnostic[T: SomeFloat](w: PhysicsWorld[T]; phase: NumericalPhase): NumericalDiagnostic
func flFiniteDiagnostic[T: SomeFloat](w: PhysicsWorld[T]; phase: NumericalPhase): NumericalDiagnostic
proc beginFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T; kernel: FlightKernel)
proc stepFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc endFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc finishFlightFrame[T: SomeFloat](w: var PhysicsWorld[T])
proc commitFlightFrame[T: SomeFloat](w: var PhysicsWorld[T])
proc flightDestroyBody[T](w: var PhysicsWorld[T]; h: BodyHandle)
proc hashFlight[T](hs: var StateHasher; w: PhysicsWorld[T])
proc flCollectContacts[T: SomeFloat](w: var PhysicsWorld[T])
proc thermalPreStep[T: SomeFloat](w: var PhysicsWorld[T])
proc thermalPostStep[T: SomeFloat](w: var PhysicsWorld[T]; dt: T)
func tdInvalidGeometry[T](w: PhysicsWorld[T]): NumericalDiagnostic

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
  w.scratch.sensorContacts = newSeqOfCap[SensorContact[T]](cCap)
  w.pairEventTracker.reserve(cCap)
  if w.lastContactEvents.beginEvents.len == 0:
    w.lastContactEvents.beginEvents = newSeqOfCap[ContactEvent[T]](cCap)
  if w.lastContactEvents.persistEvents.len == 0:
    w.lastContactEvents.persistEvents = newSeqOfCap[ContactEvent[T]](cCap)
  if w.lastContactEvents.endEvents.len == 0:
    w.lastContactEvents.endEvents = newSeqOfCap[ContactEvent[T]](cCap)
  if w.lastContactEvents.hitEvents.len == 0:
    w.lastContactEvents.hitEvents = newSeqOfCap[ContactHitEvent[T]](cCap)
  if w.lastActiveContacts.len == 0:
    w.lastActiveContacts = newSeqOfCap[ContactEvent[T]](cCap)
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

  w.scratch.ccdTriggered = newSeqOfCap[int32](bCap)
  w.scratch.ccdFastDyn = newSeqOfCap[int32](bCap)
  w.scratch.ccdSweptAabbs = newSeqOfCap[Aabb[T]](bCap)
  w.scratch.ccdBodyToi = newSeqOfCap[T](bCap)
  w.scratch.ccdBodyClamped = newSeqOfCap[uint8](bCap)
  w.scratch.ccdBvhIds = newSeqOfCap[int32](bCap)
  w.scratch.ccdPairs = newSeqOfCap[BodyPair](pCap)
  w.scratch.ccdHits = newSeqOfCap[CcdHit[T]](pCap)
  if w.tendonSystem.slots.len > 0:
    w.tendonSystem.baseEdgeCapacity = cCap
    w.tendonSystem.edgeCapacity = cCap
    var tendonCap = islCap
    if w.scratch.islandTendons.len < tendonCap:
      w.scratch.islandTendons.setLen(tendonCap)
    w.reserveTendonScratch()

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
    cosseratRods: @[],
    mpmSystems: @[],
    granularSystems: @[],
    eulerianFluids: @[],
    emSystem: initEmSystem[T](),
    aeroSystem: initAeroSystem[T](),
    vehicleSystem: initVehicleSystem[T](),
    orbitalSystem: initOrbitalSystem[T](),
    marineSystem: initMarineSystem[T](),
    mooringSystem: initMooringSystem[T](),
    propulsionSystem: PropulsionSystem[T](),
    fractureSystem: initBrittleFractureSystem[T](),
    pairEventTracker: initPairEventTracker[ContactPairPayload[T]](initialBodyCap * 4),
  )
  result.reserveScratch(initialBodyCap, initialBodyCap * 4, initialBodyCap * 4)
  result.thermal = initThermalSystem[T]()

func artGenCounterOf*[T: SomeFloat](w: PhysicsWorld[T]): uint32 {.inline.} =
  ## Slice 63 snapshot support: the next articulation generation counter.
  w.artGenCounter

proc setArtGenCounter*[T: SomeFloat](w: var PhysicsWorld[T]; v: uint32) {.inline.} =
  ## Slice 63 snapshot support: restores the articulation generation counter.
  w.artGenCounter = v

# --- Slice 63: named wind registry (Option R, Note 249 §3) ---

proc registerWind*[T: SomeFloat](w: var PhysicsWorld[T]; name: string; fn: AeroWindFn[T]): uint32 =
  ## Registers a named wind callback under fnv1a32(name) and returns the id.
  ## Raises ValueError on an empty name, a nil fn, an id of 0, or an FNV-1a-32
  ## collision with a different name. Re-registering the same name replaces the
  ## callback and rebinds the active wind if it uses that id.
  if name.len == 0:
    raise newException(ValueError, "registerWind: empty wind name")
  if fn.isNil:
    raise newException(ValueError, "registerWind: nil wind callback")
  let id = fnv1a32(name)
  if id == 0'u32:
    raise newException(ValueError, "registerWind: wind name hashes to the reserved id 0")
  for e in w.windRegistry.mitems:
    if e.id == id:
      if e.name != name:
        raise newException(ValueError, "registerWind: FNV-1a-32 collision between '" & e.name & "' and '" & name & "'")
      e.fn = fn
      if w.aeroSystem.windId == id:
        w.aeroSystem.wind = fn
      return id
  w.windRegistry.add(WindRegistryEntry[T](id: id, name: name, fn: fn))
  id

func lookupWind*[T: SomeFloat](w: PhysicsWorld[T]; id: uint32): AeroWindFn[T] {.inline.} =
  ## Slice 63 snapshot support: the registered callback for id, or nil.
  if id == 0'u32: return nil
  for e in w.windRegistry:
    if e.id == id: return e.fn
  nil

proc setWindByName*[T: SomeFloat](w: var PhysicsWorld[T]; name: string; ctx: pointer = nil) =
  ## Activates the registered wind 'name' (snapshot-safe). Raises KeyError if unregistered.
  let id = fnv1a32(name)
  for e in w.windRegistry:
    if e.id == id and e.name == name:
      w.aeroSystem.wind = e.fn
      w.aeroSystem.windCtx = ctx
      w.aeroSystem.windId = id
      return
  raise newException(KeyError, "setWindByName: wind '" & name & "' is not registered")

proc clearWind*[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Removes the active wind (callback, ctx and name id).
  w.aeroSystem.wind = nil
  w.aeroSystem.windCtx = nil
  w.aeroSystem.windId = 0'u32

func sleepTrackersView*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[SleepTracker[T]] {.inline.} =
  ## Read-only view of the per-body sleep trackers (Slice 53 snapshot support).
  w.sleepTrackers

proc sleepTrackersMut*[T: SomeFloat](w: var PhysicsWorld[T]): var seq[SleepTracker[T]] {.inline.} =
  ## Mutable view of the per-body sleep trackers (Slice 53 snapshot support).
  w.sleepTrackers

proc bodyCount*[T: SomeFloat](w: PhysicsWorld[T]): int {.inline.} =
  w.arena.len

func computeBodyAabb*[T: SomeFloat](w: PhysicsWorld[T]; denseIdx: int): Aabb[T] {.inline, gcsafe.} =
  let sim = unsafeAddr w.arena.sims[denseIdx]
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

include ./world_numerical

proc requireApi[T: SomeFloat; X](w: var PhysicsWorld[T]; sub: NumericalSubsystem; idx: int;
                                  field: static string; x: X; fault = nfNonFinite) {.inline.} =
  if w.numerical.cfg.policy != npLegacyOff and hasNonFinite(x):
    var d = numericalDiagnostic(fault, npApi, sub, idx, cstring(field))
    if fault == nfNonFinite:
      discard locateNonFinite(x, d)
    else:
      discard locateNonFinite(x, d)
    if sub == nsBody and idx >= 0 and idx < w.arena.sims.len:
      d.handle = packBodyHandle(w.arena.sims[idx].handle)
    w.apiFault(d)

func bodyDefDiagnostic[T: SomeFloat](def: BodyDef[T]): NumericalDiagnostic =
  for k, v in fieldPairs(def):
    if hasNonFinite(v):
      result = numericalDiagnostic(nfNonFinite, npApi, nsBody, -1, cstring(k))
      discard locateNonFinite(v, result)
      return result
  if def.kind == btDynamic and def.mass > T(0):
    let inv = T(1) / def.mass
    if not isFiniteBits(inv):
      return numericalDiagnostic(nfOutOfRange, npApi, nsBody, -1, cstring("mass"))
    let inertia = computeBodyInvInertia(def.shape, def.mass)
    if hasNonFinite(inertia):
      result = numericalDiagnostic(nfOutOfRange, npApi, nsBody, -1, cstring("shape"))
      discard locateNonFinite(inertia, result)
      return result

proc requireBodyDef[T: SomeFloat](w: var PhysicsWorld[T]; def: BodyDef[T]) =
  if w.numerical.cfg.policy != npLegacyOff:
    let d = bodyDefDiagnostic(def)
    if not d.isOk: w.apiFault(d)

proc requireCompound[T: SomeFloat](w: var PhysicsWorld[T]; built: CompoundBuildResult[T]; idx: int) =
  if w.numerical.cfg.policy != npLegacyOff:
    for j in 0 ..< built.compound.children.len:
      template ch: untyped = built.compound.children[j]
      var d = numericalDiagnostic(nfNonFinite, npApi, nsCompound, idx, cstring("children"), j)
      if hasNonFinite(ch.shape):
        discard locateNonFinite(ch.shape, d)
        w.apiFault(d)
      elif hasNonFinite(ch.localXf):
        discard locateNonFinite(ch.localXf, d)
        w.apiFault(d)
    w.requireApi(nsCompound, idx, "massProps", built.massProps)

proc createBodyCore[T: SomeFloat](w: var PhysicsWorld[T]; def: BodyDef[T]): BodyHandle =
  result = w.arena.createBody(def)
  let dIdx = int(w.arena.denseIndex(result))
  let ab = w.computeBodyAabb(dIdx)
  w.arena.metas[dIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.add(SleepTracker[T]()) 

proc createBody*[T: SomeFloat](w: var PhysicsWorld[T]; def: BodyDef[T]): BodyHandle =
  w.requireBodyDef(def)
  w.createBodyCore(def)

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
  w.requireApi(nsStaticMesh, w.staticMeshes.len, "verts", mesh.verts)
  w.requireApi(nsStaticMesh, w.staticMeshes.len, "pos", pos)
  w.requireApi(nsStaticMesh, w.staticMeshes.len, "rot", rot)
  w.requireApi(nsStaticMesh, w.staticMeshes.len, "friction", friction)
  w.requireApi(nsStaticMesh, w.staticMeshes.len, "restitution", restitution)
  w.requireBodyDef(def)
  let wasClean = not geometryNeedsScan(w)
  result = w.arena.createBody(def)
  let meshIdx = int32(w.staticMeshes.len)
  w.staticMeshes.add(mesh)
  let dIdx = int(w.arena.denseIndex(result))
  w.arena.sims[dIdx].colliderKind = ckTriMesh
  w.arena.sims[dIdx].staticColliderIdx = meshIdx
  let ab = w.computeBodyAabb(dIdx)
  w.arena.metas[dIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.add(SleepTracker[T]())
  if wasClean and w.numerical.cfg.policy != npLegacyOff:
    w.numerical.meshCount = w.staticMeshes.len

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
  w.requireApi(nsHeightField, w.heightFields.len, "cellSizeX", hf.cellSizeX)
  w.requireApi(nsHeightField, w.heightFields.len, "cellSizeZ", hf.cellSizeZ)
  w.requireApi(nsHeightField, w.heightFields.len, "origin", hf.origin)
  w.requireApi(nsHeightField, w.heightFields.len, "heights", hf.heights)
  w.requireApi(nsHeightField, w.heightFields.len, "pos", pos)
  w.requireApi(nsHeightField, w.heightFields.len, "rot", rot)
  w.requireApi(nsHeightField, w.heightFields.len, "friction", friction)
  w.requireApi(nsHeightField, w.heightFields.len, "restitution", restitution)
  w.requireBodyDef(def)
  let wasClean = not geometryNeedsScan(w)
  result = w.arena.createBody(def)
  let hfIdx = int32(w.heightFields.len)
  w.heightFields.add(hf)
  let dIdx = int(w.arena.denseIndex(result))
  w.arena.sims[dIdx].colliderKind = ckHeightField
  w.arena.sims[dIdx].staticColliderIdx = hfIdx
  let ab = w.computeBodyAabb(dIdx)
  w.arena.metas[dIdx].proxyId = w.bvh.insert(int32(dIdx), ab)
  w.sleepTrackers.add(SleepTracker[T]())
  if wasClean and w.numerical.cfg.policy != npLegacyOff:
    w.numerical.heightFieldCount = w.heightFields.len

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
  w.requireApi(nsCompound, w.compounds.len, "authoringPos", authoringPos)
  w.requireApi(nsCompound, w.compounds.len, "authoringRot", authoringRot)
  w.requireCompound(built, w.compounds.len)
  w.requireApi(nsCompound, w.compounds.len, "linVel", linVel)
  w.requireApi(nsCompound, w.compounds.len, "angVel", angVel)
  w.requireApi(nsCompound, w.compounds.len, "friction", friction)
  w.requireApi(nsCompound, w.compounds.len, "restitution", restitution)
  w.requireApi(nsCompound, w.compounds.len, "linDamping", linDamping)
  w.requireApi(nsCompound, w.compounds.len, "angDamping", angDamping)
  w.requireApi(nsCompound, w.compounds.len, "gravityScale", gravityScale)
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
  w.requireBodyDef(def)
  let wasClean = not geometryNeedsScan(w)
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
  if wasClean and w.numerical.cfg.policy != npLegacyOff:
    w.numerical.compoundCount = w.compounds.len

proc destroyBody*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle): bool =
  if not w.arena.isAlive(h):
    return false
  if w.tendonSystem.slots.len > 0:
    w.tdDestroyBody(h)
  if w.flight.liveCount > 0:
    w.flightDestroyBody(h)
  if w.flex.liveCount > 0:
    w.fxDestroyBody(h)
  let hydroIdx = int(h.index)
  if hydroIdx < w.hydro.slots.len and w.hydro.slots[hydroIdx].active and w.hydro.slots[hydroIdx].handle == h:
    w.hydro.slots[hydroIdx].active = false
    dec w.hydro.count
  if hydroIdx < w.thermal.slots.len and w.thermal.slots[hydroIdx].active and w.thermal.slots[hydroIdx].handle == h:
    w.thermal.slots[hydroIdx].active = false
    dec w.thermal.count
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

  # Slice 65 (OQ-S65-3): granular rigid-wall history keys are planes.len + denseIdx.
  for gi in 0 ..< w.granularSystems.len:
    w.granularSystems[gi].remapHistoryForDestroyedBody(dIdx, lastIdx)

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
    w.requireApi(nsBody, dIdx, "force", force)
    let nextValue = w.arena.sims[dIdx].force + force
    w.requireApi(nsBody, dIdx, "force", nextValue, nfOutOfRange)
    w.wakeIslandOf(dIdx)
    w.arena.sims[dIdx].force = nextValue

proc applyImpulse*[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: BodyHandle;
  impulse: Vec3[T];
  worldPoint: Vec3[T];
) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0 and w.arena.sims[dIdx].kind == btDynamic:
    w.requireApi(nsBody, dIdx, "impulse", impulse)
    w.requireApi(nsBody, dIdx, "worldPoint", worldPoint)
    let im = w.arena.states[dIdx].invMass
    let iI = w.arena.sims[dIdx].invInertiaWorld
    let r = worldPoint - w.arena.sims[dIdx].pos
    let nextLin = w.arena.states[dIdx].linVel + impulse * im
    let nextAng = w.arena.states[dIdx].angVel + (iI * cross(r, impulse))
    w.requireApi(nsBody, dIdx, "linVel", nextLin, nfOutOfRange)
    w.requireApi(nsBody, dIdx, "angVel", nextAng, nfOutOfRange)
    w.wakeIslandOf(dIdx)
    w.arena.states[dIdx].linVel = nextLin
    w.arena.states[dIdx].angVel = nextAng

proc applyImpulse*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; impulse: Vec3[T]) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0 and w.arena.sims[dIdx].kind == btDynamic:
    w.requireApi(nsBody, dIdx, "impulse", impulse)
    let nextLin = w.arena.states[dIdx].linVel + impulse * w.arena.states[dIdx].invMass
    w.requireApi(nsBody, dIdx, "linVel", nextLin, nfOutOfRange)
    w.wakeIslandOf(dIdx)
    w.arena.states[dIdx].linVel = nextLin

func defaultQueryFilter*(): QueryFilter {.inline.} =
  QueryFilter(
    layerMask: 0xFFFF_FFFF'u32,
    ignoreBody: InvalidBodyHandle,
    includeSensors: true,
  )

func contactEvents*[T: SomeFloat](w: PhysicsWorld[T]): lent ContactEventBuffers[T] {.inline.} =
  ## Zero-copy view of Begin, Persist, End, and Hit contact events from the last step.
  w.lastContactEvents

func activeContacts*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[ContactEvent[T]] {.inline.} =
  ## Zero-copy view of all currently active contact pairs (including sleeping pairs).
  w.lastActiveContacts

proc createStaticBox*[T: SomeFloat](
  w: var PhysicsWorld[T];
  halfExtents, pos: Vec3[T];
  rot: Quat[T] = identityQuat[T]();
  friction: T = T(0.5);
  restitution: T = T(0);
  userData: uint64 = 0'u64;
  collisionLayer: uint32 = 0xFFFF_FFFF'u32;
  collisionMask: uint32 = 0xFFFF_FFFF'u32;
  isSensor: bool = false;
): BodyHandle =
  var def = defaultBodyDef[T](boxShape(halfExtents), btStatic, pos = pos, rot = rot, mass = T(0))
  def.friction = friction
  def.restitution = restitution
  def.userData = userData
  def.collisionLayer = collisionLayer
  def.collisionMask = collisionMask
  def.isSensor = isSensor
  w.createBody(def)

proc createBoxBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  halfExtents, pos: Vec3[T];
  mass: T = T(1);
  kind: BodyType = btDynamic;
  rot: Quat[T] = identityQuat[T]();
  linVel: Vec3[T] = zeroVec3[T]();
  angVel: Vec3[T] = zeroVec3[T]();
  friction: T = T(0.5);
  restitution: T = T(0);
  userData: uint64 = 0'u64;
  ccdEnabled: bool = false;
  collisionLayer: uint32 = 0xFFFF_FFFF'u32;
  collisionMask: uint32 = 0xFFFF_FFFF'u32;
  isSensor: bool = false;
): BodyHandle =
  var def = defaultBodyDef[T](boxShape(halfExtents), kind, pos = pos, rot = rot, mass = mass)
  def.linVel = linVel
  def.angVel = angVel
  def.friction = friction
  def.restitution = restitution
  def.userData = userData
  def.ccdEnabled = ccdEnabled
  def.collisionLayer = collisionLayer
  def.collisionMask = collisionMask
  def.isSensor = isSensor
  w.createBody(def)

proc createSphereBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  radius: T;
  pos: Vec3[T];
  mass: T = T(1);
  kind: BodyType = btDynamic;
  rot: Quat[T] = identityQuat[T]();
  linVel: Vec3[T] = zeroVec3[T]();
  angVel: Vec3[T] = zeroVec3[T]();
  friction: T = T(0.5);
  restitution: T = T(0);
  userData: uint64 = 0'u64;
  ccdEnabled: bool = false;
  collisionLayer: uint32 = 0xFFFF_FFFF'u32;
  collisionMask: uint32 = 0xFFFF_FFFF'u32;
  isSensor: bool = false;
): BodyHandle =
  var def = defaultBodyDef[T](sphereShape(radius), kind, pos = pos, rot = rot, mass = mass)
  def.linVel = linVel
  def.angVel = angVel
  def.friction = friction
  def.restitution = restitution
  def.userData = userData
  def.ccdEnabled = ccdEnabled
  def.collisionLayer = collisionLayer
  def.collisionMask = collisionMask
  def.isSensor = isSensor
  w.createBody(def)

proc createCapsuleBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  halfHeight, radius: T;
  pos: Vec3[T];
  mass: T = T(1);
  kind: BodyType = btDynamic;
  rot: Quat[T] = identityQuat[T]();
  linVel: Vec3[T] = zeroVec3[T]();
  angVel: Vec3[T] = zeroVec3[T]();
  friction: T = T(0.5);
  restitution: T = T(0);
  userData: uint64 = 0'u64;
  ccdEnabled: bool = false;
  collisionLayer: uint32 = 0xFFFF_FFFF'u32;
  collisionMask: uint32 = 0xFFFF_FFFF'u32;
  isSensor: bool = false;
): BodyHandle =
  var def = defaultBodyDef[T](capsuleShape(halfHeight, radius), kind, pos = pos, rot = rot, mass = mass)
  def.linVel = linVel
  def.angVel = angVel
  def.friction = friction
  def.restitution = restitution
  def.userData = userData
  def.ccdEnabled = ccdEnabled
  def.collisionLayer = collisionLayer
  def.collisionMask = collisionMask
  def.isSensor = isSensor
  w.createBody(def)

func isBodyAlive*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): bool {.inline.} =
  w.arena.isAlive(h)

func bodyPos*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: zeroVec3[T]() else: w.arena.sims[d].pos

func bodyRot*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Quat[T] {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: identityQuat[T]() else: w.arena.sims[d].rot

func bodyTransform*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Transform[T] {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: transform(identityQuat[T](), zeroVec3[T]())
  else: transform(w.arena.sims[d].rot, w.arena.sims[d].pos)

func bodyLinVel*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: zeroVec3[T]() else: w.arena.states[d].linVel

func bodyAngVel*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): Vec3[T] {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: zeroVec3[T]() else: w.arena.states[d].angVel

func bodyType*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): BodyType {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: btStatic else: w.arena.sims[d].kind

func bodyMass*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): T {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0 or w.arena.sims[d].kind != btDynamic or w.arena.sims[d].invMass <= T(0):
    T(0)
  else:
    T(1) / w.arena.sims[d].invMass

func bodyUserData*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): uint64 {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: 0'u64 else: w.arena.metas[d].userData

func isBodySleeping*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): bool {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: false else: w.arena.isSleeping(int(d))

func isBodySensor*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): bool {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: false else: w.arena.sims[d].isSensor

func bodyCollisionFilter*[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): tuple[layer, mask: uint32] {.inline.} =
  let d = w.arena.denseIndex(h)
  if d < 0: (0'u32, 0'u32)
  else: (w.arena.sims[d].collisionLayer, w.arena.sims[d].collisionMask)

proc syncBodyProxyAfterTransform[T: SomeFloat](w: var PhysicsWorld[T]; dIdx: int; disp: Vec3[T]) {.inline.} =
  var ab = w.computeBodyAabb(dIdx)
  if w.arena.sims[dIdx].kind == btDynamic and w.cfg.speculativeMargin > T(0):
    let m = w.cfg.speculativeMargin
    ab.min = ab.min - vec3(m, m, m)
    ab.max = ab.max + vec3(m, m, m)
  if w.arena.metas[dIdx].proxyId != NullProxy:
    discard w.bvh.update(w.arena.metas[dIdx].proxyId, ab, disp)

proc setBodyPos*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; pos: Vec3[T]): bool =
  let d = int(w.arena.denseIndex(h))
  if d < 0: return false
  w.requireApi(nsBody, d, "pos", pos)
  let disp = pos - w.arena.sims[d].pos
  let tendonChanged = w.tendonSystem.slots.len > 0 and w.arena.sims[d].pos != pos
  w.arena.sims[d].pos = pos
  if tendonChanged: w.tdTeleport(h)
  w.syncBodyProxyAfterTransform(d, disp)
  if w.arena.sims[d].kind == btDynamic:
    w.wakeIslandOf(d)
  true

proc setBodyRot*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; rot: Quat[T]): bool =
  let d = int(w.arena.denseIndex(h))
  if d < 0: return false
  w.requireApi(nsBody, d, "rot", rot)
  let tendonRot = normalize(rot)
  let tendonChanged = w.tendonSystem.slots.len > 0 and w.arena.sims[d].rot != tendonRot
  w.arena.sims[d].rot = normalize(rot)
  if tendonChanged: w.tdTeleport(h)
  w.arena.sims[d].updateWorldInertia()
  w.syncBodyProxyAfterTransform(d, zeroVec3[T]())
  if w.arena.sims[d].kind == btDynamic:
    w.wakeIslandOf(d)
  true

proc setBodyTransform*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; pos: Vec3[T]; rot: Quat[T]): bool =
  let d = int(w.arena.denseIndex(h))
  if d < 0: return false
  w.requireApi(nsBody, d, "pos", pos)
  w.requireApi(nsBody, d, "rot", rot)
  let disp = pos - w.arena.sims[d].pos
  let tendonChanged = w.tendonSystem.slots.len > 0 and
    (w.arena.sims[d].pos != pos or w.arena.sims[d].rot != normalize(rot))
  w.arena.sims[d].pos = pos
  w.arena.sims[d].rot = normalize(rot)
  if tendonChanged: w.tdTeleport(h)
  w.arena.sims[d].updateWorldInertia()
  w.syncBodyProxyAfterTransform(d, disp)
  if w.arena.sims[d].kind == btDynamic:
    w.wakeIslandOf(d)
  true

proc setBodyLinVel*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; vel: Vec3[T]): bool =
  let d = int(w.arena.denseIndex(h))
  if d < 0: return false
  w.requireApi(nsBody, d, "linVel", vel)
  let tendonChanged = w.tendonSystem.slots.len > 0 and w.arena.sims[d].kind == btKinematic and
    w.arena.states[d].linVel != vel
  if w.flex.liveCount > 0: w.fxKinematicChanged(h)
  w.arena.states[d].linVel = vel
  if tendonChanged: w.tdKinematicChanged(h)
  if w.arena.sims[d].kind == btDynamic and lengthSq(vel) > T(0):
    w.wakeIslandOf(d)
  true

proc setBodyAngVel*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; vel: Vec3[T]): bool =
  let d = int(w.arena.denseIndex(h))
  if d < 0: return false
  w.requireApi(nsBody, d, "angVel", vel)
  let tendonChanged = w.tendonSystem.slots.len > 0 and w.arena.sims[d].kind == btKinematic and
    w.arena.states[d].angVel != vel
  if w.flex.liveCount > 0: w.fxKinematicChanged(h)
  w.arena.states[d].angVel = vel
  if tendonChanged: w.tdKinematicChanged(h)
  if w.arena.sims[d].kind == btDynamic and lengthSq(vel) > T(0):
    w.wakeIslandOf(d)
  true

proc setBodyUserData*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; userData: uint64): bool =
  let d = int(w.arena.denseIndex(h))
  if d < 0: return false
  w.arena.metas[d].userData = userData
  true

proc setBodyCollisionFilter*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; layer, mask: uint32): bool =
  let d = int(w.arena.denseIndex(h))
  if d < 0: return false
  w.arena.sims[d].collisionLayer = layer
  w.arena.sims[d].collisionMask = mask
  if w.arena.sims[d].kind == btDynamic:
    w.wakeIslandOf(d)
  true

proc applyTorque*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; torque: Vec3[T]) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0 and w.arena.sims[dIdx].kind == btDynamic:
    w.requireApi(nsBody, dIdx, "torque", torque)
    let nextValue = w.arena.sims[dIdx].torque + torque
    w.requireApi(nsBody, dIdx, "torque", nextValue, nfOutOfRange)
    w.wakeIslandOf(dIdx)
    w.arena.sims[dIdx].torque = nextValue

proc applyAngularImpulse*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle; angImpulse: Vec3[T]) =
  let dIdx = int(w.arena.denseIndex(h))
  if dIdx >= 0 and w.arena.sims[dIdx].kind == btDynamic:
    w.requireApi(nsBody, dIdx, "angImpulse", angImpulse)
    let nextValue = w.arena.states[dIdx].angVel + (w.arena.sims[dIdx].invInertiaWorld * angImpulse)
    w.requireApi(nsBody, dIdx, "angImpulse", nextValue, nfOutOfRange)
    w.wakeIslandOf(dIdx)
    w.arena.states[dIdx].angVel = nextValue


proc addJoint*[T: SomeFloat](w: var PhysicsWorld[T]; def: JointDef[T]): JointHandle =
  w.requireApi(nsJoint, -1, "def", def)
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
  if w.tendonSystem.slots.len > 0:
    w.tdRemoveJoint(h)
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
  w.requireApi(nsJoint, idx, "speed", speed)
  w.requireApi(nsJoint, idx, "maxEffort", maxEffort)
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
  w.requireApi(nsJoint, idx, "target", target)
  w.requireApi(nsJoint, idx, "maxEffort", maxEffort)
  w.requireApi(nsJoint, idx, "hertz", hertz)
  w.requireApi(nsJoint, idx, "dampingRatio", dampingRatio)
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
  w.requireApi(nsJoint, idx, "lower", lower)
  w.requireApi(nsJoint, idx, "upper", upper)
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
  w.requireApi(nsJoint, idx, "breakForce", breakForce)
  w.requireApi(nsJoint, idx, "breakTorque", breakTorque)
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
  # Sphere-box: exact analytic speculative contact. The GJK witness-difference normal
  # below tilts by up to ~2e-3 rad in float32 at sub-millimetre gaps, which put a
  # spurious lever arm on frictionless sphere impacts (S81-2 f32: |dOmega| 1.3-2.5 rad/s).
  if sA.kind == skSphere and sB.kind == skBox:
    result = collideSphereBox(sA.radius, xfA, sB.halfExtents, xfB, specMargin)
    return
  if sA.kind == skBox and sB.kind == skSphere:
    result = collideSphereBox(sB.radius, xfB, sA.halfExtents, xfA, specMargin)
    if result.count > 0:
      result.normal = -result.normal
      for i in 0 ..< result.count:
        swap(result.points[i].worldA, result.points[i].worldB)
        swap(result.points[i].localA, result.points[i].localB)
    return
  let origin = xfA.translation
  let xfALoc = transform(xfA.rotation, zeroVec3[T]())
  let xfBLoc = transform(xfB.rotation, xfB.translation - origin)
  let aTol = when sizeof(T) == 4: T(1e-5) else: T(1e-8)
  let gjk = gjkClosestShapes(sA, xfALoc, sB, xfBLoc, absTol = aTol)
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
      var candTris: array[256, int32]
      let mesh = worldPtr[].staticMeshes[int(sim.staticColliderIdx)]
      let nCand = queryAabbInto(mesh, sweptLocal, candTris)
      var localMax = curMax
      let mA = RigidMotion[T](
        pos0: xf.translation, rot0: xf.rotation,
        disp: disp, dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      let mB = RigidMotion[T](
        pos0: xfB.translation, rot0: xfB.rotation,
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      for ci in 0 ..< nCand:
        let tid = int(candTris[ci])
        let tri = mesh.indices[tid]
        let ts = triShape(mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]])
        let r = toiQApca(shape, mA, ts, mB, localMax)
        if r.status == tsHit or r.status == tsOverlapping:
          if r.toi < best.fraction:
            best = WorldSweepHit[T](
              hit: true,
              body: sim.handle,
              subShapeIdx: int32(tid),
              fraction: r.toi,
              point: (r.pointA + r.pointB) * T(0.5),
              normal: -r.normal,
            )
            localMax = r.toi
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
      let mA = RigidMotion[T](
        pos0: xf.translation, rot0: xf.rotation,
        disp: disp, dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      let mB = RigidMotion[T](
        pos0: xfB.translation, rot0: xfB.rotation,
        disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
      )
      if q.valid:
        for cz in q.minCz .. q.maxCz:
          for cx in q.minCx .. q.maxCx:
            for uIdx in 0 .. 1:
              let tri = cellTriangles(hf, cx, cz, uIdx == 1)
              let ts = triShape(tri[0], tri[1], tri[2])
              let r = toiQApca(shape, mA, ts, mB, localMax)
              if r.status == tsHit or r.status == tsOverlapping:
                if r.toi < best.fraction:
                  best = WorldSweepHit[T](
                    hit: true,
                    body: sim.handle,
                    subShapeIdx: -1'i32,
                    fraction: r.toi,
                    point: (r.pointA + r.pointB) * T(0.5),
                    normal: -r.normal,
                  )
                  localMax = r.toi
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

proc sweepShapeRotational*[T: SomeFloat](
  w: PhysicsWorld[T];
  shape: ConvexShape[T];
  motion: RigidMotion[T];
  maxFraction: T = T(1);
  ignoreBody: BodyHandle = InvalidBodyHandle;
): WorldSweepHit[T] =
  ## Rotational swept query of `shape` undergoing `motion` over t in [0, maxFraction]
  ## against all colliders in the world (convex, trimesh, heightfield, compound).
  var best = WorldSweepHit[T](
    hit: false, body: InvalidBodyHandle, subShapeIdx: -1'i32, fraction: maxFraction,
  )
  let scaledMotion = RigidMotion[T](
    pos0: motion.pos0,
    rot0: motion.rot0,
    disp: motion.disp * maxFraction,
    dTheta: motion.dTheta * maxFraction,
    localXf: motion.localXf,
  )
  let sweptW = sweptRotationalAabb(shape, scaledMotion)
  var candIds = newSeqOfCap[int32](32)
  var stack = newSeqOfCap[int32](64)
  w.bvh.queryAabb(sweptW, candIds, stack)

  for uid in candIds:
    let idx = int(uid)
    let sim = w.arena.sims[idx]
    if sim.handle == ignoreBody:
      continue
    let xfB = transform(sim.rot, sim.pos)
    let mB = RigidMotion[T](
      pos0: sim.pos, rot0: sim.rot,
      disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
    )
    case sim.colliderKind
    of ckConvex:
      let r = toiQApca(shape, motion, sim.shape, mB, best.fraction)
      if (r.status == tsHit or r.status == tsOverlapping) and r.toi < best.fraction:
        best = WorldSweepHit[T](
          hit: true, body: sim.handle, subShapeIdx: -1'i32,
          fraction: r.toi, point: (r.pointA + r.pointB) * T(0.5), normal: -r.normal,
        )
    of ckTriMesh:
      let mesh = w.staticMeshes[int(sim.staticColliderIdx)]
      let localSwept = transformed(sweptW, inverse(xfB))
      var candTris: array[256, int32]
      let nCand = queryAabbInto(mesh, localSwept, candTris)
      for ci in 0 ..< nCand:
        let tid = int(candTris[ci])
        let tri = mesh.indices[tid]
        let ts = triShape(mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]])
        let r = toiQApca(shape, motion, ts, mB, best.fraction)
        if (r.status == tsHit or r.status == tsOverlapping) and r.toi < best.fraction:
          best = WorldSweepHit[T](
            hit: true, body: sim.handle, subShapeIdx: int32(tid),
            fraction: r.toi, point: (r.pointA + r.pointB) * T(0.5), normal: -r.normal,
          )
    of ckHeightField:
      let hf = w.heightFields[int(sim.staticColliderIdx)]
      let localSwept = transformed(sweptW, inverse(xfB))
      let q = queryAabbCells(hf, localSwept)
      if q.valid:
        for cz in q.minCz .. q.maxCz:
          for cx in q.minCx .. q.maxCx:
            for uIdx in 0 .. 1:
              let tri = cellTriangles(hf, cx, cz, uIdx == 1)
              let ts = triShape(tri[0], tri[1], tri[2])
              let r = toiQApca(shape, motion, ts, mB, best.fraction)
              if (r.status == tsHit or r.status == tsOverlapping) and r.toi < best.fraction:
                best = WorldSweepHit[T](
                  hit: true, body: sim.handle, subShapeIdx: -1'i32,
                  fraction: r.toi, point: (r.pointA + r.pointB) * T(0.5), normal: -r.normal,
                )
    of ckCompound:
      let cmp = w.compounds[int(sim.staticColliderIdx)]
      let localSwept = transformed(sweptW, inverse(xfB))
      var cands: array[MaxCandidateChildren, int32]
      let nCand = queryCompoundAabbInto(cmp, localSwept, cands)
      for ci in 0 ..< nCand:
        let cid = int(cands[ci])
        let mChild = RigidMotion[T](
          pos0: sim.pos, rot0: sim.rot,
          disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: cmp.children[cid].localXf,
        )
        let r = toiQApca(shape, motion, cmp.children[cid].shape, mChild, best.fraction)
        if (r.status == tsHit or r.status == tsOverlapping) and r.toi < best.fraction:
          best = WorldSweepHit[T](
            hit: true, body: sim.handle, subShapeIdx: int32(cid),
            fraction: r.toi, point: (r.pointA + r.pointB) * T(0.5), normal: -r.normal,
          )
  best

# --- Shared Single-Body Helpers (Guarantee Bitwise Equality Across Serial & Parallel) ---


func overlapHitLess(a, b: OverlapHit): bool {.inline.} =
  if a.body.index != b.body.index:
    return a.body.index < b.body.index
  if a.body.gen != b.body.gen:
    return a.body.gen < b.body.gen
  a.subShapeIdx < b.subShapeIdx

func siftDownOverlapHit(arr: var openArray[OverlapHit]; startIdx, endIdx: int) {.inline.} =
  var root = startIdx
  while true:
    let left = root * 2 + 1
    if left > endIdx:
      break
    var largest = root
    if overlapHitLess(arr[largest], arr[left]):
      largest = left
    let right = left + 1
    if right <= endIdx and overlapHitLess(arr[largest], arr[right]):
      largest = right
    if largest == root:
      break
    swap(arr[root], arr[largest])
    root = largest

func sortOverlapHitsInPlace(arr: var openArray[OverlapHit]) =
  let n = arr.len
  if n <= 1:
    return
  if n <= 32:
    for i in 1 ..< n:
      let item = arr[i]
      var j = i - 1
      while j >= 0 and overlapHitLess(item, arr[j]):
        arr[j + 1] = arr[j]
        dec j
      arr[j + 1] = item
  else:
    var start = (n - 2) div 2
    while start >= 0:
      siftDownOverlapHit(arr, start, n - 1)
      dec start
    var endIdx = n - 1
    while endIdx > 0:
      swap(arr[endIdx], arr[0])
      dec endIdx
      siftDownOverlapHit(arr, 0, endIdx)

func passesQueryFilter[T: SomeFloat](
  w: PhysicsWorld[T];
  dIdx: int;
  filter: QueryFilter;
): bool {.inline.} =
  let h = w.arena.sims[dIdx].handle
  if filter.ignoreBody.isValid and h == filter.ignoreBody:
    return false
  if not filter.includeSensors and w.arena.sims[dIdx].isSensor:
    return false
  if (w.arena.sims[dIdx].collisionLayer and filter.layerMask) == 0'u32:
    return false
  true

proc overlapAabbInto*[T: SomeFloat](
  w: PhysicsWorld[T];
  queryBounds: Aabb[T];
  outHits: var seq[OverlapHit];
  filter: QueryFilter = defaultQueryFilter();
) =
  ## Zero-allocation AABB overlap query returning deterministic handle-sorted hits.
  outHits.setLen(0)
  for leafId in w.bvh.queryAabbLeaves(queryBounds):
    let dIdx = int(leafId)
    if dIdx >= 0 and dIdx < w.arena.len and w.passesQueryFilter(dIdx, filter):
      if overlaps(queryBounds, w.computeBodyAabb(dIdx)):
        outHits.add(OverlapHit(body: w.arena.sims[dIdx].handle, subShapeIdx: -1'i32))
  sortOverlapHitsInPlace(outHits)

proc overlapAabb*[T: SomeFloat](
  w: PhysicsWorld[T];
  queryBounds: Aabb[T];
  filter: QueryFilter = defaultQueryFilter();
): seq[OverlapHit] =
  result = @[]
  w.overlapAabbInto(queryBounds, result, filter)

proc pointOverlapsConvex[T: SomeFloat](
  shape: ConvexShape[T];
  xf: Transform[T];
  point: Vec3[T];
  surfaceTol: T;
): bool {.inline.} =
  let lp = transformPoint(inverse(xf), point)
  case shape.kind
  of skSphere:
    let r = shape.radius + surfaceTol
    lengthSq(lp) <= r * r
  of skBox:
    abs(lp.x) <= shape.halfExtents.x + surfaceTol and
    abs(lp.y) <= shape.halfExtents.y + surfaceTol and
    abs(lp.z) <= shape.halfExtents.z + surfaceTol
  of skCapsule:
    let cy = clamp(lp.y, -shape.halfHeight, shape.halfHeight)
    let d = vec3(lp.x, lp.y - cy, lp.z)
    let r = shape.capsuleRadius + surfaceTol
    lengthSq(d) <= r * r
  of skConvexHull:
    let ptShape = sphereShape[T](surfaceTol)
    let res = gjkClosestShapes(ptShape, transform(identityQuat[T](), point), shape, xf)
    res.intersecting or res.distance <= T(0)

proc pointOverlapsHeightField[T: SomeFloat](
  hf: HeightField[T];
  xf: Transform[T];
  point: Vec3[T];
  surfaceTol: T;
): bool {.inline.} =
  let lp = transformPoint(inverse(xf), point)
  let maxX = hf.origin.x + T(hf.nx - 1) * hf.cellSizeX
  let maxZ = hf.origin.z + T(hf.nz - 1) * hf.cellSizeZ
  if lp.x < hf.origin.x or lp.x > maxX or lp.z < hf.origin.z or lp.z > maxZ:
    return false
  let fx = (lp.x - hf.origin.x) * hf.invCellSizeX
  let fz = (lp.z - hf.origin.z) * hf.invCellSizeZ
  let cx = clamp(int32(floor(fx)), 0'i32, hf.nx - 2'i32)
  let cz = clamp(int32(floor(fz)), 0'i32, hf.nz - 2'i32)
  let u = clamp(fx - T(cx), T(0), T(1))
  let v = clamp(fz - T(cz), T(0), T(1))
  let stride = int(hf.nx)
  let h00 = hf.heights[int(cz) * stride + int(cx)]
  let h10 = hf.heights[int(cz) * stride + int(cx + 1'i32)]
  let h01 = hf.heights[int(cz + 1'i32) * stride + int(cx)]
  let h11 = hf.heights[int(cz + 1'i32) * stride + int(cx + 1'i32)]
  let h =
    if u <= v:
      h00 + u * (h11 - h01) + v * (h01 - h00)
    else:
      h00 + u * (h10 - h00) + v * (h11 - h10)
  lp.y <= hf.origin.y + h + surfaceTol and lp.y >= hf.origin.y + hf.minH - surfaceTol

proc pointOverlapsTriMesh[T: SomeFloat](
  mesh: StaticTriMesh[T];
  xf: Transform[T];
  point: Vec3[T];
  surfaceTol: T;
): bool =
  let lp = transformPoint(inverse(xf), point)
  let tolV = vec3(surfaceTol, surfaceTol, surfaceTol)
  let localQ = aabb(lp - tolV, lp + tolV)
  var tris: array[256, int32]
  let nTris = queryAabbInto(mesh, localQ, tris)
  let tolSq = surfaceTol * surfaceTol
  for i in 0 ..< nTris:
    let idx = mesh.indices[int(tris[i])]
    let (cp, _) = closestPointOnTriangle(lp, mesh.verts[idx[0]], mesh.verts[idx[1]], mesh.verts[idx[2]])
    if lengthSq(lp - cp) <= tolSq:
      return true
  false

proc overlapPointInto*[T: SomeFloat](
  w: PhysicsWorld[T];
  point: Vec3[T];
  outHits: var seq[OverlapHit];
  filter: QueryFilter = defaultQueryFilter();
  surfaceTol: T = T(1e-3);
) =
  ## Zero-allocation exact point overlap query across all 4 ColliderKinds.
  outHits.setLen(0)
  let tol = max(T(0), surfaceTol)
  let tolV = vec3(tol, tol, tol)
  let qBounds = aabb(point - tolV, point + tolV)
  for leafId in w.bvh.queryAabbLeaves(qBounds):
    let dIdx = int(leafId)
    if dIdx >= 0 and dIdx < w.arena.len and w.passesQueryFilter(dIdx, filter):
      let sim = w.arena.sims[dIdx]
      let xf = transform(sim.rot, sim.pos)
      case sim.colliderKind
      of ckConvex:
        if pointOverlapsConvex(sim.shape, xf, point, tol):
          outHits.add(OverlapHit(body: sim.handle, subShapeIdx: -1'i32))
      of ckCompound:
        let compIdx = int(sim.staticColliderIdx)
        for ci in 0 ..< w.compounds[compIdx].children.len:
          let cXf = xf * w.compounds[compIdx].children[ci].localXf
          if pointOverlapsConvex(w.compounds[compIdx].children[ci].shape, cXf, point, tol):
            outHits.add(OverlapHit(body: sim.handle, subShapeIdx: int32(ci)))
      of ckTriMesh:
        if pointOverlapsTriMesh(w.staticMeshes[int(sim.staticColliderIdx)], xf, point, tol):
          outHits.add(OverlapHit(body: sim.handle, subShapeIdx: -1'i32))
      of ckHeightField:
        if pointOverlapsHeightField(w.heightFields[int(sim.staticColliderIdx)], xf, point, tol):
          outHits.add(OverlapHit(body: sim.handle, subShapeIdx: -1'i32))
  sortOverlapHitsInPlace(outHits)

proc overlapPoint*[T: SomeFloat](
  w: PhysicsWorld[T];
  point: Vec3[T];
  filter: QueryFilter = defaultQueryFilter();
  surfaceTol: T = T(1e-3);
): seq[OverlapHit] =
  result = @[]
  w.overlapPointInto(point, result, filter, surfaceTol)

proc overlapShapeInto*[T: SomeFloat](
  w: PhysicsWorld[T];
  shape: ConvexShape[T];
  xf: Transform[T];
  outHits: var seq[OverlapHit];
  filter: QueryFilter = defaultQueryFilter();
) =
  ## Zero-allocation exact convex shape overlap query across all 4 ColliderKinds.
  outHits.setLen(0)
  let qBounds = computeAabb(shape, xf)
  for leafId in w.bvh.queryAabbLeaves(qBounds):
    let dIdx = int(leafId)
    if dIdx >= 0 and dIdx < w.arena.len and w.passesQueryFilter(dIdx, filter):
      let sim = w.arena.sims[dIdx]
      let bXf = transform(sim.rot, sim.pos)
      case sim.colliderKind
      of ckConvex:
        let res = gjkClosestShapes(shape, xf, sim.shape, bXf)
        if res.intersecting:
          outHits.add(OverlapHit(body: sim.handle, subShapeIdx: -1'i32))
      of ckCompound:
        let compIdx = int(sim.staticColliderIdx)
        for ci in 0 ..< w.compounds[compIdx].children.len:
          let cXf = bXf * w.compounds[compIdx].children[ci].localXf
          let res = gjkClosestShapes(shape, xf, w.compounds[compIdx].children[ci].shape, cXf)
          if res.intersecting:
            outHits.add(OverlapHit(body: sim.handle, subShapeIdx: int32(ci)))
      of ckTriMesh:
        var ms: array[MaxTerrainManifolds, ContactManifold[T]]
        let nM = collideConvexVsTriMesh(shape, xf, w.staticMeshes[int(sim.staticColliderIdx)], bXf, T(0), ms)
        var hitMesh = false
        for mi in 0 ..< nM:
          for pi in 0 ..< ms[mi].count:
            if ms[mi].points[pi].penetration >= T(0):
              hitMesh = true
              break
          if hitMesh: break
        if hitMesh:
          outHits.add(OverlapHit(body: sim.handle, subShapeIdx: -1'i32))
      of ckHeightField:
        var ms: array[MaxTerrainManifolds, ContactManifold[T]]
        let nM = collideConvexVsHeightField(shape, xf, w.heightFields[int(sim.staticColliderIdx)], bXf, T(0), ms)
        var hitHf = false
        for mi in 0 ..< nM:
          for pi in 0 ..< ms[mi].count:
            if ms[mi].points[pi].penetration >= T(0):
              hitHf = true
              break
          if hitHf: break
        if hitHf:
          outHits.add(OverlapHit(body: sim.handle, subShapeIdx: -1'i32))
  sortOverlapHitsInPlace(outHits)

proc overlapShape*[T: SomeFloat](
  w: PhysicsWorld[T];
  shape: ConvexShape[T];
  xf: Transform[T];
  filter: QueryFilter = defaultQueryFilter();
): seq[OverlapHit] =
  result = @[]
  w.overlapShapeInto(shape, xf, result, filter)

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

func isPairBlockedByJoint[T: SomeFloat](
  w: ptr PhysicsWorld[T];
  ia, ib: int32;
): bool {.inline, gcsafe.} =
  let hA = w[].arena.sims[ia].handle
  let hB = w[].arena.sims[ib].handle
  for ji in 0 ..< w[].joints.len:
    if w[].joints[ji].alive and not w[].joints[ji].def.collideConnected:
      let ja = w[].joints[ji].def.bodyA
      let jb = w[].joints[ji].def.bodyB
      if (ja == hA and jb == hB) or (ja == hB and jb == hA):
        return true
  false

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

  if not layersCollide(
    w[].arena.sims[ia].collisionLayer, w[].arena.sims[ia].collisionMask,
    w[].arena.sims[ib].collisionLayer, w[].arena.sims[ib].collisionMask,
  ):
    return 0

  if isPairBlockedByJoint(w, ia, ib):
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
      if w[].hydro.count > 0:
        # Slice 76: supported hydroelastic pairs keep only the speculative / saturation rigid row.
        if hydroPairMode(w[].hydro, w[].arena, ia, ib) in {hpSphereSphere, hpSphereBox, hpBoxBox}:
          return hydroFilterManifold(w[].hydro, w[].arena, ia, ib, m, outManifolds[0])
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

func ccdHitLess[T: SomeFloat](a, b: CcdHit[T]): bool {.inline.} =
  if a.toi != b.toi: return a.toi < b.toi
  if a.bodyA != b.bodyA: return a.bodyA < b.bodyA
  if a.bodyB != b.bodyB: return a.bodyB < b.bodyB
  if a.subA != b.subA: return a.subA < b.subA
  a.subB < b.subB

proc sortCcdHits[T: SomeFloat](hits: var seq[CcdHit[T]]) =
  ## Zero-allocation deterministic in-place sort by (toi, bodyA, bodyB, subA, subB).
  let n = hits.len
  if n <= 1: return
  if n <= 32:
    for i in 1 ..< n:
      let key = hits[i]
      var j = i - 1
      while j >= 0 and ccdHitLess(key, hits[j]):
        hits[j + 1] = hits[j]
        dec j
      hits[j + 1] = key
    return
  # In-place heapsort for larger hit counts (0 allocations)
  for start in countdown((n div 2) - 1, 0):
    var root = start
    while true:
      let child = root * 2 + 1
      if child >= n: break
      var swapIdx = root
      if ccdHitLess(hits[swapIdx], hits[child]): swapIdx = child
      if child + 1 < n and ccdHitLess(hits[swapIdx], hits[child + 1]): swapIdx = child + 1
      if swapIdx == root: break
      swap(hits[root], hits[swapIdx])
      root = swapIdx
  for endIdx in countdown(n - 1, 1):
    swap(hits[endIdx], hits[0])
    var root = 0
    while true:
      let child = root * 2 + 1
      if child >= endIdx: break
      var swapIdx = root
      if ccdHitLess(hits[swapIdx], hits[child]): swapIdx = child
      if child + 1 < endIdx and ccdHitLess(hits[swapIdx], hits[child + 1]): swapIdx = child + 1
      if swapIdx == root: break
      swap(hits[root], hits[swapIdx])
      root = swapIdx

func makeCcdMotion[T: SomeFloat](
  w: PhysicsWorld[T];
  idx: int;
  tStart, tEnd: T;
  frozen: bool;
  localXf: Transform[T];
): RigidMotion[T] {.inline.} =
  let sim = w.arena.sims[idx]
  let dynAwake = sim.kind == btDynamic and not w.arena.isSleeping(idx)
  if frozen or not dynAwake:
    if dynAwake:
      # Already clamped in Pass 1: state.deltaPos/deltaRotVec hold exact clamped displacement
      let st = w.arena.states[idx]
      let p = sim.pos + st.deltaPos
      let q = if lengthSq(st.deltaRotVec) > T(0): normalize(quatFromRotationVector(st.deltaRotVec) * sim.rot) else: sim.rot
      return RigidMotion[T](pos0: p, rot0: q, disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: localXf)
    return RigidMotion[T](pos0: sim.pos, rot0: sim.rot, disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: localXf)
  let st = w.arena.states[idx]
  var origDisp = st.deltaPos
  var origDTheta = st.deltaRotVec
  if w.scratch.ccdBodyClamped[idx] != 0'u8 and w.scratch.ccdBodyToi[idx] > eps[T]():
    let invT = T(1) / w.scratch.ccdBodyToi[idx]
    origDisp = origDisp * invT
    origDTheta = origDTheta * invT
  let p0 = sim.pos + origDisp * tStart
  let q0 = if tStart > T(0) and lengthSq(origDTheta) > T(0):
    normalize(quatFromRotationVector(origDTheta * tStart) * sim.rot)
  else:
    sim.rot
  let dtFrac = tEnd - tStart
  RigidMotion[T](
    pos0: p0, rot0: q0,
    disp: origDisp * dtFrac,
    dTheta: origDTheta * dtFrac,
    localXf: localXf,
  )

func filterTerrainCcdHit[T: SomeFloat](
  w: PhysicsWorld[T];
  ia, ib: int;
  mA: RigidMotion[T];
  xfB: Transform[T];
  v0, v1, v2: Vec3[T];
  faceNormalLocal: Vec3[T];
  activeMask: uint8;
  r: ToiResult[T];
  outFixedNormalAB: var Vec3[T];
): bool {.inline.} =
  ## Jolt ActiveEdges + approach-velocity terrain seam ghost-hit filter.
  ## Returns true if the hit is a genuine approaching impact; false if ghost seam hit.
  let invXfB = inverse(xfB)
  let localPtB = transformPoint(invXfB, r.pointB)
  let region = classifyPointOnTriangle(localPtB, v0, v1, v2)
  # r.normal points A -> B, so -r.normal points B -> A (out of terrain)
  let localUp = rotate(invXfB.rotation, -r.normal)
  let fixedLocalUp = fixupInternalEdgeNormal(faceNormalLocal, activeMask, localUp, region)
  let fixedWorldUp = rotate(xfB.rotation, fixedLocalUp)
  let nFixedAB = -fixedWorldUp # A -> B

  let p = (r.pointA + r.pointB) * T(0.5)
  let posA = mA.pos0 + mA.disp * r.toi
  let rA = p - posA
  let vA = w.arena.states[ia].linVel + cross(w.arena.states[ia].angVel, rA)
  let rB = p - xfB.translation
  let vB = w.arena.states[ib].linVel + cross(w.arena.states[ib].angVel, rB)
  let vn = dot(vB - vA, nFixedAB)
  if vn >= -T(1e-4):
    return false
  outFixedNormalAB = nFixedAB
  true

proc evalCcdConvexVsTriMesh[T: SomeFloat](
  w: PhysicsWorld[T];
  ia, ib: int;
  subA: int32;
  shapeA: ConvexShape[T];
  mA: RigidMotion[T];
  tStart, tEnd: T;
  bestU: var T;
  outHit: var CcdHit[T];
): bool =
  let simB = w.arena.sims[ib]
  let xfB = transform(simB.rot, simB.pos)
  let mesh = w.staticMeshes[int(simB.staticColliderIdx)]
  let sweptW = sweptRotationalAabb(shapeA, mA)
  let localSwept = transformed(sweptW, inverse(xfB))
  var candTris: array[256, int32]
  let nCand = queryAabbInto(mesh, localSwept, candTris)
  let mB = RigidMotion[T](
    pos0: simB.pos, rot0: simB.rot,
    disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
  )
  var found = false
  for ci in 0 ..< nCand:
    let tid = int(candTris[ci])
    let tri = mesh.indices[tid]
    let v0 = mesh.verts[tri[0]]
    let v1 = mesh.verts[tri[1]]
    let v2 = mesh.verts[tri[2]]
    let ts = triShape(v0, v1, v2)
    let r = toiQApca(shapeA, mA, ts, mB, bestU)
    if r.status == tsHit and r.toi < bestU:
      var fixedN: Vec3[T]
      if filterTerrainCcdHit(w, ia, ib, mA, xfB, v0, v1, v2, mesh.faceNormals[tid], mesh.activeEdges[tid], r, fixedN):
        bestU = r.toi
        let tHit = tStart + r.toi * (tEnd - tStart)
        outHit = CcdHit[T](
          toi: tHit, bodyA: int32(ia), bodyB: int32(ib),
          subA: subA, subB: int32(tid),
          normal: fixedN, pointA: r.pointA, pointB: r.pointB,
        )
        found = true
  found

proc evalCcdConvexVsHeightField[T: SomeFloat](
  w: PhysicsWorld[T];
  ia, ib: int;
  subA: int32;
  shapeA: ConvexShape[T];
  mA: RigidMotion[T];
  tStart, tEnd: T;
  bestU: var T;
  outHit: var CcdHit[T];
): bool =
  let simB = w.arena.sims[ib]
  let xfB = transform(simB.rot, simB.pos)
  let hf = w.heightFields[int(simB.staticColliderIdx)]
  let sweptW = sweptRotationalAabb(shapeA, mA)
  let localSwept = transformed(sweptW, inverse(xfB))
  let q = queryAabbCells(hf, localSwept)
  if not q.valid:
    return false
  let mB = RigidMotion[T](
    pos0: simB.pos, rot0: simB.rot,
    disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T](),
  )
  var found = false
  for cz in q.minCz .. q.maxCz:
    for cx in q.minCx .. q.maxCx:
      for uIdx in 0 .. 1:
        let upper = uIdx == 1
        let tri = cellTriangles(hf, cx, cz, upper)
        let ts = triShape(tri[0], tri[1], tri[2])
        let r = toiQApca(shapeA, mA, ts, mB, bestU)
        if r.status == tsHit and r.toi < bestU:
          let (fn, ok) = tryNormalize(cross(tri[1] - tri[0], tri[2] - tri[0]))
          let faceN = if ok: fn else: vec3(T(0), T(1), T(0))
          let mask = activeEdgeMaskAt(hf, cx, cz, upper)
          var fixedN: Vec3[T]
          if filterTerrainCcdHit(w, ia, ib, mA, xfB, tri[0], tri[1], tri[2], faceN, mask, r, fixedN):
            bestU = r.toi
            let tHit = tStart + r.toi * (tEnd - tStart)
            outHit = CcdHit[T](
              toi: tHit, bodyA: int32(ia), bodyB: int32(ib),
              subA: subA, subB: int32((cz * int(hf.nx) + cx) * 2 + uIdx),
              normal: fixedN, pointA: r.pointA, pointB: r.pointB,
            )
            found = true
  found

proc evalOverlappingCcdHit[T: SomeFloat](
  w: PhysicsWorld[T];
  ia, ib: int32;
  subA, subB: int32;
  shapeA: ConvexShape[T]; mA: RigidMotion[T];
  shapeB: ConvexShape[T]; mB: RigidMotion[T];
  tStart: T;
  frozenA, frozenB: bool;
  outHit: var CcdHit[T];
): bool =
  ## Handles CCD pairs already overlapping or grazing (sep <= 1e-3) at t = tStart.
  ## Computes a reliable contact normal (with -relDisp * 1e-3 grazing backup) and
  ## returns a t = tStart hit only when the pair is actively approaching.
  let a = int(ia)
  let b = int(ib)
  let xfA = evalTransform(mA, T(0))
  let xfB = evalTransform(mB, T(0))
  var m = collideWithSpeculative(shapeA, xfA, shapeB, xfB, T(1e-3))
  var n: Vec3[T]
  var pA, pB: Vec3[T]
  if m.count > 0:
    var bestIdx = 0
    for i in 1 ..< m.count:
      if m.points[i].penetration > m.points[bestIdx].penetration:
        bestIdx = i
    n = m.normal
    pA = m.points[bestIdx].worldA
    pB = m.points[bestIdx].worldB
  else:
    let relDisp = mA.disp - mB.disp
    let (dUnit, ok) = tryNormalize(relDisp)
    if not ok:
      return false
    let xfBack = transform(xfA.rotation, xfA.translation - dUnit * T(1e-3))
    m = collideWithSpeculative(shapeA, xfBack, shapeB, xfB, T(2e-3))
    if m.count > 0:
      n = m.normal
      pA = m.points[0].worldA
      pB = m.points[0].worldB
    else:
      n = dUnit
      pA = xfA.translation
      pB = xfB.translation

  let p = (pA + pB) * T(0.5)
  let dA =
    if frozenA or w.arena.sims[a].kind != btDynamic: zeroVec3[T]()
    else: mA.disp + cross(mA.dTheta, p - mA.pos0)
  let dB =
    if frozenB or w.arena.sims[b].kind != btDynamic: zeroVec3[T]()
    else: mB.disp + cross(mB.dTheta, p - mB.pos0)
  if dot(dB - dA, n) >= T(0):
    return false

  outHit = CcdHit[T](
    toi: tStart,
    bodyA: ia, bodyB: ib,
    subA: subA, subB: subB,
    normal: n, pointA: pA, pointB: pB,
    overlapping: true,
  )
  true

proc evalCcdPair[T: SomeFloat](
  w: PhysicsWorld[T];
  ia, ib: int32;
  tStart, tEnd: T;
  frozenA, frozenB: bool;
  outHit: var CcdHit[T];
): bool =
  let a = int(ia)
  let b = int(ib)
  let ckA = w.arena.sims[a].colliderKind
  let ckB = w.arena.sims[b].colliderKind

  # Normalize terrain-vs-body to body-vs-terrain and flip normal/witnesses back
  if (ckA == ckTriMesh or ckA == ckHeightField) and (ckB == ckConvex or ckB == ckCompound):
    var h: CcdHit[T]
    if evalCcdPair(w, ib, ia, tStart, tEnd, frozenB, frozenA, h):
      outHit = CcdHit[T](
        toi: h.toi, bodyA: ia, bodyB: ib,
        subA: h.subB, subB: h.subA,
        normal: -h.normal, pointA: h.pointB, pointB: h.pointA,
      )
      return true
    return false

  var bestU = T(1) + eps[T]()
  var found = false

  if ckA == ckConvex:
    let shapeA = unsafeAddr w.arena.sims[a].shape
    let mA = makeCcdMotion(w, a, tStart, tEnd, frozenA, identityTransform[T]())
    case ckB
    of ckConvex:
      let shapeB = unsafeAddr w.arena.sims[b].shape
      let mB = makeCcdMotion(w, b, tStart, tEnd, frozenB, identityTransform[T]())
      let r = toiQApca(shapeA[], mA, shapeB[], mB, T(1))
      if r.status == tsHit:
        outHit = CcdHit[T](
          toi: tStart + r.toi * (tEnd - tStart),
          bodyA: ia, bodyB: ib, subA: -1'i32, subB: -1'i32,
          normal: r.normal, pointA: r.pointA, pointB: r.pointB,
        )
        return true
      if r.status == tsOverlapping or
         (r.status == tsSeparated and r.iterations == 1 and
          collideShapes(shapeA[], evalTransform(mA, T(0)), shapeB[], evalTransform(mB, T(0))).count > 0):
        return evalOverlappingCcdHit(w, ia, ib, -1'i32, -1'i32, shapeA[], mA, shapeB[], mB, tStart, frozenA, frozenB, outHit)
      return false
    of ckTriMesh:
      return evalCcdConvexVsTriMesh(w, a, b, -1'i32, shapeA[], mA, tStart, tEnd, bestU, outHit)
    of ckHeightField:
      return evalCcdConvexVsHeightField(w, a, b, -1'i32, shapeA[], mA, tStart, tEnd, bestU, outHit)
    of ckCompound:
      let cmpB = unsafeAddr w.compounds[int(w.arena.sims[b].staticColliderIdx)]
      let bMoving = not frozenB and w.arena.sims[b].kind == btDynamic and not w.arena.isSleeping(b)
      if not bMoving:
        let simB = unsafeAddr w.arena.sims[b]
        let xfB = transform(simB.rot, simB.pos)
        let localSwept = transformed(sweptRotationalAabb(shapeA[], mA), inverse(xfB))
        var cands: array[MaxCandidateChildren, int32]
        let nCand = queryCompoundAabbInto(cmpB[], localSwept, cands)
        for ci in 0 ..< nCand:
          let cid = int(cands[ci])
          let mB = makeCcdMotion(w, b, tStart, tEnd, frozenB, cmpB.children[cid].localXf)
          let r = toiQApca(shapeA[], mA, cmpB.children[cid].shape, mB, min(T(1), bestU))
          if r.status == tsHit and r.toi < bestU:
            bestU = r.toi
            outHit = CcdHit[T](
              toi: tStart + r.toi * (tEnd - tStart),
              bodyA: ia, bodyB: ib, subA: -1'i32, subB: int32(cid),
              normal: r.normal, pointA: r.pointA, pointB: r.pointB,
            )
            found = true
          elif bestU > T(0) and (r.status == tsOverlapping or
               (r.status == tsSeparated and r.iterations == 1 and
                collideShapes(shapeA[], evalTransform(mA, T(0)), cmpB.children[cid].shape, evalTransform(mB, T(0))).count > 0)):
            var ovHit: CcdHit[T]
            if evalOverlappingCcdHit(w, ia, ib, -1'i32, int32(cid), shapeA[], mA, cmpB.children[cid].shape, mB, tStart, frozenA, frozenB, ovHit):
              bestU = T(0)
              outHit = ovHit
              found = true
      else:
        let abA = sweptRotationalAabb(shapeA[], mA)
        for cid in 0 ..< cmpB.children.len:
          let mB = makeCcdMotion(w, b, tStart, tEnd, frozenB, cmpB.children[cid].localXf)
          let abB = sweptRotationalAabb(cmpB.children[cid].shape, mB)
          if not overlaps(abA, abB): continue
          let r = toiQApca(shapeA[], mA, cmpB.children[cid].shape, mB, min(T(1), bestU))
          if r.status == tsHit and r.toi < bestU:
            bestU = r.toi
            outHit = CcdHit[T](
              toi: tStart + r.toi * (tEnd - tStart),
              bodyA: ia, bodyB: ib, subA: -1'i32, subB: int32(cid),
              normal: r.normal, pointA: r.pointA, pointB: r.pointB,
            )
            found = true
      return found

  if ckA == ckCompound:
    let cmpA = w.compounds[int(w.arena.sims[a].staticColliderIdx)]
    for ci in 0 ..< cmpA.children.len:
      let shapeA = cmpA.children[ci].shape
      let mA = makeCcdMotion(w, a, tStart, tEnd, frozenA, cmpA.children[ci].localXf)
      case ckB
      of ckConvex:
        let mB = makeCcdMotion(w, b, tStart, tEnd, frozenB, identityTransform[T]())
        let r = toiQApca(shapeA, mA, w.arena.sims[b].shape, mB, min(T(1), bestU))
        if r.status == tsHit and r.toi < bestU:
          bestU = r.toi
          outHit = CcdHit[T](
            toi: tStart + r.toi * (tEnd - tStart),
            bodyA: ia, bodyB: ib, subA: int32(ci), subB: -1'i32,
            normal: r.normal, pointA: r.pointA, pointB: r.pointB,
          )
          found = true
      of ckTriMesh:
        if evalCcdConvexVsTriMesh(w, a, b, int32(ci), shapeA, mA, tStart, tEnd, bestU, outHit):
          found = true
      of ckHeightField:
        if evalCcdConvexVsHeightField(w, a, b, int32(ci), shapeA, mA, tStart, tEnd, bestU, outHit):
          found = true
      of ckCompound:
        let cmpB = w.compounds[int(w.arena.sims[b].staticColliderIdx)]
        let abA = sweptRotationalAabb(shapeA, mA)
        for cj in 0 ..< cmpB.children.len:
          let mB = makeCcdMotion(w, b, tStart, tEnd, frozenB, cmpB.children[cj].localXf)
          let abB = sweptRotationalAabb(cmpB.children[cj].shape, mB)
          if not overlaps(abA, abB): continue
          let r = toiQApca(shapeA, mA, cmpB.children[cj].shape, mB, min(T(1), bestU))
          if r.status == tsHit and r.toi < bestU:
            bestU = r.toi
            outHit = CcdHit[T](
              toi: tStart + r.toi * (tEnd - tStart),
              bodyA: ia, bodyB: ib, subA: int32(ci), subB: int32(cj),
              normal: r.normal, pointA: r.pointA, pointB: r.pointB,
            )
            found = true
    return found

  false

proc applyCcdImpactImpulse[T: SomeFloat](
  w: var PhysicsWorld[T];
  ia, ib: int;
  normalAB: Vec3[T];
  pointA, pointB: Vec3[T];
) =
  ## Applies exact TOI-pose bilateral rigid-body impact impulse (normal + restitution +
  ## Coulomb friction) using world inverse inertia computed at the TOI orientation.
  let dynA = w.arena.sims[ia].kind == btDynamic
  let dynB = w.arena.sims[ib].kind == btDynamic
  if not dynA and not dynB: return

  let p = (pointA + pointB) * T(0.5)
  let posA = w.arena.sims[ia].pos + (if dynA: w.arena.states[ia].deltaPos else: zeroVec3[T]())
  let posB = w.arena.sims[ib].pos + (if dynB: w.arena.states[ib].deltaPos else: zeroVec3[T]())
  let qA = if dynA and lengthSq(w.arena.states[ia].deltaRotVec) > T(0):
    normalize(quatFromRotationVector(w.arena.states[ia].deltaRotVec) * w.arena.sims[ia].rot)
  else:
    w.arena.sims[ia].rot
  let qB = if dynB and lengthSq(w.arena.states[ib].deltaRotVec) > T(0):
    normalize(quatFromRotationVector(w.arena.states[ib].deltaRotVec) * w.arena.sims[ib].rot)
  else:
    w.arena.sims[ib].rot

  let dA = w.arena.sims[ia].invInertiaBody
  let dB = w.arena.sims[ib].invInertiaBody
  let invIA = if dynA: inertiaWorldInv(diagonalInertia(dA.x, dA.y, dA.z), toMat3(qA)) else: zeroMat3[T]()
  let invIB = if dynB: inertiaWorldInv(diagonalInertia(dB.x, dB.y, dB.z), toMat3(qB)) else: zeroMat3[T]()
  let invMA = if dynA: w.arena.states[ia].invMass else: T(0)
  let invMB = if dynB: w.arena.states[ib].invMass else: T(0)

  let rA = p - posA
  let rB = p - posB
  let vA = w.arena.states[ia].linVel + cross(w.arena.states[ia].angVel, rA)
  let vB = w.arena.states[ib].linVel + cross(w.arena.states[ib].angVel, rB)
  let vRel = vB - vA
  let vn = dot(vRel, normalAB)
  if vn >= T(0): return

  let rnA = cross(rA, normalAB)
  let rnB = cross(rB, normalAB)
  let kN = invMA + invMB +
           dot(normalAB, cross(invIA * rnA, rA)) +
           dot(normalAB, cross(invIB * rnB, rB))
  if kN <= eps[T](): return

  let e = if -vn > w.cfg.restitutionThreshold:
    max(w.arena.sims[ia].restitution, w.arena.sims[ib].restitution)
  else:
    T(0)
  let jn = -(T(1) + e) * vn / kN
  let impN = normalAB * jn

  if dynA:
    w.arena.states[ia].linVel = w.arena.states[ia].linVel - impN * invMA
    w.arena.states[ia].angVel = w.arena.states[ia].angVel - invIA * cross(rA, impN)
  if dynB:
    w.arena.states[ib].linVel = w.arena.states[ib].linVel + impN * invMB
    w.arena.states[ib].angVel = w.arena.states[ib].angVel + invIB * cross(rB, impN)

  let mu = sqrt(max(T(0), w.arena.sims[ia].friction * w.arena.sims[ib].friction))
  if mu > T(0):
    let vA2 = w.arena.states[ia].linVel + cross(w.arena.states[ia].angVel, rA)
    let vB2 = w.arena.states[ib].linVel + cross(w.arena.states[ib].angVel, rB)
    let vRel2 = vB2 - vA2
    let vTan = vRel2 - normalAB * dot(vRel2, normalAB)
    let (tDir, ok) = tryNormalize(vTan)
    if ok:
      let vt = dot(vRel2, tDir)
      let rtA = cross(rA, tDir)
      let rtB = cross(rB, tDir)
      let kT = invMA + invMB +
               dot(tDir, cross(invIA * rtA, rA)) +
               dot(tDir, cross(invIB * rtB, rB))
      if kT > eps[T]():
        let jt = clamp(-vt / kT, -mu * jn, mu * jn)
        let impT = tDir * jt
        if dynA:
          w.arena.states[ia].linVel = w.arena.states[ia].linVel - impT * invMA
          w.arena.states[ia].angVel = w.arena.states[ia].angVel - invIA * cross(rA, impT)
        if dynB:
          w.arena.states[ib].linVel = w.arena.states[ib].linVel + impT * invMB
          w.arena.states[ib].angVel = w.arena.states[ib].angVel + invIB * cross(rB, impT)

proc ccdHitClosingAtStart[T: SomeFloat](
  w: PhysicsWorld[T];
  ia, ib: int;
  normalAB: Vec3[T];
  pointA, pointB: Vec3[T];
): bool =
  ## Whether a time-zero CCD hit must clamp. A t=0 hit means the pair is already within
  ## targetDist, so the discrete contact solver owns it unless the step would carry the
  ## contact point a tunnelling-relevant distance into the partner. Clamp only when the
  ## step's relative displacement at the contact point closes more than a quarter of the
  ## dynamic body's inscribed radius (the CCD trigger itself uses half of it). Displacement,
  ## not velocity: after the discrete solve vn can already be >= 0 while the substeps'
  ## deltaPos still carries a fast body through a thin wall (slice43 CCD-2). Without this, non-closing t=0 hits clamped with
  ## no impulse froze touching stacks while gravity kept adding velocity (S81-1), and in
  ## float32 the ~1e-2 normal noise at 1e-5 m gaps made grazing sliders look "closing"
  ## and stall (S81-3). See Note 326.
  let dynA = w.arena.sims[ia].kind == btDynamic
  let dynB = w.arena.sims[ib].kind == btDynamic
  let p = (pointA + pointB) * T(0.5)
  let rA = p - w.arena.sims[ia].pos
  let rB = p - w.arena.sims[ib].pos
  # A sphere centred on its body origin occupies the same volume whatever its
  # rotation; only its centre translation can carry it into the partner.
  let sphereA = w.arena.sims[ia].colliderKind == ckConvex and w.arena.sims[ia].shape.kind == skSphere
  let sphereB = w.arena.sims[ib].colliderKind == ckConvex and w.arena.sims[ib].shape.kind == skSphere
  var dA = zeroVec3[T]()
  var dB = zeroVec3[T]()
  if dynA:
    dA = w.arena.states[ia].deltaPos
    if not sphereA: dA = dA + cross(w.arena.states[ia].deltaRotVec, rA)
  if dynB:
    dB = w.arena.states[ib].deltaPos
    if not sphereB: dB = dB + cross(w.arena.states[ib].deltaRotVec, rB)
  # Overlapping at the start pose: the Q-APCA witness normal is a degenerate guess there
  # (float32 slice43 CCD-2 saw n = (-0.013, -0.707, -0.707) for a sphere 1e-4 m into a
  # wall), so measure closing along the discrete manifold normal instead.
  var n = normalAB
  if w.arena.sims[ia].colliderKind == ckConvex and w.arena.sims[ib].colliderKind == ckConvex:
    let xfA = transform(w.arena.sims[ia].rot, w.arena.sims[ia].pos)
    let xfB = transform(w.arena.sims[ib].rot, w.arena.sims[ib].pos)
    var m = collideShapes(w.arena.sims[ia].shape, xfA, w.arena.sims[ib].shape, xfB)
    # Separated sphere-box pairs have an exact normal too; the witness-difference
    # normal at a 1e-5 m float32 gap can tilt by ~0.1 rad.
    if m.count == 0 and ((sphereA and w.arena.sims[ib].shape.kind == skBox) or
                         (sphereB and w.arena.sims[ia].shape.kind == skBox)):
      m = collideWithSpeculative(w.arena.sims[ia].shape, xfA, w.arena.sims[ib].shape, xfB, T(1e-3))
    if m.count > 0:
      n = m.normal
  let closing = -dot(dB - dA, n)
  var innerR = T(Inf)
  if dynA and w.arena.sims[ia].colliderKind == ckConvex:
    innerR = min(innerR, innerRadius(w.arena.sims[ia].shape))
  if dynB and w.arena.sims[ib].colliderKind == ckConvex:
    innerR = min(innerR, innerRadius(w.arena.sims[ib].shape))
  let threshold = if innerR < T(Inf): T(0.25) * innerR else: T(0)
  closing > threshold

proc processCcdHits[T: SomeFloat](w: var PhysicsWorld[T]; isPass2: bool = false): bool =
  ## Chronologically clamps dynamic bodies and applies TOI-pose bilateral impact impulses.
  ## Returns true if at least one body was newly clamped (or tightened in Pass 2).
  sortCcdHits(w.scratch.ccdHits)
  var anyClamped = false
  for hi in 0 ..< w.scratch.ccdHits.len:
    let hit = w.scratch.ccdHits[hi]
    let ia = int(hit.bodyA)
    let ib = int(hit.bodyB)
    let dynA = w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    if not isPass2:
      if hit.toi > w.scratch.ccdBodyToi[ia] or hit.toi > w.scratch.ccdBodyToi[ib]:
        continue
    else:
      let canTightenA = dynA and hit.toi < w.scratch.ccdBodyToi[ia]
      let canTightenB = dynB and hit.toi < w.scratch.ccdBodyToi[ib]
      if not canTightenA and not canTightenB:
        continue

    if hit.toi <= T(0) and not hit.overlapping and not w.ccdHitClosingAtStart(ia, ib, hit.normal, hit.pointA, hit.pointB):
      continue

    if dynA and w.arena.isSleeping(ia):
      w.wakeBody(w.arena.sims[ia].handle)
    if dynB and w.arena.isSleeping(ib):
      w.wakeBody(w.arena.sims[ib].handle)

    if dynA and hit.toi < w.scratch.ccdBodyToi[ia]:
      let prevToi = w.scratch.ccdBodyToi[ia]
      let scale = if w.scratch.ccdBodyClamped[ia] != 0'u8 and prevToi > eps[T](): hit.toi / prevToi else: hit.toi
      w.arena.states[ia].deltaPos = w.arena.states[ia].deltaPos * scale
      w.arena.states[ia].deltaRotVec = w.arena.states[ia].deltaRotVec * scale
      w.scratch.ccdBodyToi[ia] = hit.toi
      w.scratch.ccdBodyClamped[ia] = 1'u8
      anyClamped = true
    if dynB and hit.toi < w.scratch.ccdBodyToi[ib]:
      let prevToi = w.scratch.ccdBodyToi[ib]
      let scale = if w.scratch.ccdBodyClamped[ib] != 0'u8 and prevToi > eps[T](): hit.toi / prevToi else: hit.toi
      w.arena.states[ib].deltaPos = w.arena.states[ib].deltaPos * scale
      w.arena.states[ib].deltaRotVec = w.arena.states[ib].deltaRotVec * scale
      w.scratch.ccdBodyToi[ib] = hit.toi
      w.scratch.ccdBodyClamped[ib] = 1'u8
      anyClamped = true

    w.applyCcdImpactImpulse(ia, ib, hit.normal, hit.pointA, hit.pointB)
  anyClamped

proc runRotationalCcd[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Bilateral rotational swept CCD (Q-APCA) with two-tier broadphase,
  ## deterministic radix-sorted pairs, ActiveEdges terrain seam filter,
  ## chronological clamping, TOI-pose bilateral impulses, and piecewise Pass 2.
  let nBodies = w.arena.len

  # Fast O(N) early-out: 0 overhead when no awake dynamic ccdEnabled body exists
  var hasCcdBody = false
  for i in 0 ..< nBodies:
    if w.arena.sims[i].kind == btDynamic and not w.arena.isSleeping(i) and w.arena.metas[i].ccdEnabled:
      hasCcdBody = true
      break
  if not hasCcdBody:
    return

  w.scratch.ccdSweptAabbs.setLen(nBodies)
  w.scratch.ccdBodyToi.setLen(nBodies)
  w.scratch.ccdBodyClamped.setLen(nBodies)
  w.scratch.ccdTriggered.setLen(0)
  w.scratch.ccdFastDyn.setLen(0)
  w.scratch.ccdPairs.setLen(0)
  w.scratch.ccdHits.setLen(0)

  # Stage 1: Inscribed-radius trigger check & swept rotational AABBs
  for i in 0 ..< nBodies:
    w.scratch.ccdBodyToi[i] = T(1)
    w.scratch.ccdBodyClamped[i] = 0'u8
    if w.arena.sims[i].kind != btDynamic or w.arena.isSleeping(i):
      continue
    let sim = unsafeAddr w.arena.sims[i]
    let disp = w.arena.states[i].deltaPos
    let dTheta = w.arena.states[i].deltaRotVec
    let dispLen = length(disp)
    let thetaLen = length(dTheta)
    let uW = if thetaLen > eps[T](): dTheta * (T(1) / thetaLen) else: zeroVec3[T]()

    var innerR = T(1)
    var rAxis = T(0)
    var swept: Aabb[T]
    case sim.colliderKind
    of ckConvex:
      innerR = innerRadius(sim.shape)
      if thetaLen > eps[T]():
        rAxis = computeAxisRadius(sim.shape, identityTransform[T](), sim.rot, uW)
      let m = RigidMotion[T](
        pos0: sim.pos, rot0: sim.rot, disp: disp, dTheta: dTheta, localXf: identityTransform[T](),
      )
      swept = sweptRotationalAabb(sim.shape, m)
    of ckCompound:
      let cmpPtr = unsafeAddr w.compounds[int(sim.staticColliderIdx)]
      template cmp: untyped = cmpPtr[]
      if cmp.children.len > 0:
        innerR = T(Inf)
        for ci in 0 ..< cmp.children.len:
          let ch = cmp.children[ci]
          innerR = min(innerR, innerRadius(ch.shape))
          if thetaLen > eps[T]():
            rAxis = max(rAxis, computeAxisRadius(ch.shape, ch.localXf, sim.rot, uW))
          let m = RigidMotion[T](
            pos0: sim.pos, rot0: sim.rot, disp: disp, dTheta: dTheta, localXf: ch.localXf,
          )
          let cab = sweptRotationalAabb(ch.shape, m)
          swept = if ci == 0: cab else: merge(swept, cab)
      else:
        swept = w.computeBodyAabb(i)
    else:
      swept = w.computeBodyAabb(i)

    w.scratch.ccdSweptAabbs[i] = swept
    if w.arena.metas[i].ccdEnabled and (dispLen + rAxis * thetaLen > T(0.5) * innerR):
      w.scratch.ccdTriggered.add(int32(i))
    let pid = w.arena.metas[i].proxyId
    if pid == NullProxy or not contains(w.bvh.fatBounds(pid), swept):
      w.scratch.ccdFastDyn.add(int32(i))

  if w.scratch.ccdTriggered.len == 0:
    return

  # Stage 2: Two-tier swept broadphase (persistent BVH + fast dynamic list)
  for ti in 0 ..< w.scratch.ccdTriggered.len:
    let ia = w.scratch.ccdTriggered[ti]
    let abA = w.scratch.ccdSweptAabbs[int(ia)]
    w.bvh.queryAabb(abA, w.scratch.ccdBvhIds, w.scratch.bvhStack)
    for bi in 0 ..< w.scratch.ccdBvhIds.len:
      let ib = w.scratch.ccdBvhIds[bi]
      if ib == ia: continue
      let p = if ia < ib: BodyPair(a: ia, b: ib) else: BodyPair(a: ib, b: ia)
      w.scratch.ccdPairs.add(p)
    for fi in 0 ..< w.scratch.ccdFastDyn.len:
      let ib = w.scratch.ccdFastDyn[fi]
      if ib == ia: continue
      if overlaps(abA, w.scratch.ccdSweptAabbs[int(ib)]):
        let p = if ia < ib: BodyPair(a: ia, b: ib) else: BodyPair(a: ib, b: ia)
        w.scratch.ccdPairs.add(p)

  if w.scratch.ccdPairs.len == 0:
    return

  # Radix-sort, deduplicate in-place, and filter joint-blocked pairs
  sortBodyPairsRadix(w.scratch.ccdPairs, w.scratch.pairRadixBuf)
  let wPtr = addr w
  var uniqueLen = 0
  for i in 0 ..< w.scratch.ccdPairs.len:
    let p = w.scratch.ccdPairs[i]
    if uniqueLen > 0 and w.scratch.ccdPairs[uniqueLen - 1] == p:
      continue
    if isPairBlockedByJoint(wPtr, p.a, p.b):
      continue
    let simA = unsafeAddr w.arena.sims[int(p.a)]
    let simB = unsafeAddr w.arena.sims[int(p.b)]
    if simA.isSensor or simB.isSensor:
      continue
    if not layersCollide(simA.collisionLayer, simA.collisionMask, simB.collisionLayer, simB.collisionMask):
      continue
    w.scratch.ccdPairs[uniqueLen] = p
    inc uniqueLen
  w.scratch.ccdPairs.setLen(uniqueLen)

  # Stage 3: Pass 1 bilateral Q-APCA evaluation
  for pi in 0 ..< w.scratch.ccdPairs.len:
    let p = w.scratch.ccdPairs[pi]
    var hit: CcdHit[T]
    if evalCcdPair(w, p.a, p.b, T(0), T(1), false, false, hit):
      w.scratch.ccdHits.add(hit)

  if w.scratch.ccdHits.len == 0:
    return

  # Stage 4: Chronological clamp + wake + TOI-pose impulse
  let anyClamped = w.processCcdHits()
  if not anyClamped:
    return

  # Stage 5: Pass 2 piecewise stale-partner re-sweep (bounded 1 extra pass)
  w.scratch.ccdHits.setLen(0)
  for pi in 0 ..< w.scratch.ccdPairs.len:
    let p = w.scratch.ccdPairs[pi]
    let ia = int(p.a)
    let ib = int(p.b)
    let cA = w.scratch.ccdBodyClamped[ia] != 0'u8
    let cB = w.scratch.ccdBodyClamped[ib] != 0'u8
    if cA and w.arena.sims[ib].kind == btDynamic and not w.arena.isSleeping(ib):
      let tStop = w.scratch.ccdBodyToi[ia]
      let tEndB = w.scratch.ccdBodyToi[ib]
      if tEndB > tStop + eps[T]():
        var hit: CcdHit[T]
        if evalCcdPair(w, p.a, p.b, tStop, tEndB, true, false, hit):
          w.scratch.ccdHits.add(hit)
    if cB and w.arena.sims[ia].kind == btDynamic and not w.arena.isSleeping(ia):
      let tStop = w.scratch.ccdBodyToi[ib]
      let tEndA = w.scratch.ccdBodyToi[ia]
      if tEndA > tStop + eps[T]():
        var hit: CcdHit[T]
        if evalCcdPair(w, p.a, p.b, tStop, tEndA, false, true, hit):
          w.scratch.ccdHits.add(hit)

  if w.scratch.ccdHits.len > 0:
    discard w.processCcdHits(isPass2 = true)


proc mergeContactPairPayload[T: SomeFloat](dst: var ContactPairPayload[T]; src: ContactPairPayload[T]) {.nimcall, gcsafe.} =
  let totalW = dst.weightSum + src.weightSum
  if totalW > T(0):
    dst.point = (dst.point * dst.weightSum + src.point * src.weightSum) * (T(1) / totalW)
    let blendedN = dst.normal * dst.weightSum + src.normal * src.weightSum
    let (unitN, ok) = tryNormalize(blendedN)
    if ok:
      dst.normal = unitN
    dst.weightSum = totalW
  elif src.maxPenetration > dst.maxPenetration:
    dst.point = src.point
    dst.normal = src.normal
  if src.maxPenetration > dst.maxPenetration:
    dst.maxPenetration = src.maxPenetration
  if src.approachSpeed > dst.approachSpeed:
    dst.approachSpeed = src.approachSpeed
  dst.totalNormalImpulse += src.totalNormalImpulse
  dst.pointCount = uint8(min(255, int(dst.pointCount) + int(src.pointCount)))
  dst.isSensor = dst.isSensor or src.isSensor

proc keepSleepingContactPair[T: SomeFloat](key: PairKey128; ctx: pointer): bool {.nimcall, gcsafe.} =
  let w = cast[ptr PhysicsWorld[T]](ctx)
  let hA = unpackBodyHandle(key.a)
  let hB = unpackBodyHandle(key.b)
  let ia = w[].arena.denseIndex(hA)
  let ib = w[].arena.denseIndex(hB)
  if ia < 0 or ib < 0:
    return false
  let simA = unsafeAddr w[].arena.sims[ia]
  let simB = unsafeAddr w[].arena.sims[ib]
  if not layersCollide(simA.collisionLayer, simA.collisionMask, simB.collisionLayer, simB.collisionMask):
    return false
  let dynA = simA.kind == btDynamic
  let dynB = simB.kind == btDynamic
  (not dynA or w[].arena.isSleeping(int(ia))) and (not dynB or w[].arena.isSleeping(int(ib)))

func toContactEvent[T: SomeFloat](ap: ActivePair[ContactPairPayload[T]]): ContactEvent[T] {.inline.} =
  ContactEvent[T](
    bodyA: unpackBodyHandle(ap.key.a),
    bodyB: unpackBodyHandle(ap.key.b),
    normal: ap.payload.normal,
    point: ap.payload.point,
    maxPenetration: ap.payload.maxPenetration,
    totalNormalImpulse: ap.payload.totalNormalImpulse,
    pointCount: ap.payload.pointCount,
    isSensor: ap.payload.isSensor,
  )

proc collectContactEvents[T: SomeFloat](w: var PhysicsWorld[T]) =
  const touchEps = T(1e-4)
  w.pairEventTracker.beginFrame()

  # Non-sensor solved contacts
  for ci in 0 ..< w.scratch.contacts.len:
    let c = w.scratch.contacts[ci]
    let cIdx = c.cacheIdx
    var touchCount = 0
    var maxPen = T(-1e30)
    var totalImp = T(0)
    var maxApproach = T(0)
    var impSum = T(0)
    var weightedPt = zeroVec3[T]()
    var deepPt = zeroVec3[T]()
    for pi in 0 ..< c.count:
      let pt = c.points[pi]
      let ptImp = max(pt.normalImpulse, pt.totalNormalImpulse)
      if pt.sep0 <= touchEps or ptImp > T(0):
        inc touchCount
        let pen = -pt.sep0
        let mp = w.cache.curr[cIdx].manifold.points[pi]
        let worldPt = (mp.worldA + mp.worldB) * T(0.5)
        if pen > maxPen:
          maxPen = pen
          deepPt = worldPt
        totalImp += ptImp
        if ptImp > T(0):
          weightedPt = weightedPt + worldPt * ptImp
          impSum += ptImp
        let approach = max(-pt.vn0, T(0))
        if approach > maxApproach:
          maxApproach = approach
    if touchCount > 0:
      let hA = w.arena.handleAt(int(c.bodyA))
      let hB = w.arena.handleAt(int(c.bodyB))
      let kA = packBodyHandle(hA)
      let kB = packBodyHandle(hB)
      let nCanon = if kA <= kB: c.normal else: -c.normal
      let ptOut = if impSum > T(0): weightedPt * (T(1) / impSum) else: deepPt
      w.pairEventTracker.addPair(
        makeCanonicalPairKey(kA, kB),
        ContactPairPayload[T](
          normal: nCanon,
          point: ptOut,
          maxPenetration: max(T(0), maxPen),
          totalNormalImpulse: totalImp,
          approachSpeed: maxApproach,
          weightSum: impSum,
          pointCount: uint8(touchCount),
          isSensor: false,
        )
      )

  # Sensor contacts (isolated from solver/islands/cache)
  for si in 0 ..< w.scratch.sensorContacts.len:
    let sc = w.scratch.sensorContacts[si]
    let hA = w.arena.handleAt(int(sc.bodyA))
    let hB = w.arena.handleAt(int(sc.bodyB))
    let kA = packBodyHandle(hA)
    let kB = packBodyHandle(hB)
    let nCanon = if kA <= kB: sc.normal else: -sc.normal
    w.pairEventTracker.addPair(
      makeCanonicalPairKey(kA, kB),
      ContactPairPayload[T](
        normal: nCanon,
        point: sc.point,
        maxPenetration: max(T(0), sc.maxPenetration),
        totalNormalImpulse: T(0),
        approachSpeed: T(0),
        weightSum: T(0),
        pointCount: sc.pointCount,
        isSensor: true,
      )
    )

  w.pairEventTracker.finishFrame(
    mergeContactPairPayload[T],
    keepSleepingContactPair[T],
    addr w,
  )

  w.lastContactEvents.beginEvents.setLen(0)
  w.lastContactEvents.persistEvents.setLen(0)
  w.lastContactEvents.endEvents.setLen(0)
  w.lastContactEvents.hitEvents.setLen(0)
  w.lastActiveContacts.setLen(0)

  let thresh = w.cfg.hitEventThreshold
  for i in 0 ..< w.pairEventTracker.events.beginEvents.len:
    let ap = w.pairEventTracker.events.beginEvents[i]
    w.lastContactEvents.beginEvents.add(toContactEvent(ap))
    if not ap.payload.isSensor and ap.payload.approachSpeed >= thresh:
      w.lastContactEvents.hitEvents.add(ContactHitEvent[T](
        bodyA: unpackBodyHandle(ap.key.a),
        bodyB: unpackBodyHandle(ap.key.b),
        normal: ap.payload.normal,
        point: ap.payload.point,
        approachSpeed: ap.payload.approachSpeed,
        totalNormalImpulse: ap.payload.totalNormalImpulse,
      ))

  for i in 0 ..< w.pairEventTracker.events.persistEvents.len:
    let ap = w.pairEventTracker.events.persistEvents[i]
    w.lastContactEvents.persistEvents.add(toContactEvent(ap))
    if not ap.payload.isSensor and ap.payload.approachSpeed >= thresh:
      w.lastContactEvents.hitEvents.add(ContactHitEvent[T](
        bodyA: unpackBodyHandle(ap.key.a),
        bodyB: unpackBodyHandle(ap.key.b),
        normal: ap.payload.normal,
        point: ap.payload.point,
        approachSpeed: ap.payload.approachSpeed,
        totalNormalImpulse: ap.payload.totalNormalImpulse,
      ))

  for i in 0 ..< w.pairEventTracker.events.endEvents.len:
    w.lastContactEvents.endEvents.add(toContactEvent(w.pairEventTracker.events.endEvents[i]))

  for i in 0 ..< w.pairEventTracker.prev.len:
    w.lastActiveContacts.add(toContactEvent(w.pairEventTracker.prev[i]))

proc recordSensorManifold[T: SomeFloat](
  w: var PhysicsWorld[T];
  ia, ib: int32;
  m: ContactManifold[T];
) {.inline.} =
  const touchEps = T(1e-4)
  var touchCount = 0
  var maxPen = T(-1e30)
  var deepPt = zeroVec3[T]()
  for pi in 0 ..< m.count:
    if m.points[pi].penetration >= -touchEps:
      inc touchCount
      if m.points[pi].penetration > maxPen:
        maxPen = m.points[pi].penetration
        deepPt = (m.points[pi].worldA + m.points[pi].worldB) * T(0.5)
  if touchCount > 0:
    w.scratch.sensorContacts.add(SensorContact[T](
      bodyA: ia,
      bodyB: ib,
      normal: m.normal,
      point: deepPt,
      maxPenetration: maxPen,
      pointCount: uint8(touchCount),
    ))


# --- 3D Brittle Fracture & Convex Voronoi Fragmentation (Slice 46) ---

proc registerBrittleBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  h: BodyHandle;
  desc: BrittleBodyDesc[T];
  generation: int = 0;
  cooldown: int = 0;
): bool =
  ## Registers an existing rigid body (`skBox` or `skConvexHull`) as brittle.
  ## If `desc.poly` has no faces, automatically constructs the convex polyhedron
  ## from the body's shape.
  if not w.arena.isAlive(h):
    return false
  let dIdx = int(w.arena.denseIndex(h))
  var d = desc
  if d.poly.faces.len < 4:
    if w.arena.sims[dIdx].colliderKind != ckConvex:
      return false
    d.poly = polyFromConvexShape(w.arena.sims[dIdx].shape)
    if d.poly.faces.len < 4:
      return false
  if d.fragmentCount < 2:
    d.fragmentCount = 2
  if d.density <= T(0):
    let props = polyMassProperties(d.poly, T(1))
    if props.volume > T(0) and w.arena.sims[dIdx].invMass > T(0):
      d.density = (T(1) / w.arena.sims[dIdx].invMass) / props.volume
    else:
      d.density = T(2500)
  for i in 0 ..< w.fractureSystem.bodies.len:
    if w.fractureSystem.bodies[i].handle == h:
      w.fractureSystem.bodies[i] = BrittleBodyEntry[T](
        handle: h,
        desc: d,
        generation: generation,
        cooldownRemaining: max(0, cooldown),
        active: true,
      )
      w.fractureSystem.enabled = true
      return true
  w.fractureSystem.bodies.add(BrittleBodyEntry[T](
    handle: h,
    desc: d,
    generation: generation,
    cooldownRemaining: max(0, cooldown),
    active: true,
  ))
  w.fractureSystem.enabled = true
  true

proc unregisterBrittleBody*[T: SomeFloat](w: var PhysicsWorld[T]; h: BodyHandle): bool =
  for i in 0 ..< w.fractureSystem.bodies.len:
    if w.fractureSystem.bodies[i].handle == h:
      w.fractureSystem.bodies[i].active = false
      return true
  false

proc clearBrittleFracture*[T: SomeFloat](w: var PhysicsWorld[T]) =
  w.fractureSystem.bodies.setLen(0)
  w.fractureSystem.lastEvents.setLen(0)
  w.fractureSystem.enabled = false

func fractureEvents*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[FractureEvent[T]] {.inline.} =
  w.fractureSystem.lastEvents

func brittleBodyCount*[T: SomeFloat](w: PhysicsWorld[T]): int {.inline.} =
  for i in 0 ..< w.fractureSystem.bodies.len:
    if w.fractureSystem.bodies[i].active:
      inc result

proc stepBrittleFracture[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Evaluates impulse and Griffith energy gates for all registered brittle
  ## bodies after solve & contact event collection, atomically replacing
  ## fractured parents with principal-axis `skConvexHull` Voronoi children.
  w.fractureSystem.lastEvents.setLen(0)
  if not w.fractureSystem.enabled or w.fractureSystem.bodies.len == 0:
    return

  let nBodies = w.arena.len
  let nEntries = w.fractureSystem.bodies.len

  # Resize reusable scratch buffers only when needed (0 allocs in steady state)
  if w.fractureSystem.scratch.denseToEntry.len < nBodies:
    w.fractureSystem.scratch.denseToEntry.setLen(nBodies)
  for i in 0 ..< nBodies:
    w.fractureSystem.scratch.denseToEntry[i] = -1'i32

  if w.fractureSystem.scratch.totalImpulse.len < nEntries:
    w.fractureSystem.scratch.totalImpulse.setLen(nEntries)
    w.fractureSystem.scratch.peakContactImp.setLen(nEntries)
    w.fractureSystem.scratch.peakApproach.setLen(nEntries)
    w.fractureSystem.scratch.impactPoint.setLen(nEntries)
    w.fractureSystem.scratch.impactNormal.setLen(nEntries)
  w.fractureSystem.scratch.triggered.setLen(0)

  var anyEligible = false
  for ei in 0 ..< nEntries:
    w.fractureSystem.scratch.totalImpulse[ei] = T(0)
    w.fractureSystem.scratch.peakContactImp[ei] = T(-1)
    w.fractureSystem.scratch.peakApproach[ei] = T(0)
    w.fractureSystem.scratch.impactPoint[ei] = zeroVec3[T]()
    w.fractureSystem.scratch.impactNormal[ei] = vec3(T(0), T(1), T(0))
    if not w.fractureSystem.bodies[ei].active:
      continue
    let h = w.fractureSystem.bodies[ei].handle
    if not w.arena.isAlive(h):
      w.fractureSystem.bodies[ei].active = false
      continue
    if w.fractureSystem.bodies[ei].cooldownRemaining > 0:
      dec w.fractureSystem.bodies[ei].cooldownRemaining
      continue
    if w.fractureSystem.bodies[ei].generation >= w.fractureSystem.bodies[ei].desc.maxGeneration:
      continue
    let dIdx = int(w.arena.denseIndex(h))
    if dIdx >= 0 and dIdx < nBodies:
      w.fractureSystem.scratch.denseToEntry[dIdx] = int32(ei)
      anyEligible = true

  if not anyEligible:
    return

  # Accumulate per-body normal impulse from canonical sorted active contacts
  for ci in 0 ..< w.lastActiveContacts.len:
    let ev = w.lastActiveContacts[ci]
    if ev.isSensor or ev.totalNormalImpulse <= T(0):
      continue
    let ia = int(w.arena.denseIndex(ev.bodyA))
    let ib = int(w.arena.denseIndex(ev.bodyB))
    if ia >= 0 and ia < nBodies:
      let ei = int(w.fractureSystem.scratch.denseToEntry[ia])
      if ei >= 0:
        w.fractureSystem.scratch.totalImpulse[ei] += ev.totalNormalImpulse
        if ev.totalNormalImpulse > w.fractureSystem.scratch.peakContactImp[ei]:
          w.fractureSystem.scratch.peakContactImp[ei] = ev.totalNormalImpulse
          w.fractureSystem.scratch.impactPoint[ei] = ev.point
          w.fractureSystem.scratch.impactNormal[ei] = ev.normal
    if ib >= 0 and ib < nBodies:
      let ei = int(w.fractureSystem.scratch.denseToEntry[ib])
      if ei >= 0:
        w.fractureSystem.scratch.totalImpulse[ei] += ev.totalNormalImpulse
        if ev.totalNormalImpulse > w.fractureSystem.scratch.peakContactImp[ei]:
          w.fractureSystem.scratch.peakContactImp[ei] = ev.totalNormalImpulse
          w.fractureSystem.scratch.impactPoint[ei] = ev.point
          w.fractureSystem.scratch.impactNormal[ei] = -ev.normal

  # Gather peak pre-solve approach speed from hitEvents
  for hi in 0 ..< w.lastContactEvents.hitEvents.len:
    let hev = w.lastContactEvents.hitEvents[hi]
    let ia = int(w.arena.denseIndex(hev.bodyA))
    let ib = int(w.arena.denseIndex(hev.bodyB))
    if ia >= 0 and ia < nBodies:
      let ei = int(w.fractureSystem.scratch.denseToEntry[ia])
      if ei >= 0 and hev.approachSpeed > w.fractureSystem.scratch.peakApproach[ei]:
        w.fractureSystem.scratch.peakApproach[ei] = hev.approachSpeed
    if ib >= 0 and ib < nBodies:
      let ei = int(w.fractureSystem.scratch.denseToEntry[ib])
      if ei >= 0 and hev.approachSpeed > w.fractureSystem.scratch.peakApproach[ei]:
        w.fractureSystem.scratch.peakApproach[ei] = hev.approachSpeed

  # Collect entries exceeding impulse threshold
  for ei in 0 ..< nEntries:
    if not w.fractureSystem.bodies[ei].active:
      continue
    let imp = w.fractureSystem.scratch.totalImpulse[ei]
    if imp >= w.fractureSystem.bodies[ei].desc.impulseThreshold and imp > T(0):
      w.fractureSystem.scratch.triggered.add(ei)

  if w.fractureSystem.scratch.triggered.len == 0:
    return

  # Process triggered fractures deterministically in registration order
  for ti in 0 ..< w.fractureSystem.scratch.triggered.len:
    let ei = w.fractureSystem.scratch.triggered[ti]
    let entry = w.fractureSystem.bodies[ei]
    let parentH = entry.handle
    if not w.arena.isAlive(parentH):
      w.fractureSystem.bodies[ei].active = false
      continue

    let pIdx = int(w.arena.denseIndex(parentH))
    let pKind = w.arena.sims[pIdx].kind
    let pPos = w.arena.sims[pIdx].pos
    let pRot = w.arena.sims[pIdx].rot
    let pLinVel = w.arena.states[pIdx].linVel
    let pAngVel = w.arena.states[pIdx].angVel
    let pFriction = w.arena.sims[pIdx].friction
    let pRestitution = w.arena.sims[pIdx].restitution
    let pLinDamp = w.arena.sims[pIdx].linDamping
    let pAngDamp = w.arena.sims[pIdx].angDamping
    let pGravScale = w.arena.sims[pIdx].gravityScale
    let pLayer = w.arena.sims[pIdx].collisionLayer
    let pMask = w.arena.sims[pIdx].collisionMask
    let pCcd = w.arena.metas[pIdx].ccdEnabled
    let pUserData = w.arena.metas[pIdx].userData
    let pMass =
      if w.arena.sims[pIdx].invMass > T(0): T(1) / w.arena.sims[pIdx].invMass
      else: polyMassProperties(entry.desc.poly, entry.desc.density).mass

    let impTot = w.fractureSystem.scratch.totalImpulse[ei]
    let vApp = w.fractureSystem.scratch.peakApproach[ei]
    let hitWorld = w.fractureSystem.scratch.impactPoint[ei]
    let hitNormal = w.fractureSystem.scratch.impactNormal[ei]
    let invPRot = inverse(pRot)
    let hitLocal = rotate(invPRot, hitWorld - pPos)
    let sliceLocal =
      if lengthSq(entry.desc.sliceNormal) > T(0): entry.desc.sliceNormal
      else: rotate(invPRot, hitNormal)

    let fracSeed = entry.desc.seed xor w.fractureSystem.nextSeed
    w.fractureSystem.nextSeed += 0x9E3779B97F4A7C15'u64

    let vCfg = CfVoronoiConfig[T](
      seedMode: entry.desc.seedMode,
      fragmentCount: entry.desc.fragmentCount,
      seed: fracSeed,
      impactLocal: toCfVec3(hitLocal),
      radialPower: entry.desc.radialPower,
      radialFraction: entry.desc.radialFraction,
      sliceNormal: toCfVec3(sliceLocal),
      density: entry.desc.density,
      minFragmentVolume: entry.desc.minFragmentVolume,
      skinInset: entry.desc.skinInset,
    )

    let fRes = voronoiFracturePolyhedron(entry.desc.poly, vCfg)
    if fRes.fragments.len < 2:
      continue

    let eAvail = availableImpactEnergy(impTot, vApp, pMass, pRestitution)
    let eGriffith = griffithSurfaceEnergy(entry.desc.fractureToughnessGc, fRes.crackArea)
    if entry.desc.fractureToughnessGc > T(0) and eAvail < eGriffith:
      continue

    # Optional 6-DoF zero-momentum blast velocity for dynamic parents
    let nFrag = fRes.fragments.len
    var blastVels = newSeq[Vec3[T]](nFrag)
    if pKind == btDynamic and entry.desc.blastSpeed > T(0):
      var masses = newSeq[T](nFrag)
      var relPos = newSeq[CfVec3[T]](nFrag)
      var rawVel = newSeq[CfVec3[T]](nFrag)
      for fi in 0 ..< nFrag:
        masses[fi] = fRes.fragments[fi].mass
        let rWorld = rotate(pRot, fromCfVec3(fRes.fragments[fi].localCom))
        relPos[fi] = toCfVec3(rWorld)
        let dirVec = (pPos + rWorld) - hitWorld
        let (dirN, ok) = tryNormalize(dirVec)
        let vOut = if ok: dirN * entry.desc.blastSpeed else: zeroVec3[T]()
        rawVel[fi] = toCfVec3(vOut)
      let maxE =
        if entry.desc.fractureToughnessGc > T(0): max(T(0), eAvail - eGriffith)
        else: T(-1)
      let projected = projectZeroMomentumBlast(masses, relPos, rawVel, maxE)
      for fi in 0 ..< nFrag:
        blastVels[fi] = fromCfVec3(projected[fi])

    # Destroy parent body and mark entry inactive
    w.fractureSystem.bodies[ei].active = false
    discard w.destroyBody(parentH)

    # Spawn principal-axis convex-hull children
    let useAnchor = lengthSq(entry.desc.anchorPlaneNormal) > T(0)
    let (anchorN, _) = tryNormalize(entry.desc.anchorPlaneNormal)
    var childHandles = newSeqOfCap[BodyHandle](nFrag)
    let childGen = entry.generation + 1

    for fi in 0 ..< nFrag:
      let frag = fRes.fragments[fi]
      let rWorld = rotate(pRot, fromCfVec3(frag.localCom))
      let childPos = pPos + rWorld
      let childRot = normalize(pRot * fromCfQuat(frag.principalRot))

      let isAnchored = useAnchor and (dot(anchorN, childPos) <= entry.desc.anchorPlaneDist)
      let childKind = if isAnchored: btStatic else: btDynamic

      var childLinVel = zeroVec3[T]()
      var childAngVel = zeroVec3[T]()
      if childKind == btDynamic:
        if pKind == btDynamic:
          childLinVel = pLinVel + cross(pAngVel, rWorld) + blastVels[fi]
          childAngVel = pAngVel
        elif entry.desc.staticBlastSpeed > T(0):
          let (dirN, ok) = tryNormalize(childPos - hitWorld)
          if ok:
            childLinVel = dirN * entry.desc.staticBlastSpeed

      var bDef = BodyDef[T](
        kind: childKind,
        pos: childPos,
        rot: childRot,
        linVel: childLinVel,
        angVel: childAngVel,
        mass: frag.mass,
        shape: convexShapeFromFragment(frag),
        friction: pFriction,
        restitution: pRestitution,
        linDamping: pLinDamp,
        angDamping: pAngDamp,
        gravityScale: pGravScale,
        userData: pUserData,
        ccdEnabled: pCcd,
        collisionLayer: pLayer,
        collisionMask: pMask,
      )
      var fragmentFault = default(NumericalDiagnostic)
      if w.numerical.cfg.policy != npLegacyOff:
        fragmentFault = bodyDefDiagnostic(bDef)
      let ch = w.createBodyCore(bDef)
      if not fragmentFault.isOk and w.numerical.fragment.isOk:
        let fragmentIdx = int(w.arena.denseIndex(ch))
        fragmentFault.phase = npPostStep
        fragmentFault.subsystem = nsFragment
        fragmentFault.index = int32(fragmentIdx)
        w.numerical.fragment = fragmentFault
      # Set exact principal inertia directly so it matches frag.principalInertia to machine precision
      if childKind == btDynamic:
        let cIdx = int(w.arena.denseIndex(ch))
        if cIdx >= 0:
          let pi = frag.principalInertia
          w.arena.sims[cIdx].invInertiaBody = vec3(
            if pi.x > T(0): T(1) / pi.x else: T(0),
            if pi.y > T(0): T(1) / pi.y else: T(0),
            if pi.z > T(0): T(1) / pi.z else: T(0),
          )
          w.arena.sims[cIdx].updateWorldInertia()
      childHandles.add(ch)

      # Register child for next-generation fracture if eligible
      if childKind == btDynamic and childGen < entry.desc.maxGeneration and
         frag.mass >= entry.desc.minFragmentMass and frag.volume >= entry.desc.minFragmentVolume:
        var childDesc = entry.desc
        childDesc.poly = frag.poly
        childDesc.fragmentCount = max(2, min(entry.desc.fragmentCount, 6))
        childDesc.seed = fracSeed xor (uint64(fi + 1) * 0xBF58476D1CE4E5B9'u64)
        discard w.registerBrittleBody(
          ch,
          childDesc,
          generation = childGen,
          cooldown = entry.desc.cooldownSteps,
        )

    inc w.fractureSystem.totalEvents
    w.fractureSystem.lastEvents.add(FractureEvent[T](
      parentHandle: parentH,
      childHandles: childHandles,
      impactPoint: hitWorld,
      impactNormal: hitNormal,
      totalImpulse: impTot,
      availableEnergy: eAvail,
      griffithEnergy: eGriffith,
      crackArea: fRes.crackArea,
      generation: childGen,
    ))

proc finishTrackedLedger[T: SomeFloat](w: var PhysicsWorld[T])

proc finishStepPostSolve[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  if w.flex.liveCount > 0: w.finishFlexFrame()
  let nBodies = w.arena.len

  # 4. Opt-in Bilateral Rotational Swept CCD (Q-APCA)
  w.runRotationalCcd()

  if w.flight.liveCount > 0: w.finishFlightFrame()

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

  if w.flight.liveCount > 0: w.commitFlightFrame()

  # 6. Store solved impulses back into contact cache & swap buffers
  for ci in 0 ..< w.scratch.contacts.len:
    let cIdx = w.scratch.contacts[ci].cacheIdx
    for pi in 0 ..< w.scratch.contacts[ci].count:
      w.cache.curr[cIdx].manifold.points[pi].normalImpulse = w.scratch.contacts[ci].points[pi].normalImpulse
      w.cache.curr[cIdx].manifold.points[pi].tangentImpulse1 = w.scratch.contacts[ci].points[pi].tImpulse1
      w.cache.curr[cIdx].manifold.points[pi].tangentImpulse2 = w.scratch.contacts[ci].points[pi].tImpulse2
  w.collectContactEvents()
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
      if w.tendonSystem.slots.len > 0:
        w.tdRemoveJoint(JointHandle(index: uint32(ji), gen: w.joints[ji].gen))

  if w.tendonSystem.slots.len > 0:
    w.tdFinishFrame(dt)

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
      if hasAwakeDyn and islandCanSleep and w.flex.liveCount > 0:
        for fi in 0 ..< w.flex.slots.len:
          if w.flex.slots[fi].alive:
            let fd = int(w.arena.denseIndex(w.flex.slots[fi].body.def.host))
            if fd >= 0 and w.arena.metas[fd].islandId == isl:
              islandCanSleep = false
              break
      if hasAwakeDyn and islandCanSleep and w.flight.liveCount > 0:
        for k in 0 ..< w.flight.slots.len:
          if w.flight.slots[k].active:
            let fd = int(w.arena.denseIndex(w.flight.slots[k].body))
            if fd >= 0 and w.arena.metas[fd].islandId == isl:
              islandCanSleep = false
              break
      if hasAwakeDyn and islandCanSleep and w.tendonSystem.slots.len > 0:
        if w.tdIslandDriven(isl):
          islandCanSleep = false
      if hasAwakeDyn and islandCanSleep:
        for k in 0 ..< w.lastIslands.members[isl].len:
          let i = int(w.lastIslands.members[isl][k])
          if w.arena.sims[i].kind == btDynamic:
            w.arena.setSleeping(i)

  # 8. Opt-in 3D brittle fracture & convex Voronoi fragmentation
  w.stepBrittleFracture()

  # 9. Slice 78: opt-in thermal pass (heat ledger, conduction, convection, radiation)
  if w.thermal.count > 0: w.thermalPostStep(dt)

  if w.trackedSystem.isActive(): w.finishTrackedLedger()
  if w.flight.liveCount > 0: w.flCollectContacts()


# --- Graph-Colored Scalar & Wide-4 SIMD Contact Dispatch Helpers ---

type
  ColorPhase = enum
    cpWarmStart
    cpResetImpulses
    cpSolveBias
    cpSolveRelax
    cpRestitution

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
    of cpResetImpulses:
      for k in 0 ..< bLen:
        resetContactImpulsesOne(w.scratch.contacts[int(w.lastColors.buckets[c][k])])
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
    of cpResetImpulses:
      for k in 0 ..< chCount:
        resetColorChunkWide4(w.scratch.simdScratch.chunks[chStart + k])
      for k in tStart ..< tStart + tCount:
        resetContactImpulsesOne(w.scratch.contacts[int(w.lastColors.buckets[c][k])])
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
  of cpResetImpulses:
    for k in 0 ..< ovLen:
      resetContactImpulsesOne(w.scratch.contacts[int(w.lastColors.buckets[ov][k])])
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

# --- Cosserat Rod Two-Way Rigid Coupling (Lockstep Substep Integration) ---

proc addCosseratRod*[T: SomeFloat](w: var PhysicsWorld[T]; rod: CosseratRod3D[T]): int32 =
  ## Adds a 3D Lie-theoretic XPBD Cosserat rod to the world and returns its index.
  let idx = int32(w.cosseratRods.len)
  w.cosseratRods.add(rod)
  idx

func matMulDiagMatTWorld[T: SomeFloat](j: Mat3[T]; d: Vec3[T]): Mat3[T] {.inline.} =
  let c0 = col(j, 0); let c1 = col(j, 1); let c2 = col(j, 2)
  let jc0 = c0 * d.x; let jc1 = c1 * d.y; let jc2 = c2 * d.z
  let r00 = jc0.x * c0.x + jc1.x * c1.x + jc2.x * c2.x
  let r10 = jc0.y * c0.x + jc1.y * c1.x + jc2.y * c2.x
  let r20 = jc0.z * c0.x + jc1.z * c1.x + jc2.z * c2.x
  let r11 = jc0.y * c0.y + jc1.y * c1.y + jc2.y * c2.y
  let r21 = jc0.z * c0.y + jc1.z * c1.y + jc2.z * c2.y
  let r22 = jc0.z * c0.z + jc1.z * c1.z + jc2.z * c2.z
  mat3FromColumns(vec3(r00, r10, r20), vec3(r10, r11, r21), vec3(r20, r21, r22))

func addDiagWorld[T: SomeFloat](m: Mat3[T]; d: Vec3[T]): Mat3[T] {.inline.} =
  let c0 = col(m, 0); let c1 = col(m, 1); let c2 = col(m, 2)
  mat3FromColumns(
    vec3(c0.x + d.x, c0.y, c0.z),
    vec3(c1.x, c1.y + d.y, c1.z),
    vec3(c2.x, c2.y, c2.z + d.z),
  )

func liveBodyPoseForRod[T: SomeFloat](
  w: PhysicsWorld[T]; ib: int
): tuple[pos: Vec3[T], rot: Quat[T], invIW: Mat3[T]] {.inline.} =
  let sim = w.arena.sims[ib]
  if sim.kind != btDynamic:
    return (sim.pos, sim.rot, zeroMat3[T]())
  let st = w.arena.states[ib]
  let pos = sim.pos + st.deltaPos
  let rot =
    if lengthSq(st.deltaRotVec) > T(0):
      normalize(quatFromRotationVector(st.deltaRotVec) * sim.rot)
    else:
      sim.rot
  let rMat = toMat3(rot)
  let invIW = matMulDiagMatTWorld(rMat, sim.invInertiaBody)
  (pos, rot, invIW)

proc applyBodyPosCorrectionForRod[T: SomeFloat](
  w: var PhysicsWorld[T]; ib: int; dp, dThetaWorld: Vec3[T]; invH: T
) {.inline.} =
  if w.arena.sims[ib].kind != btDynamic: return
  if w.arena.isSleeping(ib):
    w.wakeIslandOf(ib)
  w.arena.states[ib].deltaPos = w.arena.states[ib].deltaPos + dp
  w.arena.states[ib].linVel = w.arena.states[ib].linVel + dp * invH
  if lengthSq(dThetaWorld) > T(0):
    let (_, curRot, _) = liveBodyPoseForRod(w, ib)
    let newRot = normalize(expMapQuat(dThetaWorld) * curRot)
    w.arena.states[ib].deltaRotVec = logMapQuat(newRot * conj(w.arena.sims[ib].rot))
    w.arena.states[ib].angVel = w.arena.states[ib].angVel + dThetaWorld * invH

proc solveRodAttachmentWorld[T: SomeFloat](
  w: var PhysicsWorld[T]; ri, attIdx: int; h, invH: T
) =
  let att = w.cosseratRods[ri].attachments[attIdx]
  let ib = int(w.arena.denseIndex(att.body))
  if ib < 0: return
  let k = int(att.nodeIdx)
  let (bPos, bRot, invIW) = liveBodyPoseForRod(w, ib)
  let bInvM = if w.arena.sims[ib].kind == btDynamic: w.arena.sims[ib].invMass else: T(0)
  let rArm = rotate(bRot, att.localAnchor)
  let pWorld = bPos + rArm
  let pNode = fromRodVec3(w.cosseratRods[ri].core.pos[k])
  let errP = pNode - pWorld
  if lengthSq(errP) > T(0):
    let wRod = w.cosseratRods[ri].core.invMass[k]
    let rx = skew(rArm)
    let kMat = identity3[T]() * (wRod + bInvM) - rx * invIW * rx
    let alpha = att.compliance / (h * h)
    let sMat = addDiagWorld(kMat, vec3(alpha, alpha, alpha))
    let imp = solveSpd3(sMat, -errP)
    if wRod > T(0):
      w.cosseratRods[ri].core.pos[k] = toRodVec3(pNode + imp * wRod)
    if bInvM > T(0):
      let dpB = -imp * bInvM
      let dThB = invIW * cross(rArm, -imp)
      w.applyBodyPosCorrectionForRod(ib, dpB, dThB, invH)
  if att.kind == rakWeld:
    let (_, bRot2, invIW2) = liveBodyPoseForRod(w, ib)
    let qTarget = normalize(bRot2 * att.localRotOffset)
    let qRod = fromRodQuat(w.cosseratRods[ri].core.rot[k])
    let errBody = boxminus(qRod, qTarget)
    if lengthSq(errBody) > T(0):
      let rRod = toMat3(qRod)
      let errW = rRod * errBody
      let wQ = fromRodVec3(w.cosseratRods[ri].core.invInertia[k])
      let invIRodW = matMulDiagMatTWorld(rRod, wQ)
      let alpha = att.compliance / (h * h)
      let sMat = addDiagWorld(invIRodW + invIW2, vec3(alpha, alpha, alpha))
      let tauW = solveSpd3(sMat, -errW)
      let tauRod = transpose(rRod) * tauW
      if wQ.x > T(0) or wQ.y > T(0) or wQ.z > T(0):
        w.cosseratRods[ri].core.rot[k] = toRodQuat(boxplus(qRod, vec3(wQ.x * tauRod.x, wQ.y * tauRod.y, wQ.z * tauRod.z)))
      if bInvM > T(0):
        w.applyBodyPosCorrectionForRod(ib, zeroVec3[T](), invIW2 * (-tauW), invH)

proc solveRodWorldContacts[T: SomeFloat](
  w: var PhysicsWorld[T]; ri: int; h, invH: T
) =
  let nBodies = w.arena.len
  let epsDist = when T is float32: T(1e-7) else: T(1e-12)
  let epsSq = when T is float32: T(1e-12) else: T(1e-20)
  for ib in 0 ..< nBodies:
    if w.arena.sims[ib].colliderKind != ckConvex: continue
    let shape = w.arena.sims[ib].shape
    let (bPos, bRot, invIW) = liveBodyPoseForRod(w, ib)
    let bInvM = if w.arena.sims[ib].kind == btDynamic: w.arena.sims[ib].invMass else: T(0)
    let mu = sqrt(max(T(0), w.cosseratRods[ri].core.friction * w.arena.sims[ib].friction))
    for e in 0 ..< w.cosseratRods[ri].core.nElems:
      let a = e
      let b = if w.cosseratRods[ri].core.closed: (e + 1) mod w.cosseratRods[ri].core.nNodes else: e + 1
      var skipAtt = false
      for ai in 0 ..< w.cosseratRods[ri].attachments.len:
        if not w.cosseratRods[ri].attachments[ai].collideAttached and w.arena.denseIndex(w.cosseratRods[ri].attachments[ai].body) == int32(ib):
          let ni = int(w.cosseratRods[ri].attachments[ai].nodeIdx)
          if ni == a or ni == b:
            skipAtt = true; break
      if skipAtt: continue
      let pa = fromRodVec3(w.cosseratRods[ri].core.pos[a])
      let pb = fromRodVec3(w.cosseratRods[ri].core.pos[b])
      var sParam = T(0); var nrm = zeroVec3[T](); var pen = T(0); var ptBody = zeroVec3[T]()
      var hit = false
      case shape.kind
      of skSphere:
        let ab = pb - pa; let abSq = lengthSq(ab)
        sParam = if abSq > epsSq: clamp(dot(bPos - pa, ab) / abSq, T(0), T(1)) else: T(0)
        let cSeg = pa + ab * sParam
        let diff = cSeg - bPos; let dist = length(diff)
        let minDist = w.cosseratRods[ri].core.radius + shape.radius
        if dist < minDist and dist > epsDist:
          nrm = diff / dist
          pen = minDist - dist
          ptBody = bPos + nrm * shape.radius
          hit = true
      of skBox:
        let invRot = conj(bRot)
        let p0L = rotate(invRot, pa - bPos)
        let p1L = rotate(invRot, pb - bPos)
        let (sL, segL, boxL) = closestSegmentBoxLocal(p0L, p1L, shape.halfExtents)
        let diffL = segL - boxL; let dist = length(diffL)
        if dist < w.cosseratRods[ri].core.radius and dist > epsDist:
          sParam = sL
          nrm = rotate(bRot, diffL / dist)
          pen = w.cosseratRods[ri].core.radius - dist
          ptBody = bPos + rotate(bRot, boxL)
          hit = true
      of skCapsule:
        let capAxis = rotate(bRot, vec3(T(0), shape.halfHeight, T(0)))
        let c0 = bPos - capAxis; let c1 = bPos + capAxis
        let (sSeg, _, pSeg, pCap) = closestSegmentSegment(pa, pb, c0, c1)
        let diff = pSeg - pCap; let dist = length(diff)
        let minDist = w.cosseratRods[ri].core.radius + shape.capsuleRadius
        if dist < minDist and dist > epsDist:
          sParam = sSeg
          nrm = diff / dist
          pen = minDist - dist
          ptBody = pCap + nrm * shape.capsuleRadius
          hit = true
      else:
        continue
      if not hit: continue
      let w0 = T(1) - sParam; let w1 = sParam
      let rArm = ptBody - bPos
      let rn = cross(rArm, nrm)
      let wBody = bInvM + dot(rn, invIW * rn)
      let wTot = w0 * w0 * w.cosseratRods[ri].core.invMass[a] + w1 * w1 * w.cosseratRods[ri].core.invMass[b] + wBody
      if wTot <= T(0): continue
      let lamN = pen / wTot
      if w.cosseratRods[ri].core.invMass[a] > T(0):
        w.cosseratRods[ri].core.pos[a] = toRodVec3(fromRodVec3(w.cosseratRods[ri].core.pos[a]) + nrm * (lamN * w0 * w.cosseratRods[ri].core.invMass[a]))
      if w.cosseratRods[ri].core.invMass[b] > T(0):
        w.cosseratRods[ri].core.pos[b] = toRodVec3(fromRodVec3(w.cosseratRods[ri].core.pos[b]) + nrm * (lamN * w1 * w.cosseratRods[ri].core.invMass[b]))
      if bInvM > T(0):
        w.applyBodyPosCorrectionForRod(ib, -nrm * (lamN * bInvM), invIW * cross(rArm, -nrm * lamN), invH)
      if mu > T(0):
        let dpA = fromRodVec3(w.cosseratRods[ri].core.pos[a]) - fromRodVec3(w.cosseratRods[ri].core.prevPos[a])
        let dpB = fromRodVec3(w.cosseratRods[ri].core.pos[b]) - fromRodVec3(w.cosseratRods[ri].core.prevPos[b])
        let dpRod = dpA * w0 + dpB * w1
        let dpBody = (w.arena.states[ib].linVel + cross(w.arena.states[ib].angVel, rArm)) * h
        let dRel = dpRod - dpBody
        let dT = dRel - nrm * dot(dRel, nrm)
        let dTLen = length(dT)
        if dTLen > epsDist:
          let tDir = dT / dTLen
          let rt = cross(rArm, tDir)
          let wBodyT = bInvM + dot(rt, invIW * rt)
          let wTotT = w0 * w0 * w.cosseratRods[ri].core.invMass[a] + w1 * w1 * w.cosseratRods[ri].core.invMass[b] + wBodyT
          if wTotT > T(0):
            let lamT = min(dTLen / wTotT, mu * lamN)
            if w.cosseratRods[ri].core.invMass[a] > T(0):
              w.cosseratRods[ri].core.pos[a] = toRodVec3(fromRodVec3(w.cosseratRods[ri].core.pos[a]) - tDir * (lamT * w0 * w.cosseratRods[ri].core.invMass[a]))
            if w.cosseratRods[ri].core.invMass[b] > T(0):
              w.cosseratRods[ri].core.pos[b] = toRodVec3(fromRodVec3(w.cosseratRods[ri].core.pos[b]) - tDir * (lamT * w1 * w.cosseratRods[ri].core.invMass[b]))
            if bInvM > T(0):
              w.applyBodyPosCorrectionForRod(ib, tDir * (lamT * bInvM), invIW * cross(rArm, tDir * lamT), invH)

proc stepCosseratRodsSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances all Cosserat rods by one substep h in lockstep with PhysicsWorld[T].
  let nRods = w.cosseratRods.len
  if nRods == 0: return
  let invH = T(1) / h
  let invH2 = invH * invH
  let gRod = toRodVec3(w.cfg.gravity)
  for ri in 0 ..< nRods:
    predictRodNodes(w.cosseratRods[ri].core, h, gRod)
    for e in 0 ..< w.cosseratRods[ri].core.nElems:
      w.cosseratRods[ri].core.lambdaV[e] = zeroRodVec3[T]()
      w.cosseratRods[ri].core.lambdaU[e] = zeroRodVec3[T]()
    let iters = w.cosseratRods[ri].core.iterations
    for _ in 0 ..< iters:
      var e = 0
      while e < w.cosseratRods[ri].core.nElems:
        solveRodElement(w.cosseratRods[ri].core, e, invH2)
        e += 2
      e = 1
      while e < w.cosseratRods[ri].core.nElems:
        solveRodElement(w.cosseratRods[ri].core, e, invH2)
        e += 2
      solveRodPlanes(w.cosseratRods[ri].core)
      solveRodSelfContacts(w.cosseratRods[ri].core)
      for ai in 0 ..< w.cosseratRods[ri].attachments.len:
        solveRodAttachmentWorld(w, ri, ai, h, invH)
      solveRodWorldContacts(w, ri, h, invH)
    updateRodVelocities(w.cosseratRods[ri].core, invH)

# --- 3D Ship Propulsion & Maneuvering (Slice 58) ---

proc propulsionMarineIndex[T: SomeFloat](w: PhysicsWorld[T]; body: BodyHandle): int =
  for i in 0 ..< w.marineSystem.bodies.len:
    if w.marineSystem.bodies[i].body == body and w.marineSystem.bodies[i].active:
      return i
  -1

proc rebuildPropulsionLists[T: SomeFloat](w: var PhysicsWorld[T]) =
  var bodies = newSeq[BodyHandle](w.marineSystem.bodies.len)
  for i in 0 ..< bodies.len:
    bodies[i] = w.marineSystem.bodies[i].body
  w.propulsionSystem.rebuildPropulsionIndex(bodies)

proc attachPropeller*[T: SomeFloat](
  w: var PhysicsWorld[T]; body: BodyHandle; localPos, axis: Vec3[T];
  diameter, wP0, tP, xPdash: T; curve: PropellerCurve[T]; shaftTau: T = T(0)
): PropellerHandle =
  ## Attaches a propeller to a marine body. `axis` is the body-frame ahead thrust
  ## direction; thrust acts at `localPos` (relative to the CoM).
  if w.propulsionMarineIndex(body) < 0:
    raise newException(ValueError, "attachPropeller: body is not an active marine body")
  let al = length(axis)
  if not (al > T(0)) or not (diameter > T(0)):
    raise newException(ValueError, "attachPropeller: axis must be non-zero and diameter > 0")
  w.propulsionSystem.propellers.add(Propeller[T](
    body: body, localPos: localPos, axis: axis / al, diameter: diameter, wP0: wP0,
    tP: tP, xPdash: xPdash, curve: curve, shaftTau: max(T(0), shaftTau)))
  w.rebuildPropulsionLists()
  PropellerHandle(int32(w.propulsionSystem.propellers.len - 1))

proc attachRudder*[T: SomeFloat](
  w: var PhysicsWorld[T]; body: BodyHandle; prop: PropellerHandle; c: RudderMmgCoeffs[T];
  maxAngle: T = T(35.0 * PI / 180.0); maxRate: T = T(0)
): RudderHandle =
  ## Attaches an MMG rudder to a marine body, optionally linked to a propeller on
  ## the same body (`NoPropeller` for none). `maxRate` <= 0 means instantaneous.
  if w.propulsionMarineIndex(body) < 0:
    raise newException(ValueError, "attachRudder: body is not an active marine body")
  if prop != NoPropeller:
    let pi = int(int32(prop))
    if pi < 0 or pi >= w.propulsionSystem.propellers.len or w.propulsionSystem.propellers[pi].body != body:
      raise newException(ValueError, "attachRudder: propeller is not attached to this body")
  if not (maxAngle > T(0)):
    raise newException(ValueError, "attachRudder: maxAngle must be > 0")
  w.propulsionSystem.rudders.add(Rudder[T](
    body: body, prop: prop, coeffs: c, maxAngle: maxAngle, maxRate: max(T(0), maxRate)))
  w.rebuildPropulsionLists()
  RudderHandle(int32(w.propulsionSystem.rudders.len - 1))

proc attachHullMmg*[T: SomeFloat](
  w: var PhysicsWorld[T]; body: BodyHandle; c: HullMmgCoeffs[T]; fwdAxis, upAxis: Vec3[T]
) =
  ## Attaches MMG hull manoeuvring forces to a marine body. Lateral axis = up x fwd.
  ## Note: set the body's Morison surge/sway/yaw drag to zero to avoid double
  ## counting the MMG resistance R'_0 and the hull sway/yaw derivatives.
  if w.propulsionMarineIndex(body) < 0:
    raise newException(ValueError, "attachHullMmg: body is not an active marine body")
  let fl = length(fwdAxis)
  if not (fl > T(0)) or not (length(upAxis) > T(0)):
    raise newException(ValueError, "attachHullMmg: axes must be non-zero")
  let fwd = fwdAxis / fl
  var up = upAxis - fwd * dot(upAxis, fwd)
  let ul = length(up)
  if not (ul > T(1e-6)):
    raise newException(ValueError, "attachHullMmg: fwdAxis and upAxis must not be parallel")
  up = up / ul
  let lat = cross(up, fwd)
  let hi = w.propulsionSystem.findHullModel(body)
  if hi >= 0:
    w.propulsionSystem.hulls[hi].kind = hmMmg
    w.propulsionSystem.hulls[hi].coeffs = c
    w.propulsionSystem.hulls[hi].fwdAxis = fwd
    w.propulsionSystem.hulls[hi].upAxis = up
    w.propulsionSystem.hulls[hi].latAxis = lat
  else:
    w.propulsionSystem.hulls.add(HullModel[T](body: body, kind: hmMmg, coeffs: c,
      fwdAxis: fwd, upAxis: up, latAxis: lat))
  w.rebuildPropulsionLists()

proc attachHullCrossFlow*[T: SomeFloat](
  w: var PhysicsWorld[T]; body: BodyHandle; cd: T; nStrips: int
) =
  ## Enables optional cross-flow drag strips (uses lpp/draft of the body's MMG hull).
  if w.propulsionMarineIndex(body) < 0:
    raise newException(ValueError, "attachHullCrossFlow: body is not an active marine body")
  let hi = w.propulsionSystem.findHullModel(body)
  if hi < 0 or w.propulsionSystem.hulls[hi].kind != hmMmg:
    raise newException(ValueError, "attachHullCrossFlow: body has no MMG hull model (attachHullMmg first)")
  if nStrips <= 0:
    raise newException(ValueError, "attachHullCrossFlow: nStrips must be > 0")
  w.propulsionSystem.hulls[hi].hasCrossFlow = true
  w.propulsionSystem.hulls[hi].crossFlowCd = cd
  w.propulsionSystem.hulls[hi].nStrips = nStrips

proc setPropellerRps*[T: SomeFloat](w: var PhysicsWorld[T]; p: PropellerHandle; rps: T) =
  let i = int(int32(p))
  if i < 0 or i >= w.propulsionSystem.propellers.len: return
  w.propulsionSystem.propellers[i].cmdRps = rps

proc setRudderAngle*[T: SomeFloat](w: var PhysicsWorld[T]; r: RudderHandle; delta: T) =
  let i = int(int32(r))
  if i < 0 or i >= w.propulsionSystem.rudders.len: return
  w.propulsionSystem.rudders[i].cmdAngle = delta

func propellerThrust*[T: SomeFloat](w: PhysicsWorld[T]; p: PropellerHandle): T =
  let i = int(int32(p))
  if i < 0 or i >= w.propulsionSystem.propellers.len: return T(0)
  w.propulsionSystem.propellers[i].lastThrust

func propellerRps*[T: SomeFloat](w: PhysicsWorld[T]; p: PropellerHandle): T =
  let i = int(int32(p))
  if i < 0 or i >= w.propulsionSystem.propellers.len: return T(0)
  w.propulsionSystem.propellers[i].rps

func rudderAngle*[T: SomeFloat](w: PhysicsWorld[T]; r: RudderHandle): T =
  let i = int(int32(r))
  if i < 0 or i >= w.propulsionSystem.rudders.len: return T(0)
  w.propulsionSystem.rudders[i].angle

func rudderNormalForce*[T: SomeFloat](w: PhysicsWorld[T]; r: RudderHandle): T =
  let i = int(int32(r))
  if i < 0 or i >= w.propulsionSystem.rudders.len: return T(0)
  w.propulsionSystem.rudders[i].lastFN

func rudderInflow*[T: SomeFloat](w: PhysicsWorld[T]; r: RudderHandle): T =
  let i = int(int32(r))
  if i < 0 or i >= w.propulsionSystem.rudders.len: return T(0)
  w.propulsionSystem.rudders[i].lastUR

# --- 3D Dynamic Mooring Lines & Subsea Cables (Slice 56) ---

proc mooringBodyAnchorWorld[T: SomeFloat](
  w: PhysicsWorld[T]; body: BodyHandle; localAnchor: Vec3[T]
): tuple[p: Vec3[T], ok: bool, ib: int] =
  let ib = int(w.arena.denseIndex(body))
  if ib < 0: return (zeroVec3[T](), false, -1)
  let (bp, br, _) = liveBodyPoseForRod(w, ib)
  (bp + rotate(br, localAnchor), true, ib)

proc addMooringLine*[T: SomeFloat](
  w: var PhysicsWorld[T]; lt: MoorLineType[T]; nSegments: int; length: T;
  endA, endB: MooringEndDesc[T]
): int32 =
  ## Adds a mooring line. Each end is `moorFixed(pos)`, `moorBody(body, localAnchor)` or `moorFree()`.
  proc endWorld(w: PhysicsWorld[T]; e: MooringEndDesc[T]): tuple[p: Vec3[T], ok: bool] =
    if e.kind == meBody:
      let r = w.mooringBodyAnchorWorld(e.body, e.localAnchor)
      (r.p, r.ok)
    else:
      (e.pos, true)
  let pa = endWorld(w, endA)
  let pb = endWorld(w, endB)
  if not pa.ok or not pb.ok or nSegments < 1 or length <= T(0):
    return -1'i32
  var pbPos = pb.p
  if endB.kind == meFree and endA.kind == meFree and moorNorm(toMoor(pbPos - pa.p)) == T(0):
    pbPos = pa.p + vec3(length, T(0), T(0))
  var env = w.mooringSystem.env
  if w.mooringSystem.useMarineEnv and w.marineSystem.env.depth > T(0):
    env.waterY = w.marineSystem.env.waterY
    env.rho = w.marineSystem.env.rho
    env.g = w.marineSystem.env.g
    if env.seabedEnabled:
      env.seabedY = w.marineSystem.env.waterY - w.marineSystem.env.depth
  var line = initMoorLine(lt, nSegments, length, toMoor(pa.p), toMoor(pbPos), env)
  line.setMoorEndKinds(endA.kind, endB.kind)
  line.endA.localAnchor = toMoor(endA.localAnchor)
  line.endB.localAnchor = toMoor(endB.localAnchor)
  w.mooringSystem.lines.add(line)
  w.mooringSystem.endBodies.add((endA.body, endB.body))
  int32(w.mooringSystem.lines.len - 1)

proc setMooringNodeAttachment*[T: SomeFloat](
  w: var PhysicsWorld[T]; line: int32; node: int; extraMass, extraVol: T
) =
  if line < 0 or int(line) >= w.mooringSystem.lines.len: return
  setMoorNodeAttachment(w.mooringSystem.lines[line], node, extraMass, extraVol)

proc setMooringCurrent*[T: SomeFloat](w: var PhysicsWorld[T]; current: Vec3[T]) =
  w.mooringSystem.env.current = toMoor(current)

proc setMooringEnvironment*[T: SomeFloat](
  w: var PhysicsWorld[T]; waterY, rho, depth: T; seabedEnabled: bool; useMarineEnv = true; g: T = T(9.81)
) =
  let cur = w.mooringSystem.env.current
  w.mooringSystem.env = MoorEnv[T](waterY: waterY, rho: rho, g: g,
    seabedY: waterY - depth, seabedEnabled: seabedEnabled, current: cur)
  w.mooringSystem.useMarineEnv = useMarineEnv

func mooringSegmentTension*[T: SomeFloat](w: PhysicsWorld[T]; line: int32; e: int; h: T): T =
  if line < 0 or int(line) >= w.mooringSystem.lines.len: return T(0)
  segmentTension(w.mooringSystem.lines[line], e, h)

func mooringEndTension*[T: SomeFloat](w: PhysicsWorld[T]; line: int32; endB: bool): Vec3[T] =
  ## Force exerted by the line on the end (N), last substep.
  if line < 0 or int(line) >= w.mooringSystem.lines.len: return zeroVec3[T]()
  let ln = w.mooringSystem.lines[line]
  if endB: fromMoor(ln.endB.tension) else: fromMoor(ln.endA.tension)

func mooringFairleadTension*[T: SomeFloat](w: PhysicsWorld[T]; line: int32): T =
  ## Magnitude of the force exerted by the line on end B (fairlead).
  length(mooringEndTension(w, line, true))

func mooringNodePositions*[T: SomeFloat](w: PhysicsWorld[T]; line: int32): seq[Vec3[T]] =
  result = @[]
  if line < 0 or int(line) >= w.mooringSystem.lines.len: return
  let ln = w.mooringSystem.lines[line]
  for k in 0 .. ln.nSegments:
    result.add(fromMoor(nodeWorldPos(ln, k)))

proc solveMooringBodyEnd[T: SomeFloat](
  w: var PhysicsWorld[T]; li: int; endB: bool; env: MoorEnv[T]; h, invH: T
) =
  template ln: untyped = w.mooringSystem.lines[li]
  let n = ln.nSegments
  let k = if endB: n else: 0
  let body = if endB: w.mooringSystem.endBodies[li][1] else: w.mooringSystem.endBodies[li][0]
  let la = if endB: ln.endB.localAnchor else: ln.endA.localAnchor
  let ib = int(w.arena.denseIndex(body))
  if ib < 0: return
  let (bPos, bRot, invIW) = liveBodyPoseForRod(w, ib)
  let bInvM = if w.arena.sims[ib].kind == btDynamic: w.arena.sims[ib].invMass else: T(0)
  let rArm = rotate(bRot, fromMoor(la))
  let pWorld = bPos + rArm
  let pNode = fromMoor(ln.origin + ln.pos[k])
  let errP = pNode - pWorld
  if lengthSq(errP) > T(0):
    let mInv = nodeInvMassMatrix(ln, env, k)
    let rx = skew(rArm)
    var kMat = identity3[T]() * bInvM - rx * invIW * rx
    # add node inverse mass matrix (row-major array -> columns)
    let c0 = col(kMat, 0); let c1 = col(kMat, 1); let c2 = col(kMat, 2)
    kMat = mat3FromColumns(
      vec3(c0.x + mInv[0], c0.y + mInv[3], c0.z + mInv[6]),
      vec3(c1.x + mInv[1], c1.y + mInv[4], c1.z + mInv[7]),
      vec3(c2.x + mInv[2], c2.y + mInv[5], c2.z + mInv[8]))
    let imp = solveSpd3(kMat, -errP)
    let dNode = vec3(
      mInv[0] * imp.x + mInv[1] * imp.y + mInv[2] * imp.z,
      mInv[3] * imp.x + mInv[4] * imp.y + mInv[5] * imp.z,
      mInv[6] * imp.x + mInv[7] * imp.y + mInv[8] * imp.z)
    ln.pos[k] = ln.pos[k] + toMoor(dNode)
    if endB: ln.lambdaEndB = ln.lambdaEndB + toMoor(imp)
    else: ln.lambdaEndA = ln.lambdaEndA + toMoor(imp)
    if bInvM > T(0):
      let dpB = -imp * bInvM
      let dThB = invIW * cross(rArm, -imp)
      w.applyBodyPosCorrectionForRod(ib, dpB, dThB, invH)
  if endB: ln.endB.target = toMoor(pWorld - fromMoor(ln.origin))
  else: ln.endA.target = toMoor(pWorld - fromMoor(ln.origin))

proc refreshMooringBodyEnds[T: SomeFloat](w: var PhysicsWorld[T]; li: int) =
  template ln: untyped = w.mooringSystem.lines[li]
  for endB in [false, true]:
    let kind = if endB: ln.endB.kind else: ln.endA.kind
    if kind != meBody: continue
    let body = if endB: w.mooringSystem.endBodies[li][1] else: w.mooringSystem.endBodies[li][0]
    let la = if endB: ln.endB.localAnchor else: ln.endA.localAnchor
    let r = w.mooringBodyAnchorWorld(body, fromMoor(la))
    if not r.ok: continue
    let tl = toMoor(r.p - fromMoor(ln.origin))
    if endB: ln.endB.target = tl
    else: ln.endA.target = tl

proc finishMooringEndTensions[T: SomeFloat](w: var PhysicsWorld[T]; li: int; h: T) =
  template ln: untyped = w.mooringSystem.lines[li]
  let n = ln.nSegments
  let invH2 = T(1) / (h * h)
  # End A: segment 0 pulls node 0 toward node 1.
  block:
    case ln.endA.kind
    of meBody:
      ln.endA.tension = -ln.lambdaEndA * invH2
    of meFixed:
      let d = ln.pos[1] - ln.pos[0]
      let dl = moorNorm(d)
      ln.endA.tension = if dl > T(1e-15): (d / dl) * (ln.tensionLambda[0] * invH2) else: moorZero[T]()
    of meFree:
      ln.endA.tension = moorZero[T]()
  block:
    case ln.endB.kind
    of meBody:
      ln.endB.tension = -ln.lambdaEndB * invH2
    of meFixed:
      let d = ln.pos[n - 1] - ln.pos[n]
      let dl = moorNorm(d)
      ln.endB.tension = if dl > T(1e-15): (d / dl) * (ln.tensionLambda[n - 1] * invH2) else: moorZero[T]()
    of meFree:
      ln.endB.tension = moorZero[T]()

proc stepMooringSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances all active mooring lines by one substep h (post-solve subsystem,
  ## identical placement in serial, team and island-parallel kernels).
  if not w.mooringSystem.isActive() or h <= T(0): return
  let invH = T(1) / h
  let marineActive = w.marineSystem.isActive()
  var env = w.mooringSystem.env
  var tSample: T
  var useWaves = false
  if w.mooringSystem.useMarineEnv and (marineActive or w.marineSystem.env.depth > T(0) or w.marineSystem.env.nWaves > 0):
    if w.marineSystem.env.depth > T(0):
      env.waterY = w.marineSystem.env.waterY
      env.rho = w.marineSystem.env.rho
      env.g = w.marineSystem.env.g
      if env.seabedEnabled:
        env.seabedY = w.marineSystem.env.waterY - w.marineSystem.env.depth
    tSample = if marineActive: w.marineSystem.time - h else: w.mooringSystem.time
    useWaves = w.marineSystem.hasWaves()
  else:
    tSample = w.mooringSystem.time
  w.mooringSystem.lastSampleTime = tSample
  let grav = toMoor(w.cfg.gravity)
  for li in 0 ..< w.mooringSystem.lines.len:
    if not w.mooringSystem.lines[li].active: continue
    w.refreshMooringBodyEnds(li)
    template ln: untyped = w.mooringSystem.lines[li]
    ln.useFluidSamples = useWaves
    if useWaves:
      for k in 0 .. ln.nSegments:
        let pw = nodeWorldPos(ln, k)
        let kin = evalSeaKinematics(w.marineSystem, marVec3(pw.x, pw.y, pw.z), tSample, true)
        ln.fluidU[k] = moorVec3(kin.vel.x, kin.vel.y, kin.vel.z)
        ln.fluidDuDt[k] = moorVec3(kin.accel.x, kin.accel.y, kin.accel.z)
        ln.fluidEta[k] = kin.eta
    predictMoorNodes(ln, env, nil, tSample, h, grav)
    let iters = ln.iterations
    let nSeg = ln.nSegments
    for it in 0 ..< iters:
      when defined(cgReferenceKernels):
        var e = 0
        while e < nSeg:
          solveMoorSegmentEnv(ln, env, e, h)
          e += 2
        e = 1
        while e < nSeg:
          solveMoorSegmentEnv(ln, env, e, h)
          e += 2
      else:
        solveMoorSweepEnv(ln, env, h, 0, nSeg)
        solveMoorSweepEnv(ln, env, h, 1, nSeg)
      for k in 0 .. nSeg:
        solveMoorSeabed(ln, env, k)
      if ln.endA.kind == meBody: w.solveMooringBodyEnd(li, false, env, h, invH)
      else: discard solveMoorEndEnv(ln, env, false, h)
      if ln.endB.kind == meBody: w.solveMooringBodyEnd(li, true, env, h, invH)
      else: discard solveMoorEndEnv(ln, env, true, h)
    updateMoorVelocities(ln, h)
    w.finishMooringEndTensions(li, h)
  if not marineActive:
    w.mooringSystem.time += h
  inc w.mooringSystem.substepCount

# --- 3D Electromagnetics & Magneto-Mechanical World Coupling (Slice 44) ---

func emLivePose[T: SomeFloat](w: PhysicsWorld[T]; idx: int): tuple[pos: Vec3[T], rot: Quat[T]] {.inline.} =
  let posCur = w.arena.sims[idx].pos + w.arena.states[idx].deltaPos
  let dRot = w.arena.states[idx].deltaRotVec
  let rotCur =
    if lengthSq(dRot) > T(0):
      normalize(quatFromRotationVector(dRot) * w.arena.sims[idx].rot)
    else:
      w.arena.sims[idx].rot
  (pos: posCur, rot: rotCur)

func emLiveInvInertiaWorld[T: SomeFloat](w: PhysicsWorld[T]; idx: int; rotCur: Quat[T]): Mat3[T] {.inline.} =
  if w.arena.sims[idx].kind != btDynamic:
    return zeroMat3[T]()
  if lengthSq(w.arena.states[idx].deltaRotVec) > T(0):
    let d = w.arena.sims[idx].invInertiaBody
    let rMat = toMat3(rotCur)
    inertiaWorldInv(diagonalInertia(d.x, d.y, d.z), rMat)
  else:
    w.arena.sims[idx].invInertiaWorld

proc wakeAllEmDynamicBodies[T: SomeFloat](w: var PhysicsWorld[T]) =
  for i in 0 ..< w.emSystem.dipoles.len:
    if w.emSystem.dipoles[i].active:
      w.wakeBody(w.emSystem.dipoles[i].body)
  for i in 0 ..< w.emSystem.conductors.len:
    if w.emSystem.conductors[i].active:
      w.wakeBody(w.emSystem.conductors[i].body)
  for i in 0 ..< w.emSystem.loops.len:
    if w.emSystem.loops[i].active and w.emSystem.loops[i].body != InvalidBodyHandle:
      w.wakeBody(w.emSystem.loops[i].body)
  for i in 0 ..< w.emSystem.segments.len:
    if w.emSystem.segments[i].active and w.emSystem.segments[i].body != InvalidBodyHandle:
      w.wakeBody(w.emSystem.segments[i].body)
  for i in 0 ..< w.emSystem.sheets.len:
    if w.emSystem.sheets[i].active and w.emSystem.sheets[i].body != InvalidBodyHandle:
      w.wakeBody(w.emSystem.sheets[i].body)

proc addEmDipole*[T: SomeFloat](
  w: var PhysicsWorld[T];
  body: BodyHandle;
  momentLocal: Vec3[T];
  softening: T = T(0);
): int32 =
  let idx = int32(w.emSystem.dipoles.len)
  w.emSystem.dipoles.add(EmRigidDipole[T](
    body: body,
    momentLocal: momentLocal,
    softening: softening,
    active: true,
  ))
  w.wakeAllEmDynamicBodies()
  idx

proc setEmDipoleMoment*[T: SomeFloat](
  w: var PhysicsWorld[T];
  idx: int32;
  momentLocal: Vec3[T];
) =
  if idx >= 0 and int(idx) < w.emSystem.dipoles.len:
    w.emSystem.dipoles[idx].momentLocal = momentLocal
    w.wakeAllEmDynamicBodies()

proc addEmConductingSphere*[T: SomeFloat](
  w: var PhysicsWorld[T];
  body: BodyHandle;
  sigma, radius: T;
): int32 =
  let idx = int32(w.emSystem.conductors.len)
  w.emSystem.conductors.add(EmConductingSphere[T](
    body: body,
    sigma: sigma,
    radius: radius,
    active: true,
  ))
  w.wakeAllEmDynamicBodies()
  idx

proc addEmConductingSheet*[T: SomeFloat](
  w: var PhysicsWorld[T];
  point, normal: Vec3[T];
  v0: T;
  softening: T = T(0);
  body: BodyHandle = InvalidBodyHandle;
): int32 =
  let idx = int32(w.emSystem.sheets.len)
  w.emSystem.sheets.add(EmConductingSheet[T](
    body: body,
    localPoint: point,
    localNormal: normalize(normal),
    v0: v0,
    softening: softening,
    active: true,
  ))
  w.wakeAllEmDynamicBodies()
  idx

proc addEmCircularLoop*[T: SomeFloat](
  w: var PhysicsWorld[T];
  center, axis: Vec3[T];
  radius, current: T;
  body: BodyHandle = InvalidBodyHandle;
): int32 =
  let idx = int32(w.emSystem.loops.len)
  w.emSystem.loops.add(EmCircularLoop[T](
    body: body,
    localCenter: center,
    localAxis: normalize(axis),
    radius: radius,
    current: current,
    active: true,
  ))
  w.wakeAllEmDynamicBodies()
  idx

proc setEmLoopCurrent*[T: SomeFloat](
  w: var PhysicsWorld[T];
  idx: int32;
  current: T;
) =
  if idx >= 0 and int(idx) < w.emSystem.loops.len:
    w.emSystem.loops[idx].current = current
    w.wakeAllEmDynamicBodies()

proc addEmHelmholtzPair*[T: SomeFloat](
  w: var PhysicsWorld[T];
  center, axis: Vec3[T];
  radius, current: T;
  body: BodyHandle = InvalidBodyHandle;
): array[2, int32] =
  let specs = helmholtzPair(toEmVec3(center), toEmVec3(axis), radius, current)
  result[0] = w.addEmCircularLoop(fromEmVec3(specs[0].center), fromEmVec3(specs[0].axis), specs[0].radius, specs[0].current, body)
  result[1] = w.addEmCircularLoop(fromEmVec3(specs[1].center), fromEmVec3(specs[1].axis), specs[1].radius, specs[1].current, body)

proc addEmMaxwellGradientPair*[T: SomeFloat](
  w: var PhysicsWorld[T];
  center, axis: Vec3[T];
  radius, current: T;
  body: BodyHandle = InvalidBodyHandle;
): array[2, int32] =
  let specs = maxwellGradientPair(toEmVec3(center), toEmVec3(axis), radius, current)
  result[0] = w.addEmCircularLoop(fromEmVec3(specs[0].center), fromEmVec3(specs[0].axis), specs[0].radius, specs[0].current, body)
  result[1] = w.addEmCircularLoop(fromEmVec3(specs[1].center), fromEmVec3(specs[1].axis), specs[1].radius, specs[1].current, body)

proc addEmSolenoid*[T: SomeFloat](
  w: var PhysicsWorld[T];
  center, axis: Vec3[T];
  radius, length, current: T;
  turns: int;
  body: BodyHandle = InvalidBodyHandle;
): seq[int32] =
  let specs = solenoidLoops(toEmVec3(center), toEmVec3(axis), radius, length, current, turns)
  result = newSeqOfCap[int32](specs.len)
  for sp in specs:
    result.add(w.addEmCircularLoop(fromEmVec3(sp.center), fromEmVec3(sp.axis), sp.radius, sp.current, body))

proc addEmCurrentSegment*[T: SomeFloat](
  w: var PhysicsWorld[T];
  p0, p1: Vec3[T];
  current: T;
  coreRadius: T = T(0);
  body: BodyHandle = InvalidBodyHandle;
): int32 =
  let idx = int32(w.emSystem.segments.len)
  w.emSystem.segments.add(EmCurrentSegment[T](
    body: body,
    localP0: p0,
    localP1: p1,
    current: current,
    coreRadius: coreRadius,
    active: true,
  ))
  w.wakeAllEmDynamicBodies()
  idx

proc addEmChargedParticle*[T: SomeFloat](
  w: var PhysicsWorld[T];
  pos, vel: Vec3[T];
  qOverM: T;
  pusher: EmPusherKind = epBoris;
): int32 =
  let idx = int32(w.emSystem.particles.len)
  w.emSystem.particles.add(EmChargedParticle[T](
    pos: pos,
    vel: vel,
    qOverM: qOverM,
    pusher: pusher,
    active: true,
  ))
  idx

proc setEmUniformFields*[T: SomeFloat](
  w: var PhysicsWorld[T];
  B: Vec3[T];
  E: Vec3[T] = zeroVec3[T]();
) =
  w.emSystem.uniformB = B
  w.emSystem.uniformE = E
  w.wakeAllEmDynamicBodies()

proc evalEmFieldAndJacobian*[T: SomeFloat](
  w: PhysicsWorld[T];
  pos: Vec3[T];
  excludeBody: BodyHandle = InvalidBodyHandle;
): tuple[B: Vec3[T], J: Mat3[T]] =
  ## Evaluates total magnetic field B and field Jacobian J_B = grad(B) at world position pos
  ## from uniformB, all active circular loops, current segments, and rigid dipoles (excluding excludeBody).
  var bTot = toEmVec3(w.emSystem.uniformB)
  var jTot = zeroEmMat3[T]()
  let rEm = toEmVec3(pos)

  for i in 0 ..< w.emSystem.loops.len:
    let lp = w.emSystem.loops[i]
    if not lp.active or lp.current == T(0) or lp.radius <= T(0): continue
    var cWorld = lp.localCenter
    var aWorld = lp.localAxis
    if lp.body != InvalidBodyHandle:
      let dIdx = int(w.arena.denseIndex(lp.body))
      if dIdx < 0: continue
      let pose = w.emLivePose(dIdx)
      cWorld = pose.pos + rotate(pose.rot, lp.localCenter)
      aWorld = rotate(pose.rot, lp.localAxis)
    let (b, j) = biotSavartCircularLoopAndJacobian(rEm, toEmVec3(cWorld), toEmVec3(aWorld), lp.radius, lp.current)
    bTot = bTot + b
    jTot = jTot + j

  for i in 0 ..< w.emSystem.segments.len:
    let sg = w.emSystem.segments[i]
    if not sg.active or sg.current == T(0): continue
    var p0W = sg.localP0
    var p1W = sg.localP1
    if sg.body != InvalidBodyHandle:
      let dIdx = int(w.arena.denseIndex(sg.body))
      if dIdx < 0: continue
      let pose = w.emLivePose(dIdx)
      p0W = pose.pos + rotate(pose.rot, sg.localP0)
      p1W = pose.pos + rotate(pose.rot, sg.localP1)
    let (b, j) = biotSavartSegmentAndJacobian(rEm, toEmVec3(p0W), toEmVec3(p1W), sg.current, sg.coreRadius)
    bTot = bTot + b
    jTot = jTot + j

  for i in 0 ..< w.emSystem.dipoles.len:
    let dp = w.emSystem.dipoles[i]
    if not dp.active: continue
    if excludeBody != InvalidBodyHandle and dp.body == excludeBody: continue
    let dIdx = int(w.arena.denseIndex(dp.body))
    if dIdx < 0: continue
    let pose = w.emLivePose(dIdx)
    let mWorld = rotate(pose.rot, dp.momentLocal)
    let soft = max(dp.softening, w.emSystem.cfg.globalDipoleSoftening)
    let (b, j) = dipoleFieldAndJacobian(rEm, toEmVec3(pose.pos), toEmVec3(mWorld), soft)
    bTot = bTot + b
    jTot = jTot + j

  (B: fromEmVec3(bTot), J: fromEmMat3(jTot))


proc evalWorldWind[T: SomeFloat](w: var PhysicsWorld[T]; ai: int; p: Vec3[T]): Vec3[T] {.inline.} =
  result = evalAeroWind(w.aeroSystem, p)
  if w.numerical.cfg.policy != npLegacyOff and not allFinite3(result.x, result.y, result.z):
    let component = if not isFiniteBits(result.x): 1'u64 elif not isFiniteBits(result.y): 2'u64 else: 3'u64
    recordMinKey(w.numerical.callbackKey, callbackEventKey(1, ai, 0, component))
    result = zeroVec3[T]()

proc evalWorldFriction[T: SomeFloat](w: var PhysicsWorld[T]; ia, ib: int32): T {.inline.} =
  result = w.pairFrictionOverride(ia, ib, w.arena.sims[ia].friction, w.arena.sims[ib].friction, w.pairFrictionUserPtr)
  if w.numerical.cfg.policy != npLegacyOff and not isFiniteBits(result):
    recordMinKey(w.numerical.callbackKey, callbackEventKey(2, int(ia), int(ib), 0))
    result = T(-1)

template withWorkerCollisionSink(w: untyped; worldPtr: untyped; body: untyped) =
  block:
    var numericalPrevious: ptr Atomic[uint64]
    if worldPtr[].numerical.cfg.policy != npLegacyOff:
      numericalPrevious = swapCollisionSink(addr worldPtr[].numerical.collisionKey)
    else:
      numericalPrevious = swapCollisionSink(nil)
    try:
      body
    finally:
      discard swapCollisionSink(numericalPrevious)

proc stepAeroSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances 3D aerodynamics (lifting surfaces, BEMT rotors, spheres/Magnus) by one substep h.
  ## Applies velocity impulses directly (never via force accumulator, avoiding substep scaling).
  ## Zero steady-state heap allocations; deterministic attachment-insertion order.
  if not w.aeroSystem.isActive() or h <= T(0.0):
    return

  let nAtt = w.aeroSystem.attachments.len
  if w.aeroSystem.scratchDenseIdx.len < nAtt:
    w.aeroSystem.scratchDenseIdx.setLen(nAtt)
    w.aeroSystem.scratchForce.setLen(nAtt)
    w.aeroSystem.scratchTorque.setLen(nAtt)
    w.aeroSystem.scratchRot.setLen(nAtt)

  for ai in 0 ..< nAtt:
    w.aeroSystem.scratchDenseIdx[ai] = -1'i32
    if not w.aeroSystem.attachments[ai].active:
      continue
    let body = w.aeroSystem.attachments[ai].body
    let dIdx = w.arena.denseIndex(body)
    if dIdx < 0:
      continue
    let idx = int(dIdx)
    if w.arena.sims[idx].kind != btDynamic:
      continue

    let pose = w.emLivePose(idx)
    let pos = pose.pos
    let rot = pose.rot
    let vel = w.arena.states[idx].linVel
    let omg = w.arena.states[idx].angVel
    let qinv = conj(rot)

    var fTot = zeroVec3[T]()
    var tTot = zeroVec3[T]()

    case w.aeroSystem.attachments[ai].kind
    of akLiftingSurface:
      let a = addr w.aeroSystem.attachments[ai]
      let ex = rotate(rot, vec3(T(1.0), T(0.0), T(0.0)))
      let ey = rotate(rot, vec3(T(0.0), T(1.0), T(0.0)))
      let ez = rotate(rot, vec3(T(0.0), T(0.0), T(1.0)))
      let ns = max(a[].nStrips, 1)
      let dz = a[].span / T(ns)
      let hasDihedral = abs(a[].dihedral) > T(1e-9)
      let cDih = if hasDihedral: cos(a[].dihedral) else: T(1.0)
      let sDih = if hasDihedral: sin(a[].dihedral) else: T(0.0)
      for i in 0 ..< ns:
        let z = -T(0.5) * a[].span + (T(i) + T(0.5)) * dz
        var rWorld: Vec3[T]
        var eyStrip, ezStrip: Vec3[T]
        if hasDihedral:
          let sgn = if z >= T(0.0): T(1.0) else: T(-1.0)
          rWorld = ez * (z * cDih) + ey * (abs(z) * sDih)
          eyStrip = ey * cDih - ez * (sgn * sDih)
          ezStrip = ez * cDih + ey * (sgn * sDih)
        else:
          rWorld = ez * z
          eyStrip = ey
          ezStrip = ez
        let pWorld = pos + rWorld
        let vPoint = vel + cross(omg, rWorld)
        let wv = evalWorldWind(w, ai, pWorld) - vPoint
        let v2 = dot(wv, wv)
        if v2 < T(1e-10):
          continue
        let wc = dot(wv, ex)
        let wn = dot(wv, eyStrip)
        let alpha = arctan2(wn, -wc) + a[].incidence + a[].controlDeflection
        var pol = evalAirfoil360(a[].polar, alpha)
        if a[].wagner and i < a[].wagY1.len:
          let ds = T(2.0) * sqrt(v2) * h / max(a[].chord, T(1e-6))
          var wst = WagnerState[T](y1: a[].wagY1[i], y2: a[].wagY2[i])
          let aEff = stepWagner(wst, alpha, ds)
          a[].wagY1[i] = wst.y1
          a[].wagY2[i] = wst.y2
          if abs(alpha) < a[].polar.alphaStall:
            let ratio = if abs(alpha) > T(1e-6): aEff / alpha else: T(1.0)
            pol.cl = pol.cl * ratio
        let sigma =
          if a[].groundEffect:
            wieselsbergerGroundFactor((pWorld.y - w.aeroSystem.groundY) / max(a[].span, T(1e-6)))
          else:
            T(1.0)
        let cd = stripDrag(a[].polar, alpha, pol.cl, pol.cd, sigma)
        let props = evalAeroFluidProps(w.aeroSystem, pWorld.y)
        let qS = T(0.5) * props.rho * v2 * a[].chord * dz
        let invV = T(1.0) / sqrt(v2)
        let dragDir = wv * invV
        var f = dragDir * (qS * cd)
        var liftDir = cross(wv, ezStrip)
        let ll = length(liftDir)
        if ll > T(1e-9):
          liftDir = liftDir * (T(1.0) / ll)
          if dot(liftDir, eyStrip) < T(0.0) and abs(alpha) < T(0.5 * PI):
            liftDir = liftDir * T(-1.0)
          f = f + liftDir * (qS * pol.cl)
        fTot = fTot + f
        tTot = tTot + cross(rWorld, f) + ezStrip * (qS * a[].chord * pol.cm)

      if a[].tailArea > T(0.0):
        let rTail = ex * (-a[].tailArm)
        let pTail = pos + rTail
        let vPoint = vel + cross(omg, rTail)
        let wv = evalWorldWind(w, ai, pTail) - vPoint
        let v2 = dot(wv, wv)
        if v2 > T(1e-10):
          let alphaT = arctan2(dot(wv, ey), -dot(wv, ex)) + a[].tailIncidence
          let clTail = a[].tailSlope * alphaT
          let props = evalAeroFluidProps(w.aeroSystem, pTail.y)
          let qS = T(0.5) * props.rho * v2 * a[].tailArea
          let invV = T(1.0) / sqrt(v2)
          var f = (wv * invV) * (qS * (T(0.01) + clTail * clTail / T(12.0)))
          var liftDir = cross(wv, ez)
          let ll = length(liftDir)
          if ll > T(1e-9):
            liftDir = liftDir * (T(1.0) / ll)
            if dot(liftDir, ey) < T(0.0) and abs(alphaT) < T(0.5 * PI):
              liftDir = liftDir * T(-1.0)
            f = f + liftDir * (qS * clTail)
          fTot = fTot + f
          tTot = tTot + cross(rTail, f)

    of akRotor:
      let a = addr w.aeroSystem.attachments[ai]
      let rHubWorld = rotate(rot, a[].hubOffset)
      let hub = pos + rHubWorld
      let vHub = vel + cross(omg, rHubWorld)
      let vRel = vHub - evalWorldWind(w, ai, hub)
      let vBody = rotate(qinv, vRel)
      let eShaft = a[].shaftAxis
      let vzAxial = dot(vBody, eShaft)
      let vInPlane = vBody - eShaft * vzAxial
      let vx = length(vInPlane)
      let props = evalAeroFluidProps(w.aeroSystem, hub.y)
      let loads = solveRotor(a[].rotor, a[].omega, vx, vzAxial, props.rho)
      var thrust = loads.thrust
      if a[].groundEffect:
        thrust = thrust * cheesemanBennettRatio(a[].rotor.radius, hub.y - w.aeroSystem.groundY)
      var eFwd: Vec3[T]
      if vx > T(1e-9):
        eFwd = vInPlane * (T(1.0) / vx)
      else:
        let refVec = if abs(eShaft.x) < T(0.9): vec3(T(1.0), T(0.0), T(0.0)) else: vec3(T(0.0), T(0.0), T(1.0))
        let perp = refVec - eShaft * dot(refVec, eShaft)
        eFwd = perp * (T(1.0) / max(length(perp), T(1e-9)))
      let eRight = cross(eFwd, eShaft)
      let spinSign = if a[].omega >= T(0.0): T(1.0) else: T(-1.0)
      let fBody = eShaft * thrust - eFwd * loads.hForce + eRight * loads.yForce
      let tBody = eShaft * (-spinSign * loads.torque) - eFwd * loads.rollMoment - eRight * loads.pitchMoment
      a[].lastVi = loads.vi
      a[].lastThrust = thrust
      a[].lastTorque = loads.torque
      let fWorld = rotate(rot, fBody)
      fTot = fWorld
      tTot = rotate(rot, tBody) + cross(rHubWorld, fWorld)

    of akSphere:
      let a = addr w.aeroSystem.attachments[ai]
      let wv = vel - evalWorldWind(w, ai, pos)
      let sp = length(wv)
      if sp >= T(1e-9):
        let props = evalAeroFluidProps(w.aeroSystem, pos.y)
        let re = props.rho * sp * T(2.0) * a[].radius / max(props.dynViscosity, T(1e-12))
        let cd = morrisonSphereCd(re)
        let area = T(PI) * a[].radius * a[].radius
        var f = wv * (-T(0.5) * props.rho * cd * area * sp)
        if a[].magnus:
          let wl = length(omg)
          if wl > T(1e-9):
            let sr = a[].radius * wl / sp
            let cl = baseballLiftCl(sr)
            let dir = cross(omg, wv)
            let dl = length(dir)
            if dl > T(1e-12):
              f = f + dir * (T(0.5) * props.rho * area * cl * sp * sp / dl)
        fTot = f

    w.aeroSystem.scratchDenseIdx[ai] = dIdx
    w.aeroSystem.scratchForce[ai] = fTot
    w.aeroSystem.scratchTorque[ai] = tTot
    w.aeroSystem.scratchRot[ai] = rot

  for ai in 0 ..< w.aeroSystem.attachments.len:
    let dIdx = w.aeroSystem.scratchDenseIdx[ai]
    if dIdx < 0:
      continue
    let idx = int(dIdx)
    let fTot = w.aeroSystem.scratchForce[ai]
    let tTot = w.aeroSystem.scratchTorque[ai]
    let hasF = lengthSq(fTot) > T(0.0)
    let hasT = lengthSq(tTot) > T(0.0)
    if hasF or hasT:
      if w.arena.isSleeping(idx):
        w.wakeIslandOf(idx)
      if hasF:
        w.arena.states[idx].linVel = w.arena.states[idx].linVel + fTot * (w.arena.states[idx].invMass * h)
      if hasT:
        let iI = w.emLiveInvInertiaWorld(idx, w.aeroSystem.scratchRot[ai])
        w.arena.states[idx].angVel = w.arena.states[idx].angVel + (iI * tTot) * h

  w.aeroSystem.time += h

# --- 3D Vehicle Dynamics, Pacejka Tires & Terramechanics World Coupling (Slice 50) ---

type
  WheelRayHit*[T: SomeFloat] = object
    hit*: bool
    body*: BodyHandle
    denseIdx*: int32
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  WheelRayCtx[T: SomeFloat] = object
    worldPtr: ptr PhysicsWorld[T]
    origin: Vec3[T]
    dir: Vec3[T]
    ignoreBody: BodyHandle
    best: WheelRayHit[T]

proc wheelRayCb[T: SomeFloat](userId: int32; curMax: T; ctxPtr: pointer): T {.nimcall, gcsafe.} =
  let ctx = cast[ptr WheelRayCtx[T]](ctxPtr)
  let w = ctx.worldPtr
  let idx = int(userId)
  let sim = unsafeAddr w[].arena.sims[idx]
  if sim[].isSensor or sim[].handle == ctx.ignoreBody:
    return curMax
  let xf =
    if sim[].kind == btDynamic:
      let p = emLivePose(w[], idx)
      transform(p.rot, p.pos)
    else:
      transform(sim[].rot, sim[].pos)
  case sim[].colliderKind
  of ckConvex:
    let h = raycastShape(ctx.origin, ctx.dir, sim[].shape, xf, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction, point: h.point, normal: h.normal,
      )
      return h.fraction
  of ckTriMesh:
    let invXf = inverse(xf)
    let lOrig = transformPoint(invXf, ctx.origin)
    let lDir = transformVector(invXf, ctx.dir)
    let h = raycastTriMesh(w[].staticMeshes[int(sim[].staticColliderIdx)], lOrig, lDir, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction,
        point: transformPoint(xf, h.point),
        normal: normalizeSafe(transformVector(xf, h.normal)),
      )
      return h.fraction
  of ckHeightField:
    let invXf = inverse(xf)
    let lOrig = transformPoint(invXf, ctx.origin)
    let lDir = transformVector(invXf, ctx.dir)
    let h = raycastHeightField(w[].heightFields[int(sim[].staticColliderIdx)], lOrig, lDir, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction,
        point: transformPoint(xf, h.point),
        normal: normalizeSafe(transformVector(xf, h.normal)),
      )
      return h.fraction
  of ckCompound:
    let h = raycastCompound(w[].compounds[int(sim[].staticColliderIdx)], xf, ctx.origin, ctx.dir, curMax)
    if h.hit and h.fraction < ctx.best.fraction:
      ctx.best = WheelRayHit[T](
        hit: true, body: sim[].handle, denseIdx: userId,
        fraction: h.fraction, point: h.point, normal: h.normal,
      )
      return h.fraction
  curMax

proc wheelRaycastNoAlloc*[T: SomeFloat](
  w: PhysicsWorld[T];
  origin, dir: Vec3[T];
  maxFraction: T;
  ignoreBody: BodyHandle;
): WheelRayHit[T] =
  ## Zero-allocation broadphase + narrowphase wheel raycast skipping sensors and ignoreBody.
  var ctx = WheelRayCtx[T](
    worldPtr: unsafeAddr w,
    origin: origin,
    dir: dir,
    ignoreBody: ignoreBody,
    best: WheelRayHit[T](hit: false, body: InvalidBodyHandle, denseIdx: -1'i32, fraction: maxFraction),
  )
  raycastNoAlloc(w.bvh, origin, dir, maxFraction, wheelRayCb[T], addr ctx)
  ctx.best

proc addVehicle*[T: SomeFloat](w: var PhysicsWorld[T]; vehicle: Vehicle[T]): int32 =
  var v = vehicle
  if v.states.len != v.wheels.len:
    v.states.setLen(v.wheels.len)
  let nW = v.wheels.len
  if w.vehicleSystem.scratchDriveTau.len < nW:
    w.vehicleSystem.scratchDriveTau.setLen(nW)
    w.vehicleSystem.scratchBrakeTau.setLen(nW)
    w.vehicleSystem.scratchWheelForce.setLen(nW)
  let idx = int32(w.vehicleSystem.vehicles.len)
  w.vehicleSystem.vehicles.add(v)
  idx

proc setVehicleControls*[T: SomeFloat](
  w: var PhysicsWorld[T];
  vIdx: int32;
  controls: VehicleControls[T];
) =
  if vIdx < 0 or int(vIdx) >= w.vehicleSystem.vehicles.len:
    return
  let prev = w.vehicleSystem.vehicles[int(vIdx)].controls
  w.vehicleSystem.vehicles[int(vIdx)].controls = controls
  if abs(controls.throttle) > T(1e-6) or abs(controls.steerAngle - prev.steerAngle) > T(1e-6):
    let dIdx = int(w.arena.denseIndex(w.vehicleSystem.vehicles[int(vIdx)].chassis))
    if dIdx >= 0 and w.arena.isSleeping(dIdx):
      w.wakeIslandOf(dIdx)

proc registerBodySoil*[T: SomeFloat](
  w: var PhysicsWorld[T];
  body: BodyHandle;
  soil: SoilParams[T];
) =
  for i in 0 ..< w.vehicleSystem.soils.len:
    if w.vehicleSystem.soils[i].body == body:
      w.vehicleSystem.soils[i].soil = soil
      return
  w.vehicleSystem.soils.add(BodySoilEntry[T](body: body, soil: soil))

proc makeFourWheelVehicle*[T: SomeFloat](
  w: var PhysicsWorld[T];
  pos: Vec3[T];
  mass: T = T(1500.0);
  kSusp: T = T(28000.0);
  cSusp: T = T(3200.0);
  arbK: T = T(0.0);
  tireF: PacejkaParams[T] = defaultPassengerTire[T]();
  tireR: PacejkaParams[T] = defaultPassengerTire[T]();
  wheelInertia: T = T(1.2);
  wheelbase: T = T(2.70);
  trackWidth: T = T(1.60);
  wheelRadius: T = T(0.32);
  wheelWidth: T = T(0.22);
  restLength: T = T(0.55);
  minLength: T = T(0.10);
  hardpointY: T = T(-0.15);
  chassisHalfExtents: Vec3[T] = zeroVec3[T]();
  awd: bool = false;
): int32 =
  ## Convenience builder for a standard 4-wheel 3D vehicle registered in w.vehicleSystem.
  let halfExt = if lengthSq(chassisHalfExtents) > T(0.0): chassisHalfExtents else: vec3(T(2.1), T(0.4), T(0.85))
  let chassisShape = boxShape(halfExt)
  var def = defaultBodyDef[T](chassisShape, btDynamic, pos = pos, mass = mass)
  def.linDamping = T(0.0)
  def.angDamping = T(0.0)
  let hChassis = w.createBody(def)

  let halfL = T(0.5) * wheelbase
  let halfT = T(0.5) * trackWidth
  let hps = [
    vec3( halfL, hardpointY, -halfT), # 0: FL
    vec3( halfL, hardpointY,  halfT), # 1: FR
    vec3(-halfL, hardpointY, -halfT), # 2: RL
    vec3(-halfL, hardpointY,  halfT), # 3: RR
  ]
  var wheels = newSeq[WheelConfig[T]](4)
  for i in 0 ..< 4:
    let tp = if i < 2: tireF else: tireR
    wheels[i] = WheelConfig[T](
      hardpointLocal: hps[i],
      suspDirLocal: vec3(T(0.0), T(-1.0), T(0.0)),
      restLength: restLength,
      minLength: minLength,
      radius: wheelRadius,
      width: wheelWidth,
      inertia: wheelInertia,
      springK: kSusp,
      bumpDamp: cSusp,
      reboundDamp: cSusp,
      bumpStopK: T(200_000.0),
      camberAngle: T(0.0),
      tire: tp,
      clampEllipse: true,
    )
  let axles = @[
    AxleConfig[T](
      leftWheel: 0, rightWheel: 1, antiRollK: arbK,
      diffKind: dkOpen, steerEnabled: true, ackermannFactor: T(1.0),
      driveRatio: if awd: T(0.5) else: T(0.0), brakeRatio: T(0.6), handbrakeRatio: T(0.0),
    ),
    AxleConfig[T](
      leftWheel: 2, rightWheel: 3, antiRollK: arbK,
      diffKind: dkLimitedSlip, diffLockFactor: T(50.0),
      steerEnabled: false, ackermannFactor: T(0.0),
      driveRatio: if awd: T(0.5) else: T(1.0), brakeRatio: T(0.4), handbrakeRatio: T(1.0),
    ),
  ]
  let v = Vehicle[T](
    chassis: hChassis,
    wheelbase: wheelbase,
    wheels: wheels,
    states: newSeq[WheelState[T]](4),
    axles: axles,
    controls: VehicleControls[T](
      maxDriveTorque: T(1600.0),
      maxBrakeTorque: T(4500.0),
      maxHandbrakeTorque: T(3500.0),
    ),
  )
  w.addVehicle(v)

type
  WheelKinematics[T: SomeFloat] = object
    n, eX, eZ, rPatch: Vec3[T]
    fz, vx, vz: T
    soilIdx: int

func wheelContactKinematics[T: SomeFloat](
  w: PhysicsWorld[T]; vi, i, dIdx: int; h: T;
  pos: Vec3[T]; rot: Quat[T]; chassisFwd, linVel, angVel: Vec3[T]
): WheelKinematics[T] {.inline.} =
  ## Shared, side-effect-free contact kinematics for the drivetrain pre-pass and final wheel pass.
  let wc = unsafeAddr w.vehicleSystem.vehicles[vi].wheels[i]
  let ws = unsafeAddr w.vehicleSystem.vehicles[vi].states[i]
  let nSoils = w.vehicleSystem.soils.len
  let n = ws[].contactNormal
  let dirWorld = normalizeSafe(rotate(rot, wc[].suspDirLocal))
  let cosSlope = max(T(0.0), dot(-dirWorld, n))
  let fz = ws[].suspForce * cosSlope
  if fz <= T(1e-9):
    return WheelKinematics[T](n: n, fz: fz, soilIdx: -1)

  let qSteer = quatFromAxisAngle(n, ws[].steerAngle)
  let rawFwd = rotate(qSteer, chassisFwd)
  var eX = rawFwd - n * dot(rawFwd, n)
  let eXLen = length(eX)
  if eXLen > T(1e-6):
    eX = eX * (T(1.0) / eXLen)
  else:
    eX = vec3(T(1.0), T(0.0), T(0.0))
  let eZ = normalizeSafe(cross(eX, n))

  let rPatch = ws[].contactPoint - pos
  let vBodyPreGrav = linVel - w.cfg.gravity * (w.arena.sims[dIdx].gravityScale * h)
  let vPatch = vBodyPreGrav + cross(angVel, rPatch)
  var vGnd = zeroVec3[T]()
  if ws[].groundDenseIdx >= 0 and w.arena.sims[int(ws[].groundDenseIdx)].kind == btDynamic:
    let gIdx = int(ws[].groundDenseIdx)
    let gPose = emLivePose(w, gIdx)
    vGnd = w.arena.states[gIdx].linVel + cross(w.arena.states[gIdx].angVel, ws[].contactPoint - gPose.pos)
  let vRel = vPatch - vGnd
  let vx = dot(vRel, eX)
  let vz = dot(vRel, eZ)

  var soilIdx = -1
  for si in 0 ..< nSoils:
    if w.vehicleSystem.soils[si].body == ws[].groundBody:
      soilIdx = si
      break

  WheelKinematics[T](n: n, eX: eX, eZ: eZ, rPatch: rPatch, fz: fz, vx: vx, vz: vz, soilIdx: soilIdx)

func groundScaledTire[T: SomeFloat](w: PhysicsWorld[T]; tire: PacejkaParams[T]; groundIdx: int32): PacejkaParams[T] {.inline.} =
  result = tire
  if groundIdx >= 0:
    let mu = max(T(0), w.arena.sims[int(groundIdx)].friction)
    result.pDx1 *= mu
    result.pDx2 *= mu
    result.pDy1 *= mu
    result.pDy2 *= mu
    result.cLowX *= mu
    result.cLowY *= mu

proc solveVehicleDrivetrain[T: SomeFloat](w: var PhysicsWorld[T]; vi, dIdx: int; h: T;
  pos: Vec3[T]; rot: Quat[T]; chassisFwd, linVel, angVel: Vec3[T])
proc finishVehicleDrivetrain[T: SomeFloat](w: var PhysicsWorld[T]; vi: int; h, forwardSpeed: T)
proc applyVehicleAeroDrag[T: SomeFloat](w: var PhysicsWorld[T]; vi, dIdx: int; h: T; initialVel, chassisWheelForce: Vec3[T])

proc stepVehiclesSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances all registered 3D vehicles by one substep h with zero steady-state heap allocations.
  ## Enforces parked-vehicle sleep, dynamic-ground wake, arbitrary wheel count scratch buffers,
  ## gravity-agnostic carcass damping, and exact Newton-III reaction impulses.
  if not w.vehicleSystem.isActive() or h <= T(0.0):
    return

  let gMag = max(length(w.cfg.gravity), T(0.1))
  let nVeh = w.vehicleSystem.vehicles.len

  for vi in 0 ..< nVeh:
    let chassis = w.vehicleSystem.vehicles[vi].chassis
    let dIdx = int(w.arena.denseIndex(chassis))
    if dIdx < 0 or w.arena.sims[dIdx].kind != btDynamic:
      continue

    # Parked-vehicle sleep policy (Note 199 §1.2)
    if w.arena.isSleeping(dIdx):
      if abs(w.vehicleSystem.vehicles[vi].controls.throttle) > T(1e-6):
        w.wakeIslandOf(dIdx)
      else:
        continue

    let nW = w.vehicleSystem.vehicles[vi].wheels.len
    if nW == 0:
      continue
    if w.vehicleSystem.scratchDriveTau.len < nW:
      w.vehicleSystem.scratchDriveTau.setLen(nW)
      w.vehicleSystem.scratchBrakeTau.setLen(nW)
      w.vehicleSystem.scratchWheelForce.setLen(nW)
    for i in 0 ..< nW:
      w.vehicleSystem.scratchDriveTau[i] = T(0.0)
      w.vehicleSystem.scratchBrakeTau[i] = T(0.0)
      w.vehicleSystem.scratchWheelForce[i] = zeroVec3[T]()

    let pose = emLivePose(w, dIdx)
    let pos = pose.pos
    let rot = pose.rot
    let linVel = w.arena.states[dIdx].linVel
    let angVel = w.arena.states[dIdx].angVel

    # --- Pass 1: Zero-alloc Wheel Raycasts & Asymmetric Suspension + Bump-Stops ---
    for i in 0 ..< nW:
      let wc = unsafeAddr w.vehicleSystem.vehicles[vi].wheels[i]
      let ws = addr w.vehicleSystem.vehicles[vi].states[i]
      let wasContact = ws[].inContact
      let hpWorld = pos + rotate(rot, wc[].hardpointLocal)
      let dirWorld = normalizeSafe(rotate(rot, wc[].suspDirLocal))
      let rayLen = wc[].restLength + wc[].radius
      let hit = wheelRaycastNoAlloc(w, hpWorld, dirWorld * rayLen, T(1.0), chassis)
      if hit.hit:
        let hitDist = hit.fraction * rayLen
        let curLen = hitDist - wc[].radius
        let comp = max(T(0.0), wc[].restLength - curLen)
        let compVel = if wasContact: (comp - ws[].compression) / h else: T(0.0)
        var fSusp = suspensionSpringDamper(comp, compVel, wc[].springK, wc[].bumpDamp, wc[].reboundDamp)
        if curLen < wc[].minLength:
          let xBs = wc[].minLength - curLen
          fSusp += wc[].bumpStopK * xBs
        ws[].inContact = true
        ws[].groundBody = hit.body
        ws[].groundDenseIdx = hit.denseIdx
        ws[].contactPoint = hit.point
        ws[].contactNormal = hit.normal
        ws[].compression = comp
        ws[].compressionVel = compVel
        ws[].suspForce = max(T(0.0), fSusp)
      else:
        ws[].inContact = false
        ws[].groundBody = InvalidBodyHandle
        ws[].groundDenseIdx = -1'i32
        ws[].compression = T(0.0)
        ws[].compressionVel = T(0.0)
        ws[].suspForce = T(0.0)
        ws[].normalLoad = T(0.0)
        ws[].fx = T(0.0)
        ws[].fy = T(0.0)
        ws[].mz = T(0.0)
        ws[].sinkage = T(0.0)
        let decay = exp(-h * T(10.0))
        ws[].transient.u *= decay
        ws[].transient.v *= decay

    # --- Pass 2: Anti-Roll Bars, Ackermann Steering & Differential Torques ---
    for i in 0 ..< nW:
      w.vehicleSystem.vehicles[vi].states[i].steerAngle = T(0.0)

    let nAx = w.vehicleSystem.vehicles[vi].axles.len
    let ctrl = w.vehicleSystem.vehicles[vi].controls
    let wb = max(w.vehicleSystem.vehicles[vi].wheelbase, T(0.5))
    for ai in 0 ..< nAx:
      let ax = unsafeAddr w.vehicleSystem.vehicles[vi].axles[ai]
      let li = ax[].leftWheel
      let ri = ax[].rightWheel
      if li < 0 or ri < 0 or li >= nW or ri >= nW:
        continue
      if ax[].antiRollK > T(0.0) and
         (w.vehicleSystem.vehicles[vi].states[li].inContact or w.vehicleSystem.vehicles[vi].states[ri].inContact):
        let fArb = ax[].antiRollK * (
          w.vehicleSystem.vehicles[vi].states[li].compression -
          w.vehicleSystem.vehicles[vi].states[ri].compression
        )
        if w.vehicleSystem.vehicles[vi].states[li].inContact:
          w.vehicleSystem.vehicles[vi].states[li].suspForce =
            max(T(0.0), w.vehicleSystem.vehicles[vi].states[li].suspForce + fArb)
        if w.vehicleSystem.vehicles[vi].states[ri].inContact:
          w.vehicleSystem.vehicles[vi].states[ri].suspForce =
            max(T(0.0), w.vehicleSystem.vehicles[vi].states[ri].suspForce - fArb)
      if ax[].steerEnabled:
        let track = abs(
          w.vehicleSystem.vehicles[vi].wheels[ri].hardpointLocal.z -
          w.vehicleSystem.vehicles[vi].wheels[li].hardpointLocal.z
        )
        let (dL, dR) = evalAckermann(ctrl.steerAngle, wb, track, ax[].ackermannFactor)
        w.vehicleSystem.vehicles[vi].states[li].steerAngle = dL
        w.vehicleSystem.vehicles[vi].states[ri].steerAngle = dR
      if not w.vehicleSystem.vehicles[vi].drivetrain.enabled:
        let totalDrive = ctrl.throttle * ctrl.maxDriveTorque * ax[].driveRatio
        let (tL, tR) = evalDifferential(
          ax[].diffKind, totalDrive,
          w.vehicleSystem.vehicles[vi].states[li].omega,
          w.vehicleSystem.vehicles[vi].states[ri].omega,
          ax[].diffLockFactor, ax[].torsenBias,
        )
        w.vehicleSystem.scratchDriveTau[li] += tL
        w.vehicleSystem.scratchDriveTau[ri] += tR
      let bAxle = ctrl.brake * ctrl.maxBrakeTorque * ax[].brakeRatio +
                  ctrl.handbrake * ctrl.maxHandbrakeTorque * ax[].handbrakeRatio
      w.vehicleSystem.scratchBrakeTau[li] += T(0.5) * bAxle
      w.vehicleSystem.scratchBrakeTau[ri] += T(0.5) * bAxle

    # --- Pass 3: Pacejka / Bekker-Wong-Reece Forces, Wheel Spin & Newton-III Ground Reactions ---
    var fChassis = zeroVec3[T]()
    var tChassis = zeroVec3[T]()
    let chassisFwd = normalizeSafe(rotate(rot, vec3(T(1.0), T(0.0), T(0.0))))
    let nSoils = w.vehicleSystem.soils.len

    let drivetrainOn = w.vehicleSystem.vehicles[vi].drivetrain.enabled
    if drivetrainOn:
      solveVehicleDrivetrain(w, vi, dIdx, h, pos, rot, chassisFwd, linVel, angVel)

    for i in 0 ..< nW:
      let wc = unsafeAddr w.vehicleSystem.vehicles[vi].wheels[i]
      let ws = addr w.vehicleSystem.vehicles[vi].states[i]
      let dTau = w.vehicleSystem.scratchDriveTau[i]
      let bTau = w.vehicleSystem.scratchBrakeTau[i]
      let iW = max(wc[].inertia, T(1e-4))
      let rE = wc[].radius

      if not ws[].inContact:
        var wStar = ws[].omega + (h / iW) * dTau
        let dBrake = (h / iW) * max(bTau, T(0.0))
        if abs(wStar) <= dBrake:
          wStar = T(0.0)
        else:
          wStar -= (if wStar > T(0.0): dBrake else: -dBrake)
        ws[].omega = wStar
        ws[].spinAngle += wStar * h
        continue

      let kin = wheelContactKinematics(w, vi, i, dIdx, h, pos, rot, chassisFwd, linVel, angVel)
      let fz = kin.fz
      ws[].normalLoad = fz
      if fz <= T(1e-9):
        continue
      let n = kin.n
      let eX = kin.eX
      let eZ = kin.eZ
      let rPatch = kin.rPatch
      let vx = kin.vx
      let vz = kin.vz
      let soilIdx = kin.soilIdx

      if soilIdx >= 0:
        let soil = w.vehicleSystem.soils[soilIdx].soil
        let vWheel = ws[].omega * rE
        let vDenom = max(max(abs(vWheel), abs(vx)), T(0.05))
        let slip = clamp((vWheel - vx) / vDenom, T(-0.99), T(0.99))
        let alpha = arctan2(vz, max(abs(vx), T(0.05)))
        let tm = evalBekkerWongReece(soil, rE, wc[].width, fz, slip, alpha)
        ws[].sinkage = tm.sinkage
        ws[].fx = tm.drawbarPull
        ws[].fy = tm.lateralForce
        ws[].mz = T(0.0)
        let dSlipDw = rE / vDenom
        let tmPlus = evalBekkerWongReece(soil, rE, wc[].width, fz, min(slip + T(0.02), T(0.99)), alpha)
        let dTwDw = max(T(0.0), (tmPlus.driveTorque - tm.driveTorque) / T(0.02)) * dSlipDw
        let denomW = iW + h * dTwDw
        var wStar = ws[].omega + h * (dTau - tm.driveTorque) / denomW
        let dBrake = (h / iW) * max(bTau, T(0.0))
        if abs(wStar) <= dBrake:
          wStar = T(0.0)
        else:
          wStar -= (if wStar > T(0.0): dBrake else: -dBrake)
        ws[].omega = wStar
        ws[].spinAngle += wStar * h
      else:
        var outT: TireOutput[T]
        if drivetrainOn and w.vehicleSystem.vehicles[vi].drivetrain.useGroundFriction:
          let scaledTire = groundScaledTire(w, wc[].tire, ws[].groundDenseIdx)
          outT = stepRelaxationAndWheelSpin(
            ws[].transient, ws[].omega, scaledTire,
            fz, vx, vz, rE, iW, wc[].camberAngle,
            dTau, bTau, h, gMag, wc[].clampEllipse,
          )
        else:
          outT = stepRelaxationAndWheelSpin(
            ws[].transient, ws[].omega, wc[].tire,
            fz, vx, vz, rE, iW, wc[].camberAngle,
            dTau, bTau, h, gMag, wc[].clampEllipse,
          )
        ws[].spinAngle += ws[].omega * h
        ws[].fx = outT.fx
        ws[].fy = outT.fy
        ws[].mz = outT.mz
        ws[].sinkage = T(0.0)

      let fWheel = n * fz + eX * ws[].fx + eZ * ws[].fy
      w.vehicleSystem.scratchWheelForce[i] = fWheel
      fChassis = fChassis + fWheel
      tChassis = tChassis + cross(rPatch, fWheel) + n * ws[].mz

    if drivetrainOn:
      finishVehicleDrivetrain(w, vi, h, dot(linVel, chassisFwd))

    # Apply exact Newton's 3rd law equal-and-opposite reactions to dynamic ground bodies
    # AFTER all wheels are evaluated so left/right wheels see symmetric ground velocities.
    for i in 0 ..< nW:
      let ws = unsafeAddr w.vehicleSystem.vehicles[vi].states[i]
      if not ws[].inContact or ws[].groundDenseIdx < 0:
        continue
      let gIdx = int(ws[].groundDenseIdx)
      if w.arena.sims[gIdx].kind != btDynamic:
        continue
      let fReact = -w.vehicleSystem.scratchWheelForce[i]
      let gPose = emLivePose(w, gIdx)
      let rGnd = ws[].contactPoint - gPose.pos
      let tReact = cross(rGnd, fReact) - ws[].contactNormal * ws[].mz
      if lengthSq(fReact) > T(0.0) or lengthSq(tReact) > T(0.0):
        if w.arena.isSleeping(gIdx):
          w.wakeIslandOf(gIdx)
        w.arena.states[gIdx].linVel = w.arena.states[gIdx].linVel + fReact * (w.arena.states[gIdx].invMass * h)
        let iIg = w.emLiveInvInertiaWorld(gIdx, gPose.rot)
        w.arena.states[gIdx].angVel = w.arena.states[gIdx].angVel + (iIg * tReact) * h

    if lengthSq(fChassis) > T(0.0):
      w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + fChassis * (w.arena.states[dIdx].invMass * h)
    if lengthSq(tChassis) > T(0.0):
      let iI = w.emLiveInvInertiaWorld(dIdx, rot)
      w.arena.states[dIdx].angVel = w.arena.states[dIdx].angVel + (iI * tChassis) * h

    if w.vehicleSystem.vehicles[vi].aeroCdA != T(0):
      w.applyVehicleAeroDrag(vi, dIdx, h, linVel, fChassis)

  w.vehicleSystem.time += h

proc stepOrbitalSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances 3D orbital mechanics, zonal harmonics, gravity-gradient torque,
  ## co-rotating atmospheric drag, variable-mass Tsiolkovsky thrusters, and
  ## optional mutual N-body gravitation by one substep h (zero steady-state allocs).
  if not w.orbitalSystem.isActive() or h <= T(0):
    return

  # Pass 1: Central-body gravity + J2/J3/J4 + gravity-gradient torque + drag + Tsiolkovsky burn
  let nCraft = w.orbitalSystem.spacecraft.len
  let nCentrals = w.orbitalSystem.centrals.len
  for si in 0 ..< nCraft:
    let scBody = w.orbitalSystem.spacecraft[si].body
    if not w.arena.isAlive(scBody):
      continue
    let idx = int(w.arena.denseIndex(scBody))
    if w.arena.sims[idx].kind != btDynamic or w.arena.states[idx].invMass <= T(0):
      continue

    let pose = w.emLivePose(idx)
    let posCur = pose.pos
    let rotCur = pose.rot
    let linVel = w.arena.states[idx].linVel
    let enableGG = w.orbitalSystem.spacecraft[si].enableGravityGradient
    let dragCdA = w.orbitalSystem.spacecraft[si].dragAreaCd

    var accTot = zeroVec3[T]()
    var tauWorldTot = zeroVec3[T]()

    for ci in 0 ..< nCentrals:
      let c = unsafeAddr w.orbitalSystem.centrals[ci]
      var cPos = c[].pos
      var cVel = zeroVec3[T]()
      if c[].body != InvalidBodyHandle and w.arena.isAlive(c[].body):
        let cIdx = int(w.arena.denseIndex(c[].body))
        cPos = w.emLivePose(cIdx).pos
        cVel = w.arena.states[cIdx].linVel

      let rRel = posCur - cPos
      let vRel = linVel - cVel

      accTot = accTot + zonalGravityAccelWorld(rRel, c[].poleAxis, c[].mu, c[].rEq, c[].j2, c[].j3, c[].j4)

      if enableGG:
        let invIB = w.arena.sims[idx].invInertiaBody
        let diagI = orbVec3(
          if invIB.x > T(0): T(1) / invIB.x else: T(0),
          if invIB.y > T(0): T(1) / invIB.y else: T(0),
          if invIB.z > T(0): T(1) / invIB.z else: T(0)
        )
        let rBody = rotate(conj(rotCur), rRel)
        let tauBody = gravityGradientTorqueBody(toOrb(rBody), diagI, c[].mu)
        tauWorldTot = tauWorldTot + rotate(rotCur, fromOrb(tauBody))

      if dragCdA > T(0) and c[].atmoRho0 > T(0) and c[].atmoScaleHeight > T(0):
        let ballistic = dragCdA * w.arena.states[idx].invMass
        accTot = accTot + fromOrb(coRotatingAtmoDragAccel(
          toOrb(rRel), toOrb(vRel), toOrb(c[].omegaVec),
          c[].atmoRefRadius, c[].atmoRho0, c[].atmoScaleHeight, ballistic
        ))

    var dvThrust = zeroVec3[T]()
    if w.orbitalSystem.spacecraft[si].thruster.active and w.orbitalSystem.spacecraft[si].thruster.propellantMass > T(0):
      let th = addr w.orbitalSystem.spacecraft[si].thruster
      let mOld = th[].dryMass + th[].propellantMass
      let burn = tsiolkovskySubstep(th[].dryMass, th[].propellantMass, th[].mdot, th[].exhaustVel, h)
      th[].propellantMass = burn.newPropRem
      if burn.newPropRem <= T(0):
        th[].active = false
      if burn.newMass > T(0):
        let newInvMass = T(1) / burn.newMass
        w.arena.states[idx].invMass = newInvMass
        w.arena.sims[idx].invMass = newInvMass
        if th[].scaleInertiaWithMass and mOld > T(0):
          let ratio = mOld / burn.newMass
          w.arena.sims[idx].invInertiaBody = w.arena.sims[idx].invInertiaBody * ratio
      if burn.dvMag > T(0):
        let dirLen = length(th[].dirLocal)
        let unitDirLocal = if dirLen > T(1e-12): th[].dirLocal * (T(1) / dirLen) else: vec3(T(1), T(0), T(0))
        dvThrust = rotate(rotCur, unitDirLocal) * burn.dvMag

    if (lengthSq(accTot) > T(0) or lengthSq(tauWorldTot) > T(0) or lengthSq(dvThrust) > T(0)) and w.arena.isSleeping(idx):
      w.wakeIslandOf(idx)

    if lengthSq(accTot) > T(0) or lengthSq(dvThrust) > T(0):
      w.arena.states[idx].linVel = w.arena.states[idx].linVel + accTot * h + dvThrust
    if lengthSq(tauWorldTot) > T(0):
      let invIW = w.emLiveInvInertiaWorld(idx, rotCur)
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + (invIW * tauWorldTot) * h

  # Pass 2: Optional mutual N-body gravitation among registered nbodyBodies
  if w.orbitalSystem.nbodyBodies.len >= 2:
    w.orbitalSystem.scratchDenseIdx.setLen(0)
    w.orbitalSystem.scratchPos.setLen(0)
    w.orbitalSystem.scratchMass.setLen(0)
    for bi in 0 ..< w.orbitalSystem.nbodyBodies.len:
      let bh = w.orbitalSystem.nbodyBodies[bi]
      if not w.arena.isAlive(bh):
        continue
      let dIdx = int(w.arena.denseIndex(bh))
      let invM = w.arena.sims[dIdx].invMass
      if invM <= T(0):
        continue
      w.orbitalSystem.scratchDenseIdx.add(int32(dIdx))
      w.orbitalSystem.scratchPos.add(toOrb(w.emLivePose(dIdx).pos))
      w.orbitalSystem.scratchMass.add(T(1) / invM)

    let nNB = w.orbitalSystem.scratchPos.len
    if nNB >= 2:
      if w.orbitalSystem.scratchAcc.len != nNB:
        w.orbitalSystem.scratchAcc.setLen(nNB)
      case w.orbitalSystem.nbodyMode
      of onbDirect:
        computeDirectGravityAccel(
          w.orbitalSystem.scratchPos, w.orbitalSystem.scratchMass,
          w.orbitalSystem.nbodyG, w.orbitalSystem.nbodyEps,
          w.orbitalSystem.scratchAcc
        )
      of onbBarnesHut:
        buildBarnesHut(
          w.orbitalSystem.bhTree,
          w.orbitalSystem.scratchPos, w.orbitalSystem.scratchMass
        )
        evalBarnesHutAccel(
          w.orbitalSystem.bhTree,
          w.orbitalSystem.scratchPos, w.orbitalSystem.scratchMass,
          w.orbitalSystem.nbodyG, w.orbitalSystem.nbodyTheta, w.orbitalSystem.nbodyEps,
          w.orbitalSystem.nbodyUseQuadrupole,
          w.orbitalSystem.scratchAcc
        )
      for i in 0 ..< nNB:
        let dIdx = int(w.orbitalSystem.scratchDenseIdx[i])
        if w.arena.sims[dIdx].kind != btDynamic:
          continue
        let a = fromOrb(w.orbitalSystem.scratchAcc[i])
        if lengthSq(a) > T(0):
          if w.arena.isSleeping(dIdx):
            w.wakeIslandOf(dIdx)
          w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + a * h

  w.orbitalSystem.time += h

proc setStokes5Wave*[T: SomeFloat](
  w: var PhysicsWorld[T];
  height, period: T;
  dir: Vec3[T] = zeroVec3[T]();
  depthFromEnv: bool = true;
  depth: T = T(-1);
  phase: T = T(0);
  currentKind: StokesCurrentKind = scEulerian;
  uCurrent: T = T(0);
  allowOutOfRange: bool = false
) =
  ## Configures a fifth-order Stokes steep wave on w.marineSystem.
  let dUse = if depthFromEnv and depth <= T(0): w.marineSystem.env.depth else: depth
  w.marineSystem.setStokes5Wave(
    height = height, period = period,
    dirX = dir.x, dirZ = dir.z, phase = phase, depth = dUse,
    currentKind = currentKind, uCurrent = uCurrent,
    allowOutOfRange = allowOutOfRange
  )

proc setGerstnerWave*[T: SomeFloat](
  w: var PhysicsWorld[T];
  height, period: T;
  dir: Vec3[T] = zeroVec3[T]();
  phase: T = T(0);
  allowOutOfRange: bool = false
) =
  ## Configures an exact deep-water Gerstner steep wave on w.marineSystem.
  w.marineSystem.setGerstnerWave(
    height = height, period = period,
    dirX = dir.x, dirZ = dir.z, phase = phase,
    allowOutOfRange = allowOutOfRange
  )

proc setStreamFunctionWave*[T: SomeFloat](
  w: var PhysicsWorld[T];
  height, period: T;
  dir: Vec3[T] = zeroVec3[T]();
  depthFromEnv: bool = true;
  depth: T = T(-1);
  phase: T = T(0);
  currentKind: SfCurrentKind = sfcEulerian;
  uCurrent: T = T(0);
  n: int = 0;
  allowOutOfRange: bool = false
) =
  ## Configures a Fourier stream-function (Fenton 1988) steep wave on w.marineSystem.
  let dUse = if depthFromEnv and depth <= T(0): w.marineSystem.env.depth else: depth
  w.marineSystem.setStreamFunctionWave(
    height = height, period = period,
    dirX = dir.x, dirZ = dir.z, phase = phase, depth = dUse,
    currentKind = currentKind, uCurrent = uCurrent, n = n,
    allowOutOfRange = allowOutOfRange
  )

proc clearSteepWave*[T: SomeFloat](w: var PhysicsWorld[T]) =
  w.marineSystem.clearSteepWave()

proc stepMarineSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances 3D marine hydrodynamics (nonlinear CSR hydrostatics, analytic spheres,
  ## directional Airy waves, Dunavant 7-pt Froude-Krylov, long-wave diffraction,
  ## Morison viscous drag, complex-pole Prony Cummins radiation, and 6x6 SPD Cholesky
  ## implicit added mass with Kirchhoff Coriolis) by one substep h (zero steady-state allocs).
  if not w.marineSystem.isActive() or h <= T(0):
    return

  let t = w.marineSystem.time
  let env = w.marineSystem.env
  let nBodies = w.marineSystem.bodies.len
  if w.propulsionSystem.isActive() and w.propulsionSystem.bodyHull.len != nBodies:
    w.rebuildPropulsionLists()

  for bi in 0 ..< nBodies:
    if not w.marineSystem.bodies[bi].active:
      continue
    let bh = w.marineSystem.bodies[bi].body
    if not w.arena.isAlive(bh):
      continue
    let idx = int(w.arena.denseIndex(bh))
    if w.arena.sims[idx].kind != btDynamic or w.arena.states[idx].invMass <= T(0):
      continue

    let wasSleeping = w.arena.isSleeping(idx)
    # Trap #3: live substep pose & rotated inverse inertia
    let pose = w.emLivePose(idx)
    let posCur = pose.pos
    let rotCur = pose.rot
    let rotInv = conj(rotCur)
    let invIWorld = w.emLiveInvInertiaWorld(idx, rotCur)

    var totalProps: SubmergedProps[T]
    var totalHullVol = T(0)
    var fFk = zeroVec3[T]()
    var tauFk = zeroVec3[T]()

    let nParts = w.marineSystem.bodies[bi].parts.len
    let useFk = w.marineSystem.bodies[bi].useFroudeKrylov
    for pi in 0 ..< nParts:
      let pPos = posCur + rotate(rotCur, w.marineSystem.bodies[bi].parts[pi].localPos)
      let pLocalRot = w.marineSystem.bodies[bi].parts[pi].localRot
      let pRot =
        if pLocalRot.w == T(1) and pLocalRot.x == T(0) and pLocalRot.y == T(0) and pLocalRot.z == T(0):
          rotCur
        else:
          normalize(rotCur * pLocalRot)

      var nPlane = marVec3(T(0), T(1), T(0))
      var dPlane = env.waterY
      if w.marineSystem.hasWaves():
        let surf = evalSeaSurface(w.marineSystem, pPos.x, pPos.z, t)
        nPlane = surf.normal
        dPlane = marDot(nPlane, marVec3(pPos.x, env.waterY + surf.eta, pPos.z))

      var partProps: SubmergedProps[T]
      case w.marineSystem.bodies[bi].parts[pi].kind
      of mhAnalyticSphere:
        partProps = computeAnalyticSphereSubmergedProps(
          toMar(pPos), w.marineSystem.bodies[bi].parts[pi].radius, nPlane, dPlane
        )
      of mhConvexHull:
        partProps = computeSubmergedProps(
          w.marineSystem.bodies[bi].parts[pi].hull,
          toMarQuat(pRot), toMar(pPos), nPlane, dPlane,
          w.marineSystem.scratch
        )
        if useFk and partProps.volume > T(0) and w.marineSystem.hasWaves():
          let hasCap = partProps.wpArea > T(0)
          let fk = computeSeaFroudeKrylovWrench(
            w.marineSystem.scratch.clipped, w.marineSystem, t, toMar(posCur),
            skipLastFaceCap = hasCap, useWheeler = true
          )
          fFk = fFk + fromMar(fk.force)
          tauFk = tauFk + fromMar(fk.torque)

      totalProps = if pi == 0: partProps else: combineSubmergedProps(totalProps, partProps)
      totalHullVol += w.marineSystem.bodies[bi].parts[pi].totalVolume

    let invM = w.arena.states[idx].invMass
    let mass = T(1) / invM
    let fGrav = w.cfg.gravity * (mass * w.arena.sims[idx].gravityScale)
    let fExt = w.arena.sims[idx].force
    let tauExt = w.arena.sims[idx].torque

    let subFrac =
      if totalProps.volume <= T(0): T(0)
      elif totalHullVol > T(1e-12): clamp(totalProps.volume / totalHullVol, T(0), T(1))
      else: T(1)

    var fBuoy = zeroVec3[T]()
    var tauBuoy = zeroVec3[T]()
    var fHydro = zeroVec3[T]()
    var tauHydro = zeroVec3[T]()
    var fRadWorld = zeroVec3[T]()

    # Pre-damping velocity recovery for drag/radiation evaluation & Trap #1/#4 added mass
    let cLin = w.arena.sims[idx].linDamping
    let cAng = w.arena.sims[idx].angDamping
    let linFac = if cLin > T(0): T(1) + h * cLin else: T(1)
    let angFac = if cAng > T(0): T(1) + h * cAng else: T(1)

    var vEval = w.arena.states[idx].linVel
    var wEval = w.arena.states[idx].angVel
    if w.marineSystem.bodies[bi].hasAddedMass and not wasSleeping:
      vEval = vEval * linFac - (w.cfg.gravity * w.arena.sims[idx].gravityScale + fExt * invM) * h
      wEval = wEval * angFac
      if lengthSq(tauExt) > T(0):
        wEval = wEval - (w.arena.sims[idx].invInertiaWorld * tauExt) * h

    var aEff = zeroAddedMass[T]()
    if w.marineSystem.bodies[bi].hasAddedMass and subFrac > T(0):
      for r in 0 ..< 6:
        for c in 0 ..< 6:
          aEff.m[r][c] = w.marineSystem.bodies[bi].addedMass.m[r][c] * subFrac

    if totalProps.volume > T(0):
      fBuoy = vec3(T(0), env.rho * env.g * totalProps.volume, T(0))
      tauBuoy = cross(fromMar(totalProps.cb) - posCur, fBuoy)
      fHydro = fBuoy + fFk
      tauHydro = tauBuoy + tauFk

      var waveVel = zeroVec3[T]()
      var waveAcc = zeroVec3[T]()
      if w.marineSystem.hasWaves():
        let kin = evalSeaKinematics(w.marineSystem, totalProps.cb, t, useWheeler = true)
        waveVel = fromMar(kin.vel)
        waveAcc = fromMar(kin.accel)

      let mor = w.marineSystem.bodies[bi].morison
      if mor.areaRef > T(0) and (mor.cdLin > T(0) or mor.cdQuad > T(0) or mor.cdAng > T(0)):
        let vRelB = rotate(rotInv, vEval - waveVel)
        let wRelB = rotate(rotInv, wEval)
        let mw = evalMorisonWrench(mor, env.rho, toMar(vRelB), toMar(wRelB), subFrac)
        fHydro = fHydro + rotate(rotCur, fromMar(mw.force))
        tauHydro = tauHydro + rotate(rotCur, fromMar(mw.torque))

      if w.marineSystem.bodies[bi].useLongWaveDiffraction and w.marineSystem.bodies[bi].hasAddedMass and w.marineSystem.hasWaves():
        let accB = rotate(rotInv, waveAcc)
        let fDiffB = computeLongWaveDiffractionForce(aEff, toMar(accB))
        fHydro = fHydro + rotate(rotCur, fromMar(fDiffB))

    # Complex-pole Prony Cummins radiation (6-DoF in body frame)
    let vBodyEval = rotate(rotInv, vEval)
    let wBodyEval = rotate(rotInv, wEval)
    let nuBody = [vBodyEval.x, vBodyEval.y, vBodyEval.z, wBodyEval.x, wBodyEval.y, wBodyEval.z]
    var fRadB = zeroVec3[T]()
    var tauRadB = zeroVec3[T]()
    var hasProny = false
    for dof in 0 ..< 6:
      let cnt = w.marineSystem.bodies[bi].pronyCounts[dof]
      if cnt > 0:
        hasProny = true
        let nT = min(cnt, MaxPronyTerms)
        let fDof = stepPronyZOH(
          w.marineSystem.bodies[bi].pronyStates[dof],
          w.marineSystem.bodies[bi].pronyTerms[dof].toOpenArray(0, nT - 1),
          nuBody[dof], h
        )
        case dof
        of 0: fRadB.x += fDof
        of 1: fRadB.y += fDof
        of 2: fRadB.z += fDof
        of 3: tauRadB.x += fDof
        of 4: tauRadB.y += fDof
        of 5: tauRadB.z += fDof
        else: discard
    if hasProny:
      fRadWorld = rotate(rotCur, fRadB)
      fHydro = fHydro + fRadWorld
      tauHydro = tauHydro + rotate(rotCur, tauRadB)

    # Slice 58: propulsion & maneuvering wrench (propellers, slipstream rudders,
    # MMG hull, cross-flow strips), evaluated from vEval/wEval and added to the
    # hydro wrench so it passes through the added-mass solve (Note 231 §1).
    if w.propulsionSystem.isActive():
      var plane = zeroVec3[T]()
      w.propulsionSystem.evalPropulsionBody(bi, rotCur, vEval, wEval, env.rho, h, fHydro, tauHydro, plane)
      # MMG equations of motion are written for midship velocities and carry the
      # rotating-frame momentum terms (m + m_y) v r, (m + m_x) u r and the x_G
      # coupling. The world stores velocities in the world frame and solves
      # (M + A) dnu = F h in body axes, so only the kinematic frame rotation is
      # present. For bodies with an MMG hull, add the difference as a correction
      # wrench so the body-frame accelerations equal the MMG 3-DOF equations
      # (Note 232). The marine Kirchhoff term is not used for this: it also adds
      # the Munk moment, which MMG hull derivatives already include.
      let hullIdx = if bi < w.propulsionSystem.bodyHull.len: int(w.propulsionSystem.bodyHull[bi]) else: -1
      if hullIdx >= 0 and w.propulsionSystem.hulls[hullIdx].kind == hmMmg:
        template hm: untyped = w.propulsionSystem.hulls[hullIdx]
        let fwd = hm.fwdAxis
        let up = hm.upAxis
        let lat = hm.latAxis
        let xG = hm.coeffs.xG
        let vB = rotate(rotInv, vEval)
        let wB = rotate(rotInv, wEval)
        let u = dot(vB, fwd)
        let vG = dot(vB, lat)
        let r = dot(wB, up)
        let vm = vG - xG * r
        var amx, amy, ajz = T(0)
        if w.marineSystem.bodies[bi].hasAddedMass and subFrac > T(0):
          template am: untyped = w.marineSystem.bodies[bi].addedMass
          amx = (fwd.x * fwd.x * am.m[0][0] + fwd.y * fwd.y * am.m[1][1] + fwd.z * fwd.z * am.m[2][2]) * subFrac
          amy = (lat.x * lat.x * am.m[0][0] + lat.y * lat.y * am.m[1][1] + lat.z * lat.z * am.m[2][2]) * subFrac
          ajz = (up.x * up.x * am.m[3][3] + up.y * up.y * am.m[4][4] + up.z * up.z * am.m[5][5]) * subFrac
        let ib = w.arena.sims[idx].invInertiaBody
        let invIz = up.x * up.x * ib.x + up.y * up.y * ib.y + up.z * up.z * ib.z
        let izz = if invIz > T(0): T(1) / invIz else: T(1e30)
        let xF = plane.x
        let yF = plane.y
        let nG = plane.z
        let nM = nG + xG * yF
        let duRef = (xF + (mass + amy) * vm * r + xG * mass * r * r) / (mass + amx)
        let a11 = mass + amy
        let a12 = xG * mass
        let a22 = izz + xG * xG * mass + ajz
        let b1 = yF - (mass + amx) * u * r
        let b2 = nM - xG * mass * u * r
        let det = a11 * a22 - a12 * a12
        if abs(det) > T(0):
          let dvm = (b1 * a22 - a12 * b2) / det
          let dr = (a11 * b2 - a12 * b1) / det
          let dvG = dvm + xG * dr
          let duW = xF / (mass + amx) + vG * r
          let dvW = yF / (mass + amy) - u * r
          let drW = nG / (izz + ajz)
          let dFx = (duRef - duW) * (mass + amx)
          let dFy = (dvG - dvW) * (mass + amy)
          let dN = (dr - drW) * (izz + ajz)
          let corrB = fwd * dFx + lat * dFy
          fHydro = fHydro + rotate(rotCur, corrB)
          tauHydro = tauHydro + rotate(rotCur, up * dN)

    w.marineSystem.bodies[bi].lastSubmergedVol = totalProps.volume
    w.marineSystem.bodies[bi].lastBuoyancyForce = fBuoy
    w.marineSystem.bodies[bi].lastHydroTorque = tauHydro
    w.marineSystem.bodies[bi].lastRadiationForce = fRadWorld

    # Trap #2: calm-water sleep check on NET wrench (hydro + gravity + external)
    if wasSleeping:
      let fNet = fHydro + fGrav + fExt
      let tauNet = tauHydro + tauExt
      let tol = w.marineSystem.bodies[bi].wakeTol
      if length(fNet) <= mass * tol and length(tauNet) <= tol:
        continue
      w.wakeIslandOf(idx)

    if w.marineSystem.bodies[bi].hasAddedMass and subFrac > T(0):
      # Trap #1 + Trap #4: body-frame 6x6 SPD Cholesky solve with exact bare/damping undo
      let fTotB = rotate(rotInv, fHydro + fGrav + fExt)
      let tauTotB = rotate(rotInv, tauHydro + tauExt)
      var rhsF = fTotB
      var rhsT = tauTotB
      if w.marineSystem.bodies[bi].useKirchhoffCoriolis:
        let kw = kirchhoffCoriolisWrench(aEff, toMar(vBodyEval), toMar(wBodyEval))
        rhsF = rhsF + fromMar(kw.force)
        rhsT = rhsT + fromMar(kw.torque)

      let dInv = w.arena.sims[idx].invInertiaBody
      var mPlusA = aEff
      mPlusA.m[0][0] += mass
      mPlusA.m[1][1] += mass
      mPlusA.m[2][2] += mass
      mPlusA.m[3][3] += (if dInv.x > T(0): T(1) / dInv.x else: T(1e30))
      mPlusA.m[4][4] += (if dInv.y > T(0): T(1) / dInv.y else: T(1e30))
      mPlusA.m[5][5] += (if dInv.z > T(0): T(1) / dInv.z else: T(1e30))

      let rhs = [
        rhsF.x * h, rhsF.y * h, rhsF.z * h,
        rhsT.x * h, rhsT.y * h, rhsT.z * h
      ]
      let dNuB = solveAddedMass6x6Cholesky(mPlusA, rhs)
      let dVWorld = rotate(rotCur, vec3(dNuB[0], dNuB[1], dNuB[2]))
      let dWWorld = rotate(rotCur, vec3(dNuB[3], dNuB[4], dNuB[5]))
      w.arena.states[idx].linVel = (vEval + dVWorld) / linFac
      w.arena.states[idx].angVel = (wEval + dWWorld) / angFac
    else:
      if wasSleeping:
        # integrateBodyForces skipped this body while sleeping, so include gravity + external now
        let fTot = fHydro + fGrav + fExt
        let tauTot = tauHydro + tauExt
        w.arena.states[idx].linVel = (w.arena.states[idx].linVel + (fTot * invM) * h) / linFac
        w.arena.states[idx].angVel = (w.arena.states[idx].angVel + (invIWorld * tauTot) * h) / angFac
      else:
        w.arena.states[idx].linVel = w.arena.states[idx].linVel + (fHydro * invM) * h
        w.arena.states[idx].angVel = w.arena.states[idx].angVel + (invIWorld * tauHydro) * h

  w.marineSystem.time += h

proc stepEmSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances 3D electromagnetics & magneto-mechanical world coupling by one substep h.
  ## Zero steady-state heap allocations; uses live substep poses/inertia (Trap A),
  ## sleep-aware wake semantics (Trap C), and exact Newton-III reactions on dynamic coils & sheets (Trap D).
  if not w.emSystem.isActive():
    return

  let nDip = w.emSystem.dipoles.len
  let nLoop = w.emSystem.loops.len
  let nSeg = w.emSystem.segments.len
  let nSheet = w.emSystem.sheets.len
  let nCond = w.emSystem.conductors.len
  let nPart = w.emSystem.particles.len
  let wakeAcc = w.emSystem.cfg.wakeAccelThreshold
  let wakeAngAcc = w.emSystem.cfg.wakeAngAccelThreshold
  let wakeAccSq = wakeAcc * wakeAcc
  let wakeAngAccSq = wakeAngAcc * wakeAngAcc
  let globalSoft = w.emSystem.cfg.globalDipoleSoftening
  let doCoilReact = w.emSystem.cfg.enableCoilReactions

  w.emSystem.scratch.wakeList.setLen(0)

  # 1. Gather live poses & states into pre-allocated scratch buffers
  w.emSystem.scratch.dipoleDenseIdx.setLen(nDip)
  w.emSystem.scratch.dipolePos.setLen(nDip)
  w.emSystem.scratch.dipoleRot.setLen(nDip)
  w.emSystem.scratch.dipoleMoment.setLen(nDip)
  w.emSystem.scratch.dipoleLinVel.setLen(nDip)
  w.emSystem.scratch.dipoleForce.setLen(nDip)
  w.emSystem.scratch.dipoleTorque.setLen(nDip)
  w.emSystem.scratch.dipoleSleeping.setLen(nDip)
  w.emSystem.scratch.dipoleDynamic.setLen(nDip)

  for i in 0 ..< nDip:
    let dp = w.emSystem.dipoles[i]
    w.emSystem.scratch.dipoleForce[i] = zeroVec3[T]()
    w.emSystem.scratch.dipoleTorque[i] = zeroVec3[T]()
    if not dp.active:
      w.emSystem.scratch.dipoleDenseIdx[i] = -1'i32
      w.emSystem.scratch.dipoleSleeping[i] = 1'u8
      w.emSystem.scratch.dipoleDynamic[i] = 0'u8
      continue
    let dIdx = w.arena.denseIndex(dp.body)
    w.emSystem.scratch.dipoleDenseIdx[i] = dIdx
    if dIdx < 0:
      w.emSystem.scratch.dipoleSleeping[i] = 1'u8
      w.emSystem.scratch.dipoleDynamic[i] = 0'u8
      continue
    let idx = int(dIdx)
    let pose = w.emLivePose(idx)
    w.emSystem.scratch.dipolePos[i] = pose.pos
    w.emSystem.scratch.dipoleRot[i] = pose.rot
    w.emSystem.scratch.dipoleMoment[i] = rotate(pose.rot, dp.momentLocal)
    w.emSystem.scratch.dipoleLinVel[i] = w.arena.states[idx].linVel
    let isDyn = w.arena.sims[idx].kind == btDynamic
    w.emSystem.scratch.dipoleDynamic[i] = if isDyn: 1'u8 else: 0'u8
    w.emSystem.scratch.dipoleSleeping[i] = if (not isDyn) or w.arena.isSleeping(idx): 1'u8 else: 0'u8

  w.emSystem.scratch.loopDenseIdx.setLen(nLoop)
  w.emSystem.scratch.loopCenter.setLen(nLoop)
  w.emSystem.scratch.loopAxis.setLen(nLoop)
  w.emSystem.scratch.loopBodyPos.setLen(nLoop)
  w.emSystem.scratch.loopBodyRot.setLen(nLoop)
  w.emSystem.scratch.loopForce.setLen(nLoop)
  w.emSystem.scratch.loopTorque.setLen(nLoop)
  w.emSystem.scratch.loopDynamic.setLen(nLoop)
  w.emSystem.scratch.loopSleeping.setLen(nLoop)

  for i in 0 ..< nLoop:
    let lp = w.emSystem.loops[i]
    w.emSystem.scratch.loopForce[i] = zeroVec3[T]()
    w.emSystem.scratch.loopTorque[i] = zeroVec3[T]()
    if not lp.active or lp.current == T(0) or lp.radius <= T(0):
      w.emSystem.scratch.loopDenseIdx[i] = -2'i32
      w.emSystem.scratch.loopDynamic[i] = 0'u8
      w.emSystem.scratch.loopSleeping[i] = 1'u8
      continue
    if lp.body == InvalidBodyHandle:
      w.emSystem.scratch.loopDenseIdx[i] = -1'i32
      w.emSystem.scratch.loopCenter[i] = lp.localCenter
      w.emSystem.scratch.loopAxis[i] = lp.localAxis
      w.emSystem.scratch.loopBodyPos[i] = zeroVec3[T]()
      w.emSystem.scratch.loopBodyRot[i] = identityQuat[T]()
      w.emSystem.scratch.loopDynamic[i] = 0'u8
      w.emSystem.scratch.loopSleeping[i] = 1'u8
    else:
      let dIdx = w.arena.denseIndex(lp.body)
      if dIdx < 0:
        w.emSystem.scratch.loopDenseIdx[i] = -2'i32
        w.emSystem.scratch.loopDynamic[i] = 0'u8
        w.emSystem.scratch.loopSleeping[i] = 1'u8
        continue
      let idx = int(dIdx)
      let pose = w.emLivePose(idx)
      w.emSystem.scratch.loopDenseIdx[i] = dIdx
      w.emSystem.scratch.loopBodyPos[i] = pose.pos
      w.emSystem.scratch.loopBodyRot[i] = pose.rot
      w.emSystem.scratch.loopCenter[i] = pose.pos + rotate(pose.rot, lp.localCenter)
      w.emSystem.scratch.loopAxis[i] = rotate(pose.rot, lp.localAxis)
      let isDyn = w.arena.sims[idx].kind == btDynamic
      w.emSystem.scratch.loopDynamic[i] = if isDyn: 1'u8 else: 0'u8
      w.emSystem.scratch.loopSleeping[i] = if (not isDyn) or w.arena.isSleeping(idx): 1'u8 else: 0'u8

  w.emSystem.scratch.segDenseIdx.setLen(nSeg)
  w.emSystem.scratch.segP0.setLen(nSeg)
  w.emSystem.scratch.segP1.setLen(nSeg)
  w.emSystem.scratch.segBodyPos.setLen(nSeg)
  w.emSystem.scratch.segBodyRot.setLen(nSeg)
  w.emSystem.scratch.segForce.setLen(nSeg)
  w.emSystem.scratch.segTorque.setLen(nSeg)
  w.emSystem.scratch.segDynamic.setLen(nSeg)
  w.emSystem.scratch.segSleeping.setLen(nSeg)

  for i in 0 ..< nSeg:
    let sg = w.emSystem.segments[i]
    w.emSystem.scratch.segForce[i] = zeroVec3[T]()
    w.emSystem.scratch.segTorque[i] = zeroVec3[T]()
    if not sg.active or sg.current == T(0):
      w.emSystem.scratch.segDenseIdx[i] = -2'i32
      w.emSystem.scratch.segDynamic[i] = 0'u8
      w.emSystem.scratch.segSleeping[i] = 1'u8
      continue
    if sg.body == InvalidBodyHandle:
      w.emSystem.scratch.segDenseIdx[i] = -1'i32
      w.emSystem.scratch.segP0[i] = sg.localP0
      w.emSystem.scratch.segP1[i] = sg.localP1
      w.emSystem.scratch.segBodyPos[i] = zeroVec3[T]()
      w.emSystem.scratch.segBodyRot[i] = identityQuat[T]()
      w.emSystem.scratch.segDynamic[i] = 0'u8
      w.emSystem.scratch.segSleeping[i] = 1'u8
    else:
      let dIdx = w.arena.denseIndex(sg.body)
      if dIdx < 0:
        w.emSystem.scratch.segDenseIdx[i] = -2'i32
        w.emSystem.scratch.segDynamic[i] = 0'u8
        w.emSystem.scratch.segSleeping[i] = 1'u8
        continue
      let idx = int(dIdx)
      let pose = w.emLivePose(idx)
      w.emSystem.scratch.segDenseIdx[i] = dIdx
      w.emSystem.scratch.segBodyPos[i] = pose.pos
      w.emSystem.scratch.segBodyRot[i] = pose.rot
      w.emSystem.scratch.segP0[i] = pose.pos + rotate(pose.rot, sg.localP0)
      w.emSystem.scratch.segP1[i] = pose.pos + rotate(pose.rot, sg.localP1)
      let isDyn = w.arena.sims[idx].kind == btDynamic
      w.emSystem.scratch.segDynamic[i] = if isDyn: 1'u8 else: 0'u8
      w.emSystem.scratch.segSleeping[i] = if (not isDyn) or w.arena.isSleeping(idx): 1'u8 else: 0'u8

  w.emSystem.scratch.sheetDenseIdx.setLen(nSheet)
  w.emSystem.scratch.sheetPoint.setLen(nSheet)
  w.emSystem.scratch.sheetNormal.setLen(nSheet)
  w.emSystem.scratch.sheetBodyPos.setLen(nSheet)
  w.emSystem.scratch.sheetBodyRot.setLen(nSheet)
  w.emSystem.scratch.sheetLinVel.setLen(nSheet)
  w.emSystem.scratch.sheetAngVel.setLen(nSheet)
  w.emSystem.scratch.sheetForce.setLen(nSheet)
  w.emSystem.scratch.sheetTorque.setLen(nSheet)
  w.emSystem.scratch.sheetDynamic.setLen(nSheet)
  w.emSystem.scratch.sheetSleeping.setLen(nSheet)

  for i in 0 ..< nSheet:
    let sh = w.emSystem.sheets[i]
    w.emSystem.scratch.sheetForce[i] = zeroVec3[T]()
    w.emSystem.scratch.sheetTorque[i] = zeroVec3[T]()
    if not sh.active or sh.v0 <= T(0):
      w.emSystem.scratch.sheetDenseIdx[i] = -2'i32
      w.emSystem.scratch.sheetDynamic[i] = 0'u8
      w.emSystem.scratch.sheetSleeping[i] = 1'u8
      continue
    if sh.body == InvalidBodyHandle:
      w.emSystem.scratch.sheetDenseIdx[i] = -1'i32
      w.emSystem.scratch.sheetPoint[i] = sh.localPoint
      w.emSystem.scratch.sheetNormal[i] = sh.localNormal
      w.emSystem.scratch.sheetBodyPos[i] = zeroVec3[T]()
      w.emSystem.scratch.sheetBodyRot[i] = identityQuat[T]()
      w.emSystem.scratch.sheetLinVel[i] = zeroVec3[T]()
      w.emSystem.scratch.sheetAngVel[i] = zeroVec3[T]()
      w.emSystem.scratch.sheetDynamic[i] = 0'u8
      w.emSystem.scratch.sheetSleeping[i] = 1'u8
    else:
      let dIdx = w.arena.denseIndex(sh.body)
      if dIdx < 0:
        w.emSystem.scratch.sheetDenseIdx[i] = -2'i32
        w.emSystem.scratch.sheetDynamic[i] = 0'u8
        w.emSystem.scratch.sheetSleeping[i] = 1'u8
        continue
      let idx = int(dIdx)
      let pose = w.emLivePose(idx)
      w.emSystem.scratch.sheetDenseIdx[i] = dIdx
      w.emSystem.scratch.sheetBodyPos[i] = pose.pos
      w.emSystem.scratch.sheetBodyRot[i] = pose.rot
      w.emSystem.scratch.sheetPoint[i] = pose.pos + rotate(pose.rot, sh.localPoint)
      w.emSystem.scratch.sheetNormal[i] = rotate(pose.rot, sh.localNormal)
      w.emSystem.scratch.sheetLinVel[i] = w.arena.states[idx].linVel
      w.emSystem.scratch.sheetAngVel[i] = w.arena.states[idx].angVel
      let isDyn = w.arena.sims[idx].kind == btDynamic
      w.emSystem.scratch.sheetDynamic[i] = if isDyn: 1'u8 else: 0'u8
      w.emSystem.scratch.sheetSleeping[i] = if (not isDyn) or w.arena.isSleeping(idx): 1'u8 else: 0'u8

  # 2. Symmetric Dipole-Dipole interactions (with Trap C sleep-wake semantics)
  if w.emSystem.cfg.enableDipoleDipole and nDip >= 2:
    for i in 0 ..< nDip:
      let idxA = w.emSystem.scratch.dipoleDenseIdx[i]
      if idxA < 0: continue
      let slpA = w.emSystem.scratch.dipoleSleeping[i] != 0'u8
      let dynA = w.emSystem.scratch.dipoleDynamic[i] != 0'u8
      let rA = toEmVec3(w.emSystem.scratch.dipolePos[i])
      let mA = toEmVec3(w.emSystem.scratch.dipoleMoment[i])
      let softA = max(w.emSystem.dipoles[i].softening, globalSoft)
      for j in (i + 1) ..< nDip:
        let idxB = w.emSystem.scratch.dipoleDenseIdx[j]
        if idxB < 0 or idxB == idxA: continue
        let slpB = w.emSystem.scratch.dipoleSleeping[j] != 0'u8
        let dynB = w.emSystem.scratch.dipoleDynamic[j] != 0'u8
        if slpA and slpB: continue
        if (not dynA) and (not dynB): continue
        let soft = max(softA, w.emSystem.dipoles[j].softening)
        let res = dipolePairInteract(
          rA, mA,
          toEmVec3(w.emSystem.scratch.dipolePos[j]),
          toEmVec3(w.emSystem.scratch.dipoleMoment[j]),
          soft,
        )
        let fA = fromEmVec3(res.forceOnA)
        let tA = fromEmVec3(res.torqueOnA)
        let fB = fromEmVec3(res.forceOnB)
        let tB = fromEmVec3(res.torqueOnB)
        if dynA:
          if not slpA:
            w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fA
            w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tA
          else:
            let im = w.arena.states[int(idxA)].invMass
            let iI = w.emLiveInvInertiaWorld(int(idxA), w.emSystem.scratch.dipoleRot[i])
            if lengthSq(fA) * im * im > wakeAccSq or lengthSq(iI * tA) > wakeAngAccSq:
              w.emSystem.scratch.wakeList.add(idxA)
              w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fA
              w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tA
        if dynB:
          if not slpB:
            w.emSystem.scratch.dipoleForce[j] = w.emSystem.scratch.dipoleForce[j] + fB
            w.emSystem.scratch.dipoleTorque[j] = w.emSystem.scratch.dipoleTorque[j] + tB
          else:
            let im = w.arena.states[int(idxB)].invMass
            let iI = w.emLiveInvInertiaWorld(int(idxB), w.emSystem.scratch.dipoleRot[j])
            if lengthSq(fB) * im * im > wakeAccSq or lengthSq(iI * tB) > wakeAngAccSq:
              w.emSystem.scratch.wakeList.add(idxB)
              w.emSystem.scratch.dipoleForce[j] = w.emSystem.scratch.dipoleForce[j] + fB
              w.emSystem.scratch.dipoleTorque[j] = w.emSystem.scratch.dipoleTorque[j] + tB

  # 3. External Uniform B, Circular Loops, Current Segments, and Conducting Sheets on Dipoles
  let hasUniformB = lengthSq(w.emSystem.uniformB) > T(0)
  for i in 0 ..< nDip:
    let idxA = w.emSystem.scratch.dipoleDenseIdx[i]
    if idxA < 0: continue
    let slpA = w.emSystem.scratch.dipoleSleeping[i] != 0'u8
    let dynA = w.emSystem.scratch.dipoleDynamic[i] != 0'u8
    let rA = w.emSystem.scratch.dipolePos[i]
    let mA = w.emSystem.scratch.dipoleMoment[i]
    let vA = w.emSystem.scratch.dipoleLinVel[i]
    let rAEm = toEmVec3(rA)
    let mAEm = toEmVec3(mA)

    # 3a. Uniform B torque on awake dynamic dipole
    if hasUniformB and dynA and not slpA:
      w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + cross(mA, w.emSystem.uniformB)

    # 3b. Circular loops + exact Newton-III reaction on dynamic body-attached coils
    for l in 0 ..< nLoop:
      let idxL = w.emSystem.scratch.loopDenseIdx[l]
      if idxL == -2'i32 or idxL == idxA: continue
      let dynL = w.emSystem.scratch.loopDynamic[l] != 0'u8
      let slpL = w.emSystem.scratch.loopSleeping[l] != 0'u8
      if slpA and slpL: continue
      if (not dynA) and (not dynL): continue
      let (bEm, jEm) = biotSavartCircularLoopAndJacobian(
        rAEm,
        toEmVec3(w.emSystem.scratch.loopCenter[l]),
        toEmVec3(w.emSystem.scratch.loopAxis[l]),
        w.emSystem.loops[l].radius,
        w.emSystem.loops[l].current,
      )
      let fI = fromEmVec3(emMat3TransposeMul(jEm, mAEm))
      let tI = fromEmVec3(emCross(mAEm, bEm))
      if dynA:
        if not slpA:
          w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fI
          w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tI
        else:
          let im = w.arena.states[int(idxA)].invMass
          let iI = w.emLiveInvInertiaWorld(int(idxA), w.emSystem.scratch.dipoleRot[i])
          if lengthSq(fI) * im * im > wakeAccSq or lengthSq(iI * tI) > wakeAngAccSq:
            w.emSystem.scratch.wakeList.add(idxA)
            w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fI
            w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tI
      if doCoilReact and dynL:
        let fReact = -fI
        let tReact = -tI - cross(rA - w.emSystem.scratch.loopBodyPos[l], fI)
        if not slpL:
          w.emSystem.scratch.loopForce[l] = w.emSystem.scratch.loopForce[l] + fReact
          w.emSystem.scratch.loopTorque[l] = w.emSystem.scratch.loopTorque[l] + tReact
        else:
          let im = w.arena.states[int(idxL)].invMass
          let iI = w.emLiveInvInertiaWorld(int(idxL), w.emSystem.scratch.loopBodyRot[l])
          if lengthSq(fReact) * im * im > wakeAccSq or lengthSq(iI * tReact) > wakeAngAccSq:
            w.emSystem.scratch.wakeList.add(idxL)
            w.emSystem.scratch.loopForce[l] = w.emSystem.scratch.loopForce[l] + fReact
            w.emSystem.scratch.loopTorque[l] = w.emSystem.scratch.loopTorque[l] + tReact

    # 3c. Current segments + exact Newton-III reaction on dynamic body-attached segments
    for s in 0 ..< nSeg:
      let idxS = w.emSystem.scratch.segDenseIdx[s]
      if idxS == -2'i32 or idxS == idxA: continue
      let dynS = w.emSystem.scratch.segDynamic[s] != 0'u8
      let slpS = w.emSystem.scratch.segSleeping[s] != 0'u8
      if slpA and slpS: continue
      if (not dynA) and (not dynS): continue
      let (bEm, jEm) = biotSavartSegmentAndJacobian(
        rAEm,
        toEmVec3(w.emSystem.scratch.segP0[s]),
        toEmVec3(w.emSystem.scratch.segP1[s]),
        w.emSystem.segments[s].current,
        w.emSystem.segments[s].coreRadius,
      )
      let fI = fromEmVec3(emMat3TransposeMul(jEm, mAEm))
      let tI = fromEmVec3(emCross(mAEm, bEm))
      if dynA:
        if not slpA:
          w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fI
          w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tI
        else:
          let im = w.arena.states[int(idxA)].invMass
          let iI = w.emLiveInvInertiaWorld(int(idxA), w.emSystem.scratch.dipoleRot[i])
          if lengthSq(fI) * im * im > wakeAccSq or lengthSq(iI * tI) > wakeAngAccSq:
            w.emSystem.scratch.wakeList.add(idxA)
            w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fI
            w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tI
      if doCoilReact and dynS:
        let fReact = -fI
        let tReact = -tI - cross(rA - w.emSystem.scratch.segBodyPos[s], fI)
        if not slpS:
          w.emSystem.scratch.segForce[s] = w.emSystem.scratch.segForce[s] + fReact
          w.emSystem.scratch.segTorque[s] = w.emSystem.scratch.segTorque[s] + tReact
        else:
          let im = w.arena.states[int(idxS)].invMass
          let iI = w.emLiveInvInertiaWorld(int(idxS), w.emSystem.scratch.segBodyRot[s])
          if lengthSq(fReact) * im * im > wakeAccSq or lengthSq(iI * tReact) > wakeAngAccSq:
            w.emSystem.scratch.wakeList.add(idxS)
            w.emSystem.scratch.segForce[s] = w.emSystem.scratch.segForce[s] + fReact
            w.emSystem.scratch.segTorque[s] = w.emSystem.scratch.segTorque[s] + tReact

    # 3d. Reitz-Saslow thin conducting sheets + exact Newton-III reaction at projection point r_p
    for k in 0 ..< nSheet:
      let idxK = w.emSystem.scratch.sheetDenseIdx[k]
      if idxK == -2'i32 or idxK == idxA: continue
      let dynK = w.emSystem.scratch.sheetDynamic[k] != 0'u8
      let slpK = w.emSystem.scratch.sheetSleeping[k] != 0'u8
      if slpA and slpK: continue
      if (not dynA) and (not dynK): continue
      let nHat = w.emSystem.scratch.sheetNormal[k]
      let z = dot(rA - w.emSystem.scratch.sheetPoint[k], nHat)
      if z <= T(0): continue
      let vRel =
        if idxK >= 0:
          let rProj = rA - nHat * z
          let vSheet = w.emSystem.scratch.sheetLinVel[k] +
                       cross(w.emSystem.scratch.sheetAngVel[k], rProj - w.emSystem.scratch.sheetBodyPos[k])
          vA - vSheet
        else:
          vA
      let eddy = eddyThinSheetClosedForm(
        mAEm, z, toEmVec3(vRel), toEmVec3(nHat),
        w.emSystem.sheets[k].v0, w.emSystem.sheets[k].softening,
      )
      let fI = fromEmVec3(eddy.force)
      let tI = fromEmVec3(eddy.torque)
      if dynA:
        if not slpA:
          w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fI
          w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tI
        else:
          let im = w.arena.states[int(idxA)].invMass
          let iI = w.emLiveInvInertiaWorld(int(idxA), w.emSystem.scratch.dipoleRot[i])
          if lengthSq(fI) * im * im > wakeAccSq or lengthSq(iI * tI) > wakeAngAccSq:
            w.emSystem.scratch.wakeList.add(idxA)
            w.emSystem.scratch.dipoleForce[i] = w.emSystem.scratch.dipoleForce[i] + fI
            w.emSystem.scratch.dipoleTorque[i] = w.emSystem.scratch.dipoleTorque[i] + tI
      if doCoilReact and dynK:
        let fReact = -fI
        let tReact = -tI - cross(rA - w.emSystem.scratch.sheetBodyPos[k], fI)
        if not slpK:
          w.emSystem.scratch.sheetForce[k] = w.emSystem.scratch.sheetForce[k] + fReact
          w.emSystem.scratch.sheetTorque[k] = w.emSystem.scratch.sheetTorque[k] + tReact
        else:
          let im = w.arena.states[int(idxK)].invMass
          let iI = w.emLiveInvInertiaWorld(int(idxK), w.emSystem.scratch.sheetBodyRot[k])
          if lengthSq(fReact) * im * im > wakeAccSq or lengthSq(iI * tReact) > wakeAngAccSq:
            w.emSystem.scratch.wakeList.add(idxK)
            w.emSystem.scratch.sheetForce[k] = w.emSystem.scratch.sheetForce[k] + fReact
            w.emSystem.scratch.sheetTorque[k] = w.emSystem.scratch.sheetTorque[k] + tReact

  # 4. Wake any triggered sleeping bodies before applying velocity impulses
  for wIdx in w.emSystem.scratch.wakeList:
    if wIdx >= 0 and int(wIdx) < w.arena.len and w.arena.isSleeping(int(wIdx)):
      w.wakeIslandOf(int(wIdx))

  # 5. Apply accumulated EM impulses to dipoles, dynamic loops, dynamic segments, and dynamic sheets
  for i in 0 ..< nDip:
    let dIdx = w.emSystem.scratch.dipoleDenseIdx[i]
    if dIdx < 0 or w.emSystem.scratch.dipoleDynamic[i] == 0'u8: continue
    let idx = int(dIdx)
    if w.arena.isSleeping(idx): continue
    let f = w.emSystem.scratch.dipoleForce[i]
    let t = w.emSystem.scratch.dipoleTorque[i]
    if lengthSq(f) > T(0):
      w.arena.states[idx].linVel = w.arena.states[idx].linVel + f * (w.arena.states[idx].invMass * h)
    if lengthSq(t) > T(0):
      let iI = w.emLiveInvInertiaWorld(idx, w.emSystem.scratch.dipoleRot[i])
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + (iI * t) * h

  for l in 0 ..< nLoop:
    let dIdx = w.emSystem.scratch.loopDenseIdx[l]
    if dIdx < 0 or w.emSystem.scratch.loopDynamic[l] == 0'u8: continue
    let idx = int(dIdx)
    if w.arena.isSleeping(idx): continue
    let f = w.emSystem.scratch.loopForce[l]
    let t = w.emSystem.scratch.loopTorque[l]
    if lengthSq(f) > T(0):
      w.arena.states[idx].linVel = w.arena.states[idx].linVel + f * (w.arena.states[idx].invMass * h)
    if lengthSq(t) > T(0):
      let iI = w.emLiveInvInertiaWorld(idx, w.emSystem.scratch.loopBodyRot[l])
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + (iI * t) * h

  for s in 0 ..< nSeg:
    let dIdx = w.emSystem.scratch.segDenseIdx[s]
    if dIdx < 0 or w.emSystem.scratch.segDynamic[s] == 0'u8: continue
    let idx = int(dIdx)
    if w.arena.isSleeping(idx): continue
    let f = w.emSystem.scratch.segForce[s]
    let t = w.emSystem.scratch.segTorque[s]
    if lengthSq(f) > T(0):
      w.arena.states[idx].linVel = w.arena.states[idx].linVel + f * (w.arena.states[idx].invMass * h)
    if lengthSq(t) > T(0):
      let iI = w.emLiveInvInertiaWorld(idx, w.emSystem.scratch.segBodyRot[s])
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + (iI * t) * h

  for k in 0 ..< nSheet:
    let dIdx = w.emSystem.scratch.sheetDenseIdx[k]
    if dIdx < 0 or w.emSystem.scratch.sheetDynamic[k] == 0'u8: continue
    let idx = int(dIdx)
    if w.arena.isSleeping(idx): continue
    let f = w.emSystem.scratch.sheetForce[k]
    let t = w.emSystem.scratch.sheetTorque[k]
    if lengthSq(f) > T(0):
      w.arena.states[idx].linVel = w.arena.states[idx].linVel + f * (w.arena.states[idx].invMass * h)
    if lengthSq(t) > T(0):
      let iI = w.emLiveInvInertiaWorld(idx, w.emSystem.scratch.sheetBodyRot[k])
      w.arena.states[idx].angVel = w.arena.states[idx].angVel + (iI * t) * h

  # 6. Landau-Lifshitz sec. 59 Conducting Sphere Exponential-Euler Spin-Down
  for c in 0 ..< nCond:
    let cond = w.emSystem.conductors[c]
    if not cond.active or cond.sigma <= T(0) or cond.radius <= T(0): continue
    let dIdx = w.arena.denseIndex(cond.body)
    if dIdx < 0: continue
    let idx = int(dIdx)
    if w.arena.sims[idx].kind != btDynamic or w.arena.isSleeping(idx): continue
    let dInv = w.arena.sims[idx].invInertiaBody
    let invSum = dInv.x + dInv.y + dInv.z
    if invSum <= T(0): continue
    let inertia = T(3) / invSum
    let pose = w.emLivePose(idx)
    let (bTot, _) = w.evalEmFieldAndJacobian(pose.pos, cond.body)
    if lengthSq(bTot) > T(0):
      let wNew = eddySphereExpEuler(
        toEmVec3(w.arena.states[idx].angVel),
        toEmVec3(bTot),
        cond.sigma, cond.radius, inertia, h,
      )
      w.arena.states[idx].angVel = fromEmVec3(wNew)

  # 7. Charged-Particle Pushers (Boris & Relativistic Higuera-Cary)
  if nPart > 0:
    let eEm = toEmVec3(w.emSystem.uniformE)
    let cLight = w.emSystem.cfg.speedOfLight
    for p in 0 ..< nPart:
      if not w.emSystem.particles[p].active: continue
      let (bWorld, _) = w.evalEmFieldAndJacobian(w.emSystem.particles[p].pos)
      var xEm = toEmVec3(w.emSystem.particles[p].pos)
      var vEm = toEmVec3(w.emSystem.particles[p].vel)
      case w.emSystem.particles[p].pusher
      of epBoris:
        stepBoris(xEm, vEm, w.emSystem.particles[p].qOverM, eEm, toEmVec3(bWorld), h)
      of epHigueraCary:
        discard stepHigueraCary(xEm, vEm, w.emSystem.particles[p].qOverM, eEm, toEmVec3(bWorld), h, cLight)
      w.emSystem.particles[p].pos = fromEmVec3(xEm)
      w.emSystem.particles[p].vel = fromEmVec3(vEm)

# --- MLS-MPM 3D Two-Way Rigid Coupling (Lockstep Substep Integration) ---

proc addMlsMpmSystem*[T: SomeFloat](w: var PhysicsWorld[T]; sys: sink MlsMpmSystem[T]): int32 =
  ## Adds a 3D MLS-MPM elastoplastic continuum system to the world and returns its index.
  let idx = int32(w.mpmSystems.len)
  w.mpmSystems.add(sys)
  idx

proc stepMlsMpmSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances all MLS-MPM systems by one substep h with automatic CFL sub-substepping
  ## and symmetric two-way Gauss-Seidel rigid-body coupling (zero steady-state allocs).
  let nSys = w.mpmSystems.len
  if nSys == 0: return
  let nBodies = w.arena.len
  let epsN = when T is float32: T(1e-7) else: T(1e-14)

  for si in 0 ..< nSys:
    if w.mpmSystems[si].core.particles.len == 0:
      continue

    # Snapshot live substep rigid poses once (zero-alloc after capacity warm-up)
    if w.mpmSystems[si].snapPos.len < nBodies:
      w.mpmSystems[si].snapPos.setLen(nBodies)
      w.mpmSystems[si].snapRot.setLen(nBodies)
      w.mpmSystems[si].snapInvIW.setLen(nBodies)
      w.mpmSystems[si].snapWoke.setLen(nBodies)
    for ib in 0 ..< nBodies:
      let (bp, br, biw) = liveBodyPoseForRod(w, ib)
      w.mpmSystems[si].snapPos[ib] = bp
      w.mpmSystems[si].snapRot[ib] = br
      w.mpmSystems[si].snapInvIW[ib] = biw
      w.mpmSystems[si].snapWoke[ib] = 0'u8

    let nSub = computeCflSubsteps(w.mpmSystems[si].core, h)
    let dtSub = h / T(nSub)
    let cfg = w.mpmSystems[si].core.cfg
    let gridH = cfg.h
    let nx = int(cfg.nx); let ny = int(cfg.ny)
    let sweeps = max(1, int(cfg.couplingSweeps))

    for _ in 0 ..< nSub:
      # Phase 1: Fused P2G + Grid Gravity
      p2gAndGridGravity(w.mpmSystems[si].core, dtSub)

      # Phase 2: Two-way Rigid-Body <-> MPM Coupling (Gauss-Seidel sweeps)
      for _ in 0 ..< sweeps:
        let nAct = w.mpmSystems[si].core.activeNodes.len
        for ai in 0 ..< nAct:
          let idx = int(w.mpmSystems[si].core.activeNodes[ai])
          let mNode = w.mpmSystems[si].core.gridM[idx]
          if mNode <= T(0): continue
          let ix = idx mod nx
          let tmp = idx div nx
          let iy = tmp mod ny
          let iz = tmp div ny
          let xNode = vec3(
            cfg.origin.x + T(ix) * gridH,
            cfg.origin.y + T(iy) * gridH,
            cfg.origin.z + T(iz) * gridH,
          )
          var vNode = fromMpmVec3(w.mpmSystems[si].core.gridV[idx])

          for ib in 0 ..< nBodies:
            let sim = w.arena.sims[ib]
            if sim.isSensor: continue
            if (sim.collisionLayer and cfg.collisionMask) == 0'u32: continue
            let ck = sim.colliderKind
            if ck == ckTriMesh: continue

            var phi = T(1e9)
            var nrm = vec3(T(0), T(1), T(0))
            if ck == ckConvex:
              let res = convexShapeSdfWorld(sim.shape, w.mpmSystems[si].snapPos[ib], w.mpmSystems[si].snapRot[ib], xNode)
              phi = res.phi; nrm = res.normal
            elif ck == ckCompound:
              let cIdx = int(sim.staticColliderIdx)
              if cIdx >= 0 and cIdx < w.compounds.len:
                let bp = w.mpmSystems[si].snapPos[ib]
                let br = w.mpmSystems[si].snapRot[ib]
                for ci in 0 ..< w.compounds[cIdx].children.len:
                  let ch = w.compounds[cIdx].children[ci]
                  let cPos = bp + rotate(br, ch.localXf.translation)
                  let cRot = normalize(br * ch.localXf.rotation)
                  let res = convexShapeSdfWorld(ch.shape, cPos, cRot, xNode)
                  if res.phi < phi:
                    phi = res.phi; nrm = res.normal
            elif ck == ckHeightField:
              let hIdx = int(sim.staticColliderIdx)
              if hIdx >= 0 and hIdx < w.heightFields.len:
                let res = heightFieldSdfWorld(w.heightFields[hIdx], w.mpmSystems[si].snapPos[ib], w.mpmSystems[si].snapRot[ib], xNode)
                if res.hit:
                  phi = res.phi; nrm = res.normal

            if phi <= T(0):
              let isDyn = sim.kind == btDynamic
              let isKin = sim.kind == btKinematic
              let bPos = w.mpmSystems[si].snapPos[ib]
              let bVel = if isDyn or isKin: w.arena.states[ib].linVel else: zeroVec3[T]()
              let bAng = if isDyn or isKin: w.arena.states[ib].angVel else: zeroVec3[T]()
              let r = xNode - bPos
              let vSurf = bVel + cross(bAng, r)
              let vRel = vNode - vSurf
              let vn = dot(vRel, nrm)
              if vn < T(0):
                let invM = if isDyn: sim.invMass else: T(0)
                let invIW = w.mpmSystems[si].snapInvIW[ib]
                let rXn = cross(r, nrm)
                let angDenN = if isDyn: dot(nrm, cross(invIW * rXn, r)) else: T(0)
                let wn = T(1) / mNode + invM + angDenN
                let jn = -(T(1) + sim.restitution) * vn / wn
                var J = nrm * jn
                let vt = vRel - nrm * vn
                let vtNorm = length(vt)
                if vtNorm > epsN and sim.friction > T(0):
                  let tDir = vt * (T(1) / vtNorm)
                  let rXt = cross(r, tDir)
                  let angDenT = if isDyn: dot(tDir, cross(invIW * rXt, r)) else: T(0)
                  let wt = T(1) / mNode + invM + angDenT
                  let jt = min(vtNorm / wt, sim.friction * jn)
                  J = J - tDir * jt
                vNode = vNode + J * (T(1) / mNode)
                if isDyn:
                  if w.arena.isSleeping(ib):
                    w.mpmSystems[si].snapWoke[ib] = 1'u8
                  w.arena.states[ib].linVel = w.arena.states[ib].linVel - J * invM
                  w.arena.states[ib].angVel = w.arena.states[ib].angVel - invIW * cross(r, J)
          w.mpmSystems[si].core.gridV[idx] = toMpmVec3(vNode)

      # Phase 3: Domain Boundaries
      applyDomainBoundaries(w.mpmSystems[si].core)

      # Phase 4: APIC G2P + 1-SVD/step Post-G2P Projection & Tau Cache
      g2pAndUpdateStress(w.mpmSystems[si].core, dtSub)

    # Deferred wake of sleeping dynamic rigid bodies that received MPM impulse
    for ib in 0 ..< nBodies:
      if w.mpmSystems[si].snapWoke[ib] != 0'u8:
        w.wakeIslandOf(ib)

# --- Slice 64: Granular DEM with Two-Way Rigid Coupling ---

proc addGranularSystem*[T: SomeFloat](w: var PhysicsWorld[T]; sys: sink GranularSystem[T]): GranularHandle =
  ## Adds a granular DEM system to the world and returns its handle.
  let idx = int32(w.granularSystems.len)
  w.granularSystems.add(sys)
  GranularHandle(idx)

template granular*[T: SomeFloat](w: PhysicsWorld[T]; h: GranularHandle): untyped =
  ## Access a granular system by handle (mutable when `w` is a var).
  w.granularSystems[int(h)]

func granularShapeBound[T: SomeFloat](s: ConvexShape[T]): T =
  case s.kind
  of skSphere: s.radius
  of skBox: length(s.halfExtents) + s.convexRadius
  of skCapsule: s.halfHeight + s.capsuleRadius
  of skConvexHull:
    var m = T(0)
    for v in s.vertices: m = max(m, length(v))
    m + s.convexRadius

proc stepGranularSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances every granular system by one world substep h with DEM sub-stepping.
  ## Rigid bodies act as frozen walls during the DEM sub-steps; the summed impulse
  ## is applied to dynamic bodies once at the end (explicit two-way coupling).
  let nB = w.arena.len
  for si in 0 ..< w.granularSystems.len:
    template g: untyped = w.granularSystems[si]
    if g.pos.len == 0: continue
    let couple = g.cfg.collideWithBodies and nB > 0
    if couple:
      if g.snapPos.len < nB:
        g.snapPos.setLen(nB); g.snapRot.setLen(nB); g.snapInvIW.setLen(nB)
        g.bodyImpLin.setLen(nB); g.bodyImpAng.setLen(nB); g.bodyTouched.setLen(nB)
      for ib in 0 ..< nB:
        let (bp, br, biw) = liveBodyPoseForRod(w, ib)
        g.snapPos[ib] = bp; g.snapRot[ib] = br; g.snapInvIW[ib] = biw
        g.bodyImpLin[ib] = zeroVec3[T](); g.bodyImpAng[ib] = zeroVec3[T](); g.bodyTouched[ib] = 0'u8
    let grav = if g.cfg.useWorldGravity: w.cfg.gravity else: g.cfg.gravity
    let dtd = g.granularTimestep()
    let guardedGranular = w.numerical.cfg.policy != npLegacyOff
    var nSub = 1
    var unconvertible = false
    if guardedGranular:
      let ratio = ceil(h / dtd)
      const intLimit = if sizeof(int) == 8: 9223372036854775808.0 else: 2147483648.0
      if ratio <= T(1):
        nSub = 1
      elif float64(ratio) >= intLimit or ratio != ratio:
        unconvertible = true
      else:
        nSub = int(ratio)
    else:
      nSub = max(1, int(ceil(h / dtd)))
    if unconvertible:
      if w.numerical.granularFault.isOk:
        w.numerical.granularFault = numericalDiagnostic(nfOutOfRange, npPostStep, nsGranular, si, cstring("radius"))
      continue
    let hd = h / T(nSub)
    let watchGranular = guardedGranular and nSub > 4096
    let gSkin = if g.cfg.skin > T(0): g.cfg.skin else: T(0.3) * g.rMax
    let gCell = T(2) * g.rMax + gSkin
    for sub in 0 ..< nSub:
      g.demStepBegin()
      g.demPairForces(hd)
      g.demPlaneContacts(hd)
      if couple:
        let planeOff = int32(g.planes.len)
        for a in 0 ..< g.pos.len:
          let x = g.pos[a]
          let r = g.radius[a]
          for ib in 0 ..< nB:
            let sim = w.arena.sims[ib]
            if sim.isSensor: continue
            if (sim.collisionLayer and g.cfg.collisionMask) == 0'u32: continue
            let ck = sim.colliderKind
            if ck == ckTriMesh: continue
            let bp = g.snapPos[ib]
            let br = g.snapRot[ib]
            var phi = T(1e9)
            var nrm = vec3(T(0), T(1), T(0))
            if ck == ckConvex:
              if length(x - bp) > granularShapeBound(sim.shape) + r: continue
              let res = convexShapeSdfWorld(sim.shape, bp, br, x)
              phi = res.phi; nrm = res.normal
            elif ck == ckCompound:
              let cIdx = int(sim.staticColliderIdx)
              if cIdx >= 0 and cIdx < w.compounds.len:
                for ci in 0 ..< w.compounds[cIdx].children.len:
                  let ch = w.compounds[cIdx].children[ci]
                  let cPos = bp + rotate(br, ch.localXf.translation)
                  if length(x - cPos) > granularShapeBound(ch.shape) + r: continue
                  let cRot = normalize(br * ch.localXf.rotation)
                  let res = convexShapeSdfWorld(ch.shape, cPos, cRot, x)
                  if res.phi < phi:
                    phi = res.phi; nrm = res.normal
            elif ck == ckHeightField:
              let hIdx = int(sim.staticColliderIdx)
              if hIdx >= 0 and hIdx < w.heightFields.len:
                let res = heightFieldSdfWorld(w.heightFields[hIdx], bp, br, x)
                if res.hit:
                  phi = res.phi; nrm = res.normal
            let gap = phi - r
            if gap >= T(0): continue
            let isDyn = sim.kind == btDynamic
            let isKin = sim.kind == btKinematic
            let bVel = if isDyn or isKin: w.arena.states[ib].linVel else: zeroVec3[T]()
            let bAng = if isDyn or isKin: w.arena.states[ib].angVel else: zeroVec3[T]()
            let cp = x - nrm * r
            let vSurf = bVel + cross(bAng, cp - bp)
            let fWall = g.demWallContact(a, planeOff + int32(ib), gap, nrm, vSurf, bAng, sim.friction, hd)
            if isDyn:
              g.bodyImpLin[ib] = g.bodyImpLin[ib] + fWall * hd
              g.bodyImpAng[ib] = g.bodyImpAng[ib] + cross(cp - bp, fWall) * hd
              g.bodyTouched[ib] = 1'u8
      if w.cfdDemLinks.len > 0:
        for link in w.cfdDemLinks:
          template cs: untyped = w.eulerianFluids[int(link)].porous[0]
          if cs.demPending and int(cs.granular) == si and cs.fluidAccel.len == g.pos.len:
            for i in 0 ..< g.pos.len:
              g.force[i] = g.force[i] + g.mass[i] * cs.fluidAccel[i]
      g.demStepEnd(hd, grav)
      # Very long DEM loops: stop once a grain has left the domain that the
      # post-step scan requires. Ordinary worlds never take this branch.
      if watchGranular and (sub and 255) == 255 and sub >= 4095:
        var abortGranular = false
        for j in 0 ..< g.pos.len:
          let pos = g.pos[j]
          let xs = [pos.x, pos.y, pos.z]
          for axis in 0 .. 2:
            let x = xs[axis]
            if not isFiniteBits(x) or not (abs(x / gCell) < T(1e9)):
              if w.numerical.granularFault.isOk:
                let kind = if not isFiniteBits(x): nfNonFinite else: nfOutOfRange
                w.numerical.granularFault = numericalDiagnostic(kind, npPostStep, nsGranular, si,
                  cstring("pos"), j, ["x".cstring, "y".cstring, "z".cstring][axis])
              abortGranular = true
              break
          if abortGranular: break
        if not abortGranular and (hasNonFinite(g.vel) or hasNonFinite(g.omega)):
          if w.numerical.granularFault.isOk:
            let name = if hasNonFinite(g.vel): cstring("vel") else: cstring("omega")
            w.numerical.granularFault = numericalDiagnostic(nfNonFinite, npPostStep, nsGranular, si, name)
          abortGranular = true
        if abortGranular: break
    if couple:
      for ib in 0 ..< nB:
        if g.bodyTouched[ib] == 0'u8: continue
        let sim = w.arena.sims[ib]
        w.arena.states[ib].linVel = w.arena.states[ib].linVel + g.bodyImpLin[ib] * sim.invMass
        w.arena.states[ib].angVel = w.arena.states[ib].angVel + g.snapInvIW[ib] * g.bodyImpAng[ib]
        if w.arena.isSleeping(ib):
          w.wakeIslandOf(ib)

# --- Slice 55: Single-Source-of-Truth Subsystem, Narrowphase & Substep Helpers ---

type
  SerialContactMode = enum
    scmCanonical
    scmColoredScalar
    scmColoredSimd

func resolveSerialContactMode[T: SomeFloat](order: SolveOrder): SerialContactMode {.inline.} =
  case order
  of soCanonical: scmCanonical
  of soColoredScalar: scmColoredScalar
  of soColoredSimd:
    if useWide4Kernel(T): scmColoredSimd else: scmColoredScalar

func hasActivePreSolveFields[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.emSystem.isActive() or w.aeroSystem.isActive() or w.vehicleSystem.isActive() or w.trackedSystem.isActive() or
    w.orbitalSystem.isActive() or w.marineSystem.isActive() or w.variableMassSystem.isActive() or w.flight.liveCount > 0

proc stepVariableMassSubstep[T](w: var PhysicsWorld[T]; h: T)
proc applyEulerianBuoyancy[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc fsPrepareGeometry[T](w: var PhysicsWorld[T]; fi: int)
proc fsPredict[T](w: var PhysicsWorld[T]; fi: int; h: T)
proc stepFreeSurfaceWorld[T](w: var PhysicsWorld[T]; fi: int; h: T)

proc stepTrackedSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T)

proc stepPreSolveFieldsSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T) {.inline.} =
  if w.flight.liveCount > 0: w.stepFlightSubstep(h)
  if w.emSystem.isActive(): w.stepEmSubstep(h)
  if w.aeroSystem.isActive(): w.stepAeroSubstep(h)
  if w.vehicleSystem.isActive(): w.stepVehiclesSubstep(h)
  if w.trackedSystem.isActive(): w.stepTrackedSubstep(h)
  if w.orbitalSystem.isActive(): w.stepOrbitalSubstep(h)
  if w.marineSystem.isActive(): w.stepMarineSubstep(h)
  if w.variableMassSystem.isActive(): w.stepVariableMassSubstep(h)
  if w.eulerianFluids.len > 0: w.applyEulerianBuoyancy(h)

# --- Slice 66: Eulerian MAC-grid fluid (one-way rigid -> fluid coupling) ---

proc addEulerianFluid*[T: SomeFloat](w: var PhysicsWorld[T]; fluid: sink EulerianFluid[T]): EulerianHandle =
  ## Adds an Eulerian grid fluid to the world and returns its handle.
  let idx = int32(w.eulerianFluids.len)
  w.eulerianFluids.add(fluid)
  EulerianHandle(idx)

template eulerian*[T: SomeFloat](w: PhysicsWorld[T]; h: EulerianHandle): untyped =
  ## Access an Eulerian fluid by handle (mutable when `w` is a var).
  w.eulerianFluids[int(h)]

proc markEulerianSolid[T: SomeFloat](f: var EulerianFluid[T]; shape: ConvexShape[T]; bp, bodyPos: Vec3[T];
                                     br: Quat[T]; linV, angV: Vec3[T]; owner = -1'i32; countOnly = false): int {.discardable.} =
  ## Cells whose centre lies inside the convex shape (exact SDF < 0) become solid with the
  ## rigid velocity v + omega x (x - bodyPos). Slice 68: with owner >= 0 (a two-way body) only cells
  ## that are not already solid are claimed and recorded in solidOwner (first registered wins);
  ## countOnly just counts the cells that would be claimed. Returns the number of cells marked.
  let rad = granularShapeBound(shape) + f.cfg.h
  let ih = T(1) / f.cfg.h
  let lo = (bp - vec3(rad, rad, rad) - f.cfg.origin) * ih
  let hi = (bp + vec3(rad, rad, rad) - f.cfg.origin) * ih
  let i0 = max(0, int(floor(lo.x))); let i1 = min(f.dims.nx - 1, int(ceil(hi.x)))
  let j0 = max(0, int(floor(lo.y))); let j1 = min(f.dims.ny - 1, int(ceil(hi.y)))
  let k0 = max(0, int(floor(lo.z))); let k1 = min(f.dims.nz - 1, int(ceil(hi.z)))
  for k in k0 .. k1:
    for j in j0 .. j1:
      for i in i0 .. i1:
        let x = f.cellCenter(i, j, k)
        let res = convexShapeSdfWorld(shape, bp, br, x)
        if res.phi < T(0):
          let c = f.dims.cellIndex(i, j, k)
          if owner >= 0:
            if f.cellKind[c] == cellSolid: continue
            inc result
            if countOnly: continue
            f.solidOwner[c] = owner
          else:
            inc result
          f.cellKind[c] = cellSolid
          f.solidVel[c] = linV + cross(angV, x - bodyPos)
          f.density[c] = T(0)


# --- Slice 68: two-way rigid <-> Eulerian coupling (Note 271) ---

func twoWayKey(h: BodyHandle): uint64 {.inline.} = uint64(h.index) or (uint64(h.gen) shl 32)
func twoWayHandle(key: uint64): BodyHandle {.inline.} =
  BodyHandle(index: uint32(key and 0xFFFF_FFFF'u64), gen: uint32(key shr 32))

proc rasterizeEulerianBody[T: SomeFloat](w: PhysicsWorld[T]; f: var EulerianFluid[T]; ib: int;
                                          owner: int32; countOnly: bool): int =
  ## Rasterises one rigid body (convex or compound children) into f; see markEulerianSolid.
  let sim = w.arena.sims[ib]
  let (bp, br, _) = liveBodyPoseForRod(w, ib)
  let moving = sim.kind == btDynamic or sim.kind == btKinematic
  let linV = if moving: w.arena.states[ib].linVel else: zeroVec3[T]()
  let angV = if moving: w.arena.states[ib].angVel else: zeroVec3[T]()
  case sim.colliderKind
  of ckConvex:
    result = f.markEulerianSolid(sim.shape, bp, bp, br, linV, angV, owner, countOnly)
  of ckCompound:
    let cIdx = int(sim.staticColliderIdx)
    if cIdx >= 0 and cIdx < w.compounds.len:
      for ci in 0 ..< w.compounds[cIdx].children.len:
        let ch = w.compounds[cIdx].children[ci]
        let cPos = bp + rotate(br, ch.localXf.translation)
        let cRot = normalize(br * ch.localXf.rotation)
        result += f.markEulerianSolid(ch.shape, cPos, bp, cRot, linV, angV, owner, countOnly)
  else: discard

proc setEulerianTwoWay*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle; body: BodyHandle; enabled = true) =
  ## Registers (or with enabled = false unregisters) a dynamic rigid body for two-way coupling with
  ## the Eulerian fluid fh: the fluid pressure acts back on the body and the body receives the
  ## explicit buoyancy -rho_f * V_vox * g (hydrostatic splitting, Note 271 D2).
  ## Raises ValueError for an invalid fluid or body handle, a non-dynamic or sensor body, a fluid with
  ## couplesRigidBodies = false, a grid with any open side or open user cell (D3), or a fluidDensity
  ## that is not finite and > 0.
  let fi = int(fh)
  if fi < 0 or fi >= w.eulerianFluids.len:
    raise newException(ValueError, "setEulerianTwoWay: invalid Eulerian handle")
  let dIdx = int(w.arena.denseIndex(body))
  if dIdx < 0:
    raise newException(ValueError, "setEulerianTwoWay: invalid body handle")
  template f: untyped = w.eulerianFluids[fi]
  let key = twoWayKey(body)
  var at = -1
  for b in 0 ..< f.twoWay.len:
    if f.twoWay[b].key == key: at = b
  if not enabled:
    if at >= 0:
      f.twoWay.delete(at)
      f.ensureTwoWayStorage()
      f.prevValid = false
      for c in 0 ..< f.solidOwner.len: f.solidOwner[c] = -1
      if f.freeSurface.enabled:
        f.fsSyncBodies()
        w.fsPrepareGeometry(fi)
    return
  if w.arena.sims[dIdx].kind != btDynamic:
    raise newException(ValueError, "setEulerianTwoWay: body must be dynamic")
  if w.arena.sims[dIdx].isSensor:
    raise newException(ValueError, "setEulerianTwoWay: sensor bodies cannot be coupled")
  if not f.cfg.couplesRigidBodies:
    raise newException(ValueError, "setEulerianTwoWay: fluid has couplesRigidBodies = false")
  let rho = f.cfg.fluidDensity
  if not (rho > T(0)) or rho.isNaN or rho == T(Inf):
    raise newException(ValueError, "setEulerianTwoWay: fluidDensity must be finite and > 0")
  if f.hasOpenCells():
    raise newException(ValueError, "setEulerianTwoWay: two-way coupling needs a closed or periodic grid (no ebOpen side or eckOpen cell)")
  if at >= 0: return
  var rec = EulerianTwoWayBody[T](key: key, vVox: T(-1), closed: true)
  rec.com = w.arena.sims[dIdx].pos
  f.twoWay.add rec
  f.ensureTwoWayStorage()
  f.prevValid = false
  if f.freeSurface.enabled:
    f.fsSyncBodies()
    w.fsPrepareGeometry(fi)

proc eulerianTwoWayBodies*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle): seq[BodyHandle] =
  ## Registered two-way bodies of fluid fh, in registration order.
  let fi = int(fh)
  if fi < 0 or fi >= w.eulerianFluids.len: return @[]
  for b in w.eulerianFluids[fi].twoWay: result.add twoWayHandle(b.key)

proc eulerianFluidWrench*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle; body: BodyHandle): tuple[force, torque: Vec3[T]] =
  ## Last substep's pressure force and torque plus buoyancy on body (N, N m); zero if not coupled.
  let fi = int(fh)
  if fi < 0 or fi >= w.eulerianFluids.len: return (zeroVec3[T](), zeroVec3[T]())
  let key = twoWayKey(body)
  for b in w.eulerianFluids[fi].twoWay:
    if b.key == key: return (b.force, b.torque)
  (zeroVec3[T](), zeroVec3[T]())

const eulerianAddedMassEstimate = 0.5   ## C_a used only for the pre-solve position predictor (sphere value)

proc applyEulerianBuoyancy[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Pre-solve predictor (runs after gravity, before contacts and position integration). The fluid
  ## solve runs post-solve (D6), so without a predictor the position update would see gravity alone:
  ## a neutral body would sink by g h^2 per substep and a very light one would be launched by an
  ## uncorrected buoyancy impulse. Every awake two-way body therefore gets the estimated net
  ## acceleration a = g (gs - q) / (1 + C q), q = rho_f V_vox / m, C = 0.5, in place of g * gs; the
  ## post-solve fluid hook removes this predictor again, applies the exact explicit buoyancy
  ## -rho_f V_vox g (D2) and lets the coupled solve supply the real added mass (Note 272).
  ## q = 1 gives a = 0 exactly, so a neutral body stays exactly at rest (S68-1).
  for fi in 0 ..< w.eulerianFluids.len:
    if w.eulerianFluids[fi].twoWay.len == 0 or not w.eulerianFluids[fi].cfg.couplesRigidBodies: continue
    if w.eulerianFluids[fi].freeSurface.enabled:
      w.fsPredict(fi, h)
      continue
    let rho = w.eulerianFluids[fi].cfg.fluidDensity
    for b in 0 ..< w.eulerianFluids[fi].twoWay.len:
      let dIdx = int(w.arena.denseIndex(twoWayHandle(w.eulerianFluids[fi].twoWay[b].key)))
      w.eulerianFluids[fi].twoWay[b].preOn = false
      w.eulerianFluids[fi].twoWay[b].preDv = zeroVec3[T]()
      if dIdx < 0 or w.arena.sims[dIdx].kind != btDynamic or w.arena.isSleeping(dIdx): continue
      if w.eulerianFluids[fi].twoWay[b].vVox < T(0):
        w.eulerianFluids[fi].ensureTwoWayStorage()
        let n = w.rasterizeEulerianBody(w.eulerianFluids[fi], dIdx, int32(b), true)
        let hc = w.eulerianFluids[fi].cfg.h
        w.eulerianFluids[fi].twoWay[b].vVox = T(n) * hc * hc * hc
      let q = rho * w.eulerianFluids[fi].twoWay[b].vVox * w.arena.states[dIdx].invMass
      let gs = w.arena.sims[dIdx].gravityScale
      let aF = (gs - q) / (T(1) + T(eulerianAddedMassEstimate) * q)
      let dv = (w.cfg.gravity * (aF - gs)) * h
      w.arena.states[dIdx].linVel = w.arena.states[dIdx].linVel + dv
      w.eulerianFluids[fi].twoWay[b].preDv = dv
      w.eulerianFluids[fi].twoWay[b].preOn = true

proc stepEulerianTwoWaySubstep[T: SomeFloat](w: var PhysicsWorld[T]; fi: int; h: T) =
  ## Note 271 §3 for one fluid with two-way bodies.
  let nB = w.arena.len
  template f: untyped = w.eulerianFluids[fi]
  if f.hasOpenCells():
    raiseNumerical(numericalDiagnostic(nfOutOfRange, npApi, nsEulerian, fi, cstring("boundary")))
  f.resetCellsFromUser()
  f.ensureTwoWayStorage()
  if f.denseToTwoWay.len != nB: f.denseToTwoWay.setLen(nB)
  for i in 0 ..< nB: f.denseToTwoWay[i] = -1
  let nTw = f.twoWay.len
  for b in 0 ..< nTw:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d >= 0 and f.denseToTwoWay[d] < 0: f.denseToTwoWay[d] = int32(b)
  for c in 0 ..< f.solidOwner.len: f.solidOwner[c] = -1
  # one-way bodies first (arena order), then two-way bodies in registration order (first wins)
  for ib in 0 ..< nB:
    if w.arena.sims[ib].isSensor or f.denseToTwoWay[ib] >= 0: continue
    discard w.rasterizeEulerianBody(f, ib, -1, false)
  for b in 0 ..< nTw:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0: continue
    discard w.rasterizeEulerianBody(f, d, int32(b), false)
  # replace the pre-solve predictor by the exact explicit buoyancy (D2): U* = v - preDv - h rho_f V g / m
  let rhoF = f.cfg.fluidDensity
  for b in 0 ..< nTw:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0:
      f.faceVel[b] = default(array[6, T])
      continue
    let lv0 = w.arena.states[d].linVel
    let av0 = w.arena.states[d].angVel
    f.faceVel[b] = [lv0.x, lv0.y, lv0.z, av0.x, av0.y, av0.z]
    if not f.twoWay[b].preOn: continue
    let q = rhoF * f.twoWay[b].vVox * w.arena.states[d].invMass
    w.arena.states[d].linVel = (w.arena.states[d].linVel - f.twoWay[b].preDv) + (w.cfg.gravity * (-q)) * h
  # mass properties, lever-arm origin and current velocities
  for b in 0 ..< nTw:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    if d < 0:
      f.couplings[b].invMass = T(0)
      for q in 0 .. 8: f.couplings[b].invInertiaWorld[q] = T(0)
      for q in 0 .. 5: f.twoWay[b].vel[q] = T(0)
      continue
    let (bp, _, _) = liveBodyPoseForRod(w, d)
    f.twoWay[b].com = bp
    f.couplings[b].invMass = w.arena.states[d].invMass
    let m = w.arena.sims[d].invInertiaWorld
    for r in 0 .. 2:
      for c in 0 .. 2:
        f.couplings[b].invInertiaWorld[3 * r + c] = (if r == 0: m.cols[c].x elif r == 1: m.cols[c].y else: m.cols[c].z)
    let lv = w.arena.states[d].linVel
    let av = w.arena.states[d].angVel
    f.twoWay[b].vel = [lv.x, lv.y, lv.z, av.x, av.y, av.z]
  f.buildTwoWayCouplings()
  for b in 0 ..< nTw: f.preVel[b] = f.twoWay[b].vel
  # preVel holds the pre-step velocities while the step updates twoWay[b].vel
  f.stepEulerianTwoWaySolidsSet(h, w.cfg.gravity)
  f.storeRasterState()
  let rho = f.cfg.fluidDensity
  let wakeThr = w.sleepCfg.maxMovement * h
  for b in 0 ..< nTw:
    let d = int(w.arena.denseIndex(twoWayHandle(f.twoWay[b].key)))
    let buoy = w.cfg.gravity * (-rho * f.twoWay[b].vVox)
    f.twoWay[b].force = f.twoWay[b].force + buoy
    if d < 0: continue
    let old = f.preVel[b]
    let nv = f.twoWay[b].vel
    let dv = vec3(nv[0] - old[0], nv[1] - old[1], nv[2] - old[2])
    let dw = vec3(nv[3] - old[3], nv[4] - old[4], nv[5] - old[5])
    if w.arena.isSleeping(d):
      # D7: a sleeping body is woken (and takes the impulse) only when the fluid impulse is noticeable
      let rad = granularShapeBound(w.arena.sims[d].shape)
      if length(dv) + length(dw) * rad > wakeThr:
        w.wakeIslandOf(d)
      else:
        f.twoWay[b].vel = old
        continue
    w.arena.states[d].linVel = vec3(nv[0], nv[1], nv[2])
    w.arena.states[d].angVel = vec3(nv[3], nv[4], nv[5])

proc stepEulerianSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Advances every Eulerian fluid by one world substep. Rigid bodies (convex and compound,
  ## non-sensor) are rasterised as kinematic solid cells; the fluid exerts no force back, except on
  ## bodies registered with setEulerianTwoWay (Slice 68).
  let nB = w.arena.len
  for fi in 0 ..< w.eulerianFluids.len:
    template f: untyped = w.eulerianFluids[fi]
    if not w.numerical.freeSurfaceFault.isOk: break
    if f.freeSurface.enabled:
      w.stepFreeSurfaceWorld(fi, h)
      continue
    if f.twoWay.len > 0 and f.cfg.couplesRigidBodies:
      w.stepEulerianTwoWaySubstep(fi, h)
      continue
    f.resetCellsFromUser()
    if f.cfg.couplesRigidBodies:
      for ib in 0 ..< nB:
        let sim = w.arena.sims[ib]
        if sim.isSensor: continue
        let (bp, br, _) = liveBodyPoseForRod(w, ib)
        let moving = sim.kind == btDynamic or sim.kind == btKinematic
        let linV = if moving: w.arena.states[ib].linVel else: zeroVec3[T]()
        let angV = if moving: w.arena.states[ib].angVel else: zeroVec3[T]()
        case sim.colliderKind
        of ckConvex:
          f.markEulerianSolid(sim.shape, bp, bp, br, linV, angV)
        of ckCompound:
          let cIdx = int(sim.staticColliderIdx)
          if cIdx >= 0 and cIdx < w.compounds.len:
            for ci in 0 ..< w.compounds[cIdx].children.len:
              let ch = w.compounds[cIdx].children[ci]
              let cPos = bp + rotate(br, ch.localXf.translation)
              let cRot = normalize(br * ch.localXf.rotation)
              f.markEulerianSolid(ch.shape, cPos, bp, cRot, linV, angV)
        else: discard
    f.stepEulerianSolidsSet(h, w.cfg.gravity)

include ./world_free_surface
include ./world_variable_mass
include ./world_tendon
include ./world_hydroelastic
include ./world_thermal
include ./world_cfd_dem
include ./world_drivetrain
include ./world_vehicle_aero
include ./world_tracked
include ./world_hydraulic
include ./world_flex
include ./world_flight

func hasActivePostSolveSubsystems[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.flex.liveCount > 0 or
  w.articulations.len > 0 or w.cosseratRods.len > 0 or w.mpmSystems.len > 0 or
    w.granularSystems.len > 0 or w.eulerianFluids.len > 0 or w.mooringSystem.isActive()

proc stepPostSolveSubsystemsSubstep[T: SomeFloat](
  w: var PhysicsWorld[T]; h: T; velIters: int;
) {.inline.} =
  if w.articulations.len > 0: w.stepArticulationsSubstep(h, velIters)
  if w.cosseratRods.len > 0: w.stepCosseratRodsSubstep(h)
  if w.flex.liveCount > 0: w.stepFlexSubstep(h)
  if w.mooringSystem.isActive(): w.stepMooringSubstep(h)
  if w.mpmSystems.len > 0: w.stepMlsMpmSubstep(h)
  if w.cfdDemLinks.len > 0: w.stepCfdDemSubstep(h)
  if w.granularSystems.len > 0: w.stepGranularSubstep(h)
  if w.cfdDemLinks.len > 0: w.finishCfdDemGrains(h)
  if w.eulerianFluids.len > 0: w.stepEulerianSubstep(h)
  if w.cfdDemLinks.len > 0: w.correctCfdDemTransport(h)
  if w.cfdDemLinks.len > 0: w.finishCfdDemMomentum()
  if w.flight.liveCount > 0: w.endFlightSubstep(h)

func canRunIslandParallel[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.flight.liveCount == 0 and not w.hasActivePreSolveFields() and not w.hasActivePostSolveSubsystems() and w.hydro.count == 0

proc runSerialNarrowphase[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  ## Serial narrowphase + sorted-merge contact cache + waking across contact edges.
  let wPtr = addr w
  for k in 0 ..< w.scratch.pairs.len:
    var ms: array[MaxTerrainManifolds, ContactManifold[T]]
    let nM = evalNarrowPairMulti(wPtr, k, dt, ms)
    if nM == 0:
      continue
    let ia = w.scratch.pairs[k].a
    let ib = w.scratch.pairs[k].b
    if w.arena.sims[ia].isSensor or w.arena.sims[ib].isSensor:
      for c in 0 ..< nM:
        w.recordSensorManifold(ia, ib, ms[c])
      continue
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

      let muOv =
        if w.pairFrictionOverride != nil:
          evalWorldFriction(w, ia, ib)
        else:
          T(-1)
      w.scratch.contacts.add(buildSolverContact(w.arena, ia, ib, ms[c], cIdx, w.cfg, muOv))

proc prepareIslandsAndColors[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Joint preparation, cross-joint waking, island building, constraint coloring
  ## and deltaPos/deltaRotVec zeroing (shared by step and stepParallel).
  let nBodies = w.arena.len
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

  if w.tendonSystem.slots.len > 0:
    w.tdPrepareIslands()
  if w.hydraulics.liveCount > 0:
    w.hyPrepareIslands()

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
  if w.tendonSystem.slots.len > 0:
    w.tdAssignIslands()
  colorConstraintsInto(nBodies, w.scratch.colorEdges, w.lastColors, w.scratch.bodyMask)

  for i in 0 ..< nBodies:
    w.arena.states[i].deltaPos = zeroVec3[T]()
    w.arena.states[i].deltaRotVec = zeroVec3[T]()

proc partitionIslandsForParallel[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Partitions contacts & joints by island and collects active islands with LPT work
  ## estimates. Only needed when the island-parallel path may run.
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

  if w.tendonSystem.slots.len > 0:
    w.tdPartition()
  if w.hydraulics.liveCount > 0:
    w.hyPartition()

proc runSerialSubsteps[T: SomeFloat](
  w: var PhysicsWorld[T]; mode: SerialContactMode; substeps, velIters: int; h: T; soft: SoftCoeffs[T];
) =
  ## Kernel 1: unified serial TGS_Soft substep loop shared by step() and by
  ## stepParallel()'s serial / single-thread fallbacks (all solve orders).
  let nBodies = w.arena.len
  if mode == scmColoredSimd:
    packColorBucketsWide4(w.arena, w.scratch.contacts, w.lastColors, w.scratch.simdScratch)

  for s in 0 ..< substeps:
    if not w.numerical.freeSurfaceFault.isOk: break
    if not w.flight.fault.isOk: break
    if w.flex.liveCount > 0: w.beginFlexSubstep(h)
    if w.flight.liveCount > 0: w.beginFlightSubstep(h, fkSerial)
    for i in 0 ..< nBodies:
      integrateBodyForces(w, i, h)
    w.stepPreSolveFieldsSubstep(h)
    let tendons = w.tendonSystem.intactCount > 0
    if tendons: w.tdPrepareAll(h)
    let hydraulics = w.hydraulics.liveCount > 0
    if hydraulics: w.hyPrepareAll(h)

    if w.cfg.enableWarmStarting:
      case mode
      of scmCanonical: warmStartContacts(w.arena, w.scratch.contacts)
      of scmColoredScalar: runColorPhaseScalarSerial(w, soft, h, cpWarmStart)
      of scmColoredSimd: runColorPhaseSimdSerial(w, soft, h, cpWarmStart)
      warmStartJoints(w.arena, w.joints)
      if tendons: w.tdWarmAll()
    else:
      case mode
      of scmCanonical: resetContactImpulses(w.scratch.contacts)
      of scmColoredScalar: runColorPhaseScalarSerial(w, soft, h, cpResetImpulses)
      of scmColoredSimd: runColorPhaseSimdSerial(w, soft, h, cpResetImpulses)
      resetJointImpulses(w.joints)
      if tendons: w.tdWarmAll()
    if s > 0 and w.hydro.count > 0: w.refreshHydroPatches(h)
    let hydroRows = w.hydro.patches.len > 0
    if hydroRows: w.hydroWarmStart()

    for iter in 0 ..< velIters:
      case mode
      of scmCanonical: solveContacts(w.arena, w.scratch.contacts, soft, h, w.cfg.maxPenetrationBias, true)
      of scmColoredScalar: runColorPhaseScalarSerial(w, soft, h, cpSolveBias)
      of scmColoredSimd: runColorPhaseSimdSerial(w, soft, h, cpSolveBias)
      if hydroRows: w.hydroSolve(h)
      solveJoints(w.arena, w.joints, h, true)
      if tendons: w.tdSolveAll(h, true)
      if hydraulics: w.hySolveAll(h)

    for i in 0 ..< nBodies:
      integrateBodyPosition(w, i, h)

    if w.cfg.enableRelaxation:
      case mode
      of scmCanonical: solveContacts(w.arena, w.scratch.contacts, soft, h, w.cfg.maxPenetrationBias, false)
      of scmColoredScalar: runColorPhaseScalarSerial(w, soft, h, cpSolveRelax)
      of scmColoredSimd: runColorPhaseSimdSerial(w, soft, h, cpSolveRelax)
      if hydroRows: w.hydroRelax()
      solveJoints(w.arena, w.joints, h, false)
      if tendons: w.tdSolveAll(h, false)
      if hydraulics: w.hySolveAll(h, false)

    accumulateJointSubstepImpulses(w.arena, w.joints)
    if tendons: w.tdAccumulateAll(h, s)
    if hydraulics: w.hyAccumulateAll(h)
    w.stepPostSolveSubsystemsSubstep(h, velIters)

  if w.hydro.patches.len > 0: w.hydroFinish(h)
  case mode
  of scmCanonical: applyRestitution(w.arena, w.scratch.contacts)
  of scmColoredScalar: runColorPhaseScalarSerial(w, soft, h, cpRestitution)
  of scmColoredSimd: runColorPhaseSimdSerial(w, soft, h, cpRestitution)
  if mode == scmColoredSimd:
    unpackColorBucketsWide4(w.scratch.contacts, w.scratch.simdScratch)

proc stepUnchecked[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  ## Advances the rigid-body world by dt seconds using TGS_Soft (zero steady-state allocs).
  if dt <= T(0):
    return
  if w.thermal.count > 0: w.thermalPreStep()
  w.lastBrokenJoints.setLen(0)
  if w.tendonSystem.slots.len > 0:
    w.tdBeginFrame(dt)

  let substeps = max(1, w.cfg.substeps)
  let velIters = max(1, w.cfg.velocityIterations)
  let h = dt / T(substeps)
  let soft = computeSoftCoeffs(w.cfg.contactHertz, w.cfg.contactDampingRatio, h)

  # 1. Incremental persistent BVH broadphase update & zero-alloc sorted pairs
  w.refreshBroadphase(dt)

  # 2. Narrowphase + sorted-merge contact cache + waking across contact edges
  w.cache.beginFrame()
  w.scratch.contacts.setLen(0)
  w.scratch.sensorContacts.setLen(0)
  w.scratch.islandEdges.setLen(0)
  w.scratch.colorEdges.setLen(0)
  w.runSerialNarrowphase(dt)
  if w.hydro.count > 0 or w.hydro.infos.len > 0: w.buildHydroPatches(dt)
  w.prepareIslandsAndColors()

  # 3. TGS_Soft Substep Loop (Kernel 1)
  w.runSerialSubsteps(resolveSerialContactMode[T](w.cfg.solveOrder), substeps, velIters, h, soft)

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
    substep: int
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
  withWorkerCollisionSink(w, w):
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
    if w.tendonSystem.slots.len > 0:
      # Tendons can pull initially separated bodies into overlapping bounds.
      let pairCapacity = max(16, 2 * w.arena.len)
      for t in 0 ..< nThreads:
        if w.scratch.bpThreadPairs[t].capacity < pairCapacity:
          var grown = newSeqOfCap[BodyPair](pairCapacity)
          for pair in w.scratch.bpThreadPairs[t]: grown.add pair
          w.scratch.bpThreadPairs[t] = move(grown)
        if w.scratch.bpThreadStacks[t].capacity < 64:
          var grown = newSeqOfCap[int32](64)
          for node in w.scratch.bpThreadStacks[t]: grown.add node
          w.scratch.bpThreadStacks[t] = move(grown)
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
  withWorkerCollisionSink(w, w):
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
          if w[].arena.sims[ia].isSensor or w[].arena.sims[ib].isSensor:
            for ci in 0 ..< nM:
              w[].scratch.narrowManifolds[baseSlot + ci] = ms[ci]
          else:
            for ci in 0 ..< nM:
              if warm:
                let prevIdx = w[].cache.lookupPrevIndex(makePairKey(ia, ib, uint8(ci)))
                if prevIdx >= 0:
                  applyWarmStartFromEntry(w[].cache.prev[prevIdx], ms[ci])
              w[].scratch.narrowManifolds[baseSlot + ci] = ms[ci]
              let muOv =
                if w[].pairFrictionOverride != nil:
                  evalWorldFriction(w[], ia, ib)
                else:
                  T(-1)
              w[].scratch.narrowContacts[baseSlot + ci] = buildSolverContact(
                w[].arena, ia, ib, ms[ci], 0, w[].cfg, muOv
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
      of cpResetImpulses:
        for k in cLo ..< cHi:
          resetColorChunkWide4(w[].scratch.simdScratch.chunks[chStart + k])
        if tid == 0 and tCount > 0:
          for k in 0 ..< tCount:
            resetContactImpulsesOne(w[].scratch.contacts[int(w[].lastColors.buckets[c][tStart + k])])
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
      of cpResetImpulses:
        for k in kLo ..< kHi:
          resetContactImpulsesOne(w[].scratch.contacts[int(w[].lastColors.buckets[c][k])])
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
  withWorkerCollisionSink(w, w):
      let bar = c.barrier
      let soft = c.soft
      let h = c.h
      let maxPen = w[].cfg.maxPenetrationBias
      let useWide4 = c.useWide4
      let nBodies = w[].arena.len
      let ov = w[].lastColors.overflowColor
      let ovLen = w[].lastColors.buckets[ov].len
      let tendons = w[].hasActiveTendons()
      let hasSerialTail = ovLen > 0 or w[].joints.len > 0 or tendons
      var sense = false

      let bLo = (tid * nBodies) div numThreads
      let bHi = ((tid + 1) * nBodies) div numThreads

      if w[].flex.liveCount > 0:
        if tid == 0:
          w[].beginFlexSubstep(h)
        bar[].wait(sense)
      if w[].flight.liveCount > 0:
        if tid == 0:
          w[].beginFlightSubstep(h, fkTeam)
        bar[].wait(sense)
      for i in bLo ..< bHi:
        integrateBodyForces(w[], i, h)
      bar[].wait(sense)

      if w[].hasActivePreSolveFields():
        if tid == 0:
          w[].stepPreSolveFieldsSubstep(h)
        bar[].wait(sense)

      if tendons:
        if tid == 0:
          w[].tdPrepareAll(h)
        bar[].wait(sense)

      if w[].cfg.enableWarmStarting:
        runSubstepColorPhase(w, tid, numThreads, soft, h, maxPen, cpWarmStart, useWide4, bar, sense)
        if hasSerialTail:
          if tid == 0:
            for k in 0 ..< ovLen:
              warmStartOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])])
            warmStartJoints(w[].arena, w[].joints)
            if tendons: w[].tdWarmAll()
          bar[].wait(sense)
      else:
        runSubstepColorPhase(w, tid, numThreads, soft, h, maxPen, cpResetImpulses, useWide4, bar, sense)
        if hasSerialTail:
          if tid == 0:
            for k in 0 ..< ovLen:
              resetContactImpulsesOne(w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])])
            resetJointImpulses(w[].joints)
            if tendons: w[].tdWarmAll()
          bar[].wait(sense)

      for iter in 0 ..< c.velIters:
        runSubstepColorPhase(w, tid, numThreads, soft, h, maxPen, cpSolveBias, useWide4, bar, sense)
        if hasSerialTail:
          if tid == 0:
            for k in 0 ..< ovLen:
              solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])], soft, h, maxPen, true)
            solveJoints(w[].arena, w[].joints, h, true)
            if tendons: w[].tdSolveAll(h, true)
          bar[].wait(sense)

      for i in bLo ..< bHi:
        integrateBodyPosition(w[], i, h)
      bar[].wait(sense)

      if w[].cfg.enableRelaxation:
        runSubstepColorPhase(w, tid, numThreads, soft, h, maxPen, cpSolveRelax, useWide4, bar, sense)
        if hasSerialTail:
          if tid == 0:
            for k in 0 ..< ovLen:
              solveOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])], soft, h, maxPen, false)
            solveJoints(w[].arena, w[].joints, h, false)
            if tendons: w[].tdSolveAll(h, false)
          bar[].wait(sense)

      if tid == 0:
        accumulateJointSubstepImpulses(w[].arena, w[].joints)
        if tendons: w[].tdAccumulateAll(h, c.substep)

proc islandTaskWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr IslandTaskCtx[T]](ctx)
  let w = c.world
  withWorkerCollisionSink(w, w):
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
        let nTen = if isl < w[].scratch.islandTendons.len: w[].scratch.islandTendons[isl].len else: 0
        let nHy = if isl < w[].hydraulics.islandLists.len: w[].hydraulics.islandLists[isl].len else: 0

        for s in 0 ..< substeps:
          if not w.numerical.freeSurfaceFault.isOk: break
          for m in 0 ..< nMem:
            integrateBodyForces(w[], int(w[].lastIslands.members[isl][m]), h)

          for kt in 0 ..< nTen:
            w[].prepareTendon(int(w[].scratch.islandTendons[isl][kt]), h)
          for kh in 0 ..< nHy:
            w[].prepareHydraulic(int(w[].hydraulics.islandLists[isl][kh]), h)

          if warmStart:
            for k in 0 ..< nCon:
              let ci = int(w[].scratch.islandContacts[isl][k])
              warmStartOneContact(w[].arena, w[].scratch.contacts[ci])
            for k in 0 ..< nJnt:
              let ji = int(w[].scratch.islandJoints[isl][k])
              warmStartOneJoint(w[].arena, w[].joints[ji])
            for kt in 0 ..< nTen:
              w[].warmStartTendon(int(w[].scratch.islandTendons[isl][kt]))
          else:
            for k in 0 ..< nCon:
              let ci = int(w[].scratch.islandContacts[isl][k])
              resetContactImpulsesOne(w[].scratch.contacts[ci])
            for k in 0 ..< nJnt:
              let ji = int(w[].scratch.islandJoints[isl][k])
              resetOneJointImpulses(w[].joints[ji])
            for kt in 0 ..< nTen:
              w[].warmStartTendon(int(w[].scratch.islandTendons[isl][kt]))

          for iter in 0 ..< velIters:
            for k in 0 ..< nCon:
              let ci = int(w[].scratch.islandContacts[isl][k])
              solveOneContact(w[].arena, w[].scratch.contacts[ci], soft, h, maxPenBias, true)
            for k in 0 ..< nJnt:
              let ji = int(w[].scratch.islandJoints[isl][k])
              solveOneJoint(w[].arena, w[].joints[ji], h, true)
            for kt in 0 ..< nTen:
              w[].solveTendon(int(w[].scratch.islandTendons[isl][kt]), h, true)
            for kh in 0 ..< nHy:
              w[].solveHydraulic(int(w[].hydraulics.islandLists[isl][kh]), h)

          for m in 0 ..< nMem:
            integrateBodyPosition(w[], int(w[].lastIslands.members[isl][m]), h)

          if relax:
            for k in 0 ..< nCon:
              let ci = int(w[].scratch.islandContacts[isl][k])
              solveOneContact(w[].arena, w[].scratch.contacts[ci], soft, h, maxPenBias, false)
            for k in 0 ..< nJnt:
              let ji = int(w[].scratch.islandJoints[isl][k])
              solveOneJoint(w[].arena, w[].joints[ji], h, false)
            for kt in 0 ..< nTen:
              w[].solveTendon(int(w[].scratch.islandTendons[isl][kt]), h, false)
            for kh in 0 ..< nHy:
              w[].solveHydraulic(int(w[].hydraulics.islandLists[isl][kh]), h, false)

          for k in 0 ..< nJnt:
            let ji = int(w[].scratch.islandJoints[isl][k])
            accumulateOneJointSubstepImpulse(w[].arena, w[].joints[ji])

          for kt in 0 ..< nTen:
            w[].accumulateTendon(int(w[].scratch.islandTendons[isl][kt]), h, s)
          for kh in 0 ..< nHy:
            w[].accumulateHydraulic(int(w[].hydraulics.islandLists[isl][kh]), h)

        for k in 0 ..< nCon:
          let ci = int(w[].scratch.islandContacts[isl][k])
          applyRestitutionOneContact(w[].arena, w[].scratch.contacts[ci])

proc restitutionTeamWorker[T: SomeFloat](tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.} =
  ## Kernel 2b: single-wakeup parallel restitution over colored buckets
  ## (overflow color applied serially by tid 0), bitwise-identical to serial.
  let c = cast[ptr SubstepTeamCtx[T]](ctx)
  let w = c.world
  withWorkerCollisionSink(w, w):
      let bar = c.barrier
      var sense = false
      runSubstepColorPhase(w, tid, numThreads, c.soft, c.h, w[].cfg.maxPenetrationBias,
        cpRestitution, c.useWide4, bar, sense)
      let ov = w[].lastColors.overflowColor
      let ovLen = w[].lastColors.buckets[ov].len
      if ovLen > 0 and tid == 0:
        for k in 0 ..< ovLen:
          applyRestitutionOneContact(w[].arena, w[].scratch.contacts[int(w[].lastColors.buckets[ov][k])])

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

proc stepParallelUnchecked[T: SomeFloat](
  w: var PhysicsWorld[T];
  dt: T;
  pool: var ForkJoinPool;
  pCfg: ParallelWorldConfig = defaultParallelWorldConfig();
) =
  ## Deterministic multi-threaded TGS_Soft step producing 100% bitwise-identical
  ## worldStateHash to serial step(w, dt) across all thread counts.
  if dt <= T(0):
    return
  if w.thermal.count > 0: w.thermalPreStep()
  w.lastBrokenJoints.setLen(0)
  if w.tendonSystem.slots.len > 0:
    w.tdBeginFrame(dt)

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
  w.scratch.sensorContacts.setLen(0)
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
        let baseSlot = k * MaxTerrainManifolds
        if w.arena.sims[ia].isSensor or w.arena.sims[ib].isSensor:
          for c in 0 ..< nM:
            w.recordSensorManifold(ia, ib, w.scratch.narrowManifolds[baseSlot + c])
          continue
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
      w.runSerialNarrowphase(dt)

  if w.hydro.count > 0 or w.hydro.infos.len > 0: w.buildHydroPatches(dt)
  w.prepareIslandsAndColors()

  if w.flex.liveCount > 1 and pool.threadCount() > 1:
    w.flex.poolPtr = cast[pointer](addr pool)
  # 3. Dispatch: island-parallel (Kernel 3), intra-island team (Kernel 2) or serial (Kernel 1)
  let mode = resolveSerialContactMode[T](w.cfg.solveOrder)
  var islandParallel = false
  if w.canRunIslandParallel() and pool.threadCount() > 1:
    w.partitionIslandsForParallel()
    islandParallel = w.scratch.activeIslands.len >= pCfg.minParallelIslands

  if islandParallel:
    inc w.flight.islandRuns
    sortActiveIslandsLpt(w.scratch.activeIslands, w.scratch.islandWork)
    var iCtx = IslandTaskCtx[T](
      world: wPtr,
      substeps: substeps,
      velIters: velIters,
      h: h,
      soft: soft,
    )
    pool.parallelFor(w.scratch.activeIslands.len, 1, islandTaskWorker[T], addr iCtx)
    if w.tendonSystem.slots.len > 0:
      w.tdAdvanceNonDynamic(substeps, h)
  elif mode != scmCanonical and pool.threadCount() > 1 and w.scratch.contacts.len >= pCfg.minIntraIslandContacts and
      w.hydro.count == 0 and w.hydraulics.liveCount == 0:
    let useWide4 = mode == scmColoredSimd
    if useWide4:
      packColorBucketsWide4(w.arena, w.scratch.contacts, w.lastColors, w.scratch.simdScratch)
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
      if not w.numerical.freeSurfaceFault.isOk: break
      if not w.flight.fault.isOk: break
      barPtr[].reset()
      sCtx.substep = s
      pool.parallelTeam(substepTeamWorker[T], addr sCtx)
      w.stepPostSolveSubsystemsSubstep(h, velIters)
    barPtr[].reset()
    pool.parallelTeam(restitutionTeamWorker[T], addr sCtx)
    if useWide4:
      unpackColorBucketsWide4(w.scratch.contacts, w.scratch.simdScratch)
  else:
    w.runSerialSubsteps(mode, substeps, velIters, h, soft)


  w.flex.poolPtr = nil
  w.finishStepPostSolve(dt)

proc numericalPreflight[T: SomeFloat](w: var PhysicsWorld[T]; dt: T): NumericalDiagnostic =
  ## Shared dt, latch and pre-step checks. Does not mark geometry clean.
  if not isFiniteBits(dt):
    result = numericalDiagnostic(nfNonFinite, npPreStep, nsTime, -1, cstring("dt"))
  elif dt <= T(0):
    result = default(NumericalDiagnostic)
    return
  elif w.numerical.latched:
    return w.numerical.last
  elif w.numerical.cfg.maxDt > T(0) and dt > w.numerical.cfg.maxDt:
    result = numericalDiagnostic(nfOutOfRange, npPreStep, nsTime, -1, cstring("dt"))
  else:
    result = scanWorld(w, dt, npPreStep)
    if result.isOk and w.flight.flightUsed:
      result = flightDiagnostic(w, npPreStep)
      if result.isOk and not w.flight.fault.isOk:
        result = w.flight.fault
      if not result.isOk:
        w.flight.fault = result
        w.numerical.latched = true
  if not result.isOk:
    w.numerical.last = result

proc decodeCallbackFault[T: SomeFloat](w: PhysicsWorld[T]; key: uint64): NumericalDiagnostic =
  let kind = key shr 60
  let first = int((key shr 32) and 0x0FFFFFFF'u64)
  let second = int((key shr 4) and 0x0FFFFFFF'u64)
  let comp = key and 0xF'u64
  if kind == 1:
    result = numericalDiagnostic(nfNonFinite, npCallback, nsCallback, first, cstring("wind"), -1)
    result.component = case comp
      of 1: cstring("x")
      of 2: cstring("y")
      of 3: cstring("z")
      else: nil
  else:
    result = numericalDiagnostic(nfNonFinite, npCallback, nsCallback, first, cstring("pairFrictionOverride"), second)
    if first >= 0 and first < w.arena.sims.len:
      result.handle = packBodyHandle(w.arena.sims[first].handle)

proc collectStepFault[T: SomeFloat](w: var PhysicsWorld[T]; dt: T): NumericalDiagnostic =
  let cbKey = w.numerical.callbackKey.load()
  if cbKey != 0:
    result = decodeCallbackFault(w, cbKey)
  elif not w.numerical.fragment.isOk:
    result = w.numerical.fragment
  else:
    result = scanWorld(w, dt, npPostStep)
    if not w.numerical.freeSurfaceFault.isOk:
      result = w.numerical.freeSurfaceFault
    if result.isOk and not w.numerical.granularFault.isOk:
      result = w.numerical.granularFault
    if result.isOk and w.tendonSystem.slots.len > 0:
      result = w.tdCurrentFault()
    if result.isOk and w.numerical.collisionKey.load() != 0:
      result = numericalDiagnostic(nfDegenerateCollision, npPostStep, nsCollision, -1, cstring("collideBoxBox"))
  if result.isOk and not w.flight.fault.isOk:
    result = w.flight.fault
  if result.isOk:
    w.numerical.last = default(NumericalDiagnostic)
  else:
    w.numerical.last = result
    w.numerical.latched = true

template guardedWorldStep(w: var untyped; dt: untyped; call: untyped): NumericalDiagnostic =
  block:
    var guardedResult = default(NumericalDiagnostic)
    if w.numerical.cfg.policy == npLegacyOff and not w.numerical.latched:
      var flightBlocked = false
      if dt > T(0) and (w.flight.flightUsed or not w.flight.fault.isOk):
        if not isFiniteBits(dt):
          guardedResult = numericalDiagnostic(nfNonFinite, npPreStep, nsTime, -1, cstring("dt"))
        else:
          guardedResult = flightDiagnostic(w, npPreStep)
      if not guardedResult.isOk:
        flightBlocked = true
        w.flight.fault = guardedResult
        w.numerical.last = guardedResult
        w.numerical.latched = true
      if not flightBlocked:
        w.numerical.freeSurfaceFault = default(NumericalDiagnostic)
        if dt > T(0) and w.tendonSystem.slots.len > 0:
          w.tdClearFaults()
        call
        if not w.numerical.freeSurfaceFault.isOk:
          guardedResult = w.numerical.freeSurfaceFault
        elif dt > T(0) and w.tendonSystem.slots.len > 0:
          guardedResult = w.tdCurrentFault()
        if dt > T(0) and (w.flight.flightUsed or not w.flight.fault.isOk):
          var fd = w.flight.fault
          if fd.isOk: fd = flightDiagnostic(w, npPostStep)
          if not fd.isOk:
            w.flight.fault = fd
            if guardedResult.isOk: guardedResult = fd
            w.numerical.last = guardedResult
            w.numerical.latched = true
    else:
      guardedResult = numericalPreflight(w, dt)
      if guardedResult.isOk and dt > T(0):
        if geometryNeedsScan(w):
          w.markGeometryClean()
        w.numerical.callbackKey.store(0'u64)
        w.numerical.collisionKey.store(0'u64)
        w.numerical.fragment = default(NumericalDiagnostic)
        w.numerical.granularFault = default(NumericalDiagnostic)
        w.numerical.freeSurfaceFault = default(NumericalDiagnostic)
        if w.tendonSystem.slots.len > 0:
          w.tdClearFaults()
        let previousSink = swapCollisionSink(addr w.numerical.collisionKey)
        try:
          call
        finally:
          discard swapCollisionSink(previousSink)
        guardedResult = collectStepFault(w, dt)
    guardedResult

proc deliverStep[T: SomeFloat](w: PhysicsWorld[T]; d: NumericalDiagnostic) {.inline.} =
  if not d.isOk and w.numerical.cfg.policy == npStrict:
    raiseNumerical(d)

proc tryStep*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T): NumericalDiagnostic =
  ## Advances the world and returns a numerical diagnostic instead of raising NumericalError.
  guardedWorldStep(w, dt, w.stepUnchecked(dt))

proc tryStepParallel*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T; pool: var ForkJoinPool;
                                    pCfg: ParallelWorldConfig = defaultParallelWorldConfig()): NumericalDiagnostic =
  guardedWorldStep(w, dt, w.stepParallelUnchecked(dt, pool, pCfg))

proc step*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  ## Advances the world. In the default strict mode, numerical faults raise NumericalError.
  let d = guardedWorldStep(w, dt, w.stepUnchecked(dt))
  deliverStep(w, d)

proc stepParallel*[T: SomeFloat](
  w: var PhysicsWorld[T];
  dt: T;
  pool: var ForkJoinPool;
  pCfg: ParallelWorldConfig = defaultParallelWorldConfig();
) =
  ## Deterministic multi-threaded step with the same numerical checks as step().
  let d = guardedWorldStep(w, dt, w.stepParallelUnchecked(dt, pool, pCfg))
  deliverStep(w, d)

proc numericalRollbackPreflight*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T): NumericalDiagnostic =
  if w.numerical.cfg.policy == npLegacyOff and not w.numerical.latched:
    if not isFiniteBits(dt):
      result = numericalDiagnostic(nfNonFinite, npPreStep, nsTime, -1, cstring("dt"))
      w.numerical.last = result
    return
  numericalPreflight(w, dt)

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
  if w.cosseratRods.len > 0:
    h.updateUint64(uint64(w.cosseratRods.len))
    for i in 0 ..< w.cosseratRods.len:
      hashCosseratRod(h, w.cosseratRods[i])
  if w.mpmSystems.len > 0:
    h.updateUint64(uint64(w.mpmSystems.len))
    for i in 0 ..< w.mpmSystems.len:
      hashMpmSystem(h, w.mpmSystems[i])
  if w.granularSystems.len > 0:
    h.updateUint64(uint64(w.granularSystems.len))
    for i in 0 ..< w.granularSystems.len:
      hashGranularSystem(h, w.granularSystems[i])
  if w.eulerianFluids.len > 0:
    h.updateUint64(uint64(w.eulerianFluids.len))
    for i in 0 ..< w.eulerianFluids.len:
      hashEulerianFluid(h, w.eulerianFluids[i])
  if w.cfdDemLinks.len > 0: hashCfdDem(h, w)
  if w.thermal.count > 0:
    h.updateUint64(uint64(w.thermal.count))
    for i in 0 ..< w.arena.len:
      let bh = w.arena.handleAt(i)
      if w.thIsSlot(bh): h.update(w.thermal.slots[int(bh.index)].temperature)
  if w.emSystem.isActive():
    hashEmSystem(h, w.emSystem)
  if w.aeroSystem.isActive():
    hashAeroSystem(h, w.aeroSystem)
  if w.vehicleSystem.isActive():
    hashVehicleSystem(h, w.vehicleSystem)
  if w.trackedSystem.isActive():
    hashTrackedSystem(h, w.trackedSystem)
  if w.orbitalSystem.isActive():
    hashOrbitalSystem(h, w.orbitalSystem)
  if w.marineSystem.isActive():
    hashMarineSystem(h, w.marineSystem)
  if w.propulsionSystem.isActive():
    hashPropulsionSystem(h, w.propulsionSystem)
  if w.mooringSystem.isActive():
    hashMooringSystem(h, w.mooringSystem)
  if w.fractureSystem.enabled and w.fractureSystem.bodies.len > 0:
    hashFractureSystem(h, w.fractureSystem)
  if w.variableMassSystem.isActive():
    hashVariableMassSystem(h, w.variableMassSystem)
  if w.tendonSystem.slots.len > 0:
    hashTendons(h, w)
  if w.hydraulics.slots.len > 0:
    hashHydraulics(h, w)
  if w.flex.slots.len > 0:
    hashFlex(h, w)
  if w.flight.slots.len > 0 or w.flight.flightUsed:
    hashFlight(h, w)
  h.finish()
