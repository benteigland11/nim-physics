# Note 211 — Build Slice 53 Pre-Flight Spec Freeze (Cycle 210, Slot 2): Deterministic Binary Snapshot & Rollback

**Track:** Odd Hardening, Usability, Performance & External Validation Track (Cycles 208–211 -> Build Slice 53)  
**Date:** 2026-12-26 (Cycle 210, Slot 2)  
**Status:** Spec frozen for Slot 3 (Cycle 211) build. No Slice 53 code added to \`src/\` in this cycle. One read-only layout/visibility probe kept at \`vault/prototypes/cycle210_slice53_layout_probe.nim\`.

---

## 1. Inputs Carried Forward

- **Note 209 (Cycle 208, Slot 0):** Selected Deterministic Binary World Snapshot, Checkpoint & Rollback. Two-tier API (Tier 1 in-memory checkpoint, Tier 2 portable \`"NPHY"\` bytes). Live prototype \`vault/prototypes/cycle208_snapshot_probe.nim\` showed bit-exact 60-frame post-rollback \`worldStateHash\` parity (\`0x13E1E03925C9C67A\` f64 / \`0x3A528CDACA0ADE93\` f32, \`ARC == ORC\`, serial == 2-thread \`stepParallel\`), frame-31 contact-event continuity, 5/5 corruption rejections, and \`(allocCount: 0, deallocCount: 0)\` over 500 save+restore cycles. Also logged the \`enableWarmStarting = false\` divergence as Hardening Backlog #5 (Slice 55) — **out of scope for Slice 53**.
- **Note 210 (Cycle 209, Slot 1):** Rapier #910 check — deterministic tight BVH rebuild is bit-exact (\`0/48\` adversarial divergences, f64 & f32), so the BVH is **derived, not serialized**; \`universal-dynamic-bvh3d-nim\` v1.3.0 needs zero-alloc \`clear\` (+ optional \`insertFat\`). \`universal-gen-arena-nim\` v1.2.0 \`GenSlotTableSnapshot\` verified (FIFO replay, 8/8 corruption rejections, \`(0, 0)\` allocs over 1,000 cycles). **Slicing-by-4 CRC-32C** selected (\`1,087–1,103 MB/s\`, RFC 3720 \`"123456789" -> 0xE3069283\`), 20,000/20,000 fuzz rejections. Chunk matrix: core \`WCFG\`/\`AREN\`/\`SLEP\`/\`CACH\`/\`JNT1\`/\`PEVT\`, static geometry \`MESH\`/\`HFLD\`/\`COMP\`, honest \`seUnsupportedActiveSubsystem\` guard.

### 1.1 Header-shape reconciliation (decision)
Note 209 §4 sketched a short header (\`"NPHY"\` 4 | version u16 | scalarBytes u8 | flags u8 | chunks with \`id: uint16\` | trailing crc) — 8 bytes, CRC at end. The Cycle 210 task brief asks for a 24-byte header and a \`tag[4]\` envelope. **Frozen: 24-byte header with the CRC stored inside the header, and 8-byte \`tag[4] + len: uint32\` chunk envelopes.** Rationale: a fixed header lets a reader learn \`payloadLen\`/\`chunkCount\` before scanning, and 4-byte ASCII tags are self-describing in hex dumps. Nothing was implemented against the Note 209 sketch, so no compatibility break occurs.

---

## 2. Cartograph Search (Cycle 210, re-verified live)

- \`.cartograph/library/universal/\`: **45** widgets. \`.cartograph/library/modeling/\`: 4 Python/OpenSCAD widgets. \`.cartograph/departments/\`: only \`woodworking\` (presets, validators, \`doctor.py\`).
- \`rg -il 'codec|serial|snapshot|crc|binary|checkpoint|save|rollback' --glob widget.json\` matched only \`universal-fork-join-pool-nim\` ("serial fallback") and \`universal-curve-validation-nim\` ("binary-search"). Source-level \`rg\` over \`*.nim\` matched only incidental words ("serial fallback", "binary D_vg", "dmSymmetricBinary", "binary-search", \`pairs.binarySearch\`). **Binary codec / CRC / snapshot / serialization widgets: 0.**
- \`.cartograph/library/\` was only read, never edited.

| Widget | Library version | Installed copy | Source | Current relevant API |
| :--- | :--- | :--- | :--- | :--- |
| \`universal-gen-arena-nim\` | **1.1.0** (\`.cartograph/library/universal/universal-gen-arena-nim/widget.json\`, history \`1.0.0\`) | \`cg/universal_gen_arena_nim/\` (src identical: \`diff -r\` clean) | \`src/gen_arena_lib.nim\` (5,010 B) | \`GenSlotTable\` with **private** \`slots: seq[SlotEntry]\` (\`gen: uint32\`, \`denseIdx: int32\`), \`freeQueue: seq[uint32]\`, \`freeHead: int\`, \`denseToSlot: seq[uint32]\`; exported \`initGenSlotTable\`, \`len\`, \`isAlive\`, \`denseIndex\`, \`handleAt\`, \`allocSlot\`, \`freeSlot\`. \`freeSlot\` bumps \`gen\` and wraps \`0 -> 1\`. \`allocSlot\` compacts \`freeQueue\` when \`freeHead > 64 and freeHead*2 >= len\`. |
| \`universal-dynamic-bvh3d-nim\` | **1.2.0** (\`.cartograph/library/universal/universal-dynamic-bvh3d-nim/widget.json\`, history \`1.0.0\`, \`1.1.0\`) | \`cg/universal_dynamic_bvh3d_nim/\` (src identical) | \`src/dynamic_bvh3d_lib.nim\` (21,709 B) | \`DynamicBvh3D[T]\` with private \`nodes\`, \`root\`, \`freeList\`, \`nodeCount\`; exported \`leafCount\`, \`fatMargin\`, \`displacementMultiplier\`. \`insert(tree, itemId, bounds, doRotate = true): ProxyId\`, \`remove\`, \`update\`, \`fatBounds\`, queries. **No \`clear\`.** \`initDynamicBvh3D\` calls private \`growPool\` which chains free nodes \`0..cap-1\`. |
| \`universal-pair-events-nim\` | 1.0.0 | \`cg/universal_pair_events_nim/\` | \`src/pair_events_lib.nim\` | \`PairEventTracker[P]\`: \`prev*\`, \`curr*\`, \`nextPrev*\`, \`events*\` all exported — no accessor needed. |

Engine wrapper: \`src/nim_physics/collision/broadphase.nim\` defines its own layout-compatible \`DynamicBvh*[T]\` (L33) with \`sizeof\`/\`offsetOf\` guards against \`cgDbvh.DynamicBvh3D[T]\` and forwards via \`toCgTreeMut\` pointer-cast views. \`BodyArena[T].table*: cgArena.GenSlotTable\` is exported (\`arena.nim\`).

---

## 3. Source Audit (exact fields, verified against \`src/\`)

### 3.1 \`PhysicsWorld*[T]\` (\`src/nim_physics/dynamics/world.nim\` L183–211)

| Line | Field | Visibility | Slice 53 disposition |
| :--- | :--- | :--- | :--- |
| 184 | \`cfg*: SolverConfig[T]\` | exported | \`WCFG\` |
| 185 | \`sleepCfg*: SleepConfig[T]\` | exported | \`WCFG\` |
| 186 | \`arena*: BodyArena[T]\` | exported | \`AREN\` |
| 187 | \`bvh*: DynamicBvh[T]\` | exported | derived: rebuilt |
| 188 | \`cache*: ContactCache[T]\` | exported (\`prev*\`, \`curr*\` exported; \`cursor\` **private**, confirmed by compile probe) | \`CACH\` (\`prev\`); \`beginFrame\` resets \`curr\`/\`cursor\` |
| 189–191 | \`staticMeshes*\`, \`heightFields*\`, \`compounds*\` | exported | \`MESH\`, \`HFLD\`, \`COMP\` |
| 192–193 | \`joints*: seq[JointState[T]]\`, \`lastBrokenJoints*: seq[JointHandle]\` | exported | \`JNT1\` |
| 194 | \`sleepTrackers: seq[SleepTracker[T]]\` | **private** (compile probe: "undeclared field: 'sleepTrackers'") | \`SLEP\` — needs accessor |
| 195–196 | \`lastIslands*\`, \`lastColors*\` | exported | transient (cleared on restore) |
| 197 | \`scratch*: WorldScratch[T]\` | exported | transient (lengths cleared, capacity kept) |
| 198–199 | \`articulations*\`, \`artGenCounter: uint32\` (private, init \`1\`) | — | guard |
| 200–206 | \`cosseratRods*\`, \`mpmSystems*\`, \`emSystem*\`, \`aeroSystem*\`, \`vehicleSystem*\`, \`orbitalSystem*\`, \`fractureSystem*\` | exported | guard |
| 207 | \`pairEventTracker*: PairEventTracker[ContactPairPayload[T]]\` | exported | \`PEVT\` (\`prev\`) |
| 208–209 | \`lastContactEvents*: ContactEventBuffers[T]\`, \`lastActiveContacts*: seq[ContactEvent[T]]\` | exported | \`PEVT\` |
| 210–211 | \`pairFrictionOverride*\` (nimcall proc), \`pairFrictionUserPtr*: pointer\` | exported | not serializable |

There is **no \`WorldConfig\` type**; world configuration is \`SolverConfig[T]\` + \`SleepConfig[T]\` (\`initWorld\` L298–302). \`ParallelWorldConfig\` is a per-call argument to \`stepParallel\`, not world state.

### 3.2 Record types (declaration order = wire order)

- \`BodyState*[T]\` (\`arena.nim\`): \`linVel*: Vec3[T]\`, \`invMass*: T\`, \`angVel*: Vec3[T]\`, \`flags*: uint32\`, \`deltaPos*: Vec3[T]\`, \`deltaRotVec*: Vec3[T]\`. Flags: \`BodyFlagDynamic = 1\`, \`BodyFlagSleeping = 2\`, \`BodyFlagKinematic = 4\`.
- \`BodySim*[T]\`: \`kind*: BodyType\`, \`setKind*: BodySetKind\`, \`pos*: Vec3[T]\`, \`rot*: Quat[T]\`, \`colliderKind*: ColliderKind\`, \`staticColliderIdx*: int32\`, \`shape*: ConvexShape[T]\`, \`force*\`, \`torque*: Vec3[T]\`, \`invMass*: T\`, \`invInertiaBody*: Vec3[T]\`, \`invInertiaWorld*: Mat3[T]\`, \`friction*\`, \`restitution*\`, \`linDamping*\`, \`angDamping*\`, \`gravityScale*: T\`, \`collisionLayer*\`, \`collisionMask*: uint32\`, \`isSensor*: bool\`, \`handle*: BodyHandle\`.
- \`BodyMeta*\`: \`userData*: uint64\`, \`proxyId*: ProxyId\`, \`islandId*: int32\`, \`sleepTime*: float64\`, \`sleepSpheresInit*: bool\`, \`ccdEnabled*: bool\`. \`proxyId\` is derived (rebuilt). \`islandId\` **is** serialized because \`wakeIslandOf\` (L479–488) reads it between steps.
- \`BodyHandle* = cgArena.GenHandle\` = \`index*: uint32\`, \`gen*: uint32\`. \`JointHandle*\` = \`index*: uint32\`, \`gen*: uint32\`.
- \`SleepTracker*[T]\` (\`sleeping.nim\`): \`initialized*: bool\`, \`spheres*: array[3, Vec3[T]]\`, \`sleepTime*: T\`. \`SleepConfig*[T]\`: \`maxMovement*\`, \`timeBeforeSleep*: T\`.
- \`SolverConfig*[T]\` (\`solver.nim\`): \`gravity*: Vec3[T]\`, \`substeps*: int\`, \`velocityIterations*: int\`, \`contactHertz*\`, \`contactDampingRatio*\`, \`maxPenetrationBias*\`, \`restitutionThreshold*\`, \`hitEventThreshold*\`, \`speculativeMargin*: T\`, \`enableWarmStarting*\`, \`enableRelaxation*\`, \`enableSleeping*: bool\`, \`gyroMode*: GyroMode\`, \`solveOrder*: SolveOrder\`.
- \`ContactCache*[T]\`: \`prev*\`, \`curr*: seq[CachedContact[T]]\`, \`cursor: int\` (private). \`CachedContact*[T]\`: \`key*: PairKey\` (uint64), \`normal*: Vec3[T]\`, \`manifold*: ContactManifold[T]\`. \`ContactManifold*[T]\`: \`normal*: Vec3[T]\`, \`points*: array[4, ContactPoint[T]]\`, \`count*: int\`. \`ContactPoint*[T]\`: \`worldA*\`, \`worldB*\`, \`localA*\`, \`localB*: Vec3[T]\`, \`penetration*: T\`, \`featureId*: uint64\`, \`normalImpulse*\`, \`tangentImpulse1*\`, \`tangentImpulse2*: T\`.
- \`JointDef*[T]\` (\`joints.nim\` L44–73): \`kind*\`, \`bodyA*\`, \`bodyB*\`, \`localAnchorA*\`, \`localAnchorB*\`, \`localAxisA*\`, \`localAxisB*\`, \`localRefA*\`, \`localRefB*\`, \`localFrameA*\`, \`localFrameB*\`, \`refRot*\`, \`autoRefRot*\`, \`restLength*\`, \`hertz*\`, \`dampingRatio*\`, \`enableLimit*\`, \`lowerAngle*\`, \`upperAngle*\`, \`lowerTranslation*\`, \`upperTranslation*\`, \`enableSwingLimit*\`, \`swingLimitY*\`, \`swingLimitZ*\`, \`enableTwistLimit*\`, \`twistMin*\`, \`twistMax*\`, \`enableMotor*\`, \`motorMode*\`, \`motorSpeed*\`, \`motorTarget*\`, \`maxMotorTorque*\`, \`maxMotorForce*\`, \`servoHertz*\`, \`servoDampingRatio*\`, \`breakForce*\`, \`breakTorque*\`, \`collideConnected*\`.
- \`JointState*[T]\` (L75–95): \`alive*\`, \`broken*\`, \`gen*: uint32\`, \`def*\`, \`idxA*\`, \`idxB*: int32\`, \`distImpulse*: T\`, \`linImpulse*\`, \`angImpulse*: Vec3[T]\`, \`angImpulse1*\`, \`angImpulse2*\`, \`motorImpulse*\`, \`limitImpulse*\`, \`swingLimitImpulse*\`, \`twistLimitImpulse*: T\`, \`frameLinImpulse*\`, \`frameAngImpulse*: Vec3[T]\`, \`lastForce*\`, \`lastTorque*: T\`.
- Joints are an index-stable array with dead-slot reuse: \`addJoint\` (L780–803) reuses the first \`not alive\` slot with \`gen + 1\` (wrap \`high(uint32) -> 1\`), else appends with \`gen = 1\`. \`removeJoint\`/\`destroyBody\` (L472) only set \`alive = false\`. Dead slots are therefore serialized verbatim.
- \`ContactPairPayload*[T]\` (world L87–96): \`normal*\`, \`point*: Vec3[T]\`, \`maxPenetration*\`, \`totalNormalImpulse*\`, \`approachSpeed*\`, \`weightSum*: T\`, \`pointCount*: uint8\`, \`isSensor*: bool\`. \`ActivePair*[P]\`: \`key*: PairKey128\` (\`a*\`, \`b*: uint64\`), \`payload*: P\`.
- \`ContactEvent*[T]\`: \`bodyA*\`, \`bodyB*: BodyHandle\`, \`normal*\`, \`point*: Vec3[T]\`, \`maxPenetration*\`, \`totalNormalImpulse*: T\`, \`pointCount*: uint8\`, \`isSensor*: bool\`. \`ContactHitEvent*[T]\`: \`bodyA*\`, \`bodyB*\`, \`normal*\`, \`point*\`, \`approachSpeed*\`, \`totalNormalImpulse*\`. \`ContactEventBuffers*[T]\`: \`beginEvents*\`, \`persistEvents*\`, \`endEvents*: seq[ContactEvent[T]]\`, \`hitEvents*: seq[ContactHitEvent[T]]\`.
- \`lastContactEvents\`/\`lastActiveContacts\` are rebuilt every step from \`pairEventTracker.events\`/\`prev\` (\`collectContactEvents\`, L2544–2581) but depend on \`cfg.hitEventThreshold\` at that time, so they are stored explicitly rather than re-derived.
- \`ConvexShape*[T]\` (\`shapes.nim\`): \`convexRadius*: T\`, \`case kind*: ShapeKind\`: \`skSphere -> radius*: T\`; \`skBox -> halfExtents*: Vec3[T]\`; \`skCapsule -> halfHeight*\`, \`capsuleRadius*: T\`; \`skConvexHull -> vertices*: seq[Vec3[T]]\`, \`hullTris*: seq[array[3, int32]]\`.
- \`StaticTriMesh*[T]\`: \`verts*\`, \`indices*: seq[array[3,int32]]\`, \`faceNormals*\`, \`activeEdges*: seq[uint8]\`, \`triOrder*: seq[int32]\`, \`nodes*: seq[StaticBvhNode[T]]\`, \`bounds*: Aabb[T]\`. \`StaticBvhNode*[T]\`: \`bmin*\`, \`bmax*: Vec3[T]\`, \`leftOrFirst*\`, \`count*: int32\`.
- \`HeightField*[T]\`: \`nx*\`, \`nz*: int32\`, \`cellSizeX*\`, \`cellSizeZ*\`, \`invCellSizeX*\`, \`invCellSizeZ*: T\`, \`origin*: Vec3[T]\`, \`heights*: seq[T]\`, \`minH*\`, \`maxH*: T\`, \`bounds*: Aabb[T]\`.
- \`CompoundShape*[T]\`: \`children*: seq[CompoundChild[T]]\`, \`childOrder*: seq[int32]\`, \`nodes*: seq[CompoundBvhNode[T]]\`, \`localBounds*: Aabb[T]\`. \`CompoundChild*[T]\`: \`shape*\`, \`localXf*: Transform[T]\` (\`rotation*: Quat[T]\`, \`translation*: Vec3[T]\`), \`localAabb*: Aabb[T]\`, \`userData*: uint32\`. \`CompoundBvhNode*[T]\` has the same four fields as \`StaticBvhNode[T]\`.
- Static geometry arrays are append-only (\`createStaticTriMeshBody\` L365, \`createHeightFieldBody\` L389, \`createCompoundBody\` L442); \`destroyBody\` never removes entries, so orphaned entries are kept and serialized as-is. \`computeBodyAabb\` (L330) indexes them via \`staticColliderIdx\`.

### 3.3 Enum ordinals (wire values = \`ord\`, verified by probe)

| Enum | Wire values |
| :--- | :--- |
| \`BodyType\` | \`btStatic=0\`, \`btKinematic=1\`, \`btDynamic=2\` |
| \`BodySetKind\` | \`bsStatic=0\`, \`bsAwake=1\`, \`bsSleeping=2\` |
| \`ColliderKind\` | \`ckConvex=0\`, \`ckTriMesh=1\`, \`ckHeightField=2\`, \`ckCompound=3\` |
| \`ShapeKind\` | \`skSphere=0\`, \`skBox=1\`, \`skCapsule=2\`, \`skConvexHull=3\` |
| \`JointKind\` | \`jkDistance=0\`, \`jkBallSocket=1\`, \`jkHinge=2\`, \`jkPrismatic=3\`, \`jkWeld=4\`, \`jkSwingTwist=5\` |
| \`JointMotorMode\` | \`jmmVelocity=0\`, \`jmmServo=1\` |
| \`GyroMode\` (\`rotation_dynamics.nim\` L17) | \`gmNone=0\`, \`gmImplicitEuler=1\`, \`gmSplitting=2\` |
| \`SolveOrder\` | \`soCanonical=0\`, \`soColoredScalar=1\`, \`soColoredSimd=2\` |

### 3.4 Layout probe (\`vault/prototypes/cycle210_slice53_layout_probe.nim\`, Nim 2.4.4, ARC and ORC identical output)

In-memory \`sizeof\` (includes padding; the wire format is packed and does **not** use raw memory copies): \`BodyState\` 56/112, \`BodySim\` 200/336, \`BodyMeta\` 32, \`SleepTracker\` 44/88, \`SolverConfig\` 64/96, \`CachedContact\` 368/608, \`JointDef\` 240/464, \`JointState\` 340/648, \`ContactEvent\` 52/88, \`ContactHitEvent\` 48/80, \`StaticBvhNode\` 32/56 (f32/f64). \`sizeof(int) = 8\`, \`sizeof(bool) = 1\`. Probe confirmed \`sleepTrackers\` and \`ContactCache.cursor\` are private to external modules.

### 3.5 Optional-subsystem "active" predicates (frozen)

| Subsystem | Active when | Source |
| :--- | :--- | :--- |
| articulations | \`w.articulations.len > 0\` | worldStateHash L6765 |
| cosseratRods | \`w.cosseratRods.len > 0\` | L6769 |
| mpmSystems | \`w.mpmSystems.len > 0\` | L6773 |
| emSystem | \`w.emSystem.isActive()\` | \`electromagnetics.nim\` L160–168 |
| aeroSystem | \`w.aeroSystem.attachments.len > 0 or w.aeroSystem.wind != nil\` | conservative vs \`isActive\` (L89), which ignores inactive attachments and the wind callback |
| vehicleSystem | \`w.vehicleSystem.vehicles.len > 0 or w.vehicleSystem.soils.len > 0\` | \`registerBodySoil\` L4688 stores soils independently of vehicles |
| orbitalSystem | \`centrals.len > 0 or spacecraft.len > 0 or nbodyBodies.len > 0\` | conservative vs \`isActive\` (\`nbodyBodies.len >= 2\`) |
| fractureSystem | \`w.fractureSystem.enabled or w.fractureSystem.bodies.len > 0\` | conservative vs hash guard |

---

## 4. Frozen Public API — \`src/nim_physics/dynamics/snapshot.nim\` (NEW, Slot 3)

\`\`\`nim
type
  SnapshotError* = enum
    seOk
    seTruncated
    seBadMagic
    seUnsupportedVersion
    sePrecisionMismatch
    seBadFlags
    seChecksumMismatch
    seBadChunkLayout
    seDuplicateChunk
    seMissingChunk
    seChunkLengthMismatch
    seInvalidEnum
    seInvalidBool
    seNonFiniteValue
    seLimitExceeded
    seInconsistentState
    seTrailingBytes
    seUnsupportedActiveSubsystem
    seStaticGeometryRequired
    seEmptyCheckpoint

  SnapshotFlag* = enum
    sfStaticGeometry   ## bit 0: MESH/HFLD/COMP chunks are included
    sfPartial          ## bit 1: saved with allowPartial while an optional subsystem was active

  SnapshotFlags* = set[SnapshotFlag]

  SnapshotLimits* = object
    maxTotalBytes*: int        ## default 1 shl 30
    maxSlots*: int             ## default 16_777_216 (GenSlotTable slots)
    maxBodies*: int            ## default 16_777_216
    maxJoints*: int            ## default 16_777_216
    maxContacts*: int          ## default 67_108_864 (cache.prev)
    maxPairEvents*: int        ## default 67_108_864 (per list)
    maxStaticEntries*: int     ## default 1_048_576 (per MESH/HFLD/COMP array)
    maxShapeElements*: int     ## default 67_108_864 (hull verts/tris, mesh verts/tris/nodes, hf samples, compound children)

  SnapshotSaveResult* = object
    error*: SnapshotError
    data*: seq[byte]           ## empty unless error == seOk

  SnapshotLoadResult*[T: SomeFloat] = object
    error*: SnapshotError
    world*: PhysicsWorld[T]    ## initWorld[T]() defaults unless error == seOk

  WorldCheckpoint*[T: SomeFloat] = object
    bytes: seq[byte]           ## private; same "NPHY" v1 encoding as Tier 2
    scratchBytes: seq[byte]  ## private encode scratch (swapped in on success)
    valid: bool                ## private
    slotSnap: GenSlotTableSnapshot          ## private reusable decode scratch
    slotSeen: seq[uint8]                    ## private
    arenaStates: seq[BodyState[T]]          ## private staging
    arenaSims: seq[BodySim[T]]
    arenaMetas: seq[BodyMeta]
    sleep: seq[SleepTracker[T]]
    cachePrev: seq[CachedContact[T]]
    joints: seq[JointState[T]]
    broken: seq[JointHandle]
    pairPrev: seq[ActivePair[ContactPairPayload[T]]]
    evBegin, evPersist, evEnd: seq[ContactEvent[T]]
    evHit: seq[ContactHitEvent[T]]
    evActive: seq[ContactEvent[T]]
    meshes: seq[StaticTriMesh[T]]
    heightFields: seq[HeightField[T]]
    compounds: seq[CompoundShape[T]]
    hasStatic: bool

const
  SnapshotFormatVersion* = 1'u16
  SnapshotHeaderSize* = 24
  DefaultSnapshotFlags* = {sfStaticGeometry}

func defaultSnapshotLimits*(): SnapshotLimits

# Tier 1 — in-memory checkpoint / rollback
proc initWorldCheckpoint*[T: SomeFloat](initialCap: int = 65536): WorldCheckpoint[T]
proc saveCheckpoint*[T: SomeFloat](w: PhysicsWorld[T]; cp: var WorldCheckpoint[T];
  flags: SnapshotFlags = DefaultSnapshotFlags; allowPartial: bool = false): SnapshotError
proc restoreCheckpoint*[T: SomeFloat](w: var PhysicsWorld[T]; cp: var WorldCheckpoint[T];
  limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError
func checkpointLen*[T: SomeFloat](cp: WorldCheckpoint[T]): int
func checkpointBytes*[T: SomeFloat](cp: WorldCheckpoint[T]): lent seq[byte]
proc clearCheckpoint*[T: SomeFloat](cp: var WorldCheckpoint[T])   ## keeps capacity, marks invalid

# Tier 2 — portable bytes
proc saveWorldBytesInto*[T: SomeFloat](w: PhysicsWorld[T]; dst: var seq[byte];
  flags: SnapshotFlags = DefaultSnapshotFlags; allowPartial: bool = false): SnapshotError
proc saveWorldBytes*[T: SomeFloat](w: PhysicsWorld[T];
  flags: SnapshotFlags = DefaultSnapshotFlags; allowPartial: bool = false): SnapshotSaveResult
proc restoreWorldBytes*[T: SomeFloat](w: var PhysicsWorld[T]; data: openArray[byte];
  limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError
proc loadWorldBytes*[T: SomeFloat](data: openArray[byte];
  limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotLoadResult[T]

# Introspection
func activeOptionalSubsystems*[T: SomeFloat](w: PhysicsWorld[T]): seq[string]
func validateWorldBytes*(data: openArray[byte]; limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError
func snapshotErrorMessage*(e: SnapshotError): string
\`\`\`

Semantics (frozen):
1. **Tier 1 == Tier 2 bytes.** \`WorldCheckpoint[T].bytes\` holds exactly the \`"NPHY"\` v1 stream, so a checkpoint can be exported with \`checkpointBytes\` and fed to \`restoreWorldBytes\`, and Tier 1 gets CRC protection for free (Slicing-by-4 ≈ 1.09 GB/s, ~58 µs per 64 KB per Note 210).
2. **Save errors are atomic:** on any error \`saveCheckpoint\` leaves \`cp\` unchanged (the guard and subsystem checks run before any write; encoding targets a private scratch \`seq[byte]\` owned by \`cp\`, which is swapped into \`cp.bytes\` only on success, so \`cp\` content and \`valid\` are unchanged on error) and \`saveWorldBytesInto\` leaves \`dst\` unchanged. \`saveWorldBytes\` returns \`error != seOk\` with empty \`data\`.
3. **Restore errors are atomic:** decode + full validation happens into staging buffers; \`w\` is mutated only after every check passes. \`restoreCheckpoint\` on an invalid/cleared checkpoint returns \`seEmptyCheckpoint\`.
4. **\`restoreWorldBytes\` / \`restoreCheckpoint\` (in place):** replace cfg, sleepCfg, arena, sleepTrackers, cache.prev, joints, lastBrokenJoints, pair-event prev and the five event lists. If the stream has \`sfStaticGeometry\`, replace \`staticMeshes\`/\`heightFields\`/\`compounds\`; otherwise keep the destination's static geometry, and return \`seStaticGeometryRequired\` (without mutation) if any restored body has \`colliderKind != ckConvex\` whose \`staticColliderIdx\` is out of range for the kept arrays. Preserve \`pairFrictionOverride\`/\`pairFrictionUserPtr\` and all optional subsystems of the destination. Rebuild \`bvh\`; clear transient buffers.
5. **\`loadWorldBytes\`:** builds \`initWorld[T]()\` then restores. Callbacks are \`nil\`; optional subsystems are defaults. A stream without \`sfStaticGeometry\` that references static geometry returns \`seStaticGeometryRequired\`.
6. **Subsystem guard:** if any §3.5 predicate holds and \`allowPartial == false\`, save returns \`seUnsupportedActiveSubsystem\`. With \`allowPartial\`, save succeeds and sets \`sfPartial\`; subsystem state is not stored. Loaders accept \`sfPartial\` streams (they are valid rigid-world snapshots) — callers can inspect the flag via the header.
7. \`flags\` may only contain \`sfStaticGeometry\` on save (\`sfPartial\` is set by the saver); passing \`sfPartial\` in \`flags\` is ignored.

### 4.1 Re-exports — \`src/nim_physics.nim\`
Add \`snapshot\` to the dynamics import list and export list:
\`\`\`nim
import ./nim_physics/dynamics/[arena, islands, graph_color, sleeping, contact_cache, solver, joints, spatial, articulation, vehicle, world, snapshot]
...
export arena, islands, graph_color, sleeping, contact_cache, solver, joints, spatial, articulation, vehicle, world, snapshot
\`\`\`

---

## 5. Frozen Minimal Internal Additions

| File | Addition | Why |
| :--- | :--- | :--- |
| \`src/nim_physics/dynamics/world.nim\` | \`func sleepTrackersView*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[SleepTracker[T]] {.inline.} = w.sleepTrackers\` and \`proc sleepTrackersMut*[T: SomeFloat](w: var PhysicsWorld[T]): var seq[SleepTracker[T]] {.inline.} = w.sleepTrackers\` placed after \`initWorld\` | \`sleepTrackers\` is private (probe-confirmed); accessors keep the field unexported |
| \`src/nim_physics/collision/broadphase.nim\` | \`proc clear*[T: SomeFloat](tree: var DynamicBvh[T]) {.inline.}\` and \`proc insertFat*[T: SomeFloat](tree: var DynamicBvh[T]; userId: int32; fatBounds: Aabb[T]; doRotate: bool = true): ProxyId\` forwarding to \`cgDbvh.clear\` / \`cgDbvh.insertFat\` | wrapper type \`DynamicBvh[T]\` hides the cg procs |
| \`src/nim_physics.nim\` | import + export \`snapshot\` | §4.1 |

No change needed for \`cache\` (\`prev*\`/\`curr*\` exported; \`beginFrame*\` resets \`curr\` and private \`cursor\`), \`pairEventTracker\` (all fields exported), \`arena.table*\` (exported), or \`artGenCounter\` (not serialized). \`contact_cache.nim\`, \`arena.nim\`, \`joints.nim\` unchanged.

Restore-side BVH rebuild (frozen): \`w.bvh.clear()\`; for \`i in 0 ..< n\`: \`w.arena.metas[i].proxyId = w.bvh.insert(int32(i), w.computeBodyAabb(i))\` — same tight bounds used at body creation (L346–347). \`clear\` keeps \`fatMargin\`/\`displacementMultiplier\`.

Transient reset on restore (frozen): every \`seq\` field of \`w.scratch\` gets \`setLen(0)\` (capacity kept); \`lastIslands\` and \`lastColors\` sequences \`setLen(0)\` with counts zeroed; \`cache.curr.setLen(0)\` + \`cursor = 0\` via \`w.cache.beginFrame()\`; \`pairEventTracker.curr\`, \`nextPrev\`, \`events.*\` \`setLen(0)\`.

---

## 6. Frozen \`"NPHY"\` v1 Wire Format

All integers little-endian. \`S\` = scalar bytes (4 or 8). Floats are IEEE-754 binary32/binary64 in the stream's precision.

### 6.1 Primitive encodings
- \`u8\`, \`u16\`, \`u32\`, \`u64\`, \`i32\`: fixed width LE. \`bool\`: \`u8\`, \`0\` or \`1\`; any other value -> \`seInvalidBool\`. Enums: \`u8\` ordinal; out-of-range -> \`seInvalidEnum\`.
- \`int\` fields (\`SolverConfig.substeps\`, \`velocityIterations\`, \`ContactManifold.count\`): \`i32\`; must be \`>= 0\` (and \`count <= 4\`) -> else \`seInconsistentState\`.
- \`T\`: \`S\` bytes. Writer canonicalizes \`-0.0 -> +0.0\`. Reader canonicalizes \`-0.0 -> +0.0\` too (accepts foreign \`-0.0\`) and rejects NaN/Inf -> \`seNonFiniteValue\`.
- \`BodyMeta.sleepTime\` is \`float64\` regardless of \`T\`: always 8 bytes, same canonicalization/finite rules.
- \`Vec3\`: x, y, z. \`Quat\`: x, y, z, w. \`Mat3\`: \`cols[0]\`, \`cols[1]\`, \`cols[2]\`. \`Aabb\`: min, max. \`Transform\`: rotation, translation. \`BodyHandle\`/\`JointHandle\`: index \`u32\`, gen \`u32\`.

### 6.2 File header — exactly 24 bytes

| Offset | Size | Field | Value |
| :--- | :--- | :--- | :--- |
| 0 | 4 | magic | \`4E 50 48 59\` (\`"NPHY"\`) |
| 4 | 2 | formatVersion \`u16\` | \`1\` |
| 6 | 1 | scalarBytes \`u8\` | \`4\` or \`8\` |
| 7 | 1 | flags \`u8\` | bit 0 \`sfStaticGeometry\`, bit 1 \`sfPartial\`; bits 2–7 must be 0 -> else \`seBadFlags\` |
| 8 | 4 | payloadLen \`u32\` | bytes after the header (chunk region) |
| 12 | 4 | chunkCount \`u32\` | number of chunk envelopes in payload |
| 16 | 4 | reserved \`u32\` | \`0\`; nonzero -> \`seBadFlags\` |
| 20 | 4 | crc32c \`u32\` | Slicing-by-4 CRC-32C over header bytes \`[0, 20)\` followed by the payload |

Reader order: length >= 24 (\`seTruncated\`) -> magic -> version -> scalarBytes in {4, 8} and equals \`sizeof(T)\` (\`sePrecisionMismatch\`) -> flags/reserved -> \`payloadLen <= maxTotalBytes - 24\` (\`seLimitExceeded\`) -> \`24 + payloadLen == data.len\` (smaller \`seTruncated\`, larger \`seTrailingBytes\`) -> CRC (\`seChecksumMismatch\`) -> chunk walk.

### 6.3 Chunk envelope — 8 bytes + payload
\`tag[4]\` ASCII, \`len: u32\` payload length, payload. Chunks are contiguous; the walk must end exactly at \`payloadLen\`, and the envelope count must equal \`chunkCount\`, else \`seBadChunkLayout\`. Known tags must appear in canonical order \`WCFG < AREN < SLEP < CACH < JNT1 < PEVT < MESH < HFLD < COMP\` (unknown tags may appear anywhere); a known tag out of order or repeated -> \`seDuplicateChunk\` (out-of-order counts as layout violation: \`seBadChunkLayout\`). Unknown tags (anything else, including future \`ART1\`..\`FRC1\`) are skipped by \`len\`. Required: \`WCFG\`, \`AREN\`, \`SLEP\`, \`CACH\`, \`JNT1\`, \`PEVT\` -> missing \`seMissingChunk\`. \`MESH\`/\`HFLD\`/\`COMP\` are written iff \`sfStaticGeometry\` and the array is non-empty; a static chunk present while bit 0 is clear -> \`seBadChunkLayout\`. Every chunk payload must be consumed exactly -> else \`seChunkLengthMismatch\`.

Every \`count: u32\` is checked before allocation: \`count <= limit\` and \`count * minRecordBytes <= remaining chunk bytes\`, else \`seLimitExceeded\` / \`seTruncated\`.

### 6.4 \`WCFG\`
\`gravity\` Vec3; \`substeps\` i32; \`velocityIterations\` i32; \`contactHertz\`, \`contactDampingRatio\`, \`maxPenetrationBias\`, \`restitutionThreshold\`, \`hitEventThreshold\`, \`speculativeMargin\` T; \`enableWarmStarting\`, \`enableRelaxation\`, \`enableSleeping\` bool; \`gyroMode\` u8; \`solveOrder\` u8; \`sleepCfg.maxMovement\`, \`sleepCfg.timeBeforeSleep\` T. Size = \`11S + 13\`.

### 6.5 \`AREN\`
1. Slot table (\`GenSlotTableSnapshot\`, free queue compacted): \`slotCount\` u32; \`slotCount × { gen u32, denseIdx i32 }\`; \`freeCount\` u32; \`freeCount × slot u32\`; \`denseCount\` u32; \`denseCount × slot u32\`. Validated with \`validateSnapshot\` semantics (Note 210): every \`gen != 0\`; alive \`denseIdx in 0..<denseCount\` or \`-1\`; \`denseToSlot[d] in range\`; bijection; free entries dead, unique, in range; \`freeCount <= slotCount\`. Failure -> \`seInconsistentState\`.
2. \`bodyCount\` u32, must equal \`denseCount\`.
3. \`states[bodyCount]\`: \`linVel\` Vec3, \`invMass\` T, \`angVel\` Vec3, \`flags\` u32, \`deltaPos\` Vec3, \`deltaRotVec\` Vec3. (\`13S + 4\`)
4. \`sims[bodyCount]\`: \`kind\` u8, \`setKind\` u8, \`pos\` Vec3, \`rot\` Quat, \`colliderKind\` u8, \`staticColliderIdx\` i32, shape (§6.5.1), \`force\` Vec3, \`torque\` Vec3, \`invMass\` T, \`invInertiaBody\` Vec3, \`invInertiaWorld\` Mat3, \`friction\`, \`restitution\`, \`linDamping\`, \`angDamping\`, \`gravityScale\` T, \`collisionLayer\` u32, \`collisionMask\` u32, \`isSensor\` bool, \`handle\` (index u32, gen u32).
5. \`metas[bodyCount]\`: \`userData\` u64, \`islandId\` i32, \`sleepTime\` f64, \`sleepSpheresInit\` bool, \`ccdEnabled\` bool. (\`22\` bytes; \`proxyId\` omitted.)

Consistency: \`sims[d].handle == table.handleAt(d)\` for every dense \`d\`; \`ckConvex\` requires \`staticColliderIdx == -1\`; otherwise \`staticColliderIdx >= 0\` and, when static geometry is present in the stream, in range of the matching array. \`flags\` bits outside \`0x7\` -> \`seInconsistentState\`.

#### 6.5.1 \`ConvexShape\`
\`convexRadius\` T, \`kind\` u8, then: \`skSphere\`: \`radius\` T; \`skBox\`: \`halfExtents\` Vec3; \`skCapsule\`: \`halfHeight\` T, \`capsuleRadius\` T; \`skConvexHull\`: \`vertCount\` u32, verts, \`triCount\` u32, \`triCount × 3 × i32\`. Hull indices must be in \`0..<vertCount\`.

### 6.6 \`SLEP\`
\`count\` u32 == \`bodyCount\`; each: \`initialized\` bool, \`spheres[0..2]\` Vec3, \`sleepTime\` T. (\`1 + 10S\`)

### 6.7 \`CACH\`
\`count\` u32; each \`CachedContact\`: \`key\` u64, \`normal\` Vec3, manifold {\`normal\` Vec3, \`count\` i32, \`points[0..3]\` always all four}. \`ContactPoint\`: \`worldA\`, \`worldB\`, \`localA\`, \`localB\` Vec3, \`penetration\` T, \`featureId\` u64, \`normalImpulse\`, \`tangentImpulse1\`, \`tangentImpulse2\` T. (\`16S + 8\`). Keys must be strictly ascending -> else \`seInconsistentState\`. Restore: copy into \`cache.prev\`, \`w.cache.beginFrame()\`.

### 6.8 \`JNT1\`
\`jointCount\` u32; each \`JointState\`: \`alive\` bool, \`broken\` bool, \`gen\` u32, \`def\`, \`idxA\` i32, \`idxB\` i32, \`distImpulse\` T, \`linImpulse\` Vec3, \`angImpulse\` Vec3, \`angImpulse1\`, \`angImpulse2\`, \`motorImpulse\`, \`limitImpulse\`, \`swingLimitImpulse\`, \`twistLimitImpulse\` T, \`frameLinImpulse\` Vec3, \`frameAngImpulse\` Vec3, \`lastForce\`, \`lastTorque\` T.
\`JointDef\`: \`kind\` u8, \`bodyA\`, \`bodyB\` handles, \`localAnchorA\`, \`localAnchorB\`, \`localAxisA\`, \`localAxisB\`, \`localRefA\`, \`localRefB\` Vec3, \`localFrameA\`, \`localFrameB\`, \`refRot\` Quat, \`autoRefRot\` bool, \`restLength\`, \`hertz\`, \`dampingRatio\` T, \`enableLimit\` bool, \`lowerAngle\`, \`upperAngle\`, \`lowerTranslation\`, \`upperTranslation\` T, \`enableSwingLimit\` bool, \`swingLimitY\`, \`swingLimitZ\` T, \`enableTwistLimit\` bool, \`twistMin\`, \`twistMax\` T, \`enableMotor\` bool, \`motorMode\` u8, \`motorSpeed\`, \`motorTarget\`, \`maxMotorTorque\`, \`maxMotorForce\`, \`servoHertz\`, \`servoDampingRatio\`, \`breakForce\`, \`breakTorque\` T, \`collideConnected\` bool.
Then \`brokenCount\` u32; \`brokenCount × JointHandle\`.
Consistency: \`gen != 0\`; \`alive\` joints must reference handles that are alive in the restored slot table with matching generation (dead slots may reference stale handles).

### 6.9 \`PEVT\`
1. \`prevCount\` u32; each: \`key.a\` u64, \`key.b\` u64, payload {\`normal\`, \`point\` Vec3, \`maxPenetration\`, \`totalNormalImpulse\`, \`approachSpeed\`, \`weightSum\` T, \`pointCount\` u8, \`isSensor\` bool}. Keys strictly ascending in \`pairKeyLess\` order.
2. \`beginCount\` + \`ContactEvent[]\`; \`persistCount\` + \`ContactEvent[]\`; \`endCount\` + \`ContactEvent[]\`; \`hitCount\` + \`ContactHitEvent[]\`; \`activeCount\` + \`ContactEvent[]\`.
\`ContactEvent\`: \`bodyA\`, \`bodyB\` handles, \`normal\`, \`point\` Vec3, \`maxPenetration\`, \`totalNormalImpulse\` T, \`pointCount\` u8, \`isSensor\` bool. \`ContactHitEvent\`: \`bodyA\`, \`bodyB\`, \`normal\`, \`point\`, \`approachSpeed\`, \`totalNormalImpulse\`.

### 6.10 \`MESH\`
\`count\` u32; each: \`vertCount\` + \`Vec3[]\`; \`triCount\` + \`3 × i32[]\`; \`normalCount\` + \`Vec3[]\`; \`edgeCount\` + \`u8[]\`; \`orderCount\` + \`i32[]\`; \`nodeCount\` + nodes {\`bmin\`, \`bmax\` Vec3, \`leftOrFirst\` i32, \`count\` i32}; \`bounds\` Aabb. Index arrays must reference valid triangles/vertices/nodes.

### 6.11 \`HFLD\`
\`count\` u32; each: \`nx\` i32, \`nz\` i32 (both \`>= 2\`), \`cellSizeX\`, \`cellSizeZ\`, \`invCellSizeX\`, \`invCellSizeZ\` T, \`origin\` Vec3, \`heightCount\` u32 (must equal \`nx * nz\`) + \`T[]\`, \`minH\`, \`maxH\` T, \`bounds\` Aabb.

### 6.12 \`COMP\`
\`count\` u32; each: \`childCount\` + children {\`ConvexShape\` §6.5.1, \`localXf\` Transform, \`localAabb\` Aabb, \`userData\` u32}; \`orderCount\` + \`i32[]\`; \`nodeCount\` + \`CompoundBvhNode\` (same layout as \`StaticBvhNode\`); \`localBounds\` Aabb.

### 6.13 Determinism guarantees
Canonical chunk order, packed declaration-order fields, \`-0.0\` canonicalization, and derived-BVH exclusion make \`save -> restore -> save\` byte-identical, including after body removal/creation (slot table stores generations and FIFO free order exactly).

---

## 7. Frozen Cartograph Widget Specs for Slot 3

Cartograph production library is not edited by this project directly; Slot 3 follows the established extraction/validation flow used in prior slices and checks widgets into \`cg/\`. No production deployment, release, or merge.

### 7.1 NEW \`universal-binary-codec-nim\` v1.0.0
Path: \`cg/universal_binary_codec_nim/{widget.json, binary_codec.nimble, src/binary_codec_lib.nim, tests/test_binary_codec.nim, examples/example_usage.nim}\`. Zero dependencies, pure Nim.
Exports:
- \`BinCodecError* = enum { bceOk, bceTruncated, bceBadMagic, bceBadVersion, bcePrecisionMismatch, bceBadChecksum, bceBadFlags, bceInvalidEnum, bceInvalidBool, bceNonFinite, bceLimitExceeded, bceTrailingBytes, bceBadChunk }\`
- \`crc32c*(data: openArray[byte]; initCrc: uint32 = 0'u32): uint32\` (Slicing-by-4, reflected \`0x82F63B78\`, 4 KB compile-time table) and incremental \`crc32cUpdate*\`/\`crc32cFinish*\` if needed for split header/payload coverage.
- \`BinWriter* = object\` with \`initBinWriter*(cap)\`, \`reset*\`, \`len*\`, \`data*\`, \`putU8/U16/U32/U64*\`, \`putI32*\`, \`putBool*\`, \`putF32*\`, \`putF64*\`, \`putFloat*[T: SomeFloat]\`, \`putBytes*\`, \`beginChunk*(tag: array[4, char]): int\`, \`endChunk*(token: int)\`, \`patchU32*(pos, v)\`.
- \`BinReader* = object\` with \`initBinReader*(len)\`, \`pos*\`, \`remaining*\`, \`err*\`, \`fail*\`, \`getU8/U16/U32/U64*\`, \`getI32*\`, \`getBool*\`, \`getF32*\`, \`getF64*\`, \`getFloat*[T]\`, \`getTag*\`, \`readCount*(maxCount, minRecordBytes): int\`, \`enterChunk*\`/\`leaveChunk*\` (bounds-limited sub-reader), \`skip*\`.
- Tagged chunk helpers: \`ChunkHeader*\` (\`tag\`, \`len\`, \`payloadStart\`), \`readChunkHeader*\`, \`skipChunk*\`.
- Tests: RFC 3720 vector, empty CRC, LE byte order, \`-0.0\` canonicalization on write and read, NaN/Inf rejection, truncation at every prefix length, bool/enum validation, count caps, backpatched chunk lengths, unknown-chunk skip, CRC mismatch. Example: write/read a small tagged container with CRC.
- Gate 4 ledger: \`45/45 -> 46/46 = 100.0% live\`.

### 7.2 \`universal-gen-arena-nim\` v1.1.0 -> v1.2.0
Add (as prototyped in Note 210): \`SlotEntrySnapshot* { gen*: uint32; denseIdx*: int32 }\`, \`GenSlotTableSnapshot* { slots*, freeQueue*: seq[uint32] (slots: seq[SlotEntrySnapshot]), freeHead*: int, denseToSlot*: seq[uint32] }\`, \`GenSlotTableError* { gseOk, gseZeroGen, gseDenseIdxOutOfRange, gseDenseToSlotOutOfRange, gseBijectionBroken, gseFreeHeadInvalid, gseFreeSlotOutOfRange, gseFreeSlotAlive, gseDuplicateFreeSlot }\`, \`saveSnapshot*(t: GenSlotTable; dst: var GenSlotTableSnapshot)\`, \`validateSnapshot*(s: GenSlotTableSnapshot; seenScratch: var seq[uint8]): GenSlotTableError\`, \`restoreSnapshot*(t: var GenSlotTable; s: GenSlotTableSnapshot; seenScratch: var seq[uint8]): GenSlotTableError\` (validate before mutate). Existing API unchanged.

### 7.3 \`universal-dynamic-bvh3d-nim\` v1.2.0 -> v1.3.0
Add \`clear*[T](tree: var DynamicBvh3D[T])\`: \`root = NullNode\`, \`nodeCount = 0\`, \`leafCount = 0\`, relink all existing \`nodes\` into the free list exactly as \`growPool\` initializes them (\`parentOrNext = i+1\`/\`NullNode\`, \`left = right = NullNode\`, \`height = -1\`, \`itemId = -1\`), \`freeList = 0\` (or \`NullNode\` if empty); keep capacity, \`fatMargin\`, \`displacementMultiplier\`; 0 allocations. Add \`insertFat*[T](tree; itemId: int32; fatBounds: Aabb3[T]; doRotate = true): ProxyId\` = \`insert\` without \`expand(bounds, fatMargin)\`. Existing behavior unchanged.

---

## 8. Frozen Test Plan — \`tests/test_slice53_snapshot_rollback.nim\` (9 gates)

Run in \`f64\` and \`f32\`, \`--mm:arc\` and \`--mm:orc\`. Use \`enableWarmStarting = true\` (default) — the \`false\` divergence is Backlog #5.

| Gate | Content | Pass criterion |
| :--- | :--- | :--- |
| S53-1 | API surface via \`import nim_physics\`; empty world and single-body round trip; header bytes equal frozen magic/version/size | \`seOk\`, header matches §6.2 |
| S53-2 | 10-body pyramid + hinge/distance pendulum: step 30, checkpoint, diverge 40, restore, step 60 | \`worldStateHash\` == uninterrupted reference, serial and 2-thread \`stepParallel\` |
| S53-3 | Create/destroy/recycle bodies and joints between checkpoint and restore; continue allocating | identical subsequent \`BodyHandle\`/\`JointHandle\` sequences and hashes |
| S53-4 | Sleeping stack (\`enableSleeping = true\`) + warm-start cache + contact events | post-restore sleep states, \`cache.prev\`, \`contactEvents\` (begin/persist/end/hit) and \`activeContacts\` equal reference on the next frame |
| S53-5 | Static tri-mesh, heightfield, compound bodies; Tier 1 without \`sfStaticGeometry\` into same world; \`loadWorldBytes\` without static geometry | hashes match; missing-geometry fresh load -> \`seStaticGeometryRequired\` |
| S53-6 | \`save -> restore -> save\` byte identity; \`-0.0\` inputs; f32 stream into f64 world and vice versa | identical bytes; \`sePrecisionMismatch\` |
| S53-7 | Adversarial: bad magic, version 2, bad flags, reserved nonzero, CRC flip, every truncation length, trailing bytes, length bombs with recomputed CRC, NaN/Inf with recomputed CRC, invalid enum/bool, duplicate/missing/out-of-order chunk, unknown chunk inserted (must be accepted and skipped), broken slot-table bijection | exact expected \`SnapshotError\`; destination world hash unchanged after every failure; no crash |
| S53-8 | Each optional subsystem activated (§3.5) | save -> \`seUnsupportedActiveSubsystem\`; \`allowPartial = true\` -> \`seOk\` with \`sfPartial\` set |
| S53-9 | Allocation audit of repeated Tier 1 save/restore and \`saveWorldBytesInto\` after warm-up (\`-d:nimAllocStats\`), plus \`nimble verify_pkg\` 3/3 and an external consumer using snapshot API | \`0\` steady-state allocs when capacities suffice; verify_pkg passes |

Regression gates: full \`nimble test\`, \`nimble examples\`, \`nimble bench_allocs\` (existing 166/166 \`0.00\`), \`nimble verify_pkg\`.

**Benchmarks (\`benchmarks/bench_suite.nim\`):** add \`snapshot_save_restore\` cases (e.g. 100-body and 1,000-body stacks) reporting snapshot bytes, save µs, restore µs, and allocs/op under \`--alloc-audit\`. No numbers are claimed here.

---

## 9. Slot 3 (Cycle 211) Checklist
1. Build \`universal-binary-codec-nim\` v1.0.0, upgrade gen-arena to v1.2.0 and dynamic-bvh3d to v1.3.0 in \`cg/\`, validate.
2. Add \`world.nim\` sleep accessors, \`broadphase.nim\` \`clear\`/\`insertFat\` wrappers.
3. Implement \`src/nim_physics/dynamics/snapshot.nim\` per §4–§6; re-export.
4. Add \`tests/test_slice53_snapshot_rollback.nim\` (S53-1..S53-9), benchmarks, example.
5. Run all regression gates; write build note; commit locally (push only at nightly window per existing policy).
