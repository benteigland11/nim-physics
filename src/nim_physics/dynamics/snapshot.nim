## Build Slice 53: Deterministic binary world snapshot, checkpoint & rollback.
import ../parallel/pool
##
## Two-tier API:
## * Tier 1: in-memory `WorldCheckpoint[T]` (`saveCheckpoint` / `restoreCheckpoint`).
## * Tier 2: portable `"NPHY"` v1 byte streams (`saveWorldBytes` / `restoreWorldBytes` / `loadWorldBytes`).
##
## Both tiers share the exact same `"NPHY"` v1 encoding (Note 211 §6): 24-byte
## header with Slicing-by-4 CRC-32C, 8-byte tagged chunk envelopes in canonical
## order. The broadphase BVH is derived and rebuilt on restore.
##
## Build Slice 57 (NPHY v2): streams that carry any of the covered optional
## subsystems (cosseratRods -> `ROD1`, marineSystem -> `MARN`, mooringSystem ->
## `MOOR`) are written as version 2, with the former reserved u32 at header
## offset 16 used as a `subsystemMask` (bit 0 ROD1, bit 1 MARN, bit 2 MOOR).
##
## Build Slice 58: propulsionSystem -> `PROP` (bit 3) joins the v2 subsystems;
## per-marine-body index lists are derived and rebuilt on restore.
## Worlds without active covered subsystems still write exactly the Slice 53 v1
## bytes. Restore is all-or-nothing and staged; derived subsystem arrays
## (rod prevPos/prevRot/lambdaV/lambdaU, mooring prevPos/tangent/invM*/fluid*,
## marine scratch) are rebuilt, never serialized.
##
## Binary primitives, CRC-32C and chunk envelopes come from Cartograph widget
## `universal-binary-codec-nim` v1.0.0; slot-table snapshots from
## `universal-gen-arena-nim` v1.2.0; BVH `clear` from `universal-dynamic-bvh3d-nim` v1.3.0.

import std/math

import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec except putFloat
import cg/universal_gen_arena_nim/src/gen_arena_lib as cgArena
import cg/universal_pair_events_nim/src/pair_events_lib as cgPairs
import ../math/[vec3, mat3, quat, transform, aabb]
import ../collision/[shapes, broadphase, manifold, static_bvh, heightfield, compound]
import ../rotation_dynamics
import ./[arena, sleeping, contact_cache, solver, joints, world, tendon, hydroelastic, thermal]
import ../fluid/[cfd_dem, eulerian_grid]
import ../soft/cosserat_rod
import ../fields/[marine, mooring, propulsion, orbital, electromagnetics, aerodynamics]
import ./[articulation, spatial]
import ./vehicle
import ../fracture/brittle_fracture
import ../soft/mls_mpm
import ../granular/dem
import ../soft/spatial_hash  # SpatialHashPair `<` must be visible where rebuildNeighbors is instantiated

# (GranularSystem snapshot fields are exported by dem.nim)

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
    seWindNotRegistered  ## Slice 63: the AERO chunk names a wind id absent from the target world's registry

  SnapshotFlag* = enum
    sfStaticGeometry   ## bit 0: MESH/HFLD/COMP chunks are included
    sfPartial          ## bit 1: saved with allowPartial while an optional subsystem was active

  SnapshotFlags* = set[SnapshotFlag]

  SnapshotLimits* = object
    maxTotalBytes*: int
    maxSlots*: int
    maxBodies*: int
    maxJoints*: int
    maxContacts*: int
    maxPairEvents*: int
    maxStaticEntries*: int
    maxShapeElements*: int
    # Slice 57 (NPHY v2 subsystem chunks)
    maxRods*: int
    maxRodNodes*: int        ## total nodes across all rods
    maxMarineBodies*: int
    maxHullParts*: int       ## total hull parts across all marine bodies
    maxMoorLines*: int
    maxMoorNodes*: int       ## total nodes across all mooring lines
    maxSubsystemIterations*: int  ## upper bound on rod / mooring solver iterations
    maxPropellers*: int
    maxRudders*: int
    maxHullModels*: int
    # Slice 61 (NPHY v2 snapshot coverage wave 2: ORBT / VEHI / FRAC)
    maxOrbitalCentrals*: int
    maxSpacecraft*: int
    maxNBodyBodies*: int
    maxVehicles*: int
    maxWheelsPerVehicle*: int
    maxAxlesPerVehicle*: int
    maxSoils*: int
    maxBrittleBodies*: int
    maxPolyVertices*: int    ## per polyhedron
    maxPolyFaces*: int       ## per polyhedron
    maxFaceVerts*: int       ## per face (and a face must have >= 3 vertices)
    maxFractureEvents*: int
    maxChildHandlesPerEvent*: int
    # Slice 62 (Fourier stream-function WAVE kind 3)
    maxStreamFnTerms*: int   ## upper bound on stream-function Fourier terms n (4..maxStreamFnTerms)
    # Slice 63 (NPHY v2 snapshot coverage wave 3: ARTI / EMAG / AERO)
    maxArticulations*: int
    maxArtLinks*: int        ## per articulation
    maxArtCoords*: int       ## per articulation (nQ and nV)
    maxEmItemsPerKind*: int
    maxEmParticles*: int
    maxAeroAttachments*: int
    maxWagnerStrips*: int    ## per lifting surface
    maxRotorGrid*: int       ## nRadial * nAzimuth per rotor
    # Slice 65 (NPHY v2 snapshot coverage wave 4: MPMS / GRAN)
    maxMpmSystems*: int
    maxMpmParticles*: int    ## total particles across all MPM systems
    maxMpmMaterials*: int    ## per MPM system
    maxMpmGridNodes*: int    ## nx * ny * nz per MPM system
    maxGranularSystems*: int
    maxGrains*: int          ## total grains across all granular systems
    maxGranularMaterials*: int  ## per granular system
    maxGranularPlanes*: int  ## per granular system
    maxGranularHistory*: int ## total contact-history entries across all granular systems
    # Slice 72 (VMAS)
    maxVmVehicles*: int
    maxVmTanks*: int         ## per vehicle (also the engine limit)
    # Slice 74 (TEND)
    maxTendonSlots*: int
    maxTendonElements*: int

  SnapshotSubsystem* = enum
    ## Bit order is the wire format of the v2 `subsystemMask`.
    ssCosseratRods   ## bit 0 -> ROD1
    ssMarine         ## bit 1 -> MARN
    ssMooring        ## bit 2 -> MOOR
    ssPropulsion     ## bit 3 -> PROP (Slice 58)
    ssSteepWave      ## bit 4 -> WAVE (Slice 60)
    ssOrbital        ## bit 5 -> ORBT (Slice 61)
    ssVehicle        ## bit 6 -> VEHI (Slice 61)
    ssFracture       ## bit 7 -> FRAC (Slice 61)
    ssArticulations  ## bit 8 -> ARTI (Slice 63)
    ssElectromagnetics ## bit 9 -> EMAG (Slice 63)
    ssAero           ## bit 10 -> AERO (Slice 63)
    ssMpm            ## bit 11 -> MPMS (Slice 65)
    ssGranular       ## bit 12 -> GRAN (Slice 65)
    ssVariableMass   ## bit 13 -> VMAS (Slice 72)
    ssTendons        ## bit 14 -> TEND (Slice 74)
    ssHydroelastic   ## bit 15 -> HYDR (Slice 76)
    ssThermal        ## bit 16 -> THRM (Slice 78)
    ssCfdDem         ## bit 17 -> CFDM (Slice 80)
    ssDrivetrain     ## bit 18 -> DRVT (Slice 82)
    ssVehicleAeroDrag ## bit 19 -> VDRG (Slice 82); AERO is the existing flight subsystem
    ssTracked        ## bit 20 -> TRKV (Slice 84)
    ssHydraulics     ## bit 21 -> HCYL (Slice 86); HYDR already belongs to hydroelastic
    ssFlex           ## bit 22 -> FLXB (Slice 88)

  SnapshotSubsystems* = set[SnapshotSubsystem]

  SnapshotSaveResult* = object
    error*: SnapshotError
    data*: seq[byte]

  SnapshotLoadResult*[T: SomeFloat] = object
    error*: SnapshotError
    world*: PhysicsWorld[T]

  VmGeomStage[T: SomeFloat] = object
    ## Slice 72: re-referenced compound geometry of one variable-mass vehicle.
    childPos: seq[Vec3[T]]
    childAabb: seq[Aabb[T]]
    nodeMin, nodeMax: seq[Vec3[T]]
    bounds: Aabb[T]

  SnapshotStage[T: SomeFloat] = object
    slotSnap: cgArena.GenSlotTableSnapshot
    slotSeen: seq[uint8]
    arenaStates: seq[BodyState[T]]
    arenaSims: seq[BodySim[T]]
    arenaMetas: seq[BodyMeta]
    sleep: seq[SleepTracker[T]]
    cachePrev: seq[CachedContact[T]]
    joints: seq[JointState[T]]
    broken: seq[JointHandle]
    pairPrev: seq[cgPairs.ActivePair[ContactPairPayload[T]]]
    evBegin, evPersist, evEnd: seq[ContactEvent[T]]
    evHit: seq[ContactHitEvent[T]]
    evActive: seq[ContactEvent[T]]
    meshes: seq[StaticTriMesh[T]]
    heightFields: seq[HeightField[T]]
    compounds: seq[CompoundShape[T]]
    hasStatic: bool
    partial: bool
    cfg: SolverConfig[T]
    sleepCfg: SleepConfig[T]
    # Slice 57
    rods: seq[CosseratRod3D[T]]
    marine: MarineSystem[T]
    mooring: MooringSystem[T]
    propulsion: PropulsionSystem[T]
    steepWave: SteepWave[T]
    orbital: OrbitalSystem[T]
    vehicle: VehicleSystem[T]
    tracked: TrackedSystem[T]
    hydraulics: HydraulicSystem[T]
    flex: FlexSystem[T]
    fracture: BrittleFractureSystem[T]
    # Slice 63
    articulations: seq[Articulation[T]]
    artGenCounter: uint32
    em: EmSystem[T]
    aero: AeroSystem[T]
    aeroWindId: uint32
    aeroWindAnonymous: bool
    artLinkBuf: seq[ArtLinkDef[T]]
    artQBuf, artDqBuf, artTauBuf: seq[T]
    artFExtBuf: seq[SpatialVec[T]]
    # Slice 65
    mpmSystems: seq[MlsMpmSystem[T]]
    granularSystems: seq[GranularSystem[T]]
    # Slice 72
    variableMass: VariableMassSystem[T]
    # Slice 74
    tendons: TendonSystem[T]
    # Slice 76
    hydroSlots: seq[HydroSlot[T]]
    # Slice 78
    thermalSlots: seq[ThermalSlot[T]]
    thermalAmbient: float64
    thermalEnvironment: bool
    thermalLedger: ThermalLedger
    cfdFluids: seq[EulerianFluid[T]]
    cfdLinks: seq[int32]
    vmGeom: seq[VmGeomStage[T]]
    subsystems: SnapshotSubsystems
    version: uint16

  WorldCheckpoint*[T: SomeFloat] = object
    bytes: seq[byte]
    scratchBytes: seq[byte]
    valid: bool
    stage: SnapshotStage[T]

const
  SnapshotFormatVersion* = 1'u16            ## base / rigid-only stream version
  SnapshotFormatVersionSubsystems* = 2'u16  ## stream carries subsystem chunks
  SnapshotMaxFormatVersion* = 2'u16
  SnapshotHeaderSize* = 24
  DefaultSnapshotFlags* = {sfStaticGeometry}

  MagicNphy = [byte('N'), byte('P'), byte('H'), byte('Y')]
  TagWcfg = ['W', 'C', 'F', 'G']
  TagAren = ['A', 'R', 'E', 'N']
  TagSlep = ['S', 'L', 'E', 'P']
  TagCach = ['C', 'A', 'C', 'H']
  TagJnt1 = ['J', 'N', 'T', '1']
  TagPevt = ['P', 'E', 'V', 'T']
  TagMesh = ['M', 'E', 'S', 'H']
  TagHfld = ['H', 'F', 'L', 'D']
  TagComp = ['C', 'O', 'M', 'P']
  TagRod1 = ['R', 'O', 'D', '1']
  TagMarn = ['M', 'A', 'R', 'N']
  TagMoor = ['M', 'O', 'O', 'R']
  TagProp = ['P', 'R', 'O', 'P']
  TagWave = ['W', 'A', 'V', 'E']
  TagOrbt = ['O', 'R', 'B', 'T']
  TagVehi = ['V', 'E', 'H', 'I']
  TagFrac = ['F', 'R', 'A', 'C']
  TagArti = ['A', 'R', 'T', 'I']
  TagEmag = ['E', 'M', 'A', 'G']
  TagAero = ['A', 'E', 'R', 'O']
  TagMpms = ['M', 'P', 'M', 'S']
  TagGran = ['G', 'R', 'A', 'N']
  TagVmas = ['V', 'M', 'A', 'S']
  TagTend = ['T', 'E', 'N', 'D']
  TagHydr = ['H', 'Y', 'D', 'R']
  TagThrm = ['T', 'H', 'R', 'M']
  TagCfdm = ['C', 'F', 'D', 'M']
  TagDrvt = ['D', 'R', 'V', 'T']
  TagVdrg = ['V', 'D', 'R', 'G']
  TagTrkv = ['T', 'R', 'K', 'V']
  TagHcyl = ['H', 'C', 'Y', 'L']
  TagFlxb = ['F', 'L', 'X', 'B']
  NumChunkRanks = 32
  ## Every bit that names a SnapshotSubsystem (0x1FFF since Slice 65).
  SubsystemMaskBits = (1'u32 shl (ord(high(SnapshotSubsystem)) + 1)) - 1'u32

func defaultSnapshotLimits*(): SnapshotLimits =
  SnapshotLimits(
    maxTotalBytes: 1 shl 30,
    maxSlots: 16_777_216,
    maxBodies: 16_777_216,
    maxJoints: 16_777_216,
    maxContacts: 67_108_864,
    maxPairEvents: 67_108_864,
    maxStaticEntries: 1_048_576,
    maxShapeElements: 67_108_864,
    maxRods: 1_048_576,
    maxRodNodes: 67_108_864,
    maxMarineBodies: 1_048_576,
    maxHullParts: 1_048_576,
    maxMoorLines: 1_048_576,
    maxMoorNodes: 67_108_864,
    maxSubsystemIterations: 4096,
    maxPropellers: 1_048_576,
    maxRudders: 1_048_576,
    maxHullModels: 1_048_576,
    maxOrbitalCentrals: 64,
    maxSpacecraft: 1_048_576,
    maxNBodyBodies: 16_777_216,
    maxVehicles: 65_536,
    maxWheelsPerVehicle: 64,
    maxAxlesPerVehicle: 32,
    maxSoils: 1_048_576,
    maxBrittleBodies: 1_048_576,
    maxPolyVertices: 4096,
    maxPolyFaces: 4096,
    maxFaceVerts: 256,
    maxFractureEvents: 1_048_576,
    maxChildHandlesPerEvent: 65_536,
    maxStreamFnTerms: 64,
    maxArticulations: 4096,
    maxArtLinks: 1024,
    maxArtCoords: 4096,
    maxEmItemsPerKind: 65_536,
    maxEmParticles: 1 shl 20,
    maxAeroAttachments: 65_536,
    maxWagnerStrips: 4096,
    maxRotorGrid: 1 shl 16,
    maxMpmSystems: 256,
    maxMpmParticles: 1 shl 22,
    maxMpmMaterials: 256,
    maxMpmGridNodes: 1 shl 24,
    maxGranularSystems: 256,
    maxGrains: 1 shl 22,
    maxGranularMaterials: 256,
    maxGranularPlanes: 4096,
    maxGranularHistory: 1 shl 24,
    maxVmVehicles: 4096,
    maxVmTanks: 256,
    maxTendonSlots: 65_536,
    maxTendonElements: 128,
  )

func snapshotErrorMessage*(e: SnapshotError): string =
  case e
  of seOk: "ok"
  of seTruncated: "snapshot data is truncated"
  of seBadMagic: "bad snapshot magic (expected 'NPHY')"
  of seUnsupportedVersion: "unsupported snapshot format version"
  of sePrecisionMismatch: "snapshot scalar precision does not match the world"
  of seBadFlags: "invalid snapshot flags or nonzero reserved field"
  of seChecksumMismatch: "snapshot CRC-32C mismatch"
  of seBadChunkLayout: "invalid snapshot chunk layout"
  of seDuplicateChunk: "duplicate snapshot chunk"
  of seMissingChunk: "required snapshot chunk is missing"
  of seChunkLengthMismatch: "snapshot chunk payload length mismatch"
  of seInvalidEnum: "invalid enum value in snapshot"
  of seInvalidBool: "invalid bool value in snapshot"
  of seNonFiniteValue: "non-finite float value in snapshot"
  of seLimitExceeded: "snapshot exceeds configured limits"
  of seInconsistentState: "snapshot state is internally inconsistent"
  of seTrailingBytes: "trailing bytes after snapshot"
  of seUnsupportedActiveSubsystem: "an optional subsystem is active and is not serialized"
  of seStaticGeometryRequired: "snapshot references static geometry that is not available"
  of seEmptyCheckpoint: "checkpoint is empty or cleared"
  of seWindNotRegistered: "snapshot names a wind that is not registered in the target world"

# ---------------------------------------------------------------------------
# Error mapping
# ---------------------------------------------------------------------------

func mapCodecErr(e: cgCodec.BinCodecError): SnapshotError {.inline.} =
  case e
  of cgCodec.bceOk: seOk
  of cgCodec.bceTruncated: seTruncated
  of cgCodec.bceInvalidBool: seInvalidBool
  of cgCodec.bceNonFinite: seNonFiniteValue
  of cgCodec.bceLimitExceeded: seLimitExceeded
  of cgCodec.bceInvalidEnum: seInvalidEnum
  of cgCodec.bceBadChunk: seChunkLengthMismatch
  else: seBadChunkLayout

type
  SnapReader = object
    r: cgCodec.BinReader
    err: SnapshotError

func fail(sr: var SnapReader; e: SnapshotError) {.inline.} =
  if sr.err == seOk and e != seOk:
    sr.err = e

func syncErr(sr: var SnapReader) {.inline.} =
  if sr.err == seOk and sr.r.err != cgCodec.bceOk:
    sr.err = mapCodecErr(sr.r.err)

func ok(sr: SnapReader): bool {.inline.} =
  sr.err == seOk and sr.r.err == cgCodec.bceOk

template rdU16(sr: var SnapReader; d: openArray[byte]): uint16 =
  var tmpU16: uint16 = 0
  discard sr.r.getU16(d, tmpU16)
  sr.syncErr()
  tmpU16

template rdU8(sr: var SnapReader; d: openArray[byte]): uint8 =
  var tmpU8: uint8 = 0
  discard sr.r.getU8(d, tmpU8)
  sr.syncErr()
  tmpU8

template rdU32(sr: var SnapReader; d: openArray[byte]): uint32 =
  var tmpU32: uint32 = 0
  discard sr.r.getU32(d, tmpU32)
  sr.syncErr()
  tmpU32

template rdU64(sr: var SnapReader; d: openArray[byte]): uint64 =
  var tmpU64: uint64 = 0
  discard sr.r.getU64(d, tmpU64)
  sr.syncErr()
  tmpU64

template rdI32(sr: var SnapReader; d: openArray[byte]): int32 =
  var tmpI32: int32 = 0
  discard sr.r.getI32(d, tmpI32)
  sr.syncErr()
  tmpI32

template rdBool(sr: var SnapReader; d: openArray[byte]): bool =
  var tmpB = false
  discard sr.r.getBool(d, tmpB)
  sr.syncErr()
  tmpB

func rdScalar[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): T {.inline.} =
  var v: T = T(0)
  discard sr.r.getFloat(d, v)
  sr.syncErr()
  v

func rdF64(sr: var SnapReader; d: openArray[byte]): float64 {.inline.} =
  var v = 0.0
  discard sr.r.getF64(d, v)
  sr.syncErr()
  v

func rdVec3[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): Vec3[T] {.inline.} =
  result.x = rdScalar[T](sr, d)
  result.y = rdScalar[T](sr, d)
  result.z = rdScalar[T](sr, d)

func rdQuat[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): Quat[T] {.inline.} =
  result.x = rdScalar[T](sr, d)
  result.y = rdScalar[T](sr, d)
  result.z = rdScalar[T](sr, d)
  result.w = rdScalar[T](sr, d)

func rdMat3[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): Mat3[T] {.inline.} =
  for i in 0 ..< 3:
    result.cols[i] = rdVec3[T](sr, d)

func rdAabb[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): Aabb[T] {.inline.} =
  result.min = rdVec3[T](sr, d)
  result.max = rdVec3[T](sr, d)

func rdTransform[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): Transform[T] {.inline.} =
  result.rotation = rdQuat[T](sr, d)
  result.translation = rdVec3[T](sr, d)

func rdBodyHandle(sr: var SnapReader; d: openArray[byte]): BodyHandle {.inline.} =
  result.index = rdU32(sr, d)
  result.gen = rdU32(sr, d)

func rdJointHandle(sr: var SnapReader; d: openArray[byte]): JointHandle {.inline.} =
  result.index = rdU32(sr, d)
  result.gen = rdU32(sr, d)

func rdEnum[E: enum](sr: var SnapReader; d: openArray[byte]): E {.inline.} =
  let v = rdU8(sr, d)
  if not sr.ok(): return default(E)
  if int(v) > ord(high(E)):
    sr.fail(seInvalidEnum)
    return default(E)
  E(v)

func rdCount(sr: var SnapReader; d: openArray[byte]; limit: int; minRecordBytes: int): int {.inline.} =
  result = sr.r.readCount(d, limit, minRecordBytes)
  sr.syncErr()

func rdNonNegI32(sr: var SnapReader; d: openArray[byte]): int {.inline.} =
  let v = rdI32(sr, d)
  if sr.ok() and v < 0:
    sr.fail(seInconsistentState)
  int(v)

# ---------------------------------------------------------------------------
# Writer helpers
# ---------------------------------------------------------------------------

var snapshotNonFinite {.threadvar.}: bool

proc putFloat[T: SomeFloat](w: var cgCodec.BinWriter; v: T) {.inline, noSideEffect.} =
  if not isFiniteBits(v):
    {.cast(noSideEffect).}:
      snapshotNonFinite = true
  cgCodec.putFloat(w, v)

func wrVec3[T: SomeFloat](w: var cgCodec.BinWriter; v: Vec3[T]) {.inline.} =
  w.putFloat(v.x); w.putFloat(v.y); w.putFloat(v.z)

func wrQuat[T: SomeFloat](w: var cgCodec.BinWriter; q: Quat[T]) {.inline.} =
  w.putFloat(q.x); w.putFloat(q.y); w.putFloat(q.z); w.putFloat(q.w)

func wrMat3[T: SomeFloat](w: var cgCodec.BinWriter; m: Mat3[T]) {.inline.} =
  for i in 0 ..< 3: w.wrVec3(m.cols[i])

func wrAabb[T: SomeFloat](w: var cgCodec.BinWriter; a: Aabb[T]) {.inline.} =
  w.wrVec3(a.min); w.wrVec3(a.max)

func wrTransform[T: SomeFloat](w: var cgCodec.BinWriter; t: Transform[T]) {.inline.} =
  w.wrQuat(t.rotation); w.wrVec3(t.translation)

func wrBodyHandle(w: var cgCodec.BinWriter; h: BodyHandle) {.inline.} =
  w.putU32(h.index); w.putU32(h.gen)

func wrJointHandle(w: var cgCodec.BinWriter; h: JointHandle) {.inline.} =
  w.putU32(h.index); w.putU32(h.gen)

proc copyBytesInto(dst: var seq[byte]; src: openArray[byte]) {.inline.} =
  dst.setLen(src.len)
  for i in 0 ..< src.len:
    dst[i] = src[i]

proc copySeqInto[E](dst: var seq[E]; src: openArray[E]) {.inline.} =
  dst.setLen(src.len)
  for i in 0 ..< src.len:
    dst[i] = src[i]

# ---------------------------------------------------------------------------
func rdU16At(d: openArray[byte]; pos: int): uint16 {.inline.} =
  uint16(d[pos]) or (uint16(d[pos + 1]) shl 8)

func rdU32At(d: openArray[byte]; pos: int): uint32 {.inline.} =
  uint32(d[pos]) or (uint32(d[pos + 1]) shl 8) or
    (uint32(d[pos + 2]) shl 16) or (uint32(d[pos + 3]) shl 24)

# Optional subsystem predicates (§3.5)
# ---------------------------------------------------------------------------

func aeroWindAnonymous[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.aeroSystem.wind != nil and w.aeroSystem.windId == 0'u32

func cfdDemFluidsCovered[T: SomeFloat](w: PhysicsWorld[T]): bool =
  ## Slice 80: CFDM stores every Eulerian fluid of a coupled world when all are basic MAC fluids.
  if w.cfdDemLinks.len == 0: return false
  for f in w.eulerianFluids:
    if f.freeSurface.enabled or f.twoWay.len > 0: return false
  true

func activeOptionalSubsystems*[T: SomeFloat](w: PhysicsWorld[T]): seq[string] =
  ## Optional subsystems that are active but not serialized. Slice 65: articulations,
  ## emSystem, aeroSystem, mpmSystems and granularSystems are covered; only an
  ## anonymous wind stays uncovered.
  result = @[]
  if aeroWindAnonymous(w): result.add("aeroSystem(anonymous wind)")
  # Slice 66: Eulerian grid fluids have no snapshot chunk yet (no EGRD); saves are refused.
  if w.eulerianFluids.len > 0 and not cfdDemFluidsCovered(w): result.add("eulerianFluids")
  # Slice 61: vehicleSystem, orbitalSystem and fractureSystem are covered (VEHI / ORBT / FRAC).
  if w.worldHasFlight(): result.add("flight")

func hasActiveOptionalSubsystem[T: SomeFloat](w: PhysicsWorld[T]): bool =
  ## Slice 65: only an anonymous aero wind is active-but-uncovered.
  ## Slice 66: Eulerian grid fluids are active-but-uncovered too.
  aeroWindAnonymous(w) or (w.eulerianFluids.len > 0 and not cfdDemFluidsCovered(w)) or w.worldHasFlight()

func coveredSubsystems*[T: SomeFloat](w: PhysicsWorld[T]): SnapshotSubsystems =
  ## The covered optional subsystems that the next save of `w` will include.
  result = {}
  if w.cosseratRods.len > 0: result.incl(ssCosseratRods)
  if w.marineSystem.isActive(): result.incl(ssMarine)
  if w.mooringSystem.isActive(): result.incl(ssMooring)
  if w.propulsionSystem.isActive(): result.incl(ssPropulsion)
  if w.marineSystem.steep.kind != swNone: result.incl(ssSteepWave)
  if w.orbitalSystem.centrals.len > 0 or w.orbitalSystem.spacecraft.len > 0 or
      w.orbitalSystem.nbodyBodies.len > 0: result.incl(ssOrbital)
  if w.vehicleSystem.vehicles.len > 0 or w.vehicleSystem.soils.len > 0: result.incl(ssVehicle)
  if w.fractureSystem.enabled or w.fractureSystem.bodies.len > 0: result.incl(ssFracture)
  if w.articulations.len > 0: result.incl(ssArticulations)
  if w.emSystem.isActive(): result.incl(ssElectromagnetics)
  if w.aeroSystem.attachments.len > 0 or w.aeroSystem.wind != nil: result.incl(ssAero)
  # Slice 65: systems, not particles, so an empty MPM / granular system round-trips.
  if w.mpmSystems.len > 0: result.incl(ssMpm)
  if w.granularSystems.len > 0: result.incl(ssGranular)
  # Slice 72: any attached (or detached) variable-mass vehicle record.
  if w.variableMassSystem.vehicles.len > 0: result.incl(ssVariableMass)
  if w.tendonSystemView().slots.len > 0: result.incl(ssTendons)
  if w.hydro.count > 0: result.incl(ssHydroelastic)
  if w.thermal.count > 0: result.incl(ssThermal)
  if w.cfdDemLinks.len > 0: result.incl(ssCfdDem)
  for vi in 0 ..< w.vehicleSystem.vehicles.len:
    if w.vehicleSystem.vehicles[vi].drivetrain.enabled:
      result.incl(ssDrivetrain)
      break

  for vi in 0 ..< w.vehicleSystem.vehicles.len:
    if vehicleAeroRecorded(w.vehicleSystem.vehicles[vi]):
      result.incl(ssVehicleAeroDrag)
      break

  if w.trackedSystem.isActive(): result.incl(ssTracked)
  if w.hydraulicSystemView().slots.len > 0: result.incl(ssHydraulics)
  if w.flexSystemView().slots.len > 0: result.incl(ssFlex)

func subsystemMaskOf(subs: SnapshotSubsystems): uint32 {.inline.} =
  for s in subs: result = result or (1'u32 shl ord(s))

func subsystemsOfMask(mask: uint32): SnapshotSubsystems {.inline.} =
  result = {}
  for s in SnapshotSubsystem:
    if (mask and (1'u32 shl ord(s))) != 0: result.incl(s)

func snapshotSubsystems*(data: openArray[byte]): SnapshotSubsystems =
  ## Header peek: the subsystem mask of a v2 stream. Returns `{}` for v1 streams
  ## and for streams that are too short or do not start with the NPHY magic.
  if data.len < SnapshotHeaderSize: return {}
  for k in 0 ..< 4:
    if data[k] != MagicNphy[k]: return {}
  if rdU16At(data, 4) != SnapshotFormatVersionSubsystems: return {}
  let mask = rdU32At(data, 16)
  if mask == 0'u32 or (mask and not SubsystemMaskBits) != 0'u32: return {}
  subsystemsOfMask(mask)

# ---------------------------------------------------------------------------
# Encoding
# ---------------------------------------------------------------------------

proc wrShape[T: SomeFloat](w: var cgCodec.BinWriter; s: ConvexShape[T]) =
  w.putFloat(s.convexRadius)
  w.putU8(uint8(ord(s.kind)))
  case s.kind
  of skSphere: w.putFloat(s.radius)
  of skBox: w.wrVec3(s.halfExtents)
  of skCapsule:
    w.putFloat(s.halfHeight)
    w.putFloat(s.capsuleRadius)
  of skConvexHull:
    w.putU32(uint32(s.vertices.len))
    for v in s.vertices: w.wrVec3(v)
    w.putU32(uint32(s.hullTris.len))
    for t in s.hullTris:
      w.putI32(t[0]); w.putI32(t[1]); w.putI32(t[2])

proc wrJointDef[T: SomeFloat](w: var cgCodec.BinWriter; d: JointDef[T]) =
  w.putU8(uint8(ord(d.kind)))
  w.wrBodyHandle(d.bodyA)
  w.wrBodyHandle(d.bodyB)
  w.wrVec3(d.localAnchorA); w.wrVec3(d.localAnchorB)
  w.wrVec3(d.localAxisA); w.wrVec3(d.localAxisB)
  w.wrVec3(d.localRefA); w.wrVec3(d.localRefB)
  w.wrQuat(d.localFrameA); w.wrQuat(d.localFrameB)
  w.wrQuat(d.refRot)
  w.putBool(d.autoRefRot)
  w.putFloat(d.restLength); w.putFloat(d.hertz); w.putFloat(d.dampingRatio)
  w.putBool(d.enableLimit)
  w.putFloat(d.lowerAngle); w.putFloat(d.upperAngle)
  w.putFloat(d.lowerTranslation); w.putFloat(d.upperTranslation)
  w.putBool(d.enableSwingLimit)
  w.putFloat(d.swingLimitY); w.putFloat(d.swingLimitZ)
  w.putBool(d.enableTwistLimit)
  w.putFloat(d.twistMin); w.putFloat(d.twistMax)
  w.putBool(d.enableMotor)
  w.putU8(uint8(ord(d.motorMode)))
  w.putFloat(d.motorSpeed); w.putFloat(d.motorTarget)
  w.putFloat(d.maxMotorTorque); w.putFloat(d.maxMotorForce)
  w.putFloat(d.servoHertz); w.putFloat(d.servoDampingRatio)
  w.putFloat(d.breakForce); w.putFloat(d.breakTorque)
  w.putBool(d.collideConnected)

proc wrContactEvent[T: SomeFloat](w: var cgCodec.BinWriter; e: ContactEvent[T]) =
  w.wrBodyHandle(e.bodyA); w.wrBodyHandle(e.bodyB)
  w.wrVec3(e.normal); w.wrVec3(e.point)
  w.putFloat(e.maxPenetration); w.putFloat(e.totalNormalImpulse)
  w.putU8(e.pointCount); w.putBool(e.isSensor)

proc wrHitEvent[T: SomeFloat](w: var cgCodec.BinWriter; e: ContactHitEvent[T]) =
  w.wrBodyHandle(e.bodyA); w.wrBodyHandle(e.bodyB)
  w.wrVec3(e.normal); w.wrVec3(e.point)
  w.putFloat(e.approachSpeed); w.putFloat(e.totalNormalImpulse)

proc encodeRods[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeMarine[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeMooring[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodePropulsion[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeSteepWave[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeOrbital[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeVehicle[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeFracture[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeArticulations[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeEm[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeAero[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeMpm[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeGranular[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeVariableMass[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeTendons[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeHydro[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeThermal[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeCfdDem[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeDrivetrain[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeVehicleAero[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeTracked[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeHydraulics[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)
proc encodeFlex[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter)

proc encodeSnapshot[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter;
                                  slotSnap: var cgArena.GenSlotTableSnapshot;
                                  flags: SnapshotFlags; partial: bool) =
  let includeStatic = sfStaticGeometry in flags
  let n = wld.arena.states.len
  let subs = coveredSubsystems(wld)
  var chunkCount = 6'u32
  if includeStatic:
    if wld.staticMeshes.len > 0: inc chunkCount
    if wld.heightFields.len > 0: inc chunkCount
    if wld.compounds.len > 0: inc chunkCount
  for s in subs: inc chunkCount
  var flagByte = 0'u8
  if includeStatic: flagByte = flagByte or 1'u8
  if partial: flagByte = flagByte or 2'u8

  w.reset()
  # Header placeholder (24 bytes)
  for b in MagicNphy: w.putU8(b)
  w.putU16(if subs == {}: SnapshotFormatVersion else: SnapshotFormatVersionSubsystems)
  w.putU8(uint8(sizeof(T)))
  w.putU8(flagByte)
  w.putU32(0'u32) # payloadLen
  w.putU32(chunkCount)
  w.putU32(subsystemMaskOf(subs)) # reserved in v1 (0); subsystemMask in v2
  w.putU32(0'u32) # crc

  # WCFG
  var tok = w.beginChunk(TagWcfg)
  w.wrVec3(wld.cfg.gravity)
  w.putI32(int32(wld.cfg.substeps))
  w.putI32(int32(wld.cfg.velocityIterations))
  w.putFloat(wld.cfg.contactHertz)
  w.putFloat(wld.cfg.contactDampingRatio)
  w.putFloat(wld.cfg.maxPenetrationBias)
  w.putFloat(wld.cfg.restitutionThreshold)
  w.putFloat(wld.cfg.hitEventThreshold)
  w.putFloat(wld.cfg.speculativeMargin)
  w.putBool(wld.cfg.enableWarmStarting)
  w.putBool(wld.cfg.enableRelaxation)
  w.putBool(wld.cfg.enableSleeping)
  w.putU8(uint8(ord(wld.cfg.gyroMode)))
  w.putU8(uint8(ord(wld.cfg.solveOrder)))
  w.putFloat(wld.sleepCfg.maxMovement)
  w.putFloat(wld.sleepCfg.timeBeforeSleep)
  w.endChunk(tok)

  # AREN
  tok = w.beginChunk(TagAren)
  cgArena.saveSnapshot(wld.arena.table, slotSnap)
  w.putU32(uint32(slotSnap.slots.len))
  for s in slotSnap.slots:
    w.putU32(s.gen)
    w.putI32(s.denseIdx)
  let fqLen = slotSnap.freeQueue.len - slotSnap.freeHead
  w.putU32(uint32(fqLen))
  for k in slotSnap.freeHead ..< slotSnap.freeQueue.len:
    w.putU32(slotSnap.freeQueue[k])
  w.putU32(uint32(slotSnap.denseToSlot.len))
  for s in slotSnap.denseToSlot:
    w.putU32(s)
  w.putU32(uint32(n))
  for i in 0 ..< n:
    let s = wld.arena.states[i]
    w.wrVec3(s.linVel)
    w.putFloat(s.invMass)
    w.wrVec3(s.angVel)
    w.putU32(s.flags)
    w.wrVec3(s.deltaPos)
    w.wrVec3(s.deltaRotVec)
  for i in 0 ..< n:
    let s = wld.arena.sims[i]
    w.putU8(uint8(ord(s.kind)))
    w.putU8(uint8(ord(s.setKind)))
    w.wrVec3(s.pos)
    w.wrQuat(s.rot)
    w.putU8(uint8(ord(s.colliderKind)))
    w.putI32(s.staticColliderIdx)
    w.wrShape(s.shape)
    w.wrVec3(s.force)
    w.wrVec3(s.torque)
    w.putFloat(s.invMass)
    w.wrVec3(s.invInertiaBody)
    w.wrMat3(s.invInertiaWorld)
    w.putFloat(s.friction)
    w.putFloat(s.restitution)
    w.putFloat(s.linDamping)
    w.putFloat(s.angDamping)
    w.putFloat(s.gravityScale)
    w.putU32(s.collisionLayer)
    w.putU32(s.collisionMask)
    w.putBool(s.isSensor)
    w.wrBodyHandle(s.handle)
  for i in 0 ..< n:
    let m = wld.arena.metas[i]
    w.putU64(m.userData)
    w.putI32(m.islandId)
    if not isFiniteBits(float64(m.sleepTime)):
      snapshotNonFinite = true
    w.putF64(m.sleepTime)
    w.putBool(m.sleepSpheresInit)
    w.putBool(m.ccdEnabled)
  w.endChunk(tok)

  # SLEP
  tok = w.beginChunk(TagSlep)
  w.putU32(uint32(wld.sleepTrackersView().len))
  for i in 0 ..< wld.sleepTrackersView().len:
    w.putBool(wld.sleepTrackersView()[i].initialized)
    for k in 0 ..< 3: w.wrVec3(wld.sleepTrackersView()[i].spheres[k])
    w.putFloat(wld.sleepTrackersView()[i].sleepTime)
  w.endChunk(tok)

  # CACH
  tok = w.beginChunk(TagCach)
  w.putU32(uint32(wld.cache.prev.len))
  for c in wld.cache.prev:
    w.putU64(c.key)
    w.wrVec3(c.normal)
    w.wrVec3(c.manifold.normal)
    w.putI32(int32(c.manifold.count))
    for k in 0 ..< 4:
      let p = c.manifold.points[k]
      w.wrVec3(p.worldA); w.wrVec3(p.worldB); w.wrVec3(p.localA); w.wrVec3(p.localB)
      w.putFloat(p.penetration)
      w.putU64(p.featureId)
      w.putFloat(p.normalImpulse); w.putFloat(p.tangentImpulse1); w.putFloat(p.tangentImpulse2)
  w.endChunk(tok)

  # JNT1
  tok = w.beginChunk(TagJnt1)
  w.putU32(uint32(wld.joints.len))
  for j in wld.joints:
    w.putBool(j.alive)
    w.putBool(j.broken)
    w.putU32(j.gen)
    w.wrJointDef(j.def)
    w.putI32(j.idxA); w.putI32(j.idxB)
    w.putFloat(j.distImpulse)
    w.wrVec3(j.linImpulse)
    w.wrVec3(j.angImpulse)
    w.putFloat(j.angImpulse1); w.putFloat(j.angImpulse2)
    w.putFloat(j.motorImpulse); w.putFloat(j.limitImpulse)
    w.putFloat(j.swingLimitImpulse); w.putFloat(j.twistLimitImpulse)
    w.wrVec3(j.frameLinImpulse); w.wrVec3(j.frameAngImpulse)
    w.putFloat(j.lastForce); w.putFloat(j.lastTorque)
  w.putU32(uint32(wld.lastBrokenJoints.len))
  for h in wld.lastBrokenJoints:
    w.wrJointHandle(h)
  w.endChunk(tok)

  # PEVT
  tok = w.beginChunk(TagPevt)
  w.putU32(uint32(wld.pairEventTracker.prev.len))
  for p in wld.pairEventTracker.prev:
    w.putU64(p.key.a); w.putU64(p.key.b)
    w.wrVec3(p.payload.normal); w.wrVec3(p.payload.point)
    w.putFloat(p.payload.maxPenetration)
    w.putFloat(p.payload.totalNormalImpulse)
    w.putFloat(p.payload.approachSpeed)
    w.putFloat(p.payload.weightSum)
    w.putU8(p.payload.pointCount)
    w.putBool(p.payload.isSensor)
  template wrEvents(lst: untyped) =
    w.putU32(uint32(lst.len))
    for e in lst: w.wrContactEvent(e)
  wrEvents(wld.lastContactEvents.beginEvents)
  wrEvents(wld.lastContactEvents.persistEvents)
  wrEvents(wld.lastContactEvents.endEvents)
  w.putU32(uint32(wld.lastContactEvents.hitEvents.len))
  for e in wld.lastContactEvents.hitEvents: w.wrHitEvent(e)
  wrEvents(wld.lastActiveContacts)
  w.endChunk(tok)

  if includeStatic:
    if wld.staticMeshes.len > 0:
      tok = w.beginChunk(TagMesh)
      w.putU32(uint32(wld.staticMeshes.len))
      for m in wld.staticMeshes:
        w.putU32(uint32(m.verts.len))
        for v in m.verts: w.wrVec3(v)
        w.putU32(uint32(m.indices.len))
        for t in m.indices:
          w.putI32(t[0]); w.putI32(t[1]); w.putI32(t[2])
        w.putU32(uint32(m.faceNormals.len))
        for v in m.faceNormals: w.wrVec3(v)
        w.putU32(uint32(m.activeEdges.len))
        for e in m.activeEdges: w.putU8(e)
        w.putU32(uint32(m.triOrder.len))
        for e in m.triOrder: w.putI32(e)
        w.putU32(uint32(m.nodes.len))
        for nd in m.nodes:
          w.wrVec3(nd.bmin); w.wrVec3(nd.bmax)
          w.putI32(nd.leftOrFirst); w.putI32(nd.count)
        w.wrAabb(m.bounds)
      w.endChunk(tok)
    if wld.heightFields.len > 0:
      tok = w.beginChunk(TagHfld)
      w.putU32(uint32(wld.heightFields.len))
      for hf in wld.heightFields:
        w.putI32(hf.nx); w.putI32(hf.nz)
        w.putFloat(hf.cellSizeX); w.putFloat(hf.cellSizeZ)
        w.putFloat(hf.invCellSizeX); w.putFloat(hf.invCellSizeZ)
        w.wrVec3(hf.origin)
        w.putU32(uint32(hf.heights.len))
        for h in hf.heights: w.putFloat(h)
        w.putFloat(hf.minH); w.putFloat(hf.maxH)
        w.wrAabb(hf.bounds)
      w.endChunk(tok)
    if wld.compounds.len > 0:
      tok = w.beginChunk(TagComp)
      w.putU32(uint32(wld.compounds.len))
      for c in wld.compounds:
        w.putU32(uint32(c.children.len))
        for ch in c.children:
          w.wrShape(ch.shape)
          w.wrTransform(ch.localXf)
          w.wrAabb(ch.localAabb)
          w.putU32(ch.userData)
        w.putU32(uint32(c.childOrder.len))
        for e in c.childOrder: w.putI32(e)
        w.putU32(uint32(c.nodes.len))
        for nd in c.nodes:
          w.wrVec3(nd.bmin); w.wrVec3(nd.bmax)
          w.putI32(nd.leftOrFirst); w.putI32(nd.count)
        w.wrAabb(c.localBounds)
      w.endChunk(tok)

  if ssCosseratRods in subs: encodeRods(wld, w)
  if ssMarine in subs: encodeMarine(wld, w)
  if ssMooring in subs: encodeMooring(wld, w)
  if ssPropulsion in subs: encodePropulsion(wld, w)
  if ssSteepWave in subs: encodeSteepWave(wld, w)
  if ssOrbital in subs: encodeOrbital(wld, w)
  if ssVehicle in subs: encodeVehicle(wld, w)
  if ssFracture in subs: encodeFracture(wld, w)
  if ssArticulations in subs: encodeArticulations(wld, w)
  if ssElectromagnetics in subs: encodeEm(wld, w)
  if ssAero in subs: encodeAero(wld, w)
  if ssMpm in subs: encodeMpm(wld, w)
  if ssGranular in subs: encodeGranular(wld, w)
  if ssVariableMass in subs: encodeVariableMass(wld, w)
  if ssTendons in subs: encodeTendons(wld, w)
  if ssHydroelastic in subs: encodeHydro(wld, w)
  if ssThermal in subs: encodeThermal(wld, w)
  if ssCfdDem in subs: encodeCfdDem(wld, w)
  if ssDrivetrain in subs: encodeDrivetrain(wld, w)
  if ssVehicleAeroDrag in subs: encodeVehicleAero(wld, w)
  if ssTracked in subs: encodeTracked(wld, w)
  if ssHydraulics in subs: encodeHydraulics(wld, w)
  if ssFlex in subs: encodeFlex(wld, w)

  let total = w.len
  w.patchU32(8, uint32(total - SnapshotHeaderSize))
  var crc = cgCodec.crc32c(w.data.toOpenArray(0, 19))
  if total > SnapshotHeaderSize:
    crc = cgCodec.crc32cUpdate(crc, w.data.toOpenArray(SnapshotHeaderSize, total - 1))
  w.patchU32(20, crc)


# ---------------------------------------------------------------------------
# Slice 57: subsystem chunk encoders (ROD1 / MARN / MOOR)
# ---------------------------------------------------------------------------

proc wrRodVec3[T: SomeFloat](w: var cgCodec.BinWriter; v: RodVec3[T]) {.inline.} =
  w.putFloat(v.x); w.putFloat(v.y); w.putFloat(v.z)

proc wrRodQuat[T: SomeFloat](w: var cgCodec.BinWriter; q: RodQuat[T]) {.inline.} =
  w.putFloat(q.x); w.putFloat(q.y); w.putFloat(q.z); w.putFloat(q.w)

proc wrMoorVec3[T: SomeFloat](w: var cgCodec.BinWriter; v: MoorVec3[T]) {.inline.} =
  w.putFloat(v.x); w.putFloat(v.y); w.putFloat(v.z)

proc wrMarVec3[T: SomeFloat](w: var cgCodec.BinWriter; v: MarVec3[T]) {.inline.} =
  w.putFloat(v.x); w.putFloat(v.y); w.putFloat(v.z)

proc encodeRods[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagRod1)
  w.putU32(uint32(wld.cosseratRods.len))
  for ri in 0 ..< wld.cosseratRods.len:
    template r: untyped = wld.cosseratRods[ri]
    template c: untyped = r.core
    w.putI32(int32(c.nNodes))
    w.putI32(int32(c.nElems))
    w.putBool(c.closed)
    w.putFloat(c.radius)
    w.putU8(uint8(ord(c.solveMode)))
    w.putI32(int32(c.iterations))
    w.putBool(c.selfCollision)
    w.putFloat(c.friction)
    w.putFloat(c.damping)
    for k in 0 ..< c.nNodes:
      w.wrRodVec3(c.pos[k]); w.wrRodVec3(c.vel[k]); w.wrRodQuat(c.rot[k]); w.wrRodVec3(c.angVel[k])
      w.putFloat(c.invMass[k]); w.wrRodVec3(c.invInertia[k])
      w.wrRodVec3(c.extForce[k]); w.wrRodVec3(c.extTorque[k])
    for e in 0 ..< c.nElems:
      w.putFloat(c.restLen[e]); w.wrRodVec3(c.restCurv[e]); w.wrRodVec3(c.kv[e]); w.wrRodVec3(c.ku[e])
    w.putU32(uint32(c.planes.len))
    for pl in c.planes:
      w.wrRodVec3(pl.normal); w.putFloat(pl.offset)
      # Deviation from Note 227 §4.1: RodPlane also carries `friction`, which
      # solveRodPlanes reads (mu = sqrt(rod.friction * pl.friction)); it is
      # serialized so a restored plane keeps its friction.
      w.putFloat(pl.friction)
    w.putU32(uint32(r.attachments.len))
    for ai in 0 ..< r.attachments.len:
      template a: untyped = r.attachments[ai]
      w.putU8(uint8(ord(a.kind)))
      w.putI32(a.nodeIdx)
      w.wrBodyHandle(a.body)
      w.wrVec3(a.localAnchor)
      w.wrQuat(a.localRotOffset)
      w.putFloat(a.compliance)
      w.putBool(a.collideAttached)
  w.endChunk(tok)

proc encodeMarine[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagMarn)
  template sys: untyped = wld.marineSystem
  w.putFloat(sys.env.waterY); w.putFloat(sys.env.rho); w.putFloat(sys.env.g); w.putFloat(sys.env.depth)
  let nw = max(0, min(sys.env.nWaves, MaxWaveComps))
  w.putI32(int32(nw))
  for i in 0 ..< nw:
    let wc = sys.env.waves[i]
    w.putFloat(wc.amp); w.putFloat(wc.omega); w.putFloat(wc.k); w.putFloat(wc.phase)
    w.putFloat(wc.dirX); w.putFloat(wc.dirZ)
  w.putFloat(sys.time)
  w.putU32(uint32(sys.bodies.len))
  for bi in 0 ..< sys.bodies.len:
    template mb: untyped = sys.bodies[bi]
    w.wrBodyHandle(mb.body)
    w.putBool(mb.active)
    w.putU32(uint32(mb.parts.len))
    for pi in 0 ..< mb.parts.len:
      template pt: untyped = mb.parts[pi]
      w.putU8(uint8(ord(pt.kind)))
      w.wrVec3(pt.localPos); w.wrQuat(pt.localRot)
      w.putFloat(pt.radius); w.putFloat(pt.totalVolume)
      let nv = int(pt.hull.nv); let nf = int(pt.hull.nf); let ni = int(pt.hull.ni)
      w.putU16(uint16(nv)); w.putU16(uint16(nf)); w.putU16(uint16(ni))
      for k in 0 ..< nv: w.wrMarVec3(pt.hull.verts[k])
      for k in 0 ..< nf:
        w.putU16(pt.hull.faceOff[k]); w.putU8(pt.hull.faceLen[k])
      for k in 0 ..< ni: w.putU16(pt.hull.indices[k])
    for r in 0 ..< 6:
      for c in 0 ..< 6: w.putFloat(mb.addedMass.m[r][c])
    w.putBool(mb.hasAddedMass)
    w.putBool(mb.useKirchhoffCoriolis)
    w.putBool(mb.useFroudeKrylov)
    w.putBool(mb.useLongWaveDiffraction)
    w.putFloat(mb.morison.cdLin); w.putFloat(mb.morison.cdQuad); w.putFloat(mb.morison.cdAng)
    w.putFloat(mb.morison.areaRef); w.putFloat(mb.morison.lengthRef)
    for dof in 0 ..< 6:
      let cnt = max(0, min(mb.pronyCounts[dof], MaxPronyTerms))
      w.putU8(uint8(cnt))
      for m in 0 ..< cnt:
        let t = mb.pronyTerms[dof][m]
        w.putFloat(t.alpha); w.putFloat(t.beta); w.putFloat(t.c); w.putFloat(t.s)
      for m in 0 ..< cnt:
        w.putFloat(mb.pronyStates[dof].zr[m]); w.putFloat(mb.pronyStates[dof].zi[m])
    w.putFloat(mb.wakeTol)
    w.putFloat(mb.lastSubmergedVol)
    w.wrVec3(mb.lastBuoyancyForce); w.wrVec3(mb.lastHydroTorque); w.wrVec3(mb.lastRadiationForce)
  w.endChunk(tok)

proc encodeMooring[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagMoor)
  template sys: untyped = wld.mooringSystem
  w.putFloat(sys.env.waterY); w.putFloat(sys.env.rho); w.putFloat(sys.env.g); w.putFloat(sys.env.seabedY)
  w.putBool(sys.env.seabedEnabled)
  w.wrMoorVec3(sys.env.current)
  w.putFloat(sys.time)
  w.putBool(sys.useMarineEnv)
  w.putFloat(sys.lastSampleTime)
  w.putU64(cast[uint64](int64(sys.substepCount)))
  w.putU32(uint32(sys.lines.len))
  for li in 0 ..< sys.lines.len:
    template ln: untyped = sys.lines[li]
    let lt = ln.lineType
    w.putFloat(lt.diameter); w.putFloat(lt.massPerLen); w.putFloat(lt.volumePerLen)
    w.putFloat(lt.ea); w.putFloat(lt.dampingBA)
    w.putFloat(lt.cdNormal); w.putFloat(lt.cdAxial); w.putFloat(lt.caNormal); w.putFloat(lt.caAxial)
    w.putFloat(lt.seabedMuAxial); w.putFloat(lt.seabedMuTransverse)
    w.putU8(uint8(ord(lt.addedMassMode)))
    w.putI32(int32(ln.nSegments))
    w.putFloat(ln.unstretchedLength); w.putFloat(ln.l0)
    w.wrMoorVec3(ln.origin)
    w.putI32(int32(ln.iterations))
    w.putBool(ln.active); w.putBool(ln.fixedA); w.putBool(ln.fixedB)
    w.putFloat(ln.velDamping)
    for endB in [false, true]:
      let e = if endB: ln.endB else: ln.endA
      w.putU8(uint8(ord(e.kind)))
      w.wrMoorVec3(e.localAnchor); w.wrMoorVec3(e.target); w.wrMoorVec3(e.tension)
    let (hbA, hbB) = if li < sys.endBodies.len: sys.endBodies[li] else: (default(BodyHandle), default(BodyHandle))
    w.wrBodyHandle(hbA); w.wrBodyHandle(hbB)
    for k in 0 .. ln.nSegments:
      w.wrMoorVec3(ln.pos[k]); w.wrMoorVec3(ln.vel[k])
      w.putFloat(ln.mass[k]); w.putFloat(ln.extraMass[k]); w.putFloat(ln.extraVol[k])
      if k < ln.extForce.len: w.wrMoorVec3(ln.extForce[k])
      else: w.wrMoorVec3(moorZero[T]())
    for e in 0 ..< ln.nSegments:
      w.putFloat(ln.tensionLambda[e])
  w.endChunk(tok)

proc encodePropulsion[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagProp)
  template sys: untyped = wld.propulsionSystem
  w.putU32(uint32(sys.propellers.len))
  for p in sys.propellers:
    w.wrBodyHandle(p.body)
    w.wrVec3(p.localPos); w.wrVec3(p.axis)
    w.putFloat(p.diameter); w.putFloat(p.wP0); w.putFloat(p.tP); w.putFloat(p.xPdash)
    w.putU8(uint8(ord(p.curve.kind)))
    case p.curve.kind
    of pcFourier4Q:
      for k in 0 .. 20:
        w.putFloat(p.curve.fourier.aT[k]); w.putFloat(p.curve.fourier.bT[k])
        w.putFloat(p.curve.fourier.aQ[k]); w.putFloat(p.curve.fourier.bQ[k])
    of pcQuadraticKT:
      w.putFloat(p.curve.k0); w.putFloat(p.curve.k1); w.putFloat(p.curve.k2)
    w.putFloat(p.shaftTau)
    w.putFloat(p.cmdRps); w.putFloat(p.rps)
    w.putFloat(p.lastThrust); w.putFloat(p.lastTorque); w.putFloat(p.lastVa); w.putFloat(p.lastUR)
  w.putU32(uint32(sys.rudders.len))
  for r in sys.rudders:
    w.wrBodyHandle(r.body)
    w.putI32(int32(r.prop))
    let c = r.coeffs
    for x in [c.area, c.fAlpha, c.tR, c.aH, c.xHdash, c.xRdash, c.lRdash, c.gammaMinus,
              c.gammaPlus, c.eps, c.kappa, c.etaRatio, c.blendCosBeta]:
      w.putFloat(x)
    w.putFloat(r.maxAngle); w.putFloat(r.maxRate)
    w.putFloat(r.cmdAngle); w.putFloat(r.angle)
    w.putFloat(r.lastFN); w.putFloat(r.lastUR); w.putFloat(r.lastAlphaR)
  w.putU32(uint32(sys.hulls.len))
  for hm in sys.hulls:
    w.wrBodyHandle(hm.body)
    w.putU8(uint8(ord(hm.kind)))
    let c = hm.coeffs
    w.putFloat(c.lpp); w.putFloat(c.draft); w.putFloat(c.xG)
    for x in [c.r0, c.xvv, c.xvr, c.xrr, c.xvvvv, c.yv, c.yr, c.yvvv, c.yvvr, c.yvrr, c.yrrr,
              c.nv, c.nr, c.nvvv, c.nvvr, c.nvrr, c.nrrr]:
      w.putFloat(x)
    w.wrVec3(hm.fwdAxis); w.wrVec3(hm.upAxis); w.wrVec3(hm.latAxis)
    w.putBool(hm.hasCrossFlow)
    w.putFloat(hm.crossFlowCd)
    w.putI32(int32(hm.nStrips))
  w.endChunk(tok)

proc encodeSteepWave[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## WAVE chunk (Slice 60): carries kind, H, T, L, k, c/omega, d/waterY, current def & value,
  ## direction (dirX, dirZ), phase, and yBar. Coefficients & Bernoulli R are recomputed on load.
  let tok = w.beginChunk(TagWave)
  let sw = wld.marineSystem.steep
  w.putU8(uint8(ord(sw.kind)))
  w.putFloat(sw.dirX)
  w.putFloat(sw.dirZ)
  w.putFloat(sw.phase)
  case sw.kind
  of swNone:
    for _ in 0 ..< 8: w.putFloat(T(0))
    w.putU8(0'u8)
    w.putFloat(T(0))
  of swStokes5:
    let s5 = sw.stokes5
    w.putFloat(s5.height)
    w.putFloat(s5.period)
    w.putFloat(s5.wavelength)
    w.putFloat(s5.k)
    w.putFloat(s5.c)
    w.putFloat(s5.depth)
    w.putFloat(s5.g)
    w.putFloat(T(0)) # yBar unused for Stokes-5
    w.putU8(uint8(ord(s5.currentKind)))
    w.putFloat(s5.uCurrent)
  of swGerstner:
    let gw = sw.gerstner
    w.putFloat(gw.height)
    w.putFloat(gw.period)
    w.putFloat(gw.wavelength)
    w.putFloat(gw.k)
    w.putFloat(gw.omega)
    w.putFloat(gw.waterY)
    w.putFloat(gw.g)
    w.putFloat(gw.yBar)
    w.putU8(0'u8)
    w.putFloat(T(0))
  of swStreamFunction:
    let sf = sw.streamFn
    w.putFloat(sf.height)
    w.putFloat(sf.period)
    w.putFloat(sf.wavelength)
    w.putFloat(sf.k)
    w.putFloat(sf.c)
    w.putFloat(sf.depth)
    w.putFloat(sf.g)
    w.putFloat(sf.ubar) # yBar slot carries ubar for kind 3
    w.putU8(0'u8)       # curKind: 0 = Eulerian (uCurrent = uEulerian)
    w.putFloat(sf.uEulerian)
    # Slice 62 append: u32 n, q, R, uStokes, n+1 k*eta, n B
    w.putU32(uint32(sf.n))
    w.putFloat(sf.q)
    w.putFloat(sf.bernoulliR)
    w.putFloat(sf.uStokes)
    for m in 0 .. sf.n: w.putFloat(sf.keta[m])
    for j in 0 ..< sf.n: w.putFloat(sf.b[j])
  w.endChunk(tok)

# ---------------------------------------------------------------------------
# Slice 61: snapshot coverage wave 2 chunk encoders (ORBT / VEHI / FRAC)
# ---------------------------------------------------------------------------

proc encodeOrbital[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## ORBT chunk (Slice 61). Only plain values; scratch and bhTree are derived.
  let tok = w.beginChunk(TagOrbt)
  template sys: untyped = wld.orbitalSystem
  w.putFloat(sys.time)
  w.putFloat(sys.nbodyG); w.putFloat(sys.nbodyEps); w.putFloat(sys.nbodyTheta)
  w.putU8(uint8(ord(sys.nbodyMode)))
  w.putBool(sys.nbodyUseQuadrupole)
  w.putU32(uint32(sys.centrals.len))
  for c in sys.centrals:
    w.wrVec3(c.pos)
    w.wrBodyHandle(c.body)
    w.wrVec3(c.poleAxis); w.wrVec3(c.omegaVec)
    w.putFloat(c.mu); w.putFloat(c.rEq); w.putFloat(c.j2); w.putFloat(c.j3); w.putFloat(c.j4)
    w.putFloat(c.atmoRefRadius); w.putFloat(c.atmoRho0); w.putFloat(c.atmoScaleHeight)
  w.putU32(uint32(sys.spacecraft.len))
  for sc in sys.spacecraft:
    w.wrBodyHandle(sc.body)
    w.putBool(sc.enableGravityGradient)
    w.putFloat(sc.dragAreaCd)
    w.putBool(sc.thruster.active)
    w.wrVec3(sc.thruster.dirLocal)
    w.putFloat(sc.thruster.dryMass); w.putFloat(sc.thruster.propellantMass)
    w.putFloat(sc.thruster.mdot); w.putFloat(sc.thruster.exhaustVel)
    w.putBool(sc.thruster.scaleInertiaWithMass)
  w.putU32(uint32(sys.nbodyBodies.len))
  for h in sys.nbodyBodies:
    w.wrBodyHandle(h)
  w.endChunk(tok)

proc wrPacejka[T: SomeFloat](w: var cgCodec.BinWriter; p: PacejkaParams[T]) =
  ## Declaration order fz0 .. cRoll.
  for x in [p.fz0, p.r0, p.pCx1, p.pDx1, p.pDx2, p.pEx1, p.pKx1, p.pKx2, p.pKx3,
            p.pCy1, p.pDy1, p.pDy2, p.pEy1, p.pKy1, p.pKy2, p.kYgamma,
            p.rBx1, p.rBx2, p.cXa, p.rBy1, p.rBy2, p.rBy3, p.cYk,
            p.qBz1, p.qCz1, p.qDz1, p.qEz1, p.qBr1, p.qDr1,
            p.sigmaKappa, p.sigmaAlpha, p.vLow, p.vDamp, p.cLowX, p.cLowY, p.cRoll]:
    w.putFloat(x)

proc encodeVehicle[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## VEHI chunk (Slice 61). groundDenseIdx is derived and not written (Trap T4);
  ## derived-but-hashed wheel outputs are written (Trap T6).
  let tok = w.beginChunk(TagVehi)
  template sys: untyped = wld.vehicleSystem
  w.putFloat(sys.time)
  w.putU32(uint32(sys.vehicles.len))
  for v in sys.vehicles:
    w.wrBodyHandle(v.chassis)
    w.putFloat(v.wheelbase)
    w.putFloat(v.controls.throttle); w.putFloat(v.controls.brake); w.putFloat(v.controls.handbrake)
    w.putFloat(v.controls.steerAngle); w.putFloat(v.controls.maxDriveTorque)
    w.putFloat(v.controls.maxBrakeTorque); w.putFloat(v.controls.maxHandbrakeTorque)
    w.putU32(uint32(v.wheels.len))
    for wi in 0 ..< v.wheels.len:
      let c = v.wheels[wi]
      let ws = if wi < v.states.len: v.states[wi] else: WheelState[T]()
      w.wrVec3(c.hardpointLocal); w.wrVec3(c.suspDirLocal)
      for x in [c.restLength, c.minLength, c.radius, c.width, c.inertia, c.springK,
                c.bumpDamp, c.reboundDamp, c.bumpStopK, c.camberAngle]:
        w.putFloat(x)
      w.wrPacejka(c.tire)
      w.putBool(c.clampEllipse)
      w.putBool(ws.inContact)
      w.wrBodyHandle(ws.groundBody)
      w.wrVec3(ws.contactPoint); w.wrVec3(ws.contactNormal)
      for x in [ws.compression, ws.compressionVel, ws.suspForce, ws.normalLoad, ws.steerAngle,
                ws.omega, ws.spinAngle, ws.transient.u, ws.transient.v, ws.fx, ws.fy, ws.mz,
                ws.sinkage]:
        w.putFloat(x)
    w.putU32(uint32(v.axles.len))
    for a in v.axles:
      w.putI32(int32(a.leftWheel)); w.putI32(int32(a.rightWheel))
      w.putFloat(a.antiRollK)
      w.putU8(uint8(ord(a.diffKind)))
      w.putFloat(a.diffLockFactor); w.putFloat(a.torsenBias)
      w.putBool(a.steerEnabled)
      w.putFloat(a.ackermannFactor); w.putFloat(a.driveRatio); w.putFloat(a.brakeRatio)
      w.putFloat(a.handbrakeRatio)
  w.putU32(uint32(sys.soils.len))
  for e in sys.soils:
    w.wrBodyHandle(e.body)
    let s = e.soil
    for x in [s.kc, s.kPhi, s.n, s.c, s.phi, s.kShear, s.c1, s.c2, s.kappaExit]:
      w.putFloat(x)
  w.endChunk(tok)

proc encodeFracture[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## FRAC chunk (Slice 61). lastEvents is written so fractureEvents() matches
  ## right after a restore (Trap T7); scratch is derived.
  let tok = w.beginChunk(TagFrac)
  template sys: untyped = wld.fractureSystem
  w.putBool(sys.enabled)
  w.putU64(sys.nextSeed)
  w.putU64(sys.totalEvents)
  w.putU32(uint32(sys.bodies.len))
  for b in sys.bodies:
    w.wrBodyHandle(b.handle)
    w.putI32(int32(b.generation))
    w.putI32(int32(b.cooldownRemaining))
    w.putBool(b.active)
    let d = b.desc
    w.putFloat(d.impulseThreshold); w.putFloat(d.fractureToughnessGc); w.putFloat(d.density)
    w.putI32(int32(d.fragmentCount))
    w.putU8(uint8(ord(d.seedMode)))
    w.putFloat(d.radialPower); w.putFloat(d.radialFraction)
    w.wrVec3(d.sliceNormal)
    w.putFloat(d.blastSpeed); w.putFloat(d.staticBlastSpeed)
    w.putI32(int32(d.maxGeneration))
    w.putFloat(d.minFragmentMass); w.putFloat(d.minFragmentVolume)
    w.putI32(int32(d.cooldownSteps))
    w.putFloat(d.skinInset)
    w.putU64(d.seed)
    w.wrVec3(d.anchorPlaneNormal)
    w.putFloat(d.anchorPlaneDist)
    w.putU32(uint32(d.poly.vertices.len))
    for v in d.poly.vertices:
      w.putFloat(v.x); w.putFloat(v.y); w.putFloat(v.z)
    w.putU32(uint32(d.poly.faces.len))
    for f in d.poly.faces:
      w.putU32(uint32(f.verts.len))
      for idx in f.verts:
        w.putI32(idx)
  w.putU32(uint32(sys.lastEvents.len))
  for e in sys.lastEvents:
    w.wrBodyHandle(e.parentHandle)
    w.putU32(uint32(e.childHandles.len))
    for h in e.childHandles:
      w.wrBodyHandle(h)
    w.wrVec3(e.impactPoint); w.wrVec3(e.impactNormal)
    w.putFloat(e.totalImpulse); w.putFloat(e.availableEnergy)
    w.putFloat(e.griffithEnergy); w.putFloat(e.crackArea)
    w.putI32(int32(e.generation))
  w.endChunk(tok)


# ---------------------------------------------------------------------------
# Slice 63: subsystem chunk encoders (ARTI / EMAG / AERO)
# ---------------------------------------------------------------------------

proc wrArtLink[T: SomeFloat](w: var cgCodec.BinWriter; l: ArtLinkDef[T]) =
  w.putI32(l.parent)
  w.putU8(uint8(ord(l.jointKind)))
  w.wrVec3(l.axis)
  w.wrMat3(l.xTree.E); w.wrVec3(l.xTree.r)
  w.putFloat(l.mass)
  w.wrVec3(l.com)
  w.wrMat3(l.inertiaCom)
  w.putFloat(l.armature); w.putFloat(l.damping); w.putFloat(l.stiffness); w.putFloat(l.targetPos)
  w.putBool(l.limit.enabled)
  w.putFloat(l.limit.lower); w.putFloat(l.limit.upper)
  w.putFloat(l.limit.swingLimitY); w.putFloat(l.limit.swingLimitZ)
  w.putFloat(l.limit.twistLower); w.putFloat(l.limit.twistUpper)
  w.putFloat(l.limit.baumgarte)
  w.putBool(l.hasCollider)
  w.wrShape(l.shape)
  w.wrTransform(l.colliderOffset)
  w.putFloat(l.friction); w.putFloat(l.restitution)
  w.putBool(l.selfCollide)

proc encodeArticulations[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## ARTI chunk (Slice 63). Dead articulations are written in full (they stay in
  ## the seq and are hashed). Derived ABA scratch, linkInertia and qTree are rebuilt.
  let tok = w.beginChunk(TagArti)
  w.putU32(wld.artGenCounterOf())
  w.putU32(uint32(wld.articulations.len))
  for a in wld.articulations:
    w.putU32(a.handle.index); w.putU32(a.handle.gen)
    w.putBool(a.alive)
    w.putBool(a.floatingBase)
    w.putU32(uint32(a.links.len))
    for l in a.links:
      w.wrArtLink(l)
    w.wrVec3(a.basePos)
    w.wrQuat(a.baseRot)
    w.wrVec3(a.baseVel.ang); w.wrVec3(a.baseVel.lin)
    w.putU32(uint32(a.q.len))
    for v in a.q: w.putFloat(v)
    w.putU32(uint32(a.dq.len))
    for v in a.dq: w.putFloat(v)
    w.putU32(uint32(a.tau.len))
    for v in a.tau: w.putFloat(v)
    w.putU32(uint32(a.fExt.len))
    for f in a.fExt:
      w.wrVec3(f.ang); w.wrVec3(f.lin)
  w.endChunk(tok)

proc encodeEm[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## EMAG chunk (Slice 63). Scratch is derived.
  let tok = w.beginChunk(TagEmag)
  template sys: untyped = wld.emSystem
  w.putFloat(sys.cfg.globalDipoleSoftening)
  w.putBool(sys.cfg.enableDipoleDipole)
  w.putBool(sys.cfg.enableCoilReactions)
  w.putFloat(sys.cfg.wakeAccelThreshold)
  w.putFloat(sys.cfg.wakeAngAccelThreshold)
  w.putFloat(sys.cfg.speedOfLight)
  w.wrVec3(sys.uniformB)
  w.wrVec3(sys.uniformE)
  w.putU32(uint32(sys.dipoles.len))
  for d in sys.dipoles:
    w.wrBodyHandle(d.body); w.wrVec3(d.momentLocal); w.putFloat(d.softening); w.putBool(d.active)
  w.putU32(uint32(sys.conductors.len))
  for c in sys.conductors:
    w.wrBodyHandle(c.body); w.putFloat(c.sigma); w.putFloat(c.radius); w.putBool(c.active)
  w.putU32(uint32(sys.sheets.len))
  for e in sys.sheets:
    w.wrBodyHandle(e.body); w.wrVec3(e.localPoint); w.wrVec3(e.localNormal)
    w.putFloat(e.v0); w.putFloat(e.softening); w.putBool(e.active)
  w.putU32(uint32(sys.loops.len))
  for lp in sys.loops:
    w.wrBodyHandle(lp.body); w.wrVec3(lp.localCenter); w.wrVec3(lp.localAxis)
    w.putFloat(lp.radius); w.putFloat(lp.current); w.putBool(lp.active)
  w.putU32(uint32(sys.segments.len))
  for sg in sys.segments:
    w.wrBodyHandle(sg.body); w.wrVec3(sg.localP0); w.wrVec3(sg.localP1)
    w.putFloat(sg.current); w.putFloat(sg.coreRadius); w.putBool(sg.active)
  w.putU32(uint32(sys.particles.len))
  for p in sys.particles:
    w.wrVec3(p.pos); w.wrVec3(p.vel); w.putFloat(p.qOverM)
    w.putU8(uint8(ord(p.pusher))); w.putBool(p.active)
  w.endChunk(tok)

proc wrPolar[T: SomeFloat](w: var cgCodec.BinWriter; p: AirfoilPolar[T]) =
  w.putFloat(p.clAlpha); w.putFloat(p.alphaZero); w.putFloat(p.alphaStall); w.putFloat(p.cd0)
  w.putFloat(p.cm0); w.putFloat(p.aspectRatio); w.putFloat(p.oswaldE)

proc encodeAero[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## AERO chunk (Slice 63). The wind callback is stored by registered name id only.
  ## An anonymous wind is written as windId 0 with windWasAnonymous = 1 (only
  ## reachable through allowPartial, which sets sfPartial).
  let tok = w.beginChunk(TagAero)
  template sys: untyped = wld.aeroSystem
  w.putU8(uint8(ord(sys.rhoMode)))
  w.putFloat(sys.rho)
  w.putFloat(sys.groundY)
  w.putFloat(sys.time)
  let anon = sys.wind != nil and sys.windId == 0'u32
  w.putU32(if sys.wind != nil: sys.windId else: 0'u32)
  w.putBool(anon)
  w.putU32(uint32(sys.attachments.len))
  for a in sys.attachments:
    w.putU8(uint8(ord(a.kind)))
    w.wrBodyHandle(a.body)
    w.putBool(a.active)
    w.putFloat(a.span); w.putFloat(a.chord); w.putFloat(a.incidence); w.putFloat(a.dihedral)
    w.putFloat(a.controlDeflection)
    w.putU32(uint32(a.nStrips))
    w.wrPolar(a.polar)
    w.putFloat(a.tailArm); w.putFloat(a.tailArea); w.putFloat(a.tailIncidence); w.putFloat(a.tailSlope)
    w.putBool(a.wagner); w.putBool(a.groundEffect)
    w.putU32(uint32(a.wagY1.len))
    for v in a.wagY1: w.putFloat(v)
    for v in a.wagY2: w.putFloat(v)
    w.putI32(int32(a.rotor.numBlades))
    w.putFloat(a.rotor.radius); w.putFloat(a.rotor.rHub); w.putFloat(a.rotor.chord)
    w.putFloat(a.rotor.theta0); w.putFloat(a.rotor.twist)
    w.wrPolar(a.rotor.polar)
    w.putI32(int32(a.rotor.nRadial)); w.putI32(int32(a.rotor.nAzimuth))
    w.putFloat(a.omega)
    w.wrVec3(a.hubOffset); w.wrVec3(a.shaftAxis)
    w.putFloat(a.lastVi); w.putFloat(a.lastThrust); w.putFloat(a.lastTorque)
    w.putFloat(a.radius)
    w.putBool(a.magnus)
  w.endChunk(tok)

# ---------------------------------------------------------------------------
# Slice 65: subsystem chunk encoders (MPMS / GRAN)
# ---------------------------------------------------------------------------

proc wrMpmVec3[T: SomeFloat](w: var cgCodec.BinWriter; v: MpmVec3[T]) {.inline.} =
  w.putFloat(v.x); w.putFloat(v.y); w.putFloat(v.z)

proc wrMpmMat3[T: SomeFloat](w: var cgCodec.BinWriter; m: MpmMat3[T]) {.inline.} =
  w.wrMpmVec3(m.c0); w.wrMpmVec3(m.c1); w.wrMpmVec3(m.c2)

proc encodeMpm[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## MPMS chunk (Slice 65). Grid buffers, nodeStamp and activeNodes are derived;
  ## the coupling snap buffers are scratch. particleTau / tauDirty / stepStamp are state.
  let tok = w.beginChunk(TagMpms)
  w.putU32(uint32(wld.mpmSystems.len))
  for sys in wld.mpmSystems:
    let c = sys.core
    let cfg = c.cfg
    w.putI32(cfg.nx); w.putI32(cfg.ny); w.putI32(cfg.nz)
    w.wrMpmVec3(cfg.origin)
    w.putFloat(cfg.h)
    w.wrMpmVec3(cfg.gravity)
    w.putFloat(cfg.cflFactor); w.putFloat(cfg.minSubstepDt)
    w.putI32(cfg.maxSubsteps)
    w.putFloat(cfg.wallFriction); w.putFloat(cfg.wallRestitution)
    w.putI32(cfg.boundaryPad); w.putI32(cfg.couplingSweeps)
    w.putU32(cfg.collisionMask)
    w.putU32(uint32(c.materials.len))
    for m in c.materials:
      w.putU8(uint8(ord(m.kind)))
      w.putFloat(m.mu0); w.putFloat(m.lam0); w.putFloat(m.thetaC); w.putFloat(m.thetaS)
      w.putFloat(m.xi); w.putFloat(m.alphaDP); w.putFloat(m.sigmaY)
    w.putU32(uint32(c.particles.len))
    for p in c.particles:
      w.wrMpmVec3(p.pos); w.wrMpmVec3(p.vel)
      w.wrMpmMat3(p.C); w.wrMpmMat3(p.F)
      w.putFloat(p.mass); w.putFloat(p.vol0); w.putFloat(p.Jp)
      w.putI32(p.matIdx)
    let tauCount = if c.particleTau.len == c.particles.len: c.particleTau.len else: 0
    w.putU32(uint32(tauCount))
    for k in 0 ..< tauCount:
      w.wrMpmMat3(c.particleTau[k])
    w.putBool(c.tauDirty)
    w.putU32(c.stepStamp)
  w.endChunk(tok)

proc encodeGranular[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## GRAN chunk (Slice 65). pairAlpha, the Verlet list and dtDem are derived
  ## (rebuilt on decode); refPos is serialized because it sets the rebuild cadence.
  let tok = w.beginChunk(TagGran)
  w.putU32(uint32(wld.granularSystems.len))
  for sys in wld.granularSystems:
    let cfg = sys.cfg
    w.putFloat(cfg.stiffnessScale)
    w.putI32(int32(cfg.stepsPerContact))
    w.putFloat(cfg.vRef); w.putFloat(cfg.skin)
    w.wrVec3(cfg.gravity)
    w.putBool(cfg.useWorldGravity); w.putBool(cfg.collideWithBodies)
    w.putU32(cfg.collisionMask)
    w.putU32(uint32(sys.materials.len))
    for m in sys.materials:
      w.putFloat(m.youngs); w.putFloat(m.poisson); w.putFloat(m.density); w.putFloat(m.restitution)
      w.putFloat(m.friction); w.putFloat(m.rollingFriction); w.putFloat(m.rollingStiffness)
    w.putU32(uint32(sys.planes.len))
    for pl in sys.planes:
      w.wrVec3(pl.point); w.wrVec3(pl.normal); w.putFloat(pl.friction)
    let n = sys.pos.len
    w.putU32(uint32(n))
    for i in 0 ..< n:
      w.wrVec3(sys.pos[i]); w.wrVec3(sys.vel[i]); w.wrVec3(sys.omega[i]); w.wrVec3(sys.refPos[i])
      w.putFloat(sys.radius[i]); w.putFloat(sys.mass[i]); w.putFloat(sys.inertia[i])
      w.putI32(sys.matIdx[i])
    w.putU32(uint32(sys.hKey.len))
    for i in 0 ..< sys.hKey.len:
      w.putU64(cast[uint64](sys.hKey[i]))
      w.wrVec3(sys.hSpring[i]); w.wrVec3(sys.hRoll[i])
    w.putU64(uint64(sys.stats.contacts))
    w.putU64(uint64(sys.stats.wallContacts))
    w.putU64(uint64(sys.stats.neighborRebuilds))
    w.putU64(uint64(sys.stats.demSteps))
    w.putFloat(sys.stats.maxOverlapRatio)
  w.endChunk(tok)

proc encodeVariableMass[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  ## VMAS chunk (Slice 72): every vehicle record with its tanks, engines, ledger and the
  ## re-referenced geometry of its compound (the CoM shifts move the compound children).
  let tok = w.beginChunk(TagVmas)
  w.putU32(uint32(wld.variableMassSystem.vehicles.len))
  for v in wld.variableMassSystem.vehicles:
    w.putBool(v.alive)
    w.wrBodyHandle(v.body)
    w.putI32(v.compound)
    w.putFloat(v.dryMass); w.wrVec3(v.dryCom); w.wrVec3(v.dryInertia)
    w.putFloat(v.bodyMass); w.wrVec3(v.bodyInertia)
    w.wrVec3(v.comShift)
    w.putFloat(v.ledgerMass); w.wrVec3(v.ledgerLin); w.wrVec3(v.ledgerAng); w.wrVec3(v.feedAng)
    w.wrVec3(v.prevVmeas); w.putBool(v.hasPrev); w.wrVec3(v.prevV1)
    w.wrVec3(v.lastAngImpulse); w.wrVec3(v.lastJetDamping); w.wrVec3(v.lastMomentumFix)
    w.putU64(v.substeps)
    w.putU32(uint32(v.tanks.len))
    for t in v.tanks:
      w.wrVec3(t.desc.centerBody); w.putI32(int32(t.desc.axis)); w.putFloat(t.desc.axisSign)
      w.putFloat(t.desc.radius); w.putFloat(t.desc.height); w.putFloat(t.desc.density)
      w.putFloat(t.desc.propMass); w.putBool(t.desc.slosh); w.putFloat(t.desc.kinViscosity)
      w.wrVec3(t.center); w.putFloat(t.prop); w.putFloat(t.bobMass)
      w.wrVec3(t.bobPos); w.wrVec3(t.bobVel)
      w.putFloat(t.m1); w.putFloat(t.L1); w.putFloat(t.H1); w.putFloat(t.H0)
      w.putFloat(t.gamma); w.putFloat(t.omega1); w.putBool(t.sloshActive); w.wrVec3(t.lastReaction)
    w.putU32(uint32(v.engines.len))
    for e in v.engines:
      w.putI32(int32(e.desc.tank)); w.wrVec3(e.desc.nozzleBody); w.wrVec3(e.desc.axisBody)
      w.putFloat(e.desc.mdotMax); w.putFloat(e.desc.exhaustVel)
      w.putFloat(e.desc.gimbalMax); w.putFloat(e.desc.gimbalRateMax)
      w.wrVec3(e.nozzle); w.wrVec3(e.axis); w.wrVec3(e.a1); w.wrVec3(e.a2)
      w.putFloat(e.throttle); w.putFloat(e.hoverAccel)
      w.putFloat(e.pitch); w.putFloat(e.yaw); w.putFloat(e.cmdPitch); w.putFloat(e.cmdYaw)
      w.wrVec3(e.lastDir); w.putFloat(e.lastDm); w.putFloat(e.lastDv)
    let ci = int(v.compound)
    if v.alive and ci >= 0 and ci < wld.compounds.len:
      let c = wld.compounds[ci]
      w.putU32(uint32(c.children.len))
      for ch in c.children:
        w.wrVec3(ch.localXf.translation); w.wrAabb(ch.localAabb)
      w.putU32(uint32(c.nodes.len))
      for nd in c.nodes:
        w.wrVec3(nd.bmin); w.wrVec3(nd.bmax)
      w.wrAabb(c.localBounds)
    else:
      w.putU32(0'u32)
      w.putU32(0'u32)
      w.wrAabb(Aabb[T]())
  w.endChunk(tok)

var gEncodeWriter {.global.}: cgCodec.BinWriter
var gEncodeSlotSnap {.global.}: cgArena.GenSlotTableSnapshot

proc encodeWorld[T: SomeFloat](wld: PhysicsWorld[T]; flags: SnapshotFlags;
                               allowPartial: bool; outBytes: var seq[byte]): SnapshotError =
  ## Encodes into `outBytes` (capacity reused). On error `outBytes` is unchanged.
  if wld.worldHasFlight():
    return seUnsupportedActiveSubsystem
  let active = hasActiveOptionalSubsystem(wld)
  if active and not allowPartial:
    return seUnsupportedActiveSubsystem
  # Covered subsystems (rods, marine, mooring, ..., MPM, granular) are serialized
  # even when the uncovered anonymous wind forces sfPartial.
  snapshotNonFinite = false
  encodeSnapshot(wld, gEncodeWriter, gEncodeSlotSnap, flags, active and allowPartial)
  if wld.isNumericallyFaulted() or wld.numericalConfig().policy != npLegacyOff:
    if snapshotNonFinite: return seNonFiniteValue
    if wld.isNumericallyFaulted(): return seInconsistentState
  copyBytesInto(outBytes, gEncodeWriter.data)
  seOk

# ---------------------------------------------------------------------------
# Decoding
# ---------------------------------------------------------------------------

type
  HeaderInfo = object
    scalarBytes: uint8
    flags: uint8
    payloadLen: int
    chunkCount: int
    version: uint16
    subsystems: SnapshotSubsystems

func parseHeader(d: openArray[byte]; limits: SnapshotLimits; expectScalar: int;
                 h: var HeaderInfo): SnapshotError =
  ## `expectScalar` is 0 for precision-agnostic validation.
  if d.len < SnapshotHeaderSize: return seTruncated
  for k in 0 ..< 4:
    if d[k] != MagicNphy[k]: return seBadMagic
  let ver = rdU16At(d, 4)
  if ver != SnapshotFormatVersion and ver != SnapshotFormatVersionSubsystems:
    return seUnsupportedVersion
  let sb = d[6]
  if sb != 4'u8 and sb != 8'u8: return sePrecisionMismatch
  if expectScalar != 0 and int(sb) != expectScalar: return sePrecisionMismatch
  let fl = d[7]
  if (fl and 0xFC'u8) != 0'u8: return seBadFlags
  let mask = rdU32At(d, 16)
  var subs: SnapshotSubsystems = {}
  if ver == SnapshotFormatVersion:
    if mask != 0'u32: return seBadFlags
  else:
    # v2: subsystemMask must be non-zero and only bits naming a SnapshotSubsystem are allowed.
    if mask == 0'u32 or (mask and not SubsystemMaskBits) != 0'u32: return seBadFlags
    subs = subsystemsOfMask(mask)
  let payloadLen = rdU32At(d, 8)
  if uint64(payloadLen) > uint64(max(0, limits.maxTotalBytes - SnapshotHeaderSize)):
    return seLimitExceeded
  let total = SnapshotHeaderSize + int(payloadLen)
  if d.len < total: return seTruncated
  if d.len > total: return seTrailingBytes
  var crc = cgCodec.crc32c(d.toOpenArray(0, 19))
  if payloadLen > 0:
    crc = cgCodec.crc32cUpdate(crc, d.toOpenArray(SnapshotHeaderSize, d.len - 1))
  if crc != rdU32At(d, 20): return seChecksumMismatch
  h = HeaderInfo(scalarBytes: sb, flags: fl, payloadLen: int(payloadLen),
                 chunkCount: int(rdU32At(d, 12)), version: ver, subsystems: subs)
  seOk

type
  ChunkSpan = object
    start: int
    len: int
    present: bool

func tagRank(tag: array[4, char]): int =
  if cgCodec.tagEquals(tag, "WCFG"): 0
  elif cgCodec.tagEquals(tag, "AREN"): 1
  elif cgCodec.tagEquals(tag, "SLEP"): 2
  elif cgCodec.tagEquals(tag, "CACH"): 3
  elif cgCodec.tagEquals(tag, "JNT1"): 4
  elif cgCodec.tagEquals(tag, "PEVT"): 5
  elif cgCodec.tagEquals(tag, "MESH"): 6
  elif cgCodec.tagEquals(tag, "HFLD"): 7
  elif cgCodec.tagEquals(tag, "COMP"): 8
  elif cgCodec.tagEquals(tag, "ROD1"): 9
  elif cgCodec.tagEquals(tag, "MARN"): 10
  elif cgCodec.tagEquals(tag, "MOOR"): 11
  elif cgCodec.tagEquals(tag, "PROP"): 12
  elif cgCodec.tagEquals(tag, "WAVE"): 13
  elif cgCodec.tagEquals(tag, "ORBT"): 14
  elif cgCodec.tagEquals(tag, "VEHI"): 15
  elif cgCodec.tagEquals(tag, "FRAC"): 16
  elif cgCodec.tagEquals(tag, "ARTI"): 17
  elif cgCodec.tagEquals(tag, "EMAG"): 18
  elif cgCodec.tagEquals(tag, "AERO"): 19
  elif cgCodec.tagEquals(tag, "MPMS"): 20
  elif cgCodec.tagEquals(tag, "GRAN"): 21
  elif cgCodec.tagEquals(tag, "VMAS"): 22
  elif cgCodec.tagEquals(tag, "TEND"): 23
  elif cgCodec.tagEquals(tag, "HYDR"): 24
  elif cgCodec.tagEquals(tag, "THRM"): 25
  elif cgCodec.tagEquals(tag, "CFDM"): 26
  elif cgCodec.tagEquals(tag, "DRVT"): 27
  elif cgCodec.tagEquals(tag, "VDRG"): 28
  elif cgCodec.tagEquals(tag, "TRKV"): 29
  elif cgCodec.tagEquals(tag, "HCYL"): 30
  elif cgCodec.tagEquals(tag, "FLXB"): 31
  else: -1

func walkChunks(d: openArray[byte]; h: HeaderInfo; spans: var array[NumChunkRanks, ChunkSpan]): SnapshotError =
  for i in 0 ..< NumChunkRanks: spans[i] = ChunkSpan()
  var sr = SnapReader(r: cgCodec.initBinReader(d.len, SnapshotHeaderSize))
  let endPos = d.len
  var count = 0
  var lastRank = -1
  while sr.r.pos < endPos:
    var ch: cgCodec.ChunkHeader
    if not sr.r.readChunkHeader(d, ch):
      sr.syncErr()
      return if sr.err == seOk: seBadChunkLayout else: seBadChunkLayout
    inc count
    let rank = tagRank(ch.tag)
    if rank >= 0:
      if spans[rank].present: return seDuplicateChunk
      if rank < lastRank: return seBadChunkLayout
      lastRank = rank
      spans[rank] = ChunkSpan(start: ch.payloadStart, len: int(ch.len), present: true)
    if not sr.r.skipChunk(ch):
      return seBadChunkLayout
  if sr.r.pos != endPos: return seBadChunkLayout
  if count != h.chunkCount: return seBadChunkLayout
  for i in 0 ..< 6:
    if not spans[i].present: return seMissingChunk
  let staticFlag = (h.flags and 1'u8) != 0'u8
  if not staticFlag:
    for i in 6 ..< 9:
      if spans[i].present: return seBadChunkLayout
  if h.version == SnapshotFormatVersion:
    for i in 9 ..< NumChunkRanks:
      if spans[i].present: return seBadChunkLayout
  else:
    for s in SnapshotSubsystem:
      let i = ord(s)
      let bitSet = s in h.subsystems
      if bitSet != spans[9 + i].present: return seBadChunkLayout
  seOk

proc enterSpan(sr: var SnapReader; s: ChunkSpan) {.inline.} =
  sr.r = cgCodec.initBinReader(s.start + s.len, s.start)

func finishSpan(sr: var SnapReader): SnapshotError {.inline.} =
  if not sr.ok(): return sr.err
  if sr.r.remaining != 0: return seChunkLengthMismatch
  seOk

# --- shapes ---

proc rdShape[T: SomeFloat](sr: var SnapReader; d: openArray[byte]; limits: SnapshotLimits;
                           dst: var ConvexShape[T]) =
  let cr = rdScalar[T](sr, d)
  let kind = rdEnum[ShapeKind](sr, d)
  if not sr.ok(): return
  case kind
  of skSphere:
    let r = rdScalar[T](sr, d)
    dst = ConvexShape[T](convexRadius: cr, kind: skSphere, radius: r)
  of skBox:
    let he = rdVec3[T](sr, d)
    dst = ConvexShape[T](convexRadius: cr, kind: skBox, halfExtents: he)
  of skCapsule:
    let hh = rdScalar[T](sr, d)
    let crr = rdScalar[T](sr, d)
    dst = ConvexShape[T](convexRadius: cr, kind: skCapsule, halfHeight: hh, capsuleRadius: crr)
  of skConvexHull:
    let nv = rdCount(sr, d, limits.maxShapeElements, 3 * sizeof(T))
    if not sr.ok(): return
    var verts = newSeq[Vec3[T]](nv)
    for i in 0 ..< nv: verts[i] = rdVec3[T](sr, d)
    let nt = rdCount(sr, d, limits.maxShapeElements, 12)
    if not sr.ok(): return
    var tris = newSeq[array[3, int32]](nt)
    for i in 0 ..< nt:
      tris[i][0] = rdI32(sr, d); tris[i][1] = rdI32(sr, d); tris[i][2] = rdI32(sr, d)
    if not sr.ok(): return
    for t in tris:
      for k in 0 ..< 3:
        if t[k] < 0 or int(t[k]) >= nv:
          sr.fail(seInconsistentState)
          return
    dst = ConvexShape[T](convexRadius: cr, kind: skConvexHull, vertices: verts, hullTris: tris)

proc rdJointDef[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): JointDef[T] =
  result.kind = rdEnum[JointKind](sr, d)
  result.bodyA = rdBodyHandle(sr, d)
  result.bodyB = rdBodyHandle(sr, d)
  result.localAnchorA = rdVec3[T](sr, d); result.localAnchorB = rdVec3[T](sr, d)
  result.localAxisA = rdVec3[T](sr, d); result.localAxisB = rdVec3[T](sr, d)
  result.localRefA = rdVec3[T](sr, d); result.localRefB = rdVec3[T](sr, d)
  result.localFrameA = rdQuat[T](sr, d); result.localFrameB = rdQuat[T](sr, d)
  result.refRot = rdQuat[T](sr, d)
  result.autoRefRot = rdBool(sr, d)
  result.restLength = rdScalar[T](sr, d); result.hertz = rdScalar[T](sr, d); result.dampingRatio = rdScalar[T](sr, d)
  result.enableLimit = rdBool(sr, d)
  result.lowerAngle = rdScalar[T](sr, d); result.upperAngle = rdScalar[T](sr, d)
  result.lowerTranslation = rdScalar[T](sr, d); result.upperTranslation = rdScalar[T](sr, d)
  result.enableSwingLimit = rdBool(sr, d)
  result.swingLimitY = rdScalar[T](sr, d); result.swingLimitZ = rdScalar[T](sr, d)
  result.enableTwistLimit = rdBool(sr, d)
  result.twistMin = rdScalar[T](sr, d); result.twistMax = rdScalar[T](sr, d)
  result.enableMotor = rdBool(sr, d)
  result.motorMode = rdEnum[JointMotorMode](sr, d)
  result.motorSpeed = rdScalar[T](sr, d); result.motorTarget = rdScalar[T](sr, d)
  result.maxMotorTorque = rdScalar[T](sr, d); result.maxMotorForce = rdScalar[T](sr, d)
  result.servoHertz = rdScalar[T](sr, d); result.servoDampingRatio = rdScalar[T](sr, d)
  result.breakForce = rdScalar[T](sr, d); result.breakTorque = rdScalar[T](sr, d)
  result.collideConnected = rdBool(sr, d)

proc rdContactEvent[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): ContactEvent[T] =
  result.bodyA = rdBodyHandle(sr, d); result.bodyB = rdBodyHandle(sr, d)
  result.normal = rdVec3[T](sr, d); result.point = rdVec3[T](sr, d)
  result.maxPenetration = rdScalar[T](sr, d); result.totalNormalImpulse = rdScalar[T](sr, d)
  result.pointCount = rdU8(sr, d); result.isSensor = rdBool(sr, d)

proc rdHitEvent[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): ContactHitEvent[T] =
  result.bodyA = rdBodyHandle(sr, d); result.bodyB = rdBodyHandle(sr, d)
  result.normal = rdVec3[T](sr, d); result.point = rdVec3[T](sr, d)
  result.approachSpeed = rdScalar[T](sr, d); result.totalNormalImpulse = rdScalar[T](sr, d)

proc rdEventList[T: SomeFloat](sr: var SnapReader; d: openArray[byte]; limits: SnapshotLimits;
                               dst: var seq[ContactEvent[T]]) =
  const minRec = 16 + 8 * sizeof(T) + 2
  let n = rdCount(sr, d, limits.maxPairEvents, minRec)
  if not sr.ok(): return
  dst.setLen(n)
  for i in 0 ..< n:
    dst[i] = rdContactEvent[T](sr, d)

func snapAlive(s: cgArena.GenSlotTableSnapshot; index, gen: uint32): bool {.inline.} =
  let idx = int(index)
  idx < s.slots.len and s.slots[idx].gen == gen and s.slots[idx].denseIdx >= 0

proc decodeWcfg[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T]): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  st.cfg.gravity = rdVec3[T](sr, d)
  st.cfg.substeps = rdNonNegI32(sr, d)
  st.cfg.velocityIterations = rdNonNegI32(sr, d)
  st.cfg.contactHertz = rdScalar[T](sr, d)
  st.cfg.contactDampingRatio = rdScalar[T](sr, d)
  st.cfg.maxPenetrationBias = rdScalar[T](sr, d)
  st.cfg.restitutionThreshold = rdScalar[T](sr, d)
  st.cfg.hitEventThreshold = rdScalar[T](sr, d)
  st.cfg.speculativeMargin = rdScalar[T](sr, d)
  st.cfg.enableWarmStarting = rdBool(sr, d)
  st.cfg.enableRelaxation = rdBool(sr, d)
  st.cfg.enableSleeping = rdBool(sr, d)
  st.cfg.gyroMode = rdEnum[GyroMode](sr, d)
  st.cfg.solveOrder = rdEnum[SolveOrder](sr, d)
  st.sleepCfg.maxMovement = rdScalar[T](sr, d)
  st.sleepCfg.timeBeforeSleep = rdScalar[T](sr, d)
  finishSpan(sr)

proc decodeAren[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits; staticInStream: bool): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  const S = sizeof(T)
  let slotCount = rdCount(sr, d, limits.maxSlots, 8)
  if not sr.ok(): return sr.err
  st.slotSnap.slots.setLen(slotCount)
  for i in 0 ..< slotCount:
    st.slotSnap.slots[i].gen = rdU32(sr, d)
    st.slotSnap.slots[i].denseIdx = rdI32(sr, d)
  let freeCount = rdCount(sr, d, limits.maxSlots, 4)
  if not sr.ok(): return sr.err
  st.slotSnap.freeQueue.setLen(freeCount)
  for i in 0 ..< freeCount:
    st.slotSnap.freeQueue[i] = rdU32(sr, d)
  st.slotSnap.freeHead = 0
  let denseCount = rdCount(sr, d, limits.maxBodies, 4)
  if not sr.ok(): return sr.err
  st.slotSnap.denseToSlot.setLen(denseCount)
  for i in 0 ..< denseCount:
    st.slotSnap.denseToSlot[i] = rdU32(sr, d)
  if not sr.ok(): return sr.err
  if cgArena.validateSnapshot(st.slotSnap, st.slotSeen) != cgArena.gseOk:
    return seInconsistentState
  let bodyCount = rdCount(sr, d, limits.maxBodies, 13 * S + 4)
  if not sr.ok(): return sr.err
  if bodyCount != denseCount: return seInconsistentState
  st.arenaStates.setLen(bodyCount)
  for i in 0 ..< bodyCount:
    st.arenaStates[i].linVel = rdVec3[T](sr, d)
    st.arenaStates[i].invMass = rdScalar[T](sr, d)
    st.arenaStates[i].angVel = rdVec3[T](sr, d)
    st.arenaStates[i].flags = rdU32(sr, d)
    st.arenaStates[i].deltaPos = rdVec3[T](sr, d)
    st.arenaStates[i].deltaRotVec = rdVec3[T](sr, d)
  if not sr.ok(): return sr.err
  for i in 0 ..< bodyCount:
    if (st.arenaStates[i].flags and (not 0x7'u32)) != 0'u32:
      return seInconsistentState
  st.arenaSims.setLen(bodyCount)
  for i in 0 ..< bodyCount:
    var sim: BodySim[T]
    sim.kind = rdEnum[BodyType](sr, d)
    sim.setKind = rdEnum[BodySetKind](sr, d)
    sim.pos = rdVec3[T](sr, d)
    sim.rot = rdQuat[T](sr, d)
    sim.colliderKind = rdEnum[ColliderKind](sr, d)
    sim.staticColliderIdx = rdI32(sr, d)
    rdShape[T](sr, d, limits, sim.shape)
    sim.force = rdVec3[T](sr, d)
    sim.torque = rdVec3[T](sr, d)
    sim.invMass = rdScalar[T](sr, d)
    sim.invInertiaBody = rdVec3[T](sr, d)
    sim.invInertiaWorld = rdMat3[T](sr, d)
    sim.friction = rdScalar[T](sr, d)
    sim.restitution = rdScalar[T](sr, d)
    sim.linDamping = rdScalar[T](sr, d)
    sim.angDamping = rdScalar[T](sr, d)
    sim.gravityScale = rdScalar[T](sr, d)
    sim.collisionLayer = rdU32(sr, d)
    sim.collisionMask = rdU32(sr, d)
    sim.isSensor = rdBool(sr, d)
    sim.handle = rdBodyHandle(sr, d)
    if not sr.ok(): return sr.err
    st.arenaSims[i] = sim
  st.arenaMetas.setLen(bodyCount)
  for i in 0 ..< bodyCount:
    st.arenaMetas[i].userData = rdU64(sr, d)
    st.arenaMetas[i].proxyId = NullProxy
    st.arenaMetas[i].islandId = rdI32(sr, d)
    st.arenaMetas[i].sleepTime = rdF64(sr, d)
    st.arenaMetas[i].sleepSpheresInit = rdBool(sr, d)
    st.arenaMetas[i].ccdEnabled = rdBool(sr, d)
  let e = finishSpan(sr)
  if e != seOk: return e
  for i in 0 ..< bodyCount:
    let slot = st.slotSnap.denseToSlot[i]
    let expect = BodyHandle(index: slot, gen: st.slotSnap.slots[int(slot)].gen)
    if st.arenaSims[i].handle.index != expect.index or st.arenaSims[i].handle.gen != expect.gen: return seInconsistentState
    let sim = st.arenaSims[i]
    if sim.colliderKind == ckConvex:
      if sim.staticColliderIdx != -1'i32: return seInconsistentState
    else:
      if sim.staticColliderIdx < 0'i32: return seInconsistentState
      if staticInStream:
        let idx = int(sim.staticColliderIdx)
        case sim.colliderKind
        of ckTriMesh:
          if idx >= st.meshes.len: return seInconsistentState
        of ckHeightField:
          if idx >= st.heightFields.len: return seInconsistentState
        of ckCompound:
          if idx >= st.compounds.len: return seInconsistentState
        of ckConvex: discard
  seOk

proc decodeSlep[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxBodies, 1 + 10 * sizeof(T))
  if not sr.ok(): return sr.err
  if n != st.arenaStates.len: return seInconsistentState
  st.sleep.setLen(n)
  for i in 0 ..< n:
    st.sleep[i].initialized = rdBool(sr, d)
    for k in 0 ..< 3: st.sleep[i].spheres[k] = rdVec3[T](sr, d)
    st.sleep[i].sleepTime = rdScalar[T](sr, d)
  finishSpan(sr)

proc decodeCach[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxContacts, 8)
  if not sr.ok(): return sr.err
  st.cachePrev.setLen(n)
  for i in 0 ..< n:
    st.cachePrev[i].key = rdU64(sr, d)
    st.cachePrev[i].normal = rdVec3[T](sr, d)
    st.cachePrev[i].manifold.normal = rdVec3[T](sr, d)
    let cnt = rdI32(sr, d)
    if sr.ok() and (cnt < 0 or cnt > 4):
      sr.fail(seInconsistentState)
    st.cachePrev[i].manifold.count = int(cnt)
    for k in 0 ..< 4:
      var p: ContactPoint[T]
      p.worldA = rdVec3[T](sr, d); p.worldB = rdVec3[T](sr, d)
      p.localA = rdVec3[T](sr, d); p.localB = rdVec3[T](sr, d)
      p.penetration = rdScalar[T](sr, d)
      p.featureId = rdU64(sr, d)
      p.normalImpulse = rdScalar[T](sr, d)
      p.tangentImpulse1 = rdScalar[T](sr, d)
      p.tangentImpulse2 = rdScalar[T](sr, d)
      st.cachePrev[i].manifold.points[k] = p
    if not sr.ok(): return sr.err
    if i > 0 and not (st.cachePrev[i - 1].key < st.cachePrev[i].key):
      return seInconsistentState
  finishSpan(sr)

proc decodeJnt1[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxJoints, 7)
  if not sr.ok(): return sr.err
  st.joints.setLen(n)
  for i in 0 ..< n:
    var j: JointState[T]
    j.alive = rdBool(sr, d)
    j.broken = rdBool(sr, d)
    j.gen = rdU32(sr, d)
    j.def = rdJointDef[T](sr, d)
    j.idxA = rdI32(sr, d); j.idxB = rdI32(sr, d)
    j.distImpulse = rdScalar[T](sr, d)
    j.linImpulse = rdVec3[T](sr, d)
    j.angImpulse = rdVec3[T](sr, d)
    j.angImpulse1 = rdScalar[T](sr, d); j.angImpulse2 = rdScalar[T](sr, d)
    j.motorImpulse = rdScalar[T](sr, d); j.limitImpulse = rdScalar[T](sr, d)
    j.swingLimitImpulse = rdScalar[T](sr, d); j.twistLimitImpulse = rdScalar[T](sr, d)
    j.frameLinImpulse = rdVec3[T](sr, d); j.frameAngImpulse = rdVec3[T](sr, d)
    j.lastForce = rdScalar[T](sr, d); j.lastTorque = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    st.joints[i] = j
  let nb = rdCount(sr, d, limits.maxJoints, 8)
  if not sr.ok(): return sr.err
  st.broken.setLen(nb)
  for i in 0 ..< nb:
    st.broken[i] = rdJointHandle(sr, d)
  let e = finishSpan(sr)
  if e != seOk: return e
  for i in 0 ..< n:
    let j = st.joints[i]
    if j.gen == 0'u32: return seInconsistentState
    if j.alive:
      if not snapAlive(st.slotSnap, j.def.bodyA.index, j.def.bodyA.gen): return seInconsistentState
      if not snapAlive(st.slotSnap, j.def.bodyB.index, j.def.bodyB.gen): return seInconsistentState
  seOk

proc decodePevt[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxPairEvents, 16)
  if not sr.ok(): return sr.err
  st.pairPrev.setLen(n)
  for i in 0 ..< n:
    st.pairPrev[i].key.a = rdU64(sr, d)
    st.pairPrev[i].key.b = rdU64(sr, d)
    st.pairPrev[i].payload.normal = rdVec3[T](sr, d)
    st.pairPrev[i].payload.point = rdVec3[T](sr, d)
    st.pairPrev[i].payload.maxPenetration = rdScalar[T](sr, d)
    st.pairPrev[i].payload.totalNormalImpulse = rdScalar[T](sr, d)
    st.pairPrev[i].payload.approachSpeed = rdScalar[T](sr, d)
    st.pairPrev[i].payload.weightSum = rdScalar[T](sr, d)
    st.pairPrev[i].payload.pointCount = rdU8(sr, d)
    st.pairPrev[i].payload.isSensor = rdBool(sr, d)
    if not sr.ok(): return sr.err
    if i > 0 and not cgPairs.pairKeyLess(st.pairPrev[i - 1].key, st.pairPrev[i].key):
      return seInconsistentState
  rdEventList[T](sr, d, limits, st.evBegin)
  rdEventList[T](sr, d, limits, st.evPersist)
  rdEventList[T](sr, d, limits, st.evEnd)
  let nh = rdCount(sr, d, limits.maxPairEvents, 16 + 8 * sizeof(T))
  if not sr.ok(): return sr.err
  st.evHit.setLen(nh)
  for i in 0 ..< nh:
    st.evHit[i] = rdHitEvent[T](sr, d)
  rdEventList[T](sr, d, limits, st.evActive)
  finishSpan(sr)

proc decodeMesh[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxStaticEntries, 28)
  if not sr.ok(): return sr.err
  st.meshes.setLen(n)
  for i in 0 ..< n:
    var m: StaticTriMesh[T]
    let nv = rdCount(sr, d, limits.maxShapeElements, 3 * sizeof(T))
    if not sr.ok(): return sr.err
    m.verts.setLen(nv)
    for k in 0 ..< nv: m.verts[k] = rdVec3[T](sr, d)
    let nt = rdCount(sr, d, limits.maxShapeElements, 12)
    if not sr.ok(): return sr.err
    m.indices.setLen(nt)
    for k in 0 ..< nt:
      m.indices[k][0] = rdI32(sr, d); m.indices[k][1] = rdI32(sr, d); m.indices[k][2] = rdI32(sr, d)
    let nn = rdCount(sr, d, limits.maxShapeElements, 3 * sizeof(T))
    if not sr.ok(): return sr.err
    m.faceNormals.setLen(nn)
    for k in 0 ..< nn: m.faceNormals[k] = rdVec3[T](sr, d)
    let ne = rdCount(sr, d, limits.maxShapeElements, 1)
    if not sr.ok(): return sr.err
    m.activeEdges.setLen(ne)
    for k in 0 ..< ne: m.activeEdges[k] = rdU8(sr, d)
    let no = rdCount(sr, d, limits.maxShapeElements, 4)
    if not sr.ok(): return sr.err
    m.triOrder.setLen(no)
    for k in 0 ..< no: m.triOrder[k] = rdI32(sr, d)
    let nnodes = rdCount(sr, d, limits.maxShapeElements, 6 * sizeof(T) + 8)
    if not sr.ok(): return sr.err
    m.nodes.setLen(nnodes)
    for k in 0 ..< nnodes:
      m.nodes[k].bmin = rdVec3[T](sr, d)
      m.nodes[k].bmax = rdVec3[T](sr, d)
      m.nodes[k].leftOrFirst = rdI32(sr, d)
      m.nodes[k].count = rdI32(sr, d)
    m.bounds = rdAabb[T](sr, d)
    if not sr.ok(): return sr.err
    for t in m.indices:
      for k in 0 ..< 3:
        if t[k] < 0 or int(t[k]) >= nv: return seInconsistentState
    for o in m.triOrder:
      if o < 0 or int(o) >= nt: return seInconsistentState
    for nd in m.nodes:
      if nd.count < 0: return seInconsistentState
      if nd.count > 0:
        if nd.leftOrFirst < 0 or int(nd.leftOrFirst) + int(nd.count) > no:
          return seInconsistentState
      else:
        if nd.leftOrFirst < 0 or int(nd.leftOrFirst) >= nnodes or int(nd.leftOrFirst) + 1 >= nnodes:
          return seInconsistentState
    st.meshes[i] = m
  finishSpan(sr)

proc decodeHfld[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxStaticEntries, 8 + 12 * sizeof(T))
  if not sr.ok(): return sr.err
  st.heightFields.setLen(n)
  for i in 0 ..< n:
    var hf: HeightField[T]
    hf.nx = rdI32(sr, d); hf.nz = rdI32(sr, d)
    hf.cellSizeX = rdScalar[T](sr, d); hf.cellSizeZ = rdScalar[T](sr, d)
    hf.invCellSizeX = rdScalar[T](sr, d); hf.invCellSizeZ = rdScalar[T](sr, d)
    hf.origin = rdVec3[T](sr, d)
    let nh = rdCount(sr, d, limits.maxShapeElements, sizeof(T))
    if not sr.ok(): return sr.err
    hf.heights.setLen(nh)
    for k in 0 ..< nh: hf.heights[k] = rdScalar[T](sr, d)
    hf.minH = rdScalar[T](sr, d); hf.maxH = rdScalar[T](sr, d)
    hf.bounds = rdAabb[T](sr, d)
    if not sr.ok(): return sr.err
    if hf.nx < 2 or hf.nz < 2: return seInconsistentState
    if int64(nh) != int64(hf.nx) * int64(hf.nz): return seInconsistentState
    st.heightFields[i] = hf
  finishSpan(sr)

proc decodeComp[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxStaticEntries, 12)
  if not sr.ok(): return sr.err
  st.compounds.setLen(n)
  for i in 0 ..< n:
    var c: CompoundShape[T]
    let nc = rdCount(sr, d, limits.maxShapeElements, 2 * sizeof(T) + 1)
    if not sr.ok(): return sr.err
    c.children.setLen(nc)
    for k in 0 ..< nc:
      rdShape[T](sr, d, limits, c.children[k].shape)
      c.children[k].localXf = rdTransform[T](sr, d)
      c.children[k].localAabb = rdAabb[T](sr, d)
      c.children[k].userData = rdU32(sr, d)
    let no = rdCount(sr, d, limits.maxShapeElements, 4)
    if not sr.ok(): return sr.err
    c.childOrder.setLen(no)
    for k in 0 ..< no: c.childOrder[k] = rdI32(sr, d)
    let nnodes = rdCount(sr, d, limits.maxShapeElements, 6 * sizeof(T) + 8)
    if not sr.ok(): return sr.err
    c.nodes.setLen(nnodes)
    for k in 0 ..< nnodes:
      c.nodes[k].bmin = rdVec3[T](sr, d)
      c.nodes[k].bmax = rdVec3[T](sr, d)
      c.nodes[k].leftOrFirst = rdI32(sr, d)
      c.nodes[k].count = rdI32(sr, d)
    c.localBounds = rdAabb[T](sr, d)
    if not sr.ok(): return sr.err
    for o in c.childOrder:
      if o < 0 or int(o) >= nc: return seInconsistentState
    for k, nd in c.nodes:
      if nd.count < 0: return seInconsistentState
      if nd.count > 0:
        let first = int(nd.leftOrFirst)
        if first < 0: return seInconsistentState
        if no > 0:
          if first + int(nd.count) > no: return seInconsistentState
        elif first + int(nd.count) > nc: return seInconsistentState
      else:
        # Internal node layout (collision/compound.nim): left child = k + 1, right child =
        # leftOrFirst. Both must be forward references (keeps traversal acyclic).
        # Slice 72 fix: the old check read leftOrFirst as the left child and rejected every
        # compound BVH with an internal node (>= 5 children).
        if k + 1 >= nnodes or int(nd.leftOrFirst) <= k + 1 or int(nd.leftOrFirst) >= nnodes:
          return seInconsistentState
    st.compounds[i] = c
  finishSpan(sr)

# ---------------------------------------------------------------------------
# Slice 57: subsystem chunk decoders (ROD1 / MARN / MOOR)
# ---------------------------------------------------------------------------

func rdRodVec3[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): RodVec3[T] {.inline.} =
  result.x = rdScalar[T](sr, d)
  result.y = rdScalar[T](sr, d)
  result.z = rdScalar[T](sr, d)

func rdRodQuat[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): RodQuat[T] {.inline.} =
  result.x = rdScalar[T](sr, d)
  result.y = rdScalar[T](sr, d)
  result.z = rdScalar[T](sr, d)
  result.w = rdScalar[T](sr, d)

func rdMoorVec3[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): MoorVec3[T] {.inline.} =
  result.x = rdScalar[T](sr, d)
  result.y = rdScalar[T](sr, d)
  result.z = rdScalar[T](sr, d)

func rdMarVec3[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): MarVec3[T] {.inline.} =
  result.x = rdScalar[T](sr, d)
  result.y = rdScalar[T](sr, d)
  result.z = rdScalar[T](sr, d)

proc resizeSeq[E](s: var seq[E]; n: int) {.inline.} =
  ## Resizes keeping capacity (and existing elements) so rollback loops reuse memory.
  if s.len != n: s.setLen(n)

proc decodeRods[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                             limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  const nodeBytes = 20 * sizeof(T)
  const elemBytes = 10 * sizeof(T)
  let nRods = rdCount(sr, d, limits.maxRods, 19 + 3 * sizeof(T) + 8)
  if not sr.ok(): return sr.err
  resizeSeq(st.rods, nRods)
  var totalNodes = 0'i64
  for i in 0 ..< nRods:
    let nNodes = rdNonNegI32(sr, d)
    let nElems = rdNonNegI32(sr, d)
    let closed = rdBool(sr, d)
    let radius = rdScalar[T](sr, d)
    let solveMode = rdEnum[RodSolveMode](sr, d)
    let iterations = rdI32(sr, d)
    let selfCollision = rdBool(sr, d)
    let friction = rdScalar[T](sr, d)
    let damping = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    let wantElems = if closed: nNodes else: max(0, nNodes - 1)
    if nElems != wantElems: return seInconsistentState
    totalNodes += int64(nNodes)
    if totalNodes > int64(limits.maxRodNodes): return seLimitExceeded
    if int64(nNodes) * int64(nodeBytes) + int64(nElems) * int64(elemBytes) > int64(sr.r.remaining):
      return seTruncated
    template c: untyped = st.rods[i].core
    c.nNodes = nNodes
    c.nElems = nElems
    c.closed = closed
    c.radius = radius
    c.solveMode = solveMode
    c.iterations = int(iterations)
    # Build deviation (see Note 228): a corrupted iteration count is otherwise a
    # valid stream that makes the next step() run for minutes or hours.
    if iterations < 0 or int(iterations) > limits.maxSubsystemIterations: return seLimitExceeded
    c.selfCollision = selfCollision
    c.friction = friction
    c.damping = damping
    resizeSeq(c.pos, nNodes); resizeSeq(c.vel, nNodes); resizeSeq(c.rot, nNodes)
    resizeSeq(c.angVel, nNodes); resizeSeq(c.invMass, nNodes); resizeSeq(c.invInertia, nNodes)
    resizeSeq(c.extForce, nNodes); resizeSeq(c.extTorque, nNodes)
    for k in 0 ..< nNodes:
      c.pos[k] = rdRodVec3[T](sr, d)
      c.vel[k] = rdRodVec3[T](sr, d)
      c.rot[k] = rdRodQuat[T](sr, d)
      c.angVel[k] = rdRodVec3[T](sr, d)
      c.invMass[k] = rdScalar[T](sr, d)
      c.invInertia[k] = rdRodVec3[T](sr, d)
      c.extForce[k] = rdRodVec3[T](sr, d)
      c.extTorque[k] = rdRodVec3[T](sr, d)
    resizeSeq(c.restLen, nElems); resizeSeq(c.restCurv, nElems)
    resizeSeq(c.kv, nElems); resizeSeq(c.ku, nElems)
    for e in 0 ..< nElems:
      c.restLen[e] = rdScalar[T](sr, d)
      c.restCurv[e] = rdRodVec3[T](sr, d)
      c.kv[e] = rdRodVec3[T](sr, d)
      c.ku[e] = rdRodVec3[T](sr, d)
    if not sr.ok(): return sr.err
    let nPlanes = rdCount(sr, d, limits.maxShapeElements, 5 * sizeof(T))
    if not sr.ok(): return sr.err
    resizeSeq(c.planes, nPlanes)
    for p in 0 ..< nPlanes:
      c.planes[p].normal = rdRodVec3[T](sr, d)
      c.planes[p].offset = rdScalar[T](sr, d)
      c.planes[p].friction = rdScalar[T](sr, d)
    let nAtt = rdCount(sr, d, limits.maxShapeElements, 6 + 8 + 7 * sizeof(T))
    if not sr.ok(): return sr.err
    resizeSeq(st.rods[i].attachments, nAtt)
    for a in 0 ..< nAtt:
      var att: RodAttachment[T]
      att.kind = rdEnum[RodAttachKind](sr, d)
      att.nodeIdx = rdI32(sr, d)
      att.body = rdBodyHandle(sr, d)
      att.localAnchor = rdVec3[T](sr, d)
      att.localRotOffset = rdQuat[T](sr, d)
      att.compliance = rdScalar[T](sr, d)
      att.collideAttached = rdBool(sr, d)
      if not sr.ok(): return sr.err
      if att.nodeIdx < 0 or int(att.nodeIdx) >= nNodes: return seInconsistentState
      if not snapAlive(st.slotSnap, att.body.index, att.body.gen): return seInconsistentState
      st.rods[i].attachments[a] = att
    # Derived arrays are rebuilt in applyStage.
  finishSpan(sr)

proc decodeMarine[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                               limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template sys: untyped = st.marine
  sys.env.waterY = rdScalar[T](sr, d)
  sys.env.rho = rdScalar[T](sr, d)
  sys.env.g = rdScalar[T](sr, d)
  sys.env.depth = rdScalar[T](sr, d)
  let nw = rdI32(sr, d)
  if not sr.ok(): return sr.err
  if nw < 0: return seInconsistentState
  if int(nw) > MaxWaveComps: return seLimitExceeded
  sys.env.nWaves = int(nw)
  for i in 0 ..< MaxWaveComps:
    if i < int(nw):
      sys.env.waves[i].amp = rdScalar[T](sr, d)
      sys.env.waves[i].omega = rdScalar[T](sr, d)
      sys.env.waves[i].k = rdScalar[T](sr, d)
      sys.env.waves[i].phase = rdScalar[T](sr, d)
      sys.env.waves[i].dirX = rdScalar[T](sr, d)
      sys.env.waves[i].dirZ = rdScalar[T](sr, d)
    else:
      sys.env.waves[i] = default(WaveComp[T])
  sys.time = rdScalar[T](sr, d)
  let nBodies = rdCount(sr, d, limits.maxMarineBodies, 9 + 4 + 6 + 36 * sizeof(T) + 4 + 5 * sizeof(T) + 6 + 11 * sizeof(T))
  if not sr.ok(): return sr.err
  resizeSeq(sys.bodies, nBodies)
  var totalParts = 0'i64
  for bi in 0 ..< nBodies:
    template mb: untyped = sys.bodies[bi]
    mb.body = rdBodyHandle(sr, d)
    mb.active = rdBool(sr, d)
    let nParts = rdCount(sr, d, limits.maxHullParts, 1 + 7 * sizeof(T) + 6)
    if not sr.ok(): return sr.err
    totalParts += int64(nParts)
    if totalParts > int64(limits.maxHullParts): return seLimitExceeded
    resizeSeq(mb.parts, nParts)
    for pj in 0 ..< nParts:
      template pt: untyped = mb.parts[pj]
      pt.kind = rdEnum[MarineHullKind](sr, d)
      pt.localPos = rdVec3[T](sr, d)
      pt.localRot = rdQuat[T](sr, d)
      pt.radius = rdScalar[T](sr, d)
      pt.totalVolume = rdScalar[T](sr, d)
      let nv = int(rdU16(sr, d))
      let nf = int(rdU16(sr, d))
      let ni = int(rdU16(sr, d))
      if not sr.ok(): return sr.err
      if nv > MaxHullVerts or nf > MaxHullFaces or ni > MaxFaceIndices: return seLimitExceeded
      pt.hull.nv = uint16(nv); pt.hull.nf = uint16(nf); pt.hull.ni = uint16(ni)
      # In place (Trap T2): no temporary HullMesh.
      for k in 0 ..< nv:
        pt.hull.verts[k] = rdMarVec3[T](sr, d)
      for k in nv ..< MaxHullVerts:
        pt.hull.verts[k] = default(MarVec3[T])
      for k in 0 ..< nf:
        pt.hull.faceOff[k] = rdU16(sr, d)
        pt.hull.faceLen[k] = rdU8(sr, d)
      for k in nf ..< MaxHullFaces:
        pt.hull.faceOff[k] = 0'u16
        pt.hull.faceLen[k] = 0'u8
      for k in 0 ..< ni:
        pt.hull.indices[k] = rdU16(sr, d)
      for k in ni ..< MaxFaceIndices:
        pt.hull.indices[k] = 0'u16
      if not sr.ok(): return sr.err
      for k in 0 ..< nf:
        if int(pt.hull.faceOff[k]) + int(pt.hull.faceLen[k]) > ni: return seInconsistentState
      for k in 0 ..< ni:
        if int(pt.hull.indices[k]) >= nv: return seInconsistentState
    for r in 0 ..< 6:
      for c in 0 ..< 6: mb.addedMass.m[r][c] = rdScalar[T](sr, d)
    mb.hasAddedMass = rdBool(sr, d)
    mb.useKirchhoffCoriolis = rdBool(sr, d)
    mb.useFroudeKrylov = rdBool(sr, d)
    mb.useLongWaveDiffraction = rdBool(sr, d)
    mb.morison.cdLin = rdScalar[T](sr, d)
    mb.morison.cdQuad = rdScalar[T](sr, d)
    mb.morison.cdAng = rdScalar[T](sr, d)
    mb.morison.areaRef = rdScalar[T](sr, d)
    mb.morison.lengthRef = rdScalar[T](sr, d)
    for dof in 0 ..< 6:
      let cnt = int(rdU8(sr, d))
      if not sr.ok(): return sr.err
      if cnt > MaxPronyTerms: return seLimitExceeded
      mb.pronyCounts[dof] = cnt
      for m in 0 ..< MaxPronyTerms:
        if m < cnt:
          mb.pronyTerms[dof][m].alpha = rdScalar[T](sr, d)
          mb.pronyTerms[dof][m].beta = rdScalar[T](sr, d)
          mb.pronyTerms[dof][m].c = rdScalar[T](sr, d)
          mb.pronyTerms[dof][m].s = rdScalar[T](sr, d)
        else:
          mb.pronyTerms[dof][m] = default(PronyTerm[T])
      for m in 0 ..< MaxPronyTerms:
        if m < cnt:
          mb.pronyStates[dof].zr[m] = rdScalar[T](sr, d)
          mb.pronyStates[dof].zi[m] = rdScalar[T](sr, d)
        else:
          mb.pronyStates[dof].zr[m] = T(0)
          mb.pronyStates[dof].zi[m] = T(0)
    mb.wakeTol = rdScalar[T](sr, d)
    mb.lastSubmergedVol = rdScalar[T](sr, d)
    mb.lastBuoyancyForce = rdVec3[T](sr, d)
    mb.lastHydroTorque = rdVec3[T](sr, d)
    mb.lastRadiationForce = rdVec3[T](sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, mb.body.index, mb.body.gen): return seInconsistentState
  finishSpan(sr)

proc decodeMooring[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template sys: untyped = st.mooring
  sys.env.waterY = rdScalar[T](sr, d)
  sys.env.rho = rdScalar[T](sr, d)
  sys.env.g = rdScalar[T](sr, d)
  sys.env.seabedY = rdScalar[T](sr, d)
  sys.env.seabedEnabled = rdBool(sr, d)
  sys.env.current = rdMoorVec3[T](sr, d)
  sys.time = rdScalar[T](sr, d)
  sys.useMarineEnv = rdBool(sr, d)
  sys.lastSampleTime = rdScalar[T](sr, d)
  let sub = rdU64(sr, d)
  let nLines = rdCount(sr, d, limits.maxMoorLines, 12 * sizeof(T) + 1 + 4 + 2 * sizeof(T) + 3 * sizeof(T) + 4 + 3 + sizeof(T) + 2 * (1 + 9 * sizeof(T)) + 16)
  if not sr.ok(): return sr.err
  if sub > uint64(high(int)):
    return seLimitExceeded # Trap T4 (32-bit platforms)
  sys.substepCount = int(sub)
  resizeSeq(sys.lines, nLines)
  resizeSeq(sys.endBodies, nLines)
  var totalNodes = 0'i64
  for li in 0 ..< nLines:
    template ln: untyped = sys.lines[li]
    ln.lineType.diameter = rdScalar[T](sr, d)
    ln.lineType.massPerLen = rdScalar[T](sr, d)
    ln.lineType.volumePerLen = rdScalar[T](sr, d)
    ln.lineType.ea = rdScalar[T](sr, d)
    ln.lineType.dampingBA = rdScalar[T](sr, d)
    ln.lineType.cdNormal = rdScalar[T](sr, d)
    ln.lineType.cdAxial = rdScalar[T](sr, d)
    ln.lineType.caNormal = rdScalar[T](sr, d)
    ln.lineType.caAxial = rdScalar[T](sr, d)
    ln.lineType.seabedMuAxial = rdScalar[T](sr, d)
    ln.lineType.seabedMuTransverse = rdScalar[T](sr, d)
    ln.lineType.addedMassMode = rdEnum[MoorAddedMassMode](sr, d)
    let nSeg = rdI32(sr, d)
    ln.unstretchedLength = rdScalar[T](sr, d)
    let l0 = rdScalar[T](sr, d)
    ln.origin = rdMoorVec3[T](sr, d)
    let iters = rdI32(sr, d)
    ln.active = rdBool(sr, d)
    ln.fixedA = rdBool(sr, d)
    ln.fixedB = rdBool(sr, d)
    ln.velDamping = rdScalar[T](sr, d)
    ln.endA.kind = rdEnum[MoorEndKind](sr, d)
    ln.endA.localAnchor = rdMoorVec3[T](sr, d)
    ln.endA.target = rdMoorVec3[T](sr, d)
    ln.endA.tension = rdMoorVec3[T](sr, d)
    ln.endB.kind = rdEnum[MoorEndKind](sr, d)
    ln.endB.localAnchor = rdMoorVec3[T](sr, d)
    ln.endB.target = rdMoorVec3[T](sr, d)
    ln.endB.tension = rdMoorVec3[T](sr, d)
    let hbA = rdBodyHandle(sr, d)
    let hbB = rdBodyHandle(sr, d)
    if not sr.ok(): return sr.err
    if nSeg < 1: return seInconsistentState
    if not (l0 > T(0)): return seInconsistentState
    if iters < 1: return seInconsistentState
    if int(iters) > limits.maxSubsystemIterations: return seLimitExceeded
    ln.nSegments = int(nSeg)
    ln.l0 = l0
    ln.iterations = int(iters)
    totalNodes += int64(nSeg) + 1
    if totalNodes > int64(limits.maxMoorNodes): return seLimitExceeded
    if (int64(nSeg) + 1) * int64(9 * sizeof(T)) + int64(nSeg) * int64(sizeof(T)) > int64(sr.r.remaining):
      return seTruncated
    sys.endBodies[li] = (hbA, hbB)
    if ln.endA.kind == meBody and not snapAlive(st.slotSnap, hbA.index, hbA.gen):
      return seInconsistentState
    if ln.endB.kind == meBody and not snapAlive(st.slotSnap, hbB.index, hbB.gen):
      return seInconsistentState
    let nn = int(nSeg) + 1
    resizeSeq(ln.pos, nn); resizeSeq(ln.vel, nn); resizeSeq(ln.mass, nn)
    resizeSeq(ln.extraMass, nn); resizeSeq(ln.extraVol, nn); resizeSeq(ln.extForce, nn)
    for k in 0 ..< nn:
      ln.pos[k] = rdMoorVec3[T](sr, d)
      ln.vel[k] = rdMoorVec3[T](sr, d)
      ln.mass[k] = rdScalar[T](sr, d)
      ln.extraMass[k] = rdScalar[T](sr, d)
      ln.extraVol[k] = rdScalar[T](sr, d)
      ln.extForce[k] = rdMoorVec3[T](sr, d)
    resizeSeq(ln.tensionLambda, int(nSeg))
    for e in 0 ..< int(nSeg):
      ln.tensionLambda[e] = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
  finishSpan(sr)


proc decodePropulsion[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                   limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template sys: untyped = st.propulsion
  sys = PropulsionSystem[T]()
  let nP = rdCount(sr, d, limits.maxPropellers, 8 + 6 * sizeof(T) + 1 + 3 * sizeof(T) + 4 * sizeof(T) + 4 * sizeof(T))
  if not sr.ok(): return sr.err
  resizeSeq(sys.propellers, nP)
  for i in 0 ..< nP:
    template p: untyped = sys.propellers[i]
    p.body = rdBodyHandle(sr, d)
    p.localPos = rdVec3[T](sr, d); p.axis = rdVec3[T](sr, d)
    p.diameter = rdScalar[T](sr, d); p.wP0 = rdScalar[T](sr, d)
    p.tP = rdScalar[T](sr, d); p.xPdash = rdScalar[T](sr, d)
    let kind = rdEnum[PropellerCurveKind](sr, d)
    if not sr.ok(): return sr.err
    p.curve = PropellerCurve[T](kind: kind)
    case kind
    of pcFourier4Q:
      for k in 0 .. 20:
        p.curve.fourier.aT[k] = rdScalar[T](sr, d); p.curve.fourier.bT[k] = rdScalar[T](sr, d)
        p.curve.fourier.aQ[k] = rdScalar[T](sr, d); p.curve.fourier.bQ[k] = rdScalar[T](sr, d)
    of pcQuadraticKT:
      p.curve.k0 = rdScalar[T](sr, d); p.curve.k1 = rdScalar[T](sr, d); p.curve.k2 = rdScalar[T](sr, d)
    p.shaftTau = rdScalar[T](sr, d)
    p.cmdRps = rdScalar[T](sr, d); p.rps = rdScalar[T](sr, d)
    p.lastThrust = rdScalar[T](sr, d); p.lastTorque = rdScalar[T](sr, d)
    p.lastVa = rdScalar[T](sr, d); p.lastUR = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    if not (p.diameter > T(0)): return seInconsistentState
    if not snapAlive(st.slotSnap, p.body.index, p.body.gen): return seInconsistentState
  let nR = rdCount(sr, d, limits.maxRudders, 8 + 4 + 20 * sizeof(T))
  if not sr.ok(): return sr.err
  resizeSeq(sys.rudders, nR)
  for i in 0 ..< nR:
    template r: untyped = sys.rudders[i]
    r.body = rdBodyHandle(sr, d)
    r.prop = PropellerHandle(rdI32(sr, d))
    template c: untyped = r.coeffs
    c.area = rdScalar[T](sr, d); c.fAlpha = rdScalar[T](sr, d); c.tR = rdScalar[T](sr, d)
    c.aH = rdScalar[T](sr, d); c.xHdash = rdScalar[T](sr, d); c.xRdash = rdScalar[T](sr, d)
    c.lRdash = rdScalar[T](sr, d); c.gammaMinus = rdScalar[T](sr, d); c.gammaPlus = rdScalar[T](sr, d)
    c.eps = rdScalar[T](sr, d); c.kappa = rdScalar[T](sr, d); c.etaRatio = rdScalar[T](sr, d)
    c.blendCosBeta = rdScalar[T](sr, d)
    r.maxAngle = rdScalar[T](sr, d); r.maxRate = rdScalar[T](sr, d)
    r.cmdAngle = rdScalar[T](sr, d); r.angle = rdScalar[T](sr, d)
    r.lastFN = rdScalar[T](sr, d); r.lastUR = rdScalar[T](sr, d); r.lastAlphaR = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, r.body.index, r.body.gen): return seInconsistentState
    let pi = int32(r.prop)
    if pi < -1 or pi >= int32(nP): return seInconsistentState
  let nH = rdCount(sr, d, limits.maxHullModels, 8 + 1 + 20 * sizeof(T) + 9 * sizeof(T) + 1 + 4)
  if not sr.ok(): return sr.err
  resizeSeq(sys.hulls, nH)
  for i in 0 ..< nH:
    template hm: untyped = sys.hulls[i]
    hm.body = rdBodyHandle(sr, d)
    hm.kind = rdEnum[HullModelKind](sr, d)
    template c: untyped = hm.coeffs
    c.lpp = rdScalar[T](sr, d); c.draft = rdScalar[T](sr, d); c.xG = rdScalar[T](sr, d)
    c.r0 = rdScalar[T](sr, d); c.xvv = rdScalar[T](sr, d); c.xvr = rdScalar[T](sr, d)
    c.xrr = rdScalar[T](sr, d); c.xvvvv = rdScalar[T](sr, d)
    c.yv = rdScalar[T](sr, d); c.yr = rdScalar[T](sr, d); c.yvvv = rdScalar[T](sr, d)
    c.yvvr = rdScalar[T](sr, d); c.yvrr = rdScalar[T](sr, d); c.yrrr = rdScalar[T](sr, d)
    c.nv = rdScalar[T](sr, d); c.nr = rdScalar[T](sr, d); c.nvvv = rdScalar[T](sr, d)
    c.nvvr = rdScalar[T](sr, d); c.nvrr = rdScalar[T](sr, d); c.nrrr = rdScalar[T](sr, d)
    hm.fwdAxis = rdVec3[T](sr, d); hm.upAxis = rdVec3[T](sr, d); hm.latAxis = rdVec3[T](sr, d)
    hm.hasCrossFlow = rdBool(sr, d)
    hm.crossFlowCd = rdScalar[T](sr, d)
    let ns = rdI32(sr, d)
    if not sr.ok(): return sr.err
    if ns < 0: return seInconsistentState
    hm.nStrips = int(ns)
    if not snapAlive(st.slotSnap, hm.body.index, hm.body.gen): return seInconsistentState
  finishSpan(sr)

proc decodeSteepWave[T: SomeFloat](d: openArray[byte]; s: ChunkSpan;
                                   st: var SnapshotStage[T];
                                   limits: SnapshotLimits): SnapshotError =
  var sr = SnapReader()
  sr.enterSpan(s)
  let kind = rdEnum[SteepWaveKind](sr, d)
  let dirX = rdScalar[T](sr, d)
  let dirZ = rdScalar[T](sr, d)
  let phase = rdScalar[T](sr, d)
  let height = rdScalar[T](sr, d)
  let period = rdScalar[T](sr, d)
  let wavelength = rdScalar[T](sr, d)
  let k = rdScalar[T](sr, d)
  let cOrOmega = rdScalar[T](sr, d)
  let depthOrWaterY = rdScalar[T](sr, d)
  let g = rdScalar[T](sr, d)
  let yBar = rdScalar[T](sr, d)
  let curKind = rdEnum[StokesCurrentKind](sr, d)
  let uCur = rdScalar[T](sr, d)
  if not sr.ok(): return sr.err
  if kind != swStreamFunction:
    let fe = finishSpan(sr)
    if fe != seOk: return fe
  case kind
  of swNone:
    st.steepWave = SteepWave[T](kind: swNone, dirX: T(1), dirZ: T(0), phase: T(0))
  of swStokes5:
    if height < T(0) or wavelength <= T(0) or depthOrWaterY <= T(0) or g <= T(0):
      return seInconsistentState
    var s5 = initStokes5FromLength[T](
      height = height, depth = depthOrWaterY, wavelength = wavelength,
      currentKind = curKind, uCurrent = uCur, g = g
    )
    # Preserve exact serialized period/k/c if needed; coefficients & bernoulliR are recomputed.
    s5.period = period
    s5.k = k
    s5.c = cOrOmega
    st.steepWave = SteepWave[T](
      kind: swStokes5, dirX: dirX, dirZ: dirZ, phase: phase, stokes5: s5
    )
  of swGerstner:
    if height < T(0) or wavelength <= T(0) or g <= T(0):
      return seInconsistentState
    var gw = initGerstner[T](height = height, wavelength = wavelength, waterY = depthOrWaterY, g = g)
    gw.period = period
    gw.k = k
    gw.omega = cOrOmega
    gw.yBar = yBar
    st.steepWave = SteepWave[T](
      kind: swGerstner, dirX: dirX, dirZ: dirZ, phase: phase, gerstner: gw
    )
  of swStreamFunction:
    # Slice 62: appended solution; rebuilt without re-solving (bit-exact).
    let nU = rdU32(sr, d)
    if not sr.ok(): return sr.err
    if nU < 4'u32 or uint64(nU) > uint64(max(0, limits.maxStreamFnTerms)) or nU > 4096'u32:
      return seLimitExceeded
    let n = int(nU)
    let q = rdScalar[T](sr, d)
    let rr = rdScalar[T](sr, d)
    let uS = rdScalar[T](sr, d)
    var keta = newSeq[T](n + 1)
    for m in 0 .. n: keta[m] = rdScalar[T](sr, d)
    var bb = newSeq[T](n)
    for j in 0 ..< n: bb[j] = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    let fe = finishSpan(sr)
    if fe != seOk: return fe
    if height < T(0) or wavelength <= T(0) or depthOrWaterY <= T(0) or g <= T(0) or period <= T(0) or k <= T(0):
      return seInconsistentState
    for v in [dirX, dirZ, phase, height, period, wavelength, k, cOrOmega, depthOrWaterY,
              g, yBar, uCur, q, rr, uS]:
      if v.classify in {fcNan, fcInf, fcNegInf}: return seInconsistentState
    for v in keta:
      if v.classify in {fcNan, fcInf, fcNegInf}: return seInconsistentState
    for v in bb:
      if v.classify in {fcNan, fcInf, fcNegInf}: return seInconsistentState
    if abs(k * wavelength - T(2.0 * PI)) > T(1e-3) * T(2.0 * PI):
      return seInconsistentState
    let sf = streamFnFromSolution[T](
      n = n, height = height, depth = depthOrWaterY, wavelength = wavelength,
      period = period, k = k, c = cOrOmega, ubar = yBar, q = q, bernoulliR = rr,
      uStokes = uS, g = g, keta = keta, b = bb
    )
    st.steepWave = SteepWave[T](
      kind: swStreamFunction, dirX: dirX, dirZ: dirZ, phase: phase, streamFn: sf
    )
  return seOk

# ---------------------------------------------------------------------------
# Slice 61: snapshot coverage wave 2 chunk decoders (ORBT / VEHI / FRAC)
# ---------------------------------------------------------------------------

func informationalHandleOk(h: BodyHandle): bool {.inline.} =
  ## Fracture entries/events that are not required to be alive: only the
  ## `gen != 0` sanity check applies (InvalidBodyHandle, gen 0, is allowed).
  (h.index == InvalidBodyHandle.index and h.gen == InvalidBodyHandle.gen) or h.gen != 0'u32

proc decodeOrbital[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template sys: untyped = st.orbital
  sys = initOrbitalSystem[T]()
  sys.time = rdScalar[T](sr, d)
  sys.nbodyG = rdScalar[T](sr, d); sys.nbodyEps = rdScalar[T](sr, d); sys.nbodyTheta = rdScalar[T](sr, d)
  sys.nbodyMode = rdEnum[OrbitalNBodyMode](sr, d)
  sys.nbodyUseQuadrupole = rdBool(sr, d)
  const centralBytes = 3 * sizeof(T) + 8 + 6 * sizeof(T) + 8 * sizeof(T)
  let nC = rdCount(sr, d, limits.maxOrbitalCentrals, centralBytes)
  if not sr.ok(): return sr.err
  resizeSeq(sys.centrals, nC)
  for i in 0 ..< nC:
    template c: untyped = sys.centrals[i]
    c.pos = rdVec3[T](sr, d)
    c.body = rdBodyHandle(sr, d)
    c.poleAxis = rdVec3[T](sr, d); c.omegaVec = rdVec3[T](sr, d)
    c.mu = rdScalar[T](sr, d); c.rEq = rdScalar[T](sr, d)
    c.j2 = rdScalar[T](sr, d); c.j3 = rdScalar[T](sr, d); c.j4 = rdScalar[T](sr, d)
    c.atmoRefRadius = rdScalar[T](sr, d); c.atmoRho0 = rdScalar[T](sr, d)
    c.atmoScaleHeight = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    if not (c.body.index == InvalidBodyHandle.index and c.body.gen == InvalidBodyHandle.gen) and not snapAlive(st.slotSnap, c.body.index, c.body.gen):
      return seInconsistentState
  const craftBytes = 8 + 1 + sizeof(T) + 1 + 3 * sizeof(T) + 4 * sizeof(T) + 1
  let nS = rdCount(sr, d, limits.maxSpacecraft, craftBytes)
  if not sr.ok(): return sr.err
  resizeSeq(sys.spacecraft, nS)
  for i in 0 ..< nS:
    template sc: untyped = sys.spacecraft[i]
    sc.body = rdBodyHandle(sr, d)
    sc.enableGravityGradient = rdBool(sr, d)
    sc.dragAreaCd = rdScalar[T](sr, d)
    sc.thruster.active = rdBool(sr, d)
    sc.thruster.dirLocal = rdVec3[T](sr, d)
    sc.thruster.dryMass = rdScalar[T](sr, d); sc.thruster.propellantMass = rdScalar[T](sr, d)
    sc.thruster.mdot = rdScalar[T](sr, d); sc.thruster.exhaustVel = rdScalar[T](sr, d)
    sc.thruster.scaleInertiaWithMass = rdBool(sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, sc.body.index, sc.body.gen): return seInconsistentState
  let nN = rdCount(sr, d, limits.maxNBodyBodies, 8)
  if not sr.ok(): return sr.err
  resizeSeq(sys.nbodyBodies, nN)
  for i in 0 ..< nN:
    sys.nbodyBodies[i] = rdBodyHandle(sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, sys.nbodyBodies[i].index, sys.nbodyBodies[i].gen):
      return seInconsistentState
  finishSpan(sr)

proc rdPacejka[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): PacejkaParams[T] =
  result.fz0 = rdScalar[T](sr, d); result.r0 = rdScalar[T](sr, d)
  result.pCx1 = rdScalar[T](sr, d); result.pDx1 = rdScalar[T](sr, d)
  result.pDx2 = rdScalar[T](sr, d); result.pEx1 = rdScalar[T](sr, d)
  result.pKx1 = rdScalar[T](sr, d); result.pKx2 = rdScalar[T](sr, d); result.pKx3 = rdScalar[T](sr, d)
  result.pCy1 = rdScalar[T](sr, d); result.pDy1 = rdScalar[T](sr, d)
  result.pDy2 = rdScalar[T](sr, d); result.pEy1 = rdScalar[T](sr, d)
  result.pKy1 = rdScalar[T](sr, d); result.pKy2 = rdScalar[T](sr, d); result.kYgamma = rdScalar[T](sr, d)
  result.rBx1 = rdScalar[T](sr, d); result.rBx2 = rdScalar[T](sr, d); result.cXa = rdScalar[T](sr, d)
  result.rBy1 = rdScalar[T](sr, d); result.rBy2 = rdScalar[T](sr, d)
  result.rBy3 = rdScalar[T](sr, d); result.cYk = rdScalar[T](sr, d)
  result.qBz1 = rdScalar[T](sr, d); result.qCz1 = rdScalar[T](sr, d)
  result.qDz1 = rdScalar[T](sr, d); result.qEz1 = rdScalar[T](sr, d)
  result.qBr1 = rdScalar[T](sr, d); result.qDr1 = rdScalar[T](sr, d)
  result.sigmaKappa = rdScalar[T](sr, d); result.sigmaAlpha = rdScalar[T](sr, d)
  result.vLow = rdScalar[T](sr, d); result.vDamp = rdScalar[T](sr, d)
  result.cLowX = rdScalar[T](sr, d); result.cLowY = rdScalar[T](sr, d)
  result.cRoll = rdScalar[T](sr, d)

proc decodeVehicle[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                 limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template sys: untyped = st.vehicle
  sys = initVehicleSystem[T]()
  sys.time = rdScalar[T](sr, d)
  const wheelBytes = 6 * sizeof(T) + 10 * sizeof(T) + 36 * sizeof(T) + 1 +
    1 + 8 + 6 * sizeof(T) + 13 * sizeof(T)
  let nV = rdCount(sr, d, limits.maxVehicles, 8 + 8 * sizeof(T) + 4 + 4)
  if not sr.ok(): return sr.err
  resizeSeq(sys.vehicles, nV)
  for vi in 0 ..< nV:
    template v: untyped = sys.vehicles[vi]
    v.chassis = rdBodyHandle(sr, d)
    v.wheelbase = rdScalar[T](sr, d)
    v.controls.throttle = rdScalar[T](sr, d); v.controls.brake = rdScalar[T](sr, d)
    v.controls.handbrake = rdScalar[T](sr, d); v.controls.steerAngle = rdScalar[T](sr, d)
    v.controls.maxDriveTorque = rdScalar[T](sr, d); v.controls.maxBrakeTorque = rdScalar[T](sr, d)
    v.controls.maxHandbrakeTorque = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, v.chassis.index, v.chassis.gen): return seInconsistentState
    let nW = rdCount(sr, d, limits.maxWheelsPerVehicle, wheelBytes)
    if not sr.ok(): return sr.err
    resizeSeq(v.wheels, nW)
    resizeSeq(v.states, nW)
    for wi in 0 ..< nW:
      template c: untyped = v.wheels[wi]
      template ws: untyped = v.states[wi]
      c.hardpointLocal = rdVec3[T](sr, d); c.suspDirLocal = rdVec3[T](sr, d)
      c.restLength = rdScalar[T](sr, d); c.minLength = rdScalar[T](sr, d)
      c.radius = rdScalar[T](sr, d); c.width = rdScalar[T](sr, d)
      c.inertia = rdScalar[T](sr, d); c.springK = rdScalar[T](sr, d)
      c.bumpDamp = rdScalar[T](sr, d); c.reboundDamp = rdScalar[T](sr, d)
      c.bumpStopK = rdScalar[T](sr, d); c.camberAngle = rdScalar[T](sr, d)
      c.tire = rdPacejka[T](sr, d)
      c.clampEllipse = rdBool(sr, d)
      ws.inContact = rdBool(sr, d)
      ws.groundBody = rdBodyHandle(sr, d)
      ws.contactPoint = rdVec3[T](sr, d); ws.contactNormal = rdVec3[T](sr, d)
      ws.compression = rdScalar[T](sr, d); ws.compressionVel = rdScalar[T](sr, d)
      ws.suspForce = rdScalar[T](sr, d); ws.normalLoad = rdScalar[T](sr, d)
      ws.steerAngle = rdScalar[T](sr, d); ws.omega = rdScalar[T](sr, d)
      ws.spinAngle = rdScalar[T](sr, d)
      ws.transient.u = rdScalar[T](sr, d); ws.transient.v = rdScalar[T](sr, d)
      ws.fx = rdScalar[T](sr, d); ws.fy = rdScalar[T](sr, d); ws.mz = rdScalar[T](sr, d)
      ws.sinkage = rdScalar[T](sr, d)
      ws.groundDenseIdx = -1'i32   # derived on apply (Trap T4)
      if not sr.ok(): return sr.err
      let gAlive = snapAlive(st.slotSnap, ws.groundBody.index, ws.groundBody.gen)
      if not (ws.groundBody.index == InvalidBodyHandle.index and ws.groundBody.gen == InvalidBodyHandle.gen) and not gAlive and ws.inContact:
        return seInconsistentState
    const axleBytes = 4 + 4 + sizeof(T) + 1 + 2 * sizeof(T) + 1 + 4 * sizeof(T)
    let nA = rdCount(sr, d, limits.maxAxlesPerVehicle, axleBytes)
    if not sr.ok(): return sr.err
    resizeSeq(v.axles, nA)
    for ai in 0 ..< nA:
      template a: untyped = v.axles[ai]
      let lw = rdI32(sr, d)
      let rw = rdI32(sr, d)
      a.antiRollK = rdScalar[T](sr, d)
      a.diffKind = rdEnum[DifferentialKind](sr, d)
      a.diffLockFactor = rdScalar[T](sr, d); a.torsenBias = rdScalar[T](sr, d)
      a.steerEnabled = rdBool(sr, d)
      a.ackermannFactor = rdScalar[T](sr, d); a.driveRatio = rdScalar[T](sr, d)
      a.brakeRatio = rdScalar[T](sr, d); a.handbrakeRatio = rdScalar[T](sr, d)
      if not sr.ok(): return sr.err
      if lw < 0 or int(lw) >= nW or rw < 0 or int(rw) >= nW: return seInconsistentState
      a.leftWheel = int(lw)
      a.rightWheel = int(rw)
  let nSoil = rdCount(sr, d, limits.maxSoils, 8 + 9 * sizeof(T))
  if not sr.ok(): return sr.err
  resizeSeq(sys.soils, nSoil)
  for i in 0 ..< nSoil:
    template e: untyped = sys.soils[i]
    e.body = rdBodyHandle(sr, d)
    e.soil.kc = rdScalar[T](sr, d); e.soil.kPhi = rdScalar[T](sr, d); e.soil.n = rdScalar[T](sr, d)
    e.soil.c = rdScalar[T](sr, d); e.soil.phi = rdScalar[T](sr, d); e.soil.kShear = rdScalar[T](sr, d)
    e.soil.c1 = rdScalar[T](sr, d); e.soil.c2 = rdScalar[T](sr, d); e.soil.kappaExit = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, e.body.index, e.body.gen): return seInconsistentState
  finishSpan(sr)

proc decodeFracture[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                  limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template sys: untyped = st.fracture
  sys = initBrittleFractureSystem[T]()
  sys.enabled = rdBool(sr, d)
  sys.nextSeed = rdU64(sr, d)
  sys.totalEvents = rdU64(sr, d)
  const bodyMinBytes = 8 + 4 + 4 + 1 + 3 * sizeof(T) + 4 + 1 + 2 * sizeof(T) + 3 * sizeof(T) +
    2 * sizeof(T) + 4 + 2 * sizeof(T) + 4 + sizeof(T) + 8 + 3 * sizeof(T) + sizeof(T) + 4 + 4
  let nB = rdCount(sr, d, limits.maxBrittleBodies, bodyMinBytes)
  if not sr.ok(): return sr.err
  resizeSeq(sys.bodies, nB)
  for bi in 0 ..< nB:
    template b: untyped = sys.bodies[bi]
    b.handle = rdBodyHandle(sr, d)
    let gen = rdI32(sr, d)
    let cool = rdI32(sr, d)
    b.active = rdBool(sr, d)
    template dsc: untyped = b.desc
    dsc.impulseThreshold = rdScalar[T](sr, d); dsc.fractureToughnessGc = rdScalar[T](sr, d)
    dsc.density = rdScalar[T](sr, d)
    let fragCount = rdI32(sr, d)
    dsc.seedMode = rdEnum[CfSeedMode](sr, d)
    dsc.radialPower = rdScalar[T](sr, d); dsc.radialFraction = rdScalar[T](sr, d)
    dsc.sliceNormal = rdVec3[T](sr, d)
    dsc.blastSpeed = rdScalar[T](sr, d); dsc.staticBlastSpeed = rdScalar[T](sr, d)
    let maxGen = rdI32(sr, d)
    dsc.minFragmentMass = rdScalar[T](sr, d); dsc.minFragmentVolume = rdScalar[T](sr, d)
    let coolSteps = rdI32(sr, d)
    dsc.skinInset = rdScalar[T](sr, d)
    dsc.seed = rdU64(sr, d)
    dsc.anchorPlaneNormal = rdVec3[T](sr, d)
    dsc.anchorPlaneDist = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    if gen < 0 or cool < 0 or fragCount < 0 or maxGen < 0 or coolSteps < 0:
      return seInconsistentState
    b.generation = int(gen)
    b.cooldownRemaining = int(cool)
    dsc.fragmentCount = int(fragCount)
    dsc.maxGeneration = int(maxGen)
    dsc.cooldownSteps = int(coolSteps)
    if b.active:
      if not snapAlive(st.slotSnap, b.handle.index, b.handle.gen): return seInconsistentState
    elif not informationalHandleOk(b.handle):
      return seInconsistentState
    let nVert = rdCount(sr, d, limits.maxPolyVertices, 3 * sizeof(T))
    if not sr.ok(): return sr.err
    resizeSeq(dsc.poly.vertices, nVert)
    for k in 0 ..< nVert:
      let x = rdScalar[T](sr, d); let y = rdScalar[T](sr, d); let z = rdScalar[T](sr, d)
      dsc.poly.vertices[k] = cfVec3(x, y, z)
    let nFace = rdCount(sr, d, limits.maxPolyFaces, 4)
    if not sr.ok(): return sr.err
    resizeSeq(dsc.poly.faces, nFace)
    for fi in 0 ..< nFace:
      let kRaw = rdU32(sr, d)
      if not sr.ok(): return sr.err
      if kRaw < 3'u32: return seInconsistentState
      if uint64(kRaw) > uint64(max(0, limits.maxFaceVerts)): return seLimitExceeded
      let k = int(kRaw)
      if uint64(k) * 4'u64 > uint64(sr.r.remaining()): return seTruncated
      resizeSeq(dsc.poly.faces[fi].verts, k)
      for j in 0 ..< k:
        let idx = rdI32(sr, d)
        if not sr.ok(): return sr.err
        if idx < 0 or int(idx) >= nVert: return seInconsistentState
        dsc.poly.faces[fi].verts[j] = idx
  const evMinBytes = 8 + 4 + 6 * sizeof(T) + 4 * sizeof(T) + 4
  let nEv = rdCount(sr, d, limits.maxFractureEvents, evMinBytes)
  if not sr.ok(): return sr.err
  resizeSeq(sys.lastEvents, nEv)
  for ei in 0 ..< nEv:
    template e: untyped = sys.lastEvents[ei]
    e.parentHandle = rdBodyHandle(sr, d)
    if not sr.ok(): return sr.err
    if not informationalHandleOk(e.parentHandle): return seInconsistentState
    let nCh = rdCount(sr, d, limits.maxChildHandlesPerEvent, 8)
    if not sr.ok(): return sr.err
    resizeSeq(e.childHandles, nCh)
    for j in 0 ..< nCh:
      e.childHandles[j] = rdBodyHandle(sr, d)
      if not sr.ok(): return sr.err
      if not informationalHandleOk(e.childHandles[j]): return seInconsistentState
    e.impactPoint = rdVec3[T](sr, d); e.impactNormal = rdVec3[T](sr, d)
    e.totalImpulse = rdScalar[T](sr, d); e.availableEnergy = rdScalar[T](sr, d)
    e.griffithEnergy = rdScalar[T](sr, d); e.crackArea = rdScalar[T](sr, d)
    let gen = rdI32(sr, d)
    if not sr.ok(): return sr.err
    if gen < 0: return seInconsistentState
    e.generation = int(gen)
  finishSpan(sr)


# ---------------------------------------------------------------------------
# Slice 63: subsystem chunk decoders (ARTI / EMAG / AERO)
# ---------------------------------------------------------------------------

proc rdArtLink[T: SomeFloat](sr: var SnapReader; d: openArray[byte]; limits: SnapshotLimits;
                             l: var ArtLinkDef[T]) =
  l.parent = rdI32(sr, d)
  l.jointKind = rdEnum[ArtJointKind](sr, d)
  l.axis = rdVec3[T](sr, d)
  l.xTree.E = rdMat3[T](sr, d); l.xTree.r = rdVec3[T](sr, d)
  l.mass = rdScalar[T](sr, d)
  l.com = rdVec3[T](sr, d)
  l.inertiaCom = rdMat3[T](sr, d)
  l.armature = rdScalar[T](sr, d); l.damping = rdScalar[T](sr, d)
  l.stiffness = rdScalar[T](sr, d); l.targetPos = rdScalar[T](sr, d)
  l.limit.enabled = rdBool(sr, d)
  l.limit.lower = rdScalar[T](sr, d); l.limit.upper = rdScalar[T](sr, d)
  l.limit.swingLimitY = rdScalar[T](sr, d); l.limit.swingLimitZ = rdScalar[T](sr, d)
  l.limit.twistLower = rdScalar[T](sr, d); l.limit.twistUpper = rdScalar[T](sr, d)
  l.limit.baumgarte = rdScalar[T](sr, d)
  l.hasCollider = rdBool(sr, d)
  rdShape[T](sr, d, limits, l.shape)
  l.colliderOffset = rdTransform[T](sr, d)
  l.friction = rdScalar[T](sr, d); l.restitution = rdScalar[T](sr, d)
  l.selfCollide = rdBool(sr, d)

proc expectedArtCoords[T: SomeFloat](floatingBase: bool; links: openArray[ArtLinkDef[T]]): tuple[nQ, nV: int] =
  for i in 0 ..< links.len:
    if i == 0 and floatingBase: continue
    case links[i].jointKind
    of ajFixed: discard
    of ajRevolute, ajPrismatic:
      inc result.nQ; inc result.nV
    of ajSpherical:
      result.nQ += 4; result.nV += 3

proc clearArtSeqs[T: SomeFloat](a: var Articulation[T]) =
  ## Empties every seq of the articulation while keeping capacity.
  a.links.setLen(0); a.q.setLen(0); a.dq.setLen(0); a.tau.setLen(0); a.qOffset.setLen(0); a.vOffset.setLen(0)
  a.xParent.setLen(0); a.xWorld.setLen(0); a.qWorld.setLen(0)
  a.v.setLen(0); a.c.setLen(0); a.pA.setLen(0); a.a.setLen(0); a.fExt.setLen(0); a.fImp.setLen(0); a.dV.setLen(0)
  a.IA.setLen(0); a.U1.setLen(0); a.D1.setLen(0); a.u1.setLen(0); a.U3.setLen(0); a.D3inv.setLen(0); a.u3.setLen(0)
  a.impVisited.setLen(0); a.impPath.setLen(0); a.linkInertia.setLen(0); a.qTree.setLen(0)
  a.impMu1.setLen(0); a.impMu3.setLen(0); a.impStamp.setLen(0); a.ddqBuf.setLen(0); a.rneaF.setLen(0)
  a.nQ = 0
  a.nV = 0

proc decodeArticulations[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                       limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let genCounter = rdU32(sr, d)
  let nArt = rdCount(sr, d, limits.maxArticulations, 8 + 8 + 1 + 1 + 4)
  if not sr.ok(): return sr.err
  resizeSeq(st.articulations, nArt)
  for ai in 0 ..< nArt:
    let hIdx = rdU32(sr, d)
    let hGen = rdU32(sr, d)
    let alive = rdBool(sr, d)
    let floating = rdBool(sr, d)
    let nLinks = rdCount(sr, d, limits.maxArtLinks, 40)
    if not sr.ok(): return sr.err
    if hIdx != uint32(ai): return seInconsistentState
    if alive and (hGen == 0'u32 or hGen >= genCounter): return seInconsistentState
    if alive and nLinks == 0: return seInconsistentState
    # Decode link defs into the scratch buffer (validated before any rebuild).
    resizeSeq(st.artLinkBuf, nLinks)
    for li in 0 ..< nLinks:
      rdArtLink[T](sr, d, limits, st.artLinkBuf[li])
      if not sr.ok(): return sr.err
      let p = st.artLinkBuf[li].parent
      if li == 0:
        if p != -1'i32: return seInconsistentState
      elif p < 0'i32 or p >= int32(li):
        return seInconsistentState
    let basePos = rdVec3[T](sr, d)
    let baseRot = rdQuat[T](sr, d)
    let bvAng = rdVec3[T](sr, d)
    let bvLin = rdVec3[T](sr, d)
    let nQ = rdCount(sr, d, limits.maxArtCoords, sizeof(T))
    if not sr.ok(): return sr.err
    resizeSeq(st.artQBuf, nQ)
    for k in 0 ..< nQ: st.artQBuf[k] = rdScalar[T](sr, d)
    let nV = rdCount(sr, d, limits.maxArtCoords, sizeof(T))
    if not sr.ok(): return sr.err
    resizeSeq(st.artDqBuf, nV)
    for k in 0 ..< nV: st.artDqBuf[k] = rdScalar[T](sr, d)
    let nTau = rdCount(sr, d, limits.maxArtCoords, sizeof(T))
    if not sr.ok(): return sr.err
    resizeSeq(st.artTauBuf, nTau)
    for k in 0 ..< nTau: st.artTauBuf[k] = rdScalar[T](sr, d)
    let nF = rdCount(sr, d, limits.maxArtLinks, 6 * sizeof(T))
    if not sr.ok(): return sr.err
    resizeSeq(st.artFExtBuf, nF)
    for k in 0 ..< nF:
      st.artFExtBuf[k].ang = rdVec3[T](sr, d)
      st.artFExtBuf[k].lin = rdVec3[T](sr, d)
    if not sr.ok(): return sr.err
    let (eQ, eV) = expectedArtCoords[T](floating, st.artLinkBuf)
    if nQ != eQ or nV != eV or nTau != eV or nF != nLinks: return seInconsistentState
    # Rebuild order (Note 251 section 2.1): addLink recomputes linkInertia, qTree,
    # offsets and scratch exactly as the original construction did.
    template `a`: untyped = st.articulations[ai]
    clearArtSeqs(a)
    a.floatingBase = floating
    a.basePos = basePos
    a.baseRot = baseRot
    for li in 0 ..< nLinks:
      discard a.addLink(st.artLinkBuf[li])
    a.finalizeArticulation()
    if a.q.len != nQ or a.dq.len != nV or a.tau.len != nTau or a.fExt.len != nF:
      return seInconsistentState
    for k in 0 ..< nQ: a.q[k] = st.artQBuf[k]
    for k in 0 ..< nV:
      a.dq[k] = st.artDqBuf[k]
      a.tau[k] = st.artTauBuf[k]
    for k in 0 ..< nF: a.fExt[k] = st.artFExtBuf[k]
    a.baseVel = spatialVec(bvAng, bvLin)
    a.handle = ArtHandle(index: hIdx, gen: hGen)
    a.alive = alive
    a.forwardKinematics()
    a.baseRot = baseRot   # forwardKinematics normalizes a floating base; keep the raw bits
  st.artGenCounter = genCounter
  finishSpan(sr)

func isInvalidBody(h: BodyHandle): bool {.inline.} =
  h.index == InvalidBodyHandle.index and h.gen == InvalidBodyHandle.gen

proc decodeEm[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                            limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template `sys`: untyped = st.em
  sys.cfg.globalDipoleSoftening = rdScalar[T](sr, d)
  sys.cfg.enableDipoleDipole = rdBool(sr, d)
  sys.cfg.enableCoilReactions = rdBool(sr, d)
  sys.cfg.wakeAccelThreshold = rdScalar[T](sr, d)
  sys.cfg.wakeAngAccelThreshold = rdScalar[T](sr, d)
  sys.cfg.speedOfLight = rdScalar[T](sr, d)
  sys.uniformB = rdVec3[T](sr, d)
  sys.uniformE = rdVec3[T](sr, d)
  if not sr.ok(): return sr.err
  let nDip = rdCount(sr, d, limits.maxEmItemsPerKind, 8 + 4 * sizeof(T) + 1)
  if not sr.ok(): return sr.err
  resizeSeq(sys.dipoles, nDip)
  for i in 0 ..< nDip:
    sys.dipoles[i].body = rdBodyHandle(sr, d)
    sys.dipoles[i].momentLocal = rdVec3[T](sr, d)
    sys.dipoles[i].softening = rdScalar[T](sr, d)
    sys.dipoles[i].active = rdBool(sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, sys.dipoles[i].body.index, sys.dipoles[i].body.gen): return seInconsistentState
  let nCond = rdCount(sr, d, limits.maxEmItemsPerKind, 8 + 2 * sizeof(T) + 1)
  if not sr.ok(): return sr.err
  resizeSeq(sys.conductors, nCond)
  for i in 0 ..< nCond:
    sys.conductors[i].body = rdBodyHandle(sr, d)
    sys.conductors[i].sigma = rdScalar[T](sr, d)
    sys.conductors[i].radius = rdScalar[T](sr, d)
    sys.conductors[i].active = rdBool(sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, sys.conductors[i].body.index, sys.conductors[i].body.gen): return seInconsistentState
  let nSheet = rdCount(sr, d, limits.maxEmItemsPerKind, 8 + 8 * sizeof(T) + 1)
  if not sr.ok(): return sr.err
  resizeSeq(sys.sheets, nSheet)
  for i in 0 ..< nSheet:
    sys.sheets[i].body = rdBodyHandle(sr, d)
    sys.sheets[i].localPoint = rdVec3[T](sr, d)
    sys.sheets[i].localNormal = rdVec3[T](sr, d)
    sys.sheets[i].v0 = rdScalar[T](sr, d)
    sys.sheets[i].softening = rdScalar[T](sr, d)
    sys.sheets[i].active = rdBool(sr, d)
    if not sr.ok(): return sr.err
    if not snapAlive(st.slotSnap, sys.sheets[i].body.index, sys.sheets[i].body.gen): return seInconsistentState
  let nLoop = rdCount(sr, d, limits.maxEmItemsPerKind, 8 + 8 * sizeof(T) + 1)
  if not sr.ok(): return sr.err
  resizeSeq(sys.loops, nLoop)
  for i in 0 ..< nLoop:
    sys.loops[i].body = rdBodyHandle(sr, d)
    sys.loops[i].localCenter = rdVec3[T](sr, d)
    sys.loops[i].localAxis = rdVec3[T](sr, d)
    sys.loops[i].radius = rdScalar[T](sr, d)
    sys.loops[i].current = rdScalar[T](sr, d)
    sys.loops[i].active = rdBool(sr, d)
    if not sr.ok(): return sr.err
    let b = sys.loops[i].body
    if not isInvalidBody(b) and not snapAlive(st.slotSnap, b.index, b.gen): return seInconsistentState
  let nSeg = rdCount(sr, d, limits.maxEmItemsPerKind, 8 + 8 * sizeof(T) + 1)
  if not sr.ok(): return sr.err
  resizeSeq(sys.segments, nSeg)
  for i in 0 ..< nSeg:
    sys.segments[i].body = rdBodyHandle(sr, d)
    sys.segments[i].localP0 = rdVec3[T](sr, d)
    sys.segments[i].localP1 = rdVec3[T](sr, d)
    sys.segments[i].current = rdScalar[T](sr, d)
    sys.segments[i].coreRadius = rdScalar[T](sr, d)
    sys.segments[i].active = rdBool(sr, d)
    if not sr.ok(): return sr.err
    let b = sys.segments[i].body
    if not isInvalidBody(b) and not snapAlive(st.slotSnap, b.index, b.gen): return seInconsistentState
  let nPart = rdCount(sr, d, limits.maxEmParticles, 7 * sizeof(T) + 2)
  if not sr.ok(): return sr.err
  resizeSeq(sys.particles, nPart)
  for i in 0 ..< nPart:
    sys.particles[i].pos = rdVec3[T](sr, d)
    sys.particles[i].vel = rdVec3[T](sr, d)
    sys.particles[i].qOverM = rdScalar[T](sr, d)
    sys.particles[i].pusher = rdEnum[EmPusherKind](sr, d)
    sys.particles[i].active = rdBool(sr, d)
  if not sr.ok(): return sr.err
  finishSpan(sr)

proc rdPolar[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): AirfoilPolar[T] =
  result.clAlpha = rdScalar[T](sr, d); result.alphaZero = rdScalar[T](sr, d)
  result.alphaStall = rdScalar[T](sr, d); result.cd0 = rdScalar[T](sr, d)
  result.cm0 = rdScalar[T](sr, d); result.aspectRatio = rdScalar[T](sr, d)
  result.oswaldE = rdScalar[T](sr, d)

proc decodeAero[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  template `sys`: untyped = st.aero
  sys.rhoMode = rdEnum[AeroRhoMode](sr, d)
  sys.rho = rdScalar[T](sr, d)
  sys.groundY = rdScalar[T](sr, d)
  sys.time = rdScalar[T](sr, d)
  let windId = rdU32(sr, d)
  let anon = rdBool(sr, d)
  if not sr.ok(): return sr.err
  if anon and windId != 0'u32: return seInconsistentState
  let nAtt = rdCount(sr, d, limits.maxAeroAttachments, 60)
  if not sr.ok(): return sr.err
  resizeSeq(sys.attachments, nAtt)
  for i in 0 ..< nAtt:
    template `a`: untyped = sys.attachments[i]
    a.kind = rdEnum[AeroKind](sr, d)
    a.body = rdBodyHandle(sr, d)
    a.active = rdBool(sr, d)
    a.span = rdScalar[T](sr, d); a.chord = rdScalar[T](sr, d); a.incidence = rdScalar[T](sr, d)
    a.dihedral = rdScalar[T](sr, d); a.controlDeflection = rdScalar[T](sr, d)
    let nStrips = rdU32(sr, d)
    if sr.ok() and uint64(nStrips) > uint64(max(0, limits.maxWagnerStrips)): return seLimitExceeded
    a.polar = rdPolar[T](sr, d)
    a.tailArm = rdScalar[T](sr, d); a.tailArea = rdScalar[T](sr, d)
    a.tailIncidence = rdScalar[T](sr, d); a.tailSlope = rdScalar[T](sr, d)
    a.wagner = rdBool(sr, d); a.groundEffect = rdBool(sr, d)
    let nWag = rdCount(sr, d, limits.maxWagnerStrips, sizeof(T))
    if not sr.ok(): return sr.err
    a.nStrips = int(nStrips)
    if not (nWag == 0 or nWag == int(nStrips)): return seInconsistentState
    if a.wagner and nWag != int(nStrips): return seInconsistentState
    resizeSeq(a.wagY1, nWag)
    resizeSeq(a.wagY2, nWag)
    for k in 0 ..< nWag: a.wagY1[k] = rdScalar[T](sr, d)
    for k in 0 ..< nWag: a.wagY2[k] = rdScalar[T](sr, d)
    let nb = rdI32(sr, d)
    a.rotor.radius = rdScalar[T](sr, d); a.rotor.rHub = rdScalar[T](sr, d); a.rotor.chord = rdScalar[T](sr, d)
    a.rotor.theta0 = rdScalar[T](sr, d); a.rotor.twist = rdScalar[T](sr, d)
    a.rotor.polar = rdPolar[T](sr, d)
    let nRad = rdI32(sr, d)
    let nAz = rdI32(sr, d)
    a.omega = rdScalar[T](sr, d)
    a.hubOffset = rdVec3[T](sr, d); a.shaftAxis = rdVec3[T](sr, d)
    a.lastVi = rdScalar[T](sr, d); a.lastThrust = rdScalar[T](sr, d); a.lastTorque = rdScalar[T](sr, d)
    a.radius = rdScalar[T](sr, d)
    a.magnus = rdBool(sr, d)
    if not sr.ok(): return sr.err
    if nb < 0 or nRad < 0 or nAz < 0: return seInconsistentState
    if a.kind == akRotor and (nRad < 1 or nAz < 1): return seInconsistentState
    if uint64(nRad) * uint64(nAz) > uint64(max(0, limits.maxRotorGrid)): return seLimitExceeded
    a.rotor.numBlades = int(nb)
    a.rotor.nRadial = int(nRad)
    a.rotor.nAzimuth = int(nAz)
    if not snapAlive(st.slotSnap, a.body.index, a.body.gen): return seInconsistentState
  sys.windId = windId
  sys.wind = nil
  sys.windCtx = nil
  st.aeroWindId = windId
  st.aeroWindAnonymous = anon
  # Scratch is derived: resized to nAtt and reset.
  resizeSeq(sys.scratchDenseIdx, nAtt)
  resizeSeq(sys.scratchForce, nAtt)
  resizeSeq(sys.scratchTorque, nAtt)
  resizeSeq(sys.scratchRot, nAtt)
  for i in 0 ..< nAtt:
    sys.scratchDenseIdx[i] = -1'i32
    sys.scratchForce[i] = zeroVec3[T]()
    sys.scratchTorque[i] = zeroVec3[T]()
    sys.scratchRot[i] = identityQuat[T]()
  finishSpan(sr)

# ---------------------------------------------------------------------------
# Slice 65: MPMS / GRAN decoders (staged; the target world is never touched)
# ---------------------------------------------------------------------------

proc rdMpmVec3[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): MpmVec3[T] {.inline.} =
  result.x = rdScalar[T](sr, d)
  result.y = rdScalar[T](sr, d)
  result.z = rdScalar[T](sr, d)

proc rdMpmMat3[T: SomeFloat](sr: var SnapReader; d: openArray[byte]): MpmMat3[T] {.inline.} =
  result.c0 = rdMpmVec3[T](sr, d)
  result.c1 = rdMpmVec3[T](sr, d)
  result.c2 = rdMpmVec3[T](sr, d)

proc decodeMpm[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                             limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let nSys = rdCount(sr, d, limits.maxMpmSystems, 4)
  if not sr.ok(): return sr.err
  if nSys == 0: return seInconsistentState
  var staged = newSeq[MlsMpmSystem[T]](0)
  var totalParticles = 0
  for si in 0 ..< nSys:
    var cfg: MpmConfig[T]
    cfg.nx = rdI32(sr, d); cfg.ny = rdI32(sr, d); cfg.nz = rdI32(sr, d)
    cfg.origin = rdMpmVec3[T](sr, d)
    cfg.h = rdScalar[T](sr, d)
    cfg.gravity = rdMpmVec3[T](sr, d)
    cfg.cflFactor = rdScalar[T](sr, d); cfg.minSubstepDt = rdScalar[T](sr, d)
    cfg.maxSubsteps = rdI32(sr, d)
    cfg.wallFriction = rdScalar[T](sr, d); cfg.wallRestitution = rdScalar[T](sr, d)
    cfg.boundaryPad = rdI32(sr, d); cfg.couplingSweeps = rdI32(sr, d)
    cfg.collisionMask = rdU32(sr, d)
    if not sr.ok(): return sr.err
    if cfg.nx < 1 or cfg.ny < 1 or cfg.nz < 1: return seInconsistentState
    if uint64(cfg.nx) * uint64(cfg.ny) * uint64(cfg.nz) > uint64(max(0, limits.maxMpmGridNodes)):
      return seLimitExceeded
    if not (cfg.h > T(0)): return seInconsistentState
    let nMat = rdCount(sr, d, limits.maxMpmMaterials, 1 + 7 * sizeof(T))
    if not sr.ok(): return sr.err
    var mats = newSeq[MpmMaterial[T]](nMat)
    for k in 0 ..< nMat:
      mats[k].kind = rdEnum[MpmMaterialKind](sr, d)
      mats[k].mu0 = rdScalar[T](sr, d); mats[k].lam0 = rdScalar[T](sr, d)
      mats[k].thetaC = rdScalar[T](sr, d); mats[k].thetaS = rdScalar[T](sr, d)
      mats[k].xi = rdScalar[T](sr, d); mats[k].alphaDP = rdScalar[T](sr, d)
      mats[k].sigmaY = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    let remainingBudget = max(0, limits.maxMpmParticles - totalParticles)
    let nP = rdCount(sr, d, remainingBudget, 27 * sizeof(T) + 4)
    if not sr.ok(): return sr.err
    totalParticles += nP
    var parts = newSeq[MpmParticle[T]](nP)
    for k in 0 ..< nP:
      parts[k].pos = rdMpmVec3[T](sr, d)
      parts[k].vel = rdMpmVec3[T](sr, d)
      parts[k].C = rdMpmMat3[T](sr, d)
      parts[k].F = rdMpmMat3[T](sr, d)
      parts[k].mass = rdScalar[T](sr, d)
      parts[k].vol0 = rdScalar[T](sr, d)
      parts[k].Jp = rdScalar[T](sr, d)
      parts[k].matIdx = rdI32(sr, d)
      if not sr.ok(): return sr.err
      if parts[k].matIdx < 0 or int(parts[k].matIdx) >= nMat: return seInconsistentState
      if not (parts[k].mass > T(0)) or not (parts[k].vol0 > T(0)): return seInconsistentState
    let tauCount = rdCount(sr, d, nP, 9 * sizeof(T))
    if not sr.ok(): return sr.err
    if tauCount != 0 and tauCount != nP: return seInconsistentState
    var taus = newSeq[MpmMat3[T]](nP)
    for k in 0 ..< tauCount:
      taus[k] = rdMpmMat3[T](sr, d)
    when defined(nphyS65SkipTau):
      # Test-only planted control (S65-4): drop the cached tau and force a re-projection.
      for k in 0 ..< nP: taus[k] = zeroMpmMat3[T]()
    let tauDirty = rdBool(sr, d)
    let stepStamp = rdU32(sr, d)
    if not sr.ok(): return sr.err
    if tauCount == 0 and nP > 0 and not tauDirty:
      # Without cached tau and without a pending recompute, P2G would read stale tau.
      return seInconsistentState
    # Build: initMlsMpmSystem recomputes invH and sizes grid and nodeStamp.
    var sys = initMlsMpmSystem[T](cfg)
    sys.core.materials = mats
    sys.core.particles = parts
    sys.core.particleTau = taus
    sys.core.tauDirty = tauDirty
    when defined(nphyS65SkipTau):
      if nP > 0: sys.core.tauDirty = true
    sys.core.stepStamp = stepStamp
    when not defined(nphyS65NoStampReset):
      sys.core.resetGridStamps()
    if sys.core.nodeStamp.len != int(cfg.nx) * int(cfg.ny) * int(cfg.nz): return seInconsistentState
    staged.add(sys)
  st.mpmSystems = staged
  finishSpan(sr)

proc decodeGranular[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                  limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let nSys = rdCount(sr, d, limits.maxGranularSystems, 4)
  if not sr.ok(): return sr.err
  if nSys == 0: return seInconsistentState
  let bodyCount = st.arenaStates.len
  var staged = newSeq[GranularSystem[T]](0)
  var totalGrains = 0
  var totalHist = 0
  for si in 0 ..< nSys:
    var cfg: GranularConfig[T]
    cfg.stiffnessScale = rdScalar[T](sr, d)
    let spc = rdI32(sr, d)
    cfg.vRef = rdScalar[T](sr, d)
    cfg.skin = rdScalar[T](sr, d)
    cfg.gravity = rdVec3[T](sr, d)
    cfg.useWorldGravity = rdBool(sr, d)
    cfg.collideWithBodies = rdBool(sr, d)
    cfg.collisionMask = rdU32(sr, d)
    if not sr.ok(): return sr.err
    cfg.stepsPerContact = int(spc)
    # Same predicates as initGranularSystem (which raises ValueError otherwise).
    if not (cfg.stiffnessScale > T(0)) or spc < 1 or not (cfg.vRef > T(0)): return seInconsistentState
    var sys = initGranularSystem[T](cfg)
    let nMat = rdCount(sr, d, limits.maxGranularMaterials, 7 * sizeof(T))
    if not sr.ok(): return sr.err
    for k in 0 ..< nMat:
      var m: GranularMaterial[T]
      m.youngs = rdScalar[T](sr, d); m.poisson = rdScalar[T](sr, d); m.density = rdScalar[T](sr, d)
      m.restitution = rdScalar[T](sr, d); m.friction = rdScalar[T](sr, d)
      m.rollingFriction = rdScalar[T](sr, d); m.rollingStiffness = rdScalar[T](sr, d)
      if not sr.ok(): return sr.err
      # Same predicates as addGranularMaterial.
      if not (m.youngs > T(0)): return seInconsistentState
      if not (m.poisson > T(-1) and m.poisson < T(0.5)): return seInconsistentState
      if not (m.density > T(0)): return seInconsistentState
      if not (m.restitution > T(0) and m.restitution <= T(1)): return seInconsistentState
      if not (m.friction >= T(0)): return seInconsistentState
      if not (m.rollingFriction >= T(0)): return seInconsistentState
      discard sys.addGranularMaterial(m)
    let nPlanes = rdCount(sr, d, limits.maxGranularPlanes, 7 * sizeof(T))
    if not sr.ok(): return sr.err
    sys.planes.setLen(nPlanes)
    for k in 0 ..< nPlanes:
      # Assigned directly: addGranularPlane re-normalizes, which is not bit-exact.
      sys.planes[k].point = rdVec3[T](sr, d)
      sys.planes[k].normal = rdVec3[T](sr, d)
      sys.planes[k].friction = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    let grainBudget = max(0, limits.maxGrains - totalGrains)
    let n = rdCount(sr, d, grainBudget, 15 * sizeof(T) + 4)
    if not sr.ok(): return sr.err
    totalGrains += n
    sys.pos.setLen(n); sys.vel.setLen(n); sys.omega.setLen(n); sys.refPos.setLen(n)
    sys.radius.setLen(n); sys.mass.setLen(n); sys.inertia.setLen(n); sys.matIdx.setLen(n)
    sys.force.setLen(n); sys.torque.setLen(n)
    var rMax = T(0)
    for i in 0 ..< n:
      sys.pos[i] = rdVec3[T](sr, d)
      sys.vel[i] = rdVec3[T](sr, d)
      sys.omega[i] = rdVec3[T](sr, d)
      sys.refPos[i] = rdVec3[T](sr, d)
      sys.radius[i] = rdScalar[T](sr, d)
      sys.mass[i] = rdScalar[T](sr, d)
      sys.inertia[i] = rdScalar[T](sr, d)
      sys.matIdx[i] = rdI32(sr, d)
      sys.force[i] = zeroVec3[T](); sys.torque[i] = zeroVec3[T]()
      if not sr.ok(): return sr.err
      if not (sys.radius[i] > T(0)) or not (sys.mass[i] > T(0)) or not (sys.inertia[i] > T(0)):
        return seInconsistentState
      if sys.matIdx[i] < 0 or int(sys.matIdx[i]) >= nMat: return seInconsistentState
      rMax = max(rMax, sys.radius[i])
    sys.rMax = rMax
    let histBudget = max(0, limits.maxGranularHistory - totalHist)
    let nH = rdCount(sr, d, histBudget, 8 + 6 * sizeof(T))
    if not sr.ok(): return sr.err
    totalHist += nH
    sys.hKey.setLen(nH); sys.hSpring.setLen(nH); sys.hRoll.setLen(nH)
    var prevKey = 0'i64
    for k in 0 ..< nH:
      let key = cast[int64](rdU64(sr, d))
      sys.hKey[k] = key
      sys.hSpring[k] = rdVec3[T](sr, d)
      sys.hRoll[k] = rdVec3[T](sr, d)
      if not sr.ok(): return sr.err
      if k > 0 and key <= prevKey: return seInconsistentState
      prevKey = key
      let a = int(key shr 32)
      let b = int(key and 0xFFFF_FFFF'i64) - 0x8000_0000
      if a < 0 or a >= n: return seInconsistentState
      if b >= 0:
        if not (a < b and b < n): return seInconsistentState
      else:
        let wall = -1 - b
        if wall >= nPlanes + bodyCount: return seInconsistentState
    var stats: GranularStats[T]
    let cC = rdU64(sr, d)
    let cW = rdU64(sr, d)
    let cR = rdU64(sr, d)
    let cS = rdU64(sr, d)
    stats.maxOverlapRatio = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err
    if cC > uint64(high(int)) or cW > uint64(high(int)) or cR > uint64(high(int)) or cS > uint64(high(int)):
      return seInconsistentState
    stats.contacts = int(cC); stats.wallContacts = int(cW)
    stats.neighborRebuilds = int(cR); stats.demSteps = int(cS)
    # Rebuild the Verlet list from the serialized refPos (recipe B), then restore stats.
    if n > 0:
      # rebuildNeighbors rebuilds the list from `pos` and then overwrites refPos with pos,
      # so rebuild with pos := serialized refPos and restore both arrays afterwards.
      let savedPos = sys.pos
      let savedRef = sys.refPos
      # The Verlet rebuild hashes refPos / cellSize into int cell coordinates; a
      # corrupted (finite but huge) refPos or a degenerate cell size would raise
      # OverflowDefect inside the spatial hash. Reject such streams instead.
      let skin = if sys.cfg.skin > T(0): sys.cfg.skin else: T(0.3) * rMax
      let cell = T(2) * rMax + skin
      if not (cell > T(0)) or cell.classify in {fcNan, fcInf}: return seInconsistentState
      for i in 0 ..< n:
        for c in [savedRef[i].x, savedRef[i].y, savedRef[i].z]:
          let q = c / cell
          if not (abs(q) < T(1e9)): return seInconsistentState
      sys.pos = savedRef
      sys.rebuildNeighbors()
      sys.pos = savedPos
      sys.refPos = savedRef
    sys.stats = stats
    sys.dtDirty = true
    staged.add(sys)
  st.granularSystems = staged
  finishSpan(sr)

proc decodeVariableMass[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                      limits: SnapshotLimits): SnapshotError =
  ## VMAS (Slice 72). Staged; body handles must be alive in the staged arena and the
  ## referenced compound must back that body. Geometry counts are checked at apply time.
  template fin(x: untyped): bool = (x == x and x - x == x - x)
  var sr: SnapReader
  sr.enterSpan(s)
  let n = rdCount(sr, d, limits.maxVmVehicles, 8)
  if not sr.ok(): return sr.err
  if n == 0: return seInconsistentState
  var sys = initVariableMassSystem[T]()
  var geoms = newSeq[VmGeomStage[T]](0)
  var maxTanks = 0
  for vi in 0 ..< n:
    var v: VmVehicle[T]
    v.alive = rdBool(sr, d)
    v.body = rdBodyHandle(sr, d)
    v.compound = rdI32(sr, d)
    v.dryMass = rdScalar[T](sr, d); v.dryCom = rdVec3[T](sr, d); v.dryInertia = rdVec3[T](sr, d)
    v.bodyMass = rdScalar[T](sr, d); v.bodyInertia = rdVec3[T](sr, d)
    v.comShift = rdVec3[T](sr, d)
    v.ledgerMass = rdScalar[T](sr, d); v.ledgerLin = rdVec3[T](sr, d)
    v.ledgerAng = rdVec3[T](sr, d); v.feedAng = rdVec3[T](sr, d)
    v.prevVmeas = rdVec3[T](sr, d); v.hasPrev = rdBool(sr, d); v.prevV1 = rdVec3[T](sr, d)
    v.lastAngImpulse = rdVec3[T](sr, d); v.lastJetDamping = rdVec3[T](sr, d); v.lastMomentumFix = rdVec3[T](sr, d)
    v.substeps = rdU64(sr, d)
    if not sr.ok(): return sr.err
    if not (v.dryMass > T(0)) or not (v.bodyMass > T(0)) or not fin(v.dryMass) or not fin(v.bodyMass):
      return seInconsistentState
    if not (v.bodyInertia.x > T(0) and v.bodyInertia.y > T(0) and v.bodyInertia.z > T(0)):
      return seInconsistentState
    if v.alive:
      if not snapAlive(st.slotSnap, v.body.index, v.body.gen): return seInconsistentState
      let di = int(st.slotSnap.slots[int(v.body.index)].denseIdx)
      if di < 0 or di >= st.arenaSims.len: return seInconsistentState
      if st.arenaSims[di].colliderKind != ckCompound or st.arenaSims[di].staticColliderIdx != v.compound:
        return seInconsistentState
    let nT = rdCount(sr, d, limits.maxVmTanks, 4 * sizeof(T))
    if not sr.ok(): return sr.err
    for k in 0 ..< nT:
      var t: VmTank[T]
      t.desc.centerBody = rdVec3[T](sr, d); t.desc.axis = int(rdI32(sr, d)); t.desc.axisSign = rdScalar[T](sr, d)
      t.desc.radius = rdScalar[T](sr, d); t.desc.height = rdScalar[T](sr, d); t.desc.density = rdScalar[T](sr, d)
      t.desc.propMass = rdScalar[T](sr, d); t.desc.slosh = rdBool(sr, d); t.desc.kinViscosity = rdScalar[T](sr, d)
      t.center = rdVec3[T](sr, d); t.prop = rdScalar[T](sr, d); t.bobMass = rdScalar[T](sr, d)
      t.bobPos = rdVec3[T](sr, d); t.bobVel = rdVec3[T](sr, d)
      t.m1 = rdScalar[T](sr, d); t.L1 = rdScalar[T](sr, d); t.H1 = rdScalar[T](sr, d); t.H0 = rdScalar[T](sr, d)
      t.gamma = rdScalar[T](sr, d); t.omega1 = rdScalar[T](sr, d); t.sloshActive = rdBool(sr, d)
      t.lastReaction = rdVec3[T](sr, d)
      if not sr.ok(): return sr.err
      if t.desc.axis < 0 or t.desc.axis > 2: return seInconsistentState
      if not (t.desc.axisSign == T(1) or t.desc.axisSign == T(-1)): return seInconsistentState
      if not (t.desc.radius > T(0) and t.desc.height > T(0) and t.desc.density > T(0)): return seInconsistentState
      if not (t.prop >= T(0)) or not (t.bobMass >= T(0)) or t.bobMass > t.prop: return seInconsistentState
      v.tanks.add t
    let nE = rdCount(sr, d, limits.maxVmTanks, 4 * sizeof(T))
    if not sr.ok(): return sr.err
    for k in 0 ..< nE:
      var e: VmEngine[T]
      e.desc.tank = int(rdI32(sr, d)); e.desc.nozzleBody = rdVec3[T](sr, d); e.desc.axisBody = rdVec3[T](sr, d)
      e.desc.mdotMax = rdScalar[T](sr, d); e.desc.exhaustVel = rdScalar[T](sr, d)
      e.desc.gimbalMax = rdScalar[T](sr, d); e.desc.gimbalRateMax = rdScalar[T](sr, d)
      e.nozzle = rdVec3[T](sr, d); e.axis = rdVec3[T](sr, d); e.a1 = rdVec3[T](sr, d); e.a2 = rdVec3[T](sr, d)
      e.throttle = rdScalar[T](sr, d); e.hoverAccel = rdScalar[T](sr, d)
      e.pitch = rdScalar[T](sr, d); e.yaw = rdScalar[T](sr, d); e.cmdPitch = rdScalar[T](sr, d); e.cmdYaw = rdScalar[T](sr, d)
      e.lastDir = rdVec3[T](sr, d); e.lastDm = rdScalar[T](sr, d); e.lastDv = rdScalar[T](sr, d)
      if not sr.ok(): return sr.err
      if e.desc.tank < 0 or e.desc.tank >= nT: return seInconsistentState
      if not (e.desc.mdotMax > T(0) and e.desc.exhaustVel > T(0)): return seInconsistentState
      if not (e.throttle >= T(0) and e.throttle <= T(1)) or not (e.hoverAccel >= T(0)): return seInconsistentState
      v.engines.add e
    var g: VmGeomStage[T]
    let nC = rdCount(sr, d, limits.maxShapeElements, 9 * sizeof(T))
    if not sr.ok(): return sr.err
    g.childPos.setLen(nC); g.childAabb.setLen(nC)
    for k in 0 ..< nC:
      g.childPos[k] = rdVec3[T](sr, d); g.childAabb[k] = rdAabb[T](sr, d)
    let nN = rdCount(sr, d, limits.maxShapeElements, 6 * sizeof(T))
    if not sr.ok(): return sr.err
    g.nodeMin.setLen(nN); g.nodeMax.setLen(nN)
    for k in 0 ..< nN:
      g.nodeMin[k] = rdVec3[T](sr, d); g.nodeMax[k] = rdVec3[T](sr, d)
    g.bounds = rdAabb[T](sr, d)
    if not sr.ok(): return sr.err
    if v.alive:
      inc sys.activeCount
      if nC == 0: return seInconsistentState
    maxTanks = max(maxTanks, 2 * nT + 1)
    sys.vehicles.add v
    geoms.add g
  sys.parts = newSeqOfCap[VmPart[T]](maxTanks)
  st.variableMass = sys
  st.vmGeom = geoms
  finishSpan(sr)

include ./snapshot_tendon
include ./snapshot_hydro
include ./snapshot_thermal
include ./snapshot_cfd_dem
include ./snapshot_drivetrain
include ./snapshot_vehicle_aero
include ./snapshot_tracked
include ./snapshot_hydraulic
include ./snapshot_flex

proc decodeSnapshot[T: SomeFloat](d: openArray[byte]; limits: SnapshotLimits;
                                  st: var SnapshotStage[T]): SnapshotError =
  ## Full validation into staging buffers. Does not touch any world.
  var h: HeaderInfo
  let he = parseHeader(d, limits, sizeof(T), h)
  if he != seOk: return he
  var spans: array[NumChunkRanks, ChunkSpan]
  let we = walkChunks(d, h, spans)
  if we != seOk: return we
  st.hasStatic = (h.flags and 1'u8) != 0'u8
  st.partial = (h.flags and 2'u8) != 0'u8
  st.version = h.version
  st.subsystems = h.subsystems
  var e = decodeWcfg[T](d, spans[0], st)
  if e != seOk: return e
  # Static geometry first so AREN range checks can see it.
  if spans[6].present:
    e = decodeMesh[T](d, spans[6], st, limits)
  else:
    st.meshes.setLen(0)
  if e != seOk: return e
  if spans[7].present:
    e = decodeHfld[T](d, spans[7], st, limits)
  else:
    st.heightFields.setLen(0)
  if e != seOk: return e
  if spans[8].present:
    e = decodeComp[T](d, spans[8], st, limits)
  else:
    st.compounds.setLen(0)
  if e != seOk: return e
  e = decodeAren[T](d, spans[1], st, limits, st.hasStatic)
  if e != seOk: return e
  e = decodeSlep[T](d, spans[2], st, limits)
  if e != seOk: return e
  e = decodeCach[T](d, spans[3], st, limits)
  if e != seOk: return e
  e = decodeJnt1[T](d, spans[4], st, limits)
  if e != seOk: return e
  e = decodePevt[T](d, spans[5], st, limits)
  if e != seOk: return e
  # Slice 57 subsystem chunks. AREN (slot table) is decoded, so snapAlive works.
  if spans[9].present:
    e = decodeRods[T](d, spans[9], st, limits)
    if e != seOk: return e
  else:
    st.rods.setLen(0)
  if spans[10].present:
    e = decodeMarine[T](d, spans[10], st, limits)
    if e != seOk: return e
  if spans[11].present:
    e = decodeMooring[T](d, spans[11], st, limits)
    if e != seOk: return e
  if spans[12].present:
    e = decodePropulsion[T](d, spans[12], st, limits)
    if e != seOk: return e
  else:
    st.propulsion = PropulsionSystem[T]()
  if spans[13].present:
    e = decodeSteepWave[T](d, spans[13], st, limits)
    if e != seOk: return e
  else:
    st.steepWave = SteepWave[T](kind: swNone, dirX: T(1), dirZ: T(0), phase: T(0))
  if spans[14].present:
    e = decodeOrbital[T](d, spans[14], st, limits)
    if e != seOk: return e
  else:
    st.orbital = initOrbitalSystem[T]()
  if spans[15].present:
    e = decodeVehicle[T](d, spans[15], st, limits)
    if e != seOk: return e
  else:
    st.vehicle = initVehicleSystem[T]()
  if spans[16].present:
    e = decodeFracture[T](d, spans[16], st, limits)
    if e != seOk: return e
  else:
    st.fracture = initBrittleFractureSystem[T]()
  # Slice 63 wave 3
  if spans[17].present:
    e = decodeArticulations[T](d, spans[17], st, limits)
    if e != seOk: return e
  else:
    st.articulations.setLen(0)
    st.artGenCounter = 1'u32
  if spans[18].present:
    e = decodeEm[T](d, spans[18], st, limits)
    if e != seOk: return e
  else:
    let freshEm = initEmSystem[T]()
    st.em.cfg = freshEm.cfg
    st.em.uniformB = freshEm.uniformB
    st.em.uniformE = freshEm.uniformE
    st.em.dipoles.setLen(0); st.em.conductors.setLen(0); st.em.sheets.setLen(0)
    st.em.loops.setLen(0); st.em.segments.setLen(0); st.em.particles.setLen(0)
  if spans[19].present:
    e = decodeAero[T](d, spans[19], st, limits)
    if e != seOk: return e
  else:
    let freshAero = initAeroSystem[T]()
    st.aero.attachments.setLen(0)
    st.aero.rhoMode = freshAero.rhoMode
    st.aero.rho = freshAero.rho
    st.aero.groundY = freshAero.groundY
    st.aero.time = freshAero.time
    st.aero.wind = nil
    st.aero.windCtx = nil
    st.aero.windId = 0'u32
    st.aeroWindId = 0'u32
    st.aeroWindAnonymous = false
  # Slice 65 wave 4 (GRAN after AREN: wall keys are bounded by planes + bodies)
  if spans[20].present:
    e = decodeMpm[T](d, spans[20], st, limits)
    if e != seOk: return e
  else:
    st.mpmSystems.setLen(0)
  if spans[21].present:
    e = decodeGranular[T](d, spans[21], st, limits)
    if e != seOk: return e
  else:
    st.granularSystems.setLen(0)
  # Slice 72 (VMAS after AREN: vehicles reference staged bodies and compounds)
  if spans[22].present:
    e = decodeVariableMass[T](d, spans[22], st, limits)
    if e != seOk: return e
  else:
    st.variableMass = initVariableMassSystem[T]()
    st.vmGeom.setLen(0)
  # Slice 74 (TEND)
  if spans[23].present:
    e = decodeTendons[T](d, spans[23], st, limits)
    if e != seOk: return e
  else:
    st.tendons = TendonSystem[T]()
  # Slice 76 (HYDR)
  if spans[24].present:
    e = decodeHydro[T](d, spans[24], st, limits)
    if e != seOk: return e
  else:
    st.hydroSlots.setLen(0)
  # Slice 78 (THRM)
  if spans[25].present:
    e = decodeThermal[T](d, spans[25], st, limits)
    if e != seOk: return e
  else:
    st.thermalSlots.setLen(0)
  # Slice 80 (CFDM)
  if spans[26].present:
    e = decodeCfdDem[T](d, spans[26], st, limits)
    if e != seOk: return e
  else:
    st.cfdFluids.setLen(0)
    st.cfdLinks.setLen(0)
  # Slice 82 (DRVT), decoded after VEHI into the restored vehicles
  if spans[27].present:
    e = decodeDrivetrain[T](d, spans[27], st, limits)
    if e != seOk: return e
  if spans[28].present:
    e = decodeVehicleAero[T](d, spans[28], st, limits)
    if e != seOk: return e
  if spans[29].present:
    e = decodeTracked[T](d, spans[29], st, limits)
    if e != seOk: return e
  else:
    st.tracked = TrackedSystem[T]()
  if spans[30].present:
    e = decodeHydraulics[T](d, spans[30], st, limits)
    if e != seOk: return e
  else:
    st.hydraulics = HydraulicSystem[T]()
  if spans[31].present:
    e = decodeFlex[T](d, spans[31], st, limits)
    if e != seOk: return e
  else:
    st.flex = FlexSystem[T]()
  seOk

func vmGeometryMatches[T: SomeFloat](st: SnapshotStage[T]; w: PhysicsWorld[T]): bool =
  ## Slice 72: the staged VMAS geometry must fit the compounds it will overwrite.
  if ssVariableMass notin st.subsystems: return true
  for vi in 0 ..< st.variableMass.vehicles.len:
    let v = st.variableMass.vehicles[vi]
    if not v.alive: continue
    let ci = int(v.compound)
    let g = st.vmGeom[vi]
    if st.hasStatic:
      if ci < 0 or ci >= st.compounds.len: return false
      if st.compounds[ci].children.len != g.childPos.len or st.compounds[ci].nodes.len != g.nodeMin.len: return false
    else:
      if ci < 0 or ci >= w.compounds.len: return false
      if w.compounds[ci].children.len != g.childPos.len or w.compounds[ci].nodes.len != g.nodeMin.len: return false
  true

func staticRefsSatisfied[T: SomeFloat](st: SnapshotStage[T]; w: PhysicsWorld[T]): bool =
  ## When the stream carries static geometry, ranges were checked at decode.
  if st.hasStatic: return vmGeometryMatches(st, w)
  for i in 0 ..< st.arenaSims.len:
    let sim = st.arenaSims[i]
    if sim.colliderKind == ckConvex: continue
    let idx = int(sim.staticColliderIdx)
    case sim.colliderKind
    of ckTriMesh:
      if idx >= w.staticMeshes.len: return false
    of ckHeightField:
      if idx >= w.heightFields.len: return false
    of ckCompound:
      if idx >= w.compounds.len: return false
    of ckConvex: discard
  vmGeometryMatches(st, w)

proc resetTransients[T: SomeFloat](w: var PhysicsWorld[T]) =
  template clr(s: untyped) = s.setLen(0)
  clr(w.scratch.pairs)
  clr(w.scratch.bvhStack)
  clr(w.scratch.contacts)
  clr(w.scratch.sensorContacts)
  clr(w.scratch.islandEdges)
  clr(w.scratch.colorEdges)
  clr(w.scratch.ufParent)
  clr(w.scratch.ufRank)
  clr(w.scratch.rootToIsland)
  clr(w.scratch.bodyMask)
  clr(w.scratch.pairRadixBuf)
  template clrNested(s: untyped) =
    for inner in mitems(s): inner.setLen(0)
  clrNested(w.scratch.bpThreadPairs)
  clrNested(w.scratch.bpThreadStacks)
  clr(w.scratch.narrowManifolds)
  clr(w.scratch.narrowContacts)
  clr(w.scratch.narrowCounts)
  clrNested(w.scratch.islandContacts)
  clrNested(w.scratch.islandJoints)
  clr(w.scratch.activeIslands)
  clr(w.scratch.islandWork)
  clr(w.scratch.simdScratch.chunks)
  clr(w.scratch.artContacts)
  clr(w.scratch.artLimits)
  clr(w.scratch.artBvhIds)
  clr(w.scratch.artBvhStack)
  clr(w.scratch.artDdq)
  clr(w.scratch.ccdTriggered)
  clr(w.scratch.ccdFastDyn)
  clr(w.scratch.ccdSweptAabbs)
  clr(w.scratch.ccdBodyToi)
  clr(w.scratch.ccdBodyClamped)
  clr(w.scratch.ccdBvhIds)
  clr(w.scratch.ccdPairs)
  clr(w.scratch.ccdHits)
  clr(w.lastIslands.islandOf)
  clrNested(w.lastIslands.members)
  w.lastIslands.islandCount = 0
  clr(w.lastColors.colorOf)
  clrNested(w.lastColors.buckets)
  w.lastColors.numColors = 0
  w.lastColors.overflowColor = 0
  w.lastColors.overflowCount = 0
  w.cache.beginFrame()
  clr(w.pairEventTracker.curr)
  clr(w.pairEventTracker.nextPrev)
  clr(w.pairEventTracker.events.beginEvents)
  clr(w.pairEventTracker.events.persistEvents)
  clr(w.pairEventTracker.events.endEvents)


proc rebuildRodDerived[T: SomeFloat](rod: var CosseratRod3D[T]) =
  ## prevPos = pos, prevRot = rot, lambdaV/U = 0 (never warm-started across substeps).
  template c: untyped = rod.core
  resizeSeq(c.prevPos, c.nNodes)
  resizeSeq(c.prevRot, c.nNodes)
  for k in 0 ..< c.nNodes:
    c.prevPos[k] = c.pos[k]
    c.prevRot[k] = c.rot[k]
  resizeSeq(c.lambdaV, c.nElems)
  resizeSeq(c.lambdaU, c.nElems)
  for e in 0 ..< c.nElems:
    c.lambdaV[e] = zeroRodVec3[T]()
    c.lambdaU[e] = zeroRodVec3[T]()

proc rebuildMooringDerived[T: SomeFloat](sys: var MooringSystem[T]) =
  for li in 0 ..< sys.lines.len:
    template ln: untyped = sys.lines[li]
    let nn = ln.nSegments + 1
    resizeSeq(ln.prevPos, nn)
    resizeSeq(ln.tangent, nn)
    resizeSeq(ln.invMPar, nn)
    resizeSeq(ln.invMPerp, nn)
    resizeSeq(ln.fluidU, nn)
    resizeSeq(ln.fluidDuDt, nn)
    resizeSeq(ln.fluidEta, nn)
    for k in 0 ..< nn:
      ln.prevPos[k] = moorZero[T]()
      ln.tangent[k] = moorZero[T]()
      ln.invMPar[k] = T(0)
      ln.invMPerp[k] = T(0)
      ln.fluidU[k] = moorZero[T]()
      ln.fluidDuDt[k] = moorZero[T]()
      ln.fluidEta[k] = T(0)
    ln.lambdaEndA = moorZero[T]()
    ln.lambdaEndB = moorZero[T]()
    ln.compressiveCount = 0
    ln.useFluidSamples = false
    ln.endA.bodyIndex = -1
    ln.endB.bodyIndex = -1

proc resetMarineInPlace[T: SomeFloat](sys: var MarineSystem[T]) =
  let fresh = initMarineSystem[T]()
  sys.env = fresh.env
  sys.steep = fresh.steep
  sys.bodies.setLen(0)
  sys.time = fresh.time
  sys.scratch = default(MarineScratch[T])

proc resetMooringInPlace[T: SomeFloat](sys: var MooringSystem[T]) =
  let fresh = initMooringSystem[T]()
  sys.lines.setLen(0)
  sys.endBodies.setLen(0)
  sys.env = fresh.env
  sys.time = fresh.time
  sys.useMarineEnv = fresh.useMarineEnv
  sys.lastSampleTime = fresh.lastSampleTime
  sys.substepCount = fresh.substepCount

proc clearEmScratch[T: SomeFloat](sc: var EmSubstepScratch[T]) =
  ## Empties EM scratch seqs (derived) while keeping their capacity.
  for s in fields(sc):
    when s is seq:
      s.setLen(0)

proc applySubsystems[T: SomeFloat](w: var PhysicsWorld[T]; st: var SnapshotStage[T]) =
  ## Per covered subsystem (Note 227 §3):
  ## * v2 with the bit set: swap the staged value in.
  ## * v2 with the bit clear, or v1 without sfPartial: reset to the init default.
  ## * v1 with sfPartial (legacy partial snapshot, Trap T3): leave untouched.
  let legacyPartial = st.version == SnapshotFormatVersion and st.partial
  if ssCosseratRods in st.subsystems:
    swap(w.cosseratRods, st.rods)
    for i in 0 ..< w.cosseratRods.len:
      rebuildRodDerived(w.cosseratRods[i])
  elif not legacyPartial:
    w.cosseratRods.setLen(0)
  if ssMarine in st.subsystems:
    swap(w.marineSystem, st.marine)
    w.marineSystem.scratch = default(MarineScratch[T])
  elif not legacyPartial:
    resetMarineInPlace(w.marineSystem)
  if ssMooring in st.subsystems:
    swap(w.mooringSystem, st.mooring)
    rebuildMooringDerived(w.mooringSystem)
  elif not legacyPartial:
    resetMooringInPlace(w.mooringSystem)
  if ssPropulsion in st.subsystems:
    swap(w.propulsionSystem, st.propulsion)
    var bodies = newSeq[BodyHandle](w.marineSystem.bodies.len)
    for i in 0 ..< bodies.len:
      bodies[i] = w.marineSystem.bodies[i].body
    w.propulsionSystem.rebuildPropulsionIndex(bodies)
  elif not legacyPartial:
    w.propulsionSystem = PropulsionSystem[T]()
  if ssSteepWave in st.subsystems:
    w.marineSystem.steep = st.steepWave
  elif not legacyPartial:
    w.marineSystem.steep = SteepWave[T](kind: swNone, dirX: T(1), dirZ: T(0), phase: T(0))
  # Slice 61 wave 2
  if ssOrbital in st.subsystems:
    swap(w.orbitalSystem, st.orbital)
    w.orbitalSystem.scratchPos.setLen(0)
    w.orbitalSystem.scratchAcc.setLen(0)
    w.orbitalSystem.scratchMass.setLen(0)
    w.orbitalSystem.scratchDenseIdx.setLen(0)
    w.orbitalSystem.bhTree = initBarnesHutTree[T](16'i32, 28'i32)
  elif not legacyPartial:
    w.orbitalSystem = initOrbitalSystem[T]()
  if ssVehicle in st.subsystems:
    swap(w.vehicleSystem, st.vehicle)
    # Trap T4: groundDenseIdx is re-derived from groundBody against the restored arena.
    for vi in 0 ..< w.vehicleSystem.vehicles.len:
      for wi in 0 ..< w.vehicleSystem.vehicles[vi].states.len:
        let g = w.vehicleSystem.vehicles[vi].states[wi].groundBody
        w.vehicleSystem.vehicles[vi].states[wi].groundDenseIdx =
          if not (g.index == InvalidBodyHandle.index and g.gen == InvalidBodyHandle.gen) and w.arena.isAlive(g): w.arena.denseIndex(g) else: -1'i32
  elif not legacyPartial:
    w.vehicleSystem = initVehicleSystem[T]()
  if ssTracked in st.subsystems:
    swap(w.trackedSystem, st.tracked)
  elif not legacyPartial:
    w.trackedSystem = TrackedSystem[T]()
  if ssHydraulics in st.subsystems:
    w.restoreHydraulicSystem(move(st.hydraulics))
  elif not legacyPartial:
    w.restoreHydraulicSystem(HydraulicSystem[T]())
  if ssFlex in st.subsystems:
    w.restoreFlexSystem(move(st.flex))
  elif not legacyPartial:
    w.restoreFlexSystem(FlexSystem[T]())
  # DF-1 snapshots, including legacy partial ones, cannot carry flight state.
  w.clearWorldFlight()
  if ssFracture in st.subsystems:
    swap(w.fractureSystem, st.fracture)
    w.fractureSystem.scratch = default(BrittleFractureScratch[T])
  elif not legacyPartial:
    w.fractureSystem = initBrittleFractureSystem[T]()
  # Slice 63 wave 3
  if ssArticulations in st.subsystems:
    swap(w.articulations, st.articulations)
    w.setArtGenCounter(st.artGenCounter)
    var maxNV = 0
    for a in w.articulations:
      maxNV = max(maxNV, a.nV)
    if w.scratch.artDdq.len < maxNV:
      w.scratch.artDdq.setLen(maxNV)
  elif not legacyPartial:
    w.articulations.setLen(0)
    w.setArtGenCounter(1'u32)
  if ssElectromagnetics in st.subsystems:
    swap(w.emSystem, st.em)
    clearEmScratch(w.emSystem.scratch)
  elif not legacyPartial:
    let freshEm = initEmSystem[T]()
    w.emSystem.cfg = freshEm.cfg
    w.emSystem.uniformB = freshEm.uniformB
    w.emSystem.uniformE = freshEm.uniformE
    w.emSystem.dipoles.setLen(0); w.emSystem.conductors.setLen(0); w.emSystem.sheets.setLen(0)
    w.emSystem.loops.setLen(0); w.emSystem.segments.setLen(0); w.emSystem.particles.setLen(0)
    clearEmScratch(w.emSystem.scratch)
  if ssAero in st.subsystems:
    let targetCtx = w.aeroSystem.windCtx
    swap(w.aeroSystem, st.aero)
    # Wind: id 0 leaves wind and ctx nil; otherwise bind the target's registered
    # callback and keep the target's current windCtx (checked before apply).
    if st.aeroWindId == 0'u32:
      w.aeroSystem.wind = nil
      w.aeroSystem.windCtx = nil
    else:
      w.aeroSystem.wind = w.lookupWind(st.aeroWindId)
      w.aeroSystem.windCtx = targetCtx
    w.aeroSystem.windId = st.aeroWindId
  elif not legacyPartial:
    let freshAero = initAeroSystem[T]()
    w.aeroSystem.attachments.setLen(0)
    w.aeroSystem.rhoMode = freshAero.rhoMode
    w.aeroSystem.rho = freshAero.rho
    w.aeroSystem.groundY = freshAero.groundY
    w.aeroSystem.time = freshAero.time
    w.aeroSystem.wind = nil
    w.aeroSystem.windCtx = nil
    w.aeroSystem.windId = 0'u32
    w.aeroSystem.scratchDenseIdx.setLen(0)
    w.aeroSystem.scratchForce.setLen(0)
    w.aeroSystem.scratchTorque.setLen(0)
    w.aeroSystem.scratchRot.setLen(0)
  # Slice 65 wave 4
  if ssMpm in st.subsystems:
    swap(w.mpmSystems, st.mpmSystems)
  elif not legacyPartial:
    w.mpmSystems.setLen(0)
  if ssGranular in st.subsystems:
    swap(w.granularSystems, st.granularSystems)
  elif not legacyPartial:
    w.granularSystems.setLen(0)
  # Slice 72
  if ssVariableMass in st.subsystems:
    swap(w.variableMassSystem, st.variableMass)
  elif not legacyPartial:
    w.variableMassSystem.vehicles.setLen(0)
    w.variableMassSystem.activeCount = 0
  # Slice 74
  if ssTendons in st.subsystems:
    w.restoreTendonSystem(move(st.tendons))
  elif not legacyPartial:
    if w.tendonSystemView().slots.len > 0:
      w.restoreTendonSystem(TendonSystem[T]())
  # Slice 76
  if ssHydroelastic in st.subsystems:
    w.restoreHydroSlots(st.hydroSlots)
  elif not legacyPartial:
    w.restoreHydroSlots(@[])
  # Slice 78
  if ssThermal in st.subsystems:
    w.restoreThermal(st.thermalSlots, st.thermalAmbient, st.thermalEnvironment, st.thermalLedger)
  elif not legacyPartial:
    if w.thermal.count > 0:
      w.restoreThermal(newSeq[ThermalSlot[T]](), 293.15, true, ThermalLedger(lastConverged: true))

  # Slice 80
  if ssCfdDem in st.subsystems:
    swap(w.eulerianFluids, st.cfdFluids)
    swap(w.cfdDemLinks, st.cfdLinks)
  elif not legacyPartial and w.cfdDemLinks.len > 0:
    w.eulerianFluids.setLen(0)
    w.cfdDemLinks.setLen(0)

proc adoptKeepingCapacity[X](dst, src: var seq[X]) =
  ## Move decoded transient contact data into dst. When dst already has the
  ## capacity (e.g. after reserveScratch), copy into it, so the first step after
  ## a restore does not regrow an exact-length buffer (Slice 87, Note 354).
  if dst.capacity >= src.len and dst.capacity > 0:
    dst.setLen(src.len)
    for i in 0 ..< src.len: dst[i] = src[i]
  else:
    swap(dst, src)

proc applyStage[T: SomeFloat](w: var PhysicsWorld[T]; st: var SnapshotStage[T]) =
  w.cfg = st.cfg
  w.sleepCfg = st.sleepCfg
  let terr = cgArena.restoreSnapshot(w.arena.table, st.slotSnap, st.slotSeen)
  doAssert terr == cgArena.gseOk
  swap(w.arena.states, st.arenaStates)
  swap(w.arena.sims, st.arenaSims)
  swap(w.arena.metas, st.arenaMetas)
  swap(w.sleepTrackersMut(), st.sleep)
  adoptKeepingCapacity(w.cache.prev, st.cachePrev)
  swap(w.joints, st.joints)
  swap(w.lastBrokenJoints, st.broken)
  adoptKeepingCapacity(w.pairEventTracker.prev, st.pairPrev)
  adoptKeepingCapacity(w.lastContactEvents.beginEvents, st.evBegin)
  adoptKeepingCapacity(w.lastContactEvents.persistEvents, st.evPersist)
  adoptKeepingCapacity(w.lastContactEvents.endEvents, st.evEnd)
  adoptKeepingCapacity(w.lastContactEvents.hitEvents, st.evHit)
  adoptKeepingCapacity(w.lastActiveContacts, st.evActive)
  if st.hasStatic:
    swap(w.staticMeshes, st.meshes)
    swap(w.heightFields, st.heightFields)
    swap(w.compounds, st.compounds)
  # Slice 72: re-referenced compound geometry of variable-mass vehicles (before the BVH rebuild).
  if ssVariableMass in st.subsystems:
    for vi in 0 ..< st.variableMass.vehicles.len:
      if not st.variableMass.vehicles[vi].alive: continue
      let ci = int(st.variableMass.vehicles[vi].compound)
      for k in 0 ..< st.vmGeom[vi].childPos.len:
        w.compounds[ci].children[k].localXf.translation = st.vmGeom[vi].childPos[k]
        w.compounds[ci].children[k].localAabb = st.vmGeom[vi].childAabb[k]
      for k in 0 ..< st.vmGeom[vi].nodeMin.len:
        w.compounds[ci].nodes[k].bmin = st.vmGeom[vi].nodeMin[k]
        w.compounds[ci].nodes[k].bmax = st.vmGeom[vi].nodeMax[k]
      w.compounds[ci].localBounds = st.vmGeom[vi].bounds
  w.bvh.clear()
  for i in 0 ..< w.arena.metas.len:
    w.arena.metas[i].proxyId = w.bvh.insert(int32(i), w.computeBodyAabb(i))
  resetTransients(w)
  applySubsystems(w, st)

proc restoreFromBytes[T: SomeFloat](w: var PhysicsWorld[T]; d: openArray[byte];
                                    limits: SnapshotLimits; st: var SnapshotStage[T]): SnapshotError =
  let e = decodeSnapshot[T](d, limits, st)
  if e != seOk: return e
  if ssAero in st.subsystems and st.aeroWindId != 0'u32 and w.lookupWind(st.aeroWindId).isNil:
    return seWindNotRegistered
  if not staticRefsSatisfied(st, w): return seStaticGeometryRequired
  applyStage(w, st)
  w.numericalAfterRestore(st.hasStatic)
  seOk

var gRestoreStageF64 {.global.}: SnapshotStage[float64]
var gRestoreStageF32 {.global.}: SnapshotStage[float32]

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

proc initWorldCheckpoint*[T: SomeFloat](initialCap: int = 65536): WorldCheckpoint[T] =
  result.bytes = newSeqOfCap[byte](max(0, initialCap))
  result.scratchBytes = newSeqOfCap[byte](max(0, initialCap))
  result.valid = false

proc saveCheckpoint*[T: SomeFloat](w: PhysicsWorld[T]; cp: var WorldCheckpoint[T];
    flags: SnapshotFlags = DefaultSnapshotFlags; allowPartial: bool = false): SnapshotError =
  let e = encodeWorld(w, flags, allowPartial, cp.scratchBytes)
  if e != seOk: return e
  swap(cp.bytes, cp.scratchBytes)
  cp.valid = true
  seOk

proc restoreCheckpoint*[T: SomeFloat](w: var PhysicsWorld[T]; cp: var WorldCheckpoint[T];
    limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError =
  if not cp.valid: return seEmptyCheckpoint
  restoreFromBytes(w, cp.bytes, limits, cp.stage)

func checkpointLen*[T: SomeFloat](cp: WorldCheckpoint[T]): int {.inline.} =
  if cp.valid: cp.bytes.len else: 0

func checkpointBytes*[T: SomeFloat](cp: WorldCheckpoint[T]): lent seq[byte] {.inline.} =
  cp.bytes

proc clearCheckpoint*[T: SomeFloat](cp: var WorldCheckpoint[T]) =
  cp.bytes.setLen(0)
  cp.valid = false

proc saveWorldBytesInto*[T: SomeFloat](w: PhysicsWorld[T]; dst: var seq[byte];
    flags: SnapshotFlags = DefaultSnapshotFlags; allowPartial: bool = false): SnapshotError =
  encodeWorld(w, flags, allowPartial, dst)

proc saveWorldBytes*[T: SomeFloat](w: PhysicsWorld[T];
    flags: SnapshotFlags = DefaultSnapshotFlags; allowPartial: bool = false): SnapshotSaveResult =
  var data: seq[byte] = @[]
  let e = encodeWorld(w, flags, allowPartial, data)
  if e != seOk:
    return SnapshotSaveResult(error: e, data: @[])
  SnapshotSaveResult(error: seOk, data: data)

proc restoreWorldBytes*[T: SomeFloat](w: var PhysicsWorld[T]; data: openArray[byte];
    limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError =
  when sizeof(T) == 4:
    restoreFromBytes(w, data, limits, gRestoreStageF32)
  else:
    restoreFromBytes(w, data, limits, gRestoreStageF64)

proc loadWorldBytes*[T: SomeFloat](data: openArray[byte];
    limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotLoadResult[T] =
  var w = initWorld[T]()
  let e = restoreWorldBytes(w, data, limits)
  if e != seOk:
    return SnapshotLoadResult[T](error: e, world: initWorld[T]())
  SnapshotLoadResult[T](error: seOk, world: w)

proc validateWorldBytes*(data: openArray[byte];
    limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError =
  ## Precision-agnostic structural validation of an `"NPHY"` v1 stream.
  var h: HeaderInfo
  let he = parseHeader(data, limits, 0, h)
  if he != seOk: return he
  if h.scalarBytes == 4'u8:
    decodeSnapshot[float32](data, limits, gRestoreStageF32)
  else:
    decodeSnapshot[float64](data, limits, gRestoreStageF64)

# ---------------------------------------------------------------------------
# Slice 67: opt-in rollback steps
# ---------------------------------------------------------------------------

template rollbackStep(w: var untyped; dt: untyped; cp: var untyped; call: untyped): NumericalDiagnostic =
  block:
    var rollbackResult = default(NumericalDiagnostic)
    if dt <= typeof(dt)(0) and isFiniteBits(dt):
      rollbackResult = default(NumericalDiagnostic)
    else:
      rollbackResult = w.numericalRollbackPreflight(dt)
      if rollbackResult.isOk:
        let saved = saveCheckpoint(w, cp, allowPartial = false)
        if saved != seOk:
          rollbackResult = w.numericalRollbackUnavailable()
        else:
          rollbackResult = call
          if w.isNumericallyFaulted():
            let restored = restoreCheckpoint(w, cp)
            if restored == seOk and not w.isNumericallyFaulted():
              rollbackResult.rollback = nrRestored
            else:
              rollbackResult.rollback = nrRestoreFailed
    rollbackResult

proc tryStepRollback*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T;
                                    cp: var WorldCheckpoint[T]): NumericalDiagnostic =
  ## Saves a strict checkpoint, steps, and restores the checkpoint if the step latches a fault.
  rollbackStep(w, dt, cp, w.tryStep(dt))

proc tryStepParallelRollback*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T;
    pool: var ForkJoinPool; cp: var WorldCheckpoint[T];
    pCfg: ParallelWorldConfig = defaultParallelWorldConfig()): NumericalDiagnostic =
  rollbackStep(w, dt, cp, w.tryStepParallel(dt, pool, pCfg))
