## Slice 70: public configuration, statistics and value state of free-surface liquid.
import ../math/vec3
import cg/universal_vof_transport3d_nim/src/vof_transport3d_lib
import cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib

type
  FreeSurfaceConfig*[T: SomeFloat] = object
    cfl*: T                   ## default 0.4; finite, 0 < cfl <= 0.5
    activeThreshold*: T       ## default 1e-4; finite, 0 < activeThreshold < 0.5
    extrapolationLayers*: int ## default 3; 1..8
    compressive*: bool        ## default true; false selects donor-cell transport
    buoyancyCorrection*: bool ## default true
    containBodies*: bool      ## default true
    wallMode*: FreeSurfaceWallMode ## default fwContact (Slice 73): closed faces become world static boxes
    legacySweptScaling*: bool ## default false; true restores Slice 70 C-scaled leading swept inflow (vsmScaled)
    containToleranceCells*: T ## default -1 = Slice 73 exact clamp. >= 0 (Slice 75 resting mode, fwContact only): the clamp
                              ## acts only on overshoot > this many cells (0.5 recommended) and wall contacts hold bodies, which
                              ## removes resting chatter but allows soft-contact wall penetration (not exact containment)
    angularPredictor*: bool   ## default true; used only in resting mode: pre-solve angular predictor from the last fluid kick

  FreeSurfaceWallMode* = enum
    fwContact,   ## Slice 73: world-owned static wall boxes give contact, friction and torque; clamp is a fallback
    fwClampOnly  ## Slice 70: translation-only clamp (no generated bodies)

  FreeSurfaceStats*[T: SomeFloat] = object
    liquidVolume*, ledgerVolume*, totalVolume*: T ## m^3; ledger is signed
    initialVolume*, addedVolume*: T               ## initialVolume + addedVolume = expected total
    displacedVolume*, redistributedVolume*: T     ## cumulative absolute transfers, m^3
    activeCells*, sealedComponents*: int
    couplingFaces*: int                           ## current two-way liquid-body faces
    pressureRetries*: int                         ## current call
    projectedDivergence*: T                       ## maximum over accepted projections in current call
    trueResidual*: T                              ## last accepted projection; recomputed relative residual
    wallContacts*: int                            ## corrections in current call

  FreeSurfaceGeometryKind* = enum
    fgSampled, fgHull, fgSphere

  FreeSurfaceGeometry*[T: SomeFloat] = object
    kind*: FreeSurfaceGeometryKind
    hullIndex*: int
    signature*: uint64

  FreeSurfaceBodyState*[T: SomeFloat] = object
    key*: uint64
    wet*: bool
    correction*: array[6, T]
    voxelCorrection*: array[6, T]
    pressureAcc*, correctionAcc*: array[6, float64]
    correctionResult*: array[6, T]
    meanPressure*, meanCorrection*: array[6, T]
    cached*: bool
    prevKickW*: array[3, T]   ## Slice 75: world-frame angular velocity change applied by the fluid last substep
    preDw*: array[3, T]       ## Slice 75: angular predictor applied before the rigid solve this substep
    preDwOn*: bool

  FreeSurfaceBodyBackup*[T: SomeFloat] = object
    index*: int
    pos*, deltaPos*, deltaRot*, rot*: Vec3[T]
    rotW*: T
    linVel*, angVel*: Vec3[T]
    flags*: uint32

  FreeSurfaceBackup*[T: SomeFloat] = object
    valid*: bool
    u*, v*, w*, p*, density*, temperature*, c*: seq[T]
    cellKind*, solid*, prevSolid*: seq[uint8]
    owner*: seq[int32]
    solidVel*: seq[Vec3[T]]
    prevKeys*, keys*: seq[uint64]
    rasterValid*, hasInitial*, hasProjection*: bool
    ledger*, initialVolume*, addedVolume*, displaced*, redistributed*: float64
    anchor*: int
    previousDt*, time*: T
    gravity*: Vec3[T]
    stats*: FreeSurfaceStats[T]
    bodies*: seq[FreeSurfaceBodyState[T]]
    worldBodies*: seq[FreeSurfaceBodyBackup[T]]
    faceVel*: seq[array[6, T]]
    vel*, preVel*: seq[array[6, T]]

  # World geometry caches are values stored per fluid.
  EulerianFreeSurface*[T: SomeFloat] = object
    enabled*: bool
    wallKeys*: array[6, uint64]   ## Slice 73: generated wall body keys (index | gen << 32); 0 = none
    hasWalls*: bool
    config*: FreeSurfaceConfig[T]
    c*: seq[T]
    solid*, prevSolid*: seq[uint8]       ## 0 free, 1 static solid, 2 movable solid
    keys*, prevKeys*: seq[uint64]        ## stable body keys per cell
    rasterValid*, hasInitial*, hasProjection*: bool
    ledger*: float64
    initialVolume*, addedVolume*: float64
    displaced*, redistributed*: float64
    anchor*: int
    previousDt*: T
    gravity*: Vec3[T]
    stats*: FreeSurfaceStats[T]
    bodies*: seq[FreeSurfaceBodyState[T]]
    # scratch
    ghost*: array[3, seq[T]]
    saved*: array[3, seq[T]]
    layers*: array[3, seq[int8]]
    faceQueue*: array[3, seq[int32]]
    surface*, residual*, trialPressure*: seq[T]
    column*, labels*, queue*, mark*, covered*, uncovered*: seq[int32]
    coveredCount*, uncoveredCount*: int
    stamp*: int32
    vof*: VofScratch3D[T]
    swept*: seq[VofSweptFace[T]]
    savedBody*, trialBody*: seq[array[6, T]]
    wrench*: seq[array[6, T]]
    hulls*: seq[HullMesh[T]]
    geometry*: seq[FreeSurfaceGeometry[T]]
    geometryKeys*: seq[uint64]           ## one entry per geometry cache entry
    geometryChild*: seq[int32]
    marine*: seq[MarineScratch[T]]
    fillMask*: seq[uint8]
    movingSpeed*: T
    fluidIndex*: int
    worldCoupled*: bool
    divergenceRatio*: float64          ## maximum accepted divergence / its §4.6 limit in the current call
    backup*: seq[FreeSurfaceBackup[T]]

func defaultFreeSurfaceConfig*[T: SomeFloat](): FreeSurfaceConfig[T] =
  FreeSurfaceConfig[T](cfl: T(0.4), activeThreshold: T(1e-4), extrapolationLayers: 3,
                       compressive: true, buoyancyCorrection: true, containBodies: true,
                       containToleranceCells: T(-1), angularPredictor: true)
