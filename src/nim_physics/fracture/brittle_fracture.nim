## 3D Brittle Fracture & Convex Voronoi Fragmentation (Cartograph live import).
##
## Thin zero-duplication engine adapter over
## `cg/universal_convex_fracture3d_nim/src/convex_fracture3d_lib`.
## Provides engine-native `Vec3[T]`/`Quat[T]`/`ConvexShape[T]` conversions,
## `BrittleBodyDesc[T]`, `FractureEvent[T]`, and `BrittleFractureSystem[T]`
## with pre-allocated zero-allocation steady-state scratch buffers.

import ../math/[vec3, quat]
import ../collision/shapes
import ../dynamics/arena
import ../determinism
import cg/universal_convex_fracture3d_nim/src/convex_fracture3d_lib

export convex_fracture3d_lib

type
  BrittleBodyDesc*[T: SomeFloat] = object
    impulseThreshold*: T
    fractureToughnessGc*: T
    density*: T
    fragmentCount*: int
    seedMode*: CfSeedMode
    radialPower*: T
    radialFraction*: T
    sliceNormal*: Vec3[T]
    blastSpeed*: T
    staticBlastSpeed*: T
    maxGeneration*: int
    minFragmentMass*: T
    minFragmentVolume*: T
    cooldownSteps*: int
    skinInset*: T
    seed*: uint64
    anchorPlaneNormal*: Vec3[T]
    anchorPlaneDist*: T
    poly*: CfConvexPolyhedron[T]

  BrittleBodyEntry*[T: SomeFloat] = object
    handle*: BodyHandle
    desc*: BrittleBodyDesc[T]
    generation*: int
    cooldownRemaining*: int
    active*: bool

  FractureEvent*[T: SomeFloat] = object
    parentHandle*: BodyHandle
    childHandles*: seq[BodyHandle]
    impactPoint*: Vec3[T]
    impactNormal*: Vec3[T]
    totalImpulse*: T
    availableEnergy*: T
    griffithEnergy*: T
    crackArea*: T
    generation*: int

  BrittleFractureScratch*[T: SomeFloat] = object
    denseToEntry*: seq[int32]
    totalImpulse*: seq[T]
    peakContactImp*: seq[T]
    peakApproach*: seq[T]
    impactPoint*: seq[Vec3[T]]
    impactNormal*: seq[Vec3[T]]
    triggered*: seq[int]

  BrittleFractureSystem*[T: SomeFloat] = object
    enabled*: bool
    bodies*: seq[BrittleBodyEntry[T]]
    lastEvents*: seq[FractureEvent[T]]
    nextSeed*: uint64
    totalEvents*: uint64
    scratch*: BrittleFractureScratch[T]

func toCfVec3*[T: SomeFloat](v: Vec3[T]): CfVec3[T] {.inline.} =
  cfVec3(v.x, v.y, v.z)

func fromCfVec3*[T: SomeFloat](v: CfVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func fromCfQuat*[T: SomeFloat](q: CfQuat[T]): Quat[T] {.inline.} =
  quat(q.x, q.y, q.z, q.w)

func polyFromConvexShape*[T: SomeFloat](shape: ConvexShape[T]): CfConvexPolyhedron[T] =
  case shape.kind
  of skBox:
    makeBoxPolyhedron(toCfVec3(shape.halfExtents))
  of skConvexHull:
    var verts = newSeq[CfVec3[T]](shape.vertices.len)
    for i in 0 ..< shape.vertices.len:
      verts[i] = toCfVec3(shape.vertices[i])
    makeConvexPolyFromHull(verts, shape.hullTris)
  else:
    CfConvexPolyhedron[T]()

func convexShapeFromFragment*[T: SomeFloat](frag: CfFragment[T]): ConvexShape[T] =
  var verts = newSeq[Vec3[T]](frag.poly.vertices.len)
  for i in 0 ..< frag.poly.vertices.len:
    verts[i] = fromCfVec3(frag.poly.vertices[i])
  convexHullShape(verts, frag.hullTris, T(0))

func defaultBrittleBodyDesc*[T: SomeFloat](
  impulseThreshold: T = T(20);
  fragmentCount: int = 12;
  density: T = T(2500);
): BrittleBodyDesc[T] {.inline.} =
  BrittleBodyDesc[T](
    impulseThreshold: impulseThreshold,
    fractureToughnessGc: T(0),
    density: density,
    fragmentCount: max(2, fragmentCount),
    seedMode: cfsmImpactRadial,
    radialPower: T(2.0),
    radialFraction: T(0.75),
    sliceNormal: vec3(T(1), T(0), T(0)),
    blastSpeed: T(0),
    staticBlastSpeed: T(0),
    maxGeneration: 2,
    minFragmentMass: T(0.05),
    minFragmentVolume: T(1e-5),
    cooldownSteps: 5,
    skinInset: T(0),
    seed: 0x51C346'u64,
    anchorPlaneNormal: zeroVec3[T](),
    anchorPlaneDist: T(0),
    poly: CfConvexPolyhedron[T](),
  )

func initBrittleFractureSystem*[T: SomeFloat](): BrittleFractureSystem[T] =
  BrittleFractureSystem[T](
    enabled: false,
    bodies: @[],
    lastEvents: @[],
    nextSeed: 0x51C3460000000001'u64,
    totalEvents: 0'u64,
  )

func hashFractureSystem*[T: SomeFloat](
  h: var StateHasher;
  sys: BrittleFractureSystem[T];
) =
  h.updateUint64(sys.totalEvents)
  h.updateUint64(sys.nextSeed)
  h.updateUint64(uint64(sys.bodies.len))
  for i in 0 ..< sys.bodies.len:
    h.updateUint64(uint64(sys.bodies[i].generation))
    h.updateUint64(uint64(sys.bodies[i].cooldownRemaining))
    h.updateUint64(if sys.bodies[i].active: 1'u64 else: 0'u64)
