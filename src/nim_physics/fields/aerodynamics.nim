## Thin engine adapter for 3D Aerodynamics, Unsteady Lifting Surfaces & Rotorcraft BEMT.
##
## Live-imports Cartograph widget universal-aerodynamics3d-nim (zero shadow duplication)
## and defines AeroSystem[T] with zero steady-state heap allocations.

import std/math
import cg/universal_aerodynamics3d_nim/src/aerodynamics3d_lib as aero_lib
import ../math/[vec3, quat]
import ../dynamics/arena
import ../determinism

export aero_lib.IsaState, aero_lib.AirfoilPolar, aero_lib.WagnerState
export aero_lib.RotorSpec, aero_lib.RotorHubLoads
export aero_lib.IsaMinAltitudeM, aero_lib.IsaMaxAltitudeM
export aero_lib.evalIsa1976, aero_lib.sutherlandViscosity
export aero_lib.finiteWingLiftSlope, aero_lib.evalAirfoil360
export aero_lib.wieselsbergerGroundFactor, aero_lib.stripDrag
export aero_lib.initWagnerSteady, aero_lib.stepWagner
export aero_lib.glauertAxialInflowRatio, aero_lib.diskInflowRatio
export aero_lib.prandtlTipLoss, aero_lib.solveRotor
export aero_lib.cheesemanBennettRatio
export aero_lib.morrisonSphereCd, aero_lib.baseballLiftCl

type
  AeroKind* = enum
    akLiftingSurface
    akRotor
    akSphere

  AeroRhoMode* = enum
    armConstant
    armIsaAltitude

  AeroWindFn*[T: SomeFloat] = proc (p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.}

  AeroAttachment*[T: SomeFloat] = object
    kind*: AeroKind
    body*: BodyHandle
    active*: bool
    # Lifting surface fields
    span*, chord*, incidence*, dihedral*, controlDeflection*: T
    nStrips*: int
    polar*: AirfoilPolar[T]
    tailArm*, tailArea*, tailIncidence*, tailSlope*: T
    wagner*: bool
    groundEffect*: bool
    wagY1*, wagY2*: seq[T]
    # Rotor fields
    rotor*: RotorSpec[T]
    omega*: T
    hubOffset*: Vec3[T]
    shaftAxis*: Vec3[T]
    lastVi*, lastThrust*, lastTorque*: T
    # Sphere fields
    radius*: T
    magnus*: bool

  AeroSystem*[T: SomeFloat] = object
    attachments*: seq[AeroAttachment[T]]
    wind*: AeroWindFn[T]
    windCtx*: pointer
    windId*: uint32           ## Slice 63: FNV-1a-32 of the registered wind name; 0 = anonymous or no wind
    rhoMode*: AeroRhoMode
    rho*: T
    groundY*: T
    time*: T
    scratchDenseIdx*: seq[int32]
    scratchForce*: seq[Vec3[T]]
    scratchTorque*: seq[Vec3[T]]
    scratchRot*: seq[Quat[T]]

proc initAeroSystem*[T: SomeFloat](
    rho: T = T(1.225);
    rhoMode: AeroRhoMode = armConstant;
    groundY: T = T(-1e9)
): AeroSystem[T] =
  AeroSystem[T](
    attachments: @[],
    wind: nil,
    windCtx: nil,
    rhoMode: rhoMode,
    rho: rho,
    groundY: groundY,
    time: T(0.0),
    scratchDenseIdx: @[],
    scratchForce: @[],
    scratchTorque: @[],
    scratchRot: @[],
  )

func isActive*[T: SomeFloat](sys: AeroSystem[T]): bool {.inline.} =
  for i in 0 ..< sys.attachments.len:
    if sys.attachments[i].active:
      return true
  false

proc setWind*[T: SomeFloat](sys: var AeroSystem[T]; fn: AeroWindFn[T]; ctx: pointer = nil) =
  ## Installs an anonymous wind. Anonymous winds cannot be serialized by name
  ## (Slice 63): strict saves fail with seUnsupportedActiveSubsystem. Use
  ## `PhysicsWorld.registerWind` + `setWindByName` for snapshot-safe winds.
  sys.wind = fn
  sys.windCtx = ctx
  sys.windId = 0'u32

func fnv1a32*(s: string): uint32 =
  ## FNV-1a 32-bit hash of a name (Slice 63 named wind registry ids).
  result = 2166136261'u32
  for c in s:
    result = (result xor uint32(ord(c))) * 16777619'u32

type
  WindRegistryEntry*[T: SomeFloat] = object
    id*: uint32
    name*: string
    fn*: AeroWindFn[T]

proc addLiftingSurface*[T: SomeFloat](
    sys: var AeroSystem[T];
    body: BodyHandle;
    span, chord: T;
    polar: AirfoilPolar[T];
    nStrips: int = 24;
    incidence: T = T(0.0);
    dihedral: T = T(0.0);
    controlDeflection: T = T(0.0);
    tailArm: T = T(0.0);
    tailArea: T = T(0.0);
    tailIncidence: T = T(0.0);
    tailSlope: T = T(3.5);
    wagner: bool = false;
    wagnerInitAlpha: T = T(0.0);
    groundEffect: bool = true;
    active: bool = true
): int =
  let ns = max(nStrips, 1)
  var y1: seq[T] = @[]
  var y2: seq[T] = @[]
  if wagner:
    let st0 = initWagnerSteady(wagnerInitAlpha)
    y1 = newSeq[T](ns)
    y2 = newSeq[T](ns)
    for i in 0 ..< ns:
      y1[i] = st0.y1
      y2[i] = st0.y2
  let idx = sys.attachments.len
  sys.scratchDenseIdx.add(-1'i32)
  sys.scratchForce.add(zeroVec3[T]())
  sys.scratchTorque.add(zeroVec3[T]())
  sys.scratchRot.add(identityQuat[T]())
  sys.attachments.add(AeroAttachment[T](
    kind: akLiftingSurface,
    body: body,
    active: active,
    span: span,
    chord: chord,
    incidence: incidence,
    dihedral: dihedral,
    controlDeflection: controlDeflection,
    nStrips: ns,
    polar: polar,
    tailArm: tailArm,
    tailArea: tailArea,
    tailIncidence: tailIncidence,
    tailSlope: tailSlope,
    wagner: wagner,
    groundEffect: groundEffect,
    wagY1: y1,
    wagY2: y2,
    shaftAxis: vec3(T(0.0), T(1.0), T(0.0)),
  ))
  idx

proc addRotor*[T: SomeFloat](
    sys: var AeroSystem[T];
    body: BodyHandle;
    rotor: RotorSpec[T];
    omega: T;
    hubOffset: Vec3[T] = zeroVec3[T]();
    shaftAxis: Vec3[T] = zeroVec3[T]();
    groundEffect: bool = false;
    active: bool = true
): int =
  let axLen = length(shaftAxis)
  let axNorm = if axLen > T(1e-9): shaftAxis * (T(1.0) / axLen) else: vec3(T(0.0), T(1.0), T(0.0))
  let idx = sys.attachments.len
  sys.scratchDenseIdx.add(-1'i32)
  sys.scratchForce.add(zeroVec3[T]())
  sys.scratchTorque.add(zeroVec3[T]())
  sys.scratchRot.add(identityQuat[T]())
  sys.attachments.add(AeroAttachment[T](
    kind: akRotor,
    body: body,
    active: active,
    rotor: rotor,
    omega: omega,
    hubOffset: hubOffset,
    shaftAxis: axNorm,
    groundEffect: groundEffect,
  ))
  idx

proc addSphere*[T: SomeFloat](
    sys: var AeroSystem[T];
    body: BodyHandle;
    radius: T;
    magnus: bool = true;
    active: bool = true
): int =
  let idx = sys.attachments.len
  sys.scratchDenseIdx.add(-1'i32)
  sys.scratchForce.add(zeroVec3[T]())
  sys.scratchTorque.add(zeroVec3[T]())
  sys.scratchRot.add(identityQuat[T]())
  sys.attachments.add(AeroAttachment[T](
    kind: akSphere,
    body: body,
    active: active,
    radius: radius,
    magnus: magnus,
    shaftAxis: vec3(T(0.0), T(1.0), T(0.0)),
  ))
  idx

func evalAeroWind*[T: SomeFloat](sys: AeroSystem[T]; p: Vec3[T]): Vec3[T] {.inline.} =
  if sys.wind != nil:
    sys.wind(p, sys.time, sys.windCtx)
  else:
    zeroVec3[T]()

func evalAeroFluidProps*[T: SomeFloat](sys: AeroSystem[T]; altitudeY: T): tuple[rho, dynViscosity: T] {.inline.} =
  let isa = evalIsa1976(altitudeY)
  case sys.rhoMode
  of armConstant:
    (rho: sys.rho, dynViscosity: isa.dynViscosity)
  of armIsaAltitude:
    (rho: isa.density, dynViscosity: isa.dynViscosity)

func hashAeroSystem*[T: SomeFloat](h: var StateHasher; sys: AeroSystem[T]) =
  h.updateUint64(uint64(sys.attachments.len))
  h.update(sys.time)
  h.update(sys.rho)
  h.update(sys.groundY)
  h.updateUint64(uint64(ord(sys.rhoMode)))
  h.updateUint64(uint64(sys.windId))   # Slice 63: the wind name id, never the pointer
  for i in 0 ..< sys.attachments.len:
    let a = sys.attachments[i]
    h.updateUint64(uint64(ord(a.kind)))
    h.updateUint64(if a.active: 1'u64 else: 0'u64)
    # Slice 63 hash-gap fix: body handle and per-attachment configuration.
    h.updateUint64(uint64(a.body.index))
    h.updateUint64(uint64(a.body.gen))
    h.update(a.span)
    h.update(a.chord)
    h.updateUint64(uint64(a.nStrips))
    for p in [a.polar, a.rotor.polar]:
      h.update(p.clAlpha); h.update(p.alphaZero); h.update(p.alphaStall); h.update(p.cd0)
      h.update(p.cm0); h.update(p.aspectRatio); h.update(p.oswaldE)
    h.update(a.tailArm); h.update(a.tailArea); h.update(a.tailIncidence); h.update(a.tailSlope)
    h.updateUint64(if a.wagner: 1'u64 else: 0'u64)
    h.updateUint64(if a.groundEffect: 1'u64 else: 0'u64)
    h.updateUint64(uint64(a.rotor.numBlades))
    h.update(a.rotor.radius); h.update(a.rotor.rHub); h.update(a.rotor.chord)
    h.update(a.rotor.theta0); h.update(a.rotor.twist)
    h.updateUint64(uint64(a.rotor.nRadial)); h.updateUint64(uint64(a.rotor.nAzimuth))
    h.update(a.hubOffset)
    h.update(a.shaftAxis)
    h.updateUint64(if a.magnus: 1'u64 else: 0'u64)
    case a.kind
    of akLiftingSurface:
      h.update(a.incidence)
      h.update(a.dihedral)
      h.update(a.controlDeflection)
      h.update(a.tailIncidence)
      for k in 0 ..< a.wagY1.len:
        h.update(a.wagY1[k])
      for k in 0 ..< a.wagY2.len:
        h.update(a.wagY2[k])
    of akRotor:
      h.update(a.omega)
      h.update(a.lastVi)
      h.update(a.lastThrust)
      h.update(a.lastTorque)
    of akSphere:
      h.update(a.radius)
