## Thin engine adapter for 3D Electromagnetics & Magneto-Mechanics.
##
## Live-imports Cartograph widget universal-electromagnetics3d-nim (zero shadow duplication)
## and defines EmSystem[T] with pre-allocated substep scratch buffers for 0 B steady-state allocs.

import cg/universal_electromagnetics3d_nim/src/electromagnetics3d_lib as em_lib
import ../math/[vec3, mat3, quat]
import ../dynamics/arena
import ../determinism

export em_lib.EmMu0, em_lib.EmMu0Over4Pi, em_lib.EmSpeedOfLight
export em_lib.EmVec3, em_lib.EmMat3, em_lib.EmDipolePairResult, em_lib.EmEddySheetResult, em_lib.EmCoilLoopSpec
export em_lib.`+`, em_lib.`-`, em_lib.`*`, em_lib.emVec3, em_lib.zeroEmVec3, em_lib.emDot, em_lib.emCross, em_lib.emLenSq, em_lib.emLen, em_lib.emNorm
export em_lib.zeroEmMat3, em_lib.emMat3TransposeMul
export em_lib.ellipticKE
export em_lib.dipoleFieldAndJacobian, em_lib.dipolePairInteract
export em_lib.biotSavartSegmentAndJacobian, em_lib.biotSavartCircularLoopAndJacobian
export em_lib.solenoidLoops, em_lib.helmholtzPair, em_lib.maxwellGradientPair
export em_lib.eddyThinSheetClosedForm, em_lib.eddySphereExpEuler
export em_lib.stepBoris, em_lib.stepHigueraCary

type
  EmConfig*[T: SomeFloat] = object
    globalDipoleSoftening*: T
    enableDipoleDipole*: bool
    enableCoilReactions*: bool
    wakeAccelThreshold*: T
    wakeAngAccelThreshold*: T
    speedOfLight*: T

  EmRigidDipole*[T: SomeFloat] = object
    body*: BodyHandle
    momentLocal*: Vec3[T]
    softening*: T
    active*: bool

  EmConductingSphere*[T: SomeFloat] = object
    body*: BodyHandle
    sigma*: T
    radius*: T
    active*: bool

  EmConductingSheet*[T: SomeFloat] = object
    body*: BodyHandle
    localPoint*, localNormal*: Vec3[T]
    v0*: T
    softening*: T
    active*: bool

  EmCircularLoop*[T: SomeFloat] = object
    body*: BodyHandle
    localCenter*, localAxis*: Vec3[T]
    radius*, current*: T
    active*: bool

  EmCurrentSegment*[T: SomeFloat] = object
    body*: BodyHandle
    localP0*, localP1*: Vec3[T]
    current*, coreRadius*: T
    active*: bool

  EmPusherKind* = enum
    epBoris
    epHigueraCary

  EmChargedParticle*[T: SomeFloat] = object
    pos*, vel*: Vec3[T]
    qOverM*: T
    pusher*: EmPusherKind
    active*: bool

  EmSubstepScratch*[T: SomeFloat] = object
    dipoleDenseIdx*: seq[int32]
    dipolePos*: seq[Vec3[T]]
    dipoleRot*: seq[Quat[T]]
    dipoleMoment*: seq[Vec3[T]]
    dipoleLinVel*: seq[Vec3[T]]
    dipoleForce*: seq[Vec3[T]]
    dipoleTorque*: seq[Vec3[T]]
    dipoleSleeping*: seq[uint8]
    dipoleDynamic*: seq[uint8]

    loopDenseIdx*: seq[int32]
    loopCenter*: seq[Vec3[T]]
    loopAxis*: seq[Vec3[T]]
    loopBodyPos*: seq[Vec3[T]]
    loopBodyRot*: seq[Quat[T]]
    loopForce*: seq[Vec3[T]]
    loopTorque*: seq[Vec3[T]]
    loopDynamic*: seq[uint8]
    loopSleeping*: seq[uint8]

    segDenseIdx*: seq[int32]
    segP0*: seq[Vec3[T]]
    segP1*: seq[Vec3[T]]
    segBodyPos*: seq[Vec3[T]]
    segBodyRot*: seq[Quat[T]]
    segForce*: seq[Vec3[T]]
    segTorque*: seq[Vec3[T]]
    segDynamic*: seq[uint8]
    segSleeping*: seq[uint8]

    sheetDenseIdx*: seq[int32]
    sheetPoint*: seq[Vec3[T]]
    sheetNormal*: seq[Vec3[T]]
    sheetBodyPos*: seq[Vec3[T]]
    sheetBodyRot*: seq[Quat[T]]
    sheetLinVel*: seq[Vec3[T]]
    sheetAngVel*: seq[Vec3[T]]
    sheetForce*: seq[Vec3[T]]
    sheetTorque*: seq[Vec3[T]]
    sheetDynamic*: seq[uint8]
    sheetSleeping*: seq[uint8]

    wakeList*: seq[int32]

  EmSystem*[T: SomeFloat] = object
    cfg*: EmConfig[T]
    uniformB*, uniformE*: Vec3[T]
    dipoles*: seq[EmRigidDipole[T]]
    conductors*: seq[EmConductingSphere[T]]
    sheets*: seq[EmConductingSheet[T]]
    loops*: seq[EmCircularLoop[T]]
    segments*: seq[EmCurrentSegment[T]]
    particles*: seq[EmChargedParticle[T]]
    scratch*: EmSubstepScratch[T]

func toEmVec3*[T: SomeFloat](v: Vec3[T]): EmVec3[T] {.inline.} =
  emVec3(v.x, v.y, v.z)

func fromEmVec3*[T: SomeFloat](v: EmVec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func fromEmMat3*[T: SomeFloat](m: EmMat3[T]): Mat3[T] {.inline.} =
  mat3FromColumns(fromEmVec3(m.c0), fromEmVec3(m.c1), fromEmVec3(m.c2))

func defaultEmConfig*[T: SomeFloat](): EmConfig[T] {.inline.} =
  EmConfig[T](
    globalDipoleSoftening: T(0),
    enableDipoleDipole: true,
    enableCoilReactions: true,
    wakeAccelThreshold: T(0.05),
    wakeAngAccelThreshold: T(0.05),
    speedOfLight: T(EmSpeedOfLight),
  )

func initEmSystem*[T: SomeFloat](cfg: EmConfig[T] = defaultEmConfig[T]()): EmSystem[T] =
  EmSystem[T](
    cfg: cfg,
    uniformB: zeroVec3[T](),
    uniformE: zeroVec3[T](),
    dipoles: @[],
    conductors: @[],
    sheets: @[],
    loops: @[],
    segments: @[],
    particles: @[],
  )

func isActive*[T: SomeFloat](sys: EmSystem[T]): bool {.inline.} =
  sys.dipoles.len > 0 or
  sys.conductors.len > 0 or
  sys.sheets.len > 0 or
  sys.loops.len > 0 or
  sys.segments.len > 0 or
  sys.particles.len > 0 or
  lengthSq(sys.uniformB) > T(0) or
  lengthSq(sys.uniformE) > T(0)

proc hashEmSystem*[T: SomeFloat](h: var StateHasher; sys: EmSystem[T]) =
  ## Canonical FNV-1a hash of active EmSystem state (called conditionally when sys.isActive()).
  # Slice 63 hash-gap fix: the 6 cfg fields.
  h.update(sys.cfg.globalDipoleSoftening)
  h.updateUint64(if sys.cfg.enableDipoleDipole: 1'u64 else: 0'u64)
  h.updateUint64(if sys.cfg.enableCoilReactions: 1'u64 else: 0'u64)
  h.update(sys.cfg.wakeAccelThreshold)
  h.update(sys.cfg.wakeAngAccelThreshold)
  h.update(sys.cfg.speedOfLight)
  h.update(sys.uniformB)
  h.update(sys.uniformE)
  h.updateUint64(uint64(sys.dipoles.len))
  for d in sys.dipoles:
    h.updateUint64(uint64(d.body.index))
    h.updateUint64(uint64(d.body.gen))
    h.update(d.momentLocal)
    h.update(d.softening)
    h.updateUint64(if d.active: 1'u64 else: 0'u64)
  h.updateUint64(uint64(sys.conductors.len))
  for c in sys.conductors:
    h.updateUint64(uint64(c.body.index))
    h.updateUint64(uint64(c.body.gen))
    h.update(c.sigma)
    h.update(c.radius)
    h.updateUint64(if c.active: 1'u64 else: 0'u64)
  h.updateUint64(uint64(sys.sheets.len))
  for s in sys.sheets:
    h.updateUint64(uint64(s.body.index))
    h.updateUint64(uint64(s.body.gen))
    h.update(s.localPoint)
    h.update(s.localNormal)
    h.update(s.v0)
    h.update(s.softening)
    h.updateUint64(if s.active: 1'u64 else: 0'u64)
  h.updateUint64(uint64(sys.loops.len))
  for lp in sys.loops:
    h.updateUint64(uint64(lp.body.index))
    h.updateUint64(uint64(lp.body.gen))
    h.update(lp.localCenter)
    h.update(lp.localAxis)
    h.update(lp.radius)
    h.update(lp.current)
    h.updateUint64(if lp.active: 1'u64 else: 0'u64)
  h.updateUint64(uint64(sys.segments.len))
  for sg in sys.segments:
    h.updateUint64(uint64(sg.body.index))
    h.updateUint64(uint64(sg.body.gen))
    h.update(sg.localP0)
    h.update(sg.localP1)
    h.update(sg.current)
    h.update(sg.coreRadius)
    h.updateUint64(if sg.active: 1'u64 else: 0'u64)
  h.updateUint64(uint64(sys.particles.len))
  for p in sys.particles:
    h.update(p.pos)
    h.update(p.vel)
    h.update(p.qOverM)
    h.updateUint64(uint64(ord(p.pusher)))
    h.updateUint64(if p.active: 1'u64 else: 0'u64)
