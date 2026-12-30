## Build Slice 72 (vault Notes 285-287): variable-mass rigid bodies.
##
## Types and thin wrappers for the world variable-mass component
## (dynamics/world_variable_mass.nim, included from world.nim). No world import.
## Kernels come from Cartograph widgets:
## * universal-variable-mass3d-nim 1.0.0: tank column mass properties, drained slice,
##   jet damping, exhaust ledger, gimbal.
## * universal-slosh-emm-nim 1.0.0: Dodge/Bauer first-mode pendulum, Mikishev damping,
##   pendulum bob substep.
## * universal-orbital-nbody3d-nim 1.0.1: tsiolkovskySubstep (exact finite burn; used by the world step).
## * universal-inertia3d-nim: combineMassProperties (Steiner composite).

import std/math
import ../math/vec3
import ./arena
from cg/universal_inertia3d_nim/src/inertia3d_lib as cgInertia import nil
from cg/universal_variable_mass3d_nim/src/variable_mass3d_lib as cgVm import nil
from cg/universal_slosh_emm_nim/src/slosh_emm_lib as cgSlosh import nil

type
  VmError* = enum
    vmOk, vmNotCompound, vmNotDynamic, vmBadParam, vmMisalignedTank, vmBadHandle

  VariableMassHandle* = distinct int32

  VmTankDesc*[T: SomeFloat] = object
    centerBody*: Vec3[T]   ## tank centre, body COM frame at attach
    axis*: int             ## principal axis index 0/1/2 (tank +axis = "up" in the tank)
    axisSign*: T           ## +1 or -1
    radius*, height*: T    ## cylinder
    density*: T            ## liquid density
    propMass*: T           ## initial liquid mass (<= capacity = density*pi*r^2*height)
    slosh*: bool           ## first-mode Dodge/Bauer pendulum
    kinViscosity*: T       ## for Mikishev damping (0 -> default 1e-6)

  VmEngineDesc*[T: SomeFloat] = object
    tank*: int             ## feeding tank
    nozzleBody*: Vec3[T]   ## nozzle exit, body COM frame at attach
    axisBody*: Vec3[T]     ## nominal thrust direction (unit)
    mdotMax*, exhaustVel*: T
    gimbalMax*, gimbalRateMax*: T   ## rad, rad/s (two-axis, about axes perpendicular to axisBody)

  VmAttach* = object
    handle*: VariableMassHandle
    err*: VmError

  VmTank*[T: SomeFloat] = object
    desc*: VmTankDesc[T]
    center*: Vec3[T]        ## current tank centre in the body COM frame
    prop*: T                ## current liquid mass (rigid part + bob)
    bobMass*: T             ## slosh bob mass m1 (0: no bob)
    bobPos*, bobVel*: Vec3[T] ## world
    m1*, L1*, H1*, H0*, gamma*, omega1*: T  ## current first-mode parameters
    sloshActive*: bool      ## false while frozen (|g_app| < VmSloshFreezeAccel)
    lastReaction*: Vec3[T]  ## impulse given to the body by the bob in the last substep

  VmEngine*[T: SomeFloat] = object
    desc*: VmEngineDesc[T]
    nozzle*: Vec3[T]        ## current nozzle position in the body COM frame
    axis*, a1*, a2*: Vec3[T] ## unit thrust axis and gimbal axes (body frame)
    throttle*: T
    hoverAccel*: T          ## > 0: per-substep feed-forward throttle m*hoverAccel/(mdotMax*ve)
    pitch*, yaw*, cmdPitch*, cmdYaw*: T
    lastDir*: Vec3[T]       ## world thrust direction of the last substep
    lastDm*, lastDv*: T

  VmVehicle*[T: SomeFloat] = object
    alive*: bool
    body*: BodyHandle
    compound*: int32
    dryMass*: T
    dryCom*: Vec3[T]        ## current, body COM frame
    dryInertia*: Vec3[T]
    bodyMass*: T            ## current body mass (dry + liquid rigid parts, no bobs)
    bodyInertia*: Vec3[T]   ## current diagonal body inertia (body axes)
    tanks*: seq[VmTank[T]]
    engines*: seq[VmEngine[T]]
    comShift*: Vec3[T]      ## cumulative CoM shift since attach (attach frame)
    ledgerMass*: T
    ledgerLin*: Vec3[T]
    ledgerAng*: Vec3[T]     ## exhaust moment (c + r_e) x dP about the world origin
    feedAng*: Vec3[T]       ## internal feed-flow / bob re-seat moment (Note 288)
    prevVmeas*: Vec3[T]
    hasPrev*: bool
    prevV1*: Vec3[T]         ## velocity the last VM substep left (lagged solver correction of the hinge velocity)
    lastAngImpulse*: Vec3[T] ## thrust moment + jet damping of the last substep (world, about CoM)
    lastJetDamping*: Vec3[T]
    lastMomentumFix*: Vec3[T] ## slosh re-seat linear correction of the last substep
    substeps*: uint64

  VmPart*[T: SomeFloat] = tuple[props: cgInertia.MassProperties[T], localXf: cgInertia.Transform3D[T]]

  VariableMassSystem*[T: SomeFloat] = object
    vehicles*: seq[VmVehicle[T]]
    activeCount*: int
    parts*: seq[VmPart[T]]   ## derived scratch (never serialized)

const
  VmSloshFreezeAccel* = 0.05  ## |g_app| below this freezes the slosh bob (OQ-S72-4)
  VmDefaultKinViscosity* = 1e-6
  VmSloshMinDepthRatio* = 0.01  ## depth/radius below which the first mode is dropped (Note 288, OQ-S72-8)
  VmBobCouplingClamp* = 0.5     ## bob mass <= 0.5 x effective body mass at the bob lever (Note 287 section 6)

func `==`*(a, b: VariableMassHandle): bool {.borrow.}

func isActive*[T: SomeFloat](s: VariableMassSystem[T]): bool {.inline.} =
  s.activeCount > 0

func initVariableMassSystem*[T: SomeFloat](): VariableMassSystem[T] =
  VariableMassSystem[T]()

func toVv*[T: SomeFloat](v: Vec3[T]): array[3, T] {.inline.} = [v.x, v.y, v.z]
func fromVv*[T: SomeFloat](v: array[3, T]): Vec3[T] {.inline.} = vec3(v[0], v[1], v[2])

func vmAxisUnit*[T: SomeFloat](axis: int; sign: T): Vec3[T] {.inline.} =
  fromVv(cgVm.axisUnit[T](axis, sign))

func vmCapacity*[T: SomeFloat](d: VmTankDesc[T]): T {.inline.} =
  d.density * T(PI) * d.radius * d.radius * d.height

func vmLiquidHeight*[T: SomeFloat](d: VmTankDesc[T]; prop: T): T {.inline.} =
  cgVm.liquidHeight(d.radius, d.height, d.density, prop)

func vmLiquidCom*[T: SomeFloat](d: VmTankDesc[T]; center: Vec3[T]; prop: T): Vec3[T] {.inline.} =
  fromVv(cgVm.liquidCom(d.radius, d.height, d.density, prop, d.axis, d.axisSign, toVv(center)))

func vmSliceCenter*[T: SomeFloat](d: VmTankDesc[T]; center: Vec3[T]; propOld, propNew: T): Vec3[T] {.inline.} =
  fromVv(cgVm.liquidSliceCenter(d.radius, d.height, d.density, propOld, propNew, d.axis, d.axisSign, toVv(center)))

func vmColumn*[T: SomeFloat](d: VmTankDesc[T]; center: Vec3[T]; prop: T; rigidMass: T = T(-1);
                             rigidOffset: T = T(0)): tuple[mass, liquidHeight: T; com, inertia: Vec3[T]] {.inline.} =
  let c = cgVm.tankColumnMassProps(d.radius, d.height, d.density, prop, d.axis, d.axisSign, toVv(center),
                                   rigidMass, rigidOffset)
  (mass: c.mass, liquidHeight: c.liquidHeight, com: fromVv(c.com), inertia: fromVv(c.inertia))

func vmSloshMode*[T: SomeFloat](d: VmTankDesc[T]; prop: T): tuple[massRatio, length, hingeHeight: T] {.inline.} =
  let m = cgSlosh.dodgeCylinderMode(d.radius, vmLiquidHeight(d, prop))
  (massRatio: m.massRatio, length: m.length, hingeHeight: m.hingeHeight)

func vmKinViscosity*[T: SomeFloat](d: VmTankDesc[T]): T {.inline.} =
  if d.kinViscosity > T(0): d.kinViscosity else: T(VmDefaultKinViscosity)

func vmMikishev*[T: SomeFloat](d: VmTankDesc[T]; prop, gMag: T): T {.inline.} =
  cgSlosh.mikishevDamping(d.radius, vmLiquidHeight(d, prop), vmKinViscosity(d), gMag)

func vmRigidOffset*[T: SomeFloat](prop, massRatio, length, hingeHeight: T): T {.inline.} =
  cgSlosh.rigidPartOffset(prop, cgSlosh.SloshMode[T](massRatio: massRatio, length: length,
                                                       hingeHeight: hingeHeight))

func vmSloshFrequencyHz*[T: SomeFloat](d: VmTankDesc[T]; prop, gMag: T): T {.inline.} =
  cgSlosh.naturalFrequencyHz(d.radius, vmLiquidHeight(d, prop), gMag)

func vmJetDamping*[T: SomeFloat](dm: T; rE, omega: Vec3[T]): Vec3[T] {.inline.} =
  fromVv(cgVm.jetDampingImpulse(dm, toVv(rE), toVv(omega)))

func vmThrustMoment*[T: SomeFloat](rE, impulse: Vec3[T]): Vec3[T] {.inline.} =
  fromVv(cgVm.thrustAngularImpulse(toVv(rE), toVv(impulse)))

func vmEffectiveExhaustVelocity*[T: SomeFloat](massAfter, dv, dm: T): T {.inline.} =
  cgVm.effectiveExhaustVelocity(massAfter, dv, dm)

proc vmLedgerStep*[T: SomeFloat](mass: var T; lin, ang: var Vec3[T]; dm: T; materialVel, impulse,
                                 exitPoint: Vec3[T]): Vec3[T] {.inline.} =
  var led = cgVm.ExhaustLedger[T](mass: mass, linMom: toVv(lin), angMom: toVv(ang))
  result = fromVv(cgVm.exhaustLedgerStep(led, dm, toVv(materialVel), toVv(impulse), toVv(exitPoint)))
  mass = led.mass
  lin = fromVv(led.linMom)
  ang = fromVv(led.angMom)

func vmGimbalStep*[T: SomeFloat](angle, command, rateMax, angleMax, h: T): T {.inline.} =
  cgVm.gimbalStep(angle, command, rateMax, angleMax, h)

func vmGimbalBasis*[T: SomeFloat](axis: Vec3[T]): tuple[a1, a2: Vec3[T]] {.inline.} =
  let b = cgVm.perpendicularBasis(toVv(axis))
  (a1: fromVv(b.a1), a2: fromVv(b.a2))

func vmGimbalDirection*[T: SomeFloat](e: VmEngine[T]): Vec3[T] {.inline.} =
  fromVv(cgVm.gimbalDirection(toVv(e.axis), toVv(e.a1), toVv(e.a2), e.pitch, e.yaw))

proc vmBobStep*[T: SomeFloat](xBob, vBob: var Vec3[T]; bobMass: T; xHinge, vHinge: Vec3[T]; carrierMass: T;
                              gravity: Vec3[T]; length, dampCoef, h: T): tuple[impulse, at: Vec3[T]] {.inline.} =
  var xb: array[3, T] = [xBob.x, xBob.y, xBob.z]
  var vb: array[3, T] = [vBob.x, vBob.y, vBob.z]
  let r = cgSlosh.sloshBobStep(xb, vb, bobMass, toVv(xHinge), toVv(vHinge), carrierMass, toVv(gravity),
                               length, dampCoef, h)
  xBob = fromVv(xb)
  vBob = fromVv(vb)
  (impulse: fromVv(r.impulse), at: fromVv(r.appliedAt))

func vmPart*[T: SomeFloat](mass: T; com: Vec3[T]; inertia: Vec3[T]): VmPart[T] {.inline.} =
  let z = T(0)
  (props: cgInertia.MassProperties[T](
     mass: mass, com: cgInertia.Vec3[T](x: com.x, y: com.y, z: com.z),
     inertiaAtCom: cgInertia.Mat3[T](cols: [cgInertia.Vec3[T](x: inertia.x, y: z, z: z),
                                            cgInertia.Vec3[T](x: z, y: inertia.y, z: z),
                                            cgInertia.Vec3[T](x: z, y: z, z: inertia.z)])),
   localXf: cgInertia.Transform3D[T](rotation: cgInertia.Quat[T](x: z, y: z, z: z, w: T(1)),
                                     translation: cgInertia.Vec3[T](x: z, y: z, z: z)))

proc vmCombine*[T: SomeFloat](parts: openArray[VmPart[T]]): tuple[mass: T; com: Vec3[T]; diag: Vec3[T]; offMax: T] =
  ## combineMassProperties (inertia3d widget). Returns the diagonal of the composite inertia in
  ## body axes (no re-diagonalisation, Note 287 step 3) and the largest off-diagonal magnitude.
  let mp = cgInertia.combineMassProperties(parts)
  let m = mp.inertiaAtCom
  result.mass = mp.mass
  result.com = vec3(mp.com.x, mp.com.y, mp.com.z)
  result.diag = vec3(m.cols[0].x, m.cols[1].y, m.cols[2].z)
  result.offMax = max(abs(m.cols[1].x), max(abs(m.cols[2].x), abs(m.cols[2].y)))
