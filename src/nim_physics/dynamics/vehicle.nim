## 3D Wheeled Vehicle Dynamics, Pacejka MF5.2/6.1 Combined-Slip Tires &
## Bekker-Wong-Reece Terramechanics.
##
## Live-imports Cartograph widget universal-vehicle-tire3d-nim (zero shadow duplication)
## and defines VehicleSystem[T] with arbitrary-wheel-count zero-allocation scratch buffers.

import cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib as vt_lib
import ../math/vec3
import ./arena
import ../determinism
import ./drivetrain
export drivetrain

export vt_lib.PacejkaParams, vt_lib.TireTransientState, vt_lib.TireOutput
export vt_lib.SoilParams, vt_lib.TerramechOutput, vt_lib.DifferentialKind
export vt_lib.defaultPassengerTire, vt_lib.sportTire
export vt_lib.apolloLunarSoil, vt_lib.drySandSoil, vt_lib.sandyLoamSoil
export vt_lib.evalPacejkaCombined, vt_lib.evalPacejkaLinearStiffness
export vt_lib.stepRelaxationAndWheelSpin
export vt_lib.bekkerSmallSinkage, vt_lib.evalBekkerWongReece
export vt_lib.evalAckermann, vt_lib.evalDifferential

type
  WheelConfig*[T: SomeFloat] = object
    hardpointLocal*: Vec3[T]   ## Mount point in chassis frame [m]
    suspDirLocal*: Vec3[T]     ## Downward suspension axis (default (0, -1, 0))
    restLength*: T             ## Uncompressed suspension length [m]
    minLength*: T              ## Bump-stop engagement length [m]
    radius*: T                 ## Wheel radius [m]
    width*: T                  ## Wheel width [m] (for terramechanics)
    inertia*: T                ## Rotational inertia I_w [kg*m^2]
    springK*: T                ## Linear suspension stiffness [N/m]
    bumpDamp*: T               ## Compression damping [N*s/m]
    reboundDamp*: T            ## Extension damping [N*s/m]
    bumpStopK*: T              ## Progressive bump-stop linear stiffness [N/m]
    camberAngle*: T            ## Static camber [rad]
    tire*: PacejkaParams[T]
    clampEllipse*: bool

  WheelState*[T: SomeFloat] = object
    inContact*: bool
    groundBody*: BodyHandle
    groundDenseIdx*: int32
    contactPoint*: Vec3[T]
    contactNormal*: Vec3[T]
    compression*: T
    compressionVel*: T
    suspForce*: T
    normalLoad*: T
    steerAngle*: T
    omega*: T                  ## Spin angular velocity [rad/s]
    spinAngle*: T              ## Integrated wheel angle [rad]
    transient*: TireTransientState[T]
    fx*, fy*, mz*: T
    sinkage*: T

  AxleConfig*[T: SomeFloat] = object
    leftWheel*, rightWheel*: int
    antiRollK*: T              ## Anti-roll bar stiffness [N/m]
    diffKind*: DifferentialKind
    diffLockFactor*: T
    torsenBias*: T
    steerEnabled*: bool
    ackermannFactor*: T
    driveRatio*: T             ## Fraction of total drive torque
    brakeRatio*: T             ## Fraction of total brake torque
    handbrakeRatio*: T         ## Fraction of handbrake torque

  VehicleControls*[T: SomeFloat] = object
    throttle*: T               ## [-1, 1]
    brake*: T                  ## [0, 1]
    handbrake*: T              ## [0, 1]
    steerAngle*: T             ## [rad] (+left in Y-up right-handed frame with +X forward)
    maxDriveTorque*: T         ## [N*m]
    maxBrakeTorque*: T         ## [N*m]
    maxHandbrakeTorque*: T     ## [N*m]

  BodySoilEntry*[T: SomeFloat] = object
    body*: BodyHandle
    soil*: SoilParams[T]

  Vehicle*[T: SomeFloat] = object
    chassis*: BodyHandle
    wheelbase*: T
    wheels*: seq[WheelConfig[T]]
    states*: seq[WheelState[T]]
    axles*: seq[AxleConfig[T]]
    controls*: VehicleControls[T]
    drivetrain*: Drivetrain[T]

  VehicleSystem*[T: SomeFloat] = object
    vehicles*: seq[Vehicle[T]]
    soils*: seq[BodySoilEntry[T]]
    scratchDriveTau*: seq[T]
    scratchBrakeTau*: seq[T]
    scratchWheelForce*: seq[Vec3[T]]
    time*: T

func initVehicleSystem*[T: SomeFloat](): VehicleSystem[T] =
  VehicleSystem[T](
    vehicles: @[],
    soils: @[],
    scratchDriveTau: @[],
    scratchBrakeTau: @[],
    scratchWheelForce: @[],
    time: T(0.0),
  )

func isActive*[T: SomeFloat](sys: VehicleSystem[T]): bool {.inline.} =
  sys.vehicles.len > 0

func hashVehicleSystem*[T: SomeFloat](h: var StateHasher; sys: VehicleSystem[T]) =
  h.updateUint64(uint64(sys.vehicles.len))
  h.update(sys.time)
  for vi in 0 ..< sys.vehicles.len:
    let v = unsafeAddr sys.vehicles[vi]
    h.updateUint64(uint64(v[].states.len))
    for wi in 0 ..< v[].states.len:
      let ws = unsafeAddr v[].states[wi]
      h.updateUint64(if ws[].inContact: 1'u64 else: 0'u64)
      h.update(ws[].compression)
      h.update(ws[].suspForce)
      h.update(ws[].normalLoad)
      h.update(ws[].steerAngle)
      h.update(ws[].omega)
      h.update(ws[].spinAngle)
      h.update(ws[].transient.u)
      h.update(ws[].transient.v)
      h.update(ws[].fx)
      h.update(ws[].fy)
      h.update(ws[].mz)
      h.update(ws[].sinkage)
    if v[].drivetrain.enabled:
      h.hashDrivetrain(v[].drivetrain)
