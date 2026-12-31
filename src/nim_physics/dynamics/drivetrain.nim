## Build Slice 82: opt-in vehicle drivetrain. Re-exports Cartograph widget universal-drivetrain-nim.
## Zero-initialised Drivetrain is disabled and leaves the legacy vehicle torque path unchanged.
import cg/universal_drivetrain_nim/src/drivetrain_lib
import ../determinism
export drivetrain_lib

const MaxDrivetrainWheels* = 16

type
  DrivetrainError* = enum
    dtOk
    dtInvalidVehicle
    dtTooManyWheels
    dtUnsupportedDiff
    dtInvalidRatio
    dtInvalidSplit
    dtInvalidEngine
    dtInvalidTransmission
    dtInvalidInput

  DrivetrainInputs*[T: SomeFloat] = object
    gearRequest*: int32
    clutchPedal*: T           ## Manual: 0 = clutch engaged, 1 = clutch fully open

  Drivetrain*[T: SomeFloat] = object
    enabled*: bool
    engine*: EngineParams[T]
    transmission*: TransmissionParams[T]
    axleFinalDrive*: array[4, T]
    axleTorqueSplit*: array[4, T]
    inputs*: DrivetrainInputs[T]
    state*: DrivetrainState[T]
    useGroundFriction*: bool ## Scale tire grip by the contacted ground body's friction (0 = smooth, 1 = tire rating)
    heldViolations*: int64   ## Driven wheel-steps where the brake failed to hold a predicted-held wheel
    # Per-substep scratch, overwritten before use.
    wheelJ*, wheelFree*, wheelCompliance*, wheelStart*, wheelVx*: array[MaxDrivetrainWheels, T]
    wheelHeld*, wheelDriven*: array[MaxDrivetrainWheels, bool]
    engineStart*, frictionTorque*, clutchSlipFree*: T
    # Absolute residual [J] and supplementary residual relative to the largest energy term.
    ledgerAbsResidualMax*, ledgerFlowResidualMax*, lastFlowResidual*: float64
    lastAbsResidual*: float64
    lastLedgerBalance*, lastLedgerFlow*: float64

  DrivetrainReport*[T: SomeFloat] = object
    enabled*: bool
    rpm*: T
    gear*: int32
    clutchU*: T
    stuck*: bool
    engineTorque*, clutchTorque*: T
    clutchHeat*, engineWork*, frictionWork*, driveWork*, aeroHeat*: T
    ledgerResidualMax*: T
    ledgerAbsResidualMax*: float64
    heldViolations*: int64

func defaultHatchbackDrivetrain*[T: SomeFloat](): Drivetrain[T] =
  ## Game-plausible 1.6 L-class front-wheel-drive automatic preset; not data from a measured car.
  ## Engine speed is never clamped: the limiter cuts combustion torque and the idle governor
  ## adds throttle. There is no stall model; a locked clutch may pull the engine below idle.
  result.enabled = true
  result.engine = EngineParams[T](
    inertia: T(0.2), maxTorque: T(150), idleRpm: T(800), maxRpm: T(6500),
    limiterBand: T(400), frictionB0: T(10), frictionB1: T(0.02),
    frictionEpsilon: T(1e-4), curveCount: 6, idleGain: T(3))
  let rpms = [T(800), T(1500), T(2500), T(4000), T(5500), T(7000)]
  let fracs = [T(0.70), T(0.82), T(0.92), T(1.00), T(0.90), T(0.72)]
  for i in 0 ..< 6:
    result.engine.curveRpm[i] = rpms[i]
    result.engine.curveFrac[i] = fracs[i]
  result.transmission = defaultTransmissionParams[T](T(800))
  result.transmission.gearCount = 5
  let gears = [T(3.6), T(2.1), T(1.4), T(1.0), T(0.8)]
  for i in 0 ..< 5:
    result.transmission.gearRatios[i] = gears[i]
  result.transmission.reverseRatio = T(-3.5)
  result.transmission.clutchCapacity = T(300)
  result.transmission.mode = tmAuto
  result.transmission.shiftUpRpm = T(5500)
  result.transmission.shiftDownRpm = T(2500)
  result.transmission.switchTime = T(0.25)
  result.transmission.clutchReleaseTime = T(0.25)
  result.transmission.switchLatency = T(0.5)
  result.transmission.launchRpm = T(2200)
  result.axleFinalDrive = [T(4), T(4), T(1), T(1)]
  result.axleTorqueSplit = [T(1), T(0), T(0), T(0)]
  result.inputs.gearRequest = 1
  result.state.omegaE = omegaFromRpm(T(800))
  result.state.gear = 1
  result.state.pendingGear = 1

func hashDrivetrainValue[T](h: var StateHasher; value: T) =
  when T is SomeFloat:
    h.update(value)
  elif T is bool:
    h.updateUint64(if value: 1'u64 else: 0'u64)
  elif T is SomeInteger or T is enum:
    h.updateUint64(uint64(int64(ord(value))))
  elif T is array:
    for item in value:
      h.hashDrivetrainValue(item)
  elif T is object:
    for field in value.fields:
      h.hashDrivetrainValue(field)
  else:
    {.error: "unsupported drivetrain hash field".}

func hashDrivetrain*[T: SomeFloat](h: var StateHasher; d: Drivetrain[T]) =
  if d.enabled:
    h.updateUint64(0x44525654'u64)
    h.hashDrivetrainValue(d.engine)
    h.hashDrivetrainValue(d.transmission)
    h.hashDrivetrainValue(d.axleFinalDrive)
    h.hashDrivetrainValue(d.axleTorqueSplit)
    h.hashDrivetrainValue(d.inputs)
    h.hashDrivetrainValue(d.state)
    h.hashDrivetrainValue(d.heldViolations)
    h.hashDrivetrainValue(d.useGroundFriction)
    h.hashDrivetrainValue(d.ledgerAbsResidualMax)
    h.hashDrivetrainValue(d.ledgerFlowResidualMax)
