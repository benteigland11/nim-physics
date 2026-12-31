## Pure, allocation-free generic engine, Karnopp stick-slip clutch and automatic transmission.
## The driveline Jacobian maps wheel speeds to the driven side of the clutch; lossless gearing
## and open differentials satisfy tau * sum(J_i * wheel_i) = sum((J_i * tau) * wheel_i).

import std/math

const
  MaxCurvePoints* = 16
  MaxGears* = 8

type
  EngineParams*[T: SomeFloat] = object
    inertia*, maxTorque*, idleRpm*, maxRpm*: T
    limiterBand*: T               ## Torque falls linearly to zero over [maxRpm, maxRpm + limiterBand]
    frictionB0*, frictionB1*: T
    frictionEpsilon*: T           ## Angular speed below which friction changes linearly through zero [rad/s]
    curveCount*: int32
    curveRpm*, curveFrac*: array[MaxCurvePoints, T]
    idleGain*: T

  TransmissionMode* = enum
    tmManual
    tmAuto

  TransmissionParams*[T: SomeFloat] = object
    gearCount*: int32
    gearRatios*: array[MaxGears, T]
    reverseRatio*: T
    clutchCapacity*: T            ## N*m at the clutch
    mode*: TransmissionMode
    shiftUpRpm*, shiftDownRpm*: T
    switchTime*, clutchReleaseTime*, switchLatency*: T
    launchRpm*: T
    slipLimit*: T           ## No upshift above this driven-wheel slip ratio
    idleRpm*: T                   ## Engine idle speed used by the launch clutch
    standstillRpmFactor*: T ## Clutch opens below idleRpm * factor when nearly stopped
    directionChangeSpeed*: T ## m/s; direction changes only below this speed
    standstillSpeed*: T      ## m/s; chassis speed regarded as nearly stopped

  DrivetrainState*[T: SomeFloat] = object
    omegaE*: T
    gear*: int32                  ## -1 reverse, 0 neutral, 1..gearCount
    clutchU*: T
    switchLeft*, releaseLeft*, latencyLeft*: T
    pendingGear*: int32
    engineWork*, frictionWork*, clutchHeat*, driveWork*, ledgerResidualMax*: T
    # Additional diagnostics and driven-side speed feedback
    driveRpm*: T                  ## Magnitude of driven-side speed at the clutch [rpm]
    stuck*: bool
    engineTorque*, clutchTorque*, lastResidual*, lastClutchHeat*, lastEngineWork*: T

func defaultTransmissionParams*[T: SomeFloat](idleRpm: T): TransmissionParams[T] =
  ## Default thresholds; every field remains adjustable by the caller.
  TransmissionParams[T](
    slipLimit: T(0.1), idleRpm: idleRpm, standstillRpmFactor: T(1.05),
    directionChangeSpeed: T(0.5), standstillSpeed: T(0.2))

func rpmFromOmega*[T: SomeFloat](omega: T): T {.inline.} =
  omega * T(60.0 / (2.0 * PI))

func omegaFromRpm*[T: SomeFloat](rpm: T): T {.inline.} =
  rpm * T((2.0 * PI) / 60.0)

func evalTorqueCurve*[T: SomeFloat](p: EngineParams[T]; rpm: T): T =
  ## Piecewise-linear normalized torque; constant beyond the end points. An empty curve is flat.
  let n = clamp(int(p.curveCount), 0, MaxCurvePoints)
  if n == 0:
    return T(1)
  if rpm <= p.curveRpm[0]:
    return p.curveFrac[0]
  for i in 1 ..< n:
    if rpm <= p.curveRpm[i]:
      let span = p.curveRpm[i] - p.curveRpm[i - 1]
      if span <= T(0):
        return p.curveFrac[i]
      let a = (rpm - p.curveRpm[i - 1]) / span
      return p.curveFrac[i - 1] + a * (p.curveFrac[i] - p.curveFrac[i - 1])
  p.curveFrac[n - 1]

func evalEngineTorque*[T: SomeFloat](p: EngineParams[T]; omega, throttle: T): T =
  ## Governor raises throttle below idle; the rev limiter cuts torque without clamping speed.
  if omega <= T(0):
    return T(0)
  let rpm = rpmFromOmega(omega)
  var governor = T(0)
  if p.idleRpm > T(0):
    governor = clamp(p.idleGain * (p.idleRpm - rpm) / p.idleRpm, T(0), T(1))
  let effective = max(throttle, governor)
  var limiter = T(1)
  if p.limiterBand > T(0):
    if rpm >= p.maxRpm + p.limiterBand:
      limiter = T(0)
    elif rpm > p.maxRpm:
      limiter = (p.maxRpm + p.limiterBand - rpm) / p.limiterBand
  elif rpm > p.maxRpm:
    limiter = T(0)
  effective * p.maxTorque * evalTorqueCurve(p, rpm) * limiter

func evalEngineFriction*[T: SomeFloat](p: EngineParams[T]; omega: T): T =
  ## Coulomb plus viscous engine friction, linear through zero within frictionEpsilon.
  let magnitude = p.frictionB0 + p.frictionB1 * abs(omega)
  if p.frictionEpsilon > T(0) and abs(omega) <= p.frictionEpsilon:
    magnitude * (omega / p.frictionEpsilon)
  elif omega > T(0):
    magnitude
  elif omega < T(0):
    -magnitude
  else:
    T(0)

func solveKarnopp*[T: SomeFloat](vStar, K, capacity: T): tuple[tau: T, stuck: bool] =
  ## Stick torque vStar/K if within capacity, else slide at capacity * sign(vStar).
  let ts = vStar / K
  if abs(ts) <= capacity: (ts, true)
  else: ((if vStar > T(0): capacity else: -capacity), false)

func clutchHeatStep*[T: SomeFloat](h, tau, omegaEbar, driveSpeedBar: T): T =
  ## Midpoint-power clutch dissipation over one step.
  h * tau * (omegaEbar - driveSpeedBar)

func ledgerRelativeResidual*[T: SomeFloat](balance, energyFlow: T): T =
  ## Absolute imbalance divided by the sum of absolute energy terms transferred.
  ## Zero flow with zero imbalance is closed; a nonzero imbalance with no flow is infinite.
  let a = abs(balance)
  if a != a or energyFlow != energyFlow: return T(NaN)
  if energyFlow > T(0): a / energyFlow
  elif a == T(0): T(0)
  else: T(Inf)

func maxLedgerResidual*[T: SomeFloat](a, b: T): T {.inline.} =
  if a != a: a
  elif b != b: b
  else: max(a, b)

func currentGearRatio*[T: SomeFloat](p: TransmissionParams[T]; s: DrivetrainState[T]): T =
  ## Ratio used by the driveline; zero (clutch open) in neutral and while switching.
  if s.switchLeft > T(0):
    return T(0)
  if s.gear < 0:
    return p.reverseRatio
  if s.gear == 0 or s.gear > p.gearCount or s.gear > MaxGears:
    return T(0)
  p.gearRatios[int(s.gear) - 1]

func countdown[T: SomeFloat](timer: var T; h: T) {.inline.} =
  timer = timer - h
  if timer <= h * T(1e-4):
    timer = T(0)

func beginShift[T: SomeFloat](state: var DrivetrainState[T]; params: TransmissionParams[T]; target: int32) =
  state.switchLeft = if state.gear != 0: params.switchTime else: T(0)
  state.gear = target
  state.pendingGear = target
  state.releaseLeft = params.clutchReleaseTime
  state.latencyLeft = params.switchLatency
  state.clutchU = T(0)

func updateManualTransmission*[T: SomeFloat](
  state: var DrivetrainState[T];
  params: TransmissionParams[T];
  gearRequest: int32;
  clutchPedal: T) =
  ## Manual gear changes take effect on the next step, engaged or not.
  state.gear = clamp(gearRequest, -1'i32, params.gearCount)
  state.pendingGear = state.gear
  state.switchLeft = T(0)
  state.releaseLeft = T(0)
  state.latencyLeft = T(0)
  state.clutchU = clamp(T(1) - clutchPedal, T(0), T(1))

func updateAutoTransmission*[T: SomeFloat](
  state: var DrivetrainState[T];
  params: TransmissionParams[T];
  h, rpm: T;
  rpmRising, wheelsSlipping: bool;
  throttle, forwardSpeed: T) =
  ## Automatic shift sequence: switch (clutch open), ramp engagement, then wait for latency.
  ## state.driveRpm is the driven-side speed referred to the clutch; callers set it before this call.
  var target = state.gear
  let nearlyStopped = abs(forwardSpeed) < params.directionChangeSpeed
  if state.gear == 0:
    target = if throttle > T(0): 1'i32 elif throttle < T(0) and nearlyStopped: -1'i32 else: 0'i32
  elif throttle < T(0) and state.gear > 0:
    if nearlyStopped:
      target = -1
  elif throttle > T(0) and state.gear < 0:
    if nearlyStopped:
      target = 1
  elif state.latencyLeft <= T(0) and state.switchLeft <= T(0) and state.gear > 0:
    if rpmRising and not wheelsSlipping and rpm > params.shiftUpRpm:
      if state.gear < params.gearCount:
        target = state.gear + 1
    elif rpm < params.shiftDownRpm:
      if state.gear > 1:
        target = state.gear - 1

  if target != state.gear:
    beginShift(state, params, target)
    if state.switchLeft > T(0):
      return
    if state.releaseLeft <= T(0):
      state.clutchU = T(1)
  elif state.switchLeft > T(0):
    countdown(state.switchLeft, h)
    state.clutchU = T(0)
    if state.switchLeft > T(0) or state.releaseLeft > T(0):
      return
    state.clutchU = T(1)
  elif state.releaseLeft > T(0):
    countdown(state.releaseLeft, h)
    state.clutchU = if params.clutchReleaseTime > T(0):
      T(1) - state.releaseLeft / params.clutchReleaseTime
    else:
      T(1)
  else:
    state.clutchU = T(1)
    countdown(state.latencyLeft, h)

  if state.gear == 0:
    state.clutchU = T(0)
    return

  let stoppedWheels = abs(forwardSpeed) <= params.standstillSpeed and
                      state.driveRpm <= params.idleRpm * T(0.25)
  if (state.gear == 1 or state.gear == -1) and
     (state.driveRpm < params.launchRpm):
    var launch = T(0)
    if params.launchRpm > params.idleRpm:
      launch = clamp((rpm - params.idleRpm) / (params.launchRpm - params.idleRpm), T(0), T(1))
    elif rpm > params.idleRpm:
      launch = T(1)
    state.clutchU = launch
    state.releaseLeft = T(0)

  # Hard braking may lock the driven wheels while the chassis is still skidding.
  # Open the automatic clutch before the engine is dragged below idle in any gear.
  let coastingNearIdle = throttle == T(0) and
    state.driveRpm < params.idleRpm * params.standstillRpmFactor
  if rpm < params.idleRpm * params.standstillRpmFactor and (stoppedWheels or coastingNearIdle or
      state.driveRpm <= params.idleRpm * T(0.25)):
    state.clutchU = T(0)
