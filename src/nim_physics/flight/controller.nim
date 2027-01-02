## Minimal 60 Hz autopilot, command limiting and actuator dynamics.
## Controller integrals: alphaIntegral in degrees, speedIntegral in m/s^2;
## verticalSpeedCmd is stored in ft/s, as in the controller equations.
from cg/universal_finite_check_nim/src/finite_check_lib import isFiniteBits, allFinite3, allFinite4, allFinite
import std/math
import ../math/[vec3, quat, scalar]
import ./aircraft
from cg/universal_variable_mass3d_nim/src/variable_mass3d_lib import gimbalStep

export aircraft

type
  AutopilotCommand*[T: SomeFloat] = object
    altitudeM*, airspeed*, bank*: T
    useAlpha*: bool
    alpha*: T

  FlightScheduleEntry*[T: SomeFloat] = object
    timeS*: float64
    mode*: FlightControlMode
    controls*: FlightCommand[T]
    autopilot*: AutopilotCommand[T]
  FlightSchedule*[T: SomeFloat] = seq[FlightScheduleEntry[T]]

  ControllerState*[T: SomeFloat] = object
    alphaIntegral*, speedIntegral*, verticalSpeedCmd*: T
    held*: FlightCommand[T]
    nextTick*: int64
    lastUpdateS*: float64
    forceUpdate*: bool
    started*: bool
    updates*: uint64

func flightTimeTolerance*[T: SomeFloat](timeS: float64): float64 {.inline.} =
  max(1e-9, 4.0 * float64(eps[T]()) * max(timeS, 1.0))

func wrapFlightAngle*(a: float64): float64 =
  var r = a - 2.0 * PI * floor((a + PI) / (2.0 * PI))
  if r <= -PI: r += 2.0 * PI
  if r > PI: r -= 2.0 * PI
  r

func finiteAutopilot*[T: SomeFloat](c: AutopilotCommand[T]): bool =
  allFinite4(c.altitudeM, c.airspeed, c.bank, c.alpha)

func limitFlightCommand*[T: SomeFloat](s: AircraftSet[T]; cmd: FlightCommand[T];
    policy: BoundaryPolicy): tuple[cmd: FlightCommand[T], flags: FlightFlags] =
  checkFlight(finiteCommand(cmd), "flight command is not finite")
  result.cmd = cmd
  if cmd.throttle < T(0) or cmd.throttle > T(1):
    result.flags.incl ffThrottle
    result.cmd.throttle = clamp(cmd.throttle, T(0), T(1))
  template lim(field: untyped; limit: T; flag: FlightFlag) =
    if abs(cmd.field) > limit:
      result.flags.incl flag
      result.cmd.field = clamp(cmd.field, -limit, limit)
  lim(elevator, s.limits.elevator, ffElevator)
  lim(aileron, s.limits.aileron, ffAileron)
  lim(rudder, s.limits.rudder, ffRudder)
  if policy == bpStrict and result.flags != {}:
    failFlight("flight command is outside the control limits")

func advanceActuator*[T: SomeFloat](angle, command, rate, limit, timeConstant, h: T): T =
  let lag = angle + (command - angle) * (T(1) - exp(-h / timeConstant))
  gimbalStep(angle, lag, rate, limit, h)

func advanceFlightActuators*[T: SomeFloat](s: AircraftSet[T]; surfaces: var FlightCommand[T];
    cmd: FlightCommand[T]; h: T) =
  let l = s.limits
  surfaces.elevator = advanceActuator(surfaces.elevator, cmd.elevator, l.elevatorRate, l.elevator, l.timeConstant, h)
  surfaces.aileron = advanceActuator(surfaces.aileron, cmd.aileron, l.aileronRate, l.aileron, l.timeConstant, h)
  surfaces.rudder = advanceActuator(surfaces.rudder, cmd.rudder, l.rudderRate, l.rudder, l.timeConstant, h)
  surfaces.throttle = cmd.throttle

func resetAutopilot*[T: SomeFloat](c: var ControllerState[T]; previous: FlightCommand[T]) =
  let updates = c.updates
  c = ControllerState[T](held: previous, forceUpdate: true, updates: updates)

type
  ControllerInput*[T: SomeFloat] = object
    position*, velocity*, rates*: Vec3[T] ## world position and velocity; aerospace rates
    orientation*: Quat[T]
    surfaces*: FlightCommand[T]

func updateAutopilot*[T: SomeFloat](c: var ControllerState[T]; s: AircraftSet[T];
    cmd: AutopilotCommand[T]; x: ControllerInput[T]; envAtm: AtmosphereConfig[T];
    wind: Vec3[T]; gravity: T; timeS: float64): tuple[cmd: FlightCommand[T], flags: FlightFlags] =
  const D = 180.0 / PI
  let tol = flightTimeTolerance[T](timeS)
  if not (c.forceUpdate or timeS + tol >= float64(c.nextTick) / 60.0):
    result.cmd = c.held
    return
  let airWorld = x.velocity - wind
  let airBody = engineToAerospace(rotate(conj(x.orientation), airWorld))
  let ad = airAngles(airBody)
  if ad.speed < T(5):
    let limited = limitFlightCommand(s, c.held, bpClampFlag)
    result.cmd = limited.cmd
    result.flags = {ffLowSpeed}
    return

  let dt = if c.started: timeS - c.lastUpdateS else: 1.0 / 60.0
  var fl: FlightFlags
  let g = float64(gravity)
  let m = float64(s.mass)
  let v = float64(ad.speed)
  let air = flightAir(envAtm, x.position.y, ad.speed)
  let qbar = float64(air.dynamicPressure)
  let pressureRef = 300.0 * FlightPoundForce / (FlightFeet * FlightFeet)
  let sc = clamp(pressureRef / max(qbar, 1e-6), 0.45, 3.0)
  let e = flightEuler(x.orientation)
  let th = float64(e.pitch)
  let ph = float64(e.bank)
  let al = float64(ad.alpha) * D
  let be = float64(ad.beta) * D
  let p = float64(x.rates.x)
  let q = float64(x.rates.y)
  let r = float64(x.rates.z)
  let vz = float64(x.velocity.y)
  let gamma = arctan2(vz, hypot(float64(x.velocity.x), float64(x.velocity.z)))
  template tab1(t: untyped; a: float64): float64 = float64(t.lookupTable(T(a)).value)
  template tab2(t: untyped; a, b: float64): float64 = float64(t.lookupTable(T(a), T(b)).value)

  var alphaCmd = 0.0
  if cmd.useAlpha:
    alphaCmd = clamp(float64(cmd.alpha) * D, -5.0, 20.0)
  else:
    let dh = (float64(cmd.altitudeM) - float64(x.position.y)) / FlightFeet
    var raw = clamp(0.4 * dh, -105.0, 135.0)
    let lim = sqrt(2.0 * 7.0 * abs(dh))
    raw = clamp(raw, -lim, lim)
    let old = float64(c.verticalSpeedCmd)
    let vc = old + clamp(raw - old, -13.0 * dt, 16.0 * dt)
    c.verticalSpeedCmd = T(vc)
    let az = clamp(1.1 * (vc - vz / FlightFeet), -16.0, 20.0)
    let gf = g / FlightFeet
    let n = clamp((cos(gamma) + az / gf) / max(cos(ph), 0.15), 0.2, 5.0)
    let needed = n * m * g
    let qs = qbar * float64(s.wingArea)
    var lift: array[6, float64]
    for k in 0 ..< 6:
      lift[k] = -tab1(s.tables.cz, float64(-5 + 5 * k)) * qs
    if needed <= lift[0]:
      alphaCmd = -5.0
    elif needed >= lift[5]:
      alphaCmd = 20.0
    else:
      alphaCmd = 20.0
      for k in 0 ..< 5:
        if lift[k + 1] != lift[k] and
            ((needed >= lift[k] and needed <= lift[k + 1]) or (needed <= lift[k] and needed >= lift[k + 1])):
          alphaCmd = float64(-5 + 5 * k) + 5.0 * (needed - lift[k]) / (lift[k + 1] - lift[k])
          break

  var moments: array[5, float64]
  let cgTerm = tab1(s.tables.cz, alphaCmd) * (float64(s.xcgRef) - float64(s.xcg))
  for k in 0 ..< 5:
    moments[k] = tab2(s.tables.cm, alphaCmd, float64(-24 + 12 * k)) + cgTerm
  var ff = 0.0
  if moments[0] <= 0.0:
    ff = -24.0
  elif moments[4] >= 0.0:
    ff = 24.0
  else:
    for k in 0 ..< 4:
      if moments[k] > 0.0 and moments[k + 1] <= 0.0:
        ff = float64(-24 + 12 * k) + 12.0 * moments[k] / (moments[k] - moments[k + 1])
        break

  let omega = g * tan(clamp(ph, -1.4, 1.4)) / max(v, 100.0 * FlightFeet)
  let qff = omega * cos(th) * sin(ph)
  let rff = omega * cos(th) * cos(ph)

  template bounded(raw: float64; lo, hi: float64): float64 =
    if raw < lo or raw > hi:
      fl.incl ffControlSaturated
    clamp(raw, lo, hi)

  let elevLimit = min(24.0, float64(s.limits.elevator) * D)
  let rawElev = ff + sc * (1.6 * (al - alphaCmd) + float64(c.alphaIntegral) + 1.25 * (q - qff) * D)
  let elev = bounded(rawElev, -elevLimit, elevLimit)
  let di = 0.8 * (al - alphaCmd) * dt
  if rawElev == elev or (rawElev > elevLimit and di < 0.0) or (rawElev < -elevLimit and di > 0.0):
    c.alphaIntegral = T(clamp(float64(c.alphaIntegral) + di, -15.0, 15.0))

  let pcmd = clamp(1.6 * wrapFlightAngle(float64(cmd.bank) - ph), -1.5, 1.5)
  let ailLimit = float64(s.limits.aileron) * D
  let rudLimit = float64(s.limits.rudder) * D
  let ail = bounded(-sc * 0.32 * (pcmd - p) * D, -ailLimit, ailLimit)
  let rud = bounded(sc * (-0.8 * be + 0.35 * (r - rff) * D), -rudLimit, rudLimit)

  let co = aeroCoefficients(s, AeroInput[T](airspeed: ad.speed, alpha: ad.alpha, beta: ad.beta,
    rates: x.rates, elevator: x.surfaces.elevator, aileron: x.surfaces.aileron, rudder: x.surfaces.rudder))
  let direction = vec3(float64(airBody.x) / v, float64(airBody.y) / v, float64(airBody.z) / v)
  let aero = vec3(float64(co.cx), float64(co.cy), float64(co.cz)) * (qbar * float64(s.wingArea))
  let drag = -dot(aero, direction)
  let ev = float64(cmd.airspeed) - v
  let required = drag + m * g * sin(gamma) + m * (0.35 * ev + float64(c.speedIntegral))
  let axial = required / max(cos(float64(ad.alpha)) * cos(float64(ad.beta)), 0.5)
  let inv = inverseThrust(s, T(axial), x.position.y, air.mach)
  let rawThrottle = float64(inv.throttle)
  let throttle = bounded(rawThrottle, 0.0, 1.0)
  if not inv.feasible: fl.incl ffControlSaturated
  if (throttle > 0.0 and throttle < 1.0) or (throttle <= 0.0 and ev > 0.0) or (throttle >= 1.0 and ev < 0.0):
    let il = 8.0 * FlightFeet
    c.speedIntegral = T(clamp(float64(c.speedIntegral) + 0.04 * ev * dt, -il, il))

  if abs(th) > 80.0 / D or cos(ph) < 0.15:
    fl.incl ffAttitude

  result.cmd = FlightCommand[T](throttle: T(throttle), elevator: T(elev / D),
    aileron: T(ail / D), rudder: T(rud / D))
  c.held = result.cmd
  c.started = true
  c.forceUpdate = false
  c.lastUpdateS = timeS
  inc c.updates
  var k = int64(floor((timeS + tol) * 60.0))
  if k < 0: k = 0
  while float64(k) / 60.0 <= timeS + tol: inc k
  while k > 0 and float64(k - 1) / 60.0 > timeS + tol: dec k
  c.nextTick = k
  result.flags = fl
