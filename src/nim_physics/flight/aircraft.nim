## Aircraft data, frame conversion, aerodynamic coefficients, engine and loads.
from cg/universal_finite_check_nim/src/finite_check_lib import isFiniteBits, allFinite3, allFinite4, allFinite
import std/math
import ../math/[scalar, vec3, mat3, quat, inertia]
import ./flight_types
import ./aero_tables
import ./atmosphere

export flight_types, aero_tables, atmosphere

type
  ControlLimits*[T: SomeFloat] = object
    elevator*, aileron*, rudder*: T          ## positive symmetric limits, rad
    elevatorRate*, aileronRate*, rudderRate*: T
    timeConstant*: T
  DampingIndex* = enum diCXq, diCYr, diCYp, diCZq, diClr, diClp, diCmq, diCnr, diCnp
  AeroTables*[T: SomeFloat] = object
    cx*, cm*, cz*, cl*, cn*: FlightTable[T]
    dlda*, dldr*, dnda*, dndr*: FlightTable[T]
    damping*: array[DampingIndex, FlightTable[T]]
  EngineTables*[T: SomeFloat] = object
    idle*, military*, maximum*: FlightTable[T]
  AircraftSet*[T: SomeFloat] = object
    name*: string
    revision*: string
    mass*, wingArea*, span*, chord*, xcg*, xcgRef*: T
    inertiaBody*: Mat3[T]            ## about CG, aerospace axes
    engineMomentum*: T
    limits*: ControlLimits[T]
    tables*: AeroTables[T]
    engine*: EngineTables[T]
    provenance*: seq[DataProvenance]
  AeroInput*[T: SomeFloat] = object
    airspeed*, alpha*, beta*: T
    rates*: Vec3[T]                  ## aerospace p, q, r, rad/s
    elevator*, aileron*, rudder*: T  ## actual surface deflections, rad
  AeroCoefficients*[T: SomeFloat] = object
    cx*, cy*, cz*, cl*, cm*, cn*: T
    flags*: FlightFlags
  FlightWrench*[T: SomeFloat] = object
    aeroForce*, thrustForce*, aeroMoment*, engineMoment*: Vec3[T] ## aerospace
    coefficients*: AeroCoefficients[T]
    air*: FlightAir[T]
    thrust*: T
    flags*: FlightFlags
  ThrottleSolution*[T: SomeFloat] = object
    feasible*: bool
    power*, throttle*: T

const
  CanonicalAlphaDeg* = [-10.0, -5.0, 0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0]
  CanonicalElevatorDeg* = [-24.0, -12.0, 0.0, 12.0, 24.0]
  CanonicalAbsBetaDeg* = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0]
  CanonicalBetaDeg* = [-30.0, -20.0, -10.0, 0.0, 10.0, 20.0, 30.0]
  CanonicalEngineAltitudeFt* = [0.0, 10000.0, 20000.0, 30000.0, 40000.0, 50000.0]
  CanonicalEngineMach* = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]

func aerospaceToEngine*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, -v.z, v.y)

func engineToAerospace*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.z, -v.y)

func inertiaToEngine*[T: SomeFloat](i: Mat3[T]): Mat3[T] =
  mat3FromColumns(
    aerospaceToEngine(i * engineToAerospace(vec3(T(1), T(0), T(0)))),
    aerospaceToEngine(i * engineToAerospace(vec3(T(0), T(1), T(0)))),
    aerospaceToEngine(i * engineToAerospace(vec3(T(0), T(0), T(1)))))

func flightOrientation*[T: SomeFloat](heading, pitch, bank: T): Quat[T] =
  quatFromAxisAngle(vec3(T(0), T(1), T(0)), -heading) *
    quatFromAxisAngle(vec3(T(0), T(0), T(1)), pitch) *
    quatFromAxisAngle(vec3(T(1), T(0), T(0)), bank)

func flightEuler*[T: SomeFloat](q: Quat[T]): tuple[heading, pitch, bank: T] =
  let f = rotate(q, vec3(T(1), T(0), T(0)))
  let u = rotate(q, vec3(T(0), T(1), T(0)))
  let r = rotate(q, vec3(T(0), T(0), T(1)))
  (heading: arctan2(f.z, f.x), pitch: arcsin(clamp(f.y, T(-1), T(1))), bank: arctan2(-r.y, u.y))

func inertiaProblem*[T: SomeFloat](i: Mat3[T]): string =
  ## Empty when the tensor describes a physically valid rigid body.
  var scale = T(0)
  for c in 0 ..< 3:
    for r in 0 ..< 3:
      let v = component(i.cols[c], r)
      if not isFiniteBits(v): return "inertia is not finite"
      scale = max(scale, abs(v))
  if scale <= T(0): return "inertia is zero"
  let tol = T(64) * eps[T]() * scale
  for c in 0 ..< 3:
    for r in 0 ..< c:
      if abs(component(i.cols[c], r) - component(i.cols[r], c)) > tol:
        return "inertia is not symmetric"
  var n = i
  for c in 0 ..< 3:
    n.cols[c] = n.cols[c] / scale
  let e = symEigen3x3(n).eigenvalues
  let a = e.x
  let b = e.y
  let c = e.z
  if not finiteVec(e) or a <= T(0) or b <= T(0) or c <= T(0):
    return "principal moments of inertia must be positive"
  let rt = T(64) * eps[T]()
  if a > b + c + rt or b > a + c + rt or c > a + b + rt:
    return "principal moments of inertia violate the triangle inequality"
  ""

func sameAxis[T: SomeFloat](a: seq[T]; b: openArray[float64]): bool =
  if a.len != b.len: return false
  for i in 0 ..< a.len:
    if a[i] != T(b[i]): return false
  true

func checkTable[T: SomeFloat](t: FlightTable[T]; x: openArray[float64]; y: openArray[float64] = []) =
  validateFlightTable(t)
  checkFlight(sameAxis(t.x, x) and sameAxis(t.y, y), "aircraft table axes differ from the built-in F-16 axes")

proc validateAircraftSet*[T: SomeFloat](s: AircraftSet[T]) =
  assertFlightFloat(T)
  for v in [s.mass, s.wingArea, s.span, s.chord]:
    checkFlight(isFiniteBits(v) and v > T(0), "aircraft mass and geometry must be finite and positive")
  checkFlight(isFiniteBits(s.xcg) and s.xcg >= T(0) and s.xcg <= T(1), "aircraft CG must be in [0, 1]")
  checkFlight(allFinite3(s.xcgRef, s.engineMomentum, T(0)), "aircraft reference CG or engine momentum is not finite")
  let l = s.limits
  for v in [l.elevator, l.aileron, l.rudder, l.elevatorRate, l.aileronRate, l.rudderRate, l.timeConstant]:
    checkFlight(isFiniteBits(v) and v > T(0), "aircraft control limits must be finite and positive")
  let p = inertiaProblem(s.inertiaBody)
  checkFlight(p.len == 0, p)
  let t = s.tables
  checkTable(t.cx, CanonicalAlphaDeg, CanonicalElevatorDeg)
  checkTable(t.cm, CanonicalAlphaDeg, CanonicalElevatorDeg)
  checkTable(t.cz, CanonicalAlphaDeg)
  checkTable(t.cl, CanonicalAlphaDeg, CanonicalAbsBetaDeg)
  checkTable(t.cn, CanonicalAlphaDeg, CanonicalAbsBetaDeg)
  checkTable(t.dlda, CanonicalAlphaDeg, CanonicalBetaDeg)
  checkTable(t.dldr, CanonicalAlphaDeg, CanonicalBetaDeg)
  checkTable(t.dnda, CanonicalAlphaDeg, CanonicalBetaDeg)
  checkTable(t.dndr, CanonicalAlphaDeg, CanonicalBetaDeg)
  for d in DampingIndex:
    checkTable(t.damping[d], CanonicalAlphaDeg)
  checkTable(s.engine.idle, CanonicalEngineAltitudeFt, CanonicalEngineMach)
  checkTable(s.engine.military, CanonicalEngineAltitudeFt, CanonicalEngineMach)
  checkTable(s.engine.maximum, CanonicalEngineAltitudeFt, CanonicalEngineMach)

func toFloat64Aircraft*[T: SomeFloat](s: AircraftSet[T]): AircraftSet[float64] =
  func cv(a: seq[T]): seq[float64] =
    result = newSeq[float64](a.len)
    for i in 0 ..< a.len: result[i] = float64(a[i])
  func ct(t: FlightTable[T]): FlightTable[float64] =
    FlightTable[float64](x: cv(t.x), y: cv(t.y), values: cv(t.values))
  result.name = s.name
  result.revision = s.revision
  result.mass = float64(s.mass)
  result.wingArea = float64(s.wingArea)
  result.span = float64(s.span)
  result.chord = float64(s.chord)
  result.xcg = float64(s.xcg)
  result.xcgRef = float64(s.xcgRef)
  for c in 0 ..< 3:
    let v = s.inertiaBody.cols[c]
    result.inertiaBody.cols[c] = vec3(float64(v.x), float64(v.y), float64(v.z))
  result.engineMomentum = float64(s.engineMomentum)
  let l = s.limits
  result.limits = ControlLimits[float64](
    elevator: float64(l.elevator), aileron: float64(l.aileron), rudder: float64(l.rudder),
    elevatorRate: float64(l.elevatorRate), aileronRate: float64(l.aileronRate),
    rudderRate: float64(l.rudderRate), timeConstant: float64(l.timeConstant))
  result.tables.cx = ct(s.tables.cx)
  result.tables.cm = ct(s.tables.cm)
  result.tables.cz = ct(s.tables.cz)
  result.tables.cl = ct(s.tables.cl)
  result.tables.cn = ct(s.tables.cn)
  result.tables.dlda = ct(s.tables.dlda)
  result.tables.dldr = ct(s.tables.dldr)
  result.tables.dnda = ct(s.tables.dnda)
  result.tables.dndr = ct(s.tables.dndr)
  for d in DampingIndex:
    result.tables.damping[d] = ct(s.tables.damping[d])
  result.engine.idle = ct(s.engine.idle)
  result.engine.military = ct(s.engine.military)
  result.engine.maximum = ct(s.engine.maximum)
  result.provenance = s.provenance
  when T isnot float64:
    ## Restore canonical axes that were rounded when the original set was cast to T.
    func restore(a: var seq[float64]; canonical: openArray[float64]) =
      if a.len != canonical.len: return
      for i in 0 ..< a.len:
        if a[i] != float64(T(canonical[i])):
          return
      for i in 0 ..< a.len:
        a[i] = canonical[i]
    restore(result.tables.cx.x, CanonicalAlphaDeg)
    restore(result.tables.cx.y, CanonicalElevatorDeg)
    restore(result.tables.cm.x, CanonicalAlphaDeg)
    restore(result.tables.cm.y, CanonicalElevatorDeg)
    restore(result.tables.cz.x, CanonicalAlphaDeg)
    restore(result.tables.cl.x, CanonicalAlphaDeg)
    restore(result.tables.cl.y, CanonicalAbsBetaDeg)
    restore(result.tables.cn.x, CanonicalAlphaDeg)
    restore(result.tables.cn.y, CanonicalAbsBetaDeg)
    restore(result.tables.dlda.x, CanonicalAlphaDeg)
    restore(result.tables.dlda.y, CanonicalBetaDeg)
    restore(result.tables.dldr.x, CanonicalAlphaDeg)
    restore(result.tables.dldr.y, CanonicalBetaDeg)
    restore(result.tables.dnda.x, CanonicalAlphaDeg)
    restore(result.tables.dnda.y, CanonicalBetaDeg)
    restore(result.tables.dndr.x, CanonicalAlphaDeg)
    restore(result.tables.dndr.y, CanonicalBetaDeg)
    for d in DampingIndex:
      restore(result.tables.damping[d].x, CanonicalAlphaDeg)
    restore(result.engine.idle.x, CanonicalEngineAltitudeFt)
    restore(result.engine.idle.y, CanonicalEngineMach)
    restore(result.engine.military.x, CanonicalEngineAltitudeFt)
    restore(result.engine.military.y, CanonicalEngineMach)
    restore(result.engine.maximum.x, CanonicalEngineAltitudeFt)
    restore(result.engine.maximum.y, CanonicalEngineMach)


func ranged[T: SomeFloat](v, lo, hi: T; flag: FlightFlag; flags: var FlightFlags): T {.inline.} =
  if v < lo:
    flags.incl flag
    lo
  elif v > hi:
    flags.incl flag
    hi
  else: v

func degreesWithin[T: SomeFloat](rad, loDeg, hiDeg: T; flag: FlightFlag; flags: var FlightFlags): T {.inline.} =
  ## Angles are compared in radians so an exact converted endpoint remains valid.
  let lo = radOf(loDeg)
  let hi = radOf(hiDeg)
  let c = ranged(rad, lo, hi, flag, flags)
  if c == lo: loDeg
  elif c == hi: hiDeg
  else: clamp(degOf(c), loDeg, hiDeg)

func aeroCoefficients*[T: SomeFloat](s: AircraftSet[T]; input: AeroInput[T];
    policy: BoundaryPolicy = bpClampFlag): AeroCoefficients[T] =
  checkFlight(allFinite4(input.airspeed, input.alpha, input.beta, input.elevator) and
    allFinite3(input.aileron, input.rudder, T(0)) and finiteVec(input.rates),
    "aerodynamic input is not finite")
  checkFlight(input.airspeed >= T(0), "airspeed is negative")
  var fl: FlightFlags
  let a = degreesWithin(input.alpha, T(-10), T(45), ffAlpha, fl)
  let b = degreesWithin(input.beta, T(-30), T(30), ffBeta, fl)
  let e24 = degreesWithin(input.elevator, T(-24), T(24), ffElevator, fl)
  var e25Flags: FlightFlags
  let e25 = degreesWithin(input.elevator, T(-25), T(25), ffElevator, e25Flags)
  let da = degOf(input.aileron)
  let dr = degOf(input.rudder)
  if abs(input.aileron) > s.limits.aileron: fl.incl ffAileron
  if abs(input.rudder) > s.limits.rudder: fl.incl ffRudder

  let ab = abs(b)
  let sign = if b < T(0): T(-1) else: T(1)
  template tb: untyped = s.tables
  var cx = tb.cx.lookupTable(a, e24, policy).value
  var cy = T(-0.02) * b + T(0.021) * (da / T(20)) + T(0.086) * (dr / T(30))
  let br = b * (T(PI) / T(180))
  var cz = tb.cz.lookupTable(a, policy).value * (T(1) - br * br) - T(0.19) * (e25 / T(25))
  var cl = sign * tb.cl.lookupTable(a, ab, policy).value +
    tb.dlda.lookupTable(a, b, policy).value * da / T(20) +
    tb.dldr.lookupTable(a, b, policy).value * dr / T(30)
  var cm = tb.cm.lookupTable(a, e24, policy).value
  var cn = sign * tb.cn.lookupTable(a, ab, policy).value +
    tb.dnda.lookupTable(a, b, policy).value * da / T(20) +
    tb.dndr.lookupTable(a, b, policy).value * dr / T(30)

  var dampingScale = T(0)
  let v = input.airspeed
  if v >= T(5):
    dampingScale = T(0.5) / v
  else:
    fl.incl ffLowSpeed
    if v > T(0):
      let k = v / T(5)
      dampingScale = T(0.5) / T(5) * (k * k * (T(3) - T(2) * k))
  if dampingScale != T(0):
    var d: array[DampingIndex, T]
    for k in DampingIndex:
      d[k] = tb.damping[k].lookupTable(a, policy).value
    let p = input.rates.x
    let q = input.rates.y
    let r = input.rates.z
    let cq = s.chord * dampingScale * q
    let bs = s.span * dampingScale
    cx += cq * d[diCXq]
    cy += bs * (d[diCYr] * r + d[diCYp] * p)
    cz += cq * d[diCZq]
    cl += bs * (d[diClr] * r + d[diClp] * p)
    cm += cq * d[diCmq]
    cn += bs * (d[diCnr] * r + d[diCnp] * p)
  let cg = s.xcgRef - s.xcg
  cm += cz * cg
  cn -= cy * cg * s.chord / s.span
  result = AeroCoefficients[T](cx: cx, cy: cy, cz: cz, cl: cl, cm: cm, cn: cn, flags: fl)

func throttlePower*[T: SomeFloat](throttle: T): T =
  checkFlight(isFiniteBits(throttle), "throttle is not finite")
  if throttle <= T(0.77): T(64.94) * throttle
  else: T(217.38) * throttle - T(117.38)

func powerThrottle*[T: SomeFloat](power: T): T =
  if power <= T(64.94) * T(0.77): power / T(64.94)
  else: (power + T(117.38)) / T(217.38)

func engineKnots*[T: SomeFloat](s: AircraftSet[T]; altitudeM, mach: T;
    policy: BoundaryPolicy = bpClampFlag): tuple[k: array[3, T], flags: FlightFlags] =
  let altFt = altitudeM / T(FlightFeet)
  let idle = s.engine.idle.lookupTable(altFt, mach, policy)
  let mil = s.engine.military.lookupTable(altFt, mach, policy)
  let mx = s.engine.maximum.lookupTable(altFt, mach, policy)
  result.k = [idle.value, mil.value, mx.value]
  if altFt < s.engine.idle.x[0] or altFt > s.engine.idle.x[^1]:
    result.flags.incl ffEngineAltitude
  if mach < s.engine.idle.y[0] or mach > s.engine.idle.y[^1]:
    result.flags.incl ffMach

func engineThrust*[T: SomeFloat](s: AircraftSet[T]; power, altitudeM, mach: T;
    policy: BoundaryPolicy = bpClampFlag): tuple[thrust: T, flags: FlightFlags] =
  checkFlight(isFiniteBits(power), "engine power is not finite")
  let e = engineKnots(s, altitudeM, mach, policy)
  let p = ranged(power, T(0), T(100), ffThrottle, result.flags)
  result.flags = result.flags + e.flags
  if p < T(50):
    result.thrust = e.k[0] + (e.k[1] - e.k[0]) * p / T(50)
  else:
    result.thrust = e.k[1] + (e.k[2] - e.k[1]) * (p - T(50)) / T(50)

func enginePowerStep*[T: SomeFloat](power, throttle, h: T): T =
  checkFlight(allFinite3(power, throttle, h) and h >= T(0), "engine step input is invalid")
  let c = throttlePower(clamp(throttle, T(0), T(1)))
  var target, rate: T
  if c >= T(50) and power >= T(50):
    target = c
    rate = T(5)
  elif c < T(50) and power >= T(50):
    target = T(40)
    rate = T(5)
  else:
    target = if c >= T(50): T(60) else: c
    let dp = target - power
    if dp <= T(25): rate = T(1)
    elif dp >= T(50): rate = T(0.1)
    else: rate = T(1.9) - T(0.036) * dp
  clamp(target + (power - target) * exp(-rate * h), T(0), T(100))

func inverseThrust*[T: SomeFloat](s: AircraftSet[T]; required, altitudeM, mach: T): ThrottleSolution[T] =
  checkFlight(isFiniteBits(required), "required thrust is not finite")
  let k = engineKnots(s, altitudeM, mach).k
  for seg in 0 .. 1:
    let a = k[seg]
    let b = k[seg + 1]
    let start = T(50 * seg)
    if a == b:
      if a == required:
        result.feasible = true
        result.power = start
    elif (required >= a and required <= b) or (required >= b and required <= a):
      result.feasible = true
      if required == a: result.power = start
      elif required == b: result.power = start + T(50)
      else: result.power = start + T(50) * (required - a) / (b - a)
    if result.feasible:
      result.throttle = powerThrottle(result.power)
      return
  var best = 0
  for i in 1 .. 2:
    if abs(k[i] - required) < abs(k[best] - required): best = i
  result.power = T(50 * best)
  result.throttle = powerThrottle(result.power)

func airAngles*[T: SomeFloat](airVelocityBody: Vec3[T]): tuple[speed, alpha, beta: T] =
  let v = airVelocityBody
  let planar = hypot(v.x, v.z)
  result.speed = hypot(planar, v.y)
  if result.speed != T(0):
    result.alpha = arctan2(v.z, v.x)
    result.beta = arctan2(v.y, planar)

func aircraftWrench*[T: SomeFloat](s: AircraftSet[T]; airVelocityBody, rates: Vec3[T];
    altitudeM, power: T; surfaces: FlightCommand[T]; atm: AtmosphereConfig[T];
    policy: BoundaryPolicy = bpClampFlag): FlightWrench[T] =
  checkFlight(finiteVec(airVelocityBody) and finiteVec(rates) and
    allFinite3(altitudeM, power, T(0)) and finiteCommand(surfaces), "aircraft wrench input is not finite")
  let ad = airAngles(airVelocityBody)
  result.air = flightAir(atm, altitudeM, ad.speed)
  let en = engineThrust(s, power, altitudeM, ad.speed / result.air.isa.speedOfSound, policy)
  result.thrust = en.thrust
  result.thrustForce = vec3(en.thrust, T(0), T(0))
  result.flags = result.air.flags + en.flags
  if ad.speed == T(0):
    result.flags.incl ffLowSpeed
    result.coefficients.flags.incl ffLowSpeed
  else:
    result.coefficients = aeroCoefficients(s, AeroInput[T](
      airspeed: ad.speed, alpha: ad.alpha, beta: ad.beta, rates: rates,
      elevator: surfaces.elevator, aileron: surfaces.aileron, rudder: surfaces.rudder), policy)
    let c = result.coefficients
    let qs = result.air.dynamicPressure * s.wingArea
    result.aeroForce = vec3(qs * c.cx, qs * c.cy, qs * c.cz)
    result.aeroMoment = vec3(qs * s.span * c.cl, qs * s.chord * c.cm, qs * s.span * c.cn)
    result.flags = result.flags + c.flags
  result.engineMoment = -cross(rates, vec3(s.engineMomentum, T(0), T(0)))

func finiteWrench*[T: SomeFloat](w: FlightWrench[T]): bool =
  let c = w.coefficients
  finiteVec(w.aeroForce) and finiteVec(w.thrustForce) and finiteVec(w.aeroMoment) and
    finiteVec(w.engineMoment) and isFiniteBits(w.thrust) and
    allFinite4(c.cx, c.cy, c.cz, c.cl) and allFinite3(c.cm, c.cn, T(0)) and
    allFinite4(w.air.isa.temperature, w.air.isa.pressure, w.air.isa.density, w.air.isa.speedOfSound) and
    allFinite3(w.air.isa.dynViscosity, w.air.mach, w.air.dynamicPressure)
