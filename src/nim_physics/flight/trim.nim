## Offline level-flight and steady-turn trim, and longitudinal linearization.
from cg/universal_finite_check_nim/src/finite_check_lib import isFiniteBits, allFinite3, allFinite4, allFinite
import std/[math, algorithm]
import ../math/[vec3, mat3, quat]
import ./aircraft

export aircraft

type
  TurnDirection* = enum tdRight, tdLeft
  TrimStatus* = enum trsOk, trsInfeasible, trsNoConvergence
  TrimReason* = enum trnNone, trnThrustBelowIdle, trnThrustAboveAvailable, trnNoRoot
  TrimResult*[T: SomeFloat] = object
    status*: TrimStatus
    reason*: TrimReason
    airspeed*, altitudeM*, alpha*, beta*, pitch*, bank*, turnRate*: T
    rates*: Vec3[T]
    controls*: FlightCommand[T]
    power*, requiredThrust*: T
    residual*: T
    iterations*: int
  AircraftInit*[T: SomeFloat] = object
    position*: Vec3[T]               ## CG, world
    orientation*: Quat[T]            ## aerodynamic frame -> world
    velocity*: Vec3[T]               ## world ground velocity
    rates*: Vec3[T]                  ## aerospace p, q, r
    power*: T                        ## percent, 0..100
    surfaces*: FlightCommand[T]      ## initial actual deflections
    command*: FlightCommand[T]
    mode*: FlightControlMode
    loadMode*: FlightLoadMode
  LongitudinalLinearization* = object
    a*: array[4, array[4, float64]]  ## [V (m/s), alpha, theta, q]
  FlightEigenvalue* = object
    re*, im*: float64

type
  Vec6 = array[6, float64]
  TrimState = object
    pitch, bank, turnRate: float64
    rates, velocity: Vec3[float64]
    residual: Vec6

const
  TrimScales: Vec6 = [0.05, 5.0 * PI / 180.0, 5000.0 * FlightPoundForce, 0.02, 5.0 * PI / 180.0, 5.0 * PI / 180.0]
  TrimLower: Vec6 = [-10.0 * PI / 180.0, -24.0 * PI / 180.0, -5000.0 * FlightPoundForce, -30.0 * PI / 180.0, -21.5 * PI / 180.0, -30.0 * PI / 180.0]
  TrimUpper: Vec6 = [45.0 * PI / 180.0, 24.0 * PI / 180.0, 100000.0 * FlightPoundForce, 30.0 * PI / 180.0, 21.5 * PI / 180.0, 30.0 * PI / 180.0]

func v64[T: SomeFloat](v: Vec3[T]): Vec3[float64] {.inline.} =
  vec3(float64(v.x), float64(v.y), float64(v.z))

func trimKinematics[T: SomeFloat](airspeed, alpha, beta, bank, turnRate: T):
    tuple[pitch: T, rates, velocity: Vec3[T]] =
  let th = arctan2(sin(bank) * sin(beta) + cos(bank) * sin(alpha) * cos(beta), cos(alpha) * cos(beta))
  (pitch: th,
   rates: vec3(-turnRate * sin(th), turnRate * cos(th) * sin(bank), turnRate * cos(th) * cos(bank)),
   velocity: vec3(airspeed * cos(alpha) * cos(beta), airspeed * sin(beta), airspeed * sin(alpha) * cos(beta)))

func bodyGravity[T: SomeFloat](pitch, bank, g: T): Vec3[T] =
  let q = flightOrientation(T(0), pitch, bank)
  engineToAerospace(rotate(conj(q), vec3(T(0), -g, T(0))))

func trimResidual*[T: SomeFloat](s: AircraftSet[T]; tr: TrimResult[T];
    atm: AtmosphereConfig[T]; gravity: T): seq[T] =
  ## Recompute the normalized steady-flight residual in T from the returned power and surfaces.
  let k = trimKinematics(tr.airspeed, tr.alpha, tr.beta, tr.bank, tr.turnRate)
  let w = aircraftWrench(s, k.velocity, k.rates, tr.altitudeM, tr.power, tr.controls, atm)
  let acc = ((w.aeroForce + w.thrustForce) / s.mass + bodyGravity(k.pitch, tr.bank, gravity) -
    cross(k.rates, k.velocity)) / gravity
  let ang = inverse(s.inertiaBody) * (w.aeroMoment + w.engineMoment -
    cross(k.rates, s.inertiaBody * k.rates))
  if tr.bank == T(0) and tr.turnRate == T(0):
    @[acc.x, acc.z, ang.y]
  else:
    @[acc.x, acc.y, acc.z, ang.x, ang.y, ang.z]

func evaluate(s: AircraftSet[float64]; atm: AtmosphereConfig[float64]; x: Vec6;
    v, alt, g, bank, omega: float64; turning: bool): TrimState =
  let k = trimKinematics(v, x[0], x[3], bank, omega)
  result.pitch = k.pitch
  result.bank = bank
  result.turnRate = omega
  result.rates = k.rates
  result.velocity = k.velocity
  let c = aeroCoefficients(s, AeroInput[float64](airspeed: v, alpha: x[0], beta: x[3], rates: k.rates,
    elevator: x[1], aileron: x[4], rudder: x[5]))
  let air = flightAir(atm, alt, v)
  let qs = air.dynamicPressure * s.wingArea
  let f = vec3(qs * c.cx + x[2], qs * c.cy, qs * c.cz)
  let m = vec3(qs * s.span * c.cl, qs * s.chord * c.cm, qs * s.span * c.cn)
  let acc = (f / s.mass + bodyGravity(k.pitch, bank, g) - cross(k.rates, k.velocity)) / g
  let ang = inverse(s.inertiaBody) * (m - cross(k.rates, s.inertiaBody * k.rates + vec3(s.engineMomentum, 0.0, 0.0)))
  if turning:
    result.residual = [acc.x, acc.y, acc.z, ang.x, ang.y, ang.z]
  else:
    result.residual = [acc.x, acc.z, ang.y, 0.0, 0.0, 0.0]

func maxResidual(r: Vec6; n: int): float64 =
  for i in 0 ..< n:
    if not isFiniteBits(r[i]): return Inf
    result = max(result, abs(r[i]))

func costOf(r: Vec6; n: int): float64 =
  for i in 0 ..< n: result += 0.5 * r[i] * r[i]

func solveLinear(a: var array[6, array[7, float64]]; n: int): tuple[x: Vec6, ok: bool] =
  for c in 0 ..< n:
    var p = c
    for r in c + 1 ..< n:
      if abs(a[r][c]) > abs(a[p][c]): p = r
    if not isFiniteBits(a[p][c]) or abs(a[p][c]) < 1e-300: return
    if p != c: swap(a[p], a[c])
    for r in c + 1 ..< n:
      let f = a[r][c] / a[c][c]
      for k in c .. n:
        a[r][k] -= f * a[c][k]
  for r in countdown(n - 1, 0):
    var sum = a[r][n]
    for k in r + 1 ..< n:
      sum -= a[r][k] * result.x[k]
    result.x[r] = sum / a[r][r]
    if not isFiniteBits(result.x[r]): return
  result.ok = true

proc solveTrim[T: SomeFloat](input: AircraftSet[T]; airspeed, altitudeM, loadFactor: T;
    direction: TurnDirection; atm: AtmosphereConfig[T]; gravity: T): TrimResult[T] =
  assertFlightFloat(T)
  checkFlight(allFinite4(airspeed, altitudeM, loadFactor, gravity), "trim input is not finite")
  checkFlight(airspeed > T(0) and loadFactor >= T(1) and gravity > T(0),
    "trim requires positive airspeed and gravity, and load factor of at least one")
  validateAircraftSet(input)
  let s = toFloat64Aircraft(input)
  let v = float64(airspeed)
  let alt = float64(altitudeM)
  let g = float64(gravity)
  let nLoad = float64(loadFactor)
  let ac = AtmosphereConfig[float64](mode: atm.mode)
  let air = flightAir(ac, alt, v)
  let turning = nLoad != 1.0
  let n = if turning: 6 else: 3
  var bank, omega = 0.0
  if turning:
    let d = if direction == tdRight: 1.0 else: -1.0
    bank = d * arccos(1.0 / nLoad)
    omega = d * g * sqrt(nLoad * nLoad - 1.0) / v

  var x: Vec6
  var totalIterations = 0
  var bestX: Vec6
  var bestResidual = Inf
  var converged = false
  for start in [3.0, 12.0, 25.0, -3.0, 36.0]:
    x = default(Vec6)
    x[0] = start * PI / 180.0
    x[1] = -2.0 * PI / 180.0
    x[2] = clamp(2200.0 * FlightPoundForce * nLoad, TrimLower[2], TrimUpper[2])
    var r = evaluate(s, ac, x, v, alt, g, bank, omega, turning).residual
    for it in 0 ..< 40:
      if maxResidual(r, n) <= 1e-8: break
      inc totalIterations
      var jac: array[6, array[7, float64]]
      for j in 0 ..< n:
        var xp = x
        var xm = x
        xp[j] = min(TrimUpper[j], x[j] + 0.001 * TrimScales[j])
        xm[j] = max(TrimLower[j], x[j] - 0.001 * TrimScales[j])
        let rp = evaluate(s, ac, xp, v, alt, g, bank, omega, turning).residual
        let rm = evaluate(s, ac, xm, v, alt, g, bank, omega, turning).residual
        let interval = (xp[j] - xm[j]) / TrimScales[j]
        for i in 0 ..< n:
          jac[i][j] = (rp[i] - rm[i]) / interval
      for i in 0 ..< n: jac[i][n] = -r[i]
      let sol = solveLinear(jac, n)
      if not sol.ok: break
      var step = sol.x
      var largest = 0.0
      for j in 0 ..< n: largest = max(largest, abs(step[j]))
      if largest > 3.0:
        for j in 0 ..< n: step[j] *= 3.0 / largest
      let cost = costOf(r, n)
      var lambda = 1.0
      var accepted = false
      for trial in 0 ..< 12:
        var candidate = x
        for j in 0 ..< n:
          candidate[j] = clamp(x[j] + lambda * step[j] * TrimScales[j], TrimLower[j], TrimUpper[j])
        let rc = evaluate(s, ac, candidate, v, alt, g, bank, omega, turning).residual
        if costOf(rc, n) <= cost * (1.0 - 1e-4 * lambda) + 1e-30:
          x = candidate
          r = rc
          accepted = true
          break
        lambda *= 0.5
      if not accepted: break
    let mr = maxResidual(r, n)
    if mr < bestResidual:
      bestResidual = mr
      bestX = x
    if mr <= 1e-6:
      converged = true
      break

  let fin = evaluate(s, ac, bestX, v, alt, g, bank, omega, turning)
  result.airspeed = airspeed
  result.altitudeM = altitudeM
  result.alpha = T(bestX[0])
  result.beta = T(bestX[3])
  result.pitch = T(fin.pitch)
  result.bank = T(bank)
  result.turnRate = T(omega)
  result.rates = vec3(T(fin.rates.x), T(fin.rates.y), T(fin.rates.z))
  result.requiredThrust = T(bestX[2])
  result.residual = T(min(bestResidual, float64(float32.high)))
  result.iterations = totalIterations
  result.controls = FlightCommand[T](elevator: T(bestX[1]), aileron: T(bestX[4]), rudder: T(bestX[5]))
  if not converged:
    result.status = trsNoConvergence
    result.reason = trnNoRoot
    return
  let inv = inverseThrust(s, bestX[2], alt, air.mach)
  result.power = T(inv.power)
  result.controls.throttle = T(inv.throttle)
  if inv.feasible:
    result.status = trsOk
    result.reason = trnNone
  else:
    result.status = trsInfeasible
    let k = engineKnots(s, alt, air.mach).k
    if bestX[2] < min(k[0], min(k[1], k[2])):
      result.reason = trnThrustBelowIdle
    else:
      result.reason = trnThrustAboveAvailable

proc trimLevel*[T: SomeFloat](s: AircraftSet[T]; airspeed, altitudeM: T;
    atm: AtmosphereConfig[T]; gravity: T): TrimResult[T] =
  solveTrim(s, airspeed, altitudeM, T(1), tdRight, atm, gravity)

proc trimTurn*[T: SomeFloat](s: AircraftSet[T]; airspeed, altitudeM, loadFactor: T;
    direction: TurnDirection; atm: AtmosphereConfig[T]; gravity: T): TrimResult[T] =
  if loadFactor == T(1):
    return trimLevel(s, airspeed, altitudeM, atm, gravity)
  solveTrim(s, airspeed, altitudeM, loadFactor, direction, atm, gravity)

proc initFromTrim*[T: SomeFloat](s: AircraftSet[T]; tr: TrimResult[T];
    position: Vec3[T]; heading: T; wind: Vec3[T]): AircraftInit[T] =
  validateAircraftSet(s)
  checkFlight(tr.status == trsOk, "cannot initialize an aircraft from an unsuccessful trim")
  checkFlight(finiteVec(position) and finiteVec(wind) and isFiniteBits(heading), "trim initialization input is not finite")
  checkFlight(abs(float64(position.y) - float64(tr.altitudeM)) <= 0.01,
    "initial position altitude differs from the trim altitude")
  let k = trimKinematics(tr.airspeed, tr.alpha, tr.beta, tr.bank, tr.turnRate)
  result.position = position
  result.orientation = flightOrientation(heading, tr.pitch, tr.bank)
  result.velocity = rotate(result.orientation, aerospaceToEngine(k.velocity)) + wind
  result.rates = tr.rates
  result.power = tr.power
  result.surfaces = tr.controls
  result.command = tr.controls
  result.mode = fcmDirectBypassActuators
  result.loadMode = flmFull

type
  Cx = object
    re, im: float64

func `+`(a, b: Cx): Cx = Cx(re: a.re + b.re, im: a.im + b.im)
func `-`(a, b: Cx): Cx = Cx(re: a.re - b.re, im: a.im - b.im)
func `*`(a, b: Cx): Cx = Cx(re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re)
func divide(a, b: Cx): Cx =
  let d = b.re * b.re + b.im * b.im
  Cx(re: (a.re * b.re + a.im * b.im) / d, im: (a.im * b.re - a.re * b.im) / d)
func mag(a: Cx): float64 = hypot(a.re, a.im)

proc linearizeLongitudinal*[T: SomeFloat](s: AircraftSet[T]; tr: TrimResult[T];
    atm: AtmosphereConfig[T]; gravity: T): LongitudinalLinearization =
  validateAircraftSet(s)
  checkFlight(allFinite4(tr.airspeed, tr.altitudeM, tr.alpha, tr.pitch) and isFiniteBits(gravity) and
    gravity > T(0) and tr.airspeed > T(0), "linearization input is invalid")
  let a = toFloat64Aircraft(s)
  let ac = AtmosphereConfig[float64](mode: atm.mode)
  let g = float64(gravity)
  let controls = FlightCommand[float64](throttle: float64(tr.controls.throttle),
    elevator: float64(tr.controls.elevator), aileron: float64(tr.controls.aileron),
    rudder: float64(tr.controls.rudder))
  let invI = inverse(a.inertiaBody)
  proc deriv(x: array[4, float64]): array[4, float64] =
    let v = x[0]
    let al = x[1]
    let th = x[2]
    let q = x[3]
    let vb = vec3(v * cos(al), 0.0, v * sin(al))
    let om = vec3(0.0, q, 0.0)
    let w = aircraftWrench(a, vb, om, float64(tr.altitudeM), float64(tr.power), controls, ac)
    let vd = (w.aeroForce + w.thrustForce) / a.mass + vec3(-g * sin(th), 0.0, g * cos(th)) - cross(om, vb)
    let ang = invI * (w.aeroMoment + w.engineMoment - cross(om, a.inertiaBody * om))
    [dot(vb, vd) / v, (vb.x * vd.z - vb.z * vd.x) / (vb.x * vb.x + vb.z * vb.z), q, ang.y]

  let x0 = [float64(tr.airspeed), float64(tr.alpha), float64(tr.pitch), float64(tr.rates.y)]
  let delta = [0.003048, 1e-4, 1e-4, 1e-4]
  for j in 0 ..< 4:
    var xp = x0
    var xm = x0
    xp[j] += delta[j]
    xm[j] -= delta[j]
    let fp = deriv(xp)
    let fm = deriv(xm)
    for i in 0 ..< 4:
      result.a[i][j] = (fp[i] - fm[i]) / (2.0 * delta[j])

func longitudinalMatrixEigenvalues*(lin: LongitudinalLinearization): seq[FlightEigenvalue] =
  ## Scale the matrix by its largest element for numerical conditioning.
  var scale = 0.0
  for i in 0 ..< 4:
    for j in 0 ..< 4:
      checkFlight(isFiniteBits(lin.a[i][j]), "linearization matrix is not finite")
      scale = max(scale, abs(lin.a[i][j]))
  if scale == 0.0:
    return @[FlightEigenvalue(), FlightEigenvalue(), FlightEigenvalue(), FlightEigenvalue()]
  type M4 = array[4, array[4, float64]]
  var a, b: M4
  for i in 0 ..< 4:
    for j in 0 ..< 4: a[i][j] = lin.a[i][j] / scale
    b[i][i] = 1.0
  var c: array[5, float64]
  c[0] = 1.0
  for k in 1 .. 4:
    var ab: M4
    for i in 0 ..< 4:
      for j in 0 ..< 4:
        for l in 0 ..< 4:
          ab[i][j] += a[i][l] * b[l][j]
    var trc = 0.0
    for i in 0 ..< 4: trc += ab[i][i]
    c[k] = -trc / float64(k)
    for i in 0 ..< 4:
      for j in 0 ..< 4:
        b[i][j] = ab[i][j] + (if i == j: c[k] else: 0.0)

  func poly(z: Cx): Cx =
    result = Cx(re: c[0])
    for k in 1 .. 4:
      result = result * z + Cx(re: c[k])
  func dpoly(z: Cx): Cx =
    result = Cx(re: 4.0 * c[0])
    for k in 1 ..< 4:
      result = result * z + Cx(re: float64(4 - k) * c[k])

  var z: array[4, Cx]
  z[0] = Cx(re: 0.4, im: 0.9)
  for i in 1 ..< 4:
    z[i] = z[i - 1] * z[0]
  for it in 0 ..< 200:
    var change = 0.0
    for i in 0 ..< 4:
      var den = Cx(re: 1.0)
      for j in 0 ..< 4:
        if i != j: den = den * (z[i] - z[j])
      if mag(den) > 0.0:
        let dz = divide(poly(z[i]), den)
        if isFiniteBits(dz.re) and isFiniteBits(dz.im):
          z[i] = z[i] - dz
          change = max(change, mag(dz))
    if change == 0.0: break
  for i in 0 ..< 4:
    for it in 0 ..< 4:
      let p = poly(z[i])
      let d = dpoly(z[i])
      if mag(d) == 0.0: break
      let cand = z[i] - divide(p, d)
      if mag(poly(cand)) < mag(p): z[i] = cand
      else: break
  for i in 0 ..< 4:
    var im = z[i].im
    if abs(im) < 1e-12: im = 0.0
    result.add FlightEigenvalue(re: z[i].re * scale, im: im * scale)
  result.sort(proc (x, y: FlightEigenvalue): int =
    result = cmp(abs(x.im), abs(y.im))
    if result == 0: result = cmp(x.re, y.re)
    if result == 0: result = cmp(y.im, x.im))

proc longitudinalEigenvalues*[T: SomeFloat](s: AircraftSet[T]; tr: TrimResult[T];
    atm: AtmosphereConfig[T]; gravity: T): seq[FlightEigenvalue] =
  longitudinalMatrixEigenvalues(linearizeLongitudinal(s, tr, atm, gravity))
