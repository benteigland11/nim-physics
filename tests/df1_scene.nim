## Shared DF-1 180 s proof-of-viability scene (vault note 368, section 12).
import std/[math, monotimes, times, os, json, strutils, strformat]
import nim_physics

const
  Df1PhaseStart* = [0, 20, 50, 70, 90, 110, 130, 140, 170]
  Df1PhaseName* = ["level_acceleration", "climb", "turn_2g", "recovery_acceleration",
    "turn_3g", "turn_4g", "recovery", "descent", "final_level"]

type
  Df1Sample* = object
    timeS*: float64
    phase*: int
    position*: array[3, float64]
    groundSpeed*, airspeed*, altitude*, alpha*, beta*, bank*, pitch*, mach*: float64
    throttle*, power*, thrust*: float64
    surfaces*, loadFactors*: array[3, float64]
    flags*: FlightFlags

  Df1AircraftResult* = object
    samples*: seq[Df1Sample]
    gain*, climbAltitude*, finalAltitude*, finalBank*: float64
    turnLoad*, turnBeta*, turnAltitudeError*, turnBank*: array[3, float64]
    minAltitude*, minAlpha*, maxAlpha*, maxBeta*, maxMach*: float64
    ledger*: FlightEnergyLedger
    closure*: FlightClosure

  Df1Result* = object
    name*: string
    parallel*, crosswind*: bool
    hz*, substeps*: int
    seconds*: int
    aircraft*: array[2, Df1AircraftResult]
    hashes*: seq[uint64]
    finalHash*: uint64
    serialSubsteps*, teamSubsteps*: uint64
    wallSeconds*: float64
    failures*: seq[string]

func df1Precision*[T: SomeFloat](): string =
  when T is float32: "f32" else: "f64"

proc addDf1Contacts*[T: SomeFloat](w: var PhysicsWorld[T]; islands = 1; ground = true) =
  if ground:
    discard w.createBody(defaultBodyDef[T](
      boxShape(vec3(T(100000), T(10), T(100000))), btStatic,
      pos = vec3(T(0), T(-10), T(0)), mass = T(0)))
  for i in 0 ..< islands:
    let z = T(5000 + 20 * i)
    for j in 0 ..< 2:
      discard w.createBody(defaultBodyDef[T](
        boxShape(vec3(T(0.5), T(0.5), T(0.5))), btDynamic,
        pos = vec3(T(3 * j), T(0.5), z), mass = T(1)))

func df1TeamConfig*(): ParallelWorldConfig =
  result = defaultParallelWorldConfig()
  result.minIntraIslandContacts = 1
  result.minParallelPairs = 1

func df1Phase(t: int): int =
  for i in 0 ..< Df1PhaseStart.len:
    if t >= Df1PhaseStart[i]: result = i

func df1Bank(phase: int): float64 =
  case phase
  of 2: PI / 3
  of 4: -arccos(1.0 / 3.0)
  of 5: arccos(1.0 / 4.0)
  else: 0.0

func df1FiniteState*[T: SomeFloat](a: AircraftState[T]): bool =
  for v in [a.position.x, a.position.y, a.position.z, a.velocity.x, a.velocity.y,
             a.velocity.z, a.orientation.x, a.orientation.y, a.orientation.z,
             a.orientation.w, a.rates.x, a.rates.y, a.rates.z, a.airspeed,
             a.alpha, a.beta, a.mach, a.power, a.thrust, a.loadFactors.x,
             a.loadFactors.y, a.loadFactors.z]:
    if not isFiniteBits(v): return false
  true

# Concrete entry points keep the world's mixin-based solver hooks visible to Nim.
proc df1Parallel64(w: var PhysicsWorld[float64]; dt: float64; pool: var ForkJoinPool;
    pc: ParallelWorldConfig): NumericalDiagnostic =
  w.tryStepParallel(dt, pool, pc)

proc df1Parallel32(w: var PhysicsWorld[float32]; dt: float32; pool: var ForkJoinPool;
    pc: ParallelWorldConfig): NumericalDiagnostic =
  w.tryStepParallel(dt, pool, pc)

proc runDf1Scene*[T: SomeFloat](parallel = true; crosswind = false;
    hz = 60; substeps = 4; seconds = 180): Df1Result =
  let started = getMonoTime()
  result.parallel = parallel
  result.crosswind = crosswind
  result.hz = hz
  result.substeps = substeps
  result.seconds = seconds
  let execution = if parallel: "parallel" else: "serial"
  let air = if crosswind: "crosswind" else: "baseline"
  result.name = df1Precision[T]() & "_" & air & "_" & $hz & "hz_" & $substeps & "sub_" & execution

  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.80665), T(0))
  cfg.substeps = substeps
  cfg.solveOrder = soColoredScalar
  var w = initWorld[T](cfg)
  let wind = if crosswind: vec3(T(0), T(0), T(5)) else: zeroVec3[T]()
  w.setFlightEnvironment(FlightEnvironment[T](
    atmosphere: AtmosphereConfig[T](mode: amIsa1976Geometric), wind: wind))
  w.addDf1Contacts()

  var ids: array[2, AircraftId]
  const altitudes = [300.0, 1000, 1000, 1000, 1000, 1000, 1000, 400, 400]
  const speeds = [160.0, 175, 175, 230, 230, 235, 220, 200, 180]
  for j in 0 .. 1:
    var s = loadAircraftSet[T]("f16-reduced")
    s.xcg = T(0.30)
    if j == 1: s = scaledAircraft(s, T(1.15))
    let pos = vec3(T(0), T(300), T(if j == 0: -500 else: 500))
    let tr = trimLevel(s, T(85), pos.y, w.flightEnvironment().atmosphere, T(9.80665))
    doAssert tr.status == trsOk, "scene initial trim failed"
    ids[j] = w.addAircraft(s, initFromTrim(s, tr, pos, T(0), wind))
    var schedule: FlightSchedule[T]
    for p in 0 ..< Df1PhaseStart.len:
      let sign = if j == 0: 1.0 else: -1.0
      schedule.add FlightScheduleEntry[T](timeS: float64(Df1PhaseStart[p]),
        mode: fcmAutopilot,
        autopilot: AutopilotCommand[T](altitudeM: T(altitudes[p]),
          airspeed: T(speeds[p]), bank: T(sign * df1Bank(p))))
    w.setFlightSchedule(ids[j], schedule)
    result.aircraft[j].minAltitude = Inf
    result.aircraft[j].minAlpha = Inf
    result.aircraft[j].maxAlpha = -Inf

  let forbidden: FlightFlags = {ffAlpha, ffBeta, ffElevator, ffAileron, ffRudder,
    ffAtmosphere, ffEngineAltitude, ffMach, ffLowSpeed, ffContact}

  func fail(r: var Df1Result; j: int; condition: bool; message: string; t: float64) =
    if condition:
      let prefix = "aircraft " & $(if j == 0: 'A' else: 'B') & ": " & message
      for old in r.failures:
        if old.startsWith(prefix): return
      r.failures.add prefix & " (t=" & formatFloat(t, ffDecimal, 2) & " s)"

  func observe(r: var Df1Result; j: int; a: AircraftState[T]; t: float64; first: bool) =
    template ac: untyped = r.aircraft[j]
    let finite = df1FiniteState(a)
    fail(r, j, not finite, "non-finite state", t)
    ac.minAltitude = min(ac.minAltitude, float64(a.altitudeM))
    ac.minAlpha = min(ac.minAlpha, float64(a.alpha))
    ac.maxAlpha = max(ac.maxAlpha, float64(a.alpha))
    ac.maxBeta = max(ac.maxBeta, abs(float64(a.beta)))
    ac.maxMach = max(ac.maxMach, float64(a.mach))
    fail(r, j, a.altitudeM <= T(150), "altitude not above 150 m", t)
    fail(r, j, a.alpha < T(-5 * PI / 180) or a.alpha > T(20 * PI / 180),
      "angle of attack outside [-5, 20] degrees", t)
    fail(r, j, a.mach > T(0.95), "Mach above 0.95", t)
    let fl = a.flags + a.stickyFlags
    fail(r, j, (fl * forbidden) != {}, "forbidden envelope, low-speed or contact flag", t)

  proc sample(r: var Df1Result; w: PhysicsWorld[T]; id: AircraftId; j, k: int) =
    let a = w.aircraftState(id)
    let t = float64(k) / 10.0
    var phase = df1Phase(int(floor(t + 1e-9)))
    let smp = Df1Sample(timeS: t, phase: phase,
      position: [float64(a.position.x), float64(a.position.y), float64(a.position.z)],
      groundSpeed: float64(length(a.velocity)), airspeed: float64(a.airspeed),
      altitude: float64(a.altitudeM), alpha: float64(a.alpha), beta: float64(a.beta),
      bank: float64(a.bank), pitch: float64(a.pitch), mach: float64(a.mach),
      throttle: float64(a.controls.throttle), power: float64(a.power),
      thrust: float64(a.thrust),
      surfaces: [float64(a.surfaces.elevator), float64(a.surfaces.aileron), float64(a.surfaces.rudder)],
      loadFactors: [float64(a.loadFactors.x), float64(a.loadFactors.y), float64(a.loadFactors.z)],
      flags: a.flags)
    r.aircraft[j].samples.add smp

  for j in 0 .. 1:
    observe(result, j, w.aircraftState(ids[j]), 0, true)
    sample(result, w, ids[j], j, 0)

  var pool: ForkJoinPool
  if parallel: pool = initForkJoinPool(4)
  defer:
    if parallel: pool.shutdown()
  let pc = df1TeamConfig()
  let dt = T(1) / T(hz)
  for n in 1 .. hz * seconds:
    var d: NumericalDiagnostic
    if not parallel:
      d = w.tryStep(dt)
    else:
      when T is float64: d = df1Parallel64(w, dt, pool, pc)
      else: d = df1Parallel32(w, dt, pool, pc)
    let t = float64(n) / float64(hz)
    if not d.isOk:
      result.failures.add "numerical fault at t=" & $t & ": " & d.describe()
      break
    for j in 0 .. 1:
      let a = w.aircraftState(ids[j])
      observe(result, j, a, t, false)
      let bi = int(w.arena.denseIndex(a.body))
      fail(result, j, w.arena.sims[bi].linDamping != T(0) or w.arena.sims[bi].angDamping != T(0),
        "damping enabled", t)
      fail(result, j, w.arena.isSleeping(bi), "aircraft fell asleep", t)
      if (n * 10) mod hz == 0:
        sample(result, w, ids[j], j, (n * 10) div hz)
    if n mod (30 * hz) == 0:
      result.hashes.add w.worldStateHash()

  result.finalHash = w.worldStateHash()
  result.serialSubsteps = w.flightKernelSubsteps(fkSerial)
  result.teamSubsteps = w.flightKernelSubsteps(fkTeam)
  let expected = uint64(hz * seconds * substeps)
  if parallel:
    if result.teamSubsteps != expected or result.serialSubsteps != 0:
      result.failures.add "unexpected parallel kernel counters"
  else:
    if result.serialSubsteps != expected or result.teamSubsteps != 0:
      result.failures.add "unexpected serial kernel counters"

  for j in 0 .. 1:
    template ac: untyped = result.aircraft[j]
    ac.ledger = w.flightEnergyLedger(ids[j])
    ac.closure = w.flightEnergyClosure(ids[j])
    const starts = [600, 1000, 1200]
    for turn in 0 .. 2:
      var count = 0
      for k in starts[turn] .. starts[turn] + 100:
        if k < ac.samples.len:
          let s = ac.samples[k]
          inc count
          ac.turnLoad[turn] += s.loadFactors[2]
          ac.turnBank[turn] += s.bank
          ac.turnBeta[turn] = max(ac.turnBeta[turn], abs(s.beta))
          ac.turnAltitudeError[turn] = max(ac.turnAltitudeError[turn], abs(s.altitude - 1000))
      if count > 0:
        ac.turnLoad[turn] /= float64(count)
        ac.turnBank[turn] /= float64(count)
    if seconds == 180:
      fail(result, j, ac.samples.len != 1801, "sample count is not 1801", 180)
      if ac.samples.len == 1801:
        ac.gain = ac.samples[200].airspeed - ac.samples[0].airspeed
        ac.climbAltitude = ac.samples[500].altitude
        ac.finalAltitude = ac.samples[1800].altitude
        ac.finalBank = ac.samples[1800].bank
        fail(result, j, not (ac.gain >= 50), "speed gain below 50 m/s", 20)
        fail(result, j, not (abs(ac.climbAltitude - 1000) <= 30), "climb altitude outside 1000 +/- 30 m", 50)
        for turn in 0 .. 2:
          let target = float64(turn + 2)
          let sign = (if j == 0: 1.0 else: -1.0) * (if turn == 1: -1.0 else: 1.0)
          let tt = float64(starts[turn]) / 10
          fail(result, j, not (abs(ac.turnLoad[turn] - target) <= 0.3), $(turn + 2) & " g mean load outside tolerance", tt)
          fail(result, j, not (ac.turnBeta[turn] <= 2 * PI / 180), $(turn + 2) & " g sideslip above 2 degrees", tt)
          fail(result, j, not (ac.turnAltitudeError[turn] <= 40), $(turn + 2) & " g altitude outside 1000 +/- 40 m", tt)
          fail(result, j, not (ac.turnBank[turn] * sign > 0), $(turn + 2) & " g bank has wrong sign", tt)
        fail(result, j, not (abs(ac.finalAltitude - 400) <= 40), "final altitude outside 400 +/- 40 m", 180)
        fail(result, j, not (abs(ac.finalBank) <= 5 * PI / 180), "final bank above 5 degrees", 180)
    when T is float64:
      const discLimit = 1e-10
      const discFloor = 1.0
      const physLimit = 0.005
    else:
      const discLimit = 1e-5
      const discFloor = 100000.0
      const physLimit = 0.015
    fail(result, j, not (abs(ac.closure.discreteResidualJ) <= discLimit * ac.ledger.discreteAbsJ + discFloor),
      "discrete energy closure failed", float64(seconds))
    fail(result, j, not (ac.closure.physicalRelative <= physLimit), "physical energy closure failed", float64(seconds))
  result.wallSeconds = float64((getMonoTime() - started).inMicroseconds) / 1e6

proc df1Summary*(r: Df1Result): string =
  let status = if r.failures.len == 0: "PASS" else: "FAIL"
  result = &"{r.name}: wall {r.wallSeconds:.3f} s; kernel serial/team {r.serialSubsteps}/{r.teamSubsteps}; hash {r.finalHash}; {status}" & "\n"
  for j in 0 .. 1:
    let a = r.aircraft[j]
    let letter = if j == 0: "A" else: "B"
    let deg = 180.0 / PI
    result.add &"  {letter}: gain20 {a.gain:.3f} m/s; alt50 {a.climbAltitude:.3f} m; turns {a.turnLoad[0]:.4f}/{a.turnLoad[1]:.4f}/{a.turnLoad[2]:.4f} g; "
    result.add &"max turn beta {max(a.turnBeta[0], max(a.turnBeta[1], a.turnBeta[2])) * deg:.4f} deg; "
    result.add &"final alt {a.finalAltitude:.3f} m; final bank {a.finalBank * deg:.4f} deg; min alt {a.minAltitude:.3f} m; "
    result.add &"alpha [{a.minAlpha * deg:.4f}, {a.maxAlpha * deg:.4f}] deg; max beta {a.maxBeta * deg:.4f} deg; max Mach {a.maxMach:.4f}\n"
    let c = a.closure
    result.add &"    E0 {a.ledger.initialEnergyJ:.3f} J; E1 {a.ledger.initialEnergyJ + c.deltaEnergyJ:.3f} J; dE {c.deltaEnergyJ:.3f} J; "
    result.add &"discrete {c.discreteResidualJ:.6f} J ({c.discreteRelative:.6e}); physical {c.physicalResidualJ:.3f} J ({100 * c.physicalRelative:.6f}%)"
    if j == 1 or j == 0:
      let p = a.samples[^1].position
      result.add &"; final position ({p[0]:.3f}, {p[1]:.3f}, {p[2]:.3f}) m\n"
  for f in r.failures:
    result.add "  FAILURE: " & f & "\n"

func df1Flags(f: FlightFlags): int =
  for x in f: result = result or (1 shl ord(x))

proc writeDf1*(r: Df1Result; dir: string) =
  createDir(dir)
  var csv = "aircraft,time_s,phase,x_m,y_m,z_m,ground_speed_mps,airspeed_mps,altitude_m,alpha_rad,beta_rad,bank_rad,pitch_rad,mach,throttle,power_percent,thrust_n,elevator_rad,aileron_rad,rudder_rad,nx,ny,nz,flags\n"
  var root = newJObject()
  root["name"] = %r.name
  root["parallel"] = %r.parallel
  root["crosswind"] = %r.crosswind
  root["hz"] = %r.hz
  root["substeps"] = %r.substeps
  root["duration_s"] = %r.seconds
  root["wall_seconds"] = %r.wallSeconds
  root["serial_substeps"] = %r.serialSubsteps
  root["team_substeps"] = %r.teamSubsteps
  # Decimal strings preserve all 64 hash bits in JSON readers.
  root["final_hash"] = %($r.finalHash)
  root["hashes_every_30s"] = newJArray()
  for h in r.hashes: root["hashes_every_30s"].add %($h)
  root["failures"] = %r.failures
  root["aircraft"] = newJArray()
  for j in 0 .. 1:
    let a = r.aircraft[j]
    let letter = if j == 0: "A" else: "B"
    for s in a.samples:
      var fields = @[letter, $s.timeS, Df1PhaseName[s.phase]]
      for v in s.position: fields.add $v
      for v in [s.groundSpeed, s.airspeed, s.altitude, s.alpha, s.beta, s.bank,
                s.pitch, s.mach, s.throttle, s.power, s.thrust]:
        fields.add $v
      for v in s.surfaces: fields.add $v
      for v in s.loadFactors: fields.add $v
      fields.add $df1Flags(s.flags)
      csv.add fields.join(",") & "\n"
    var physical, discrete = newJObject()
    for ch in FlightWork: physical[$ch] = %a.ledger.physical[ch]
    for ch in DiscreteWork: discrete[$ch] = %a.ledger.discrete[ch]
    var o = %*{
      "aircraft": letter,
      "initial_energy_j": a.ledger.initialEnergyJ,
      "final_energy_j": a.ledger.initialEnergyJ + a.closure.deltaEnergyJ,
      "delta_energy_j": a.closure.deltaEnergyJ,
      "physical_abs_j": a.ledger.physicalAbsJ,
      "discrete_abs_j": a.ledger.discreteAbsJ,
      "discrete_residual_j": a.closure.discreteResidualJ,
      "physical_residual_j": a.closure.physicalResidualJ,
      "discrete_relative": a.closure.discreteRelative,
      "physical_relative": a.closure.physicalRelative,
      "speed_gain_20s": a.gain,
      "altitude_50s": a.climbAltitude,
      "turn_load": a.turnLoad,
      "turn_max_beta_rad": a.turnBeta,
      "turn_max_altitude_error": a.turnAltitudeError,
      "turn_mean_bank_rad": a.turnBank,
      "final_altitude": a.finalAltitude,
      "final_bank_rad": a.finalBank,
      "min_altitude": a.minAltitude,
      "min_alpha_rad": a.minAlpha,
      "max_alpha_rad": a.maxAlpha,
      "max_abs_beta_rad": a.maxBeta,
      "max_mach": a.maxMach
    }
    o["physical_j"] = physical
    o["discrete_j"] = discrete
    root["aircraft"].add o
  writeFile(dir / (r.name & ".csv"), csv)
  writeFile(dir / (r.name & ".json"), root.pretty() & "\n")

proc df1CrossPrecision*(a, b: Df1Result): array[2, tuple[airspeed, altitude: float64]] =
  doAssert a.aircraft[0].samples.len == b.aircraft[0].samples.len
  for j in 0 .. 1:
    let n = a.aircraft[j].samples.len
    doAssert n > 0 and n == b.aircraft[j].samples.len
    for k in 0 ..< n:
      doAssert a.aircraft[j].samples[k].timeS == b.aircraft[j].samples[k].timeS
      let dv = a.aircraft[j].samples[k].airspeed - b.aircraft[j].samples[k].airspeed
      let dh = a.aircraft[j].samples[k].altitude - b.aircraft[j].samples[k].altitude
      result[j].airspeed += dv * dv
      result[j].altitude += dh * dh
    result[j].airspeed = sqrt(result[j].airspeed / float64(n))
    result[j].altitude = sqrt(result[j].altitude / float64(n))

proc df1SameTrace*(a, b: Df1Result): bool =
  if a.finalHash != b.finalHash or a.hashes != b.hashes: return false
  for j in 0 .. 1:
    if a.aircraft[j].samples != b.aircraft[j].samples: return false
  true
