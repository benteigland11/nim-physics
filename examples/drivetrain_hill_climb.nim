## Build Slice 82 viability scene: a 1300 kg front-wheel-drive automatic hatchback
## launches, climbs an 8 % grade, descends on engine braking and stops on the run-out.
## 60 s at 240 Hz (14,400 world steps), float32 and float64, serial and 4 workers.
import std/[math, strformat, strutils, os, monotimes, times]
import nim_physics

const
  HillHz* = 240
  HillSteps* = 14400
  HillMass* = 1300.0
  HillAeroCdA* = 0.8             ## Passenger-car drag area [m^2]
  HillAirDensity* = 1.225
  HillTargetSpeed* = 25.0        ## Cruise target [m/s], 90 km/h

type
  HillShift* = object
    time*: float
    fromGear*, toGear*: int32
    rpm*: float

  HillReport* = object
    steps*, nonfinite*: int
    maxRoll*, maxPitch*: float
    time100*, powerBound100*, peakPower*, speedAtFoot*: float
    shifts*: seq[HillShift]
    maxClimbShifts*: int
    climbSpeed*, climbVariation*, climbPower*, climbGravityPower*, climbRatio*: float
    descentSpeed*, descentVariation*, descentRpm*: float
    descentGear*: int32
    residual*, clutchHeat*, launchHeat*, shiftHeat*, engineWork*, heatPercent*: float
    brakeTime*, stopTime*, finalX*, finalSpeedMax*, finalRpm*, finalClutch*: float
    finalGear*: int32
    heldViolations*: int64
    ledgerAbsMax*, ledgerFlowMax*: float
    climbKineticPower*, climbRatioWithKinetic*: float
    aeroHeat*, aeroResidual*, aeroAbsMax*, climbAeroPower*: float
    negativeHeatSteps*: int
    minClutchHeat*, maxAbsoluteCumulativeError*: float
    hash*: uint64
    wallSeconds*: float

func hillHeight*(x: float): float =
  if x <= 150.0: 0.0
  elif x <= 350.0: 0.08 * (x - 150.0)
  elif x <= 370.0:
    let u = x - 350.0
    16.0 + 0.08 * u - 0.08 * u * u / 20.0
  elif x <= 570.0: 16.0 - 0.08 * (x - 370.0)
  else: 0.0

func hillFinite(x: float): bool {.inline.} = x == x and abs(x) != Inf

proc hillWorld*[T: SomeFloat](): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  cfg.enableSleeping = false
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  result = initWorld[T](cfg, sc)
  let nx = 1601
  let nz = 21
  let cell = 2.0
  var heights = newSeq[T](nx * nz)
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      heights[iz * nx + ix] = T(hillHeight(float(ix) * cell - 20.0))
  let hf = initHeightField[T](nx, nz, T(cell), T(cell), heights, origin = vec3(T(-20), T(0), T(-20)))
  discard result.createHeightFieldBody(hf)
  let compression = HillMass * 9.81 / (4.0 * 28000.0)
  let vi = result.makeFourWheelVehicle(vec3(T(0), T(1.02 - compression), T(0)), mass = T(HillMass))
  let err = result.setVehicleDrivetrain(vi, defaultHatchbackDrivetrain[T]())
  doAssert err == dtOk, "drivetrain: " & $err
  doAssert result.setVehicleAeroDrag(vi, T(HillAeroCdA), T(HillAirDensity))

func hillCruiseThrottle*(speed, integral: float; x: float): float =
  ## Deterministic PI speed controller. Full throttle at launch is the saturated output.
  ## Feed-forward estimates the throttle needed for grade, rolling and aerodynamic resistance.
  let grade = if x >= 150.0 and x < 350.0: 0.08 / sqrt(1.0 + 0.08 * 0.08) else: 0.0
  let resistance = HillMass * 9.81 * (grade + 0.012) +
                   0.5 * HillAirDensity * HillAeroCdA * HillTargetSpeed * HillTargetSpeed
  let feedForward = resistance * speed / 79639.37
  clamp(feedForward + 0.15 * (HillTargetSpeed - speed) + integral, 0.0, 1.0)

func hillPeakPower*[T: SomeFloat](e: EngineParams[T]): float =
  for k in 0 .. 20000:
    let rpm = float(e.maxRpm + e.limiterBand) * float(k) / 20000.0
    let om = omegaFromRpm(T(rpm))
    let p = float(evalEngineTorque(e, om, T(1))) * float(om)
    result = max(result, p)

proc runHillClimb*[T: SomeFloat](workers = 0; steps = HillSteps; trace = false): HillReport =
  let started = getMonoTime()
  var w = hillWorld[T]()
  let vi = 0'i32
  let ch = w.vehicleSystem.vehicles[0].chassis
  let dt = T(1) / T(HillHz)
  var pool: ForkJoinPool
  if workers > 0:
    pool = initForkJoinPool(workers)

  result.peakPower = hillPeakPower(w.vehicleSystem.vehicles[0].drivetrain.engine)
  let target = 100.0 / 3.6
  result.powerBound100 = HillMass * target * target / (2.0 * result.peakPower)
  result.time100 = -1.0
  result.speedAtFoot = -1.0
  result.brakeTime = -1.0
  result.stopTime = -1.0

  var phase = 0 # 0 accelerate, 1 engine-braking descent, 2 brake
  var prevGear = w.vehicleDrivetrainState(vi).gear
  var prevSpeed = 0.0
  var prevHeat = 0.0
  var climbedShifted = false
  var climbTimes: seq[float]
  var climbSpeeds, climbPowers: seq[float]
  var descentSpeeds: seq[float]
  var climbAero: seq[float]
  var cruiseIntegral = 0.0

  for n in 0 ..< steps:
    let di0 = int(w.arena.denseIndex(ch))
    let x0 = float(w.arena.sims[di0].pos.x)
    if phase == 0 and x0 >= 350.0: phase = 1
    if phase == 1 and x0 >= 570.0:
      phase = 2
      result.brakeTime = float(n) / float(HillHz)
    var ctrl = w.vehicleSystem.vehicles[0].controls
    if phase == 0:
      let cruiseSpeed = float(length(w.arena.states[di0].linVel))
      let error = HillTargetSpeed - cruiseSpeed
      let command = hillCruiseThrottle(cruiseSpeed, cruiseIntegral, x0)
      # Conditional integration prevents windup while saturated.
      if (command > 0.0 and command < 1.0) or
         (command >= 1.0 and error < 0.0) or (command <= 0.0 and error > 0.0):
        cruiseIntegral = clamp(cruiseIntegral + 0.03 * error * float(dt), -0.3, 0.3)
      ctrl.throttle = T(command)
    else:
      ctrl.throttle = T(0)
    ctrl.brake = if phase == 2: T(1) else: T(0)
    w.setVehicleControls(vi, ctrl)

    let beforeSwitch = w.vehicleSystem.vehicles[0].drivetrain.state.switchLeft
    let beforeRelease = w.vehicleSystem.vehicles[0].drivetrain.state.releaseLeft
    if workers > 0:
      w.stepParallel(dt, pool)
    else:
      w.step(dt)

    let t = float(n + 1) / float(HillHz)
    let di = int(w.arena.denseIndex(ch))
    let p = w.arena.sims[di].pos
    let q = w.arena.sims[di].rot
    let vel = w.arena.states[di].linVel
    let speed = float(length(vel))
    let x = float(p.x)
    let rep = w.vehicleDrivetrainState(vi)
    let d = w.vehicleSystem.vehicles[0].drivetrain
    let aero = w.vehicleSystem.vehicles[0].aeroLedger
    let heatNow = float(d.state.lastClutchHeat)
    result.minClutchHeat = min(result.minClutchHeat, heatNow)
    if not hillFinite(heatNow) or heatNow < 0.0 and
       heatNow < -1e-9 * abs(float(d.state.lastEngineWork)):
      inc result.negativeHeatSteps
    if not hillFinite(float(aero.heat)) or aero.lastHeat < T(0):
      inc result.nonfinite

    var good = hillFinite(float(p.x)) and hillFinite(float(p.y)) and hillFinite(float(p.z)) and
               hillFinite(speed) and hillFinite(float(d.state.omegaE))
    for wh in w.vehicleSystem.vehicles[0].states:
      if not hillFinite(float(wh.omega)): good = false
    if not good: inc result.nonfinite

    let fwd = rotate(q, vec3(T(1), T(0), T(0)))
    let up = rotate(q, vec3(T(0), T(1), T(0)))
    let side = rotate(q, vec3(T(0), T(0), T(1)))
    let pitch = abs(arcsin(clamp(float(fwd.y), -1.0, 1.0))) * 180.0 / PI
    let roll = abs(arctan2(float(side.y), float(up.y))) * 180.0 / PI
    if hillFinite(pitch): result.maxPitch = max(result.maxPitch, pitch)
    if hillFinite(roll): result.maxRoll = max(result.maxRoll, roll)

    if result.time100 < 0.0 and x0 < 350.0 and speed >= target:
      let frac = if speed > prevSpeed: (target - prevSpeed) / (speed - prevSpeed) else: 1.0
      result.time100 = (float(n) + clamp(frac, 0.0, 1.0)) / float(HillHz)
    if result.speedAtFoot < 0.0 and x >= 150.0:
      result.speedAtFoot = speed

    if rep.gear != prevGear:
      result.shifts.add(HillShift(time: t, fromGear: prevGear, toGear: rep.gear, rpm: float(rep.rpm)))
      if x >= 150.0 and x < 350.0:
        climbTimes.add(t)
      if rep.gear != prevGear:
        climbedShifted = true
      prevGear = rep.gear

    let heat = float(d.state.clutchHeat)
    if climbedShifted or beforeSwitch > T(0) or beforeRelease > T(0):
      result.shiftHeat += heat - prevHeat
    else:
      result.launchHeat += heat - prevHeat
    prevHeat = heat

    if phase == 0 and x >= 150.0 and x < 350.0:
      climbSpeeds.add(speed)
      climbPowers.add(float(d.state.lastEngineWork) * float(HillHz))
      climbAero.add(float(aero.lastHeat) * float(HillHz))
    if phase == 1 and x < 570.0:
      descentSpeeds.add(speed)
      result.descentGear = rep.gear
      result.descentRpm = float(rep.rpm)
    if phase == 2:
      if result.stopTime < 0.0 and speed < 0.01:
        result.stopTime = t
    if n >= steps - 2 * HillHz:
      result.finalSpeedMax = max(result.finalSpeedMax, speed)

    if trace and (n + 1) mod (HillHz) == 0:
      echo &"trace t={t:.1f} x={x:.2f} y={float(p.y):.2f} v={speed:.3f} gear={rep.gear} rpm={float(rep.rpm):.1f} u={float(rep.clutchU):.3f} stuck={rep.stuck} Te={float(rep.engineTorque):.2f} Tc={float(rep.clutchTorque):.2f} phase={phase}"
    prevSpeed = speed

  if workers > 0:
    pool.shutdown()

  for i in 0 ..< climbTimes.len:
    var count = 0
    for j in i ..< climbTimes.len:
      if climbTimes[j] <= climbTimes[i] + 10.0: inc count
    result.maxClimbShifts = max(result.maxClimbShifts, count)

  if climbSpeeds.len > 0:
    let first = max(0, climbSpeeds.len - 3 * HillHz)
    var lo = Inf
    var hi = -Inf
    let cnt = climbSpeeds.len - first
    for i in first ..< climbSpeeds.len:
      result.climbSpeed += climbSpeeds[i] / float(cnt)
      result.climbPower += climbPowers[i] / float(cnt)
      result.climbAeroPower += climbAero[i] / float(cnt)
      lo = min(lo, climbSpeeds[i])
      hi = max(hi, climbSpeeds[i])
    if result.climbSpeed != 0.0:
      result.climbVariation = (hi - lo) / abs(result.climbSpeed)
    result.climbGravityPower = HillMass * 9.81 * result.climbSpeed * 0.08 / sqrt(1.0 + 0.08 * 0.08)
    if result.climbGravityPower != 0.0:
      result.climbRatio = result.climbPower / result.climbGravityPower
    if cnt > 1:
      let duration = float(cnt - 1) / float(HillHz)
      result.climbKineticPower = 0.5 * HillMass *
        (climbSpeeds[^1] * climbSpeeds[^1] - climbSpeeds[first] * climbSpeeds[first]) / duration
      result.climbRatioWithKinetic = result.climbPower / (result.climbGravityPower + result.climbKineticPower)

  if descentSpeeds.len > 0:
    let first = max(0, descentSpeeds.len - 5 * HillHz)
    var lo = Inf
    var hi = -Inf
    let cnt = descentSpeeds.len - first
    for i in first ..< descentSpeeds.len:
      result.descentSpeed += descentSpeeds[i] / float(cnt)
      lo = min(lo, descentSpeeds[i])
      hi = max(hi, descentSpeeds[i])
    if result.descentSpeed != 0.0:
      result.descentVariation = (hi - lo) / abs(result.descentSpeed)

  let rep = w.vehicleDrivetrainState(vi)
  result.steps = steps
  result.residual = float(rep.ledgerResidualMax)
  result.clutchHeat = float(rep.clutchHeat)
  result.engineWork = float(rep.engineWork)
  if result.engineWork != 0.0:
    result.heatPercent = 100.0 * result.clutchHeat / result.engineWork
  result.finalX = float(w.bodyPos(ch).x)
  result.finalRpm = float(rep.rpm)
  result.finalClutch = float(rep.clutchU)
  result.finalGear = rep.gear
  result.heldViolations = rep.heldViolations
  result.ledgerAbsMax = w.vehicleSystem.vehicles[0].drivetrain.ledgerAbsResidualMax
  result.ledgerFlowMax = w.vehicleSystem.vehicles[0].drivetrain.ledgerFlowResidualMax
  let aeroEnd = w.vehicleSystem.vehicles[0].aeroLedger
  result.aeroHeat = float(aeroEnd.heat)
  result.aeroResidual = float(aeroEnd.vehicleResidualMax)
  result.aeroAbsMax = aeroEnd.absResidualMax
  let ds = w.vehicleSystem.vehicles[0].drivetrain
  # Cumulative engine-side closure, including the fact that aerodynamic loss is a separate chassis phase.
  result.maxAbsoluteCumulativeError = abs(float(ds.state.engineWork) - float(ds.state.frictionWork) -
    float(ds.state.clutchHeat) - float(ds.state.driveWork) -
    0.5 * float(ds.engine.inertia) *
    (float(ds.state.omegaE) * float(ds.state.omegaE) -
     float(omegaFromRpm(T(800))) * float(omegaFromRpm(T(800)))))
  result.hash = worldStateHash(w)
  result.wallSeconds = float((getMonoTime() - started).inNanoseconds) / 1e9

proc printHillReport*[T: SomeFloat](r: HillReport; label: string) =
  echo &"[hill {$T} {label}] steps={r.steps} simulated={float(r.steps)/float(HillHz):.2f} s wall={r.wallSeconds:.3f} s nonfinite={r.nonfinite} maxRoll={r.maxRoll:.4f} deg maxPitch={r.maxPitch:.4f} deg"
  echo &"  0-100 km/h={r.time100:.4f} s power bound={r.powerBound100:.4f} s Pmax={r.peakPower:.2f} W; speed at grade foot={r.speedAtFoot:.4f} m/s"
  for s in r.shifts:
    echo &"  shift t={s.time:.4f} s {s.fromGear}->{s.toGear} rpm={s.rpm:.2f}"
  echo &"  climb: speed={r.climbSpeed:.4f} m/s variation={100.0*r.climbVariation:.3f}% engine={r.climbPower:.2f} W gravity={r.climbGravityPower:.2f} W ratio={r.climbRatio:.4f} max shifts/10 s={r.maxClimbShifts}"
  echo &"  climb diagnostics: translational kinetic power={r.climbKineticPower:.2f} W; engine/(gravity+kinetic)={r.climbRatioWithKinetic:.4f}"
  echo &"  ledger diagnostics: max absolute residual={r.ledgerAbsMax:.4e} J; max residual relative to largest energy term={r.ledgerFlowMax:.4e}"
  echo &"  descent: gear={r.descentGear} speed={r.descentSpeed:.4f} m/s rpm={r.descentRpm:.2f} variation last 5 s={100.0*r.descentVariation:.3f}%"
  echo &"  aerodynamic drag: dissipation={r.aeroHeat:.3f} J climb power={r.climbAeroPower:.2f} W residual max={r.aeroResidual:.4e} absolute residual max={r.aeroAbsMax:.4e} J"
  echo &"  cumulative drivetrain imbalance={r.maxAbsoluteCumulativeError:.4e} J; min clutch heat={r.minClutchHeat:.4e} J; negative heat violations={r.negativeHeatSteps}"
  echo &"  ledger residual max={r.residual:.4e}; clutch heat={r.clutchHeat:.3f} J (launch={r.launchHeat:.3f}, shifts/after={r.shiftHeat:.3f}); engine work={r.engineWork:.3f} J; heat={r.heatPercent:.4f}%"
  echo &"  brake at={r.brakeTime:.4f} s; stop at={r.stopTime:.4f} s; final x={r.finalX:.4f} m; max speed last 2 s={r.finalSpeedMax:.6f} m/s; gear={r.finalGear} rpm={r.finalRpm:.2f} clutch={r.finalClutch:.4f}; held violations={r.heldViolations}"
  echo &"  hash={toHex(r.hash, 16)}"

proc hillPasses*[T: SomeFloat](r: HillReport): bool =
  let ledgerTol = when T is float32: 2e-3 else: 1e-11
  var ok = true
  template need(cond: bool; msg: string) =
    if not cond:
      echo "hill check failed: " & msg
      ok = false
  need(r.nonfinite == 0, "nonfinite state")
  need(r.maxRoll < 15.0 and r.maxPitch < 15.0, "chassis attitude")
  if r.time100 >= 0.0:
    need(r.time100 > r.powerBound100, "0-100 time does not exceed power bound")
  else:
    need(r.speedAtFoot >= 0.0, "never reached grade")
  need(r.maxClimbShifts <= 2, "gear hunting on climb")
  need(r.climbRatio >= 1.0 and r.climbRatio <= 2.0, "climb power ratio")
  need(r.descentSpeed > 0.0 and r.descentVariation < 0.03, "descent steadiness")
  need(r.residual <= ledgerTol, "ledger residual")
  need(r.aeroHeat > 0.0 and r.aeroResidual <= ledgerTol, "aerodynamic dissipation ledger")
  need(r.negativeHeatSteps == 0, "negative clutch heat")
  need(r.clutchHeat > 0.0 and r.heatPercent < 20.0, "clutch heat")
  need(r.stopTime >= 0.0 and r.finalSpeedMax < 0.01, "standstill")
  need(r.finalClutch == 0.0 and abs(r.finalRpm - 800.0) <= 80.0, "engine idling with open clutch")
  ok

proc hillAll[T: SomeFloat](): bool =
  let a = runHillClimb[T](0)
  printHillReport[T](a, "serial")
  let b = runHillClimb[T](4)
  printHillReport[T](b, "parallel 4")
  let c = runHillClimb[T](0)
  let same = a.hash == b.hash and a.hash == c.hash
  echo &"[hill {$T}] determinism serial={toHex(a.hash,16)} parallel4={toHex(b.hash,16)} rerun={toHex(c.hash,16)} identical={same}; rerun wall={c.wallSeconds:.3f} s"
  let pa = hillPasses[T](a)
  let pb = hillPasses[T](b)
  let pc = hillPasses[T](c)
  same and pa and pb and pc

when isMainModule:
  if paramCount() > 0 and paramStr(1) == "--trace":
    let r = runHillClimb[float64](0, HillSteps, true)
    printHillReport[float64](r, "trace")
    let ok = hillPasses[float64](r)
    quit(if ok: 0 else: 1)
  else:
    let ok64 = hillAll[float64]()
    let ok32 = hillAll[float32]()
    if ok64 and ok32:
      echo "[drivetrain_hill_climb] PASS"
    else:
      echo "[drivetrain_hill_climb] FAIL"
      quit(1)
