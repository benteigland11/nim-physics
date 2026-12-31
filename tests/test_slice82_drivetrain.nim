## Build Slice 82: engine, Karnopp clutch, automatic transmission and DRVT snapshots.
## S82-1..S82-8 run through the real PhysicsWorld.step / stepParallel API in float32 and float64.
import std/[unittest, math, strformat, strutils]
import nim_physics
import ../examples/drivetrain_hill_climb

var failures82 = 0

proc gate82(ok: bool; msg: string) =
  if not ok:
    inc failures82
    echo "  FAILED check: " & msg
  check(ok)

func ledgerTol82[T](): float =
  when T is float32: 2e-3 else: 1e-11

func finite82[T: SomeFloat](x: T): bool {.inline.} =
  x == x and abs(float(x)) != Inf

proc groundBox82[T: SomeFloat](w: var PhysicsWorld[T]; z, halfZ, friction: T) =
  var def = defaultBodyDef[T](boxShape(vec3(T(20000), T(1), halfZ)), btStatic,
    pos = vec3(T(0), T(-1), z))
  def.friction = friction
  discard w.createBody(def)

proc flat82[T: SomeFloat](air = false; split = false; mass = 1300.0; rolling = true): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = if air: zeroVec3[T]() else: vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  cfg.enableSleeping = false
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  result = initWorld[T](cfg, sc)
  if not air:
    if split:
      result.groundBox82(T(-10), T(10), T(0.1))
      result.groundBox82(T(10), T(10), T(1.0))
    else:
      result.groundBox82(T(0), T(20000), T(1.0))
  let scale = mass / 1300.0
  var tire = defaultPassengerTire[T]()
  if not rolling: tire.cRoll = T(0)
  tire.fz0 = T(4000.0 * scale)
  let y = if air: 50.0 else: 1.02 - 1300.0 * 9.81 / (4.0 * 28000.0)
  discard result.makeFourWheelVehicle(vec3(T(0), T(y), T(0)), mass = T(mass),
    kSusp = T(28000.0 * scale), cSusp = T(3200.0 * scale),
    tireF = tire, tireR = tire, wheelInertia = T(1.2 * scale))

template car82(w: untyped): untyped = w.vehicleSystem.vehicles[0]
template train82(w: untyped): untyped = w.vehicleSystem.vehicles[0].drivetrain

proc pedal82[T: SomeFloat](w: var PhysicsWorld[T]; throttle: T; brake: T = T(0)) =
  var c = w.vehicleSystem.vehicles[0].controls
  c.throttle = throttle
  c.brake = brake
  w.setVehicleControls(0, c)

proc speed82[T: SomeFloat](w: PhysicsWorld[T]): float =
  let di = int(w.arena.denseIndex(w.vehicleSystem.vehicles[0].chassis))
  float(w.arena.states[di].linVel.x)

proc attach82[T: SomeFloat](w: var PhysicsWorld[T]; d: Drivetrain[T]) =
  let e = w.setVehicleDrivetrain(0, d)
  doAssert e == dtOk, "attach drivetrain: " & $e

proc manual82[T: SomeFloat](gear: int32 = 2): Drivetrain[T] =
  result = defaultHatchbackDrivetrain[T]()
  result.transmission.mode = tmManual
  result.inputs.gearRequest = gear
  result.inputs.clutchPedal = T(0)

proc linearEngine82[T: SomeFloat](d: var Drivetrain[T]) =
  ## Single linear segment falling with engine speed.
  d.engine.curveCount = 2
  d.engine.curveRpm = default(array[16, T])
  d.engine.curveFrac = default(array[16, T])
  d.engine.curveRpm[0] = T(1000)
  d.engine.curveFrac[0] = T(1)
  d.engine.curveRpm[1] = T(6000)
  d.engine.curveFrac[1] = T(0.1)

proc flatEngine82[T: SomeFloat](d: var Drivetrain[T]; torque: float; friction = false) =
  d.engine.curveCount = 1
  d.engine.curveRpm = default(array[16, T])
  d.engine.curveFrac = default(array[16, T])
  d.engine.curveRpm[0] = T(0)
  d.engine.curveFrac[0] = T(1)
  d.engine.maxTorque = T(torque)
  if not friction:
    d.engine.frictionB0 = T(0)
    d.engine.frictionB1 = T(0)
  d.engine.idleGain = T(0)

proc moving82[T: SomeFloat](w: var PhysicsWorld[T]; v: float) =
  let ch = w.vehicleSystem.vehicles[0].chassis
  discard w.setBodyLinVel(ch, vec3(T(v), T(0), T(0)))
  for i in 0 ..< w.vehicleSystem.vehicles[0].wheels.len:
    w.vehicleSystem.vehicles[0].states[i].omega = T(v) / w.vehicleSystem.vehicles[0].wheels[i].radius
  let d = addr w.vehicleSystem.vehicles[0].drivetrain
  let g = currentGearRatio(d[].transmission, d[].state)
  var engine = T(0)
  for a in 0 ..< 2:
    let ax = w.vehicleSystem.vehicles[0].axles[a]
    for i in [ax.leftWheel, ax.rightWheel]:
      engine += g * d[].axleFinalDrive[a] * d[].axleTorqueSplit[a] / T(2) *
                w.vehicleSystem.vehicles[0].states[i].omega
  d[].state.omegaE = engine

proc freeRev82[T: SomeFloat]() =
  for hz in [60, 240]:
    var w = flat82[T](air = true)
    var d = manual82[T](0)
    d.linearEngine82()
    w.attach82(d)
    let e = d.engine
    let throttle = T(0.3)
    let start = omegaFromRpm(T(1500))
    w.train82.state.omegaE = start
    w.pedal82(throttle)
    let h = T(1) / T(hz)

    let o0 = float(omegaFromRpm(T(1000)))
    let o1 = float(omegaFromRpm(T(6000)))
    let slope = (float(e.curveFrac[1]) - float(e.curveFrac[0])) / (o1 - o0)
    let gain = float(throttle) * float(e.maxTorque)
    let a = gain * (float(e.curveFrac[0]) - slope * o0) - float(e.frictionB0)
    let b = gain * slope - float(e.frictionB1)
    let inertia = float(e.inertia)
    let fixed = -a / b
    let tend = 1.0
    let n = int(round(tend * float(hz)))
    var worst = 0.0
    for k in 1 .. n:
      w.step(h)
      let t = float(k) / float(hz)
      let exact = fixed + (float(start) - fixed) * exp(b / inertia * t)
      worst = max(worst, abs(float(w.train82.state.omegaE) - exact) / abs(exact))
    let bound = 2.0 * (abs(b) / inertia) * float(h) * tend
    for k in 0 ..< 30 * hz:
      w.step(h)
    let settle = abs(float(w.train82.state.omegaE) - fixed) / abs(fixed)
    echo &"S82-1 {$T} {hz} Hz: a={a:.4f} b={b:.6f} worst rel err={worst:.4e} bound={bound:.4e}; fixed={fixed:.4f} rad/s settle err={settle:.4e}"
    gate82(b < 0.0 and worst <= bound, "S82-1 free-rev analytic error")
    gate82(settle <= 0.001, "S82-1 steady state")
    gate82(w.train82.state.driveWork == T(0), "S82-1 neutral transfers no drive work")

proc engagement82[T: SomeFloat]() =
  for hz in [60, 240]:
    var w = flat82[T](air = true)
    var d = manual82[T](1)
    d.flatEngine82(0.0)
    d.transmission.gearRatios[0] = T(3)
    d.transmission.clutchCapacity = T(250)
    w.attach82(d)
    w.train82.state.omegaE = T(300)
    w.pedal82(T(0))
    let h = T(1) / T(hz)
    let jac = 3.0 * 4.0 / 2.0
    let kc = 1.0 / 0.2 + 2.0 * jac * jac / 1.2
    let heatA = 300.0 * 300.0 / (2.0 * kc)
    let lockA = 300.0 / (250.0 * kc)
    var lockTime = -1.0
    var slipAfter = 0.0
    var finalSlip = T(1)
    var exactZero = true
    for k in 1 .. hz:
      w.step(h)
      let dd = w.train82
      var slip = dd.state.omegaE
      for i in 0 ..< 2:
        slip -= dd.wheelJ[i] * w.car82.states[i].omega
      if dd.state.stuck and lockTime < 0.0:
        lockTime = float(k) / float(hz)
      finalSlip = slip
      if lockTime >= 0.0:
        slipAfter = max(slipAfter, abs(float(slip)))
        if slip != T(0): exactZero = false
    let heat = float(w.train82.state.clutchHeat)
    let err = abs(heat - heatA) / heatA
    let tol = when T is float32: 1e-5 else: 1e-12
    echo &"S82-2 {$T} {hz} Hz: heat={heat:.9f} J analytic={heatA:.9f} J rel err={err:.4e}; lock={lockTime:.5f} s analytic={lockA:.5f} s diff={(lockTime-lockA)*float(hz):.3f} steps; final slip={float(finalSlip):.4e}; max slip after lock={slipAfter:.4e}"
    gate82(err <= tol, "S82-2 clutch heat")
    gate82(lockTime >= 0.0 and abs(lockTime - lockA) <= 1.0 / float(hz), "S82-2 lock time")
    gate82(finalSlip == T(0) and w.train82.state.stuck, "S82-2 final slip exactly zero")
    when T is float64:
      gate82(exactZero, "S82-2 zero slip on every locked step")
    else:
      # Float32 cannot represent every intermediate locked speed without round-off.
      gate82(slipAfter <= 1e-4, "S82-2 locked-step round-off")

proc launch82[T: SomeFloat](slipping: bool) =
  var w = flat82[T](rolling = false)
  let h = T(1) / T(240)
  for k in 0 ..< 120: w.step(h)
  var d = manual82[T](2)
  if slipping:
    d.flatEngine82(80.0)
    d.engine.inertia = T(2)
    d.transmission.clutchCapacity = T(60)
  else:
    d.flatEngine82(300.0)
    d.transmission.clutchCapacity = T(2000)
  w.attach82(d)
  w.moving82(5.0)
  if slipping:
    w.train82.state.omegaE = omegaFromRpm(T(3000))
  w.pedal82(if slipping: T(1) else: T(0.2))

  var vStart, vEnd, slipSum = 0.0
  var samples = 0
  var unlocked, locked = 0
  var minRpm = Inf
  for k in 1 .. 5 * 240:
    w.step(h)
    if k == 2 * 240:
      vStart = w.speed82()
    if k > 2 * 240:
      let v = w.speed82()
      let wheelV = float((w.car82.states[0].omega + w.car82.states[1].omega) * T(0.5) *
                         w.car82.wheels[0].radius)
      slipSum += abs(wheelV - v) / max(abs(v), 1e-6)
      inc samples
      if w.train82.state.stuck: inc locked else: inc unlocked
      minRpm = min(minRpm, float(rpmFromOmega(w.train82.state.omegaE)))
    if k == 5 * 240:
      vEnd = w.speed82()
  let accel = (vEnd - vStart) / 3.0
  let m = 1300.0
  let r = float(w.car82.wheels[0].radius)
  let ratio = float(d.transmission.gearRatios[1] * d.axleFinalDrive[0])
  var wheelMass = 0.0
  for wc in w.car82.wheels:
    wheelMass += float(wc.inertia) / (r * r)
  let slip = slipSum / float(samples)
  if not slipping:
    let torque = float(d.engine.maxTorque) * float(T(0.2))
    let expected = torque * ratio / r / (m + wheelMass + float(d.engine.inertia) * ratio * ratio / (r * r))
    let err = abs(accel - expected) / expected
    let slipBound = 1.5 * slip + 0.005
    echo &"S82-3 locked {$T}: a={accel:.6f} Gillespie={expected:.6f} m/s^2 rel err={err:.4e}; tire slip={slip:.4e}; slip bound={slipBound:.4e}; unlocked steps={unlocked}"
    gate82(err <= 0.02 and err <= slipBound, "S82-3 Gillespie acceleration")
    gate82(unlocked == 0, "S82-3 clutch remains locked")
  else:
    let expected = 60.0 * ratio / r / (m + wheelMass)
    let err = abs(accel - expected) / expected
    echo &"S82-3 slipping {$T}: a={accel:.6f} expected={expected:.6f} m/s^2 rel err={err:.4e}; min rpm={minRpm:.2f}; locked steps={locked}"
    gate82(err <= 0.01, "S82-3 slipping acceleration")
    gate82(minRpm >= float(d.transmission.launchRpm) and locked == 0, "S82-3 sustained slipping")

type Ledger82 = object
  worst, minHeatMargin, controlMax: float
  absMax, minHeat: float
  leakMin: float
  negativeViolations, steps, leakMisses, leakChecks: int

func leak82[T](): float =
  when T is float32: 1e-2 else: 1e-8

proc ledgerStep82[T: SomeFloat](w: var PhysicsWorld[T]; h: T; l: var Ledger82) =
  ## Independent per-step reconstruction from the state before and after w.step.
  let e0 = float(w.train82.state.omegaE)
  w.step(h)
  let d = addr w.vehicleSystem.vehicles[0].drivetrain
  let s = d[].state
  let hh = float(h)
  let e1 = float(s.omegaE)
  let ei = float(d[].engine.inertia)
  let ef = e0 + hh * (float(s.engineTorque) - float(d[].frictionTorque)) / ei
  var driven = 0.0
  for i in 0 ..< w.car82.states.len:
    if d[].wheelDriven[i]:
      driven += float(d[].wheelJ[i]) * (float(d[].wheelFree[i]) + float(w.car82.states[i].omega)) / 2.0
  let ew = hh * float(s.engineTorque) * (e0 + ef) / 2.0
  let fw = hh * float(d[].frictionTorque) * (e0 + ef) / 2.0
  let heat = hh * float(s.clutchTorque) * ((ef + e1) / 2.0 - driven)
  let dw = hh * float(s.clutchTorque) * driven
  let de1 = 0.5 * ei * (ef - e0) * (ef + e0)
  let de2 = 0.5 * ei * (e1 - ef) * (e1 + ef)
  let dke = 0.5 * ei * (e1 - e0) * (e1 + e0)
  let norm = abs(ew) + abs(fw) + abs(heat) + abs(dw) + abs(de1) + abs(de2)
  let balance = ew - fw - heat - dw - dke
  var absStep = maxLedgerResidual(abs(balance), abs(ew - fw - de1))
  absStep = maxLedgerResidual(absStep, abs(-heat - dw - de2))
  absStep = maxLedgerResidual(absStep, abs(dke - de1 - de2))
  let residual = ledgerRelativeResidual(absStep, norm)
  let internal = float(s.lastResidual)
  if not finite82(residual) or not finite82(internal):
    l.worst = Inf
  else:
    l.worst = max(l.worst, max(residual, internal))
  l.absMax = max(l.absMax, max(absStep, d[].lastAbsResidual))

  # Planted small leak: remove or add a fixed fraction of this step's transferred energy.
  if norm > 0.0:
    for direction in [-1.0, 1.0]:
      let leaked = ledgerRelativeResidual(balance + direction * leak82[T]() * norm, norm)
      let leaked32 = ledgerRelativeResidual(
        T(balance) + T(direction) * T(leak82[T]()) * T(norm), T(norm))
      inc l.leakChecks
      l.leakMin = min(l.leakMin, min(float(leaked), float(leaked32)))
      if not (float(leaked) > ledgerTol82[T]() and float(leaked32) > ledgerTol82[T]()):
        inc l.leakMisses

  let heatStep = float(s.lastClutchHeat)
  let margin = heatStep + 1e-9 * abs(float(s.lastEngineWork))
  l.minHeatMargin = min(l.minHeatMargin, margin)
  l.minHeat = min(l.minHeat, heatStep)
  l.minHeat = min(l.minHeat, heat)
  let allowance = 1e-9 * abs(float(s.lastEngineWork))
  if not finite82(heatStep) or heatStep < -allowance or heat < -allowance:
    inc l.negativeViolations

  let withoutHeat = ledgerRelativeResidual(ew - fw - dw - dke, norm)
  l.controlMax = max(l.controlMax, withoutHeat)
  inc l.steps

proc ledger82[T: SomeFloat]() =
  let h = T(1) / T(120)
  var w = flat82[T]()
  w.attach82(defaultHatchbackDrivetrain[T]())
  var l = Ledger82(minHeatMargin: Inf, leakMin: Inf)
  var shifts = 0
  var gear = w.train82.state.gear
  for k in 0 ..< 20 * 120:
    if k < 14 * 120:
      w.pedal82(T(1))
    else:
      w.pedal82(T(0), T(0.35))
    w.ledgerStep82(h, l)
    if w.train82.state.gear != gear:
      inc shifts
      gear = w.train82.state.gear
  let s = w.train82.state
  echo &"S82-4 {$T}: steps={l.steps} shifts={shifts} max residual={l.worst:.4e} stored max={float(s.ledgerResidualMax):.4e}; min heat margin={l.minHeatMargin:.4e} J; negative heat violations={l.negativeViolations}; engine={float(s.engineWork):.3f} J clutch heat={float(s.clutchHeat):.3f} J"
  gate82(l.worst <= ledgerTol82[T](), "S82-4 per-step ledger")
  gate82(shifts >= 2, "S82-4 drive includes shifts")
  echo &"S82-4 absolute and leak control {$T}: max absolute residual={l.absMax:.4e} J; min clutch heat={l.minHeat:.4e} J; leak={leak82[T]():.1e}; checks={l.leakChecks}; missed={l.leakMisses}; smallest leaked residual={l.leakMin:.4e}"
  gate82(l.negativeViolations == 0, "S82-4 nonnegative clutch heat")
  gate82(l.leakChecks > 0 and l.leakMisses == 0, "S82-4 planted small energy leak detected")
  gate82(ledgerRelativeResidual(T(0), T(0)) == T(0) and
         ledgerRelativeResidual(T(1), T(0)) > T(ledgerTol82[T]()),
         "S82-4 zero-flow residual handles imbalance")

  var ws = flat82[T]()
  var d = manual82[T](1)
  d.transmission.clutchCapacity = T(60)
  ws.attach82(d)
  ws.pedal82(T(1))
  var c = Ledger82(minHeatMargin: Inf, leakMin: Inf)
  for k in 0 ..< 120:
    ws.ledgerStep82(h, c)
  echo &"S82-4 planted control {$T}: with heat={c.worst:.4e}; dropping heat term={c.controlMax:.4e}"
  gate82(c.worst <= ledgerTol82[T](), "S82-4 slipping launch ledger")
  gate82(c.controlMax > 1e-3, "S82-4 planted control detects missing heat")
  gate82(c.negativeViolations == 0, "S82-4 slipping launch nonnegative clutch heat")
  gate82(c.leakChecks > 0 and c.leakMisses == 0, "S82-4 slipping launch small energy leak detected")

proc differential82[T: SomeFloat]() =
  # Locked split-mu run verifies kinematic equality in the final wheel state.
  block lockedCase:
    var w = flat82[T](split = true, rolling = false)
    let h = T(1) / T(240)
    for k in 0 ..< 120: w.step(h)
    var d = manual82[T](2)
    d.useGroundFriction = true
    d.transmission.clutchCapacity = T(2000)
    w.attach82(d)
    w.moving82(5.0)
    w.pedal82(T(0.15))
    var worst = 0.0
    var locked = 0
    var equalTorque = true
    for k in 0 ..< 480:
      w.step(h)
      let dd = w.train82
      if dd.state.stuck:
        inc locked
        var sum = T(0)
        for i in 0 ..< 4:
          sum += dd.wheelJ[i] * w.car82.states[i].omega
        let err = abs(float(dd.state.omegaE - sum)) / max(abs(float(dd.state.omegaE)), 1e-12)
        worst = max(worst, err)
      if w.vehicleSystem.scratchDriveTau[0] != w.vehicleSystem.scratchDriveTau[1]:
        equalTorque = false
    let tol = when T is float64: 1e-12 else: 1e-4
    echo &"S82-5 locked {$T}: locked steps={locked}/480 max relative clutch speed error={worst:.4e}; equal left/right torque={equalTorque}"
    gate82(locked == 480 and worst <= tol, "S82-5 locked differential kinematics")
    gate82(equalTorque, "S82-5 locked equal torques")

  # Cheap regression scene: 5 s split-mu launch.
  var w = flat82[T](split = true)
  var d = defaultHatchbackDrivetrain[T]()
  d.useGroundFriction = true
  w.attach82(d)
  w.pedal82(T(1))
  let h = T(1) / T(120)
  var equalTorque = true
  var maxTorqueDiff = 0.0
  var leftSlip, rightSlip = 0.0
  var maxLowForce, maxHighForce = 0.0
  var leftGround = true
  for k in 0 ..< 5 * 120:
    w.step(h)
    let tl = w.vehicleSystem.scratchDriveTau[0]
    let trq = w.vehicleSystem.scratchDriveTau[1]
    if tl != trq: equalTorque = false
    maxTorqueDiff = max(maxTorqueDiff, abs(float(tl - trq)))
    if k >= 4 * 120:
      let v = w.car82.states
      leftSlip = float(v[0].omega * w.car82.wheels[0].radius - T(w.speed82())) /
                 max(abs(float(v[0].omega * w.car82.wheels[0].radius)), max(abs(w.speed82()), 0.05))
      rightSlip = float(v[1].omega * w.car82.wheels[1].radius - T(w.speed82())) /
                  max(abs(float(v[1].omega * w.car82.wheels[1].radius)), max(abs(w.speed82()), 0.05))
    maxLowForce = max(maxLowForce, abs(float(w.car82.states[0].fx)))
    maxHighForce = max(maxHighForce, abs(float(w.car82.states[1].fx)))
    let gl = int(w.car82.states[0].groundDenseIdx)
    let gr = int(w.car82.states[1].groundDenseIdx)
    if gl < 0 or gr < 0:
      leftGround = false
    elif w.arena.sims[gl].friction != T(0.1) or w.arena.sims[gr].friction != T(1):
      leftGround = false
  let v = w.speed82()
  echo &"S82-5 split-mu {$T}: v={v:.4f} m/s; left omega={float(w.car82.states[0].omega):.4f} right omega={float(w.car82.states[1].omega):.4f} rad/s; left slip={leftSlip:.4f} right slip={rightSlip:.4f}; drive torque={float(w.vehicleSystem.scratchDriveTau[0]):.4f}/{float(w.vehicleSystem.scratchDriveTau[1]):.4f} N m; max torque diff={maxTorqueDiff:.4e}; max tire fx={maxLowForce:.2f}/{maxHighForce:.2f} N; gear={w.train82.state.gear}; residual={float(w.train82.state.ledgerResidualMax):.4e}"
  gate82(leftGround, "S82-5 wheels on split-friction ground")
  gate82(equalTorque, "S82-5 split-mu equal drive torques")
  gate82(leftSlip > 0.3 and rightSlip < 0.05, "S82-5 split-mu slip")
  gate82(w.car82.states[0].omega > w.car82.states[1].omega, "S82-5 low-mu wheel spins faster")
  gate82(maxLowForce < 0.25 * maxHighForce and v > 0.0, "S82-5 split-mu forward thrust bounded")
  gate82(float(w.train82.state.ledgerResidualMax) <= ledgerTol82[T](), "S82-5 regression ledger")

proc automatic82[T: SomeFloat]() =
  var w = flat82[T]()
  let d0 = defaultHatchbackDrivetrain[T]()
  w.attach82(d0)
  let h = T(1) / T(120)
  var gear = w.train82.state.gear
  var ups, downs = 0
  var monotone = true
  var rpmOk = true
  var log = ""
  var reached = false
  var k = 0
  # The default fifth gear is selected only after fourth gear reaches 5500 rpm (~166 km/h).
  while k < 60 * 120:
    w.pedal82(T(1))
    w.step(h)
    inc k
    let g = w.train82.state.gear
    if g != gear:
      let rpm = float(rpmFromOmega(w.train82.state.omegaE))
      if g > gear:
        inc ups
        if rpm < float(d0.transmission.shiftUpRpm - T(300)) or
           rpm > float(d0.engine.maxRpm + d0.engine.limiterBand):
          rpmOk = false
      else:
        downs += 1
        monotone = false
      if g != gear + 1 and g > gear: monotone = false
      log.add &" {float(k)/120.0:.3f}s:{gear}->{g}@{rpm:.0f}"
      gear = g
    if w.train82.state.gear == 5 and w.train82.state.switchLeft == T(0) and w.train82.state.releaseLeft == T(0):
      reached = true
      break
  let topSpeed = w.speed82() * 3.6

  var downshifts = 0
  var stayedForward = true
  var stopped = false
  for n in 0 ..< 20 * 120:
    w.pedal82(T(0), T(0.3))
    w.step(h)
    let g = w.train82.state.gear
    if g < gear: inc downshifts
    if g < 1: stayedForward = false
    gear = g
    if abs(w.speed82()) < 0.01:
      stopped = true
      break
  for n in 0 ..< 240:
    w.pedal82(T(0), T(1))
    w.step(h)
  let x0 = float(w.bodyPos(w.car82.chassis).x)
  for n in 0 ..< 3 * 120:
    w.pedal82(T(-0.5))
    w.step(h)
  let reverseGear = w.train82.state.gear
  let reverseV = w.speed82()
  let dx = float(w.bodyPos(w.car82.chassis).x) - x0
  echo &"S82-6 {$T}: upshifts={ups} downshifts under throttle={downs}; shifts:{log}; reached gear 5 at {float(k)/120.0:.3f} s, {topSpeed:.2f} km/h; braking downshifts={downshifts}, stopped={stopped}, forward gears maintained={stayedForward}; reverse gear={reverseGear} v={reverseV:.4f} m/s dx={dx:.4f} m"
  gate82(reached and ups == 4 and monotone and downs == 0, "S82-6 monotone upshifts")
  gate82(rpmOk, "S82-6 upshift rpm")
  gate82(downshifts > 0 and stayedForward and stopped, "S82-6 braking downshifts")
  gate82(reverseGear == -1 and reverseV < 0.0 and dx < 0.0, "S82-6 reverse")

proc sweep82[T: SomeFloat]() =
  var caseNo, failed = 0
  var sweepNegativeHeat = 0
  var sweepAbs = 0.0
  var sweepMinHeat = 0.0
  var worstResidual, worstEngineRatio, worstSpeedRatio = 0.0
  echo &"S82-7 {$T} table: case | mass kg | ratio | Ie | capacity | Hz | finite | residual | max rpm | max speed m/s | power bound m/s | final speed m/s | result"
  for mass in [150.0, 1300.0, 20000.0]:
    for ratioScale in [0.5, 1.0, 3.0]:
      for engineInertia in [0.05, 0.2, 2.0]:
        for capacity in [50.0, 300.0, 2000.0]:
          for hz in [60, 240]:
            inc caseNo
            let scale = mass / 1300.0
            var w = flat82[T](mass = mass)
            var d = defaultHatchbackDrivetrain[T]()
            d.engine.maxTorque = d.engine.maxTorque * T(scale)
            d.engine.frictionB0 = d.engine.frictionB0 * T(scale)
            d.engine.frictionB1 = d.engine.frictionB1 * T(scale)
            d.engine.inertia = T(engineInertia * scale)
            d.transmission.clutchCapacity = T(capacity * scale)
            for i in 0 ..< int(d.transmission.gearCount):
              d.transmission.gearRatios[i] *= T(ratioScale)
            d.transmission.reverseRatio *= T(ratioScale)
            w.attach82(d)
            w.car82.controls.maxBrakeTorque = T(4500.0 * scale)
            let h = T(1) / T(hz)
            let di = int(w.arena.denseIndex(w.car82.chassis))
            let v0 = float(length(w.arena.states[di].linVel))
            var finite = true
            var worst = 0.0
            var maxOmega, maxSpeed, maxBound = 0.0
            var speedOk = true
            var boundExcess = 0.0
            let engineLimit = 1.2 * float(d.engine.maxRpm + d.engine.limiterBand) * 2.0 * PI / 60.0
            for k in 0 ..< 13 * hz:
              if k == 0: w.pedal82(T(1))
              if k == 10 * hz: w.pedal82(T(0), T(1))
              w.step(h)
              let s = w.train82.state
              let vel = float(length(w.arena.states[di].linVel))
              let bound = sqrt(2.0 * max(float(s.engineWork), 0.0) / mass) + v0
              if not finite82(vel) or not finite82(s.omegaE) or not finite82(s.lastResidual) or not finite82(s.engineWork):
                finite = false
                break
              for wh in w.car82.states:
                if not finite82(wh.omega): finite = false
              worst = max(worst, float(s.lastResidual))
              let heatNow = float(s.lastClutchHeat)
              sweepMinHeat = min(sweepMinHeat, heatNow)
              sweepAbs = max(sweepAbs, w.train82.lastAbsResidual)
              if not finite82(heatNow) or heatNow < -1e-9 * abs(float(s.lastEngineWork)):
                inc sweepNegativeHeat
              maxOmega = max(maxOmega, abs(float(s.omegaE)))
              maxSpeed = max(maxSpeed, vel)
              maxBound = max(maxBound, bound)
              if vel > bound:
                speedOk = false
                boundExcess = max(boundExcess, vel - bound)
              if vel > 1e-9 and bound > 0.0:
                worstSpeedRatio = max(worstSpeedRatio, vel / bound)
            let finalSpeed = float(length(w.arena.states[di].linVel))
            let ok = finite and worst <= ledgerTol82[T]() and maxOmega <= engineLimit and speedOk
            if not ok: inc failed
            worstResidual = max(worstResidual, worst)
            worstEngineRatio = max(worstEngineRatio, maxOmega / engineLimit)
            echo &"SWEEP | {$T} | {caseNo} | {mass:.0f} | {ratioScale:.1f} | {engineInertia:.2f} | {capacity:.0f} | {hz} | {finite} | {worst:.3e} | {maxOmega*60.0/(2.0*PI):.1f} | {maxSpeed:.3f} | {maxBound:.3f} | {finalSpeed:.3f} | " & (if ok: "PASS" else: &"FAIL (speed excess {boundExcess:.4f})")
  echo &"S82-7 {$T}: cases={caseNo} failed={failed}; worst residual={worstResidual:.4e}; max engine speed/limit={worstEngineRatio:.4f}; max speed/power bound={worstSpeedRatio:.4f}"
  echo &"S82-7 heat and absolute residual {$T}: negative heat violations={sweepNegativeHeat}; min clutch heat={sweepMinHeat:.4e} J; max absolute residual={sweepAbs:.4e} J"
  gate82(sweepNegativeHeat == 0, "S82-7 nonnegative clutch heat every step")
  gate82(caseNo == 162 and failed == 0, "S82-7 adversarial sweep")

proc determinism82[T: SomeFloat]() =
  # Viability scene: serial and 1/4/8 workers over the same 15 s (launch and climb).
  let steps = 15 * HillHz
  let serial = runHillClimb[T](0, steps)
  var identical = true
  var hashes = &"serial={toHex(serial.hash,16)}"
  for workers in [1, 4, 8]:
    let r = runHillClimb[T](workers, steps)
    hashes.add &" {workers}w={toHex(r.hash,16)}"
    if r.hash != serial.hash: identical = false
  echo &"S82-8 {$T}: {steps} viability-scene steps; {hashes}; identical={identical}"
  gate82(identical and serial.nonfinite == 0, "S82-8 worker determinism")

  var w = hillWorld[T]()
  let h = T(1) / T(HillHz)
  w.pedal82(T(1))
  for k in 0 ..< 10 * HillHz:
    w.step(h)
  let saved = w.saveWorldBytes()
  gate82(saved.error == seOk and ssDrivetrain in snapshotSubsystems(saved.data), "S82-8 DRVT written")
  let original = w.train82
  for k in 0 ..< 5 * HillHz:
    w.step(h)
  let finalHash = worldStateHash(w)
  let finalBytes = w.saveWorldBytes()

  let err = w.restoreWorldBytes(saved.data)
  gate82(err == seOk, "S82-8 restore")
  let again = w.saveWorldBytes()
  let roundTrip = again.error == seOk and again.data == saved.data and w.train82 == original
  for k in 0 ..< 5 * HillHz:
    w.step(h)
  let continued = worldStateHash(w) == finalHash and w.saveWorldBytes().data == finalBytes.data
  var loaded = loadWorldBytes[T](saved.data)
  let loadOk = loaded.error == seOk and loaded.world.vehicleSystem.vehicles[0].drivetrain == original

  # A snapshot without an enabled drivetrain contains no DRVT and clears an existing one on restore.
  var plain = flat82[T]()
  let plainBytes = plain.saveWorldBytes()
  let noChunk = plainBytes.error == seOk and ssDrivetrain notin snapshotSubsystems(plainBytes.data)
  let clearErr = w.restoreWorldBytes(plainBytes.data)
  let cleared = clearErr == seOk and not w.train82.enabled
  echo &"S82-8 snapshot {$T}: bytes={saved.data.len}; DRVT round trip={roundTrip}; continuation bit-identical={continued}; load into new world={loadOk}; disabled has no DRVT={noChunk}; restore disabled clears={cleared}"
  gate82(roundTrip and continued and loadOk and noChunk and cleared, "S82-8 snapshot rollback")

proc validation82[T: SomeFloat]() =
  var w = flat82[T]()
  let before = worldStateHash(w)
  var results: seq[DrivetrainError]
  var d = defaultHatchbackDrivetrain[T]()
  d.transmission.mode = tmAuto
  w.car82.axles[0].diffKind = dkLimitedSlip
  results.add w.setVehicleDrivetrain(0, d)
  w.car82.axles[0].diffKind = dkOpen
  d.transmission.gearRatios[1] = T(0)
  results.add w.setVehicleDrivetrain(0, d)
  d = defaultHatchbackDrivetrain[T]()
  d.transmission.reverseRatio = T(2)
  results.add w.setVehicleDrivetrain(0, d)
  d = defaultHatchbackDrivetrain[T]()
  d.axleTorqueSplit[0] = T(0.5)
  results.add w.setVehicleDrivetrain(0, d)
  results.add w.setVehicleDrivetrain(5, defaultHatchbackDrivetrain[T]())
  let expected = @[dtUnsupportedDiff, dtInvalidRatio, dtInvalidRatio, dtInvalidSplit, dtInvalidVehicle]
  var unchanged = not w.train82.enabled and worldStateHash(w) == before

  var many = flat82[T]()
  let wc = many.car82.wheels[0]
  while many.car82.wheels.len < 17:
    many.car82.wheels.add wc
    many.car82.states.add WheelState[T]()
  let tooMany = many.setVehicleDrivetrain(0, defaultHatchbackDrivetrain[T]())

  w.attach82(defaultHatchbackDrivetrain[T]())
  let initialRpm = float(w.vehicleDrivetrainState(0).rpm)
  var manual = manual82[T](1)
  manual.inputs.clutchPedal = T(0.25)
  w.attach82(manual)
  let inputErr = w.setDrivetrainInputs(0, 3'i32, T(0))
  let badInput = w.setDrivetrainInputs(0, 9'i32, T(0))
  w.pedal82(T(0.5))
  for k in 0 ..< 60: w.step(T(1.0 / 120.0))
  let manualGear = w.train82.state.gear

  # Soil path: prediction and final update use the same BWR compliance.
  var sw = flat82[T]()
  let sh = T(1) / T(120)
  sw.step(sh)
  let ground = sw.car82.states[0].groundBody
  sw.registerBodySoil(ground, sandyLoamSoil[T]())
  var soilDrive = manual82[T](2)
  soilDrive.transmission.clutchCapacity = T(2000)
  sw.attach82(soilDrive)
  sw.moving82(5.0)
  sw.pedal82(T(0.1))
  var soilLocked = 0
  var soilErr = 0.0
  for k in 0 ..< 240:
    sw.step(sh)
    let dd = sw.train82
    if dd.state.stuck:
      inc soilLocked
      var sum = T(0)
      for i in 0 ..< 4:
        sum += dd.wheelJ[i] * sw.car82.states[i].omega
      soilErr = max(soilErr, abs(float(dd.state.omegaE - sum)) / max(abs(float(dd.state.omegaE)), 1.0))

  let disableErr = w.setVehicleDrivetrain(0, Drivetrain[T]())
  echo &"S82 validation {$T}: errors={results}; unchanged={unchanged}; 17 wheels={tooMany}; initial rpm={initialRpm:.3f}; manual gear={manualGear}; soil locked={soilLocked} lock error={soilErr:.4e}"
  gate82(results == expected and unchanged and tooMany == dtTooManyWheels, "S82 validation errors")
  gate82(abs(initialRpm - 800.0) < 0.01 and inputErr == dtOk and badInput == dtInvalidInput and manualGear == 3,
    "S82 initialization and manual inputs")
  let tol = when T is float64: 1e-10 else: 1e-4
  gate82(soilLocked > 0 and soilErr <= tol, "S82 soil driveline consistency")
  gate82(disableErr == dtOk and not w.train82.enabled, "S82 disable")

proc aero82[T: SomeFloat]() =
  let h = T(1) / T(240)
  let v0 = 30.0
  let cdA = 0.8
  let rho = 1.225
  let k = 0.5 * rho * cdA / 1300.0
  for direction in [1.0, -1.0]:
    # No drivetrain: aerodynamic drag is independent of the drivetrain option.
    var w = flat82[T](air = true)
    let ch = w.car82.chassis
    discard w.setBodyLinVel(ch, vec3(T(direction * v0), T(0), T(0)))
    doAssert w.setVehicleAeroDrag(0, T(cdA), T(rho))
    var maxErr = 0.0
    var monotonic = true
    var previous = v0
    var worst = 0.0
    for n in 1 .. 10 * 240:
      w.step(h)
      let di = int(w.arena.denseIndex(ch))
      let v = float(w.arena.states[di].linVel.x) * direction
      let t = float(n) * float(h)
      let expected = v0 / (1.0 + k * v0 * t)
      maxErr = max(maxErr, abs(v - expected) / expected)
      if v <= 0.0 or v >= previous: monotonic = false
      previous = v
      let a = w.car82.aeroLedger
      worst = maxLedgerResidual(worst, float(a.vehicleResidualLast))
    let a = w.car82.aeroLedger
    let lost = 0.5 * 1300.0 * (v0 * v0 - previous * previous)
    let energyErr = abs(float(a.heat) - lost) / lost
    echo &"S82 aero coast {$T} direction={direction:.0f}: v={previous:.6f} analytic={v0/(1.0+k*v0*10.0):.6f} max rel err={maxErr:.4e}; heat={float(a.heat):.4f} J lost KE={lost:.4f} J energy err={energyErr:.4e}; residual={worst:.4e}; absolute residual={a.absResidualMax:.4e} J"
    let velocityTol = when T is float32: 2e-4 else: 1e-9
    gate82(maxErr <= velocityTol, "S82 aero analytic coast-down")
    gate82(monotonic and previous < v0 - 2.0, "S82 aero opposes motion without reversing")
    let cumulativeTol = when T is float32: 2e-3 else: 1e-9
    gate82(energyErr <= cumulativeTol, "S82 aero cumulative dissipation equals kinetic energy loss")
    gate82(worst <= ledgerTol82[T](), "S82 aero per-step ledger")

  # First-step force equals quadratic drag at the initial speed, to first order in h.
  block forceCheck:
    var w = flat82[T](air = true)
    discard w.setBodyLinVel(w.car82.chassis, vec3(T(30), T(0), T(0)))
    w.car82.aeroCdA = T(cdA) # zero density selects standard air
    w.step(h)
    let expectedForce = -0.5 * rho * cdA * 30.0 * 30.0
    let force = float(w.car82.aeroLedger.force.x)
    gate82(abs(force - expectedForce) / abs(expectedForce) < 1e-4, "S82 aero force magnitude and default air density")

  # Disabled defaults and invalid configuration.
  block defaults:
    var w = flat82[T](air = true)
    let saved = w.saveWorldBytes()
    gate82(w.car82.aeroCdA == T(0) and saved.error == seOk and
           ssVehicleAeroDrag notin snapshotSubsystems(saved.data), "S82 aero disabled snapshot unchanged")
    let before = worldStateHash(w)
    let bad = w.setVehicleAeroDrag(0, T(-1)) 
    let bad2 = w.setVehicleAeroDrag(0, T(1), T(-1))
    let bad3 = w.setVehicleAeroDrag(9, T(1))
    gate82(not bad and not bad2 and not bad3 and worldStateHash(w) == before, "S82 aero rejects invalid settings")
    discard w.setBodyLinVel(w.car82.chassis, vec3(T(30), T(0), T(0)))
    w.step(h)
    gate82(w.car82.aeroLedger.heat == T(0) and abs(w.speed82( ) - 30.0) == 0.0, "S82 aero default applies no drag")

  # Snapshot continuation with drivetrain and drag.
  block snapshots:
    var w = hillWorld[T]()
    for n in 0 ..< 2 * 240:
      w.pedal82(T(1))
      w.step(h)
    let saved = w.saveWorldBytes()
    var maxCombined = 0.0
    for n in 0 ..< 240:
      w.step(h)
      maxCombined = maxLedgerResidual(maxCombined, float(w.train82.state.lastResidual))
    let finalBytes = w.saveWorldBytes()
    let finalHash = worldStateHash(w)
    let restore = w.restoreWorldBytes(saved.data)
    let roundTrip = restore == seOk and w.saveWorldBytes().data == saved.data
    for n in 0 ..< 240:
      w.step(h)
    let continued = worldStateHash(w) == finalHash and w.saveWorldBytes().data == finalBytes.data
    echo &"S82 aero snapshot {$T}: VDRG={ssVehicleAeroDrag in snapshotSubsystems(saved.data)} round trip={roundTrip}; continuation bit-identical={continued}; combined residual={maxCombined:.4e}"
    gate82(saved.error == seOk and ssVehicleAeroDrag in snapshotSubsystems(saved.data) and
           roundTrip and continued and maxCombined <= ledgerTol82[T](), "S82 aero snapshot continuation")

    var plain = flat82[T](air = true)
    let plainBytes = plain.saveWorldBytes()
    let clearErr = w.restoreWorldBytes(plainBytes.data)
    gate82(clearErr == seOk and w.car82.aeroCdA == T(0) and w.car82.aeroLedger.heat == T(0),
           "S82 aero restore clears drag")

    # Driven vehicle with drag: independent drivetrain reconstruction remains closed.
    var driven = flat82[T]()
    driven.attach82(defaultHatchbackDrivetrain[T]())
    doAssert driven.setVehicleAeroDrag(0, T(0.8), T(1.225))
    driven.pedal82(T(1))
    var combinedWorst = 0.0
    for n in 0 ..< 4 * 240:
      driven.step(h)
      combinedWorst = maxLedgerResidual(combinedWorst, float(driven.train82.state.lastResidual))
    gate82(driven.car82.aeroLedger.heat > T(0) and
           driven.vehicleDrivetrainState(0).aeroHeat == driven.car82.aeroLedger.heat and
           combinedWorst <= ledgerTol82[T](), "S82 aero included with enabled drivetrain")

proc allGates82[T: SomeFloat]() =
  template run(id: string; body: untyped) =
    test (id & " drive " & $T):
      let beforeFailures = failures82
      body
      check failures82 == beforeFailures
  run("S82-1"): freeRev82[T]()
  run("S82-2"): engagement82[T]()
  run("S82-3"):
    launch82[T](false)
    launch82[T](true)
  run("S82-4"): ledger82[T]()
  run("S82-5"): differential82[T]()
  run("S82-6"): automatic82[T]()
  run("S82-7"): sweep82[T]()
  run("S82-8"): determinism82[T]()
  run("S82-aero"): aero82[T]()
  run("S82-validation"): validation82[T]()

suite "Build Slice 82 drivetrain float64":
  allGates82[float64]()
suite "Build Slice 82 drivetrain float32":
  allGates82[float32]()

if failures82 > 0:
  echo &"Slice 82: {failures82} failed checks"
  quit(1)
