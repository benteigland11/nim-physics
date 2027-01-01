
## Build Slice 83: consolidated instrumented ORC allocation gates and convoy regression.
when not defined(nimAllocStats):
  {.error: "test_slice83_allocs requires -d:nimAllocStats".}
when not defined(gcOrc):
  {.error: "test_slice83_allocs requires --mm:orc".}

import std/[macros, unittest, math, strutils, strformat, tables, os, osproc, tempfiles, monotimes, times]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib
import ../benchmarks/bench_alloc_gate
import ../examples/vehicle_alloc_convoy


type
  DriveKind = enum dLegacy, dAuto, dAutoAero, dManual
  SweepCase = object
    wheels: seq[int]
    substeps, hz: int
    masses: seq[float]
    drives: seq[DriveKind]
    diff: DifferentialKind
    clampOn: bool

  KernelInput = object
    clampOn: bool
    fz, vx, vz, h: float

  KernelResult[T] = object
    output: TireOutput[T]
    state: TireTransientState[T]
    omega: T

func precName[T](): string = (when T is float32: "f32" else: "f64")

func c01(wheels: seq[int]; substeps, hz: int; masses: seq[float]; drives: seq[DriveKind];
         diff: DifferentialKind; clampOn: bool): SweepCase =
  SweepCase(wheels: wheels, substeps: substeps, hz: hz, masses: masses, drives: drives,
            diff: diff, clampOn: clampOn)

func sweepCases(): seq[SweepCase] =
  @[
    c01(@[], 2, 120, @[], @[], dkOpen, true),
    c01(@[2], 1, 30, @[150.0], @[dLegacy], dkOpen, true),
    c01(@[3], 2, 60, @[1300.0], @[dLegacy], dkLimitedSlip, false),
    c01(@[4], 2, 120, @[1300.0], @[dLegacy], dkOpen, true),
    c01(@[4], 2, 120, @[1300.0], @[dAutoAero], dkOpen, false),
    c01(@[6], 3, 240, @[20000.0], @[dLegacy], dkTorsen, true),
    c01(@[8], 4, 240, @[20000.0], @[dLegacy], dkLimitedSlip, false),
    c01(@[2,8], 1, 60, @[150.0,20000.0], @[dLegacy], dkOpen, true),
    c01(@[8,2], 2, 60, @[20000.0,150.0], @[dLegacy], dkTorsen, false),
    c01(@[4,4], 3, 120, @[1300.0], @[dAuto,dManual], dkOpen, true),
    c01(@[4,4,4,4], 2, 60, @[1300.0], @[dLegacy], dkOpen, true),
    c01(@[4,4,4,4], 2, 60, @[1300.0], @[dAutoAero], dkOpen, true),
    c01(@[2,3,6,8], 1, 30, @[150.0], @[dLegacy], dkLimitedSlip, false),
    c01(@[8,6,3,2], 4, 240, @[20000.0], @[dLegacy], dkOpen, true),
    c01(@[4,4,4,4], 1, 30, @[150.0], @[dManual], dkOpen, false),
    c01(@[3,4,6,4], 3, 120, @[1300.0], @[dLegacy,dAuto,dLegacy,dAuto], dkOpen, true),
    c01(@[4,4,4,4,4,4,4,4], 1, 60, @[1300.0], @[dLegacy,dAutoAero], dkOpen, true),
    c01(@[2,3,4,6,8,2,4,8], 2, 120, @[150.0], @[dLegacy], dkTorsen, false),
    c01(@[8,8,8,8,8,8,8,8], 1, 30, @[20000.0], @[dLegacy], dkLimitedSlip, true),
    c01(@[4], 1, 120, @[1300.0], @[dLegacy], dkOpen, true),
    c01(@[4], 2, 120, @[1300.0], @[dAuto], dkOpen, false),
    c01(@[4], 2, 120, @[1300.0], @[dAuto], dkOpen, true),
    c01(@[4,4], 3, 60, @[1300.0], @[dLegacy], dkLimitedSlip, false),
    c01(@[4,4,4,4], 4, 240, @[1300.0], @[dAutoAero,dLegacy], dkOpen, true),
  ]

proc makeWorld[T](hz = 120; substeps = 2; ground = true; sleep = true): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = substeps
  cfg.enableSleeping = sleep
  result = initWorld[T](cfg, defaultSleepConfig[T]())
  if ground:
    discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(1000),T(1),T(1000))),
      btStatic, pos=vec3(T(0),T(-1),T(0)), mass=T(0)))

proc flatHeightfield[T](w: var PhysicsWorld[T]): BodyHandle =
  let n = 81
  var hs = newSeq[T](n*n)
  result = w.createHeightFieldBody(initHeightField[T](n, n, T(5), T(5), hs,
    origin=vec3(T(-200),T(0),T(-200))))

proc scaledDrivetrain[T](mass: float; manual = false): Drivetrain[T] =
  result = defaultHatchbackDrivetrain[T]()
  let s = mass / 1300.0
  result.engine.maxTorque = T(150.0 * s)
  result.transmission.clutchCapacity = T(300.0 * s)
  result.transmission.shiftUpRpm = T(3200)
  result.transmission.shiftDownRpm = T(1600)
  if manual:
    result.transmission.mode = tmManual
    result.inputs.gearRequest = 1
    result.inputs.clutchPedal = T(1)

proc addCar[T](w: var PhysicsWorld[T]; z: float; mass = 1300.0; wheelCount = 4;
               drive = dLegacy; diff = dkOpen; clampOn = true; y = -1.0): int32 =
  let s = mass / 1300.0
  let k = 28000.0 * s * 4.0 / float(wheelCount)
  let c = 3500.0 * s * 4.0 / float(wheelCount)
  let y0 = if y >= 0: y else: 1.02 - mass * 9.81 / (float(wheelCount) * k)
  result = w.makeFourWheelVehicle(vec3(T(0),T(y0),T(z)), mass=T(mass),
    kSusp=T(k), cSusp=T(c), wheelInertia=T(1.2*s), wheelWidth=T(0.22*s))
  var v = w.vehicleSystem.vehicles[int(result)]
  let base = v.wheels
  let baseAxle = v.axles
  case wheelCount
  of 2:
    v.wheels = @[base[0], base[2]]
    for i in 0 ..< 2: v.wheels[i].hardpointLocal.z = T(0)
    v.axles = @[baseAxle[0], baseAxle[1]]
    v.axles[0].leftWheel = 0
    v.axles[0].rightWheel = 0
    v.axles[1].leftWheel = 1
    v.axles[1].rightWheel = 1
  of 3:
    v.wheels = @[base[0], base[1], base[2]]
    v.wheels[2].hardpointLocal.z = T(0)
    v.axles[1].leftWheel = 2
    v.axles[1].rightWheel = 2
  of 4: discard
  of 6, 8:
    let xs = if wheelCount == 6: @[1.35, 0.0, -1.35] else: @[1.8, 0.6, -0.6, -1.8]
    v.wheels = @[]
    v.axles = @[]
    for a, x in xs:
      for side in 0 .. 1:
        var wh = base[(if a == 0: 0 else: 2) + side]
        wh.hardpointLocal.x = T(x)
        v.wheels.add(wh)
      var ax = baseAxle[if a == 0: 0 else: 1]
      ax.leftWheel = 2*a
      ax.rightWheel = 2*a+1
      v.axles.add(ax)
    v.wheelbase = T(xs[0] - xs[^1])
  else:
    doAssert false, "unsupported wheel count"
  for wh in v.wheels.mitems:
    wh.tire.fz0 = T(4000.0 * s * 4.0 / float(wheelCount))
    wh.clampEllipse = clampOn
  v.states = newSeq[WheelState[T]](v.wheels.len)
  v.controls.maxDriveTorque = T(1600.0 * s)
  v.controls.maxBrakeTorque = T(4500.0 * s)
  v.controls.maxHandbrakeTorque = T(3500.0 * s)
  if drive == dLegacy:
    for a in 0 ..< v.axles.len:
      v.axles[a].diffKind = diff
      v.axles[a].diffLockFactor = T(50)
      v.axles[a].torsenBias = T(3)
      v.axles[a].driveRatio = T(1) / T(v.axles.len)
      v.axles[a].brakeRatio = T(1) / T(v.axles.len)
      v.axles[a].handbrakeRatio = T(1) / T(v.axles.len)
      v.axles[a].steerEnabled = a == 0
      v.axles[a].ackermannFactor = if a == 0: T(1) else: T(0)
  else:
    for whAxle in v.axles.mitems:
      whAxle.diffKind = dkOpen
  w.vehicleSystem.vehicles[int(result)] = v
  if drive != dLegacy:
    doAssert w.setVehicleDrivetrain(result, scaledDrivetrain[T](mass, drive == dManual)) == dtOk
  if drive == dAutoAero:
    doAssert w.setVehicleAeroDrag(result, T(0.8), T(1.225))

proc laneZ(i, n: int): float = (float(i) - 0.5 * float(n-1)) * 10.0

type
  Audits = object
    physics, controls, warmup: AllocAudit

proc initAudits(): Audits =
  Audits(physics: initAllocAudit(), controls: initAllocAudit(), warmup: initAllocAudit())

proc setCtrl[T](w: var PhysicsWorld[T]; i: int; throttle, brake, steer, hand: T) =
  var c = w.vehicleSystem.vehicles[i].controls
  c.throttle = throttle
  c.brake = brake
  c.steerAngle = steer
  c.handbrake = hand
  w.setVehicleControls(int32(i), c)

proc allCtrl[T](w: var PhysicsWorld[T]; a: var Audits; throttle: float; brake = 0.0;
                steer = 0.0; hand = 0.0; measured = true) =
  if measured:
    auditStep(a.controls):
      for i in 0 ..< w.vehicleSystem.vehicles.len:
        let st = if (i and 1) == 0: steer else: -steer
        w.setCtrl(i, T(throttle), T(brake), T(st), T(hand))
  else:
    for i in 0 ..< w.vehicleSystem.vehicles.len:
      let st = if (i and 1) == 0: steer else: -steer
      w.setCtrl(i, T(throttle), T(brake), T(st), T(hand))

proc requireZero(a: AllocAudit; label: string) =
  if not auditPassed(a):
    echo "ALLOCATION FAILURE ", label, ": ", a
  check auditPassed(a)

proc requireAudits(a: Audits; label: string) =
  requireZero(a.physics, label & " physics")
  if a.controls.steps > 0 or a.controls.invalid:
    requireZero(a.controls, label & " controls")

func finite[T](x: T): bool = classify(x) notin {fcNan, fcInf, fcNegInf}

proc worldFinite[T](w: PhysicsWorld[T]): bool =
  for i in 0 ..< w.arena.len:
    let p = w.arena.sims[i].pos
    let q = w.arena.sims[i].rot
    let v = w.arena.states[i].linVel
    let av = w.arena.states[i].angVel
    for x in [p.x,p.y,p.z,q.x,q.y,q.z,q.w,v.x,v.y,v.z,av.x,av.y,av.z]:
      if not finite(x): return false
  for v in w.vehicleSystem.vehicles:
    for wh in v.states:
      if not (finite(wh.omega) and finite(wh.transient.u) and finite(wh.transient.v) and
              finite(wh.normalLoad)): return false
  true

proc pos[T](w: PhysicsWorld[T]; i: int): Vec3[T] =
  w.bodyPos(w.vehicleSystem.vehicles[i].chassis)

proc speed[T](w: PhysicsWorld[T]; i: int): float =
  float(length(w.bodyLinVel(w.vehicleSystem.vehicles[i].chassis)))

func hx(x: uint64): string = toHex(x, 16)

func bits[T](x: T): string =
  when T is float32: toHex(cast[uint32](x), 8)
  else: toHex(cast[uint64](x), 16)

var fixtures: Table[string, string]
var failedChecks = 0

template check(condition: untyped) =
  let checkOk = condition
  if not checkOk:
    inc failedChecks
    echo instantiationInfo(fullPaths = true).filename, "(", instantiationInfo(fullPaths = true).line, "): Check failed: ", astToStr(condition)

func refKey(kind, precision, caseName: string; step: int): string =
  kind & "\t" & precision & "\t" & caseName & "\t" & $step

proc referenceValue[T](kind, caseName: string; step: int; value: string) =
  let key = refKey(kind, precName[T](), caseName, step)
  if key notin fixtures:
    echo "Missing fixture: ", key
    check false
  else:
    if fixtures[key] != value:
      echo "Reference mismatch: ", key, " expected ", fixtures[key], " got ", value
    check fixtures[key] == value

proc kernelInputs(): seq[KernelInput] =
  for cl in [false, true]:
    for fz in [-1.0, 0.0, 1.0, 4000.0, 40000.0]:
      for vx in [-10.0, 0.0, 0.5, 30.0]:
        for vz in [0.0, 3.0]:
          for h in [0.0, 1.0/240.0, 1.0/60.0, 1.0/30.0]:
            result.add(KernelInput(clampOn: cl, fz: fz, vx: vx, vz: vz, h: h))
  for vx in [-0.499, 0.499, 2.499, 2.5]:
    for cl in [false, true]:
      for fz in [1.0, 4000.0]:
        result.add(KernelInput(clampOn: cl, fz: fz, vx: vx, vz: 3.0, h: 1.0/120.0))

proc runKernel[T](inputs: openArray[KernelInput]; p: PacejkaParams[T];
                  outputs: var seq[KernelResult[T]]) {.noinline.} =
  for i in 0 ..< inputs.len:
    var st = TireTransientState[T](u: T(0.01), v: T(-0.02))
    var omega = T(3)
    let brake = if (i and 1) == 0: T(0) else: T(500)
    let o = stepRelaxationAndWheelSpin(st, omega, p, T(inputs[i].fz), T(inputs[i].vx),
      T(inputs[i].vz), T(0.32), T(1.2), T(0), T(300), brake, T(inputs[i].h),
      clampEllipse=inputs[i].clampOn)
    outputs[i] = KernelResult[T](output: o, state: st, omega: omega)

func encodeKernel[T](r: KernelResult[T]): string =
  var parts: seq[string]
  for name, val in r.output.fieldPairs:
    parts.add(name & "=" & bits(val))
  for name, val in r.state.fieldPairs:
    parts.add("state." & name & "=" & bits(val))
  parts.add("omega=" & bits(r.omega))
  parts.join(",")

proc kernelGate[T]() =
  let inputs = kernelInputs()
  check inputs.len == 336
  let p = defaultPassengerTire[T]()
  var outputs = newSeq[KernelResult[T]](inputs.len)
  var a = initAllocAudit()
  auditWarmup(a, 1):
    runKernel(inputs, p, outputs)
  var repeatedMismatch = false
  for repetition in 0 ..< 3:
    auditStep(a):
      runKernel(inputs, p, outputs)
    for i in 0 ..< inputs.len:
      let encoded = encodeKernel(outputs[i])
      if repetition == 0:
        referenceValue[T]("kernel", $i, 0, encoded)
      else:
        let key = refKey("kernel", precName[T](), $i, 0)
        if key notin fixtures or fixtures[key] != encoded:
          repeatedMismatch = true
    for i in 0 ..< inputs.len:
      for _, val in outputs[i].output.fieldPairs:
        if not finite(val): repeatedMismatch = true
  check not repeatedMismatch
    # Early returns must leave the state and omega unchanged.
  for i, inp in inputs:
    if inp.fz <= 0 or inp.h <= 0:
      check bits(outputs[i].state.u) == bits(T(0.01))
      check bits(outputs[i].state.v) == bits(T(-0.02))
      check bits(outputs[i].omega) == bits(T(3))
  requireZero(a, precName[T]() & " S83-1")

proc makeSweep[T](ci: int): PhysicsWorld[T] =
  let cs = sweepCases()[ci]
  result = makeWorld[T](cs.hz, cs.substeps)
  if ci == 21 or ci == 22:
    let g = result.createBody(defaultBodyDef[T](boxShape(vec3(T(1000),T(0.5),T(1000))),
      btStatic, pos=vec3(T(0),T(-0.49),T(0)), mass=T(0)))
    if ci == 21: result.registerBodySoil(g, sandyLoamSoil[T]())
    else: result.registerBodySoil(g, drySandSoil[T]())
  for i, nw in cs.wheels:
    let mass = cs.masses[i mod cs.masses.len]
    let drive = cs.drives[i mod cs.drives.len]
    let vi = result.addCar(laneZ(i, cs.wheels.len), mass, nw, drive, cs.diff, cs.clampOn)
    if ci == 19 or ci == 20:
      let factor = if ci == 19: T(0.01) else: T(2)
      for wh in result.vehicleSystem.vehicles[int(vi)].wheels.mitems:
        wh.tire.pDx1 *= factor
        wh.tire.pDy1 *= factor

proc advance[T](w: var PhysicsWorld[T]; dt: T; workers: int; pool: var ForkJoinPool) {.inline.} =
  if workers > 0: w.stepParallel(dt, pool)
  else: w.step(dt)


func caseName(ci: int): string = "A" & align($ci, 2, '0')

proc sweepRun[T](ci: int; workers = 0): uint64 =
  let cs = sweepCases()[ci]
  var w = makeSweep[T](ci)
  let dt = T(1) / T(cs.hz)
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  defer:
    if workers > 0: pool.shutdown()
  var a = initAudits()
  w.allCtrl(a, 0.3, measured=false)
  auditWarmup(a.physics, 60):
    for _ in 0 ..< 60:
      w.advance(dt, workers, pool)
  var lcg = uint32(83 + ci)
  var contacts = 0
  var allFiniteState = true
  const throttles = [-0.3, 0.0, 0.3, 1.0]
  const steers = [-0.12, 0.0, 0.12]
  for n in 0 ..< 120:
    if n mod 30 == 0:
      lcg = lcg * 1664525'u32 + 1013904223'u32
      let th = throttles[int(lcg mod 4)]
      lcg = lcg * 1664525'u32 + 1013904223'u32
      let st = steers[int(lcg mod 3)]
      # Every vehicle receives the same sampled steering.
      auditStep(a.controls):
        for i in 0 ..< w.vehicleSystem.vehicles.len:
          w.setCtrl(i, T(th), T(0), T(st), T(0))
    auditStep(a.physics):
      w.advance(dt, workers, pool)
    if not w.worldFinite(): allFiniteState = false
    for v in w.vehicleSystem.vehicles:
      for wh in v.states:
        if wh.inContact: inc contacts
  let label = precName[T]() & " " & caseName(ci) & " workers=" & $workers
  requireAudits(a, label)
  check allFiniteState
  if cs.wheels.len > 0: check contacts > 0
  check a.physics.steps == 120
  result = w.worldStateHash()

proc speedTransitions[T]() =
  let speeds = [0.0, 0.01, 0.49, 0.5, 0.51, 2.49, 2.5, 2.51]
  let dt = T(1) / T(120)
  var count = 0
  for automatic in [false, true]:
    for si, initial in speeds:
      var w = makeWorld[T]()
      discard w.addCar(0.0, 1300.0, 4, if automatic: dAuto else: dLegacy)
      var a = initAudits()
      auditWarmup(a.physics, 60):
        for _ in 0 ..< 60:
          w.step(dt)
      let ch = w.vehicleSystem.vehicles[0].chassis
      doAssert w.setBodyLinVel(ch, vec3(T(initial), T(0), T(0)))
      w.wakeBody(ch)
      w.allCtrl(a, 0.0, brake=0.1, steer=0.02)
      for n in 0 ..< 30:
        auditStep(a.physics):
          w.step(dt)
      let id = (if automatic: "auto_" else: "legacy_") & $si
      requireAudits(a, precName[T]() & " T2 " & id)
      check a.physics.steps == 30
      check w.worldFinite()
      referenceValue[T]("T2", id, 30, hx(w.worldStateHash()))
      inc count
  check count == 16

proc saveChecked[T](w: PhysicsWorld[T]): seq[byte] =
  let saved = w.saveWorldBytes()
  doAssert saved.error == seOk, "snapshot save failed: " & $saved.error
  saved.data

proc invalidControls[T]() =
  let dt = T(1) / T(120)
  let values = [NaN, Inf, -Inf]
  let valueNames = ["nan", "inf", "ninf"]
  let fieldNames = ["throttle", "brake", "handbrake", "steerAngle"]
  var count = 0
  for automatic in [false, true]:
    var w = makeWorld[T]()
    discard w.addCar(0.0, 1300.0, 4, if automatic: dAuto else: dLegacy)
    for _ in 0 ..< 60: w.step(dt)
    for policy in [npStrict, npSkipReported]:
      w.setNumericalPolicy(policy)
      let snap = w.saveChecked()
      for fi, field in fieldNames:
        for vi, value in values:
          doAssert w.restoreWorldBytes(snap) == seOk
          # Inject directly: invalid input must reach the diagnostic step.
          case fi
          of 0: w.vehicleSystem.vehicles[0].controls.throttle = T(value)
          of 1: w.vehicleSystem.vehicles[0].controls.brake = T(value)
          of 2: w.vehicleSystem.vehicles[0].controls.handbrake = T(value)
          else: w.vehicleSystem.vehicles[0].controls.steerAngle = T(value)
          let d = w.tryStep(dt)
          let id = (if automatic: "auto_" else: "legacy_") & $policy & "_" & field & "_" & valueNames[vi]
          let outcome = $d.isOk & "," & $d.phase & "," & $d.fault & "," & hx(w.worldStateHash())
          referenceValue[T]("T3", id, 0, outcome)
          doAssert w.restoreWorldBytes(snap) == seOk
          var a = initAudits()
          w.allCtrl(a, 0.2, measured=false)
          auditWarmup(a.physics, 60):
            for _ in 0 ..< 60:
              w.step(dt)
          w.allCtrl(a, 0.2, steer=0.01)
          for _ in 0 ..< 60:
            auditStep(a.physics):
              w.step(dt)
          requireAudits(a, precName[T]() & " T3 recovery " & id)
          check w.worldFinite()
          inc count
  check count == 48

proc warmupWorld[T](w: var PhysicsWorld[T]; a: var Audits; count = 60) =
  let dt = T(1) / T(120)
  auditWarmup(a.warmup, count):
    for _ in 0 ..< count:
      w.step(dt)

template measuredStep(w, a: untyped) =
  block:
    auditStep(a.physics):
      w.step(type(w.arena.sims[0].pos.x)(1) / type(w.arena.sims[0].pos.x)(120))

proc legacyGate[T]() =
  for count in [1, 4]:
    var w = makeWorld[T]()
    for i in 0 ..< count:
      discard w.makeFourWheelVehicle(vec3(T(0), T(0.89), T(laneZ(i,count))), mass=T(1500))
    var a = initAudits()
    w.warmupWorld(a)
    var alive = true
    for n in 0 ..< 120:
      if n == 0: w.allCtrl(a, 0.6)
      measuredStep(w,a)
      alive = alive and w.worldFinite()
    for n in 0 ..< 120:
      if n == 0: w.allCtrl(a, 0.4, steer=0.05)
      measuredStep(w,a)
      alive = alive and w.worldFinite()
    var lateral = 0.0
    for i in 0 ..< count:
      check float(w.pos(i).x) > 1.0
      lateral = max(lateral, abs(float(w.pos(i).z) - laneZ(i,count)))
    check lateral > 0.01
    w.allCtrl(a, 0.0, brake=1.0)
    for n in 0 ..< 240:
      measuredStep(w,a)
      alive = alive and w.worldFinite()
      var stopped = true
      for i in 0 ..< count:
        if w.speed(i) >= 0.5: stopped = false
      if stopped: break
    for i in 0 ..< count:
      check w.speed(i) < 0.5
    check alive
    requireAudits(a, precName[T]() & " S83-2 cars=" & $count)

proc drivetrainTransitions[T]() =
  var w = makeWorld[T](sleep=false)
  discard w.addCar(0.0)
  for phase in 0 ..< 5:
    case phase
    of 1: doAssert w.setVehicleDrivetrain(0, scaledDrivetrain[T](1300.0)) == dtOk
    of 2: doAssert w.setVehicleAeroDrag(0, T(0.8), T(1.225))
    of 3: doAssert w.setVehicleDrivetrain(0, Drivetrain[T]()) == dtOk
    else: discard
    var a = initAudits()
    if phase < 4:
      w.allCtrl(a, 0.6, measured=false)
      w.warmupWorld(a)
      w.allCtrl(a, 0.6, steer=0.02)
    else:
      w.allCtrl(a, 0.0, hand=1.0)
    var alive = true
    for _ in 0 ..< 60:
      measuredStep(w,a)
      alive = alive and w.worldFinite()
    check alive
    check a.physics.steps == 60
    if phase in [1,2]: check w.vehicleSystem.vehicles[0].drivetrain.enabled
    else: check not w.vehicleSystem.vehicles[0].drivetrain.enabled
    if phase >= 2: check w.vehicleSystem.vehicles[0].aeroLedger.heat > T(0)
    requireAudits(a, precName[T]() & " S83-3 T1 phase=" & $phase)
  check w.vehicleSystem.vehicles[0].controls.handbrake == T(1)
  check float(w.pos(0).x) > 0.1

proc drivetrainGate[T]() =
  for manual in [false, true]:
    for aero in [false, true]:
      var w = makeWorld[T](sleep=false)
      let drive = if manual: dManual else: dAuto
      discard w.addCar(0.0, 1300.0, 4, drive)
      if aero: doAssert w.setVehicleAeroDrag(0, T(0.8), T(1.225))
      var a = initAudits()
      w.warmupWorld(a)
      var slips, locks, ups, downs = 0
      var alive = true
      var prevGear = w.vehicleSystem.vehicles[0].drivetrain.state.gear

      proc observe(w: PhysicsWorld[T]; slips, locks, ups, downs: var int; prevGear: var int32; alive: var bool) =
        alive = alive and w.worldFinite()
        let s = w.vehicleSystem.vehicles[0].drivetrain.state
        if s.stuck: inc locks
        elif s.lastClutchHeat > T(0): inc slips
        if s.gear > prevGear and prevGear > 0: inc ups
        if s.gear < prevGear and s.gear > 0: inc downs
        prevGear = s.gear

      var gear = 1'i32
      for n in 0 ..< 960:
        var pedal = T(0)
        if manual:
          pedal = if n < 30: T(1.0 - float(n+1)/30.0) else: T(0)
          if n == 360: gear = 2
          if n == 660: gear = 3
          if (n >= 360 and n < 372) or (n >= 660 and n < 672):
            let first = if n >= 660: 660 else: 360
            pedal = if n < first + 4: T(1) else: T(1.0 - float(n-first-3)/8.0)
        auditStep(a.controls):
          w.setCtrl(0, T(1), T(0), T(0), T(0))
          if manual:
            doAssert w.setDrivetrainInputs(0, gear, pedal) == dtOk
        measuredStep(w,a)
        observe(w, slips, locks, ups, downs, prevGear, alive)
      check float(w.pos(0).x) > 1.0

      var stopped = false
      w.allCtrl(a, 0.0, brake=1.0)
      for n in 0 ..< 600:
        if manual:
          var pedal = T(1)
          if n >= 12 and n < 360:
            # Release clutch after downshift, then disengage near standstill.
            pedal = T(0)
          if n >= 120 or w.speed(0) < 2.0: pedal = T(1)
          auditStep(a.controls):
            doAssert w.setDrivetrainInputs(0, 2'i32, pedal) == dtOk
        measuredStep(w,a)
        observe(w, slips, locks, ups, downs, prevGear, alive)
        if w.speed(0) < 0.05:
          stopped = true
          break
      check stopped
      let reverseStart = float(w.pos(0).x)
      for n in 0 ..< 120:
        auditStep(a.controls):
          w.setCtrl(0, T(-0.5), T(0), T(0), T(0))
          if manual:
            let pedal = if n < 10: T(1) elif n < 30: T(1.0-float(n-9)/20.0) else: T(0)
            doAssert w.setDrivetrainInputs(0, -1'i32, pedal) == dtOk
        measuredStep(w,a)
        observe(w, slips, locks, ups, downs, prevGear, alive)
      let reverse = reverseStart - float(w.pos(0).x)
      let heat = float(w.vehicleSystem.vehicles[0].aeroLedger.heat)
      let label = precName[T]() & " S83-3 " & (if manual: "manual" else: "auto") & (if aero: " aero" else: " no-aero")
      echo &"{label}: slip={slips} lock={locks} up={ups} down={downs} reverse={reverse:.3f} aero_heat={heat:.2f}"
      check slips > 0
      check locks > 0
      check ups >= 1
      check downs >= 1
      check reverse >= 0.1
      check w.vehicleSystem.vehicles[0].drivetrain.state.gear == -1
      if aero: check heat > 0.0
      else: check heat == 0.0
      check alive
      requireAudits(a,label)
  drivetrainTransitions[T]()

proc surfaceGate[T]() =
  for kind in 0 ..< 3:
    var w = makeWorld[T](ground=false)
    let ground = w.flatHeightfield()
    if kind == 1: w.registerBodySoil(ground, sandyLoamSoil[T]())
    elif kind == 2: w.registerBodySoil(ground, drySandSoil[T]())
    discard w.addCar(0.0)
    var a = initAudits()
    w.warmupWorld(a)
    w.allCtrl(a, 0.5, steer=0.03)
    var contacts = 0
    var sink = 0.0
    var alive = true
    for _ in 0 ..< 120:
      measuredStep(w,a)
      alive = alive and w.worldFinite()
      for wh in w.vehicleSystem.vehicles[0].states:
        if wh.inContact and wh.groundBody == ground:
          inc contacts
          sink = max(sink,float(wh.sinkage))
    check contacts > 0
    if kind > 0: check sink > 0.0
    let surfaceMove = hypot(float(w.pos(0).x), float(w.pos(0).z))
    echo precName[T](), " S83-4 heightfield=", kind, " x=", float(w.pos(0).x),
      " z=", float(w.pos(0).z), " contacts=", contacts, " sinkage=", sink
    check surfaceMove > 0.1
    if kind == 0: check float(w.pos(0).x) > 0.1
    check alive
    requireAudits(a, precName[T]() & " S83-4 heightfield=" & $kind)

  block bridge:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]()
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)
    var bd = defaultBodyDef[T](boxShape(vec3(T(20),T(0.5),T(5))), btDynamic,
      pos=vec3(T(0),T(-0.5),T(0)), mass=T(3000))
    bd.linDamping = T(0)
    bd.angDamping = T(0)
    let h = w.createBody(bd)
    discard w.makeFourWheelVehicle(vec3(T(0),T(0.85),T(0)),mass=T(1500))
    let dt = T(1.0/240.0)
    var a = initAudits()
    w.allCtrl(a,0.8,measured=false)
    var contacts = 0
    auditWarmup(a.warmup,60):
      for _ in 0 ..< 60:
        w.step(dt)
        for wh in w.vehicleSystem.vehicles[0].states:
          if wh.inContact and wh.groundBody == h: inc contacts
    w.allCtrl(a,0.8)
    var alive = true
    for _ in 0 ..< 120:
      auditStep(a.physics):
        w.step(dt)
      alive = alive and w.worldFinite()
      for wh in w.vehicleSystem.vehicles[0].states:
        if wh.inContact and wh.groundBody == h: inc contacts
    check contacts > 0
    check float(length(w.bodyLinVel(h))) > 0.0
    check alive
    requireAudits(a,precName[T]() & " S83-4 bridge")

  block drop:
    var w = makeWorld[T]()
    discard w.addCar(0.0, y=2.0)
    var a = initAudits()
    var contacts = 0
    var initiallyAirborne = true
    for wh in w.vehicleSystem.vehicles[0].states:
      if wh.inContact: initiallyAirborne = false
    check initiallyAirborne
    let dt = T(1)/T(120)
    auditWarmup(a.warmup,60):
      for _ in 0 ..< 60:
        w.step(dt)
        for wh in w.vehicleSystem.vehicles[0].states:
          if wh.inContact: inc contacts
    var alive = true
    for _ in 0 ..< 120:
      measuredStep(w,a)
      alive = alive and w.worldFinite()
      for wh in w.vehicleSystem.vehicles[0].states:
        if wh.inContact: inc contacts
    check contacts > 0
    check float(w.pos(0).y) < 1.5
    check alive
    requireAudits(a,precName[T]() & " S83-4 drop")

  block mixed:
    var w = makeWorld[T]()
    for i, nw in [2,4,8]:
      discard w.addCar(laneZ(i,3),1300.0,nw)
    var a = initAudits()
    w.warmupWorld(a)
    w.allCtrl(a,0.3,steer=0.02)
    var contacts: array[3,int]
    var alive = true
    for _ in 0 ..< 120:
      measuredStep(w,a)
      alive = alive and w.worldFinite()
      for i in 0 ..< 3:
        for wh in w.vehicleSystem.vehicles[i].states:
          if wh.inContact: inc contacts[i]
    for c in contacts: check c > 0
    check alive
    requireAudits(a,precName[T]() & " S83-4 mixed")

proc sleepLifecycleGate[T]() =
  block sleeping:
    var w = makeWorld[T]()
    for i in 0 ..< 2: discard w.addCar(laneZ(i,2))
    var a = initAudits()
    w.warmupWorld(a)
    let c0 = w.vehicleSystem.vehicles[0].chassis
    let c1 = w.vehicleSystem.vehicles[1].chassis
    var elapsed = 0
    while elapsed < 600 and not (w.isBodySleeping(c0) and w.isBodySleeping(c1)):
      measuredStep(w,a)
      inc elapsed
    check w.isBodySleeping(c0)
    check w.isBodySleeping(c1)

    var woke = false
    var otherAsleep = true
    var alive = true
    for n in 0 ..< 120:
      auditStep(a.controls):
        w.setCtrl(0, T(0.25), T(0), T(0), T(0))
      measuredStep(w,a)
      if not w.isBodySleeping(c0): woke = true
      if not w.isBodySleeping(c1): otherAsleep = false
      alive = alive and w.worldFinite()
    check woke
    check otherAsleep
    check alive
    requireAudits(a,precName[T]() & " S83-5 sleep")

  block lifecycle:
    var w = makeWorld[T](sleep=false)
    var chassis: seq[BodyHandle]
    for i in 0 ..< 2:
      discard w.addCar(laneZ(i,3))
      chassis.add(w.vehicleSystem.vehicles[^1].chassis)
    var initial = initAudits()
    w.warmupWorld(initial)
    w.allCtrl(initial,0.4)
    for _ in 0 ..< 120: measuredStep(w,initial)
    check w.worldFinite()
    requireAudits(initial,precName[T]() & " S83-5 initial")

    discard w.addCar(laneZ(2,3),1300.0,8)
    chassis.add(w.vehicleSystem.vehicles[^1].chassis)
    var added = initAudits()
    w.allCtrl(added,0.4,measured=false)
    w.warmupWorld(added)
    check added.warmup.warmupSteps == 60
    w.allCtrl(added,0.4)
    var alive = true
    var contacts = 0
    for _ in 0 ..< 120:
      measuredStep(w,added)
      alive = alive and w.worldFinite()
      for wh in w.vehicleSystem.vehicles[^1].states:
        if wh.inContact: inc contacts
    check alive
    check contacts > 0
    check added.physics.steps == 120
    requireAudits(added,precName[T]() & " S83-5 added vehicle")

    check w.destroyBody(chassis[0])
    check not w.arena.isAlive(chassis[0])
    let before1 = float(w.bodyPos(chassis[1]).x)
    let before2 = float(w.bodyPos(chassis[2]).x)
    var destroyed = initAudits()
    w.warmupWorld(destroyed)
    check destroyed.warmup.warmupSteps == 60
    proc remainingFinite(w: PhysicsWorld[T]; handles: seq[BodyHandle]): bool =
      for h in handles:
        let di = int(w.arena.denseIndex(h))
        if di < 0: return false
        let p = w.arena.sims[di].pos
        let v = w.arena.states[di].linVel
        let av = w.arena.states[di].angVel
        for x in [p.x,p.y,p.z,v.x,v.y,v.z,av.x,av.y,av.z]:
          if not finite(x): return false
      true
    let remaining = @[chassis[1],chassis[2]]
    alive = true
    for _ in 0 ..< 120:
      measuredStep(w,destroyed)
      alive = alive and remainingFinite(w,remaining)
    check alive
    check destroyed.physics.steps == 120
    check float(w.bodyPos(chassis[1]).x) > before1
    check float(w.bodyPos(chassis[2]).x) > before2
    requireAudits(destroyed,precName[T]() & " S83-5 destroyed chassis")

proc snapshotGate[T]() =
  var w = makeWorld[T](sleep=false)
  for i, d in [dLegacy,dAuto,dAutoAero,dAuto]:
    discard w.addCar(laneZ(i,4),1300.0,4,d)
  var initial = initAudits()
  w.warmupWorld(initial)
  w.allCtrl(initial,0.6,steer=0.03)
  for _ in 0 ..< 60: measuredStep(w,initial)
  check w.worldFinite()
  requireAudits(initial,precName[T]() & " S83-6 initial")

  let savedHash = w.worldStateHash()
  var saved: seq[byte]
  var saveResult: SnapshotSaveResult
  let saveDelta = countAllocs:
    saveResult = w.saveWorldBytes()
  doAssert saveResult.error == seOk
  saved = move(saveResult.data)

  var expected = newSeq[uint64](180)
  var uninterrupted = initAudits()
  var alive = true
  for n in 0 ..< 180:
    if n in [0,60]:
      let steer = if n == 0: 0.03 else: -0.03
      w.allCtrl(uninterrupted,0.5,steer=steer)
    measuredStep(w,uninterrupted)
    expected[n] = w.worldStateHash()
    alive = alive and w.worldFinite()
  check alive
  requireAudits(uninterrupted,precName[T]() & " S83-6 uninterrupted")

  for fresh in [false,true]:
    var other: PhysicsWorld[T]
    var err = seOk
    var loaded: SnapshotLoadResult[T]
    var restoreDelta: AllocDelta
    if fresh:
      restoreDelta = countAllocs:
        loaded = loadWorldBytes[T](saved)
      err = loaded.error
      other = move(loaded.world)
    else:
      restoreDelta = countAllocs:
        err = w.restoreWorldBytes(saved)
      other = move(w)
    echo precName[T](), " S83-6 ", (if fresh: "fresh load" else: "same-world restore"),
      " save=", saveDelta.allocs, "/", saveDelta.deallocs,
      " restore=", restoreDelta.allocs, "/", restoreDelta.deallocs
    check err == seOk

    check other.worldStateHash() == savedHash
    var a = initAudits()
    var equal = true
    var ok = true
    let dt = T(1)/T(120)
    for n in 0 ..< 180:
      let measured = n >= 60
      if n in [0,60]:
        let steer = if n == 0: 0.03 else: -0.03
        other.allCtrl(a,0.5,steer=steer,measured=measured)
      if measured:
        auditStep(a.physics):
          other.step(dt)
      else:
        auditWarmup(a.warmup,1):
          other.step(dt)
      if other.worldStateHash() != expected[n]: equal = false
      ok = ok and other.worldFinite()
    check equal
    check ok
    check a.warmup.warmupSteps == 60
    check a.physics.steps == 120
    requireAudits(a,precName[T]() & " S83-6 " & (if fresh: "fresh" else: "same"))

proc sweepGate[T]() =
  for ci in 0 ..< 24:
    let h = sweepRun[T](ci)
    referenceValue[T]("sweep",caseName(ci),180,hx(h))
    if ci in [0,10,15,23]:
      for workers in [1,4,8,0]:
        let again = sweepRun[T](ci,workers)
        check again == h
        referenceValue[T]("sweep",caseName(ci),180,hx(again))
  speedTransitions[T]()
  invalidControls[T]()

proc stackRun[T](workers: int): uint64 =
  var w = makeWorld[T]()
  var boxes: array[3,BodyHandle]
  for i in 0 ..< 3:
    boxes[i] = w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.25),T(0.25),T(0.25))),
      btDynamic,pos=vec3(T(0),T(0.25+0.5*float(i)),T(0)),mass=T(1)))
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  defer:
    if workers > 0: pool.shutdown()
  let dt = T(1)/T(120)
  var a = initAudits()
  auditWarmup(a.warmup,60):
    for _ in 0 ..< 60: w.advance(dt,workers,pool)
  var contacts = 0
  var slept = false
  var woke = false
  var alive = true
  for n in 1 .. 240:
    if n == 181:
      for b in boxes:
        if w.isBodySleeping(b): slept = true
      check slept
      for b in boxes: check w.isBodySleeping(b)
      auditStep(a.controls):
        w.applyImpulse(boxes[2],vec3(T(0),T(2),T(0)))
    if n == 181 or n == 182:
      auditWarmup(a.warmup,1):
        w.advance(dt,workers,pool)
    else:
      auditStep(a.physics):
        w.advance(dt,workers,pool)
    if w.activeContacts().len > 0: inc contacts
    if n >= 181 and not w.isBodySleeping(boxes[2]): woke = true
    alive = alive and w.worldFinite()
  check contacts > 0
  check slept
  check woke
  check alive
  check a.physics.steps == 238
  requireAudits(a,precName[T]() & " S83-10 stack workers=" & $workers)
  w.worldStateHash()

proc wholeEngineGate[T]() =
  let serial = stackRun[T](0)
  let parallel = stackRun[T](4)
  check serial == parallel

proc convoyGate[T]() =
  let serial = runConvoy[T](0,360)
  let parallel = runConvoy[T](4,360)
  for r in [serial,parallel]:
    check r.steps == 360
    check r.nonfinite == 0
    check r.measured.steps == 240
    requireZero(r.measured,precName[T]() & " S83-15 physics")
    requireZero(r.controls,precName[T]() & " S83-15 controls")
    check convoyPasses(r)
    referenceValue[T]("smoke","final",360,hx(r.finalHash))
    referenceValue[T]("smoke","stream",360,hx(r.streamHash))
    for i in 0 ..< 6:
      check r.finalX[i] > 1.0
  check serial.finalHash == parallel.finalHash
  check serial.hashes == parallel.hashes

proc transientAlloc(seed: int): int {.noinline.} =
  var data = newSeq[byte](1024 + seed)
  data[0] = byte(seed and 255)
  data[^1] = 7
  int(data[0]) + int(data[^1])

proc selfTestGate() =
  var sink = 0
  var empty = initAllocAudit()
  auditStep(empty):
    discard
  check auditPassed(empty)
  check empty.allocs == 0 and empty.deallocs == 0

  var transient = initAllocAudit()
  auditStep(transient):
    sink += transientAlloc(3)
  check not auditPassed(transient)
  check transient.allocs >= 1
  check transient.deallocs >= 1

  var retained = newSeq[int](128)
  var freed = initAllocAudit()
  auditStep(freed):
    retained = @[]
  check not auditPassed(freed)
  check freed.deallocs >= 1
  check freed.allocs == 0

  var one = initAllocAudit()
  for i in 1 .. 100:
    auditStep(one):
      if i == 37: sink += transientAlloc(i)
  check not auditPassed(one)
  check one.steps == 100
  check one.firstViolatingStep == 37
  check one.violatingSteps == 1

  check not auditPassed(AllocAudit())
  check not auditPassed(initAllocAudit())
  var zero = initAllocAudit()
  auditWindow(zero,0):
    for _ in 0 ..< 0: discard
  check not auditPassed(zero)

  for bad in ["", "()", "(allocCount: 1)", "(allocCount: 1, deallocCount: x)",
              "(allocCount: -1, deallocCount: 0)", "(allocCount: 1, allocCount: 1, deallocCount: 0)",
              "(allocCount: 999999999999999999999, deallocCount: 0)", "garbage"]:
    check not decodeAllocStats(bad).ok
  let good = decodeAllocStats("(allocCount: 2, deallocCount: 3)")
  check good.ok
  check good.delta.allocs == 2 and good.delta.deallocs == 3

  var outer = initAllocAudit()
  var inner = initAllocAudit()
  auditStep(outer):
    for _ in 0 ..< 100:
      auditStep(inner):
        discard
  check auditPassed(outer)
  check outer.allocs == 0 and outer.deallocs == 0
  check auditPassed(inner)

  var growth = newSeqOfCap[int](1)
  growth.add(1)
  var growthAudit = initAllocAudit()
  auditStep(growthAudit):
    for i in 0 ..< 1000: growth.add(i)
  echo "S83-8 diagnostic sequence growth: ", growthAudit.allocs, " allocations, ",
       growthAudit.deallocs, " deallocations; ordinary reallocations are not counted (OQ-S83-5)"
  check sink > 0

  var window = initAllocAudit()
  auditWindow(window,2):
    sink += transientAlloc(4)
  check not auditPassed(window)
  check window.aggregateOnly
  check window.violatingSteps == 1
  check window.firstViolatingStep == -1


proc manifestCliGate() =
  let repo = currentSourcePath().parentDir.parentDir
  let tmp = createTempDir("nphys_slice83_","")
  defer: removeDir(tmp)
  let instrumented = tmp / "probe_instrumented"
  let plain = tmp / "probe_plain"
  for enabled in [true,false]:
    let bin = if enabled: instrumented else: plain
    var cmd = "nim c --hints:off --warnings:off --path:" & quoteShell(repo / "src") &
      " --path:" & quoteShell(repo) & " --nimcache:" & quoteShell(tmp / (if enabled: "cache_on" else: "cache_off")) &
      " -o:" & quoteShell(bin)
    if enabled: cmd.add " -d:nimAllocStats"
    cmd.add " " & quoteShell(repo / "tests" / "slice83_alloc_probe.nim")
    let (output,code) = execCmdEx(cmd)
    if code != 0: echo output
    doAssert code == 0, "could not compile allocation probe"

  var caseNo = 0
  proc run(scenario: string; args: seq[string]; expected: int; enabled = true;
           runtime = true; contains = ""): string =
    inc caseNo
    let csv = tmp / ("probe_" & $caseNo & ".csv")
    var argv = @[scenario]
    if runtime: argv.add("--csv=" & csv)
    argv.add(args)
    var command = quoteShell(if enabled: instrumented else: plain)
    for a in argv: command.add " " & quoteShell(a)
    let (output,code) = execCmdEx(command)
    if code != expected:
      echo "Probe mismatch: ",command," expected exit ",expected," got ",code,"\n",output
    check code == expected
    if contains.len > 0:
      if contains notin output:
        echo "Probe output missing text: ",contains,"\n",output
      check contains in output
    if runtime:
      check fileExists(csv)
      if fileExists(csv):
        let lines = readFile(csv).strip().splitLines()
        var printed = 0
        for line in output.splitLines():
          if line.startsWith("RECORD "): inc printed
        check lines.len - 1 == printed
    result = output

  let vehicle = @["--scene=vehicle_world","--prec=both","--threads=4"]
  # B1
  let b1 = run("zero",vehicle,0)
  check "RECORD vehicle_world (f32" in b1
  check "RECORD vehicle_world (f64" in b1
  discard run("expand",@["--scene=ci","--prec=both","--threads=4"],0,runtime=false,contains="expanded=130 selectors=39")  # Slice 87 adds tracked_vehicle_legacy and tracked_vehicle_lowspeed
  discard run("expand",@["--scene=all"],0,runtime=false,contains="expanded=175 selectors=47")
  let manifest = loadAllocManifest()
  check manifest.len == 86  # Slice 87: +2 tracked scenes

  # B2
  for scene in ["unknown","", "vehicle_world,","vehicle_world,vehicle_world","all,vehicle_world"]:
    discard run("zero",@["--scene=" & scene],2,runtime=false,contains="ERROR")
  # B3
  for arg in ["--prec=bad","--unknown","--frames=0","--frames=-1","--frames=2x",
              "--frames=999999999999999999999","--warmup=-1","--warmup=10","--threads=0",
              "--threads=257","--csv=","--scene=vehicle_world"]:
    let base = if arg.startsWith("--prec="): @["--scene=vehicle_world","--threads=4"]
               elif arg.startsWith("--scene="): @["--prec=both","--threads=4"]
               else: vehicle
    let actualArgs = if arg == "--scene=vehicle_world": vehicle & @[arg] else: base & @[arg]
    discard run("zero",actualArgs,2,runtime=false,
                contains=(if arg == "--prec=bad": "invalid precision" else: "ERROR"))

  # B4
  for scenario in ["missing","duplicate","unexpected","none"]:
    discard run(scenario,vehicle,2,contains="ERROR")
  for scenario in ["bad-manifest-empty","bad-manifest-row","bad-manifest-duplicate"]:
    discard run(scenario,vehicle,2,runtime=false,contains="ERROR")

  # B5
  discard run("zero",vehicle,2,enabled=false,runtime=false,contains="-d:nimAllocStats")
  for scenario in ["unmeasured","zero-steps","invalid"]:
    discard run(scenario,vehicle,2,contains="ERROR")

  # B6-B8
  discard run("allocation",vehicle,1,contains="FAIL")
  discard run("deallocation",vehicle,1,contains="FAIL")
  discard run("hash",vehicle,1,contains="hash mismatch")
  let both = run("allocation-missing",@["--scene=vehicle_world,vehicle_aero"],2,contains="missing record")
  check "FAIL:" in both

  # B9-B10
  let wave = @["--scene=snapshot_wave2_save_restore,vehicle_world"]
  discard run("wave340",wave,0,contains="OQ-S83-6")
  discard run("wave341",wave,1,contains="FAIL")
  discard run("nonwave340",vehicle,1,contains="FAIL")
  discard run("timing",@["--scene=steep_waves_eval"],0)

  # B11
  discard run("allocation",vehicle & @["--alloc-report-only"],0,contains="WARNING")
  discard run("missing",vehicle & @["--alloc-report-only"],2,contains="ERROR")
  discard run("zero",vehicle & @["--alloc-report-only","--require-zero-alloc"],2,runtime=false,contains="ERROR")

  # A CSV write failure is a structural error.
  discard run("zero",vehicle & @["--csv=" & (tmp / "absent" / "out.csv")],2,runtime=false,contains="could not write CSV")

proc loadFixtures() =
  let text = readFile(currentSourcePath().parentDir / "fixtures" / "slice83_reference.tsv")
  let lines = text.splitLines()
  doAssert lines.len > 1 and lines[0] == "kind\tprecision\tcase\tstep\tvalue"
  for i in 1 ..< lines.len:
    if lines[i].len == 0: continue
    let c = lines[i].split('\t')
    doAssert c.len == 5
    let key = refKey(c[0],c[1],c[2],parseInt(c[3]))
    doAssert key notin fixtures
    fixtures[key] = c[4]

loadFixtures()

suite "Build Slice 83 allocation gates":
  template precisionTests(T: typedesc; label: string) =
    test label & " S83-1 tire kernel":
      let beforeChecks = failedChecks
      kernelGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-2 legacy vehicle world":
      let beforeChecks = failedChecks
      legacyGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-3 drivetrains and transitions":
      let beforeChecks = failedChecks
      drivetrainGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-4 surfaces and mixed vehicles":
      let beforeChecks = failedChecks
      surfaceGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-5 sleep and lifecycle":
      let beforeChecks = failedChecks
      sleepLifecycleGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-6 snapshots":
      let beforeChecks = failedChecks
      snapshotGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-7 sweep and parallel":
      let beforeChecks = failedChecks
      sweepGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-10 whole engine":
      let beforeChecks = failedChecks
      wholeEngineGate[T]()
      if failedChecks != beforeChecks:
        fail()
    test label & " S83-15 convoy smoke":
      let beforeChecks = failedChecks
      convoyGate[T]()
      if failedChecks != beforeChecks:
        fail()
  precisionTests(float32,"f32")
  precisionTests(float64,"f64")
  test "S83-8 allocation audit self-test":
    let beforeChecks = failedChecks
    selfTestGate()
    if failedChecks != beforeChecks:
      fail()
  test "S83-12 manifest and CLI":
    let beforeChecks = failedChecks
    manifestCliGate()
    if failedChecks != beforeChecks:
      fail()