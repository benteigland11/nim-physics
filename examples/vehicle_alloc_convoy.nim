## Build Slice 83: six-car, 90-second convoy over bumps, soil, a moving platform and hills.
## Compile from the repository root: nim c -r -d:release -d:nimAllocStats --threads:on --path:src --path:. examples/vehicle_alloc_convoy.nim
import std/[math, strformat, strutils, os, monotimes, times]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib


const
  ConvoyHz* = 120
  ConvoySteps* = 10800
  ConvoyWarmup* = 120
  Hz = 120
  Masses = [1300.0, 1500.0, 1200.0, 2600.0, 1400.0, 1600.0]


func lane(i: int): float = (float(i) - 2.5) * 10.0

func height(x: float): float =
  for c in [270.0, 290.0]:
    if x >= c - 3.0 and x <= c + 3.0:
      return 0.02 * (1.0 + cos(PI * (x - c) / 3.0))
  if x >= 540.0 and x < 548.0:
    return 0.50 * (x - 540.0) / 8.0
  elif x >= 548.0 and x < 552.0:
    return 0.50 - 0.50 * (x - 548.0) / 4.0
  elif x >= 660.0 and x < 780.0:
    return 0.08 * (x - 660.0)
  elif x >= 780.0 and x < 800.0:
    let u = x - 780.0
    return 9.6 + 0.08 * u - 0.004 * u * u
  elif x >= 800.0 and x < 920.0:
    return 9.6 - 0.08 * (x - 800.0)
  else:
    return 0.0

func terrainHeight(x: float): float =
  # Trench beneath the moving platform; the platform overlaps both ends.
  if x >= 412.0 and x < 413.0: return -3.0 * (x - 412.0)
  if x >= 413.0 and x <= 518.0: return -3.0
  if x > 518.0 and x <= 519.0: return -3.0 + 3.0 * (x - 518.0)
  height(x)

func reference(t: float): tuple[x, v: float] =
  if t <= 1.0: return (0.0, 0.0)
  if t <= 5.0:
    let u = t - 1.0
    return (1.75 * u * u, 3.5 * u)
  if t <= 70.0:
    return (28.0 + 14.0 * (t - 5.0), 14.0)
  return (28.0 + 14.0 * 65.0, 0.0)

func fin(x: float): bool = x == x and abs(x) != Inf

type
  ConvoyReport* = object
    steps*, nonfinite*: int
    finalHash*, streamHash*: uint64
    hashes*: seq[uint64]
    warmup*, measured*, controls*: AllocAudit
    maxPitch*, maxRoll*, maxLateral*, finalX*, finalSpeed*: array[6, float]
    sand*, platform*, airborne*, crestUnload*, climb*, descent*, engineBrake*: array[6, int]
    upshifts*, sleeps*, wakes*: array[6, int]
    sleptBeforeWake*, wokeAtInput*: array[6, bool]
    wallSeconds*: float
    downshifts*, bumps*: array[6, int]
    maxSpeed*, maxSinkage*, finalY*: array[6, float]
    positions*: array[6, array[4, float]]
    platformStartX*, platformFinalX*: float
    initialEnergy*, finalEnergy*, minEnergy*, maxEnergy*, aeroHeat*: float
    penetrationSamples*, chassisPenetrationSamples*: int
    maxPenetration*, maxChassisPenetration*, minChassisClearance*: float

func surfaceAt(x, z, platformX: float): float =
  result = terrainHeight(x)
  if abs(z) <= 31.0:
    if x >= 320.0 and x <= 380.0: result = max(result, 0.01)
    if abs(x - platformX) <= 55.0: result = max(result, 0.02)

proc simulate[T: SomeFloat](workers, steps: int; timing: bool; timesOut: var seq[float64]): ConvoyReport =
  if workers < 0 or steps < 1:
    raise newException(ValueError, "workers must be >= 0 and steps >= 1")
  let started = getMonoTime()
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 2
  cfg.enableSleeping = true
  var w = initWorld[T](cfg, defaultSleepConfig[T]())
  let nx = 1301
  let nz = 17
  var hs = newSeq[T](nx * nz)
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      hs[iz * nx + ix] = T(terrainHeight(float(ix) - 20.0))
  discard w.createHeightFieldBody(initHeightField[T](nx, nz, T(1), T(4), hs, origin=vec3(T(-20),T(0),T(-32))))

  let sand = w.createBody(defaultBodyDef[T](boxShape(vec3(T(30),T(0.5),T(31))), btStatic,
    pos=vec3(T(350),T(-0.49),T(0)), mass=T(0)))
  w.registerBodySoil(sand, sandyLoamSoil[T]())

  # Shared kinematic platform, moved explicitly after each step.
  var pd = defaultBodyDef[T](boxShape(vec3(T(55),T(0.5),T(31))), btKinematic,
    pos=vec3(T(460),T(-0.48),T(0)), mass=T(0))
  pd.gravityScale = T(0)
  pd.linVel = vec3(T(0.05),T(0),T(0))
  let platform = w.createBody(pd)

  for i in 0 ..< 6:
    let m = Masses[i]
    let k = 28000.0 * m / 1300.0
    let c = 3500.0 * m / 1300.0
    let comp = m * 9.81 / (4.0 * k)
    let vi = w.makeFourWheelVehicle(vec3(T(0),T(1.02-comp),T(lane(i))), mass=T(m), kSusp=T(k), cSusp=T(c), arbK=T(12000), wheelWidth=T(0.22*m/1300.0))
    if i < 4:
      var d = defaultHatchbackDrivetrain[T]()
      d.engine.maxTorque = T(150.0 * m / 1300.0)
      d.transmission.clutchCapacity = T(300.0 * m / 1300.0)
      d.transmission.shiftUpRpm = T(3200)
      d.transmission.shiftDownRpm = T(1600)
      doAssert w.setVehicleDrivetrain(vi,d) == dtOk
      doAssert w.setVehicleAeroDrag(vi,T(0.8),T(1.225))
    w.vehicleSystem.vehicles[i].controls.maxDriveTorque = T(4000.0 * m / 1300.0)
    w.vehicleSystem.vehicles[i].controls.maxBrakeTorque = T(4500.0 * m / 1300.0)

  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  var integral: array[6, float]
  let dt = T(1) / T(Hz)
  result.warmup = initAllocAudit()
  result.measured = initAllocAudit()
  result.controls = initAllocAudit()
  var platformControls = initAllocAudit()
  var stream = 14695981039346656037'u64
  var prevGear: array[6, int32]
  var prevSleep: array[6, bool]
  for i in 0 ..< 6:
    prevGear[i] = w.vehicleSystem.vehicles[i].drivetrain.state.gear
  result.hashes = newSeqOfCap[uint64]((steps + 599) div 600)
  if timing: timesOut = newSeq[float64](steps)
  result.platformStartX = float(w.bodyPos(platform).x)
  result.minChassisClearance = Inf
  result.minEnergy = Inf
  result.maxEnergy = -Inf

  proc energy(): tuple[mechanical, aero: float; ok: bool] =
    result.ok = true
    for i in 0 ..< 6:
      let vp = unsafeAddr w.vehicleSystem.vehicles[i]
      let di = int(w.arena.denseIndex(vp.chassis))
      let sim = w.arena.sims[di]
      let st = w.arena.states[di]
      let v = st.linVel
      let m = if sim.invMass > T(0): 1.0 / float(sim.invMass) else: 0.0
      var e = 0.5 * m * float(v.x*v.x + v.y*v.y + v.z*v.z)
      e += m * 9.81 * float(sim.pos.y)
      let omega = st.angVel
      # Convert world angular velocity to the chassis basis.
      let axes = [rotate(sim.rot, vec3(T(1),T(0),T(0))),
                  rotate(sim.rot, vec3(T(0),T(1),T(0))),
                  rotate(sim.rot, vec3(T(0),T(0),T(1)))]
      let inv = [sim.invInertiaBody.x, sim.invInertiaBody.y, sim.invInertiaBody.z]
      for k in 0 ..< 3:
        let a = axes[k]
        let local = float(omega.x*a.x + omega.y*a.y + omega.z*a.z)
        if inv[k] > T(0): e += 0.5 * local * local / float(inv[k])
      for j in 0 ..< vp.states.len:
        let wh = vp.states[j]
        let cfgw = vp.wheels[j]
        e += 0.5 * float(cfgw.springK) * float(wh.compression) * float(wh.compression)
        e += 0.5 * float(cfgw.inertia) * float(wh.omega) * float(wh.omega)
        if not (fin(float(wh.compression)) and fin(float(wh.normalLoad)) and
                fin(float(wh.omega)) and fin(float(wh.sinkage)) and fin(float(wh.fx)) and fin(float(wh.fy))):
          result.ok = false
      if not fin(e): result.ok = false
      result.mechanical += e
      result.aero += float(vp.aeroLedger.heat)
    if not fin(result.aero): result.ok = false

  result.initialEnergy = energy().mechanical
  template controlUpdate() =
      for i in 0 ..< 6:
        let ch = w.vehicleSystem.vehicles[i].chassis
        let di = int(w.arena.denseIndex(ch))
        let p = w.arena.sims[di].pos
        let q = w.arena.sims[di].rot
        let vel = w.arena.states[di].linVel
        let x = float(p.x)
        let v = float(vel.x)
        var ctrl = w.vehicleSystem.vehicles[i].controls
        let fwd = rotate(q, vec3(T(1),T(0),T(0)))
        var targetZ = lane(i)
        if t >= 8.0 and t < 20.0:
          targetZ += 0.6 * sin(2.0 * PI * (t - 8.0) / 12.0)
        ctrl.steerAngle = T(clamp(0.06 * (float(p.z) - targetZ) + 0.8 * float(fwd.z), -0.12, 0.12))
        ctrl.throttle = T(0)
        ctrl.brake = T(0)
        ctrl.handbrake = T(0)
        if t < 1.0:
          ctrl.brake = T(1)
          ctrl.steerAngle = T(0)
        elif t < 70.0:
          let r = reference(t)
          if x >= 800.0 and x < 920.0:
            # engine-braking descent; service brake only if overspeed
            if v > 16.0: ctrl.brake = T(clamp(0.1 * (v - 16.0), 0.0, 0.5))
          else:
            let err = r.v - v + 0.35 * (r.x - x)
            var ff = 0.04
            if x >= 660.0 and x < 790.0: ff += 0.35
            ff += 0.0022 * v * v / 4.0
            let cmd = ff + 0.35 * err + integral[i]
            if cmd > 0.0 and cmd < 1.0:
              integral[i] = clamp(integral[i] + 0.08 * err / float(Hz), -0.2, 0.5)
            ctrl.throttle = T(clamp(cmd, 0.0, 1.0))
            if cmd < -0.1: ctrl.brake = T(clamp(-cmd * 0.3, 0.0, 0.5))
        elif t < 82.0:
          ctrl.brake = T(1)
          ctrl.steerAngle = w.vehicleSystem.vehicles[i].controls.steerAngle
        elif t < 82.5:
          ctrl.throttle = T(0.25)
          ctrl.steerAngle = w.vehicleSystem.vehicles[i].controls.steerAngle
        else:
          ctrl.brake = T(1)
          ctrl.steerAngle = w.vehicleSystem.vehicles[i].controls.steerAngle
        w.setVehicleControls(int32(i), ctrl)

  template physicsStep() =
    if timing:
      let t0 = getMonoTime()
      if workers > 0: w.stepParallel(dt, pool)
      else: w.step(dt)
      let t1 = getMonoTime()
      timesOut[n] = float(inNanoseconds(t1 - t0)) * 1e-6
    else:
      if workers > 0: w.stepParallel(dt, pool)
      else: w.step(dt)

  for n in 0 ..< steps:
    let t = float(n) / float(Hz)
    if n >= ConvoyWarmup:
      auditStep(result.controls):
        controlUpdate()
    else:
      controlUpdate()

    if timing:
      physicsStep()
    elif n < ConvoyWarmup:
      auditWarmup(result.warmup, 1):
        physicsStep()
    else:
      auditStep(result.measured):
        physicsStep()

    let tn = float(n+1)/float(Hz)
    if n >= ConvoyWarmup:
      auditStep(platformControls):
        discard w.setBodyPos(platform, vec3(T(460.0 + 0.05 * tn), T(-0.48), T(0)))
    else:
      discard w.setBodyPos(platform, vec3(T(460.0 + 0.05 * tn), T(-0.48), T(0)))
    let platformX = float(w.bodyPos(platform).x)
    if not fin(platformX): inc result.nonfinite

    for i in 0 ..< 6:
      let vp = addr w.vehicleSystem.vehicles[i]
      let di = int(w.arena.denseIndex(vp.chassis))
      let p = w.arena.sims[di].pos
      let q = w.arena.sims[di].rot
      let vel = w.arena.states[di].linVel
      let av = w.arena.states[di].angVel
      let x = float(p.x)
      let speed = float(length(vel))
      let fwd = rotate(q, vec3(T(1),T(0),T(0)))
      let up = rotate(q, vec3(T(0),T(1),T(0)))
      let side = rotate(q, vec3(T(0),T(0),T(1)))
      let pitch = abs(arcsin(clamp(float(fwd.y),-1.0,1.0)))*180.0/PI
      let roll = abs(arctan2(float(side.y),float(up.y)))*180.0/PI
      if not (fin(x) and fin(float(p.y)) and fin(float(p.z)) and fin(speed) and fin(pitch) and fin(roll) and
              fin(float(av.x)) and fin(float(av.y)) and fin(float(av.z))):
        inc result.nonfinite
      result.maxPitch[i] = max(result.maxPitch[i],pitch)
      result.maxRoll[i] = max(result.maxRoll[i],roll)
      result.maxLateral[i] = max(result.maxLateral[i],abs(float(p.z)-lane(i)))
      result.maxSpeed[i] = max(result.maxSpeed[i],speed)
      var load = 0.0
      var air = false
      var onSand = false
      var onPlat = false
      for j in 0 ..< vp.states.len:
        let wh = vp.states[j]
        load += float(wh.normalLoad)
        if not wh.inContact: air = true
        elif wh.groundBody == sand:
          onSand = true
          result.maxSinkage[i] = max(result.maxSinkage[i],float(wh.sinkage))
        elif wh.groundBody == platform: onPlat = true
      if onSand: inc result.sand[i]
      if onPlat: inc result.platform[i]
      if tn > 1.0 and air: inc result.airborne[i]
      if x >= 535.0 and x <= 575.0 and load < 0.5 * Masses[i] * 9.81: inc result.crestUnload[i]
      if x >= 267.0 and x <= 293.0: inc result.bumps[i]
      if x >= 660.0 and x < 780.0: inc result.climb[i]
      if x >= 800.0 and x < 920.0:
        inc result.descent[i]
        if vp.controls.throttle == T(0): inc result.engineBrake[i]
      let g = vp.drivetrain.state.gear
      if i < 4:
        if g > prevGear[i] and prevGear[i] > 0: inc result.upshifts[i]
        elif g < prevGear[i] and g > 0: inc result.downshifts[i]
      prevGear[i] = g
      let sl = w.isBodySleeping(vp.chassis)
      if sl and not prevSleep[i]: inc result.sleeps[i]
      if not sl and prevSleep[i]: inc result.wakes[i]
      if n+1 == 82*Hz: result.sleptBeforeWake[i] = sl
      if t >= 82.0 and t < 82.5 and not sl: result.wokeAtInput[i] = true
      prevSleep[i] = sl

      # Chassis-corner clearance against the analytic surface; diagnostic only.
      var deepest = 0.0
      for sx in [-2.1, 2.1]:
        for sy in [-0.4, 0.4]:
          for sz in [-0.85, 0.85]:
            let cx = x + sx*float(fwd.x) + sy*float(up.x) + sz*float(side.x)
            let cy = float(p.y) + sx*float(fwd.y) + sy*float(up.y) + sz*float(side.y)
            let cz = float(p.z) + sx*float(fwd.z) + sy*float(up.z) + sz*float(side.z)
            let clearance = cy - surfaceAt(cx, cz, platformX)
            result.minChassisClearance = min(result.minChassisClearance, clearance)
            if clearance < -1e-6: deepest = max(deepest, -clearance)
      if deepest > 0:
        inc result.chassisPenetrationSamples
        inc result.penetrationSamples
        result.maxChassisPenetration = max(result.maxChassisPenetration, deepest)
        result.maxPenetration = max(result.maxPenetration, deepest)

      for k, sec in [20, 50, 70, 90]:
        if n+1 == sec*Hz: result.positions[i][k] = x

    let en = energy()
    if not en.ok: inc result.nonfinite
    result.minEnergy = min(result.minEnergy, en.mechanical)
    result.maxEnergy = max(result.maxEnergy, en.mechanical)
    result.finalEnergy = en.mechanical
    result.aeroHeat = en.aero

    if (n+1) mod 600 == 0 or n+1 == steps:
      let h = w.worldStateHash()
      stream = (stream xor h) * 1099511628211'u64
      result.hashes.add(h)
    result.steps = n+1

  # Combine the two control windows of each step: driver input and platform motion.
  let pc = platformControls
  result.controls.allocs += pc.allocs
  result.controls.deallocs += pc.deallocs
  result.controls.maxStepAllocs += pc.maxStepAllocs
  result.controls.violatingSteps += pc.violatingSteps
  if pc.firstViolatingStep >= 0 and
     (result.controls.firstViolatingStep < 0 or pc.firstViolatingStep < result.controls.firstViolatingStep):
    result.controls.firstViolatingStep = pc.firstViolatingStep
  result.controls.invalid = result.controls.invalid or pc.invalid
  result.controls.instrumented = result.controls.instrumented and pc.instrumented
  if pc.steps != result.controls.steps: result.controls.invalid = true

  if workers > 0: pool.shutdown()
  result.platformFinalX = float(w.bodyPos(platform).x)
  result.finalHash = w.worldStateHash()
  result.streamHash = stream
  for i in 0 ..< 6:
    let ch = w.vehicleSystem.vehicles[i].chassis
    result.finalX[i] = float(w.bodyPos(ch).x)
    result.finalY[i] = float(w.bodyPos(ch).y)
    result.finalSpeed[i] = float(length(w.bodyLinVel(ch)))
  result.wallSeconds = float(inNanoseconds(getMonoTime()-started))*1e-9

proc runConvoy*[T: SomeFloat](workers = 0; steps = ConvoySteps): ConvoyReport =
  var unused: seq[float64]
  simulate[T](workers, steps, false, unused)

proc convoyPasses*(r: ConvoyReport): bool =
  if r.steps < 1 or r.nonfinite != 0: return false
  if AllocStatsEnabled:
    if not auditPassed(r.measured) or not auditPassed(r.controls): return false
    let expected = int64(max(0, r.steps - ConvoyWarmup))
    if r.measured.steps != expected or r.controls.steps != expected: return false
    if r.warmup.invalid: return false
  for i in 0 ..< 6:
    if not (fin(r.finalX[i]) and fin(r.finalSpeed[i]) and fin(r.maxPitch[i]) and
            fin(r.maxRoll[i]) and fin(r.maxLateral[i])): return false
    if r.maxPitch[i] >= 30.0 or r.maxRoll[i] >= 30.0 or r.maxLateral[i] >= 3.0: return false
  if r.steps < ConvoySteps: return true
  if r.steps != ConvoySteps or r.hashes.len != 18: return false
  for i in 0 ..< 6:
    if r.finalX[i] <= 920.0 or r.finalSpeed[i] >= 0.01: return false
    for count in [r.sand[i], r.platform[i], r.airborne[i], r.crestUnload[i], r.climb[i], r.engineBrake[i]]:
      if count < 1: return false
    if i < 4 and r.upshifts[i] < 2: return false
    if i >= 4 and not (r.sleptBeforeWake[i] and r.wokeAtInput[i]): return false
  abs(r.platformFinalX - 464.5) <= 0.001

const MemoryManager = when defined(gcOrc): "ORC" elif defined(gcArc): "ARC" else: "other"

func precisionName(T: typedesc): string =
  when T is float32: "f32" else: "f64"

func modeName(workers: int; rerun = false): string =
  if workers == 0:
    if rerun: "serial-rerun" else: "serial"
  else: "parallel-" & $workers

proc printReport*(r: ConvoyReport; prec: string; workers: int; rerun = false) =
  let a = r.measured
  echo &"RUN {MemoryManager} {prec} {modeName(workers,rerun)} steps={r.steps} warmup={r.warmup.warmupAllocs}/{r.warmup.warmupDeallocs} measured={a.allocs}/{a.deallocs} violating_steps={a.violatingSteps} first_violating_measured_step={a.firstViolatingStep} max_step_allocs={a.maxStepAllocs} controls={r.controls.allocs}/{r.controls.deallocs} nonfinite={r.nonfinite}"
  echo &"HASH {MemoryManager} {prec} {modeName(workers,rerun)} final={toHex(r.finalHash,16)} stream={toHex(r.streamHash,16)} wall_s={r.wallSeconds:.3f}"
  var hs: seq[string]
  for h in r.hashes: hs.add(toHex(h,16))
  echo "CHECKPOINTS ", hs.join(",")
  echo &"ENERGY initial_J={r.initialEnergy:.3f} final_J={r.finalEnergy:.3f} min_J={r.minEnergy:.3f} max_J={r.maxEnergy:.3f} aero_heat_J={r.aeroHeat:.3f}"
  echo &"PENETRATION chassis_samples={r.chassisPenetrationSamples} max_chassis_m={r.maxChassisPenetration:.6f} min_chassis_clearance_m={r.minChassisClearance:.6f}"
  echo &"PLATFORM start_x={r.platformStartX:.3f} final_x={r.platformFinalX:.3f} displacement_m={r.platformFinalX-r.platformStartX:.3f}"
  for i in 0 ..< 6:
    echo &"CAR {i} x20={r.positions[i][0]:.3f} x50={r.positions[i][1]:.3f} x70={r.positions[i][2]:.3f} x90={r.positions[i][3]:.3f} final_x={r.finalX[i]:.3f} final_speed={r.finalSpeed[i]:.4f} vmax={r.maxSpeed[i]:.3f} pitch={r.maxPitch[i]:.3f} roll={r.maxRoll[i]:.3f} lateral={r.maxLateral[i]:.3f} soil={r.sand[i]} sinkage={r.maxSinkage[i]:.5f} platform={r.platform[i]} airborne={r.airborne[i]} crest_unload={r.crestUnload[i]} bumps={r.bumps[i]} climb={r.climb[i]} descent={r.descent[i]} engine_brake={r.engineBrake[i]} upshifts={r.upshifts[i]} downshifts={r.downshifts[i]} sleeps={r.sleeps[i]} wakes={r.wakes[i]} slept_before_wake={r.sleptBeforeWake[i]} woke_at_input={r.wokeAtInput[i]}"

func referenceRows(text: string; kind, prec: string; r: ConvoyReport): seq[string] =
  let smoke = r.steps != ConvoySteps
  let k = if smoke: "smoke" else: kind
  if not smoke:
    for i, h in r.hashes:
      result.add(k & "\t" & prec & "\tcheckpoint\t" & $((i+1)*600) & "\t" & toHex(h,16))
  result.add(k & "\t" & prec & "\tfinal\t" & $r.steps & "\t" & toHex(r.finalHash,16))
  result.add(k & "\t" & prec & "\tstream\t" & $r.steps & "\t" & toHex(r.streamHash,16))

proc matchesReference*(text: string; prec: string; r: ConvoyReport): bool =
  let wanted = referenceRows(text, "convoy", prec, r)
  let lines = text.splitLines()
  for row in wanted:
    if row notin lines:
      echo "REFERENCE MISMATCH: ", row
      return false
  true

proc main() =
  let args = commandLineParams()
  var mode = ""
  var output = ""
  if args.len == 0:
    mode = if AllocStatsEnabled: "full" else: "physics"
  elif args.len == 1:
    case args[0]
    of "--full": mode = "full"
    of "--smoke": mode = "smoke"
    of "--timing": mode = "timing"
    else:
      if args[0].startsWith("--baseline-record=") and args[0].len > len("--baseline-record="):
        mode = "baseline"
        output = args[0][len("--baseline-record=") .. ^1]
  if mode.len == 0:
    stderr.writeLine("usage: vehicle_alloc_convoy [--full | --smoke | --baseline-record=PATH | --timing]")
    quit(2)
  if mode in ["full", "smoke"] and not AllocStatsEnabled:
    stderr.writeLine("ERROR: " & mode & " requires compiling with -d:nimAllocStats")
    quit(2)

  if mode == "timing":
    proc timing[T: SomeFloat]() =
      var samples: seq[float64]
      let r = simulate[T](0, ConvoySteps, true, samples)
      let stats = computeBenchStats(samples[ConvoyWarmup .. ^1])
      echo &"TIMING {MemoryManager} {precisionName(T)} serial median_ms={stats.medianMs:.6f} p99_ms={stats.p99Ms:.6f} wall_s={r.wallSeconds:.3f} final={toHex(r.finalHash,16)}"
    timing[float32]()
    timing[float64]()
    return

  if mode == "baseline":
    var rows = @["kind\tprecision\tcase\tstep\tvalue"]
    proc record[T: SomeFloat](rows: var seq[string]) =
      let smoke = runConvoy[T](0, 360)
      let full = runConvoy[T](0, ConvoySteps)
      printReport(smoke, precisionName(T), 0)
      printReport(full, precisionName(T), 0)
      rows.add(referenceRows("", "convoy", precisionName(T), smoke))
      rows.add(referenceRows("", "convoy", precisionName(T), full))
    record[float32](rows)
    record[float64](rows)
    try:
      writeFile(output, rows.join("\n") & "\n")
    except CatchableError as e:
      stderr.writeLine("ERROR: " & e.msg)
      quit(2)
    return

  if not AllocStatsEnabled:
    echo "Allocations were not audited (uninstrumented build)."
  else:
    echo "NOTE: ordinary reallocations are not counted by nimAllocStats (OQ-S83-5)."
  const referenceText = staticRead("../tests/fixtures/slice83_reference.tsv")
  var ok = true
  proc runPrecision[T: SomeFloat](idx: int; ok: var bool) =
    let prec = precisionName(T)
    let steps = if mode == "full": ConvoySteps else: 360
    var modes: seq[int]
    if mode == "full":
      if MemoryManager == "ORC": modes = @[0, 4, 0]
      else: modes = @[0, 1, 4, 8, 0]
    else:
      modes = @[0, 4]
      if mode == "physics": modes.add(0)
    var first: ConvoyReport
    for j, workers in modes:
      let rerun = j > 0 and workers == 0
      let r = runConvoy[T](workers, steps)
      printReport(r, prec, workers, rerun)
      var passed = convoyPasses(r) and matchesReference(referenceText, prec, r)
      if j == 0:
        first = r
      elif r.hashes != first.hashes or r.streamHash != first.streamHash or r.finalHash != first.finalHash:
        echo "DETERMINISM MISMATCH ", prec, " ", modeName(workers, rerun)
        passed = false
      echo "RESULT ", MemoryManager, " ", prec, " ", modeName(workers,rerun), " ", (if passed: "PASS" else: "FAIL")
      if not passed: ok = false
  runPrecision[float32](0, ok)
  runPrecision[float64](1, ok)
  if not ok: quit(1)

when isMainModule:
  main()
