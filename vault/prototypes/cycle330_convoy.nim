## Cycle 330 research prototype for Note 333. Compile from the repository root with --path:src --path:.
import std/[math, strformat, strutils, os, monotimes, times]
import nim_physics
import cg/universal_bench_stats_nim/src/bench_stats_lib

const
  Hz = 120
  Total = 10800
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

type
  Car = object
    sand, platform, airborne, unload, bumps, climb, descent, engineBrake: int
    up, down, sleeps, wakes, nonfinite: int
    maxPitch, maxRoll, maxLat, maxSink, maxSpeed: float
    prevGear: int32
    prevSleep, wasAir: bool
    minLoadAfterWake: int
    x20, x50, x70, stopX: float
    wakeX: float

func fin(x: float): bool = x == x and abs(x) != Inf

proc run[T: SomeFloat](workers: int; label: string) =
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

  # Shared free dynamic platform: compensate its weight each step outside... see below.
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
  var cars: array[6, Car]
  for i in 0 ..< 6:
    cars[i].prevGear = w.vehicleSystem.vehicles[i].drivetrain.state.gear
  var integral: array[6, float]
  let dt = T(1) / T(Hz)
  var wa, wd, ma, md, ca, cd, bad, maxA, firstBad = 0'i64
  firstBad = -1
  var stream = 14695981039346656037'u64

  for n in 0 ..< Total:
    let t = float(n) / float(Hz)
    let c0 = getAllocStats()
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
    let c1 = getAllocStats()
    let ctl = parseAllocStatsText($(c1-c0))
    if n >= Hz:
      ca += ctl.allocs
      cd += ctl.deallocs

    let s0 = getAllocStats()
    block:
      if workers > 0: w.stepParallel(dt, pool)
      else: w.step(dt)
    let s1 = getAllocStats()
    var a = 0'i64
    var d = 0'i64
    if (s1-s0) != AllocStats():
      let delta = parseAllocStatsText($(s1-s0))
      a = delta.allocs
      d = delta.deallocs
    if n < Hz:
      wa += a
      wd += d
    else:
      ma += a
      md += d
      if a != 0 or d != 0:
        inc bad
        if firstBad < 0: firstBad = int64(n+1)
      maxA = max(maxA,a)

    let tn = float(n+1)/float(Hz)
    for i in 0 ..< 6:
      let vp = addr w.vehicleSystem.vehicles[i]
      let di = int(w.arena.denseIndex(vp.chassis))
      let p = w.arena.sims[di].pos
      let q = w.arena.sims[di].rot
      let vel = w.arena.states[di].linVel
      let x = float(p.x)
      let speed = float(length(vel))
      let fwd = rotate(q, vec3(T(1),T(0),T(0)))
      let up = rotate(q, vec3(T(0),T(1),T(0)))
      let side = rotate(q, vec3(T(0),T(0),T(1)))
      let pitch = abs(arcsin(clamp(float(fwd.y),-1.0,1.0)))*180.0/PI
      let roll = abs(arctan2(float(side.y),float(up.y)))*180.0/PI
      if not (fin(x) and fin(float(p.y)) and fin(float(p.z)) and fin(speed) and fin(pitch) and fin(roll)):
        inc cars[i].nonfinite
      cars[i].maxPitch = max(cars[i].maxPitch,pitch)
      cars[i].maxRoll = max(cars[i].maxRoll,roll)
      cars[i].maxLat = max(cars[i].maxLat,abs(float(p.z)-lane(i)))
      cars[i].maxSpeed = max(cars[i].maxSpeed,speed)
      var load = 0.0
      var air = false
      var onSand = false
      var onPlat = false
      for wh in vp.states:
        load += float(wh.normalLoad)
        if not wh.inContact: air = true
        elif wh.groundBody == sand:
          onSand = true
          cars[i].maxSink = max(cars[i].maxSink,float(wh.sinkage))
        elif wh.groundBody == platform: onPlat = true
      if onSand: inc cars[i].sand
      if onPlat: inc cars[i].platform
      if tn > 1.0 and air: inc cars[i].airborne
      if x >= 535.0 and x <= 575.0 and load < 0.5 * Masses[i] * 9.81: inc cars[i].unload
      if x >= 267.0 and x <= 293.0: inc cars[i].bumps
      if x >= 660.0 and x < 780.0: inc cars[i].climb
      if x >= 800.0 and x < 920.0:
        inc cars[i].descent
        if vp.controls.throttle == T(0): inc cars[i].engineBrake
      let g = vp.drivetrain.state.gear
      if i < 4:
        if g > cars[i].prevGear and cars[i].prevGear > 0: inc cars[i].up
        elif g < cars[i].prevGear and g > 0: inc cars[i].down
      cars[i].prevGear = g
      let sl = w.isBodySleeping(vp.chassis)
      if sl and not cars[i].prevSleep: inc cars[i].sleeps
      if not sl and cars[i].prevSleep: inc cars[i].wakes
      cars[i].prevSleep = sl
      if n+1 == 20*Hz: cars[i].x20=x
      if n+1 == 50*Hz: cars[i].x50=x
      if n+1 == 70*Hz: cars[i].x70=x
      if n+1 == 82*Hz: cars[i].wakeX=x
    let p0 = getAllocStats()
    discard w.setBodyPos(platform, vec3(T(460.0 + 0.05 * tn), T(-0.48), T(0)))
    let p1 = getAllocStats()
    if n >= Hz and (p1-p0) != AllocStats():
      let pdelta = parseAllocStatsText($(p1-p0))
      ca += pdelta.allocs
      cd += pdelta.deallocs

    if (n+1) mod 600 == 0:
      let h = w.worldStateHash()
      stream = (stream xor h) * 1099511628211'u64
      if paramCount() > 0 and paramStr(1) == "--trace":
        echo &"trace t={tn:.1f} h={toHex(h,16)} x0={float(w.bodyPos(w.vehicleSystem.vehicles[0].chassis).x):.2f} v0={float(w.bodyLinVel(w.vehicleSystem.vehicles[0].chassis).x):.2f} x4={float(w.bodyPos(w.vehicleSystem.vehicles[4].chassis).x):.2f} v4={float(w.bodyLinVel(w.vehicleSystem.vehicles[4].chassis).x):.2f} gear={w.vehicleSystem.vehicles[0].drivetrain.state.gear}"
    # keep nothing else

  if workers > 0: pool.shutdown()
  let elapsed = float(inNanoseconds(getMonoTime()-started))*1e-9
  echo &"RUN {$T} {label} warmup={wa}/{wd} measured={ma}/{md} bad={bad} first={firstBad} max={maxA} control={ca}/{cd} hash={toHex(w.worldStateHash(),16)} stream={toHex(stream,16)} wall={elapsed:.3f}"
  let pp = w.bodyPos(platform)
  echo &"platform pos={float(pp.x):.3f},{float(pp.y):.4f},{float(pp.z):.3f}"
  for i in 0 ..< 6:
    let ch = w.vehicleSystem.vehicles[i].chassis
    let p = w.bodyPos(ch)
    let c = cars[i]
    echo &"car {i}: x(20,50,70,90)={c.x20:.1f},{c.x50:.1f},{c.x70:.1f},{float(p.x):.2f} speed={float(length(w.bodyLinVel(ch))):.4f} pitch={c.maxPitch:.2f} roll={c.maxRoll:.2f} lat={c.maxLat:.2f} vmax={c.maxSpeed:.2f} sand={c.sand} sink={c.maxSink:.4f} plat={c.platform} air={c.airborne} unload={c.unload} bump={c.bumps} climb={c.climb} desc={c.descent}/{c.engineBrake} up={c.up} down={c.down} sleep={c.sleeps} wake={c.wakes} nf={c.nonfinite}"

run[float64](0,"serial")
if getEnv("S83_FULL") == "1":
  run[float64](1,"parallel1")
  run[float64](4,"parallel4")
  run[float64](8,"parallel8")
  run[float64](0,"rerun")
run[float32](0,"serial")
if getEnv("S83_FULL") == "1":
  run[float32](1,"parallel1")
  run[float32](4,"parallel4")
  run[float32](8,"parallel8")
  run[float32](0,"rerun")
