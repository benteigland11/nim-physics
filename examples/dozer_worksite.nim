## Build Slice 84 proof-of-viability scene: a 20 t crawler dozer on a sandy-loam work site.
## 90 s at 240 Hz (21,600 steps) through PhysicsWorld.step / stepParallel, float32 and float64.
## Script: accelerate (0-10 s), pivot 180 deg (10-20 s), climb a 20 deg ramp (20-40 s),
## push 24 boxes along the plateau (40-48 s), reverse onto the slope (48-60 s),
## hold braked on the slope (60-70 s, creep measured 62-70 s), reverse down (70-90 s).
## Compile from the repository root:
##   nim c -r -d:release -d:nimAllocStats --threads:on --path:src --path:. examples/dozer_worksite.nim
import std/[math, strformat, os, times]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

const
  Hz* = 240
  Steps* = 90 * Hz
  RampDeg = 20.0
  RampStart* = 2.0                        # ramp rises toward -x from here
  RampLen* = 26.5
  Mass = 20000.0
  StartX = 6.0                           # flat ground; the ramp foot is 4 m behind

let rampTan = tan(RampDeg * PI / 180.0)

func fin(x: float): bool = x == x and abs(x) != Inf

proc ground*(x: float): float =
  if x >= RampStart: 0.0
  elif x >= RampStart - RampLen: (RampStart - x) * rampTan
  else: RampLen * rampTan

type
  Phase = object
    name: string
    t0, t1: float
    n: int
    speed, slip, sinkage, yawRate, pitchDeg, maxPitchDeg: float
  SceneReport = object
    hash: uint64
    nonfinite: int
    maxPenetration, maxHullPenetration: float
    climbMeasured, climbPredicted, climbRel: float
    climbSamples: int
    creepRate, creepDist, brakeX: float
    ledgerRel, residual, motor, brake, slip, exitE, compaction, gravity: float
    boxesPushed: int
    allocs, stepAllocs: int
    phases: seq[Phase]
    wallS: float

proc build[T: SomeFloat](): (PhysicsWorld[T], seq[BodyHandle]) =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  var w = initWorld[T](cfg, defaultSleepConfig[T]())
  let x0 = -80
  let nx = 141
  let nz = 41
  var hs = newSeq[T](nx * nz)
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      hs[iz * nx + ix] = T(ground(float(x0 + ix)))
  discard w.createHeightFieldBody(initHeightField[T](nx, nz, T(1), T(1), hs,
    origin = vec3(T(x0), T(0), T(-20))))
  discard w.makeCrawler(vec3(T(StartX), crawlerRideHeight[T]() + T(0.02), T(0)), T(Mass), T(2.7),
                        T(2.0), T(0.56), sandyLoamSoil[T]())
  var boxes: seq[BodyHandle]
  let top = RampLen * rampTan
  for row in 0 ..< (if getEnv("DOZER_NOBOXES").len > 0: 0 else: 4):
    for col in 0 ..< 6:
      let x = RampStart - RampLen - 3.0 - 0.8 * float(row)
      let z = -2.0 + 0.8 * float(col)
      boxes.add w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.25), T(0.25), T(0.25))), btDynamic,
        pos = vec3(T(x), T(top + 0.26), T(z)), mass = T(150)))
  (w, boxes)

func wrapPi(a: float): float =
  result = a
  while result > PI: result -= 2 * PI
  while result < -PI: result += 2 * PI

proc heading[T](w: PhysicsWorld[T]; di: int): (float, float) =
  let f = rotate(w.arena.sims[di].rot, vec3(T(1), T(0), T(0)))
  (arctan2(-float(f.z), float(f.x)), arcsin(clamp(float(f.y), -1.0, 1.0)))

proc predictedClimb[T](w: PhysicsWorld[T]; r: TrackedReport[T]; theta: float): float =
  ## Quasi-static climb speed: solve sum_i F_JH(N_i, s) - sum_i R_c,i = m g sin(theta) for s,
  ## then v = belt speed * (1 - s). Belt and hull move toward -x here, so magnitudes are used.
  template v: untyped = w.trackedSystem.vehicles[0]
  let law = v.soil
  let need = Mass * 9.81 * sin(theta)
  template net(s: float): float =
    var acc = 0.0
    for side in 0 .. 1:
      let cf = v.tracks[side]
      acc += float(janosiHanamotoTraction(law.c, law.phi, law.kShear, r.tracks[side].normalLoad,
        cf.patchLength * cf.width, T(s), cf.patchLength)) - abs(float(r.tracks[side].compactionForce))
    acc
  var lo = 1e-6
  var hi = 0.999
  if net(hi) < need: return 0.0
  for it in 0 ..< 80:
    let mid = 0.5 * (lo + hi)
    if net(mid) < need: lo = mid else: hi = mid
  let vb = 0.5 * abs(float(r.tracks[0].beltSpeed + r.tracks[1].beltSpeed))
  vb * (1.0 - 0.5 * (lo + hi))

proc run[T: SomeFloat](workers: int; steps = Steps): SceneReport =
  var (w, boxes) = build[T]()
  let h = T(1) / T(Hz)
  let di = int(w.arena.denseIndex(w.trackedSystem.vehicles[0].chassis))
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  result.phases = @[Phase(name: "accelerate", t0: 0, t1: 10), Phase(name: "pivot", t0: 10, t1: 20),
    Phase(name: "climb", t0: 20, t1: 40), Phase(name: "push boxes", t0: 40, t1: 48),
    Phase(name: "reverse to slope", t0: 48, t1: 60), Phase(name: "braked on slope", t0: 60, t1: 70),
    Phase(name: "reverse down", t0: 70, t1: 90)]
  var pivotStartYaw, prevYaw, unwrapped = 0.0
  var pivotDone = false
  var targetYaw = 0.0
  var creepStart: Vec3[T]
  var climbMeas, climbPred = 0.0
  var allocStart: AllocStats
  let top = RampLen * rampTan
  let started = epochTime()
  for i in 0 ..< steps:
    let t = float(i) / float(Hz)
    let (yaw, pitch) = heading(w, di)
    if i > 0: unwrapped += wrapPi(yaw - prevYaw)
    prevYaw = yaw
    var c = TrackedControls[T]()
    template hold(speed: float; target: float): TrackedControls[T] =
      let d = clamp(1.5 * wrapPi(target - yaw), -0.5, 0.5)
      TrackedControls[T](speedLeft: T(speed - d), speedRight: T(speed + d))
    if t < 10: c = hold(min(2.5, 0.5 * t), 0.0)
    elif t < 20:
      if t == 10.0 or i == 10 * Hz: pivotStartYaw = unwrapped
      if not pivotDone and abs(unwrapped - pivotStartYaw) < PI - 0.02:
        c = TrackedControls[T](speedLeft: T(-0.9), speedRight: T(0.9))
      else:
        pivotDone = true
        targetYaw = wrapPi(0.0 + PI)
        c = hold(0.0, targetYaw)
    elif t < 48: c = hold(2.5, targetYaw)
    elif t < 60: c = hold(-2.5, targetYaw)
    elif t < 70: c = TrackedControls[T](brakeLeft: T(1), brakeRight: T(1))
    else: c = hold(-2.0, targetYaw)
    w.setTrackedControls(0, c)
    when defined(nimAllocStats):
      if i == Hz: allocStart = getAllocStats()
    when defined(nimAllocStats):
      let sb = getAllocStats()
    if workers > 0: w.stepParallel(h, pool) else: w.step(h)
    when defined(nimAllocStats):
      if i >= Hz: result.stepAllocs += parseAllocStatsText($(getAllocStats() - sb)).allocs
    let r = w.trackedState(0)
    let pos = w.arena.sims[di].pos
    if not (fin(float(pos.x)) and fin(float(pos.y)) and fin(float(r.speed))): inc result.nonfinite
    # Penetration of the hull corners and the boxes below the analytic terrain.
    let rot = w.arena.sims[di].rot
    for sx in [-1.0, 1.0]:
      for sz in [-1.0, 1.0]:
        let p = pos + rotate(rot, vec3(T(sx * 1.5), T(-0.35), T(sz * 1.28)))
        result.maxHullPenetration = max(result.maxHullPenetration, ground(float(p.x)) - float(p.y))
    if i mod 4 == 3:
      for b in boxes:
        let bi = int(w.arena.denseIndex(b))
        let bp = w.arena.sims[bi].pos
        let br = w.arena.sims[bi].rot
        for sx in [-1.0, 1.0]:
          for sy in [-1.0, 1.0]:
            for sz in [-1.0, 1.0]:
              let p = bp + rotate(br, vec3(T(0.25 * sx), T(0.25 * sy), T(0.25 * sz)))
              result.maxPenetration = max(result.maxPenetration, ground(float(p.x)) - float(p.y))
    let tNow = float(i + 1) / float(Hz)
    let gs = float(length(w.arena.states[di].linVel))
    for ph in result.phases.mitems:
      if tNow > ph.t0 and tNow <= ph.t1:
        inc ph.n
        ph.speed += gs
        ph.slip += 0.5 * float(abs(r.tracks[0].slip) + abs(r.tracks[1].slip))
        ph.sinkage += 0.5 * float(r.tracks[0].sinkage + r.tracks[1].sinkage)
        ph.yawRate += float(r.yawRate)
        ph.pitchDeg += pitch * 180 / PI
        ph.maxPitchDeg = max(ph.maxPitchDeg, abs(pitch * 180 / PI))
    # Steady climb: fully on the ramp (both ends), pitched within 1 deg of the ramp.
    let cx = float(pos.x)
    if tNow > 20 and tNow <= 40 and cx < RampStart - 3.0 and cx > RampStart - RampLen + 3.0 and
       abs(abs(pitch) - RampDeg * PI / 180) < PI / 180:
      climbMeas += gs
      climbPred += predictedClimb(w, r, RampDeg * PI / 180)
      inc result.climbSamples
    if i == 62 * Hz:
      creepStart = pos
      result.brakeX = float(pos.x)
    if tNow > 62 and tNow <= 70:
      result.creepDist = max(result.creepDist, float(length(pos - creepStart)))
  when defined(nimAllocStats):
    result.allocs = parseAllocStatsText($(getAllocStats() - allocStart)).allocs
  else:
    result.allocs = -1
  result.wallS = epochTime() - started
  if workers > 0: pool.shutdown()
  for ph in result.phases.mitems:
    let n = float(max(1, ph.n))
    ph.speed /= n; ph.slip /= n; ph.sinkage /= n; ph.yawRate /= n; ph.pitchDeg /= n
  if result.climbSamples > 0:
    result.climbMeasured = climbMeas / float(result.climbSamples)
    result.climbPredicted = climbPred / float(result.climbSamples)
    result.climbRel = abs(result.climbMeasured - result.climbPredicted) / max(1e-9, result.climbPredicted)
  result.creepRate = result.creepDist / 8.0
  let l = w.trackedState(0).ledger
  result.ledgerRel = trackedLedgerRelative(l)
  result.residual = float(l.residual)
  result.motor = float(l.motorWork); result.brake = float(l.brakeWork)
  result.slip = float(l.slipDissipation); result.exitE = float(l.exitDissipation)
  result.compaction = float(l.compactionWork); result.gravity = float(l.externalGravityWork)
  for b in boxes:
    let bi = int(w.arena.denseIndex(b))
    let bp = w.arena.sims[bi].pos
    if float(bp.x) < RampStart - RampLen - 12.0 or float(bp.y) < top - 0.5: inc result.boxesPushed
  result.hash = w.worldStateHash()

proc scene*[T: SomeFloat](seconds = 90): bool =
  ## seconds < 90 runs the opening of the script only (regression test) and skips the
  ## climb and braked-slope gates, which need the later phases.
  let steps = min(Steps, seconds * Hz)
  let full = steps == Steps
  let s = run[T](0, steps)
  let p = run[T](4, steps)
  echo &"\n=== dozer work site {$T}: {steps} steps at {Hz} Hz, serial {s.wallS:.1f} s wall, 4 workers {p.wallS:.1f} s wall"
  echo "phase              speed m/s  slip    sinkage mm  yaw rad/s  pitch deg  max pitch"
  for ph in s.phases:
    echo &"{ph.name:<18} {ph.speed:9.3f}  {ph.slip:6.4f}  {ph.sinkage*1000:10.2f}  {ph.yawRate:9.4f}  {ph.pitchDeg:9.2f}  {ph.maxPitchDeg:9.2f}"
  echo &"ledger: motor={s.motor:.0f} J brake={s.brake:.0f} J gravity={s.gravity:.0f} J slip={s.slip:.0f} J exit={s.exitE:.0f} J compaction={s.compaction:.0f} J residual={s.residual:.3f} J rel={s.ledgerRel:.3e}"
  echo &"climb: measured={s.climbMeasured:.4f} m/s quasi-static={s.climbPredicted:.4f} m/s rel={s.climbRel:.4e} ({s.climbSamples} samples)"
  echo &"braked creep on slope at x={s.brakeX:.2f} m (ground {ground(s.brakeX):.2f} m): {s.creepDist*1000:.4f} mm over 8 s ({s.creepRate*1000:.5f} mm/s)"
  echo &"penetration: boxes max={s.maxPenetration*100:.3f} cm, hull corners max={s.maxHullPenetration*100:.3f} cm; boxes pushed={s.boxesPushed}/24"
  echo &"nonfinite={s.nonfinite} steady allocations in step()={s.stepAllocs} (whole loop incl. audit strings {s.allocs}) hash serial={s.hash:016x} 4w={p.hash:016x}"
  let tol = 1e-3
  result = s.nonfinite == 0 and p.nonfinite == 0 and s.maxPenetration <= 0.02 and
    s.maxHullPenetration <= 0.02 and (not full or (s.climbSamples > 0 and s.climbRel <= 0.10 and
    s.creepRate <= 1e-3 and s.brakeX < RampStart - 3.0 and s.brakeX > RampStart - RampLen + 3.0)) and s.ledgerRel <= tol and s.hash == p.hash and
    s.stepAllocs == 0
  echo "viability ", $T, ": ", (if result: "PASS" else: "FAIL")

when isMainModule:
  let only = getEnv("DOZER_PRECISION")
  var ok = true
  if only != "f32": ok = scene[float64]() and ok
  if only != "f64": ok = scene[float32]() and ok
  if not ok: quit(1)
