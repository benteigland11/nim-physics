## Build Slice 85 proof-of-viability scene: a 30 t crawler excavator work cycle on sandy loam.
## 120 s at 240 Hz (28,800 steps) through PhysicsWorld.step / stepParallel, float32 and float64.
## Script: drive forward (0-10 s), pivot +90 deg-ish (10-22 s), pivot back
## (22-34 s), counter-rotation spin (34-50 s), large-radius skid-steer turn (50-80 s; steady
## window 56-66 s on flat ground, then it climbs the flank of a 2 m spoil mound),
## straight push into 12 boxes (80-95 s), reverse (95-110 s), braked stop (110-120 s).
## Turning resistance is checked against the independent quasi-static reference of
## tests/slice85_common (Wong-Chiang and bristle laws, Note 340), not against the engine.
## Compile from the repository root:
##   nim c -r -d:release -d:nimAllocStats --threads:on --path:src --path:. examples/excavator_cycle.nim
import std/[math, strformat, strutils, times]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib
import ../tests/slice85_common

const
  Hz* = 240
  Steps* = 120 * Hz
  Mass = 30000.0
  TrackL = 3.6
  Gauge = 2.4
  Width = 0.6

func fin(x: float): bool = x == x and abs(x) != Inf

proc ground*(x, z: float): float =
  ## Flat site with a 2 m spoil mound (Gaussian, sigma 3 m) at (-8, 10).
  let dx = x + 8.0
  let dz = z - 10.0
  2.0 * exp(-(dx*dx + dz*dz) / (2.0 * 9.0))

type
  Window = object
    name: string
    t0, t1: float
    n: int
    lat, net, comp, couple, yaw, yaw2: float
  ExcavatorReport* = object
    hash: uint64
    nonfinite: int
    maxBoxPen, maxHullPen: float
    windows: seq[Window]
    ledgerRel, motor, slip, compaction, exitE: float
    boxesMoved: int
    stepAllocs, allocs: int
    wallS: float
    travelled: float

proc build[T: SomeFloat](): (PhysicsWorld[T], seq[BodyHandle]) =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  var w = initWorld[T](cfg, defaultSleepConfig[T]())
  let nx = 101
  let nz = 61
  var hs = newSeq[T](nx * nz)
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      hs[iz * nx + ix] = T(ground(float(ix - 50), float(iz - 30)))
  discard w.createHeightFieldBody(initHeightField[T](nx, nz, T(1), T(1), hs,
    origin = vec3(T(-50), T(0), T(-30))))
  discard w.makeCrawler(vec3(T(0), crawlerRideHeight[T]() + T(0.02), T(0)), T(Mass), T(TrackL),
                        T(Gauge), T(Width), sandyLoamSoil[T]())
  var boxes: seq[BodyHandle]
  # The boxes sit on the path of the 80-95 s straight push (heading ~ (0.753, 0.658)
  # after the wide turn), clear of every earlier phase, so the turning windows are free of
  # body contacts and their yaw-moment closure only involves the ground (Note 342).
  let hx = 0.753
  let hz = 0.658
  for row in 0 ..< (when defined(excavatorNoBoxes): 0 else: 2):
    for col in 0 ..< 6:
      let x = 5.8 + 0.9 * float(row) * hx - (float(col) - 2.5) * 1.0 * hz
      let z = 15.9 + 0.9 * float(row) * hz + (float(col) - 2.5) * 1.0 * hx
      boxes.add w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.3), T(0.3), T(0.3))), btDynamic,
        pos = vec3(T(x), T(0.31), T(z)), mass = T(200)))
  (w, boxes)

func wrapPi(a: float): float =
  result = a
  while result > PI: result -= 2 * PI
  while result < -PI: result += 2 * PI

proc run*[T: SomeFloat](workers: int; steps = Steps): ExcavatorReport =
  var (w, boxes) = build[T]()
  let h = T(1) / T(Hz)
  let v = addr w.trackedSystem.vehicles[0]
  let di = int(w.arena.denseIndex(v[].chassis))
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  result.windows = @[Window(name: "pivot A", t0: 16, t1: 22), Window(name: "pivot B", t0: 28, t1: 34),
    Window(name: "spin", t0: 44, t1: 50), Window(name: "wide turn", t0: 56, t1: 66)]
  var box0: seq[Vec3[T]]
  for b in boxes: box0.add w.arena.sims[int(w.arena.denseIndex(b))].pos
  var holdYaw = 0.0
  var allocStart: AllocStats
  var lastPos = w.arena.sims[di].pos
  let started = epochTime()
  for i in 0 ..< steps:
    let t = float(i) / float(Hz)
    let rot = w.arena.sims[di].rot
    let fwd = rotate(rot, vec3(T(1), T(0), T(0)))
    let yaw = arctan2(-float(fwd.z), float(fwd.x))
    template hold(speed: float): TrackedControls[T] =
      let d = clamp(1.5 * wrapPi(holdYaw - yaw), -0.4, 0.4)
      TrackedControls[T](speedLeft: T(speed - d), speedRight: T(speed + d))
    var c: TrackedControls[T]
    if t < 10: c = hold(min(1.0, 0.5 * t))
    elif t < 22: c = TrackedControls[T](speedLeft: T(-0.6), speedRight: T(0.6))
    elif t < 34: c = TrackedControls[T](speedLeft: T(0.6), speedRight: T(-0.6))
    elif t < 50: c = TrackedControls[T](speedLeft: T(-1.0), speedRight: T(1.0))
    elif t < 80: c = TrackedControls[T](speedLeft: T(0.6), speedRight: T(1.0))
    elif t < 95:
      if i == 80 * Hz: holdYaw = yaw
      c = hold(1.0)
    elif t < 110: c = hold(-0.8)
    else: c = TrackedControls[T](brakeLeft: T(1), brakeRight: T(1))
    w.setTrackedControls(0, c)
    when defined(nimAllocStats):
      if i == Hz: allocStart = getAllocStats()
      let sb = getAllocStats()
    if workers > 0: w.stepParallel(h, pool) else: w.step(h)
    when defined(nimAllocStats):
      if i >= Hz: result.stepAllocs += parseAllocStatsText($(getAllocStats() - sb)).allocs
    let r = w.trackedState(0)
    let pos = w.arena.sims[di].pos
    result.travelled += float(length(pos - lastPos))
    lastPos = pos
    if not (fin(float(pos.x)) and fin(float(pos.y)) and fin(float(r.yawRate))): inc result.nonfinite
    let rot2 = w.arena.sims[di].rot
    for sx in [-1.0, 1.0]:
      for sz in [-1.0, 1.0]:
        let p = pos + rotate(rot2, vec3(T(sx * (0.5 * TrackL + 0.15)), T(-0.35), T(sz * 0.5 * (Gauge + Width))))
        result.maxHullPen = max(result.maxHullPen, ground(float(p.x), float(p.z)) - float(p.y))
    if i mod 4 == 3:
      for b in boxes:
        let bi = int(w.arena.denseIndex(b))
        let bp = w.arena.sims[bi].pos
        let br = w.arena.sims[bi].rot
        for sx in [-1.0, 1.0]:
          for sy in [-1.0, 1.0]:
            for sz in [-1.0, 1.0]:
              let p = bp + rotate(br, vec3(T(0.3 * sx), T(0.3 * sy), T(0.3 * sz)))
              result.maxBoxPen = max(result.maxBoxPen, ground(float(p.x), float(p.z)) - float(p.y))
    let tNow = float(i + 1) / float(Hz)
    when defined(excavatorTrace):
      if i mod (2 * Hz) == 0 and tNow > 48: echo "trace t=", tNow, " x=", pos.x, " z=", pos.z, " ground=", ground(float(pos.x), float(pos.z)), " yaw=", r.yawRate
    for wnd in result.windows.mitems:
      if tNow > wnd.t0 and tNow <= wnd.t1:
        inc wnd.n
        let yr = float(r.yawRate)
        wnd.yaw += yr
        wnd.yaw2 += yr * yr
        wnd.comp += float(w.trackedCompactionYawMoment(0'i32))
        for s in 0 .. 1:
          let ys = float(v[].tracks[s].side) * abs(float(v[].tracks[s].roadWheels[0].z))
          wnd.lat += float(r.tracks[s].mzLateral)
          wnd.net += float(r.tracks[s].mz)
          wnd.couple += -ys * float(r.tracks[s].fx)
  when defined(nimAllocStats):
    result.allocs = parseAllocStatsText($(getAllocStats() - allocStart)).allocs
  else:
    result.allocs = -1
    result.stepAllocs = -1
  result.wallS = epochTime() - started
  if workers > 0: pool.shutdown()
  for wnd in result.windows.mitems:
    let n = float(max(1, wnd.n))
    wnd.lat /= n; wnd.net /= n; wnd.comp /= n; wnd.couple /= n; wnd.yaw /= n; wnd.yaw2 /= n
  let l = w.trackedState(0).ledger
  result.ledgerRel = float(trackedLedgerRelative(l))
  result.motor = float(l.motorWork); result.slip = float(l.slipDissipation)
  result.compaction = float(l.compactionWork); result.exitE = float(l.exitDissipation)
  for k, b in boxes:
    let bp = w.arena.sims[int(w.arena.denseIndex(b))].pos
    if float(length(bp - box0[k])) > 0.5: inc result.boxesMoved
  result.hash = w.worldStateHash()

proc scene*[T: SomeFloat](seconds = 120): bool =
  ## seconds < 120 runs the opening of the script (regression test): the pivot gates
  ## are checked when their windows are inside the run.
  let steps = min(Steps, seconds * Hz)
  let s = run[T](0, steps)
  let p = run[T](4, steps)
  let soil = sandyLoamSoil[float]()
  let mu = tan(float(soil.phi))
  let g = RefGeom(mass: Mass, L: TrackL, gauge: Gauge, width: Width, mu: mu,
                  cohesion: float(soil.c), K: float(soil.kShear))
  let steeds = mu * Mass * G85 * TrackL / 4
  let wc = refSteadyTurn(rlWongChiang, g, -0.6, 0.6)
  let br = refSteadyTurn(rlBristle, g, -0.6, 0.6)
  let brTurn = refSteadyTurn(rlBristle, g, 0.6, 1.0)
  echo &"\n=== excavator cycle {$T}: {steps} steps at {Hz} Hz, serial {s.wallS:.1f} s wall, 4 workers {p.wallS:.1f} s wall, travelled {s.travelled:.1f} m"
  echo &"reference (30 t, loam c={g.cohesion:.0f} Pa, mu={mu:.3f}, K={g.K}): pivot WC={wc.ratio:.4f} bristle={br.ratio:.4f} wide turn bristle={brTurn.ratio:.4f} (ok={wc.ok}/{br.ok}/{brTurn.ok})"
  result = true
  var pivotRatio = 0.0
  for wnd in s.windows:
    if wnd.n == 0: continue
    let ratio = abs(wnd.lat) / steeds
    let closure = abs(wnd.net + wnd.comp) / max(abs(wnd.couple), 1e-9)
    let cv = sqrt(max(0.0, wnd.yaw2 - wnd.yaw*wnd.yaw)) / max(abs(wnd.yaw), 1e-12)
    echo &"{wnd.name:<10} yaw={wnd.yaw:+.5f} rad/s cv={cv:.2e} lateral moment={wnd.lat:+.0f} N m ratio={ratio:.4f} closure={closure:.2e} (net mz={wnd.net:+.1f} compaction yaw={wnd.comp:+.1f} couple={wnd.couple:+.1f} N m)"
    if closure > 1e-3 or cv > 0.02:
      echo "  FAIL: yaw closure/steadiness"; result = false
    if wnd.name.startsWith("pivot") or wnd.name == "spin":
      pivotRatio = ratio
      let dWc = abs(ratio - wc.ratio) / wc.ratio
      echo &"  vs Wong-Chiang {dWc:.3e} (gate 2e-2), vs bristle reference {abs(ratio - br.ratio):.3e}"
      if dWc > 0.02: echo "  FAIL: pivot ratio vs Wong-Chiang"; result = false
    if wnd.name == "wide turn":
      echo &"  wide-turn ratio {ratio:.4f} < pivot {pivotRatio:.4f}: {ratio < pivotRatio} (reference {brTurn.ratio:.4f} < {br.ratio:.4f})"
      if not (ratio < pivotRatio): echo "  FAIL: turn-radius trend"; result = false
  echo &"ledger rel={s.ledgerRel:.2e} motor={s.motor:.0f} J slip={s.slip:.0f} J compaction={s.compaction:.0f} J exit={s.exitE:.0f} J"
  echo &"box max penetration={s.maxBoxPen*100:.3f} cm, hull corners={s.maxHullPen*100:.3f} cm, boxes moved={s.boxesMoved}/12, nonfinite={s.nonfinite}"
  echo &"allocations inside step() after warm-up={s.stepAllocs} (total incl. audit={s.allocs}); hash serial={s.hash:016x} 4 workers={p.hash:016x}"
  if s.ledgerRel > 1e-3: echo "  FAIL: ledger"; result = false
  if s.maxBoxPen > 0.02 or s.maxHullPen > 0.02: echo "  FAIL: penetration"; result = false
  if s.nonfinite > 0 or p.nonfinite > 0: echo "  FAIL: nonfinite"; result = false
  if s.stepAllocs > 0: echo "  FAIL: allocations in step"; result = false
  if s.hash != p.hash: echo "  FAIL: serial != 4 workers"; result = false
  echo (if result: "PASS" else: "FAIL")

when isMainModule:
  let a = scene[float64]()
  let b = scene[float32]()
  if not (a and b): quit(1)
