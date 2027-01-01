## Build Slice 87 shared helpers. Reference turns come from the independent
## solver in tests/slice85_common.nim.
import std/[math, strformat, strutils, os, unittest]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib
import ./slice85_common
export slice85_common, bench_stats_lib

const
  G2* = "G2"
  G11* = "G11"
  G30* = "G30"
  G40* = "G40"

type
  Sweep87* = object
    geom*: string
    belt*: float
    loam*: bool
    mu*: float
    steer*: float
    shoes*: int
    hz*: int
    kShear*: float
    zeta*: float
    reverse*: bool
    substeps*: int

  Rig87*[T: SomeFloat] = object
    w*: PhysicsWorld[T]
    vi*: int32
    ground*: BodyHandle

  Window87* = object
    n*: int
    yaw*, m2*, lateral*, net*, compaction*, couple*: float
    fx*, torque*, slip*, mz*: array[2, float]

  Audit87* = object
    finite*: bool
    ledgerOk*: bool
    fixed*: bool
    bounded*: bool
    observations*: int
    worstAbs*, worstRel*, worstRatio*: float
    initial*: bool

const FrozenSweep87* = [
  Sweep87(geom: "G11", belt: -2.0, loam: false, mu: 1.2, steer: -0.5, shoes: 20, hz: 120, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: 0.01, loam: false, mu: 0.0, steer: 0.5, shoes: 21, hz: 120, kShear: 0.025, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: -0.05, loam: false, mu: 0.15, steer: 0.0, shoes: 20, hz: 120, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G30", belt: -0.5, loam: false, mu: 0.3, steer: -0.5, shoes: 2, hz: 120, kShear: 0.005, zeta: 0.5, reverse: true, substeps: 1),
  Sweep87(geom: "G40", belt: -2.0, loam: false, mu: 0.3, steer: 0.5, shoes: 5, hz: 240, kShear: 0.025, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G30", belt: 2.0, loam: false, mu: 0.0, steer: -0.5, shoes: 1, hz: 480, kShear: 0.025, zeta: 0.0, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: 8.0, loam: false, mu: 0.15, steer: 0.0, shoes: 20, hz: 480, kShear: 0.025, zeta: 0.0, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: 8.0, loam: false, mu: 1.2, steer: -1.0, shoes: 21, hz: 240, kShear: 0.005, zeta: 0.5, reverse: true, substeps: 1),
  Sweep87(geom: "G30", belt: 0.0, loam: false, mu: 0.15, steer: 0.5, shoes: 20, hz: 480, kShear: 0.025, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: 0.1, loam: false, mu: 0.8, steer: -1.0, shoes: 20, hz: 240, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: 0.5, loam: false, mu: 0.3, steer: 0.5, shoes: 1, hz: 60, kShear: 0.1, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G30", belt: 0.01, loam: true, mu: 0.0, steer: 0.0, shoes: 20, hz: 240, kShear: 0.005, zeta: 0.5, reverse: true, substeps: 1),
  Sweep87(geom: "G40", belt: 0.05, loam: true, mu: 0.0, steer: -1.0, shoes: 2, hz: 480, kShear: 0.1, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G30", belt: -8.0, loam: false, mu: 0.15, steer: -0.5, shoes: 21, hz: 60, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: 0.05, loam: false, mu: 0.3, steer: 0.5, shoes: 20, hz: 120, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: 0.1, loam: true, mu: 0.0, steer: 0.5, shoes: 21, hz: 480, kShear: 0.025, zeta: 1.0, reverse: true, substeps: 1),
  Sweep87(geom: "G2", belt: 0.3, loam: false, mu: 0.0, steer: -0.5, shoes: 20, hz: 240, kShear: 0.025, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: -0.01, loam: false, mu: 0.8, steer: -0.5, shoes: 20, hz: 120, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: -0.3, loam: true, mu: 0.0, steer: -0.5, shoes: 20, hz: 480, kShear: 0.025, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: 2.0, loam: false, mu: 1.2, steer: 0.0, shoes: 20, hz: 120, kShear: 0.005, zeta: 1.0, reverse: true, substeps: 1),
  Sweep87(geom: "G30", belt: 0.3, loam: false, mu: 0.15, steer: 0.0, shoes: 21, hz: 120, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: 0.01, loam: false, mu: 0.3, steer: -1.0, shoes: 80, hz: 60, kShear: 0.1, zeta: 0.0, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: 0.0, loam: true, mu: 0.0, steer: -0.5, shoes: 21, hz: 240, kShear: 0.025, zeta: 0.0, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: 8.0, loam: false, mu: 0.8, steer: 0.5, shoes: 80, hz: 120, kShear: 0.1, zeta: 1.0, reverse: true, substeps: 1),
  Sweep87(geom: "G2", belt: -0.01, loam: false, mu: 1.2, steer: 0.5, shoes: 20, hz: 240, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: -0.5, loam: false, mu: 0.15, steer: -1.0, shoes: 20, hz: 60, kShear: 0.1, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: 0.3, loam: true, mu: 0.0, steer: 0.5, shoes: 80, hz: 60, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G40", belt: 0.0, loam: false, mu: 0.3, steer: 0.0, shoes: 80, hz: 60, kShear: 0.1, zeta: 0.5, reverse: true, substeps: 1),
  Sweep87(geom: "G30", belt: 0.5, loam: false, mu: 0.8, steer: -0.5, shoes: 80, hz: 480, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: -0.1, loam: false, mu: 0.15, steer: -0.5, shoes: 20, hz: 120, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: -2.0, loam: false, mu: 0.0, steer: -1.0, shoes: 80, hz: 60, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: 0.05, loam: false, mu: 0.8, steer: 0.0, shoes: 1, hz: 240, kShear: 0.025, zeta: 0.5, reverse: true, substeps: 1),
  Sweep87(geom: "G2", belt: 0.01, loam: false, mu: 0.8, steer: -0.5, shoes: 5, hz: 480, kShear: 0.005, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: -8.0, loam: false, mu: 1.2, steer: 0.0, shoes: 20, hz: 480, kShear: 0.025, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: 0.0, loam: false, mu: 1.2, steer: -1.0, shoes: 1, hz: 120, kShear: 0.005, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: -0.5, loam: false, mu: 1.2, steer: 0.0, shoes: 80, hz: 240, kShear: 0.025, zeta: 0.0, reverse: true, substeps: 1),
  Sweep87(geom: "G30", belt: -0.1, loam: false, mu: 0.0, steer: -1.0, shoes: 80, hz: 60, kShear: 0.005, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G30", belt: -0.01, loam: false, mu: 0.0, steer: -1.0, shoes: 80, hz: 60, kShear: 0.025, zeta: 0.0, reverse: false, substeps: 1),
  Sweep87(geom: "G30", belt: -0.05, loam: false, mu: 0.3, steer: -0.5, shoes: 21, hz: 480, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: 2.0, loam: false, mu: 0.15, steer: 0.5, shoes: 80, hz: 240, kShear: 0.1, zeta: 0.5, reverse: true, substeps: 1),
  Sweep87(geom: "G30", belt: -0.3, loam: false, mu: 1.2, steer: -1.0, shoes: 21, hz: 60, kShear: 0.005, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G2", belt: -0.05, loam: false, mu: 0.8, steer: 0.5, shoes: 2, hz: 60, kShear: 0.025, zeta: 0.0, reverse: false, substeps: 1),
  Sweep87(geom: "G30", belt: 0.1, loam: false, mu: 0.0, steer: 0.0, shoes: 5, hz: 60, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: -0.01, loam: false, mu: 0.3, steer: 0.0, shoes: 21, hz: 480, kShear: 0.1, zeta: 0.5, reverse: true, substeps: 1),
  Sweep87(geom: "G40", belt: -0.1, loam: false, mu: 0.8, steer: 0.5, shoes: 21, hz: 480, kShear: 0.025, zeta: 1.0, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: -0.3, loam: false, mu: 0.0, steer: 0.0, shoes: 2, hz: 240, kShear: 0.1, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: 0.5, loam: true, mu: 0.0, steer: -1.0, shoes: 20, hz: 240, kShear: 0.025, zeta: 0.5, reverse: false, substeps: 1),
  Sweep87(geom: "G11", belt: -8.0, loam: true, mu: 0.0, steer: -1.0, shoes: 5, hz: 120, kShear: 0.005, zeta: 0.0, reverse: true, substeps: 1),
]

func namedSweep87*: array[9, Sweep87] =
  result[0] = Sweep87(geom: "G11", belt: 0.1, mu: 0.8, steer: -1.0, shoes: 20, hz: 240,
                      kShear: 0.025, zeta: 0.5, substeps: 1)
  result[1] = result[0]
  result[1].hz = 60
  result[2] = result[1]
  result[2].kShear = 0.005
  result[3] = result[0]
  result[3].geom = "G30"
  result[3].loam = true
  result[4] = result[0]
  result[4].belt = 8.0
  result[4].shoes = 80
  result[4].hz = 60
  for i in 0 ..< 4:
    result[5 + i] = result[i]
    result[5 + i].substeps = 2

func geom87*(name: string; mu = 0.8; k = 0.025; loam = false): RefGeom =
  case name
  of "G2": result = RefGeom(mass: 2000, L: 1.5, gauge: 1.2, width: 0.25)
  of "G11": result = RefGeom(mass: 11000, L: 2.67, gauge: 2.2, width: 0.38)
  of "G30": result = RefGeom(mass: 30000, L: 3.6, gauge: 2.4, width: 0.6)
  of "G40": result = RefGeom(mass: 40000, L: 4.0, gauge: 2.8, width: 0.7)
  else: raise newException(ValueError, "unknown geometry " & name)
  result.mu = mu
  result.K = k
  if loam:
    let soil = sandyLoamSoil[float64]()
    result.mu = tan(soil.phi)
    result.cohesion = soil.c

func fin87*(x: float): bool {.inline.} = classify(x) notin {fcNan, fcInf, fcNegInf}

proc baseWorld87*[T: SomeFloat](sleep = false; substeps = 1; gravity = true): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = if gravity: vec3(T(0), T(-9.81), T(0)) else: zeroVec3[T]()
  cfg.substeps = substeps
  cfg.enableSleeping = sleep
  initWorld[T](cfg, defaultSleepConfig[T]())

proc addCrawlerAt87*[T: SomeFloat](w: var PhysicsWorld[T]; g: RefGeom; position: Vec3[T];
    shoes = 20; loam = false): int32 =
  var soil = sandyLoamSoil[T]()
  if loam: soil.kShear = T(g.K)
  if shoes == 20:
    result = w.makeCrawler(position, T(g.mass), T(g.L), T(g.gauge), T(g.width), soil)
  else:
    # Reuse the makeCrawler definition and change only the shoe pitch.
    var tmp = baseWorld87[T]()
    discard tmp.makeCrawler(position, T(g.mass), T(g.L), T(g.gauge), T(g.width), soil)
    var v = tmp.trackedSystem.vehicles[0]
    let halfExt = vec3(T(0.5) * T(g.L) + T(0.15), T(0.35), T(0.5) * (T(g.gauge) + T(g.width)))
    var def = defaultBodyDef[T](boxShape(halfExt), btDynamic, pos = position, mass = T(g.mass))
    def.linDamping = T(0)
    def.angDamping = T(0)
    v.chassis = w.createBody(def)
    for s in 0 .. 1:
      v.tracks[s].pitch = T(g.L) / T(shoes)
    result = w.addTrackedVehicle(v)
  if loam:
    w.trackedSystem.vehicles[result].soil.kShear = T(g.K)
    w.trackedSystem.vehicles[result].soilParams.kShear = T(g.K)
  else:
    w.setTrackedFirmGround(result, T(g.mu), T(g.K))


proc addCrawler87*[T: SomeFloat](w: var PhysicsWorld[T]; g: RefGeom; shoes = 20; loam = false): int32 =
  w.addCrawlerAt87(g, vec3(T(0), crawlerRideHeight[T](), T(0)), shoes, loam)

proc addBox87*[T: SomeFloat](w: var PhysicsWorld[T]; half, pos: Vec3[T]; kind = btStatic;
                             mass = 1.0): BodyHandle =
  var def = defaultBodyDef[T](boxShape(half), kind, pos = pos, mass = T(mass))
  def.linDamping = T(0)
  def.angDamping = T(0)
  w.createBody(def)

proc rig87*[T: SomeFloat](g: RefGeom; shoes = 20; loam = false; legacy = false;
                          sleep = false; substeps = 1): Rig87[T] =
  result.w = baseWorld87[T](sleep, substeps)
  result.ground = result.w.addBox87(vec3(T(1000), T(1), T(1000)), vec3(T(0), T(-1), T(0)))
  result.vi = result.w.addCrawler87(g, shoes, loam)
  if legacy:
    result.w.setTrackedSoilResponse(result.vi, tsrLegacyDiscrete)

template veh87*(r: untyped): untyped = r.w.trackedSystem.vehicles[int(r.vi)]

proc drive87*[T: SomeFloat](w: var PhysicsWorld[T]; vi: int32; left, right: float; brake = 0.0) =
  w.setTrackedControls(vi, TrackedControls[T](speedLeft: T(left), speedRight: T(right),
    brakeLeft: T(brake), brakeRight: T(brake)))

func slowest87*(left, right: float): float =
  result = Inf
  if left != 0: result = min(result, abs(left))
  if right != 0: result = min(result, abs(right))
  if result == Inf: result = 0

func steady87*(g: RefGeom; left, right: float): float =
  let s = slowest87(left, right)
  if s <= 0: 20.0 else: max(20.0, 1.5 * g.L / s + 6.0)

func ledgerFloor87*[T: SomeFloat](): float =
  when T is float32: 1e-2 else: 1e-8

func ledgerGate87*[T: SomeFloat](l: TrackedLedger[T]): bool =
  let a = ledgerFloor87[T]()
  let rel = when T is float32: 1e-4 else: 1e-10
  let diss = when T is float32: 1e-4 else: 1e-6
  let residual = abs(float64(trackedLedgerResidual(l)))
  let flow = float64(trackedLedgerEnergyFlow(l))
  fin87(residual) and fin87(flow) and residual <= max(a, rel * flow) and
    float64(l.damperDissipation) >= -max(a, diss * flow) and
    float64(l.exitDissipation) >= -max(a, diss * flow)

func initAudit87*(): Audit87 = Audit87(finite: true, ledgerOk: true, fixed: true, bounded: true)

proc observe87*[T: SomeFloat](a: var Audit87; w: PhysicsWorld[T]; vi: int32; full = true) =
  let v = unsafeAddr w.trackedSystem.vehicles[int(vi)]
  inc a.observations
  let l = unsafeAddr v[].ledger
  let residual = abs(float64(trackedLedgerResidual(l[])))
  let flow = float64(trackedLedgerEnergyFlow(l[]))
  a.worstAbs = max(a.worstAbs, residual)
  a.worstRel = max(a.worstRel, trackedLedgerRelative(l[]))
  a.worstRatio = max(a.worstRatio, residual / max(ledgerFloor87[T](),
    (when T is float32: 1e-4 else: 1e-10) * flow))
  if not ledgerGate87[T](l[]): a.ledgerOk = false
  if not full: return
  let di = int(w.arena.denseIndex(v[].chassis))
  if di < 0:
    a.finite = false
    return
  let p = w.bodyPos(v[].chassis)
  let lv = w.arena.states[di].linVel
  let av = w.arena.states[di].angVel
  for x in [p.x, p.y, p.z, lv.x, lv.y, lv.z, av.x, av.y, av.z]:
    if not fin87(float(x)): a.finite = false
  for name, value in l[].fieldPairs:
    when typeof(value) is SomeFloat:
      if not fin87(float(value)): a.finite = false
  let lim = when T is float32: 0.99999 else: 0.999999999
  for s in 0 .. 1:
    let st = unsafeAddr v[].states[s]
    for x in [st[].omega, st[].angle, st[].fx, st[].fy, st[].mz, st[].yawDamperTorque,
              v[].yawControl.filters[s].lateral, v[].yawControl.filters[s].longitudinal]:
      if not fin87(float(x)): a.finite = false
    if v[].yawControl.soilResponseCode == 0'u8:
      if st[].ring.phase != T(0) or st[].ring.transitions != 0: a.fixed = false
    for k in 0 ..< st[].ring.n:
      let x = float(st[].ring.jx[k])
      let y = float(st[].ring.jy[k])
      if not fin87(x) or not fin87(y):
        a.finite = false
      else:
        let m = sqrt(x*x + y*y)
        let z = 1.0 - exp(-m / float(v[].soil.kShear))
        if z > lim + 1e-7: a.bounded = false
  for x in v[].yawControl.ledgerCorrection:
    if not fin87(x): a.finite = false

func good87*(a: Audit87): bool = a.finite and a.ledgerOk and a.fixed and a.bounded

proc relative87*[T: SomeFloat](w: PhysicsWorld[T]; vi: int32; ground = InvalidBodyHandle): tuple[yaw, speed: float, vel: Vec3[T]] =
  let ch = w.trackedSystem.vehicles[int(vi)].chassis
  var vel = w.bodyLinVel(ch)
  var yaw = w.bodyAngVel(ch).y
  if ground.isValid:
    let gp = w.bodyPos(ground)
    let ga = w.bodyAngVel(ground)
    vel = vel - (w.bodyLinVel(ground) + cross(ga, w.bodyPos(ch) - gp))
    yaw -= ga.y
  (yaw: float(yaw), speed: sqrt(float(vel.x)^2 + float(vel.z)^2), vel: vel)

proc add87*[T: SomeFloat](s: var Window87; w: PhysicsWorld[T]; vi: int32;
                          ground = InvalidBodyHandle) =
  let r = w.trackedState(vi)
  let v = unsafeAddr w.trackedSystem.vehicles[int(vi)]
  let y = w.relative87(vi, ground).yaw
  inc s.n
  let d = y - s.yaw
  s.yaw += d / float(s.n)
  s.m2 += d * (y - s.yaw)
  s.compaction += float(w.trackedCompactionYawMoment(vi))
  for side in 0 .. 1:
    let ys = float(v[].tracks[side].side) * abs(float(v[].tracks[side].roadWheels[0].z))
    let t = r.tracks[side]
    s.lateral += float(t.mzLateral)
    s.net += float(t.mz)
    s.couple += -ys * float(t.fx)
    s.fx[side] += float(t.fx)
    s.torque[side] += float(t.motorTorque)
    s.slip[side] += float(t.slip)
    s.mz[side] += float(t.mz)

func mean87*(s: Window87): Window87 =
  result = s
  if s.n == 0: return
  let n = float(s.n)
  result.lateral /= n
  result.net /= n
  result.compaction /= n
  result.couple /= n
  for side in 0 .. 1:
    result.fx[side] /= n
    result.torque[side] /= n
    result.slip[side] /= n
    result.mz[side] /= n

func sd87*(s: Window87): float =
  if s.n > 0: sqrt(max(0.0, s.m2 / float(s.n))) else: Inf

func cv87*(s: Window87): float =
  if abs(s.yaw) > 0: s.sd87 / abs(s.yaw) else: Inf

func steadyOk87*(s: Window87; allowNearZero = true): bool =
  if s.n == 0 or not fin87(s.yaw): return false
  if abs(s.yaw) < 0.005 and allowNearZero: return s.sd87 <= 0.001
  abs(s.yaw) > 0 and s.cv87 <= 0.02

func closure87*(mean: Window87): float =
  let num = abs(mean.net + mean.compaction)
  if abs(mean.couple) >= 1.0: return num / abs(mean.couple)
  let den = abs(mean.mz[0]) + abs(mean.mz[1])
  if den >= 1.0: return num / den
  if num <= 1e-3: 0.0 else: Inf

func wrap87*(a: float): float =
  result = a
  while result > PI: result -= 2 * PI
  while result < -PI: result += 2 * PI

func relErr87*(a, b: float): float =
  abs(a - b) / max(abs(b), 1e-300)

proc save87*[T: SomeFloat](w: PhysicsWorld[T]): seq[byte] =
  let s = w.saveWorldBytes()
  doAssert s.error == seOk, "save failed: " & $s.error
  s.data

proc momentum87*[T: SomeFloat](w: PhysicsWorld[T]; bodies: openArray[BodyHandle]): tuple[linear, angular: array[3, float]] =
  for b in bodies:
    let di = int(w.arena.denseIndex(b))
    let m = 1.0 / float(w.arena.states[di].invMass)
    let p = w.bodyPos(b)
    let v = w.bodyLinVel(b)
    let px = m * float(v.x)
    let py = m * float(v.y)
    let pz = m * float(v.z)
    let rot = w.bodyRot(b)
    let wb = rotate(conj(rot), w.bodyAngVel(b))
    let ii = w.arena.sims[di].invInertiaBody
    let lb = vec3(T(float(wb.x) / float(ii.x)), T(float(wb.y) / float(ii.y)), T(float(wb.z) / float(ii.z)))
    let lw = rotate(rot, lb)
    result.linear[0] += px
    result.linear[1] += py
    result.linear[2] += pz
    result.angular[0] += float(p.y) * pz - float(p.z) * py + float(lw.x)
    result.angular[1] += float(p.z) * px - float(p.x) * pz + float(lw.y)
    result.angular[2] += float(p.x) * py - float(p.y) * px + float(lw.z)

func norm87*(a: array[3, float]): float = sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2])
func diff87*(a, b: array[3, float]): float =
  norm87([a[0]-b[0], a[1]-b[1], a[2]-b[2]])

