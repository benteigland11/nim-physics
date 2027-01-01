## Slice 86 proof-of-viability scene: a 20 t crawler excavator with three hydraulic cylinders.
## 90 s at 240 Hz x 4 substeps through PhysicsWorld.step / stepParallel.
## The 2 t payload rests in the bucket from the start; the machine raises the boom, curls,
## turns on its tracks, dumps and returns. At 60 s a 4 t box is released 0.5 m above the
## bucket floor while the valves are closed, then dumped before the machine returns.
## Compile: nim c -r --path:src --path:. examples/hydraulic_excavator.nim
## Optional arguments: [seconds=90] [both|f64|f32] [all|single]
import std/[math, strformat, strutils, times, os]
import nim_physics
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

const
  HHz* = 240
  HSeconds* = 90
  HInitial = [0.05, -0.15, -0.10]
  HMass = [1800.0, 900.0, 600.0]
  HArea = [0.018, 0.010, 0.0035]
  HMountA = [-0.15, -0.95]
  HMountB = [0.90, -0.12]
  # Bucket plates in the bucket frame: centre xyz, half extents xyz.
  HPlates = [
    [0.70, -0.05, 0.0, 0.70, 0.05, 0.65],
    [0.05, 0.35, 0.0, 0.05, 0.35, 0.65],
    [0.70, 0.22, -0.62, 0.70, 0.22, 0.04],
    [0.70, 0.22, 0.62, 0.70, 0.22, 0.04],
    [1.36, 0.04, 0.0, 0.04, 0.04, 0.65]]
  HPlateMass = [200.0, 100.0, 120.0, 120.0, 60.0]

type
  HPhase = object
    start, stop: float
    a, b: array[3, float]
    active: bool

  HFrame[T] = object
    b: BodyHandle
    off: Vec3[T]
    q: Quat[T]

  HMachine[T] = object
    w: PhysicsWorld[T]
    chassis: BodyHandle
    f: array[4, HFrame[T]]       # house, boom, arm, bucket
    cyl: array[3, HydraulicHandle]
    payload: array[2, BodyHandle]
    pins: array[3, Vec3[T]]

  HydraulicExcavatorReport* = object
    hash*: uint64
    wallS*: float
    nonfinite*: int
    minP*, maxP*: float
    fluidLedger*, pump*, throttle*, mechanical*, numericalLoss*, numericalGain*: float
    floorLoss*, storageChange*: float
    holdDrift*: float
    balance*: array[3, float]
    penetration*, hingeGap*, strokePen*: float
    maxYaw*, finalYaw*, maxPitch*: float
    lift*, curl*: float
    reliefBefore*, reliefAfter*, reliefTotal*: float
    stepAllocs*: int
    timing*: BenchStats
    errors*: seq[string]

func phase(start, stop: float; a: array[3, float]; b: array[3, float]; active = true): HPhase =
  HPhase(start: start, stop: stop, a: a, b: b, active: active)

func schedule(): seq[HPhase] =
  const
    p0 = HInitial
    raised = [0.28, -0.15, -0.10]
    carry = [0.28, -0.08, 0.20]
    carry2 = [0.22, -0.22, 0.05]
    dump = [0.12, -0.30, -1.30]
    receive = [0.25, -0.12, 0.02]
  @[
    phase(0, 1, p0, p0, false),
    phase(1, 3.5, p0, raised),
    phase(3.5, 5.5, raised, carry),
    phase(5.5, 20, carry, carry, false),
    phase(20, 23, carry, carry2),
    phase(23, 38, carry2, carry2, false),
    phase(38, 42, carry2, dump),
    phase(42, 45, dump, dump, false),
    phase(45, 50, dump, receive),
    phase(50, 72, receive, receive, false),
    phase(72, 76, receive, dump),
    phase(76, 79, dump, dump, false),
    phase(79, 84, dump, p0),
    phase(84, 90, p0, p0, false)]

func hv[T](x, y: float; z = 0.0): Vec3[T] {.inline.} = vec3(T(x), T(y), T(z))
func hz[T](a: float): Quat[T] {.inline.} = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(a))
func hfin(x: float): bool {.inline.} = classify(x) notin {fcNan, fcInf}
func to64[T](a: Vec3[T]): Vec3[float64] {.inline.} = vec3(float64(a.x), float64(a.y), float64(a.z))

proc frame[T](w: PhysicsWorld[T]; b: BodyHandle; pos: Vec3[T]; rot: Quat[T]): HFrame[T] =
  let inv = conj(w.bodyRot(b))
  HFrame[T](b: b, off: rotate(inv, pos - w.bodyPos(b)), q: inv * rot)

func local[T](f: HFrame[T]; p: Vec3[T]): Vec3[T] {.inline.} = f.off + rotate(f.q, p)

proc worldRot[T](w: PhysicsWorld[T]; f: HFrame[T]): Quat[T] =
  w.bodyRot(f.b) * f.q

proc worldPoint[T](w: PhysicsWorld[T]; f: HFrame[T]; p: Vec3[T]): Vec3[T] =
  w.bodyPos(f.b) + rotate(w.bodyRot(f.b), f.local(p))

proc inFrame[T](w: PhysicsWorld[T]; f: HFrame[T]; p: Vec3[T]): Vec3[T] =
  rotate(conj(w.worldRot(f)), p - w.worldPoint(f, zeroVec3[T]()))

proc relativeAngle[T](w: PhysicsWorld[T]; a, b: HFrame[T]): float =
  let x = rotate(conj(w.worldRot(a)), rotate(w.worldRot(b), hv[T](1, 0)))
  arctan2(float(x.y), float(x.x))

func payloadHalf(k: int): float =
  if k == 0: 0.22 else: 0.25
func payloadMass(k: int): float =
  if k == 0: 2000.0 else: 4000.0

proc insideBucket[T](m: HMachine[T]; k: int): bool =
  let p = m.w.inFrame(m.f[3], m.w.bodyPos(m.payload[k]))
  float(p.x) > -0.1 and float(p.x) < 1.5 and float(p.y) > -0.15 and
    float(p.y) < 1.5 and abs(float(p.z)) < 0.75

proc moments[T](m: HMachine[T]; k: int): tuple[gravity, lever, expected, actual, force: float] =
  ## Free-body balance of every link and payload beyond joint k. Hinge reactions pass
  ## through the pin; downstream cylinders are internal to this free body.
  let w = unsafeAddr m.w
  let pivot = to64(w[].worldPoint(m.f[k + 1], zeroVec3[T]()))
  let axis = to64(rotate(w[].worldRot(m.f[k]), hv[T](0, 0, 1)))
  var torque = 0.0
  for j in k .. 2:
    let c = to64(w[].bodyPos(m.f[j + 1].b)) - pivot
    torque += dot(cross(c, vec3(0.0, -HMass[j] * 9.81, 0.0)), axis)
  for j in 0 .. 1:
    if m.insideBucket(j):
      let c = to64(w[].bodyPos(m.payload[j])) - pivot
      torque += dot(cross(c, vec3(0.0, -payloadMass(j) * 9.81, 0.0)), axis)
  let d = w[].hydraulicDef(m.cyl[k])
  let a = to64(w[].bodyPos(d.bodyA) + rotate(w[].bodyRot(d.bodyA), d.anchorA))
  let b = to64(w[].bodyPos(d.bodyB) + rotate(w[].bodyRot(d.bodyB), d.anchorB))
  let n = normalize(b - a)
  let lever = dot(cross(b - pivot, n), axis)
  let st = w[].hydraulicState(m.cyl[k])
  let actual = float(st.pressureA) * float(d.boreArea) - float(st.pressureB) * float(d.rodSideArea)
  (torque, lever, -torque / lever, actual, float(st.force))

proc buildMachine[T](): HMachine[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = hv[T](0, -9.81)
  cfg.substeps = 4
  # The coupled three-link chain needs converged rigid-hinge iterations; 8 iterations
  # let the loaded hinges separate and the closed cylinders drift.
  cfg.velocityIterations = 32
  cfg.enableSleeping = false
  result.w = initWorld[T](cfg)
  discard result.w.createBoxBody(hv[T](30, 1, 30), hv[T](0, -1), T(0), btStatic,
    collisionLayer = 1'u32, collisionMask = 8'u32)
  let hc = float(crawlerRideHeight[T]())
  let vi = result.w.makeCrawler(hv[T](0, hc), T(20000), T(4.8), T(3.0), T(0.7), sandyLoamSoil[T]())
  result.w.setTrackedFirmGround(vi, T(0.8))
  result.chassis = result.w.trackedSystem.vehicles[int(vi)].chassis
  discard result.w.setBodyCollisionFilter(result.chassis, 2'u32, 0'u32)

  let base = hv[T](0, hc)
  let house = result.w.createBoxBody(hv[T](1.1, 0.45, 1.1), hv[T](-1.7, hc + 0.85), T(6000),
    btDynamic, collisionLayer = 2'u32, collisionMask = 0'u32)
  result.f[0] = result.w.frame(house, base, identityQuat[T]())
  discard result.w.addJoint(weldJointDef(result.chassis, house, zeroVec3[T](),
    result.f[0].local(zeroVec3[T]()), hertz = T(0)))

  var pivot = base + hv[T](0.7, 1.45)
  var pivots: array[3, Vec3[T]]
  for k in 0 .. 2:
    pivots[k] = pivot
    let rot = hz[T](HInitial[k])
    if k < 2:
      let len = if k == 0: 2.8 else: 1.8
      let center = pivot + rotate(rot, hv[T](0.5 * len, 0))
      let b = result.w.createBoxBody(hv[T](0.5 * len, 0.14, 0.18), center, T(HMass[k]),
        btDynamic, rot, collisionLayer = 2'u32, collisionMask = 0'u32)
      result.f[k + 1] = result.w.frame(b, pivot, rot)
    else:
      var children: seq[CompoundChildInput[T]]
      for j in 0 ..< HPlates.len:
        let p = HPlates[j]
        children.add compoundChildInput(boxShape(hv[T](p[3], p[4], p[5])),
          localXf = transform(identityQuat[T](), hv[T](p[0], p[1], p[2])), mass = T(HPlateMass[j]))
      let built = buildCompoundShape(children, recenterToCom = true)
      let b = result.w.createCompoundBody(built, btDynamic, authoringPos = pivot, authoringRot = rot,
        friction = T(0.7))
      discard result.w.setBodyCollisionFilter(b, 4'u32, 8'u32)
      result.f[k + 1] = result.w.frame(b, pivot, rot)
    let a = result.f[k]
    let b = result.f[k + 1]
    let pinA = result.w.inFrame(a, pivot)
    result.pins[k] = pinA
    discard result.w.addJoint(hingeJointDef(a.b, b.b, a.local(pinA), b.local(zeroVec3[T]()),
      rotate(a.q, hv[T](0, 0, 1)), rotate(b.q, hv[T](0, 0, 1)), hertz = T(0)))
    if k < 2:
      pivot = pivot + rotate(rot, hv[T](if k == 0: 2.8 else: 1.8, 0))

  let payloadPos = result.w.worldPoint(result.f[3], hv[T](0.68, payloadHalf(0)))
  result.payload[0] = result.w.createBoxBody(hv[T](payloadHalf(0), payloadHalf(0), payloadHalf(0)),
    payloadPos, T(2000), btDynamic, hz[T](HInitial[2]), friction = T(0.7),
    collisionLayer = 8'u32, collisionMask = 5'u32)
  # Pre-create the second payload on the ground behind the machine, so releasing it at
  # 60 s does not change body capacity after warm-up.
  result.payload[1] = result.w.createBoxBody(hv[T](payloadHalf(1), payloadHalf(1), payloadHalf(1)),
    hv[T](-18, payloadHalf(1), -18), T(4000), btDynamic, friction = T(0.7),
    collisionLayer = 8'u32, collisionMask = 5'u32)

  var supply = defaultSupply[T](T(30e6))
  supply.tankPressure = T(0.3e6)
  supply.reliefCrack = T(32e6)
  supply.reliefFull = T(34e6)
  supply.reliefArea = T(1e-4)
  for k in 0 .. 2:
    let a = result.f[k]
    let b = result.f[k + 1]
    let pa = pivots[k] + rotate(result.w.worldRot(a), hv[T](HMountA[0], HMountA[1]))
    let pb = pivots[k] + rotate(result.w.worldRot(b), hv[T](HMountB[0], HMountB[1]))
    let aa = HArea[k]
    var d = HydraulicCylinderDef[T](bodyA: a.b, bodyB: b.b,
      anchorA: a.local(result.w.inFrame(a, pa)), anchorB: b.local(result.w.inFrame(b, pb)),
      boreArea: T(aa), rodSideArea: T(0.55 * aa), closedLength: T(0.25), stroke: T(1.90),
      deadVolumeA: T(5e-4), deadVolumeB: T(5e-4), bulkModulus: T(1.2e9),
      viscousFriction: T(15000), theta: T(0.6))
    let valve = defaultValve[T](T(aa * 0.0045))
    result.cyl[k] = result.w.addHydraulicCylinder(d, valve, supply)
    # Initialize each cylinder at the pressure that balances its static moment.
    let balance = result.moments(k)
    let force = balance.expected
    if force >= 0:
      d.initialPressureB = supply.tankPressure
      d.initialPressureA = T((force + 0.3e6 * 0.55 * aa) / aa)
    else:
      d.initialPressureA = supply.tankPressure
      d.initialPressureB = T((0.3e6 * aa - force) / (0.55 * aa))
    discard result.w.removeHydraulicCylinder(result.cyl[k])
    result.cyl[k] = result.w.addHydraulicCylinder(d, valve, supply)

proc boxOverlap(ca: Vec3[float64]; aa: array[3, Vec3[float64]]; ha: array[3, float];
                cb: Vec3[float64]; ab: array[3, Vec3[float64]]; hb: array[3, float]): float =
  ## Separating-axis overlap of two oriented boxes; zero when separated.
  result = Inf
  template testAxis(v: Vec3[float64]) =
    let l = length(v)
    if l > 1e-8:
      let n = v / l
      var depth = -abs(dot(cb - ca, n))
      for i in 0 .. 2:
        depth += ha[i] * abs(dot(aa[i], n)) + hb[i] * abs(dot(ab[i], n))
      if depth <= 0: return 0.0
      result = min(result, depth)
  for i in 0 .. 2:
    testAxis(aa[i])
    testAxis(ab[i])
    for j in 0 .. 2:
      testAxis(cross(aa[i], ab[j]))

proc axesOf[T](q: Quat[T]): array[3, Vec3[float64]] =
  [to64(rotate(q, hv[T](1, 0))), to64(rotate(q, hv[T](0, 1))), to64(rotate(q, hv[T](0, 0, 1)))]

func targetRelative(p: array[3, float]; k: int): float =
  if k == 0: p[0] else: p[k] - p[k - 1]

proc runHydraulicExcavator*[T: SomeFloat](workers: int; seconds = HSeconds): HydraulicExcavatorReport =
  var m = buildMachine[T]()
  let phases = schedule()
  var pi = 0
  var pool: ForkJoinPool
  if workers > 0: pool = initForkJoinPool(workers)
  let steps = min(seconds, HSeconds) * HHz
  let dt = T(1) / T(HHz)
  var initialStorage = 0.0
  for k in 0 .. 2:
    initialStorage += float(m.w.hydraulicLedger(m.cyl[k]).fluidStorage)
  result.minP = Inf
  var samples = newSeq[float64](steps)
  let startPayload = m.w.inFrame(m.f[0], m.w.bodyPos(m.payload[0]))
  let startCurl = m.w.relativeAngle(m.f[2], m.f[3])
  var holdTip: Vec3[T]
  var holdExtension = 0.0
  var carried = false
  let started = epochTime()

  for i in 0 ..< steps:
    let t = float(i) / float(HHz)
    while pi + 1 < phases.len and t >= phases[pi].stop: inc pi
    let ph = phases[pi]
    let x = clamp((t - ph.start) / (ph.stop - ph.start), 0.0, 1.0)
    let blend = x * x * (3.0 - 2.0 * x)
    let blendRate = 6.0 * x * (1.0 - x) / (ph.stop - ph.start)
    for k in 0 .. 2:
      var u = 0.0
      if ph.active:
        let ta = targetRelative(ph.a, k)
        let tb = targetRelative(ph.b, k)
        let target = ta + (tb - ta) * blend
        let targetRate = (tb - ta) * blendRate
        let angle = m.w.relativeAngle(m.f[k], m.f[k + 1])
        let axis = rotate(m.w.worldRot(m.f[k]), hv[T](0, 0, 1))
        let rate = float(dot(m.w.bodyAngVel(m.f[k + 1].b) - m.w.bodyAngVel(m.f[k].b), axis))
        let bal = m.moments(k)
        let desired = targetRate + 4.0 * (target - angle) - 0.3 * (rate - targetRate)
        let speed = bal.lever * desired
        let st = m.w.hydraulicState(m.cyl[k])
        let d = m.w.hydraulicDef(m.cyl[k])
        let va = float(d.boreArea) * 0.0045
        if speed >= 0:
          let q1 = 0.67 * sqrt(2.0 * max(30e6 - float(st.pressureA), 2e6) / 850.0)
          u = speed * float(d.boreArea) / (q1 * va)
        else:
          let q1 = 0.67 * sqrt(2.0 * max(float(st.pressureA) - 0.3e6, 2e6) / 850.0)
          u = speed * float(d.boreArea) / (q1 * va)
        u = clamp(u, -1.0, 1.0)
      discard m.w.setValveCommand(m.cyl[k], T(u))

    var c = TrackedControls[T](brakeLeft: T(1), brakeRight: T(1))
    if t >= 16 and t < 20:
      c = TrackedControls[T](speedLeft: T(-0.6), speedRight: T(0.6))
    elif t >= 34 and t < 38:
      c = TrackedControls[T](speedLeft: T(0.6), speedRight: T(-0.6))
    m.w.setTrackedControls(0, c)

    if i == 60 * HHz:
      for k in 0 .. 2:
        discard m.w.setValveCommand(m.cyl[k], T(0))
        result.reliefBefore += float(m.w.hydraulicLedger(m.cyl[k]).reliefFlowVolume)
      let bucketCenter = m.w.worldPoint(m.f[3], hv[T](0.68, 0))
      # Vertical clearance from the floor directly below the box's lowest corner.
      let h = payloadHalf(1)
      let p = bucketCenter + hv[T](0, 0.5 + h)
      discard m.w.setBodyPos(m.payload[1], p)
      discard m.w.setBodyRot(m.payload[1], identityQuat[T]())
      discard m.w.setBodyLinVel(m.payload[1], zeroVec3[T]())
      discard m.w.setBodyAngVel(m.payload[1], zeroVec3[T]())

    when defined(nimAllocStats):
      let sb = getAllocStats()
    let before = epochTime()
    if workers > 0: m.w.stepParallel(dt, pool) else: m.w.step(dt)
    samples[i] = (epochTime() - before) * 1000.0
    when defined(nimAllocStats):
      if i >= HHz:
        result.stepAllocs += int(parseAllocStatsText($(getAllocStats() - sb)).allocs)

    let now = float(i + 1) / float(HHz)
    let frameNo = i + 1
    for k in 0 .. 2:
      let st = m.w.hydraulicState(m.cyl[k])
      let d = m.w.hydraulicDef(m.cyl[k])
      let pa = float(st.pressureA)
      let pb = float(st.pressureB)
      if not (hfin(pa) and hfin(pb) and hfin(float(st.extension)) and hfin(float(st.force))):
        inc result.nonfinite
      else:
        result.minP = min(result.minP, min(pa, pb))
        result.maxP = max(result.maxP, max(pa, pb))
        result.strokePen = max(result.strokePen, max(-float(st.extension), float(st.extension) - float(d.stroke)))
      let pinA = m.w.worldPoint(m.f[k], m.pins[k])
      let pinB = m.w.worldPoint(m.f[k + 1], zeroVec3[T]())
      result.hingeGap = max(result.hingeGap, float(length(pinB - pinA)))

    for k in 0 .. 3:
      let p = m.w.bodyPos(m.f[k].b)
      if not isFinite(p) or not isFinite(m.w.bodyRot(m.f[k].b)): inc result.nonfinite

    let bucketRot = m.w.worldRot(m.f[3])
    let bucketAxes = axesOf(bucketRot)
    for j in 0 .. 1:
      let b = m.payload[j]
      let p = m.w.bodyPos(b)
      if not isFinite(p) or not isFinite(m.w.bodyRot(b)):
        inc result.nonfinite
        continue
      let ax = axesOf(m.w.bodyRot(b))
      let h = payloadHalf(j)
      let vertical = h * (abs(ax[0].y) + abs(ax[1].y) + abs(ax[2].y))
      result.penetration = max(result.penetration, vertical - float(p.y))
      for plate in HPlates:
        let c = m.w.worldPoint(m.f[3], hv[T](plate[0], plate[1], plate[2]))
        result.penetration = max(result.penetration,
          boxOverlap(to64(p), ax, [h, h, h], to64(c), bucketAxes, [plate[3], plate[4], plate[5]]))

    let track = m.w.trackedState(0)
    if not (hfin(float(track.yaw)) and hfin(float(track.pitch))): inc result.nonfinite
    result.maxYaw = max(result.maxYaw, abs(float(track.yaw)))
    result.finalYaw = float(track.yaw)
    result.maxPitch = max(result.maxPitch, abs(float(track.pitch)))

    if i < 38 * HHz: result.lift = max(result.lift, float(m.w.inFrame(m.f[0], m.w.bodyPos(m.payload[0])).y - startPayload.y))
    result.curl = max(result.curl, m.w.relativeAngle(m.f[2], m.f[3]) - startCurl)

    let boomTip = m.w.inFrame(m.f[0], m.w.worldPoint(m.f[2], zeroVec3[T]()))
    if frameNo == int(5.8 * float(HHz)):
      holdTip = boomTip
      holdExtension = float(m.w.hydraulicState(m.cyl[0]).extension)
    elif frameNo > int(5.8 * float(HHz)) and frameNo <= int(15.8 * float(HHz)):
      result.holdDrift = max(result.holdDrift, float(length(boomTip - holdTip)))
      result.holdDrift = max(result.holdDrift,
        abs(float(m.w.hydraulicState(m.cyl[0]).extension) - holdExtension))

    var pose = -1
    if frameNo == int(15.8 * float(HHz)): pose = 0
    elif frameNo == int(33.5 * float(HHz)): pose = 1
    elif frameNo == int(57.5 * float(HHz)): pose = 2
    if pose >= 0:
      for k in 0 .. 2:
        let b = m.moments(k)
        let err = abs(b.actual - b.expected) / max(abs(b.expected), 1.0)
        result.balance[pose] = max(result.balance[pose], err)
        when defined(hydraulicTrace):
          echo &"  balance pose={pose + 1} cylinder={k}: expected={b.expected / 1000:.3f} kN actual={b.actual / 1000:.3f} kN force={b.force / 1000:.3f} kN err={err * 100:.3f}%"

    if frameNo == 20 * HHz or frameNo == 38 * HHz:
      if m.insideBucket(0):
        if frameNo == 20 * HHz: carried = true
      else:
        result.errors.add &"2 t payload not retained in bucket at {now:.1f} s"
    if frameNo == 45 * HHz:
      let dumped = not m.insideBucket(0) and float(m.w.bodyPos(m.payload[0]).y) < 1.0
      if not dumped: result.errors.add "2 t payload was not dumped to the ground"
    if frameNo == 71 * HHz:
      let heavyCarried = m.insideBucket(1)
      if not heavyCarried: result.errors.add "4 t payload not retained in bucket after impact"
      for k in 0 .. 2:
        result.reliefAfter += float(m.w.hydraulicLedger(m.cyl[k]).reliefFlowVolume)
    if frameNo == 79 * HHz:
      let heavyDumped = not m.insideBucket(1) and float(m.w.bodyPos(m.payload[1]).y) < 1.0
      if not heavyDumped: result.errors.add "4 t payload was not dumped to the ground"

    when defined(hydraulicTrace):
      if frameNo mod HHz == 0:
        var line = &"trace t={now:.0f} yaw={float(track.yaw):.3f} pitch={float(track.pitch):.3f}"
        for k in 0 .. 2:
          let st = m.w.hydraulicState(m.cyl[k])
          line.add &" | {k}: a={m.w.relativeAngle(m.f[k], m.f[k + 1]):.3f} s={float(st.extension):.3f} pA={float(st.pressureA) / 1e6:.2f} pB={float(st.pressureB) / 1e6:.2f} u={float(st.command):.2f}"
        let p0 = m.w.inFrame(m.f[3], m.w.bodyPos(m.payload[0]))
        line.add &" | payload=({float(p0.x):.2f},{float(p0.y):.2f},{float(p0.z):.2f}) y={float(m.w.bodyPos(m.payload[0]).y):.2f}"
        let heavy = m.w.inFrame(m.f[3], m.w.bodyPos(m.payload[1]))
        if now >= 60 and now <= 80:
          line.add &" | heavy=({float(heavy.x):.2f},{float(heavy.y):.2f},{float(heavy.z):.2f})"
        var reliefNow = 0.0
        for k in 0 .. 2: reliefNow += float(m.w.hydraulicLedger(m.cyl[k]).reliefFlowVolume)
        line.add &" reliefL={reliefNow * 1000:.4f}"
        for k in 0 .. 2:
          let gap = m.w.inFrame(m.f[k], m.w.worldPoint(m.f[k + 1], zeroVec3[T]())) - m.pins[k]
          line.add &" gap{k}=({float(gap.x)*1000:.2f},{float(gap.y)*1000:.2f},{float(gap.z)*1000:.2f})"
        echo line

    if frameNo == HSeconds * HHz:
      for k in 0 .. 2:
        let err = abs(m.w.relativeAngle(m.f[k], m.f[k + 1]) - targetRelative(HInitial, k))
        if err > 0.08: result.errors.add &"link {k} did not return: angle error {err:.4f} rad"

  result.wallS = epochTime() - started
  if workers > 0: pool.shutdown()
  var storage = 0.0
  var throttle = 0.0
  for k in 0 .. 2:
    let l = m.w.hydraulicLedger(m.cyl[k])
    result.pump += float(l.pumpWork)
    throttle += float(l.throttleLoss)
    result.mechanical += float(l.mechanicalWork)
    result.numericalLoss += float(l.numericalLoss)
    result.numericalGain += float(l.numericalGain)
    result.floorLoss += float(l.floorLoss)
    storage += float(l.fluidStorage)
    result.reliefTotal += float(l.reliefFlowVolume)
    result.fluidLedger += float(l.pumpWork) - float(l.throttleLoss) - float(l.mechanicalWork) -
      float(l.compression) - float(l.floorLoss)
  result.throttle = throttle
  result.storageChange = storage - initialStorage
  result.fluidLedger = abs(result.fluidLedger - result.storageChange) / max(abs(result.pump), 1.0)
  result.timing = computeBenchStats(samples)
  result.hash = m.w.worldStateHash()
  when not defined(nimAllocStats):
    result.stepAllocs = -1

  template require(c: bool; msg: string) =
    if not c: result.errors.add msg
  require(result.nonfinite == 0, &"non-finite samples: {result.nonfinite}")
  require(result.minP >= 0 and result.maxP <= 34e6 * 1.05,
    &"pressure outside [0, 35.7] MPa: {result.minP / 1e6:.3f} .. {result.maxP / 1e6:.3f}")
  require(result.fluidLedger <= 2e-3 and hfin(result.fluidLedger), &"fluid ledger {result.fluidLedger}")
  require(result.penetration <= 0.01, &"payload penetration {result.penetration * 100:.3f} cm")
  require(result.strokePen <= 0.001, &"stroke penetration {result.strokePen}")
  require(result.hingeGap <= 0.01, &"hinge separation {result.hingeGap}")
  require(result.maxPitch < 0.20, &"crawler pitch {result.maxPitch} rad")
  if seconds >= 20:
    require(result.holdDrift <= 0.005, &"boom hold drift {result.holdDrift * 1000:.3f} mm")
    require(carried, "2 t payload was not carried")
    require(result.lift > 0.25, &"payload lift only {result.lift:.3f} m")
    require(result.curl > 0.15, &"bucket curl only {result.curl:.3f} rad")
    require(result.maxYaw > 0.05, &"tracks did not turn the machine: yaw {result.maxYaw:.4f}")
  for pose in 0 .. 2:
    let at = [20, 34, 58][pose]
    if seconds >= at:
      require(result.balance[pose] <= 0.02, &"static moment balance pose {pose + 1}: {result.balance[pose] * 100:.3f}%")
  if seconds >= 72:
    require(result.reliefAfter > result.reliefBefore, "4 t drop did not trip the relief valve")
  when defined(nimAllocStats):
    require(result.stepAllocs == 0, &"allocations inside step(): {result.stepAllocs}")

proc printReport[T](r: HydraulicExcavatorReport; workers, seconds: int) =
  let mode = if workers == 0: "serial" else: $workers & " workers"
  echo &"[{$T} {mode}] {seconds} s, {seconds * HHz} frames, wall={r.wallS:.2f} s, median step={r.timing.medianMs:.4f} ms, p95={r.timing.p95Ms:.4f} ms"
  echo &"  nonfinite={r.nonfinite} pressure={r.minP / 1e6:.4f}..{r.maxP / 1e6:.4f} MPa penetration={r.penetration * 100:.4f} cm hinge={r.hingeGap * 1000:.4f} mm strokePen={r.strokePen * 1000:.4f} mm"
  echo &"  pump={r.pump / 1000:.3f} kJ throttle={r.throttle / 1000:.3f} kJ rod={r.mechanical / 1000:.3f} kJ dStorage={r.storageChange / 1000:.3f} kJ numericalLoss={r.numericalLoss / 1000:.3f} kJ numericalGain={r.numericalGain / 1000:.3f} kJ fluid residual={r.fluidLedger:.3e}"
  echo &"  holdDrift={r.holdDrift * 1000:.4f} mm balance={r.balance[0] * 100:.3f}%, {r.balance[1] * 100:.3f}%, {r.balance[2] * 100:.3f}% lift={r.lift:.3f} m curl={r.curl:.3f} rad maxYaw={r.maxYaw:.4f} finalYaw={r.finalYaw:.4f} maxPitch={r.maxPitch:.4f}"
  echo &"  relief before drop={r.reliefBefore * 1000:.4f} L, at 71 s={r.reliefAfter * 1000:.4f} L, total={r.reliefTotal * 1000:.4f} L allocations={r.stepAllocs} hash={r.hash:016x}"
  for e in r.errors: echo "  FAIL: ", e

proc hydraulicExcavatorScene*[T: SomeFloat](seconds = HSeconds; repeatRun = true): bool =
  let serial = runHydraulicExcavator[T](0, seconds)
  printReport[T](serial, 0, seconds)
  let parallel = runHydraulicExcavator[T](4, seconds)
  printReport[T](parallel, 4, seconds)
  result = serial.errors.len == 0 and parallel.errors.len == 0
  if serial.hash != parallel.hash:
    echo "FAIL: serial and 4-worker hashes differ"
    result = false
  if repeatRun:
    let again = runHydraulicExcavator[T](0, seconds)
    echo &"[{$T}] repeated serial hash={again.hash:016x}"
    if again.hash != serial.hash or again.errors.len != 0:
      echo "FAIL: repeated run differs or failed"
      result = false
  echo (if result: "PASS" else: "FAIL")

when isMainModule:
  var seconds = HSeconds
  var precision = "both"
  var mode = "all"
  if paramCount() >= 1: seconds = parseInt(paramStr(1))
  if paramCount() >= 2: precision = paramStr(2)
  if paramCount() >= 3: mode = paramStr(3)
  doAssert seconds >= 1 and seconds <= HSeconds
  doAssert precision in ["both", "f64", "f32"]
  var ok = true
  template runPrecision(T: typedesc) =
    if mode == "single":
      let r = runHydraulicExcavator[T](0, seconds)
      printReport[T](r, 0, seconds)
      ok = ok and r.errors.len == 0
    else:
      let good = hydraulicExcavatorScene[T](seconds, repeatRun = true)
      ok = ok and good
  if precision in ["both", "f64"]: runPrecision(float64)
  if precision in ["both", "f32"]: runPrecision(float32)
  if not ok: quit(1)
