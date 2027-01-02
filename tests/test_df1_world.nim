## DF-1 world gates G8-G15 (vault note 368).
import std/[unittest, math, strutils, strformat, monotimes, times]
import nim_physics
import ./df1_scene
from cg/universal_curve_validation_nim/src/curve_validation_lib import estimateConvergenceOrder
from cg/universal_bench_stats_nim/src/bench_stats_lib import countAllocs

const
  Ft = 0.3048
  LegacyG = 32.174 * 0.3048

type V3 = array[3, float64]

template label(F: typedesc): string =
  when F is float64: "f64" else: "f32"

template pick(F: typedesc; a, b: float64): float64 =
  when F is float64: a else: b

template raises(E: typedesc; body: untyped): bool =
  block:
    var raised = false
    try:
      discard body
    except E:
      raised = true
    raised

template raisesVoid(E: typedesc; body: untyped): bool =
  block:
    var raised = false
    try:
      body
    except E:
      raised = true
    raised

proc aircraft[T: SomeFloat](): AircraftSet[T] =
  result = loadAircraftSet[T]("f16-reduced")
  result.xcg = T(0.30)

proc world[T: SomeFloat](substeps = 4; legacy = true; gravity = -1.0;
    sleeping = false): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.substeps = substeps
  cfg.enableSleeping = sleeping
  let g = if gravity >= 0: gravity elif legacy: LegacyG else: 9.80665
  cfg.gravity = if g == 0: zeroVec3[T]() else: vec3(T(0), T(-g), T(0))
  result = initWorld[T](cfg)
  if sleeping: result.sleepCfg.timeBeforeSleep = T(0.25)

proc idx[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): int =
  int(w.arena.denseIndex(h))

proc addTrim[T: SomeFloat](w: var PhysicsWorld[T]; s: AircraftSet[T];
    speed = 600.0 * Ft; altitude = 15000.0 * Ft; z = 0.0;
    legacy = true): AircraftId =
  if legacy and not w.worldHasFlight():
    w.setFlightEnvironment(FlightEnvironment[T](atmosphere: AtmosphereConfig[T](mode: amLegacyF16)))
  let tr = trimLevel(s, T(speed), T(altitude), w.flightEnvironment().atmosphere,
    if w.cfg.gravity.y == T(0): T(9.80665) else: -w.cfg.gravity.y)
  doAssert tr.status == trsOk, "trim failed: " & $tr.status
  w.addAircraft(s, initFromTrim(s, tr, vec3(T(0), T(altitude), T(z)), T(0),
    w.flightEnvironment().wind))

proc addGround[T: SomeFloat](w: var PhysicsWorld[T]) =
  discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(100), T(1), T(100))),
    btStatic, pos = vec3(T(0), T(-1), T(0)), mass = T(0)))

func arr[T: SomeFloat](v: Vec3[T]): V3 =
  [float64(v.x), float64(v.y), float64(v.z)]

func dist[T: SomeFloat](a, b: Vec3[T]): float64 =
  let x = float64(a.x) - float64(b.x)
  let y = float64(a.y) - float64(b.y)
  let z = float64(a.z) - float64(b.z)
  sqrt(x*x + y*y + z*z)

proc discreteOk[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): bool =
  let c = w.flightEnergyClosure(id)
  let l = w.flightEnergyLedger(id)
  abs(c.discreteResidualJ) <= pick(T, 1e-10, 1e-5) * l.discreteAbsJ + pick(T, 1.0, 20000.0)

func matVec(m: array[3, V3]; v: V3): V3 =
  for i in 0 .. 2:
    for j in 0 .. 2:
      result[i] += m[i][j] * v[j]

func cross3(a, b: V3): V3 =
  [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

proc rigidReference[T: SomeFloat](s: AircraftSet[T]): V3 =
  var m: array[3, V3]
  for i in 0 .. 2:
    let c = arr(s.inertiaBody.cols[i])
    for j in 0 .. 2: m[j][i] = c[i]
  # Correct mapping is set again below: column i contains row entries.
  for col in 0 .. 2:
    let c = arr(s.inertiaBody.cols[col])
    for row in 0 .. 2: m[row][col] = c[row]

  # Solve the 3x3 inertia system by Cramer's rule.
  proc det(a: array[3, V3]): float64 =
    a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1]) -
    a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0]) +
    a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])
  let dm = det(m)
  proc derivative(w: V3): V3 =
    let torque0 = cross3(w, matVec(m, w))
    for col in 0 .. 2:
      var a = m
      for row in 0 .. 2: a[row][col] = -torque0[row]
      result[col] = det(a) / dm
  var w: V3 = [1.2, 0.5, 0.4]
  let h = 1.0 / 1920.0
  proc plus(a, b: V3; f: float64): V3 =
    [a[0]+f*b[0], a[1]+f*b[1], a[2]+f*b[2]]
  for _ in 0 ..< 3840:
    let k1 = derivative(w)
    let k2 = derivative(plus(w,k1,h/2))
    let k3 = derivative(plus(w,k2,h/2))
    let k4 = derivative(plus(w,k3,h))
    for i in 0 .. 2:
      w[i] += h/6 * (k1[i]+2*k2[i]+2*k3[i]+k4[i])
  w

proc baselineHash[T: SomeFloat](): uint64 =
  var w = initWorld[T]()
  discard w.createCompoundBody(buildCompoundShape[T]([
    compoundChildInput(boxShape(vec3(T(20), T(1), T(20))))
  ]), authoringPos = vec3(T(0), T(-1), T(0)), authoringRot = identityQuat[T]())
  let b = w.createCompoundBody(buildCompoundShape[T]([
    compoundChildInput(boxShape(vec3(T(1), T(1), T(1))))
  ]), authoringPos = vec3(T(0), T(3), T(0)), authoringRot = identityQuat[T](),
     linVel = vec3(T(1), T(0), T(2)), angVel = vec3(T(0.2), T(0.3), T(0.1)))
  w.applyForce(b, vec3(T(2), T(0), T(0)))
  for i in 0 ..< 30:
    w.step(T(1) / T(60))
  w.worldStateHash()

proc adjacent[T: SomeFloat](x: T; direction: int): T =
  when T is float32:
    type Bits = uint32
  else:
    type Bits = uint64
  if x == T(0):
    let smallest = cast[T](Bits(1))
    return if direction > 0: smallest else: -smallest
  var bits = cast[Bits](x)
  if (x > T(0)) == (direction > 0): inc bits
  else: dec bits
  cast[T](bits)

template rejected(w: untyped; body: untyped) =
  let beforeHash = w.worldStateHash()
  var rejectedCall = false
  try:
    body
  except FlightError:
    rejectedCall = true
  check rejectedCall
  check w.worldStateHash() == beforeHash

proc addContactIslands[T: SomeFloat](w: var PhysicsWorld[T]; count = 3) =
  for i in 0 ..< count:
    let z = T(5000 + 30*i)
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(5), T(1), T(5))),
      btStatic, pos = vec3(T(0), T(-1), z), mass = T(0)))
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.5), T(0.5), T(0.5))),
      btDynamic, pos = vec3(T(0), T(0.5), z), mass = T(2)))
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(0.5), T(0.5), T(0.5))),
      btDynamic, pos = vec3(T(0), T(1.5), z), mass = T(2)))

var crossData: array[2, tuple[altitude, speed: float64]]

proc worldTests[T: SomeFloat]() =
  let lab = label(T)
  let dt = T(1) / T(60)
  suite "DF-1 world " & lab:
    test "G8 principal frame and torque-free rotation":
      let s = aircraft[T]()
      let q = flightOrientation(radOf(T(37)), radOf(T(12)), radOf(T(-48)))
      var w = world[T](4, false, 0)
      let initial = AircraftInit[T](position: zeroVec3[T](), orientation: q,
        loadMode: flmRigidOnly)
      let id = w.addAircraft(s, initial)
      let bi = w.idx(id.body)
      let body = w.arena.sims[bi]
      let posTol = pick(T, 1e-10, 1e-3)
      check dist(body.pos, initial.position) <= posTol
      let children = w.compounds[int(body.staticColliderIdx)].children
      check children.len == 2
      var colliderError = 0.0
      for c in 0 ..< children.len:
        let center = if c == 0: zeroVec3[T]() else: vec3(T(-1), T(0), T(0))
        let half = if c == 0: vec3(T(7.5), T(1), T(1)) else: vec3(T(2), T(0.2), T(4.572))
        for corner in 0 ..< 8:
          let p = vec3(
            (if (corner and 1) == 0: -half.x else: half.x),
            (if (corner and 2) == 0: -half.y else: half.y),
            (if (corner and 4) == 0: -half.z else: half.z))
          let actual = body.pos + rotate(body.rot,
            children[c].localXf.translation + rotate(children[c].localXf.rotation, p))
          let expected = initial.position + rotate(q, center + p)
          colliderError = max(colliderError, dist(actual, expected))
      check colliderError <= posTol

      let inv = body.invInertiaBody
      let pi = [1.0/float64(inv.x), 1.0/float64(inv.y), 1.0/float64(inv.z)]
      var axes: array[3, V3]
      let units = [vec3(T(1),T(0),T(0)), vec3(T(0),T(1),T(0)), vec3(T(0),T(0),T(1))]
      for k in 0 .. 2: axes[k] = arr(rotate(body.rot, units[k]))
      var expectedInertia: array[3, V3]
      for col in 0 .. 2:
        let ew = arr(rotate(q, aerospaceToEngine(s.inertiaBody.cols[col])))
        let basis = arr(rotate(q, aerospaceToEngine(units[col])))
        for row in 0 .. 2:
          for j in 0 .. 2:
            expectedInertia[row][j] += ew[row] * basis[j]
      var largest = 0.0
      for c in s.inertiaBody.cols:
        for v in arr(c): largest = max(largest, abs(v))
      var inertiaError = 0.0
      for row in 0 .. 2:
        for col in 0 .. 2:
          var actual = 0.0
          for k in 0 .. 2: actual += pi[k] * axes[k][row] * axes[k][col]
          inertiaError = max(inertiaError, abs(actual-expectedInertia[row][col])/largest)
      check inertiaError <= pick(T, 1e-10, 1e-5)

      let reference = rigidReference(s)
      var losses: array[3, float64]
      var plainError, referenceError = 0.0
      var slot = 0
      for substeps in [1, 4, 16]:
        var a = world[T](substeps, false, 0)
        var spin = initial
        spin.rates = vec3(T(1.2), T(0.5), T(0.4))
        let aid = a.addAircraft(s, spin)
        let ai = a.idx(aid.body)
        var b = world[T](substeps, false, 0)
        var def = defaultBodyDef[T](boxShape(vec3(T(1),T(1),T(1))), btDynamic,
          pos = a.arena.sims[ai].pos, rot = a.arena.sims[ai].rot, mass = s.mass)
        def.angVel = a.arena.states[ai].angVel
        let bid = b.createBody(def)
        b.arena.setBodyMassProperties(b.idx(bid), s.mass,
          principalAircraftFrame(inertiaToEngine(s.inertiaBody)).principal)
        # Creating a body normalizes its quaternion again. Restore the exact stored
        # aircraft orientation so both bodies start from the same state.
        b.arena.sims[b.idx(bid)].rot = a.arena.sims[ai].rot
        b.arena.sims[b.idx(bid)].invInertiaWorld = a.arena.sims[ai].invInertiaWorld

        let tensor = s.inertiaBody
        proc energy(r: Vec3[T]): float64 =
          let x = arr(r)
          var sum = 0.0
          for col in 0 .. 2:
            let c = arr(tensor.cols[col])
            for row in 0 .. 2: sum += x[row]*c[row]*x[col]
          0.5*sum
        let e0 = energy(spin.rates)
        for _ in 0 ..< 120:
          a.step(dt)
          b.step(dt)
        let final = a.aircraftState(aid)
        losses[slot] = e0 - energy(final.rates)
        let errPlain = dist(a.arena.states[a.idx(aid.body)].angVel, b.arena.states[b.idx(bid)].angVel)
        plainError = max(plainError, errPlain)
        check errPlain <= pick(T, 1e-12, 1e-6)
        let r = arr(final.rates)
        let err = sqrt((r[0]-reference[0])^2 + (r[1]-reference[1])^2 + (r[2]-reference[2])^2)
        if substeps == 4:
          referenceError = err
          check err <= pick(T, 0.05, 0.06)
        inc slot
      check losses[0] > losses[1]
      check losses[1] > losses[2]
      check losses[2] > -1e-6
      echo &"G8 {lab}: collider {colliderError:.3e} m; inertia relative {inertiaError:.3e}; RK4 rate error {referenceError:.6f} rad/s; plain-body difference {plainError:.3e}; energy losses {losses[0]:.3f}, {losses[1]:.3f}, {losses[2]:.3f} J"

    test "G9 trim integration, energy, contact, external edits and wind":
      let s = aircraft[T]()
      var steps: seq[float64]
      var errors: seq[float64]
      var summary = ""
      let counts = when T is float64: @[1,2,4,8] else: @[4]
      for substeps in counts:
        var w = world[T](substeps)
        let id = w.addTrim(s)
        let start = w.aircraftState(id)
        for _ in 0 ..< 600: w.step(dt)
        let finish = w.aircraftState(id)
        let c = w.flightEnergyClosure(id)
        check w.discreteOk(id)
        steps.add 1.0/(60.0*float64(substeps))
        errors.add abs(c.physicalResidualJ)
        summary.add &" [{substeps}: altitude {float64(finish.altitudeM-start.altitudeM):.5f} m, speed {float64(finish.airspeed-start.airspeed):.5f} m/s, discrete {c.discreteResidualJ:.3e} J, physical {c.physicalResidualJ:.3f} J/{100*c.physicalRelative:.5f}%]"
        if substeps == 4:
          check abs(float64(finish.altitudeM-start.altitudeM)) <= pick(T,1,3)
          check abs(float64(finish.airspeed-start.airspeed)) <= pick(T,0.2,0.5)
          check c.physicalRelative <= pick(T,0.005,0.015)
          crossData[when T is float64: 0 else: 1] = (float64(finish.altitudeM), float64(finish.airspeed))
      when T is float64:
        let fit = estimateConvergenceOrder[float64](steps, errors)
        check fit.order >= 0.8 and fit.order <= 1.2
        summary.add &" convergence order {fit.order:.4f}"
      echo "G9 ", lab, " trim:", summary

      var cw = world[T](4, false)
      cw.addGround()
      let cid = cw.addAircraft(s, AircraftInit[T](position: vec3(T(0),T(3),T(0)),
        orientation: identityQuat[T](), loadMode: flmRigidOnly))
      var contacted = false
      for _ in 0 ..< 120:
        cw.step(dt)
        if ffContact in cw.aircraftState(cid).flags: contacted = true
      let cs = cw.aircraftState(cid)
      check contacted
      check ffContact in cs.stickyFlags
      check df1FiniteState(cs)
      check cw.discreteOk(cid)
      check cw.flightEnergyLedger(cid).discrete[dwOther] != 0
      cw.clearAircraftStickyFlags(cid)
      check cw.aircraftState(cid).stickyFlags == {}

      var ew = world[T](1)
      let eid = ew.addTrim(s)
      ew.step(dt)
      let before = ew.aircraftState(eid)
      let oldEdit = ew.flightEnergyLedger(eid).discrete[dwExternalEdit]
      var changed = before.velocity
      changed.x += T(1)
      check ew.setBodyLinVel(eid.body, changed)
      let expectedEdit = 0.5 * float64(s.mass) *
        (float64(changed.x)*float64(changed.x)-float64(before.velocity.x)*float64(before.velocity.x))
      ew.step(dt)
      let recordedEdit = ew.flightEnergyLedger(eid).discrete[dwExternalEdit] - oldEdit
      check abs(recordedEdit-expectedEdit) <= pick(T, 1e-6, 10.0) + abs(expectedEdit)*pick(T,1e-12,1e-6)
      check recordedEdit != 0
      check ew.discreteOk(eid)

      var ww = world[T]()
      let wind = vec3(T(3),T(0),T(5))
      ww.setFlightEnvironment(FlightEnvironment[T](
        atmosphere: AtmosphereConfig[T](mode:amLegacyF16), wind:wind))
      let tr = trimLevel(s,T(600*Ft),T(15000*Ft),ww.flightEnvironment().atmosphere,T(LegacyG))
      let wid = ww.addAircraft(s,initFromTrim(s,tr,vec3(T(0),T(15000*Ft),T(0)),T(0),wind))
      let initial = ww.aircraftState(wid)
      check abs(float64(initial.alpha-tr.alpha)) <= pick(T,1e-6,1e-5)
      check abs(float64(initial.beta-tr.beta)) <= pick(T,1e-6,1e-5)
      for _ in 0 ..< 119: ww.step(dt)
      ww.cfg.substeps=1
      for _ in 0 ..< 3: ww.step(dt/T(4))
      let beforeEntry=ww.aircraftState(wid)
      ww.step(dt/T(4))
      let entry = ww.aircraftLastEntry(wid)
      let stored = ww.aircraftLastWrench(wid)
      check dist(entry.position,beforeEntry.position) <= pick(T,1e-12,1e-6)
      let relative=entry.velocity-wind
      let engineAir=rotate(conj(entry.orientation),relative)
      let air=vec3(engineAir.x,engineAir.z,-engineAir.y)
      let surfaces=beforeEntry.surfaces
      let independent=aircraftWrench(s,air,entry.rates,entry.position.y,
        beforeEntry.power,surfaces,ww.flightEnvironment().atmosphere)
      let calmGroundVelocity=entry.velocity-wind
      let calmAir=engineToAerospace(rotate(conj(entry.orientation),calmGroundVelocity))
      let actual=aircraftWrench(s,calmAir,entry.rates,entry.position.y,
        beforeEntry.power,surfaces,ww.flightEnvironment().atmosphere)
      check actual==independent
      check stored==independent
      check ww.discreteOk(wid)
      echo &"G9 {lab}: contact discrete residual {cw.flightEnergyClosure(cid).discreteResidualJ:.6f} J; external edit {recordedEdit:.3f} J (expected {expectedEdit:.3f}); wind thrust difference {float64(stored.thrust-independent.thrust):.6e} N"

    test "G10 controller, schedules and sleeping":
      let s = aircraft[T]()
      var descriptions = ""
      for hz in [24,30,48,60,120,240]:
        for substeps in [1,4]:
          var w = world[T](substeps)
          let id = w.addTrim(s)
          w.setAutopilot(id,AutopilotCommand[T](altitudeM:T(15000*Ft),airspeed:T(600*Ft)))
          let h = T(1)/T(hz)
          w.step(h)
          check w.aircraftState(id).controllerUpdates >= 1
          for _ in 1 ..< 2*hz: w.step(h)
          let a = w.aircraftState(id)
          let n = int(a.controllerUpdates)
          check n >= 48 and n <= 120
          if hz in [60,120,240]: check n == 120
          if hz == 24 and substeps == 1: check n == 48
          check df1FiniteState(a)
          descriptions.add &" {hz}x{substeps}={n}"
      echo "G10 ",lab," controller updates:",descriptions

      for substeps in [1,4]:
        var w = world[T](substeps)
        let id = w.addTrim(s)
        let initial = w.aircraftState(id)
        var cmd = initial.controls
        cmd.aileron = radOf(T(5))
        cmd.throttle = T(0.8)
        w.setFlightSchedule(id,@[FlightScheduleEntry[T](timeS:0.51,
          mode:fcmDirectBypassActuators,controls:cmd)])
        var changedAt = -1.0
        # Integrate one outer step at a time; with one substep this isolates every start.
        for n in 0 ..< 60:
          let start = w.flightTime()
          w.step(dt)
          let a = w.aircraftState(id)
          let lastStart = start + float64(dt/T(substeps))*float64(substeps-1)
          let tol = flightTimeTolerance[T](max(lastStart,0.51))
          let should = lastStart >= 0.51-tol
          if substeps == 1:
            check (a.surfaces.aileron == cmd.aileron) == should
          if a.surfaces.aileron == cmd.aileron and changedAt < 0:
            changedAt = float64(n+1)/60.0
        check changedAt > 0.51 and changedAt <= 0.51 + 2.0/60.0 + 1e-9

        var exact = world[T](substeps)
        let eid = exact.addTrim(s)
        exact.setFlightSchedule(eid,@[FlightScheduleEntry[T](timeS:0.5,
          mode:fcmDirectBypassActuators,controls:cmd)])
        for _ in 0 ..< 30: exact.step(dt)
        check exact.aircraftState(eid).surfaces.aileron == initial.surfaces.aileron
        exact.step(dt)
        check exact.aircraftState(eid).surfaces.aileron == cmd.aileron

        # Manual control does not remove the schedule.
        var manual = world[T](substeps)
        let mid = manual.addTrim(s)
        manual.setFlightSchedule(mid,@[FlightScheduleEntry[T](timeS:0.5,
          mode:fcmDirectBypassActuators,controls:cmd)])
        manual.setControls(mid,initial.controls,bypassActuators=true)
        for _ in 0 ..< 31: manual.step(dt)
        check manual.aircraftState(mid).surfaces.aileron == cmd.aileron

      block saturation:
        var w = world[T]()
        let id = w.addTrim(s)
        var bounded = true
        var saturated = false
        for phase in 0 .. 3:
          let sign = if phase mod 2 == 0: 1.0 else: -1.0
          w.setAutopilot(id,AutopilotCommand[T](altitudeM:T(sign*100000),
            airspeed:T(if phase < 2: 1000.0 else: 60.0),bank:radOf(T(sign*170))))
          for _ in 0 ..< 120:
            w.step(dt)
            let a = w.aircraftState(id)
            if not df1FiniteState(a): bounded = false
            if abs(a.surfaces.elevator) > radOf(T(24))+T(1e-7) or
               abs(a.surfaces.aileron) > s.limits.aileron+T(1e-7) or
               abs(a.surfaces.rudder) > s.limits.rudder+T(1e-7) or
               a.controls.throttle < T(0) or a.controls.throttle > T(1):
              bounded = false
            if abs(float64(a.controllerIntegrals.alpha)) > 15.00001 or
               abs(float64(a.controllerIntegrals.speed)) > 8*Ft+1e-6:
              bounded = false
            if ffControlSaturated in a.flags: saturated = true
        check bounded
        check saturated

      block sleeping:
        var w = world[T](4,true,-1,true)
        let id = w.addTrim(s)
        w.addGround()
        let box = w.createBody(defaultBodyDef[T](sphereShape(T(0.5)),btDynamic,
          pos=vec3(T(50),T(0.5),T(50)),mass=T(1)))
        var awake = true
        for _ in 0 ..< 300:
          w.step(dt)
          if w.arena.isSleeping(w.idx(id.body)): awake=false
        check awake
        echo &"G10 {lab}: control box asleep after 5 s: {w.arena.isSleeping(w.idx(box))}"

        var z = world[T](4,false,0,true)
        let zid = z.addAircraft(s,AircraftInit[T](position:vec3(T(0),T(1000),T(0)),
          orientation:identityQuat[T](),loadMode:flmRigidOnly))
        let free = z.createBody(defaultBodyDef[T](sphereShape(T(0.5)),btDynamic,
          pos=vec3(T(100),T(1000),T(0)),mass=T(1)))
        var stillAwake = true
        for _ in 0 ..< 300:
          z.step(dt)
          if z.arena.isSleeping(z.idx(zid.body)): stillAwake=false
        check stillAwake
        check z.arena.isSleeping(z.idx(free))

      for cg in [0.35,0.38]:
        var unstable = aircraft[T]()
        unstable.xcg=T(cg)
        var w=world[T]()
        let atm=AtmosphereConfig[T](mode:amLegacyF16)
        w.setFlightEnvironment(FlightEnvironment[T](atmosphere:atm))
        let tr=trimLevel(unstable,T(502*Ft),T(0),atm,T(LegacyG))
        check tr.status==trsOk
        var ini=initFromTrim(unstable,tr,zeroVec3[T](),T(0),zeroVec3[T]())
        ini.orientation=flightOrientation(T(0),tr.pitch+radOf(T(1)),T(0))
        let id=w.addAircraft(unstable,ini)
        w.setAutopilot(id,AutopilotCommand[T](altitudeM:T(0),airspeed:T(502*Ft)))
        var maxPitch,maxAlt=0.0
        var finite=true
        for _ in 0 ..< 600:
          w.step(dt)
          let a=w.aircraftState(id)
          finite=finite and df1FiniteState(a)
          maxPitch=max(maxPitch,abs(float64(a.pitch)))
          maxAlt=max(maxAlt,abs(float64(a.altitudeM)))
        check finite
        check maxPitch < 30*PI/180
        check maxAlt <= 100
        echo &"G10 {lab}: CG {cg:.2f} max pitch {maxPitch*180/PI:.4f} deg; max altitude deviation {maxAlt:.4f} m"


    test "G11 hashing, lifecycle and snapshots":
      let s=aircraft[T]()
      var a=world[T]()
      let aid=a.addTrim(s)
      var b=world[T]()
      discard b.addTrim(s)
      for _ in 0 ..< 120:
        a.step(dt)
        b.step(dt)
      check a.worldStateHash()==b.worldStateHash()

      proc variant(v:int): uint64 =
        var w=world[T]()
        let atm=AtmosphereConfig[T](mode:amLegacyF16)
        w.setFlightEnvironment(FlightEnvironment[T](atmosphere:atm))
        let model=aircraft[T]()
        let tr=trimLevel(model,T(600*Ft),T(15000*Ft),atm,T(LegacyG))
        var ini=initFromTrim(model,tr,vec3(T(0),T(15000*Ft),T(0)),T(0),zeroVec3[T]())
        if v==1: ini.power+=T(1)
        if v==0 or v==2: ini.mode=fcmDirect
        if v==2: ini.surfaces.aileron=radOf(T(1))
        let id=w.addAircraft(model,ini)
        if v>=3:
          w.setAutopilot(id,AutopilotCommand[T](
            altitudeM:T(if v==3: 15000*Ft else: 15000*Ft+10),
            airspeed:T(600*Ft)))
        w.step(T(1)/T(60))
        w.worldStateHash()
      let h0=variant(0)
      check variant(1)!=h0
      check variant(2)!=h0
      check variant(3)!=variant(4)

      let base=baselineHash[T]()
      when T is float64:
        # Recorded before DF-1 changes from commit 619023f, Linux x86_64.
        check base==3900888187063820036'u64
      else:
        check base==11155185753649170946'u64

      var w=world[T]()
      let dummy=w.createBody(defaultBodyDef[T](sphereShape(T(0.5)),btDynamic,
        pos=vec3(T(0),T(5000),T(3000)),mass=T(1)))
      let la=w.addTrim(s,z=0)
      let lb=w.addTrim(s,z=1000)
      check w.destroyBody(dummy)
      w.step(dt)
      check w.aircraftState(la).position.z < T(500)
      check w.aircraftState(lb).position.z > T(500)
      let pa=w.aircraftState(la).position
      let pb=w.aircraftState(lb).position
      check pa.x>T(0) and pb.x>T(0)
      check w.destroyBody(la.body)
      check raises(FlightError,w.aircraftState(la))

      let replacement=w.createBody(defaultBodyDef[T](sphereShape(T(0.5)),btDynamic,
        pos=vec3(T(0),T(5000),T(3000)),mass=T(1)))
      check replacement != la.body
      check raises(FlightError,w.aircraftState(la))
      w.removeAircraft(lb)
      check w.arena.isAlive(lb.body)
      check raises(FlightError,w.aircraftState(lb))
      rejected(w):
        w.removeAircraft(lb)
      let oldY=w.arena.states[w.idx(lb.body)].linVel.y
      w.step(dt)
      check abs(float64(w.arena.states[w.idx(lb.body)].linVel.y-(oldY-T(LegacyG)*dt))) < pick(T,1e-10,1e-4)
      let reused=w.addTrim(s)
      check reused.slot in [la.slot,lb.slot]
      check reused.slot == la.slot
      check reused.generation > la.generation

      for partial in [false,true]:
        let saved=a.saveWorldBytes(allowPartial=partial)
        check saved.error==seUnsupportedActiveSubsystem
        check saved.data.len==0

      var cp=initWorldCheckpoint[T]()
      let before=a.worldStateHash()
      let rb=a.tryStepRollback(dt,cp)
      check rb.fault==nfRollbackUnavailable
      check a.worldStateHash()==before

      var plain=world[T](4,false)
      discard plain.createBody(defaultBodyDef[T](sphereShape(T(1)),btDynamic,
        pos=vec3(T(0),T(10),T(0)),mass=T(1)))
      let saved=plain.saveWorldBytes()
      check saved.error==seOk
      check a.restoreWorldBytes(saved.data)==seOk
      check not a.worldHasFlight()
      check a.worldStateHash()==plain.worldStateHash()
      a.step(dt)
      plain.step(dt)
      check a.worldStateHash()==plain.worldStateHash()
      discard aid
      echo "G11 ",lab,": pre-DF-1 baseline hash ",base

    test "G12 faults and validation":
      let s=aircraft[T]()
      var w=world[T]()
      let id=w.addTrim(s)
      let atm=w.flightEnvironment().atmosphere
      let tr=trimLevel(s,T(600*Ft),T(15000*Ft),atm,T(LegacyG))
      let ini=initFromTrim(s,tr,vec3(T(0),T(15000*Ft),T(0)),T(0),zeroVec3[T]())

      for badValue in [NaN,Inf,-Inf]:
        let bad=T(badValue)
        for field in 0 .. 3:
          var cmd=tr.controls
          case field
          of 0: cmd.throttle=bad
          of 1: cmd.elevator=bad
          of 2: cmd.aileron=bad
          else: cmd.rudder=bad
          rejected(w):
            w.setControls(id,cmd)
          rejected(w):
            w.setFlightSchedule(id,@[FlightScheduleEntry[T](timeS:1,mode:fcmDirect,controls:cmd)])
        rejected(w):
          var badInit=ini
          badInit.position.x=bad
          discard w.addAircraft(s,badInit)
        rejected(w):
          var badInit=ini
          badInit.velocity.y=bad
          discard w.addAircraft(s,badInit)
        rejected(w):
          var badInit=ini
          badInit.orientation.w=bad
          discard w.addAircraft(s,badInit)
        rejected(w):
          var badInit=ini
          badInit.power=bad
          discard w.addAircraft(s,badInit)
        rejected(w):
          var env=w.flightEnvironment()
          env.wind.z=bad
          w.setFlightEnvironment(env)
        rejected(w):
          discard initFlightTable1[T]([T(0),T(1)],[T(0),bad])
        rejected(w):
          var badSet=s
          badSet.tables.cz.values[0]=bad
          discard w.addAircraft(badSet,ini)
        rejected(w):
          w.setAutopilot(id,AutopilotCommand[T](altitudeM:bad,airspeed:T(150)))

      for mass in [0.0,-1.0]:
        rejected(w):
          var badSet=s
          badSet.mass=T(mass)
          discard w.addAircraft(badSet,ini)
      rejected(w):
        var badSet=s
        badSet.inertiaBody.cols[0].y=badSet.inertiaBody.cols[0].y+T(1000)
        discard w.addAircraft(badSet,ini)
      rejected(w):
        var badSet=s
        badSet.inertiaBody=mat3FromColumns(vec3(T(-1),T(0),T(0)),vec3(T(0),T(1),T(0)),vec3(T(0),T(0),T(1)))
        discard w.addAircraft(badSet,ini)
      rejected(w):
        discard initFlightTable1[T]([T(0),T(0)],[T(1),T(2)])
      rejected(w):
        var badSet=s
        badSet.tables.cx.x[1]=badSet.tables.cx.x[0]
        discard w.addAircraft(badSet,ini)
      rejected(w):
        var badInit=ini
        badInit.orientation=Quat[T]()
        discard w.addAircraft(s,badInit)

      # Zero-length and negative time steps do not advance.
      let beforeZero=w.worldStateHash()
      w.step(T(0))
      w.step(T(-1))
      check w.worldStateHash()==beforeZero

      w.setControls(id,FlightCommand[T](throttle:T(1.5),elevator:T(2),
        aileron:T(-2),rudder:T(2)),bypassActuators=true)
      var a=w.aircraftState(id)
      check a.controls.throttle==T(1)
      check abs(a.controls.elevator-s.limits.elevator)<=T(1e-6)
      check abs(a.controls.aileron+s.limits.aileron)<=T(1e-6)
      check abs(a.controls.rudder-s.limits.rudder)<=T(1e-6)
      check {ffThrottle,ffElevator,ffAileron,ffRudder} <= a.flags

      var strict=world[T]()
      strict.setFlightEnvironment(FlightEnvironment[T](boundary:bpStrict))
      let sid=strict.addAircraft(s,ini)
      rejected(strict):
        strict.setControls(sid,FlightCommand[T](throttle:T(1.5)))

      for faultKind in 0 .. 4:
        var f=world[T]()
        let fid=f.addTrim(s)
        f.step(dt)
        case faultKind
        of 0: f.cfg.gyroMode=gmNone
        of 1: f.cfg.gyroMode=gmSplitting
        of 2: f.arena.sims[f.idx(fid.body)].linDamping=T(0.1)
        of 3: f.arena.sims[f.idx(fid.body)].angDamping=T(0.1)
        else:
          let polar=AirfoilPolar[T](clAlpha:T(2*PI),alphaStall:T(0.25),
            aspectRatio:T(8),oswaldE:T(0.9))
          discard f.aeroSystem.addLiftingSurface(fid.body,span=T(3),chord=T(0.375),
            polar=polar,nStrips=4)
        let timeBefore=f.flightTime()
        let positionBefore=f.aircraftState(fid).position
        let d=f.tryStep(dt)
        check not d.isOk
        check d.subsystem==nsFlight
        check f.flightTime()==timeBefore
        check f.aircraftState(fid).position==positionBefore
        check not f.tryStep(dt).isOk
        check raisesVoid(NumericalError,f.step(dt))
        check f.flightTime()==timeBefore
        check not f.clearNumericalFault().isOk

        f.cfg.gyroMode=gmImplicitEuler
        f.arena.sims[f.idx(fid.body)].linDamping=T(0)
        f.arena.sims[f.idx(fid.body)].angDamping=T(0)
        for k in 0 ..< f.aeroSystem.attachments.len:
          f.aeroSystem.attachments[k].active=false
        check f.clearNumericalFault().isOk
        check f.tryStep(dt).isOk
        check f.flightTime()>timeBefore

      for policy in [npStrict,npLegacyOff]:
        var f=world[T]()
        f.setFlightEnvironment(FlightEnvironment[T](boundary:bpStrict))
        var high=ini
        let alpha=radOf(T(50))
        high.orientation=identityQuat[T]()
        high.velocity=vec3(T(150)*cos(alpha),-T(150)*sin(alpha),T(0))
        let hid=f.addAircraft(s,high)
        f.setNumericalPolicy(policy)
        let d=f.tryStep(dt)
        check not d.isOk
        check d.subsystem==nsFlight
        check not f.tryStep(dt).isOk
        check not f.clearNumericalFault().isOk
        check f.setBodyLinVel(hid.body,vec3(T(150),T(0),T(0)))
        check f.clearNumericalFault().isOk
        check f.tryStep(dt).isOk

      var invalid=world[T]()
      discard invalid.addTrim(s)
      check raisesVoid(NumericalError,invalid.step(T(NaN))) or not invalid.tryStep(T(NaN)).isOk

    test "G13 serial, team and island parallel execution":
      let s=aircraft[T]()
      var pool=initForkJoinPool(4)
      defer: pool.shutdown()
      var serial=world[T]()
      serial.cfg.solveOrder=soColoredScalar
      serial.addDf1Contacts(islands=2)
      let a=serial.addTrim(s,z= -500)
      let b=serial.addTrim(s,z=500)
      serial.setAutopilot(a,AutopilotCommand[T](altitudeM:T(15000*Ft),airspeed:T(180),bank:radOf(T(30))))
      serial.setAutopilot(b,AutopilotCommand[T](altitudeM:T(15200*Ft),airspeed:T(185),bank:radOf(T(-30))))
      var parallel=serial
      var equal=true
      let pc=df1TeamConfig()
      for n in 1 .. 180:
        serial.step(dt)
        parallel.stepParallel(dt,pool,pc)
        if n mod 30 == 0 and serial.worldStateHash()!=parallel.worldStateHash():
          equal=false
      check equal
      check parallel.flightKernelSubsteps(fkTeam)>0
      check parallel.flightKernelSubsteps(fkTeam)==uint64(180*4)
      check serial.flightKernelSubsteps(fkSerial)==uint64(180*4)
      echo &"G13 {lab}: team substeps {parallel.flightKernelSubsteps(fkTeam)}; hashes equal {equal}; hash {parallel.worldStateHash()}"

      var islSerial=world[T]()
      islSerial.addContactIslands(3)
      let ia=islSerial.addTrim(s,z= -500)
      let ib=islSerial.addTrim(s,z=500)
      var isl=islSerial
      let islandCfg=defaultParallelWorldConfig()
      check not isl.flightIslandEligibleForTest()
      var islandEqual=true
      for n in 1 .. 60:
        islSerial.step(dt)
        isl.stepParallel(dt,pool,islandCfg)
        if n mod 30 == 0 and isl.worldStateHash()!=islSerial.worldStateHash():
          islandEqual=false
      check islandEqual
      check isl.flightKernelSubsteps(fkTeam)+isl.flightKernelSubsteps(fkSerial)==uint64(60*4)

      check isl.flightIslandRuns()==0
      for k in 0 .. 1:
        let id=if k==0: ia else: ib
        isl.removeAircraft(id)
        islSerial.removeAircraft(id)
      check isl.flightIslandEligibleForTest()
      for _ in 0 ..< 30:
        islSerial.step(dt)
        isl.stepParallel(dt,pool,islandCfg)
      check isl.scratch.activeIslands.len>=2
      check isl.flightIslandRuns()==30
      check isl.worldStateHash()==islSerial.worldStateHash()
      var finite=true
      for i in 0 ..< isl.arena.sims.len:
        let p=isl.arena.sims[i].pos
        if not (isFiniteBits(p.x) and isFiniteBits(p.y) and isFiniteBits(p.z)):
          finite=false
      check finite

    test "G14 warm flight allocations":
      let s=aircraft[T]()
      var w=world[T]()
      let id=w.addTrim(s)
      w.setAutopilot(id,AutopilotCommand[T](altitudeM:T(15100*Ft),airspeed:T(185),bank:radOf(T(20))))
      for _ in 0 ..< 60: w.step(dt)
      let delta=countAllocs:
        for _ in 0 ..< 120:
          w.step(dt)
      check delta.allocs==0
      check delta.deallocs==0
      echo &"G14 {lab}: 120 warm steps, allocations {delta.allocs}, deallocations {delta.deallocs}"

    test "G15 adversarial sweep":
      const speeds=[0.0,0.001,1.0,5.0,50.0,100.0,153.0,250.0,330.0,400.0]
      const altitudes=[-1001.0,-1000.0,0.0,150.0,1000.0,5000.0,10999.0,11000.0,11001.0,15240.0,15241.0,20000.0,20001.0]
      const masses=[0.7,0.85,1.0,1.15,1.3]
      const cgs=[0.25,0.30,0.35,0.38,0.39]
      const rates=[24,30,48,60,120,240]
      const substepsList=[1,2,4,8]
      const flows=[(-180.0,0.0,0.0),(-90.0,0.0,0.0),(-10.0,-30.0,0.0),(0.0,0.0,0.0),
        (45.0,30.0,0.0),(90.0,0.0,0.0),(180.0,0.0,0.0),(0.0,0.0,180.0),
        (0.0,0.0,0.0),(0.0,0.0,0.0)]
      const lengths=[10,13,5,5,6,4,10,7]

      var rng=0x358DF1'u32
      proc nextRandom(): uint32 =
        rng = rng xor (rng shl 13)
        rng = rng xor (rng shr 17)
        rng = rng xor (rng shl 5)
        rng

      var pool=initForkJoinPool(4)
      defer: pool.shutdown()
      let pc=df1TeamConfig()
      var completed=0
      var parallelCompleted=0
      var maxNorm=0.0

      for k in 0 ..< 48:
        var ix: array[8,int]
        for d in 0 .. 7:
          if k<14: ix[d]=(k+3*d) mod lengths[d]
          else: ix[d]=int(nextRandom() mod uint32(lengths[d]))
        checkpoint &"G15 {lab} case {k}: {ix}"
        var s=loadAircraftSet[T]("f16-reduced")
        s=scaledAircraft(s,T(masses[ix[2]]))
        s.xcg=T(cgs[ix[3]])
        let hz=rates[ix[4]]
        let sub=substepsList[ix[5]]
        let speed=T(speeds[ix[0]])
        let altitude=T(altitudes[ix[1]])
        let flow=flows[ix[6]]
        let alpha=radOf(T(flow[0]))
        let beta=radOf(T(flow[1]))
        let bank=radOf(T(flow[2]))
        var pitch=T(0)
        if ix[6]==8: pitch=radOf(T(90))
        if ix[6]==9: pitch=radOf(T(-90))
        let q=flightOrientation(T(0),pitch,bank)
        let av=vec3(speed*cos(alpha)*cos(beta),speed*sin(beta),speed*sin(alpha)*cos(beta))

        let positive=FlightCommand[T](throttle:T(1),elevator:s.limits.elevator,
          aileron:s.limits.aileron,rudder:s.limits.rudder)
        let negative=FlightCommand[T](throttle:T(0),elevator: -s.limits.elevator,
          aileron: -s.limits.aileron,rudder: -s.limits.rudder)
        var command=FlightCommand[T]()
        case ix[7]
        of 0: discard
        of 1,5: command=positive
        of 2: command=negative
        of 3:
          command=FlightCommand[T](throttle:T(-0.1),elevator:T(2)*s.limits.elevator,
            aileron:T(2)*s.limits.aileron,rudder:T(2)*s.limits.rudder)
        of 4:
          command=FlightCommand[T](throttle:T(1.1),elevator:T(-2)*s.limits.elevator,
            aileron:T(-2)*s.limits.aileron,rudder:T(-2)*s.limits.rudder)
        else: discard

        let ini=AircraftInit[T](position:vec3(T(0),altitude,T(0)),orientation:q,
          velocity:rotate(q,aerospaceToEngine(av)),power:T(50),command:command,mode:fcmDirect)
        var w=world[T](sub,false)
        w.cfg.solveOrder=soColoredScalar
        let compare=k mod 4 == 0
        if compare: w.addContactIslands(2)
        let id=w.addAircraft(s,ini)

        let initial=w.aircraftState(id)
        let pure=w.aircraftLastWrench(id)
        let storedAir=engineToAerospace(rotate(conj(initial.orientation),initial.velocity))
        check pure==aircraftWrench(s,storedAir,initial.rates,altitude,T(50),FlightCommand[T](),
          w.flightEnvironment().atmosphere)
        check pure.flags <= initial.flags
        var expected: FlightFlags
        if speed<T(5): expected.incl ffLowSpeed
        if speed>T(0):
          if flow[0]< -10 or flow[0]>45: expected.incl ffAlpha
          if abs(flow[1])>30: expected.incl ffBeta
        # Atmosphere limits apply to geopotential altitude.
        let r0=T(6356766)
        let geopotential=r0*altitude/(r0+altitude)
        if geopotential<T(-1000) or geopotential>T(20000): expected.incl ffAtmosphere
        if altitude<T(0) or altitude>T(15240): expected.incl ffEngineAltitude
        let sound=flightAir(AtmosphereConfig[T](),altitude,T(0)).isa.speedOfSound
        if speed/sound>T(1): expected.incl ffMach
        if ix[7] in [3,4]:
          expected=expected+{ffThrottle,ffElevator,ffAileron,ffRudder}
        # Rotating between world and body frames can move a boundary input by
        # rounding. Permit a different flag only on such a boundary.
        let angleTol=pick(T,1e-8,0.001)
        for flag in initial.flags + expected:
          if (flag in initial.flags) != (flag in expected):
            case flag
            of ffAlpha:
              let d=abs(float64(degOf(initial.alpha))-flow[0])
              check speed>T(0) and (flow[0]== -10 or flow[0]==45) and d<angleTol
            of ffBeta:
              let d=abs(float64(degOf(initial.beta))-flow[1])
              check speed>T(0) and abs(flow[1])==30 and d<angleTol
            of ffLowSpeed:
              check speed==T(5) and abs(float64(initial.airspeed)-5.0)<pick(T,1e-10,1e-4)
            else:
              checkpoint &"unexpected difference in {flag}: {initial.flags} vs {expected}"
              check false

        if ix[7]==5:
          w.setFlightSchedule(id,@[
            FlightScheduleEntry[T](timeS:0.00,mode:fcmDirect,controls:positive),
            FlightScheduleEntry[T](timeS:0.25,mode:fcmDirect,controls:negative),
            FlightScheduleEntry[T](timeS:0.50,mode:fcmDirect,controls:positive),
            FlightScheduleEntry[T](timeS:0.75,mode:fcmDirect,controls:negative),
            FlightScheduleEntry[T](timeS:1.00,mode:fcmDirect,controls:positive),
            FlightScheduleEntry[T](timeS:1.25,mode:fcmDirect,controls:negative),
            FlightScheduleEntry[T](timeS:1.50,mode:fcmDirect,controls:positive),
            FlightScheduleEntry[T](timeS:1.75,mode:fcmDirect,controls:negative)])
        elif ix[7]==6:
          w.setAutopilot(id,AutopilotCommand[T](altitudeM:altitude,airspeed:max(speed,T(150))))

        var p=w
        let h=T(1)/T(hz)
        var healthy=true
        for _ in 0 ..< 2*hz:
          let d=w.tryStep(h)
          if compare:
            let dp=p.tryStepParallel(h,pool,pc)
            if not dp.isOk:
              checkpoint "parallel: "&dp.describe()
              healthy=false
          if not d.isOk:
            checkpoint d.describe()
            healthy=false
            break
          let a=w.aircraftState(id)
          let body=w.arena.sims[w.idx(id.body)].rot
          let norm=sqrt(float64(body.x)^2+float64(body.y)^2+float64(body.z)^2+float64(body.w)^2)
          maxNorm=max(maxNorm,abs(norm-1))
          if not df1FiniteState(a) or abs(norm-1)>pick(T,1e-12,1e-6):
            healthy=false
          if abs(a.surfaces.elevator)>s.limits.elevator+T(1e-7) or
             abs(a.surfaces.aileron)>s.limits.aileron+T(1e-7) or
             abs(a.surfaces.rudder)>s.limits.rudder+T(1e-7) or
             a.power<T(0) or a.power>T(100):
            healthy=false
        check healthy
        if healthy: inc completed
        if compare:
          let same=w.worldStateHash()==p.worldStateHash()
          check same
          check p.flightKernelSubsteps(fkTeam)>0
          if same: inc parallelCompleted

      let s=aircraft[T]()
      var boundaryChecks=0
      var boundaryFinite=true
      for ai in 0 ..< CanonicalAlphaDeg.len:
        for da in -1 .. 1:
          let ad=T(CanonicalAlphaDeg[ai])
          let alphaDeg=if da==0: ad else: adjacent(ad,da)
          for bi in 0 ..< CanonicalBetaDeg.len:
            for db in -1 .. 1:
              let bd=T(CanonicalBetaDeg[bi])
              let betaDeg=if db==0: bd else: adjacent(bd,db)
              let c=aeroCoefficients(s,AeroInput[T](airspeed:T(170),
                alpha:alphaDeg*(T(PI)/T(180)),beta:betaDeg*(T(PI)/T(180))))
              inc boundaryChecks
              if not finiteFlightData(c): boundaryFinite=false
      check boundaryFinite
      check completed==48
      check parallelCompleted==12
      echo &"G15 {lab}: {completed}/48 cases healthy; {parallelCompleted}/12 parallel cases identical; max quaternion norm error {maxNorm:.3e}; {boundaryChecks} breakpoint evaluations"

when isMainModule:
  worldTests[float64]()
  worldTests[float32]()
  suite "DF-1 cross precision":
    test "G14 f32 and f64 trim agreement":
      let da=abs(crossData[0].altitude-crossData[1].altitude)
      let dv=abs(crossData[0].speed-crossData[1].speed)
      check da<=2
      check dv<=0.5
      echo &"G14 f32/f64: altitude difference {da:.6f} m; speed difference {dv:.6f} m/s"
