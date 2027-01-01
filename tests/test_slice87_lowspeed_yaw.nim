## Build Slice 87: S87-2 accuracy, S87-3 disturbance, S87-4 transitions,
## S87-5 moving ground, S87-6 energy and allocations, S87-8 legacy control.
import std/[unittest, math, strformat]
import nim_physics
import ./slice87_common

proc advanceKinematic87[T: SomeFloat](r: var Rig87[T]; h: T) =
  ## Kinematic poses are prescribed by the caller in this engine.
  if r.ground.isValid and r.w.bodyType(r.ground) == btKinematic:
    let p = r.w.bodyPos(r.ground) + r.w.bodyLinVel(r.ground) * h
    let omega = r.w.bodyAngVel(r.ground)
    var q = r.w.bodyRot(r.ground)
    let speed = length(omega)
    if speed > T(0):
      q = normalize(quatFromAxisAngle(omega * (T(1) / speed), speed * h) * q)
    discard r.w.setBodyTransform(r.ground, p, q)

proc settle87[T: SomeFloat](r: var Rig87[T]; hz = 240) =
  let h = T(1) / T(hz)
  for i in 0 ..< hz:
    r.w.step(h)
    r.advanceKinematic87(h)

proc steadyRun87[T: SomeFloat](r: var Rig87[T]; left, right: float; a: var Audit87;
                               hz = 240; seconds = 0.0; ground = InvalidBodyHandle): Window87 =
  let gg = RefGeom(L: float(r.veh87.tracks[0].patchLength))
  let secs = if seconds > 0: seconds else: steady87(gg, left, right)
  let h = T(1) / T(hz)
  let total = int(round(secs * float(hz)))
  r.w.drive87(r.vi, left, right)
  for i in 0 ..< total:
    r.w.step(h)
    r.advanceKinematic87(h)
    a.observe87(r.w, r.vi, full = false)
    if i >= total - 5 * hz:
      result.add87(r.w, r.vi, ground)
      if i == total - 1: a.observe87(r.w, r.vi)

type AccuracyCase = object
  geom: string
  mu, k, left, right: float
  loam: bool

proc accuracy87[T: SomeFloat](c: AccuracyCase): bool =
  result = true
  let g = geom87(c.geom, c.mu, c.k, c.loam)
  var r = rig87[T](g, loam = c.loam)
  r.settle87()
  var a = initAudit87()
  let s = r.steadyRun87(c.left, c.right, a)
  let m = s.mean87()
  let br = refSteadyTurn(rlBristle, g, c.left, c.right)
  let firmPivot = not c.loam and c.left < 0 and abs(c.left + c.right) < 1e-12
  let den = g.mu * g.mass * G85 * g.L / 4
  let ratio = abs(m.lateral) / den
  let ey = relErr87(s.yaw, br.yaw)
  let el = abs(abs(m.lateral) - abs(br.lateralMoment)) / abs(br.lateralMoment)
  echo &"S87-2 {$T} {c.geom} mu={g.mu:.3f} loam={c.loam} K={c.k} belts={c.left}/{c.right}: yaw={s.yaw:.6f}/{br.yaw:.6f} ey={ey:.3e} lateral={m.lateral:.1f}/{br.lateralMoment:.1f} el={el:.3e} cv={s.cv87:.2e}"
  check br.ok
  check a.good87
  check ey <= (if firmPivot: 0.01 else: 0.02)
  check el <= 0.01
  if firmPivot and g.mu > 0:
    check abs(ratio - br.ratio) <= 3e-3
  if firmPivot and c.k / g.L <= 0.01:
    let wc = refSteadyTurn(rlWongChiang, g, c.left, c.right)
    check wc.ok
    check relErr87(ratio, wc.ratio) <= 0.02
  if firmPivot:
    for side in 0 .. 1:
      let tq = abs(br.fx[side]) * float(r.veh87.tracks[side].sprocketRadius)
      check relErr87(abs(m.torque[side]), tq) <= 0.01

type Drawbar87 = object
  traction, reference, load, slip: float
  ok: bool

proc drawbar87[T: SomeFloat](belt: float; legacy: bool): Drawbar87 =
  let g = geom87("G11")
  var r = rig87[T](g, legacy = legacy)
  r.settle87()
  let h = T(1) / T(240)
  let ch = r.veh87.chassis
  r.w.drive87(r.vi, belt, belt)
  var a = initAudit87()
  var load, slip, force: array[2, float]
  var n = 0
  let total = int(round(steady87(g, belt, belt) * 240))
  for i in 0 ..< total:
    let p = r.w.bodyPos(ch)
    let groundY = r.veh87.states[0].center.y
    let height = if i == 0: p.y else: p.y - groundY
    r.w.applyForce(ch, vec3(T(-20000), T(0), T(0)))
    r.w.applyTorque(ch, vec3(T(0), T(0), T(-20000) * height))
    r.w.step(h)
    a.observe87(r.w, r.vi, full = false)
    if i >= total - 1200:
      let q = r.w.trackedState(r.vi)
      for s in 0 .. 1:
        load[s] += float(q.tracks[s].normalLoad)
        slip[s] += float(q.tracks[s].slip)
        force[s] += float(q.tracks[s].fx)
      inc n
  let law = r.veh87.soil
  for s in 0 .. 1:
    load[s] /= float(n)
    slip[s] /= float(n)
    result.traction += force[s] / float(n)
    result.reference += float(janosiHanamotoTraction(T(0), T(arctan(0.8)), law.kShear,
      T(load[s]), T(g.width * g.L), T(slip[s]), T(g.L)))
    result.load += load[s]
    result.slip += 0.5 * slip[s]
  a.observe87(r.w, r.vi)
  result.ok = a.good87

proc slopeRun87[T: SomeFloat](sleep, legacy: bool): tuple[drift: float, audit: Audit87, slept, woke: bool] =
  let g = geom87("G11", 0.8)
  var r = Rig87[T](w: baseWorld87[T](sleep = sleep))
  let angle = 5.0 * PI / 180.0
  var hs = newSeq[T](15)
  for iz in 0 ..< 3:
    for ix in 0 ..< 5:
      hs[iz * 5 + ix] = T(float(ix - 2) * 100.0 * tan(angle))
  r.ground = r.w.createHeightFieldBody(initHeightField[T](5, 3, T(100), T(100), hs,
    origin = vec3(T(-200), T(0), T(-100))))
  let q = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(angle))
  let up = rotate(q, vec3(T(0), T(1), T(0)))
  r.vi = r.w.addCrawlerAt87(g, up * crawlerRideHeight[T]())
  discard r.w.setBodyTransform(r.veh87.chassis, up * crawlerRideHeight[T](), q)
  if legacy: r.w.setTrackedSoilResponse(r.vi, tsrLegacyDiscrete)
  let h = T(1) / T(240)
  result.audit = initAudit87()
  for i in 0 ..< 240:
    r.w.step(h)
  r.w.drive87(r.vi, 0.1, 0.1)
  for i in 0 ..< 480:
    r.w.step(h)
    result.audit.observe87(r.w, r.vi, false)
  r.w.drive87(r.vi, 0, 0, 1)
  for i in 0 ..< 720:
    r.w.step(h)
    result.audit.observe87(r.w, r.vi, false)
  let start = r.w.bodyPos(r.veh87.chassis)
  for i in 0 ..< 2400:
    r.w.step(h)
    result.audit.observe87(r.w, r.vi, false)
    result.drift = max(result.drift, float(length(r.w.bodyPos(r.veh87.chassis) - start)))
  result.audit.observe87(r.w, r.vi)
  let di = int(r.w.arena.denseIndex(r.veh87.chassis))
  result.slept = r.w.arena.isSleeping(di)
  r.w.drive87(r.vi, 0.1, 0.1)
  result.woke = not r.w.arena.isSleeping(di)

func shear87[T: SomeFloat](st: TrackState[T]): float =
  for k in 0 ..< st.ring.n:
    result += abs(float(st.ring.jx[k])) + abs(float(st.ring.jy[k]))

type Momentum87 = object
  linear, angular: float
  audit: Audit87

proc gravityFree87[T: SomeFloat](leak = false): Momentum87 =
  var w = baseWorld87[T](gravity = false)
  let platform = w.addBox87(vec3(T(20), T(1), T(10)), vec3(T(0), T(-1), T(0)), btDynamic, 30000)
  let g = geom87("G11")
  let vi = w.addCrawlerAt87(g, vec3(T(0), crawlerRideHeight[T]() - T(0.002), T(0)))
  w.trackedSystem.vehicles[vi].plantedLeak = leak
  let ch = w.trackedSystem.vehicles[vi].chassis
  let h = T(1) / T(240)
  let m0 = w.momentum87([ch, platform])
  var maxL, maxA, scaleL, scaleA = 0.0
  result.audit = initAudit87()
  w.drive87(vi, -0.1, 0.1)
  for i in 0 ..< 2400:
    w.applyForce(ch, vec3(T(0), T(-20000), T(0)))
    w.applyForce(platform, vec3(T(0), T(20000), T(0)))
    w.step(h)
    result.audit.observe87(w, vi, i mod 24 == 0)
    let m = w.momentum87([ch, platform])
    let c = w.momentum87([ch])
    maxL = max(maxL, diff87(m.linear, m0.linear))
    maxA = max(maxA, diff87(m.angular, m0.angular))
    scaleL = max(scaleL, norm87(c.linear))
    scaleA = max(scaleA, norm87(c.angular))
  result.linear = maxL / max(1.0, scaleL)
  result.angular = maxA / max(1.0, scaleA)

proc platformRig87[T: SomeFloat](kind: BodyType; mass: float): Rig87[T] =
  result.w = baseWorld87[T]()
  if kind == btDynamic:
    # A frictionless static floor carries the weight of a dynamic platform.
    var floor = defaultBodyDef[T](boxShape(vec3(T(1000), T(1), T(1000))), btStatic,
      pos = vec3(T(0), T(-3), T(0)))
    floor.friction = T(0)
    discard result.w.createBody(floor)
  var def = defaultBodyDef[T](boxShape(vec3(T(10), T(1), T(10))), kind,
    pos = vec3(T(0), T(-1), T(0)), mass = T(mass))
  def.linVel = vec3(T(0.2), T(0), T(0))
  def.angVel = vec3(T(0), T(0.01), T(0))
  def.linDamping = T(0)
  def.angDamping = T(0)
  if kind == btDynamic: def.friction = T(0)
  result.ground = result.w.createBody(def)
  result.vi = result.w.addCrawler87(geom87("G11"))
  let ch = result.veh87.chassis
  let v = def.linVel + cross(def.angVel, result.w.bodyPos(ch) - result.w.bodyPos(result.ground))
  discard result.w.setBodyLinVel(ch, v)
  discard result.w.setBodyAngVel(ch, def.angVel)

proc lowSpeed87[T: SomeFloat]() =
  let g = geom87("G11")
  let h = T(1) / T(240)
  let tolMomentum = when T is float32: 1e-3 else: 1e-5
  suite "Build Slice 87 low-speed yaw " & $T:
    let cases = [
      AccuracyCase(geom: "G11", mu: 0.8, k: 0.025, left: -0.1, right: 0.1),
      AccuracyCase(geom: "G30", mu: 0.8, k: 0.025, left: -0.1, right: 0.1),
      AccuracyCase(geom: "G30", mu: 0.8, k: 0.025, left: -0.1, right: 0.1, loam: true),
      AccuracyCase(geom: "G2", mu: 0.3, k: 0.025, left: -0.1, right: 0.1),
      AccuracyCase(geom: "G40", mu: 0.8, k: 0.025, left: -0.1, right: 0.1),
      AccuracyCase(geom: "G11", mu: 0.8, k: 0.1, left: -0.1, right: 0.1),
      AccuracyCase(geom: "G11", mu: 0.8, k: 0.025, left: 0.0, right: 0.1, loam: true),
      AccuracyCase(geom: "G30", mu: 0.8, k: 0.025, left: 0.0, right: 0.1, loam: true)]
    for ci in 0 ..< cases.len:
      let c = cases[ci]
      test "S87-2 independent accuracy case " & $ci & " " & c.geom:
        check accuracy87[T](c)

    for beltValue in [0.1, 1.0]:
      let belt = beltValue
      test "S87-2 straight drawbar " & $belt & " m/s":
        let n = drawbar87[T](belt, false)
        let o = drawbar87[T](belt, true)
        echo &"S87-2 {$T} drawbar {belt}: new={n.traction:.3f} reference={n.reference:.3f} legacy={o.traction:.3f} load={n.load:.1f} slip={n.slip:.6f}"
        check n.ok
        check relErr87(n.traction, n.reference) <= 0.01
        check relErr87(n.traction, o.traction) <= 0.005

    test "S87-3 disturbance rejection":
      var base = rig87[T](g)
      base.settle87()
      var a = initAudit87()
      discard base.steadyRun87(-0.1, 0.1, a, seconds = 46.1)
      var perturbed = Rig87[T](w: baseWorld87[T](), vi: base.vi, ground: base.ground)
      # Restore into an identical world so terrain geometry is present.
      perturbed.w = rig87[T](g).w
      check perturbed.w.restoreWorldBytes(base.w.save87()) == seOk
      let ch = perturbed.veh87.chassis
      let di = int(perturbed.w.arena.denseIndex(ch))
      let iy = 1.0 / float(perturbed.w.arena.sims[di].invInertiaBody.y)
      var early, late = 0.0
      var ne, nl = 0
      var win: Window87
      for i in 0 ..< 1200:
        if i < 24:
          perturbed.w.applyTorque(ch, vec3(T(0), T(0.02 * iy / 0.1), T(0)))
        base.w.step(h)
        perturbed.w.step(h)
        let d = float(perturbed.w.trackedState(0).yawRate) - float(base.w.trackedState(0).yawRate)
        if i < 480:
          early += d*d
          inc ne
        if i >= 720:
          late += d*d
          inc nl
          win.add87(perturbed.w, 0)
      early = sqrt(early / float(ne))
      late = sqrt(late / float(nl))
      echo &"S87-3 {$T}: early RMS={early:.3e} late RMS={late:.3e} cv={win.cv87:.3e}"
      check win.cv87 <= 0.02
      check late < early
      check late < 0.001

    test "S87-4 abrupt reversal":
      var r = rig87[T](g)
      r.settle87()
      var a = initAudit87()
      let forward = r.steadyRun87(-0.1, 0.1, a, seconds = 46.1)
      let reverse = r.steadyRun87(0.1, -0.1, a)
      echo &"S87-4 {$T} reversal: {forward.yaw:.6f} -> {reverse.yaw:.6f} cv={reverse.cv87:.3e} closure={reverse.mean87.closure87:.3e}"
      check forward.yaw > 0
      check reverse.yaw < 0
      check reverse.cv87 <= 0.02
      check reverse.mean87.closure87 <= 1e-3
      check a.good87

    for sleepValue in [false, true]:
      let sleep = sleepValue
      test "S87-4 slope hold sleeping=" & $sleep:
        let n = slopeRun87[T](sleep, false)
        let o = slopeRun87[T](sleep, true)
        echo &"S87-4 {$T} slope sleep={sleep}: drift={n.drift*1000:.4f} mm legacy={o.drift*1000:.4f} mm slept={n.slept} woke={n.woke}"
        check n.drift <= 0.005
        check n.drift <= o.drift + 0.001
        check n.audit.good87
        if sleep:
          check n.slept
          check n.woke

    test "S87-4 lift and landing":
      var r = rig87[T](g)
      r.settle87()
      r.w.drive87(r.vi, -0.1, 0.1)
      var a = initAudit87()
      for i in 0 ..< 480:
        r.w.step(h)
        a.observe87(r.w, r.vi)
      let ch = r.veh87.chassis
      var airborne = 0
      var clean = true
      var moving = true
      var released = false
      for i in 0 ..< 96 + 720:
        if i < 96:
          r.w.applyForce(ch, vec3(T(0), T(3.0 * g.mass * 9.81), T(0)))
        let before = r.veh87.ledger.exitDissipation
        var hadShear = 0.0
        for s in 0 .. 1: hadShear += shear87(r.veh87.states[s])
        r.w.step(h)
        a.observe87(r.w, r.vi)
        let v = addr r.veh87
        if v[].states[0].normalLoad <= T(0) and v[].states[1].normalLoad <= T(0):
          inc airborne
          for s in 0 .. 1:
            if shear87(v[].states[s]) != 0: clean = false
            if v[].yawControl.filters[s].lateral != T(0) or v[].yawControl.filters[s].longitudinal != T(0): clean = false
            if v[].states[s].yawDamperTorque != T(0): clean = false
            if r.w.trackedState(r.vi).tracks[s].yawDamperTorque != T(0): clean = false
            if v[].states[s].ring.phase != T(0) or v[].states[s].ring.transitions != 0: clean = false
            if v[].states[s].omega == T(0): moving = false
          if hadShear > 0 and v[].ledger.exitDissipation > before:
            released = true
      echo &"S87-4 {$T} lift: airborne steps={airborne} released={released} final loads={r.veh87.states[0].normalLoad:.1f}/{r.veh87.states[1].normalLoad:.1f} ledger={a.worstRel:.3e}"
      check airborne > 0
      check clean
      check moving
      check released
      check a.good87
      check r.veh87.states[0].normalLoad > T(0) and r.veh87.states[1].normalLoad > T(0)

    test "S87-4 partial contact":
      var r = Rig87[T](w: baseWorld87[T]())
      # Left track is at negative z; the platform edge lies on the centre plane.
      discard r.w.addBox87(vec3(T(10), T(0.5), T(5)), vec3(T(0), T(-0.5), T(-5)))
      discard r.w.addBox87(vec3(T(10), T(1), T(5)), vec3(T(0), T(-3), T(5)))
      r.vi = r.w.addCrawler87(g)
      r.w.drive87(r.vi, -0.1, 0.1)
      var a = initAudit87()
      let ch = r.veh87.chassis
      for i in 0 ..< 240:
        # An external stabilizer balances the single supporting track so the
        # crawler does not tip off the platform edge toward the lower floor.
        let load = if i == 0: T(g.mass * 9.81) else: r.veh87.states[0].normalLoad
        r.w.applyTorque(ch, vec3(-load * T(0.5 * g.gauge), T(0), T(0)))
        r.w.step(h)
        a.observe87(r.w, r.vi)
      echo &"S87-4 {$T} partial: loads={r.veh87.states[0].normalLoad:.1f}/{r.veh87.states[1].normalLoad:.1f}"
      check r.veh87.states[0].normalLoad > T(0)
      check r.veh87.states[1].normalLoad == T(0)
      check r.veh87.yawControl.filters[1].lateral == T(0)
      check shear87(r.veh87.states[1]) == 0
      check r.veh87.yawControl.filters[0].longitudinal == T(0)
      check a.good87

    test "S87-4 towing with free belts":
      var r = rig87[T](g)
      r.settle87()
      r.w.drive87(r.vi, 0.1, 0.1)
      var a = initAudit87()
      for i in 0 ..< 480:
        r.w.step(h)
        a.observe87(r.w, r.vi, false)
      r.w.setTrackedControls(r.vi, TrackedControls[T](freeLeft: true, freeRight: true))
      for i in 0 ..< 1200:
        r.w.step(h)
        a.observe87(r.w, r.vi, i mod 24 == 0)
      check a.good87

    for kindIndex in 0 .. 1:
      let kind = if kindIndex == 0: btKinematic else: btDynamic
      test "S87-5 moving platform " & $kind:
        var r = platformRig87[T](kind, 100000)
        r.settle87()
        var a = initAudit87()
        let s = r.steadyRun87(-0.1, 0.1, a, seconds = 46.1, ground = r.ground)
        let br = refSteadyTurn(rlBristle, g, -0.1, 0.1)
        echo &"S87-5 {$T} {kind}: relative yaw={s.yaw:.6f} ref={br.yaw:.6f} cv={s.cv87:.3e} closure={s.mean87.closure87:.3e}"
        if kind == btKinematic:
          check r.w.bodyPos(r.ground).x > T(9)
          check abs(float(r.w.bodyRot(r.ground).w)) < T(0.999)
        check a.good87
        check s.steadyOk87
        check s.mean87.closure87 <= 1e-3
        if kind == btKinematic:
          check br.ok
          check relErr87(s.yaw, br.yaw) <= 0.02

    test "S87-5 light dynamic platform at 60 Hz":
      var r = platformRig87[T](btDynamic, 5000)
      r.settle87(60)
      r.w.drive87(r.vi, -0.1, 0.1)
      var a = initAudit87()
      var supported = true
      for i in 0 ..< 600:
        r.w.step(T(1) / T(60))
        a.observe87(r.w, r.vi)
        for s in 0 .. 1:
          if r.veh87.states[s].normalLoad <= T(0): supported = false
      echo &"S87-5 {$T} light platform: supported={supported} ledger={a.worstRel:.3e} worst/gate={a.worstRatio:.3e}"
      check supported
      check a.good87

    test "S87-5 two separate dynamic platforms":
      # Both the natural inertia and an isotropic variant are checked. The
      # tracked subsystem conserves angular momentum in both; only the latter
      # eliminates the separate rigid-body integration drift.
      for isotropic in [false, true]:
        var w = baseWorld87[T](gravity = false)
        let left = w.addBox87(vec3(T(10), T(1), T(5)), vec3(T(0), T(-1), T(-5.01)), btDynamic, 100000)
        let right = w.addBox87(vec3(T(10), T(1), T(5)), vec3(T(0), T(-1), T(5.01)), btDynamic, 100000)
        let vi = w.addCrawlerAt87(g, vec3(T(0), crawlerRideHeight[T]() - T(0.002), T(0)))
        let ch = w.trackedSystem.vehicles[vi].chassis
        if isotropic:
          # Isotropic inertia removes angular-momentum drift caused by free
          # rotation of anisotropic bodies outside the tracked solver.
          for b in [ch, left, right]:
            let d = int(w.arena.denseIndex(b))
            w.arena.sims[d].invInertiaBody = vec3(T(1), T(1), T(1)) * w.arena.sims[d].invInertiaBody.y
            updateWorldInertia(w.arena.sims[d])
        let m0 = w.momentum87([ch, left, right])
        var a = initAudit87()
        var worstL, worstA, scaleL, scaleA = 0.0
        var separate = true
        w.drive87(vi, -0.1, 0.1)
        for i in 0 ..< 2400:
          # Equal and opposite pressing forces, split between the two platforms.
          w.applyForce(ch, vec3(T(0), T(-20000), T(0)))
          w.applyForce(left, vec3(T(0), T(10000), T(0)))
          w.applyForce(right, vec3(T(0), T(10000), T(0)))
          w.applyTorque(left, cross(vec3(w.bodyPos(ch).x - w.bodyPos(left).x, T(0),
            -T(1.1) + w.bodyPos(ch).z - w.bodyPos(left).z), vec3(T(0), T(10000), T(0))))
          w.applyTorque(right, cross(vec3(w.bodyPos(ch).x - w.bodyPos(right).x, T(0),
            T(1.1) + w.bodyPos(ch).z - w.bodyPos(right).z), vec3(T(0), T(10000), T(0))))
          w.step(h)
          a.observe87(w, vi, i mod 24 == 0)
          let m = w.momentum87([ch, left, right])
          let c = w.momentum87([ch])
          worstL = max(worstL, diff87(m.linear, m0.linear))
          worstA = max(worstA, diff87(m.angular, m0.angular))
          scaleL = max(scaleL, norm87(c.linear))
          scaleA = max(scaleA, norm87(c.angular))
          if i > 24:
            let v = addr w.trackedSystem.vehicles[vi]
            for k in 0 ..< v[].states[0].wheelGround.len:
              if v[].states[0].wheelContact[k] and v[].states[0].wheelGround[k] != left: separate = false
              if v[].states[1].wheelContact[k] and v[].states[1].wheelGround[k] != right: separate = false
        echo &"S87-5 {$T} separate platforms isotropic={isotropic}: linear={worstL/max(1.0,scaleL):.3e} angular={worstA/max(1.0,scaleA):.3e}"
        check separate
        check a.good87
        check worstL / max(1.0, scaleL) <= tolMomentum
        if isotropic:
          check worstA / max(1.0, scaleA) <= tolMomentum

    test "S87-5 gravity-free momentum conservation":
      let m = gravityFree87[T]()
      echo &"S87-5 {$T} isolated: linear={m.linear:.3e} angular={m.angular:.3e}"
      check m.audit.good87
      check m.linear <= tolMomentum
      check m.angular <= tolMomentum

    for energyIndex in 0 .. 3:
      let ei = energyIndex
      test "S87-6 energy " & ["default pivot", "reversal", "60 Hz stiff pivot", "loam pivot"][ei]:
        let hz = if ei == 2: 60 else: 240
        let gg = geom87("G11", 0.8, if ei == 2: 0.005 else: 0.025, ei == 3)
        var r = rig87[T](gg, loam = ei == 3)
        let hh = T(1) / T(hz)
        var a = initAudit87()
        for i in 0 ..< hz:
          r.w.step(hh)
          a.observe87(r.w, r.vi, false)
        r.w.drive87(r.vi, -0.1, 0.1)
        let total = 20 * hz
        var changedOk = true
        for i in 0 ..< total:
          if ei == 1 and i == total div 2:
            r.w.drive87(r.vi, 0.1, -0.1)
          if i == total div 2:
            let before = r.veh87.ledger.pressureWork
            let e0 = trackedShearEnergy(r.veh87)
            let mu = if ei == 3: 0.6 else: 0.5
            r.w.setTrackedFirmGround(r.vi, T(mu), T(gg.K))
            let e1 = trackedShearEnergy(r.veh87)
            let delta = float(r.veh87.ledger.pressureWork) - float(before)
            changedOk = e1 != e0 and abs(delta - (e1 - e0)) <= ledgerFloor87[T]() +
              (when T is float32: 1e-4 else: 1e-10) * max(1.0, abs(float(before)))
            changedOk = changedOk and ledgerGate87[T](r.veh87.ledger)
          r.w.step(hh)
          a.observe87(r.w, r.vi, false)
        a.observe87(r.w, r.vi)
        echo &"S87-6 {$T} energy {ei}: max abs={a.worstAbs:.3e} max rel={a.worstRel:.3e} worst/gate={a.worstRatio:.3e}"
        check changedOk
        check a.good87

    test "S87-6 zero allocations with reversal and braking":
      when defined(nimAllocStats):
        var r = rig87[T](g)
        r.settle87()
        r.w.drive87(r.vi, -0.1, 0.1)
        for i in 0 ..< 480: r.w.step(h)
        var allocs = 0'i64
        for i in 0 ..< 1000:
          if i == 300: r.w.drive87(r.vi, 0.1, -0.1)
          if i == 600: r.w.drive87(r.vi, 0, 0, 1)
          if i == 700: r.w.drive87(r.vi, -0.1, 0.1)
          let d = countAllocs:
            r.w.step(h)
          allocs += d.allocs
        echo &"S87-6 {$T} allocations: {allocs}"
        check allocs == 0
      else:
        check false # This test requires -d:nimAllocStats (tests/test_slice87_lowspeed_yaw.nims).

    test "S87-6 negative controls":
      var r = rig87[T](g)
      r.veh87.plantedLeak = true
      r.settle87()
      var a = initAudit87()
      discard r.steadyRun87(-0.1, 0.1, a, seconds = 10.0)
      var caught = not a.ledgerOk
      if not caught:
        let m = gravityFree87[T](leak = true)
        caught = m.linear > tolMomentum or m.angular > tolMomentum
      check caught
      r = rig87[T](g)
      r.veh87.plantedLateralScale = T(0.05)
      r.settle87()
      var b = initAudit87()
      let s = r.steadyRun87(-0.1, 0.1, b, seconds = 20.0).mean87()
      let br = refSteadyTurn(rlBristle, g, -0.1, 0.1)
      let ratio = abs(s.lateral) / (g.mu * g.mass * G85 * g.L / 4)
      let badMoment = abs(abs(s.lateral) - abs(br.lateralMoment)) / abs(br.lateralMoment) > 0.01
      check badMoment or abs(ratio - br.ratio) > 3e-3

    test "S87-8 legacy negative control":
      var old = rig87[T](g, legacy = true)
      var current = rig87[T](g)
      old.settle87()
      current.settle87()
      var ao = initAudit87()
      var an = initAudit87()
      let o = old.steadyRun87(-0.1, 0.1, ao, seconds = 46.1)
      let n = current.steadyRun87(-0.1, 0.1, an, seconds = 46.1)
      echo &"S87-8 {$T}: legacy cv={o.cv87:.5f} default cv={n.cv87:.6f}"
      check o.cv87 > 0.02
      check abs(o.cv87 - 0.08918) <= 0.002
      check n.cv87 <= 0.02
      check o.n > 0 and n.n > 0

lowSpeed87[float64]()
lowSpeed87[float32]()
