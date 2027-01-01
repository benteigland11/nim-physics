## Build Slice 84: skid-steer tracked vehicles. S84-1..S84-9 in float32 and float64.
## Vehicle gates run through the real PhysicsWorld.step / stepParallel API.
import std/[unittest, math, strformat, monotimes, times, os, strutils]
import nim_physics

var failures84 = 0

proc gate(ok: bool; msg: string) =
  if not ok:
    inc failures84
    echo "  FAILED check: " & msg
  check(ok)

func finite84(x: float): bool {.inline.} = x == x and abs(x) != Inf

func ledgerTol84[T](): float =
  ## Note 337 froze 5e-3 for float32, but the planted 1 % leak reaches only 3.7e-3,
  ## so 5e-3 could not detect it. Measured float32 closure is <= 6.1e-6 (S84-6/S84-7),
  ## so float32 is tightened to the float64 bound (stricter, never looser).
  1e-3

func soil84[T: SomeFloat](i: int): SoilParams[T] =
  case i
  of 0: apolloLunarSoil[T]()
  of 1: drySandSoil[T]()
  else: sandyLoamSoil[T]()

proc world84[T: SomeFloat](mass = 11000.0; slopeDeg = 0.0; soilIndex = 2; firm = false;
                           sleep = false; terrain = true): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 1
  cfg.enableSleeping = sleep
  result = initWorld[T](cfg, defaultSleepConfig[T]())
  let angle = slopeDeg * PI / 180.0
  if terrain:
    let nx = 5
    let nz = 3
    let cell = 100.0
    var hs = newSeq[T](nx * nz)
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        hs[iz * nx + ix] = T((float(ix - 2) * cell) * tan(angle))
    discard result.createHeightFieldBody(initHeightField[T](nx, nz, T(cell), T(cell), hs,
      origin = vec3(T(-2 * cell), T(0), T(-cell))))
  else:
    discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(500), T(1), T(500))), btStatic,
      pos = vec3(T(0), T(-1), T(0))))
  let q = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(angle))
  let up = rotate(q, vec3(T(0), T(1), T(0)))
  let vi = result.makeCrawler(up * crawlerRideHeight[T](), T(mass), T(2.67), T(2.2), T(0.38),
                              soil84[T](soilIndex))
  if slopeDeg != 0:
    discard result.setBodyTransform(result.trackedSystem.vehicles[vi].chassis,
      up * crawlerRideHeight[T](), q)
  if firm:
    result.setTrackedFirmGround(vi, T(0.8))

template tv84(w: untyped): untyped = w.trackedSystem.vehicles[0]

proc drive84[T: SomeFloat](w: var PhysicsWorld[T]; left, right: float; brake = 0.0) =
  w.setTrackedControls(0'i32, TrackedControls[T](speedLeft: T(left), speedRight: T(right),
    brakeLeft: T(brake), brakeRight: T(brake)))

proc traction84[T: SomeFloat]() =
  var worst = 0.0
  var cases = 0
  for si in 0 ..< 3:
    var w = world84[T](soilIndex = si)
    # Run the engine once to verify the world uses the same shoe law.
    w.step(T(1) / T(240))
    let law = w.tv84.soil
    let soil = w.tv84.soilParams
    for count in [20, 40]:
      for s0 in [0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.9]:
        let L = T(2.67)
        let b = T(0.38)
        let W = T(54000)
        let slip = T(s0)
        var ring = initShoeRing(L, b, L / T(count))
        let vb = T(5)
        let h = T(1) / T(240)
        let u = -vb * slip
        var acc = 0.0
        var cnt = 0
        for step in 0 ..< 240 * 6:
          for k in 0 ..< ring.n:
            ring.accumulateSlip(k, u, T(0), h)
          ring.advanceBelt(vb, h, u, T(0))
          if step >= 240 * 3:
            var f = T(0)
            for k in 0 ..< ring.n:
              f += shoeStress(law, W / (L * b), ring.jx[k], ring.jy[k]).tx * b * ring.pitch
            acc += float(f)
            inc cnt
        let measured = acc / float(cnt)
        let reference = float(janosiHanamotoTraction(soil.c, soil.phi, soil.kShear, W, L*b, slip, L))
        let rel = abs(measured - reference) / abs(reference)
        worst = max(worst, rel)
        inc cases
        gate(finite84(rel) and rel <= 5e-4, &"S84-1 {$T} soil={si} N={count} s={s0} rel={rel}")
  # Bekker round trip against the tire widget.
  let soil = sandyLoamSoil[T]()
  let (zWheel, rcWheel) = bekkerSmallSinkage(soil, T(0.3), T(0.38), T(54000))
  let p = (soil.kc / T(0.38) + soil.kPhi) * pow(zWheel, soil.n)
  let zTrack = bekkerTrackSinkage(soil, p, T(0.38))
  let rcTrack = bekkerTrackCompaction(soil, p, T(0.38))
  gate(abs(float(zTrack - zWheel)) / float(zWheel) < 1e-3, "S84-1 Bekker sinkage round trip")
  gate(abs(float(rcTrack - rcWheel)) / float(rcWheel) < 1e-3, "S84-1 Bekker compaction round trip")
  echo &"S84-1 {$T}: {cases} cases, worst relative traction error={worst:.4e}"

proc drawbar84[T: SomeFloat]() =
  var w = world84[T]()
  let h = T(1) / T(240)
  let chassis = w.tv84.chassis
  let di = int(w.arena.denseIndex(chassis))
  for i in 0 ..< 240:
    w.step(h)
  let anchor = float(w.arena.sims[di].pos.x)
  drive84(w, 1.0, 1.0)
  var pullSum, refSum, slipSum, rcSum = 0.0
  var cnt = 0
  # A long, compliant spring preloaded to 20 kN changes its pull only slightly with travel.
  # The drawbar is at ground level, so the pull does not tilt the pressure distribution;
  # the closed-form reference assumes uniform pressure.
  let k = 5.0
  for i in 0 ..< 240 * 20:
    let x = float(w.arena.sims[di].pos.x) - anchor
    let v = float(w.arena.states[di].linVel.x)
    let pull = max(0.0, 20000.0 + k * x)
    w.applyForce(chassis, vec3(T(-pull), T(0), T(0)))
    let hitchHeight = float(w.arena.sims[di].pos.y - w.tv84.states[0].center.y)
    w.applyTorque(chassis, vec3(T(0), T(0), T(-pull * hitchHeight)))
    w.step(h)
    if i >= 240 * 15:
      let r = w.trackedState(0)
      var reference = 0.0
      var rc = 0.0
      for side in 0 .. 1:
        let tr = r.tracks[side]
        let cf = w.tv84.tracks[side]
        let law = w.tv84.soil
        reference += float(janosiHanamotoTraction(law.c, law.phi, law.kShear, tr.normalLoad,
          cf.patchLength * cf.width, tr.slip, cf.patchLength))
        rc += float(tr.compactionForce)
      pullSum += pull
      refSum += reference - rc
      slipSum += 0.5 * float(r.tracks[0].slip + r.tracks[1].slip)
      rcSum += rc
      inc cnt
  let pull = pullSum / float(cnt)
  let reference = refSum / float(cnt)
  let rel = abs(pull - reference) / abs(reference)
  echo &"S84-2 {$T}: mean pull={pull:.2f} N reference={reference:.2f} N slip={slipSum/float(cnt):.5f} compaction={rcSum/float(cnt):.2f} N rel={rel:.4e}"
  gate(finite84(rel) and rel <= 0.03, "S84-2 drawbar pull")

proc sinkage84[T: SomeFloat]() =
  var w = world84[T]()
  let h = T(1) / T(240)
  for i in 0 ..< 240 * 3:
    w.step(h)
  let r = w.trackedState(0)
  let soil = sandyLoamSoil[float64]()
  var worst = 0.0
  for side in 0 .. 1:
    let p = 11000.0 * 9.81 / 2.0 / (2.67 * 0.38)
    let z = pow(p / (soil.kc / 0.38 + soil.kPhi), 1.0 / soil.n)
    let rel = abs(float(r.tracks[side].sinkage) - z) / z
    worst = max(worst, rel)
    echo &"S84-3 {$T}: track {side} sinkage={float(r.tracks[side].sinkage)*1000:.4f} mm Bekker={z*1000:.4f} mm rel={rel:.4e}"
  gate(worst <= 0.02, "S84-3 static sinkage")

  w.setTrackedControls(0, TrackedControls[T](freeLeft: true, freeRight: true))
  let chassis = w.tv84.chassis
  let di = int(w.arena.denseIndex(chassis))
  var integral = 200.0
  var forceSum, rcSum, speedSum = 0.0
  var cnt = 0
  for i in 0 ..< 240 * 20:
    let v = float(w.arena.states[di].linVel.x)
    # Smoothly ramp the towing target to 1 m/s over three seconds.
    let target = min(1.0, float(i + 1) / float(240 * 3))
    let err = target - v
    integral += 8000.0 * err * float(h)
    let acceleration = if i < 240 * 3: 11133.333333333334 / 3.0 else: 0.0
    let tow = 22000.0 * err + integral + acceleration
    w.applyForce(chassis, vec3(T(tow), T(0), T(0)))
    w.step(h)
    if i >= 240 * 15:
      let q = w.trackedState(0)
      forceSum += tow
      rcSum += float(q.tracks[0].compactionForce + q.tracks[1].compactionForce)
      speedSum += float(q.speed)
      inc cnt
  let force = forceSum / float(cnt)
  let rc = rcSum / float(cnt)
  let speed = speedSum / float(cnt)
  let rel = abs(force - rc) / abs(rc)
  echo &"S84-3 {$T}: towing force={force:.3f} N 2*Rc={rc:.3f} N speed={speed:.5f} m/s rel={rel:.4e}"
  gate(finite84(rel) and rel <= 0.03 and abs(speed - 1.0) < 0.01, "S84-3 towed resistance")


proc turning84[T: SomeFloat]() =
  let h = T(1) / T(240)
  block brakedSpin:
    var w = world84[T](firm = true)
    drive84(w, 0, 0, 1)
    for i in 0 ..< 240:
      w.step(h)
    let chassis = w.tv84.chassis
    let di = int(w.arena.denseIndex(chassis))
    let invInertia = float(w.arena.sims[di].invInertiaBody.y)
    let inertia = 1.0 / invInertia
    var momentSum, refSum = 0.0
    var cnt = 0
    var torqueSum = 0.0
    for i in 0 ..< 240 * 6:
      let r = w.trackedState(0)
      let resisting = -float(r.tracks[0].mz + r.tracks[1].mz)
      let target = 0.5
      let yaw = float(w.arena.states[di].angVel.y)
      let torque = resisting + inertia * (target - yaw) * 10.0
      w.applyTorque(chassis, vec3(T(0), T(torque), T(0)))
      # Keep the chassis near the origin with a horizontal force.
      let pos = w.arena.sims[di].pos
      let vel = w.arena.states[di].linVel
      w.applyForce(chassis, vec3(T(-20000) * pos.x - T(10000) * vel.x, T(0),
                                 T(-20000) * pos.z - T(10000) * vel.z))
      w.step(h)
      if i >= 240 * 5:
        let q = w.trackedState(0)
        momentSum += -float(q.tracks[0].mz + q.tracks[1].mz)
        torqueSum += torque
        var reference = 0.0
        let nx = 200
        let ny = 20
        for side in 0 .. 1:
          let st = w.tv84.states[side]
          let c = w.tv84.tracks[side]
          let L = float(c.patchLength)
          let b = float(c.width)
          let yc = float(c.side) * abs(float(c.roadWheels[0].z))
          for ix in 0 ..< nx:
            let x = -0.5 * L + (float(ix) + 0.5) * L / float(nx)
            let p = float(trapezoidPressure(st.normalLoad, st.pitchMoment, c.patchLength, c.width, T(x)))
            # The shoe model represents each track by its centre line.
            reference += 0.8 * p * sqrt(x*x + yc*yc) * (L/float(nx)) * b
        refSum += reference
        inc cnt
    let moment = momentSum / float(cnt)
    let reference = refSum / float(cnt)
    let rel = abs(moment-reference)/abs(reference)
    echo &"S84-4a {$T}: resisting moment={moment:.2f} N m Coulomb={reference:.2f} N m applied={torqueSum/float(cnt):.2f} N m rel={rel:.4e}"
    gate(finite84(rel) and rel <= 1e-3, "S84-4a braked spin Coulomb moment")

  block freePivot:
    var w = world84[T]()
    for i in 0 ..< 240:
      w.step(h)
    drive84(w, -0.6, 0.6)
    var sum, sum2, fySum = 0.0
    var forwardSum, lateralSum = 0.0
    var torque: array[2, float]
    var quasi: array[2, float]
    var momentSum = 0.0
    var cnt = 0
    for i in 0 ..< 240 * 20:
      w.step(h)
      if i >= 240 * 10:
        let r = w.trackedState(0)
        let yaw = float(r.yawRate)
        sum += yaw
        sum2 += yaw*yaw
        fySum += float(r.tracks[0].fy + r.tracks[1].fy)
        for side in 0 .. 1:
          torque[side] += float(r.tracks[side].motorTorque)
          momentSum += -float(r.tracks[side].mzLateral)
        if i mod 24 == 23:
          let poseRot = w.bodyRot(w.tv84.chassis)
          let fwd = rotate(poseRot, vec3(T(1), T(0), T(0)))
          let left = rotate(poseRot, vec3(T(0), T(0), T(-1)))
          forwardSum += float(dot(r.linearVelocity, fwd))
          lateralSum += float(dot(r.linearVelocity, left))
        inc cnt
    let mean = sum / float(cnt)
    for side in 0 .. 1:
      let qs = trackedQuasiStatic(w.tv84, side, T(mean), T(lateralSum / float(cnt)),
                                  T(forwardSum / float(cnt)))
      quasi[side] = float(qs.fx * w.tv84.tracks[side].sprocketRadius) * float(cnt)
    let variance = max(0.0, sum2/float(cnt) - mean*mean)
    let cv = sqrt(variance) / abs(mean)
    let W = 11000.0 * 9.81
    let fy = fySum / float(cnt)
    let fyRatio = abs(fy) / W
    var worst = 0.0
    var rawWorst = 0.0
    let qcnt = cnt
    # Slice 85 (Note 339): the free pivot needs 5-7 kN m of sprocket torque per side
    # (longitudinal couple = turning resistance). Gate the raw relative error, no fallback
    # scale. The turning resistance is the lateral-shear moment (mzLateral), not the net
    # chassis-centre mz, which Newton makes ~0 in any steady turn.
    let law = w.tv84.soil
    let mu = float(law.c) * 0.0 + tan(float(law.phi))
    let steed = mu * W * 2.67 / 4.0
    var pivotOk = true
    for side in 0 .. 1:
      torque[side] /= float(cnt)
      quasi[side] /= float(qcnt)
      worst = max(worst, abs(torque[side]-quasi[side]) / max(abs(quasi[side]), 1e-12))
      rawWorst = max(rawWorst, abs(torque[side]-quasi[side]) / max(abs(quasi[side]), 1e-12))
      if abs(torque[side]-quasi[side]) > 0.03 * abs(quasi[side]):
        pivotOk = false
    let moment = momentSum / float(cnt)
    echo &"S84-4b {$T}: yaw rate={mean:.5f} rad/s std/mean={cv:.4e} net Fy={fy:.2f} N ({fyRatio:.4e} W) torque=[{torque[0]:.2f}, {torque[1]:.2f}] quasi=[{quasi[0]:.2f}, {quasi[1]:.2f}] raw rel={rawWorst:.4e} lateral moment/(mu W L/4)={abs(moment)/steed:.4f}"
    gate(finite84(cv) and cv <= 0.02, "S84-4b steady pivot")
    gate(finite84(fyRatio) and fyRatio <= 0.02, "S84-4b lateral force")
    gate(finite84(worst) and pivotOk, "S84-4b sprocket torque")
    let wrong = abs(torque[0] * 1.10 - quasi[0])
    let caught = wrong > 0.03 * abs(quasi[0])
    echo &"S84-4b {$T}: planted 10 % torque error caught={caught}"
    gate(caught, "S84-4b planted free-pivot torque error detected")

proc slope84[T: SomeFloat]() =
  let h = T(1) / T(240)
  for deg in [15.0, 25.0]:
    var w = world84[T](slopeDeg = deg)
    drive84(w, 0, 0, 1)
    for i in 0 ..< 240 * 2:
      w.step(h)
    let start = w.trackedState(0)
    var maxCreep = 0.0
    for i in 0 ..< 240 * 60:
      w.step(h)
      if i mod 24 == 23:
        let p = w.trackedState(0).position
        maxCreep = max(maxCreep, float(length(p - start.position)))
    let fin = w.trackedState(0)
    let creep = float(length(fin.position-start.position))
    let rel = trackedLedgerRelative(fin.ledger)
    echo &"S84-5 {$T}: slope={deg:.0f} deg creep={creep*1000:.6f} mm max={maxCreep*1000:.6f} mm brakeWork={float(fin.ledger.brakeWork):.4f} J residual={float(fin.ledger.residual):.4f} J rel={rel:.4e}"
    gate(finite84(maxCreep) and maxCreep <= 0.001, &"S84-5 creep on {deg} degrees")
    gate(fin.ledger.brakeWork <= T(0) and abs(rel) <= ledgerTol84[T]() and
         float(fin.ledger.residual) >= -ledgerTol84[T]() * max(1.0, float(fin.ledger.transferred)),
         &"S84-5 energy on {deg} degrees")


proc finiteReport84[T: SomeFloat](r: TrackedReport[T]): bool =
  result = true
  for x in [r.position.x, r.position.y, r.position.z, r.linearVelocity.x, r.linearVelocity.y,
            r.linearVelocity.z, r.angularVelocity.x, r.angularVelocity.y, r.angularVelocity.z,
            r.speed, r.yawRate, r.pitch, r.yaw]:
    if not finite84(float(x)): result = false
  for tr in r.tracks:
    for x in [tr.beltSpeed, tr.groundSpeed, tr.slip, tr.normalLoad, tr.sinkage, tr.fx, tr.fy, tr.mz]:
      if not finite84(float(x)): result = false
  for name, value in r.ledger.fieldPairs:
    when value is SomeFloat:
      if not finite84(float(value)): result = false

func pivotTorqueOk84(torque, quasi, scale: float): bool =
  finite84(torque) and finite84(quasi) and abs(torque - quasi) <= 0.03 * max(abs(quasi), scale)

proc pivotGate84[T: SomeFloat](loaded: bool) =
  ## Additional resisted pivot retains the strict 3 % relative torque comparison.
  var w = world84[T](firm = true)
  let h = T(1) / T(240)
  let ch = w.tv84.chassis
  for i in 0 ..< 240: w.step(h)
  drive84(w, -0.6, 0.6)
  var yawSum, forwardSum, lateralSum = 0.0
  var torque: array[2, float]
  var cnt = 0
  for i in 0 ..< 240 * 20:
    if loaded:
      let yaw0 = float(w.trackedState(0).yawRate)
      w.applyTorque(ch, vec3(T(0), T(-15000.0 * tanh(yaw0 / 0.1)), T(0)))
    w.step(h)
    if i >= 240 * 10:
      let r = w.trackedState(0)
      let rot = w.bodyRot(ch)
      yawSum += float(r.yawRate)
      forwardSum += float(dot(r.linearVelocity, rotate(rot, vec3(T(1), T(0), T(0)))))
      lateralSum += float(dot(r.linearVelocity, rotate(rot, vec3(T(0), T(0), T(-1)))))
      for side in 0 .. 1:
        torque[side] += float(r.tracks[side].motorTorque)
      inc cnt
  var worst = 0.0
  var quasi: array[2, float]
  for side in 0 .. 1:
    torque[side] /= float(cnt)
    let q = trackedQuasiStatic(w.tv84, side, T(yawSum / float(cnt)),
      T(lateralSum / float(cnt)), T(forwardSum / float(cnt)))
    quasi[side] = float(q.fx * w.tv84.tracks[side].sprocketRadius)
    worst = max(worst, abs(torque[side] - quasi[side]) / max(abs(quasi[side]), 1e-12))
  echo &"S84-4b resisted {$T}: yaw rate={yawSum/float(cnt):.5f} rad/s torque=[{torque[0]:.2f}, {torque[1]:.2f}] quasi=[{quasi[0]:.2f}, {quasi[1]:.2f}] rel={worst:.4e}"
  gate(finite84(worst) and worst <= 0.03, "S84-4b resisted pivot torque")
  let planted = pivotTorqueOk84(torque[0] * 1.10, quasi[0], 0.0)
  echo &"S84-4b planted 10% torque error {$T}: caught={not planted}"
  gate(not planted, "S84-4b planted torque error detected")

proc ledgerRun84[T: SomeFloat](leak: bool): tuple[relative, motor, brake, residual, slip, exitE, flow: float; ok: bool] =
  var w = world84[T]()
  w.tv84.plantedLeak = leak
  let h = T(1) / T(240)
  let ch = w.tv84.chassis
  var ok = true
  let x0 = 0.0
  for i in 0 ..< 240 * 60:
    let t = float(i) / 240.0
    let phase = int(t) div 10
    var loaded = true
    case phase
    of 0:
      let a = min(1.0, t / 2.0)
      drive84(w, 1.5 * a, 1.5 * a)
    of 1: drive84(w, 1.0, 1.8)
    of 2: drive84(w, 2.0, 2.0)
    of 3:
      drive84(w, 0, 0, 1)
      loaded = false
    of 4: drive84(w, -1.5, -1.5)
    else:
      if t < 55:
        drive84(w, -0.6, 0.6)
        loaded = false
      else:
        drive84(w, 0, 0, 1)
        loaded = false
    if loaded:
      # A compliant spring anchored far behind the vehicle supplies a drawbar load.
      # During reverse motion the load is applied along the opposite heading.
      let r = w.trackedState(0)
      let fwd = rotate(w.bodyRot(ch), vec3(T(1), T(0), T(0)))
      var dir = vec3(fwd.x, T(0), fwd.z)
      dir = normalizeSafe(dir)
      let sign = if phase == 4: T(-1) else: T(1)
      let distance = float(length(vec3(r.position.x - T(x0), T(0), r.position.z)))
      let pull = T(12000.0 + min(2000.0, 10.0 * distance))
      let force = dir * (-sign * pull)
      w.applyForce(ch, force)
      let height = r.position.y
      w.applyTorque(ch, cross(vec3(T(0), -height, T(0)), force))
    w.step(h)
    if i mod 24 == 23:
      let r = w.trackedState(0)
      if not finiteReport84(r): ok = false
  let l = w.trackedState(0).ledger
  result = (trackedLedgerRelative(l), float(l.motorWork), float(l.brakeWork),
            float(l.residual), float(l.slipDissipation), float(l.exitDissipation),
            float(l.transferred), ok)

proc ledger84[T: SomeFloat]() =
  let a = ledgerRun84[T](false)
  let b = ledgerRun84[T](true)
  echo &"S84-6 {$T}: motor={a.motor:.3f} J brake={a.brake:.3f} J slip={a.slip:.3f} J exit={a.exitE:.3f} J residual={a.residual:.6f} J transferred={a.flow:.3f} J rel={a.relative:.4e}"
  echo &"S84-6 {$T} planted leak: residual={b.residual:.3f} J rel={b.relative:.4e}"
  gate(a.ok and finite84(a.relative) and a.relative <= ledgerTol84[T](), "S84-6 ledger closure")
  gate(a.brake <= 0.0, "S84-6 brake work nonpositive")
  gate(a.slip + a.exitE >= -ledgerTol84[T]() * max(1.0, a.flow), "S84-6 total soil dissipation")
  gate(b.ok and finite84(b.relative) and b.relative > ledgerTol84[T](), "S84-6 planted leak detected")

proc sweep84[T: SomeFloat]() =
  var cases, bad = 0
  var maxPitch, maxRel = 0.0
  var maxFlips = 0
  for mass in [500.0, 11000.0, 60000.0]:
    for si in 0 ..< 4:
      for command in 0 ..< 4:
        for hz in [120, 240, 480]:
          var w = world84[T](mass = mass, soilIndex = min(si, 2), firm = si == 3)
          let h = T(1) / T(hz)
          for i in 0 ..< hz div 4:
            w.step(h)
          case command
          of 0: drive84(w, 0.2, 0.2)
          of 1: drive84(w, 8.0, 8.0)
          of 2: drive84(w, -0.6, 0.6)
          else: drive84(w, 8.0, 8.0)
          var ok = true
          var localPitch = 0.0
          var localRel = 0.0
          template observe() =
            let r = w.trackedState(0)
            if not finiteReport84(r): ok = false
            localPitch = max(localPitch, abs(float(r.pitch)))
            let rel = trackedLedgerRelative(r.ledger)
            if not finite84(rel): ok = false
            else: localRel = max(localRel, rel)
          let driveSeconds = if command in [1, 3]: 3 else: 2
          for i in 0 ..< hz * driveSeconds:
            w.step(h)
            if i mod 12 == 11: observe()
          let beforeBrake = w.trackedState(0)
          if command == 3:
            drive84(w, 0, 0, 1)
            # Soil friction limits deceleration to roughly 0.5 g, so stopping from
            # 8 m/s takes about two seconds.
            for i in 0 ..< hz * 4:
              w.step(h)
              if i mod 12 == 11: observe()
            let stopped = w.trackedState(0)
            if abs(float(stopped.speed)) > 0.1:
              ok = false
              echo &"  braking failed: mass={mass} soil={si} hz={hz} speed={float(stopped.speed):.4f}"
            # Release the brakes and disengage the belts to observe free ringing.
          w.setTrackedControls(0, TrackedControls[T](freeLeft: true, freeRight: true))
          var flips = 0
          var previous = 0.0
          for i in 0 ..< hz * 2:
            w.step(h)
            let r = w.trackedState(0)
            let u = float(r.tracks[0].beltSpeed - r.tracks[0].groundSpeed)
            if not finiteReport84(r): ok = false
            if i >= hz div 2:
              if abs(u) > 1e-6:
                if previous * u < 0: inc flips
                previous = u
            if i mod 12 == 11: observe()
          observe()
          let l = w.trackedState(0).ledger
          let soilTotal = float(l.slipDissipation + l.exitDissipation)
          if localPitch > PI / 4.0 or localRel > ledgerTol84[T]() or flips > 5 or
             soilTotal < -ledgerTol84[T]() * max(1.0, float(l.transferred)):
            ok = false
          inc cases
          maxPitch = max(maxPitch, localPitch)
          maxRel = max(maxRel, localRel)
          maxFlips = max(maxFlips, flips)
          if not ok:
            inc bad
            echo &"  sweep failure {$T}: mass={mass} soil={si} command={command} hz={hz} pitch={localPitch*180/PI:.3f} rel={localRel:.4e} flips={flips} soilTotal={soilTotal:.3f} slip={float(l.slipDissipation):.3f} beforeBrake={float(beforeBrake.speed):.3f}"
  echo &"S84-7 {$T}: {cases} cases, failures={bad}, max pitch={maxPitch*180/PI:.4f} deg, max ledger rel={maxRel:.4e}, max coast flips={maxFlips}"
  gate(cases == 144 and bad == 0, "S84-7 adversarial sweep")

proc convoy84[T: SomeFloat](): PhysicsWorld[T] =
  result = world84[T]()
  for i in 1 ..< 3:
    discard result.makeCrawler(vec3(T(0), crawlerRideHeight[T](), T(float(i) * 8.0)),
      T(11000.0 + 1000.0 * float(i)), T(2.67), T(2.2), T(0.38), sandyLoamSoil[T]())
  for i in 0 ..< 6:
    discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(0.25), T(0.25), T(0.25))),
      btDynamic, pos = vec3(T(40 + float(i mod 3)), T(0.25), T(30 + float(i div 3))), mass = T(50)))

proc convoyControls84[T: SomeFloat](w: var PhysicsWorld[T]; i: int) =
  let t = i div 240
  for k in 0 ..< 3:
    var c = TrackedControls[T](speedLeft: T(1.0 + 0.1 * float(k)), speedRight: T(1.2))
    if t >= 8 and t < 13:
      c.speedLeft = T(-0.5)
      c.speedRight = T(0.5)
    elif t >= 17:
      c = TrackedControls[T](brakeLeft: T(1), brakeRight: T(1))
    w.setTrackedControls(int32(k), c)

proc determinism84[T: SomeFloat]() =
  let h = T(1) / T(240)
  var serial = convoy84[T]()
  var saved: seq[byte]
  var midHash: uint64
  for i in 0 ..< 240 * 20:
    convoyControls84(serial, i)
    serial.step(h)
    if i == 240 * 10 - 1:
      let snap = serial.saveWorldBytes()
      gate(snap.error == seOk, "S84-8 save snapshot")
      saved = snap.data
      midHash = serial.worldStateHash()
  let reference = serial.worldStateHash()
  var line = ""
  for workers in [1, 4, 8]:
    var w = convoy84[T]()
    var pool = initForkJoinPool(workers)
    for i in 0 ..< 240 * 20:
      convoyControls84(w, i)
      w.stepParallel(h, pool)
    pool.shutdown()
    let hp = w.worldStateHash()
    line.add &" {workers}w={hp:016x}"
    gate(hp == reference, &"S84-8 serial equals {workers} workers")
  var restored = convoy84[T]()
  let err = restored.restoreWorldBytes(saved)
  gate(err == seOk and restored.worldStateHash() == midHash, "S84-8 restore mid-run snapshot")
  for i in 240 * 10 ..< 240 * 20:
    convoyControls84(restored, i)
    restored.step(h)
  gate(restored.worldStateHash() == reference, "S84-8 restored continuation")

  var plain = initWorld[T](defaultSolverConfig[T](), defaultSleepConfig[T]())
  discard plain.createBody(defaultBodyDef[T](boxShape(vec3(T(10), T(1), T(10))), btStatic,
    pos = vec3(T(0), T(-1), T(0))))
  let old = plain.saveWorldBytes()
  var text = ""
  for b in old.data: text.add char(b)
  var savedText = ""
  for b in saved: savedText.add char(b)
  gate(ssTracked notin snapshotSubsystems(old.data), "S84-8 no TRKV without tracked vehicles")
  gate(ssTracked in snapshotSubsystems(saved), "S84-8 TRKV present with tracked vehicles")
  let oldErr = restored.restoreWorldBytes(old.data)
  gate(oldErr == seOk and restored.trackedSystem.vehicles.len == 0 and
       restored.worldStateHash() == plain.worldStateHash(), "S84-8 old snapshot restores")
  echo &"S84-8 {$T}: serial={reference:016x}{line} restored={restored.worldStateHash():016x} (old snapshot) expected old={plain.worldStateHash():016x}"

proc dynamicGround84[T: SomeFloat]() =
  ## A crawler on a free, gravity-free platform must conserve total momentum.
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(0), T(0))
  cfg.substeps = 1
  cfg.enableSleeping = false
  var w = initWorld[T](cfg, defaultSleepConfig[T]())
  let platform = w.createBody(defaultBodyDef[T](boxShape(vec3(T(20), T(1), T(10))), btDynamic,
    pos = vec3(T(0), T(-1), T(0)), mass = T(30000)))
  let vi = w.makeCrawler(vec3(T(0), crawlerRideHeight[T]() - T(0.002), T(0)),
    T(11000), T(2.67), T(2.2), T(0.38), sandyLoamSoil[T]())
  let ch = w.trackedSystem.vehicles[vi].chassis
  let h = T(1) / T(240)
  var maxMomentum = 0.0
  var maxImpulseScale = 0.0
  for i in 0 ..< 240:
    # Downward/upward external forces keep the tracks pressed together; they cancel.
    w.applyForce(ch, vec3(T(0), T(-20000), T(0)))
    w.applyForce(platform, vec3(T(0), T(20000), T(0)))
    w.setTrackedControls(vi, TrackedControls[T](speedLeft: T(1), speedRight: T(0.7)))
    w.step(h)
    let p = w.arena.states[int(w.arena.denseIndex(ch))].linVel * T(11000) +
            w.arena.states[int(w.arena.denseIndex(platform))].linVel * T(30000)
    maxMomentum = max(maxMomentum, float(length(p)))
    let pc = w.arena.states[int(w.arena.denseIndex(ch))].linVel * T(11000)
    maxImpulseScale = max(maxImpulseScale, float(length(pc)))
  let rel = maxMomentum / max(1.0, maxImpulseScale)
  echo &"Dynamic ground {$T}: max total momentum={maxMomentum:.6f} kg m/s, chassis momentum scale={maxImpulseScale:.3f}, rel={rel:.4e}, ground work={float(w.tv84.ledger.groundWork):.3f} J"
  let tol = if T is float32: 1e-3 else: 1e-8
  gate(maxImpulseScale > 1.0 and finite84(rel) and rel <= tol, "dynamic ground momentum conservation")

  # Sleep and wake through changed controls.
  var s = world84[T](sleep = true)
  drive84(s, 0, 0, 1)
  for i in 0 ..< 240 * 5: s.step(h)
  let di = int(s.arena.denseIndex(s.tv84.chassis))
  let slept = s.arena.isSleeping(di)
  let start = s.trackedState(0).position
  drive84(s, 1, 1)
  for i in 0 ..< 240 * 2: s.step(h)
  let moved = float(length(s.trackedState(0).position - start))
  echo &"Sleep/wake {$T}: slept={slept}, moved after wake={moved:.4f} m"
  gate(slept and moved > 1.0, "sleeping tracked vehicle wakes on drive command")


proc selected84(name: string): bool =
  ## Local diagnostic selection through S84_ONLY, e.g. S84_ONLY=2,3. Default: all gates.
  let only = getEnv("S84_ONLY")
  if only.len == 0: return true
  for item in only.split(','):
    if item == name: return true

proc runSelected84[P: SomeFloat](name: string) =
  case name
  of "1": traction84[P]()
  of "2": drawbar84[P]()
  of "3": sinkage84[P]()
  of "4":
    turning84[P]()
    pivotGate84[P](true)
  of "5": slope84[P]()
  of "6": ledger84[P]()
  of "7": sweep84[P]()
  of "8": determinism84[P]()
  of "9": dynamicGround84[P]()
  else: quit(2)

template precisionTests84(P: typedesc; excluded: string) =
  if (getEnv("S84_PRECISION").len == 0 or getEnv("S84_PRECISION") != excluded):
    if selected84("1"):
      test "S84-1 traction " & $P: runSelected84[P]("1")
    if selected84("2"):
      test "S84-2 drawbar " & $P: runSelected84[P]("2")
    if selected84("3"):
      test "S84-3 sinkage and towing " & $P: runSelected84[P]("3")
    if selected84("4"):
      test "S84-4 turning " & $P: runSelected84[P]("4")
    if selected84("5"):
      test "S84-5 slopes " & $P: runSelected84[P]("5")
    if selected84("6"):
      test "S84-6 ledger " & $P: runSelected84[P]("6")
    if selected84("7"):
      test "S84-7 adversarial sweep " & $P: runSelected84[P]("7")
    if selected84("8"):
      test "S84-8 determinism and snapshots " & $P: runSelected84[P]("8")
    if selected84("9"):
      test "dynamic ground and sleep " & $P: runSelected84[P]("9")

suite "Build Slice 84 tracked vehicles":
  precisionTests84(float64, "f32")
  precisionTests84(float32, "f64")

# Sharded file (Slice 85): nothing may print outside test blocks on success, so the
# failure count is reported only when nonzero; any failed gate still exits 1.
if failures84 > 0:
  echo &"Slice 84 failed checks: {failures84}"
  quit(1)
