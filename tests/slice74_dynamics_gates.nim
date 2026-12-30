## Shared Slice 74 dynamics gates S74-6 through S74-10.
func winch74[T: SomeFloat](d: TendonDef[T]; rate = 0.0; limit = 0.0): TendonDef[T] =
  result = d
  result.drive = tdWinch
  result.winchMaxRate = T(1)
  result.winchMaxForce = T(limit)

func muscle74[T: SomeFloat](d: TendonDef[T]; force = 100.0; activation = 1.0; optimal = 1.0): TendonDef[T] =
  result = d
  result.drive = tdMuscle
  result.muscleMaxForce = T(force)
  result.initialActivation = T(activation)
  result.optimalLength = T(optimal)
  result.maxShorteningVel = T(2)

func finite74[T: SomeFloat](x: T): bool = classify(x) notin {fcNan, fcInf, fcNegInf}
func finite74[T: SomeFloat](x: Vec3[T]): bool = finite74(x.x) and finite74(x.y) and finite74(x.z)

proc fingerAngle[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): float =
  let p = w.bodyPos(b)
  arctan2(float(p.y), float(p.x))

proc gateActuation[T: SomeFloat](): Report =
  var r: Report
  var heights: array[2, float]
  var index = 0
  for law in [tlHard, tlElastic]:
    var w = world74[T](true)
    var initial = 2.0
    if law == tlElastic: initial += 19.62 / 400.0
    let b = w.guided74(0, -initial, 0, 2)
    var d = winch74(def74([fixedPt[T](0, 0), bodyPt[T](b)], 2.0, law, 400, 40))
    d.winchMaxRate = T(0.5)
    let t = w.addTendon(d)
    r.expect(w.setTendonWinchTarget(t, T(1.5)), "S74-6 set lift target")
    var overshoot = 0.0
    for frame in 1 .. 120:
      w.step(dt74[T]())
      let rest = float(w.tendonInfo(t).restLength)
      overshoot = max(overshoot, 1.5 - rest)
      if frame == 60:
        r.close(rest, 1.5, tol[T](1e-6, 1e-5), &"S74-6 {law} target reached after 1 s")
    let info = w.tendonInfo(t)
    heights[index] = float(w.bodyPos(b).y)
    inc index
    r.le(overshoot, tol[T](1e-6, 1e-5), &"S74-6 {law} target overshoot")
    r.close(float(info.restLength), 1.5, tol[T](1e-6, 1e-5), &"S74-6 {law} held target")
    r.near74(float(info.tension), 19.62, tol[T](0.01, 0.02), &"S74-6 {law} settled tension")
    r.expect(info.winchWork > T(0), &"S74-6 {law} winch work {info.winchWork}")
    if law == tlHard:
      r.close(float(w.bodyPos(b).y) + initial, 0.5, tol[T](0.002, 0.005), "S74-6 hard lift height")
    echo &"  [S74-6 {prec[T]()}] {law} lift height change={float(w.bodyPos(b).y)+initial:.7f}, y={float(w.bodyPos(b).y):.7f}, tension={float(info.tension):.6f}, work={float(info.winchWork):.6f}"
  r.close(heights[1], heights[0] - 19.62 / 400.0, tol[T](0.002, 0.005), "S74-6 elastic versus hard height")

  block:
    var w = world74[T](false, substeps = 1)
    let b = w.sphere74(v[T](0, -1))
    var d = winch74(def74([fixedPt[T](0, 0), bodyPt[T](b)], 1.0, tlHard))
    d.minRestLength = T(0.8)
    d.maxRestLength = T(1.2)
    let t = w.addTendon(d)
    for direction in [-1, 1]:
      r.expect(w.setTendonWinch(t, T(direction)), "S74-6 bounded winch command")
      var overshoot = 0.0
      for _ in 1 .. 150:
        # Keep the free body on the anchor side so the hard cable does not prevent motion checks.
        w.step(T(1) / T(240))
        let rest = float(w.tendonInfo(t).restLength)
        overshoot = max(overshoot, max(float(T(0.8)) - rest, rest - float(T(1.2))))
      r.le(overshoot, tol[T](1e-6, 1e-5), "S74-6 winch bound overshoot")
      r.close(float(w.tendonInfo(t).restLength), float(if direction < 0: T(0.8) else: T(1.2)),
        tol[T](1e-6, 1e-5), "S74-6 reached winch bound")
    r.expect(not w.setTendonWinchTarget(t, T(1.3)), "S74-6 reject target outside bounds")

  block:
    var w = world74[T](true, substeps = 1)
    let b = w.guided74(0, -(1.0 + 19.62 / 1000.0), 0, 2)
    let t = w.addTendon(winch74(def74([fixedPt[T](0, 0), bodyPt[T](b)], 1.0, tlElastic, 1000, 40), 0, 20))
    for _ in 1 .. 10: w.step(T(1) / T(240))
    r.expect(w.setTendonWinch(t, T(-0.5)), "S74-6 limited winch reel in")
    var firstExcess = -1
    var firstStall = -1
    var peak = 0.0
    for substep in 0 ..< 120:
      let before = w.tendonInfo(t)
      w.step(T(1) / T(240))
      let info = w.tendonInfo(t)
      peak = max(peak, float(info.tension))
      if firstExcess < 0 and info.tension > T(20): firstExcess = substep
      if info.winchStalled and firstStall < 0: firstStall = substep
      if before.tension > T(20):
        r.expect(info.winchStalled and info.restLength == before.restLength,
          &"S74-6 limited winch failed to stop at substep {substep}")
    r.expect(firstExcess >= 0, "S74-6 limited winch reached force limit")
    r.expect(firstStall >= 0 and firstStall <= firstExcess + 1,
      &"S74-6 stall timing excess={firstExcess}, stall={firstStall}")
    r.le(peak, 26.0, "S74-6 limited winch peak tension")
    let beforePay = w.tendonInfo(t).restLength
    r.expect(w.setTendonWinch(t, T(0.5)), "S74-6 limited winch payout command")
    for _ in 1 .. 60: w.step(T(1) / T(240))
    let afterPay = w.tendonInfo(t)
    r.expect(afterPay.restLength > beforePay and not afterPay.winchStalled, "S74-6 payout despite force limit")
    echo &"  [S74-6 {prec[T]()}] limited winch first excess={firstExcess}, first stall={firstStall}, peak={peak:.6f}, payout={float(afterPay.restLength-beforePay):.6f}"

  block:
    var w = world74[T](true)
    let b = w.guided74(0, -1, 0, 2)
    var d = winch74(def74([fixedPt[T](0, 0), bodyPt[T](b)], 1.0, tlElastic, 400, 40))
    d.enableHardLimit = true
    d.maxLength = T(1.05)
    let t = w.addTendon(d)
    let gap = float(d.maxLength) - float(d.restLength)
    var maxGap = 0.0
    for direction in [-1, 1]:
      r.expect(w.setTendonWinch(t, T(float(direction) * 0.5)), "S74-6 combined winch")
      for _ in 1 .. 30:
        w.step(dt74[T]())
        let info = w.tendonInfo(t)
        let change = abs(float(info.maxLength) - float(info.restLength) - gap)
        maxGap = max(maxGap, change)
        r.le(change, tol[T](1e-10, 1e-5), "S74-6 winch hard-limit gap")
    r.expect(w.setTendonRestLength(t, T(0.7)), "S74-6 set combined rest length")
    w.step(dt74[T]())
    let info = w.tendonInfo(t)
    r.le(abs(float(info.maxLength) - float(info.restLength) - gap), tol[T](1e-10, 1e-5),
      "S74-6 manual hard-limit gap")
    echo &"  [S74-6 {prec[T]()}] maximum hard-limit gap change={maxGap:.3e}"

  block:
    var w = world74[T](false, substeps = 1)
    let b = w.sphere74(v[T](1, 0))
    let t = w.addTendon(muscle74(def74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 0), 100, 0))
    r.expect(w.setTendonExcitation(t, T(1)), "S74-6 excite muscle")
    w.step(T(1) / T(100))
    let on = float(w.tendonInfo(t).activation)
    r.close(on, 0.632121, 0.0 + tol[T](1e-6, 1e-5), "S74-6 activation")
    r.expect(w.setTendonExcitation(t, T(0)), "S74-6 deactivate muscle")
    for _ in 1 .. 4: w.step(T(1) / T(100))
    let off = float(w.tendonInfo(t).activation)
    r.close(off, 0.232544, tol[T](1e-6, 1e-5), "S74-6 deactivation")
    echo &"  [S74-6 {prec[T]()}] activation={on:.8f}, deactivation={off:.8f}"

  block:
    var w = world74[T](false, substeps = 1)
    let b = w.sphere74(v[T](1, 0), 0.1)
    let t = w.addTendon(muscle74(def74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 0), 500, 1))
    var maxSpeed = 0.0
    for _ in 1 .. 20:
      w.step(T(1) / T(240))
      let info = w.tendonInfo(t)
      maxSpeed = max(maxSpeed, -float(info.lengthRate))
      r.le(-float(info.lengthRate), tol[T](2.000001, 2.0001), "S74-6 muscle shortening speed")
    let finalSpeed = -float(w.tendonInfo(t).lengthRate)
    r.expect(finalSpeed >= 1.98, &"S74-6 muscle final speed {finalSpeed}")
    echo &"  [S74-6 {prec[T]()}] muscle max shortening speed={maxSpeed:.8f}, final={finalSpeed:.8f}"

  block:
    var w = world74[T](false)
    let anchor = w.anchor74(zeroVec3[T]())
    let finger = w.sphere74(v[T](0.5, 0), 0.2, btDynamic, 0.1, true)
    let stopCenter = v[T](0.5 * cos(0.5) - 0.2 * sin(0.5), 0.5 * sin(0.5) + 0.2 * cos(0.5))
    let obstacle = w.sphere74(stopCenter, 1, btStatic, 0.1, true)
    let j = w.addJoint(hingeJointDef(anchor, finger, zeroVec3[T](), v[T](-0.5, 0),
      v[T](0, 0, 1), v[T](0, 0, 1)))
    let drive = w.addTendon(muscle74(fixedDef74[T]([term74[T](j, -0.1)], 1, tlElastic, 0, 0, 1), 50, 0, 1))
    let passive = w.addTendon(fixedDef74[T]([term74[T](j, 0.1)], 1, tlElastic, 20, 30, 1))
    let initial = w.fingerAngle(finger)
    r.expect(w.setTendonExcitation(drive, T(1)), "S74-6 close finger")
    var penetration = 0.0
    var reached = false
    for frame in 1 .. 120:
      w.step(dt74[T]())
      let distance = float(length(w.bodyPos(finger) - w.bodyPos(obstacle)))
      penetration = max(penetration, 0.2 - distance)
      if distance <= 0.2 + tol[T](0.002, 0.005): reached = true
    let closed = w.fingerAngle(finger)
    r.expect(reached, &"S74-6 finger did not reach obstacle; angle={closed}")
    r.le(penetration, tol[T](0.002, 0.005), "S74-6 finger penetration")
    r.expect(w.setTendonExcitation(drive, T(0)), "S74-6 release finger")
    for _ in 1 .. 120:
      w.step(dt74[T]())
      let distance = float(length(w.bodyPos(finger) - w.bodyPos(obstacle)))
      penetration = max(penetration, 0.2 - distance)
    let opened = w.fingerAngle(finger)
    r.close(opened, initial, 0.1, "S74-6 finger release angle")
    r.le(penetration, tol[T](0.002, 0.005), "S74-6 finger release penetration")
    r.expect(w.isTendonAlive(passive), "S74-6 passive return tendon")
    echo &"  [S74-6 {prec[T]()}] finger closed={closed:.6f}, opened={opened:.6f}, penetration={penetration:.6e}"
  result = r

proc gateDamping[T: SomeFloat](): Report =
  var r: Report
  var cases = 0
  var worst = 0.0
  let dt = T(1) / T(240)
  for speed in [0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 100.0]:
    for c0 in [-0.2, -0.01, -0.001, 0.0, 0.0005, 0.02]:
      var w = world74[T](false, substeps = 1)
      let b = w.sphere74(v[T](1.0 + c0, 0), 1)
      discard w.setBodyLinVel(b, v[T](speed, 0))
      let t = w.add74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 1000, 100)
      proc energy(): float =
        let info = w.tendonInfo(t)
        let c = max(0.0, float(info.length) - float(T(1)))
        let speedNow = fdv(w.bodyLinVel(b))
        0.5 * dot(speedNow, speedNow) + 0.5 * 1000.0 * c * c
      let e0 = energy()
      inc cases
      for frame in 1 .. 60:
        w.step(dt)
        let info = w.tendonInfo(t)
        let gain = (energy() - e0) / e0
        worst = max(worst, gain)
        r.le(gain, tol[T](0.01, 0.02), &"S74-7 energy v={speed} C={c0} frame={frame}")
        r.unilateral(info, &"S74-7 v={speed} C={c0} frame={frame}")
        if speed == 0.1 and c0 == -0.001 and frame == 1:
          r.expect(info.elasticImpulse == T(0) and info.hardImpulse == T(0) and
                   info.muscleImpulse == T(0) and info.tension == T(0), "S74-7 slow slack impulse exactly zero")
  r.expect(cases == 42, "S74-7 case count")
  echo &"  [S74-7 {prec[T]()}] cases={cases}, worst relative energy gain={worst:.6e}"

  block:
    var w = world74[T](false, substeps = 1)
    let b = w.sphere74(v[T](0.9, 0), 1)
    discard w.setBodyLinVel(b, v[T](5, 0))
    var d = def74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 1000, 5)
    d.enableHardLimit = true
    d.maxLength = T(1.02)
    let t = w.addTendon(d)
    var hardSeen = false
    var maxViolation = -Inf
    for frame in 1 .. 60:
      w.step(dt)
      let info = w.tendonInfo(t)
      if info.hardTension > T(0): hardSeen = true
      let violation = float(info.length) - float(d.maxLength)
      maxViolation = max(maxViolation, violation)
      r.le(violation, tol[T](1e-4, 5e-4), &"S74-7 combined violation frame {frame}")
      r.close(float(info.tension), float(info.elasticTension + info.hardTension + info.muscleTension),
        tol[T](1e-10, 1e-4), "S74-7 tension components")
      r.close(float(info.tension), float64(info.elasticTension) + float64(info.hardTension) + float64(info.muscleTension),
        tol[T](1e-10, 1e-4), "S74-7 tension components f64 sum")
      r.unilateral(info, "S74-7 combined")
    r.expect(hardSeen, "S74-7 hard limit never active")
    echo &"  [S74-7 {prec[T]()}] combined maximum violation={maxViolation:.6e}, hard active={hardSeen}"
  result = r

proc gateInvariants[T: SomeFloat](): Report =
  var r: Report
  let cases = ["elastic sphere", "elastic cylinder", "hard sphere", "slack-to-taut cylinder", "winch", "muscle"]
  for ci, name in cases:
    var w = world74[T](false)
    let common = v[T](0.2, -0.1, 0.3)
    var bodies: seq[BodyHandle]
    var t: TendonHandle
    if ci <= 3:
      # Widely separated endpoints and a heavy dynamic obstacle keep the shortest route wrapped.
      let a = w.sphere74(v[T](-3, 0.2), 2)
      let o = w.sphere74(v[T](0, 0), 100, btDynamic, 0.3)
      let b = w.sphere74(v[T](3, 0.2, if ci mod 2 == 1: 0.3 else: 0.0), 1.5)
      bodies = @[a, o, b]
      let ob = if ci mod 2 == 1: tendonCylinder(o, zeroVec3[T](), v[T](0, 0, 1), T(1.5))
               else: tendonSphere(o, zeroVec3[T](), T(1.5))
      let elems = [bodyPt[T](a), ob, bodyPt[T](b)]
      let probe = w.add74(elems, 1, tlElastic, 0)
      let l0 = float(w.tendonInfo(probe).length)
      discard w.removeTendon(probe)
      case ci
      of 0, 1: t = w.add74(elems, l0 - 0.1, tlElastic, 20)
      of 2:
        t = w.add74(elems, l0, tlHard)
        discard w.setBodyLinVel(a, v[T](-0.2, 0))
        discard w.setBodyLinVel(b, v[T](0.2, 0))
      else:
        t = w.add74(elems, l0 + 0.02, tlElastic, 20)
        discard w.setBodyLinVel(a, v[T](-0.2, 0))
        discard w.setBodyLinVel(b, v[T](0.2, 0))
      for body in bodies:
        discard w.setBodyLinVel(body, w.bodyLinVel(body) + common)
    else:
      let a = w.sphere74(v[T](-0.5, 0.2, 0), 2)
      let b = w.sphere74(v[T](0.5, 0.2, 0.2), 1)
      bodies = @[a, b]
      discard w.setBodyLinVel(a, common)
      discard w.setBodyLinVel(b, common)
      let l0 = float(length(w.bodyPos(b) - w.bodyPos(a)))
      var d = def74([bodyPt[T](a), bodyPt[T](b)], l0, tlElastic, 50)
      if ci == 4:
        d = winch74(d)
        t = w.addTendon(d)
        r.expect(w.setTendonWinchTarget(t, T(l0 - 0.2)), "S74-8 winch target")
      else:
        d.stiffness = T(0)
        t = w.addTendon(muscle74(d, 10, 1, l0))

    var totalMass = 0.0
    var pScale = 0.0
    var angularScale = 0.0
    for b in bodies:
      let m = float(w.bodyMass(b))
      totalMass += m
      pScale += m * float(length(w.bodyLinVel(b)))
      let inertia = w.sphereInertia(b)
      angularScale += float(length(w.bodyPos(b))) * m * float(length(w.bodyLinVel(b))) +
                      inertia.x * float(length(w.bodyAngVel(b)))
    pScale = max(1.0, pScale)
    let initial = w.angularMomentum(bodies)
    angularScale += 2.0 * pScale * float(length(initial.p / totalMass))
    angularScale = max(1.0, angularScale)
    let e0 = w.kinetic(bodies) + float(w.tendonInfo(t).elasticEnergy)
    let k0 = w.kinetic(bodies)
    # Compute relative energy directly to avoid cancellation from common translation.
    var relative = 0.0
    let centerVelocity = initial.p / totalMass
    for b in bodies:
      let dv = fdv(w.bodyLinVel(b)) - centerVelocity
      let i = int(w.arena.denseIndex(b))
      let inv = w.arena.sims[i].invInertiaBody
      let om = fdv(w.bodyAngVel(b))
      relative += 0.5 * float64(w.bodyMass(b)) * dot(dv, dv) +
                  0.5 * (om.x*om.x/float64(inv.x) + om.y*om.y/float64(inv.y) + om.z*om.z/float64(inv.z))
    let baseScale = relative + float(w.tendonInfo(t).elasticEnergy)
    if ci <= 3:
      r.expect(baseScale > 0.0, &"S74-8 {name} positive initial energy scale")
    else:
      # Active fixtures may start at relative rest; actuator work then supplies the scale.
      r.expect(baseScale >= 0.0, &"S74-8 {name} nonnegative initial energy scale")
    var maxP, maxA, maxE = 0.0
    var wrappedFrames = 0
    var activeFrames = 0
    for frame in 1 .. 120:
      w.step(dt74[T]())
      let info = w.tendonInfo(t)
      let now = w.angularMomentum(bodies)
      let dp = float(length(now.p - initial.p)) / pScale
      let da = float(length(now.angular - initial.angular)) / angularScale
      let work = float(info.winchWork) + float(info.muscleWork)
      let e = w.kinetic(bodies) + float(info.elasticEnergy)
      var scale = baseScale
      var limit = tol[T](0.01, 0.02)
      var change = e - e0
      if ci >= 4:
        scale += abs(float(info.winchWork)) + abs(float(info.muscleWork))
        limit = tol[T](0.02, 0.03)
        change -= work
      r.expect(scale > 0.0, &"S74-8 {name} positive energy scale frame {frame}")
      maxP = max(maxP, dp)
      maxA = max(maxA, da)
      maxE = max(maxE, change / scale)
      r.le(dp, tol[T](1e-9, 1e-3), &"S74-8 {name} linear momentum frame {frame}")
      r.le(da, tol[T](1e-8, 1e-3), &"S74-8 {name} angular momentum frame {frame}")
      r.le(change, limit * scale, &"S74-8 {name} energy frame {frame}")
      r.unilateral(info, &"S74-8 {name}")
      if info.wraps.len > 0 and info.wraps[0].wrapped: inc wrappedFrames
      if info.tension > T(0): inc activeFrames
    if ci <= 3:
      r.expect(wrappedFrames == 120, &"S74-8 {name} wrapped frames={wrappedFrames}")
      r.expect(w.tendonInfo(t).routeSwitches == 0, &"S74-8 {name} route switches")
    r.expect(activeFrames > 0, &"S74-8 {name} tension developed")
    let info = w.tendonInfo(t)
    if ci == 4: r.expect(info.winchWork != T(0), "S74-8 winch work nonzero")
    if ci == 5: r.expect(info.muscleWork > T(0), "S74-8 muscle work positive")
    echo &"  [S74-8 {prec[T]()}] {name}: linear={maxP:.3e}, angular={maxA:.3e}, energy={maxE:.3e}, wrapped={wrappedFrames}, winch work={float(info.winchWork):.5f}, muscle work={float(info.muscleWork):.5f}"
  result = r

proc gateContacts[T: SomeFloat](): Report =
  var r: Report
  for law in [tlElastic, tlHard]:
    let c = runCrane[T](law)
    for f in c.failures: r.expect(false, &"S74-9 {law} crane: {f}")
    r.expect(c.failures.len == 0, &"S74-9 {law} crane completed")
    r.expect(c.maxFloorTension == 0.0, &"S74-9 {law} floor tension exactly zero")
    r.le(c.maxFloorSpeed, tol[T](0.01, 0.02), &"S74-9 {law} floor speed")
    r.le(c.maxPenetration, tol[T](0.002, 0.005), &"S74-9 {law} floor penetration")
    r.close(c.finalHeight, c.liftedHeight, tol[T](0.002, 0.005), &"S74-9 {law} re-lift")
    echo &"  [S74-9 {prec[T]()}] {law} crane lifted={c.liftedHeight:.6f}, floor={c.floorHeight:.6f}, final={c.finalHeight:.6f}, floor tension={c.maxFloorTension:.3e}, floor speed={c.maxFloorSpeed:.3e}, penetration={c.maxPenetration:.3e}"

  for threshold in [5.0, 50.0]:
    var w = world74[T](false)
    let b = w.sphere74(v[T](1.01, 0), 1)
    var d = def74([fixedPt[T](0, 0), bodyPt[T](b)], 1, tlElastic, 1000)
    d.breakForce = T(threshold)
    let t = w.addTendon(d)
    var events = 0
    var released = false
    var releasedFrames = 0
    var p0, vel0: Vec3[T]
    var maxErr = 0.0
    for frame in 1 .. 90:
      w.step(dt74[T]())
      for e in w.tendonBreakEvents():
        inc events
        r.expect(e.tendon == t and e.tension > T(threshold), "S74-9 rupture event contents")
        r.expect(w.brokenTendons().len == 1 and w.brokenTendons()[0] == t, "S74-9 broken tendon list")
      if released:
        inc releasedFrames
        if releasedFrames <= 30:
          let expected = fdv(p0) + fdv(vel0) * (float(releasedFrames) / 60.0)
          let err = float(length(fdv(w.bodyPos(b)) - expected))
          maxErr = max(maxErr, err)
          r.le(err, tol[T](1e-8, 1e-4), &"S74-9 released constant velocity frame {releasedFrames}")
      elif w.tendonInfo(t).broken:
        released = true
        p0 = w.bodyPos(b)
        vel0 = w.bodyLinVel(b)
    r.expect(events == (if threshold == 5.0: 1 else: 0), &"S74-9 rupture events threshold={threshold}: {events}")
    r.expect(w.tendonInfo(t).broken == (threshold == 5.0), "S74-9 rupture state")
    if threshold == 5.0:
      r.expect(releasedFrames >= 30, "S74-9 released duration")
      r.expect(w.brokenTendons().len == 0, "S74-9 broken tendon frame list cleared")
    echo &"  [S74-9 {prec[T]()}] rupture threshold={threshold}: events={events}, released position error={maxErr:.3e}"

  block:
    var w = world74[T](false)
    discard w.createStaticBox(v[T](5, 0.5, 5), v[T](0, -0.5), restitution = T(0.8))
    let b = w.createSphereBody(T(0.25), v[T](0, 0.28), T(1), btDynamic,
      linVel = v[T](0, -2), restitution = T(0.8))
    let t = w.add74([fixedPt[T](0, -2), bodyPt[T](b)], 2.30, tlHard)
    var found = false
    var foundFrame = -1
    var residual = 0.0
    var following = 0.0
    var maxViolation = 0.0
    for frame in 1 .. 120:
      let start = w.tendonInfo(t)
      w.step(dt74[T]())
      let info = w.tendonInfo(t)
      let violation = float(info.length) - float(T(2.30))
      maxViolation = max(maxViolation, violation)
      r.le(violation, tol[T](0.005, 0.01), &"S74-9 restitution violation frame {frame}")
      if not found and info.length >= T(2.30):
        found = true
        foundFrame = frame
        residual = float(info.lengthRate)
      elif found and frame == foundFrame + 1:
        following = float(info.lengthRate)
        if start.length >= T(2.30):
          r.le(following, tol[T](0.01, 0.02), "S74-9 restitution following-frame outward speed")
      r.unilateral(info, "S74-9 restitution")
    r.expect(found, "S74-9 rebounding ball reached tether limit")
    echo &"  [S74-9 {prec[T]()}] restitution first limit frame={foundFrame}, residual outward speed={residual:.6f}, following={following:.6f}, max violation={maxViolation:.3e}"
  result = r

proc gateAdversarial[T: SomeFloat](): Report =
  var r: Report
  var rng = initRand(294)
  var cartesian, additional = 0
  var maxMomentum, maxEnergy, maxHard = 0.0
  var nonfinite = 0

  proc runCase(ratio, initialLength, speed: float; lawIndex: int; frames: int; dt: float; label: string) =
    var w = world74[T](false)
    var direction = vec3(rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0))
    while length(direction) < 0.1:
      direction = vec3(rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0))
    direction = normalize(direction)
    let u = v[T](direction.x, direction.y, direction.z)
    let a = w.sphere74(zeroVec3[T](), 1)
    let b = w.sphere74(v[T](direction.x * initialLength, direction.y * initialLength, direction.z * initialLength), ratio)
    discard w.setBodyLinVel(b, u * T(speed))
    var d: TendonDef[T]
    case lawIndex
    of 0: d = def74([bodyPt[T](a), bodyPt[T](b)], initialLength, tlElastic, 0, 10)
    of 1: d = def74([bodyPt[T](a), bodyPt[T](b)], initialLength, tlElastic, 10)
    of 2: d = def74([bodyPt[T](a), bodyPt[T](b)], initialLength, tlElastic, 1000)
    of 3: d = def74([bodyPt[T](a), bodyPt[T](b)], initialLength, tlElastic, 1e6)
    else: d = def74([bodyPt[T](a), bodyPt[T](b)], initialLength, tlHard)
    # Preserve feasibility using the rounded initial length.
    if lawIndex == 4:
      d.restLength = length(w.bodyPos(b) - w.bodyPos(a))
      d.maxLength = d.restLength
    let t = w.addTendon(d)
    let p0 = w.angularMomentum([a, b]).p
    let ps = max(1.0, ratio * float(length(w.bodyLinVel(b))))
    proc energy(): float =
      let info = w.tendonInfo(t)
      var e = w.kinetic([a, b])
      let extension = float(info.length) - float(d.restLength)
      if extension > 0.0 and d.law == tlElastic:
        e += 0.5 * float(d.stiffness) * extension * extension
      e
    let e0 = energy()
    for frame in 1 .. frames:
      w.step(T(dt))
      let info = w.tendonInfo(t)
      if not finite74(w.bodyPos(a)) or not finite74(w.bodyPos(b)) or
         not finite74(w.bodyLinVel(a)) or not finite74(w.bodyLinVel(b)) or
         not finite74(info.length) or not finite74(info.tension):
        inc nonfinite
        r.expect(false, &"S74-10 {label} non-finite frame {frame}")
        break
      r.unilateral(info, &"S74-10 {label} frame {frame}")
      let drift = float(length(w.angularMomentum([a, b]).p - p0)) / ps
      let gain = (energy() - e0) / e0
      maxMomentum = max(maxMomentum, drift)
      maxEnergy = max(maxEnergy, gain)
      r.le(drift, tol[T](1e-7, 2e-2), &"S74-10 {label} momentum frame {frame}")
      r.le(energy() - e0, tol[T](0.01, 0.02) * e0, &"S74-10 {label} energy frame {frame}")
      if lawIndex == 4:
        let violation = float(info.length) - float(d.restLength)
        maxHard = max(maxHard, violation)
        let limit = if T is float32: max(5e-4, 2e-4 * initialLength) else: max(1e-4, 1e-5 * initialLength)
        r.le(violation, limit, &"S74-10 {label} hard violation frame {frame}")

  for ratio in [1.0, 100.0, 1000.0]:
    for initialLength in [0.01, 1.0, 100.0]:
      for speed in [0.1, 1.0, 10.0, 100.0]:
        for lawIndex in 0 .. 4:
          inc cartesian
          runCase(ratio, initialLength, speed, lawIndex, 30, 1.0/60.0,
            &"ratio={ratio} L={initialLength} speed={speed} law={lawIndex}")
  for lawIndex in 0 .. 4:
    for dt in [1.0/30.0, 1.0/240.0]:
      inc additional
      runCase(100, 1, 10, lawIndex, 30, dt, &"additional law={lawIndex} dt={dt}")
  r.expect(cartesian == 180 and additional == 10, "S74-10 sweep counts")
  r.expect(nonfinite == 0, "S74-10 non-finite count")
  echo &"  [S74-10 {prec[T]()}] cartesian={cartesian}, additional={additional}, non-finite={nonfinite}, max normalized momentum drift={maxMomentum:.3e}, max relative energy gain={maxEnergy:.3e}, max hard violation={maxHard:.3e}"

  for corner in 0 .. 9:
    var w = world74[T](false)
    let names = ["coincident", "near tangency", "antipodes", "inside obstacle", "same body",
                 "all static", "kinematic anchor", "redundant", "closed loop", "abrupt side change"]
    var ts: seq[TendonHandle]
    var bodies: seq[BodyHandle]
    var sideBody: BodyHandle
    case corner
    of 0:
      let a = w.sphere74(zeroVec3[T]())
      let b = w.sphere74(zeroVec3[T]())
      bodies = @[a, b]
      ts.add w.add74([bodyPt[T](a), bodyPt[T](b)], 0.5, tlElastic, 100)
    of 1:
      let a = w.sphere74(v[T](-1, 0.50001))
      let b = w.sphere74(v[T](1, 0.50001))
      bodies = @[a, b]
      ts.add w.add74([bodyPt[T](a), tendonWorldSphere(zeroVec3[T](), T(0.5)), bodyPt[T](b)], 1.9)
    of 2:
      let a = w.sphere74(v[T](-1, 0))
      let b = w.sphere74(v[T](1, 0))
      bodies = @[a, b]
      ts.add w.add74([bodyPt[T](a), tendonWorldSphere(zeroVec3[T](), T(0.5)), bodyPt[T](b)], 2.0)
    of 3:
      let a = w.sphere74(v[T](-1, 0.2))
      let b = w.sphere74(v[T](1, 0.2))
      bodies = @[a, b]
      ts.add w.add74([bodyPt[T](a), tendonWorldSphere(zeroVec3[T](), T(0.5)), bodyPt[T](b)], 1.0)
      discard w.setBodyLinVel(a, v[T](60, 0))
    of 4:
      let a = w.sphere74(zeroVec3[T]())
      bodies = @[a]
      ts.add w.add74([tendonPoint(tendonSite(a, v[T](-0.5, 0))),
                      tendonPoint(tendonSite(a, v[T](0.5, 0)))], 0.5)
    of 5:
      let a = w.sphere74(v[T](-1, 0), 1, btStatic)
      let b = w.sphere74(v[T](1, 0), 1, btStatic)
      bodies = @[a, b]
      ts.add w.add74([bodyPt[T](a), bodyPt[T](b)], 1.0)
    of 6:
      let a = w.sphere74(v[T](-1, 0), 1, btKinematic)
      let b = w.sphere74(v[T](1, 0))
      bodies = @[a, b]
      discard w.setBodyLinVel(a, v[T](-0.2, 0))
      ts.add w.add74([bodyPt[T](a), bodyPt[T](b)], 1.5, tlElastic, 100, 1)
    of 7:
      let a = w.sphere74(v[T](-1, 0))
      let b = w.sphere74(v[T](1, 0))
      bodies = @[a, b]
      for _ in 0 .. 2:
        ts.add w.add74([bodyPt[T](a), bodyPt[T](b)], 2.0, tlHard)
      discard w.setBodyLinVel(b, v[T](1, 0))
    of 8:
      bodies = @[w.sphere74(v[T](0, 0)), w.sphere74(v[T](1, 0)), w.sphere74(v[T](0, 1))]
      ts.add w.add74([bodyPt[T](bodies[0]), bodyPt[T](bodies[1])], 0.8)
      ts.add w.add74([bodyPt[T](bodies[1]), bodyPt[T](bodies[2])], 1.0, tlHard)
      ts.add w.add74([bodyPt[T](bodies[2]), bodyPt[T](bodies[0])], 0.8, tlElastic, 1000, 2)
    else:
      let a = w.sphere74(v[T](-1, 0.7), 1000)
      let b = w.sphere74(v[T](1, 0.7), 1000)
      sideBody = w.sphere74(v[T](0, 1.5), 1, btDynamic)
      bodies = @[a, b]
      ts.add w.add74([bodyPt[T](a), withTendonSide(tendonWorldSphere(zeroVec3[T](), T(0.5)),
        tendonSite(sideBody, zeroVec3[T]())), bodyPt[T](b)], 1.8, tlElastic, 1)
    var faultSeen = false
    var firstSwitches = 0'u32
    for frame in 1 .. 30:
      if corner == 9 and frame == 10:
        firstSwitches = w.tendonInfo(ts[0]).routeSwitches
      if corner == 9 and frame >= 10 and frame <= 12:
        # Move the dynamic side site around the outside of the sphere.
        let waypoints = [v[T](1.5, 1.5), v[T](1.5, -1.5), v[T](0, -1.5)]
        discard w.setBodyLinVel(sideBody, (waypoints[frame - 10] - w.bodyPos(sideBody)) / dt74[T]())
      if corner == 9 and frame == 13:
        discard w.setBodyLinVel(sideBody, zeroVec3[T]())
      let diagnostic = w.tryStep(dt74[T]())
      if not diagnostic.isOk:
        faultSeen = true
        r.expect(corner == 3 and diagnostic.subsystem == nsTendon,
          &"S74-10 {names[corner]} unexpected fault {describe(diagnostic)}")
      for b in bodies:
        r.expect(finite74(w.bodyPos(b)) and finite74(w.bodyLinVel(b)) and finite74(w.bodyAngVel(b)),
          &"S74-10 {names[corner]} finite body frame {frame}")
      for t in ts:
        let info = w.tendonInfo(t)
        r.unilateral(info, &"S74-10 {names[corner]}")
        r.expect(finite74(info.tension), &"S74-10 {names[corner]} finite tension")
        if corner != 3:
          r.expect(info.geometryValid and finite74(info.length), &"S74-10 {names[corner]} valid geometry")
    if corner == 3:
      let info = w.tendonInfo(ts[0])
      r.expect(faultSeen, "S74-10 inside endpoint produces fault")
      r.expect(not info.geometryValid, "S74-10 inside endpoint geometry invalid")
      echo &"  [S74-10 {prec[T]()}] inside endpoint fault={faultSeen}"
    if corner == 9:
      let switches = w.tendonInfo(ts[0]).routeSwitches
      r.expect(switches >= 1, &"S74-10 abrupt side change switches={switches}, intermediate={firstSwitches}")
    if corner in [0, 4, 5]:
      for b in bodies:
        r.le(float(length(w.bodyLinVel(b))), tol[T](1e-10, 1e-5), &"S74-10 {names[corner]} remains stationary")
  echo &"  [S74-10 {prec[T]()}] corner cases=10"
  result = r
