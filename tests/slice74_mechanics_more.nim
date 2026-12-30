## Shared Slice 74 mechanics gates S74-3 through S74-5.
proc ly[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle; f = identityFrame[T]()): float =
  float(f.back(w.bodyPos(b)).y)

proc lvy[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle; f = identityFrame[T]()): float =
  float(rotate(conj(f.rot), w.bodyLinVel(b)).y)

proc unilateral(r: var Report; info: auto; label: string) =
  r.expect(info.elasticTension >= 0 and info.hardTension >= 0 and info.muscleTension >= 0 and
           info.tension >= 0, &"{label}: negative unilateral tension {info.elasticTension}, {info.hardTension}, {info.muscleTension}")

proc sphereInertia[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): Vec3[float64] =
  let i = int(w.arena.denseIndex(b))
  let inv = w.arena.sims[i].invInertiaBody
  result = vec3(1.0 / float64(inv.x), 1.0 / float64(inv.y), 1.0 / float64(inv.z))

proc fdv[T: SomeFloat](x: Vec3[T]): Vec3[float64] =
  vec3(float64(x.x), float64(x.y), float64(x.z))

type Momentum = object
  p, angular: Vec3[float64]

func angularMomentum[T: SomeFloat](w: PhysicsWorld[T]; bodies: openArray[BodyHandle]): Momentum =
  for b in bodies:
    if w.bodyType(b) != btDynamic: continue
    let i = int(w.arena.denseIndex(b))
    let inv = w.arena.sims[i].invInertiaBody
    let m = float64(w.bodyMass(b))
    let p = fdv(w.bodyLinVel(b)) * m
    result.p = result.p + p
    let spin = vec3(float64(w.bodyAngVel(b).x) / float64(inv.x),
                    float64(w.bodyAngVel(b).y) / float64(inv.y),
                    float64(w.bodyAngVel(b).z) / float64(inv.z))
    result.angular = result.angular + cross(fdv(w.bodyPos(b)), p) + spin

func kinetic[T: SomeFloat](w: PhysicsWorld[T]; bodies: openArray[BodyHandle]): float64 =
  for b in bodies:
    if w.bodyType(b) != btDynamic: continue
    let i = int(w.arena.denseIndex(b))
    let inv = w.arena.sims[i].invInertiaBody
    let vv = fdv(w.bodyLinVel(b))
    let om = fdv(w.bodyAngVel(b))
    result += 0.5 * float64(w.bodyMass(b)) * dot(vv, vv)
    result += 0.5 * (om.x*om.x/float64(inv.x) + om.y*om.y/float64(inv.y) + om.z*om.z/float64(inv.z))

proc gateElastic[T: SomeFloat](f = identityFrame[T]()): Report =
  var r: Report
  block:
    var w = world74[T](true, f)
    let h = w.hang74(1.0, 1.0, tlElastic, 200, 0.5 * 2.0 * sqrt(200.0 * 2.0), 2.0, f)
    for _ in 1 .. 360: w.step(dt74[T]())
    let info = w.tendonInfo(h.tendon)
    let ext = -w.ly(h.body, f) - 1.0
    r.near74(ext, 0.0981, 0.01, "S74-3 equilibrium extension")
    r.near74(float(info.tension), 19.62, 0.01, "S74-3 equilibrium tension")
    echo &"  [S74-3 {prec[T]()}] equilibrium extension={ext:.7f}, tension={float(info.tension):.7f}"

  for free in [false, true]:
    var errors: array[2, float]
    let expected = if free: 2.054681 else: 1.591549
    var k = 0
    for substeps in [4, 16]:
      var w = world74[T](not free, f, substeps)
      var a, b: BodyHandle
      var bilateral: TendonHandle
      var c: Crossing
      if free:
        a = w.sphere74(f.pt(0, 0), 2.0)
        b = w.sphere74(f.pt(1.01, 0), 3.0)
        # A bilateral fixed tendon lets two free bodies oscillate through equilibrium.
        # A unilateral spatial cable becomes slack after its first contraction.
        let joint = w.addJoint(prismaticJointDef(a, b, zeroVec3[T](), zeroVec3[T](), v[T](1, 0)))
        bilateral = w.addTendon(fixedDef74[T]([term74[T](joint, 1)], 1.0, tlBilateralElastic, 200, 0))
        c.sample(float(w.tendonInfo(bilateral).length) - 1.0, 1.0 / 60.0)
      else:
        let h = w.hang74(1.0981 + 0.01, 1.0, tlElastic, 200, 0, 2.0, f)
        a = h.body
      var info0 = 0.0
      discard info0
      for frame in 1 .. 120:
        w.step(dt74[T]())
        if free:
          c.sample(float(w.tendonInfo(bilateral).length) - 1.0, 1.0 / 60.0)
        else:
          # Downward motion means increasing extension; sample initial value before stepping below.
          c.sample(-w.ly(a, f) - 1.0981, 1.0 / 60.0)
        discard frame
      let freq = c.frequency()
      errors[k] = abs(freq - expected) / expected
      r.le(abs(freq - expected) / max(1.0, expected), tol[T](0.01, 0.015),
        &"S74-3 frequency free={free} substeps={substeps}, actual={freq}")
      echo &"  [S74-3 {prec[T]()}] free={free} substeps={substeps} frequency={freq:.7f} Hz, relative error={errors[k]:.4e}"
      inc k
    r.expect(errors[1] < errors[0] or errors[1] < tol[T](1e-5, 1e-3),
      &"S74-3 frequency convergence free={free}: {errors[0]} -> {errors[1]}")

  block:
    var w = world74[T](false, f)
    let h = w.hang74(0.8, 1.0, tlElastic, 200, 5, 2.0, f)
    discard w.setBodyLinVel(h.body, f.dir(0, 0.2))
    for frame in 1 .. 30:
      w.step(dt74[T]())
      let info = w.tendonInfo(h.tendon)
      r.expect(info.tension == T(0) and info.elasticTension == T(0),
        &"S74-3 slack inward tension at frame {frame}: {info.tension}")
    r.expect(w.ly(h.body, f) > -0.8, "S74-3 slack body moved inward")
  result = r

proc checkHard[T: SomeFloat](w: PhysicsWorld[T]; t: TendonHandle; r: var Report;
                             label: string; maxViolation: var float; feasible = true) =
  let info = w.tendonInfo(t)
  let violation = float(info.length - info.maxLength)
  maxViolation = max(maxViolation, violation)
  if feasible:
    r.le(violation, tol[T](1e-4, 5e-4), &"S74-4 {label} hard violation")
  r.unilateral(info, &"S74-4 {label}")

proc gateHard[T: SomeFloat](f = identityFrame[T]()): Report =
  var r: Report
  let vt = tol[T](0.02, 0.03)
  for sliding in [false, true]:
    var w = world74[T](true, f)
    let a = w.atwood74(3.0, 2.0, sliding, f)
    var mv = 0.0
    for _ in 1 .. 60:
      w.step(dt74[T]())
      w.checkHard(a.tendon, r, "Atwood", mv)
    let va = -w.lvy(a.a, f)
    let vb = w.lvy(a.b, f)
    let tension = float(w.tendonInfo(a.tendon).tension)
    r.near74(va, 1.962, vt, &"S74-4 Atwood velocity sliding={sliding}")
    r.near74(vb, 1.962, vt, &"S74-4 Atwood other velocity sliding={sliding}")
    r.near74(tension, 23.544, vt, &"S74-4 Atwood tension sliding={sliding}")
    echo &"  [S74-4 {prec[T]()}] Atwood sliding={sliding}: velocity={va:.7f}, opposite={vb:.7f}, tension={tension:.7f}, max violation={mv:.3e}"

  block:
    var w = world74[T](true, f)
    let counter = w.guided74(0, -2, 0, 2.5, f)
    let load = w.guided74(3, -2, 0, 4.0, f)
    var d = defaultTendonDef[T]()
    d.law = tlHard
    d.stiffness = T(0)
    d.branches = @[
      tendonBranch([fixedPt(0.0, 0.0, 0.0, f), bodyPt[T](counter)], T(1)),
      tendonBranch([fixedPt(3.0, 0.0, 0.0, f), bodyPt[T](load)], T(2))]
    d.restLength = T(6)
    d.maxLength = T(6)
    let t = w.addTendon(d)
    var mv = 0.0
    for _ in 1 .. 60:
      w.step(dt74[T]())
      w.checkHard(t, r, "block and tackle", mv)
    let vc = -w.lvy(counter, f)
    let vl = w.lvy(load, f)
    r.near74(vc, 1.401429, vt, "S74-4 block and tackle counterweight")
    r.near74(vl, 1.401429 / 2.0, vt, "S74-4 block and tackle load")
    r.near74(vl, vc / 2.0, vt, "S74-4 block and tackle ratio")
    echo &"  [S74-4 {prec[T]()}] B7 counterweight={vc:.7f}, load={vl:.7f}, max violation={mv:.3e}"

  block:
    var w = world74[T](true, f)
    let a = w.atwood74(2.0, 2.0, false, f)
    var mv, displacement = 0.0
    for _ in 1 .. 120:
      w.step(dt74[T]())
      w.checkHard(a.tendon, r, "static pulley", mv)
      displacement = max(displacement, abs(w.ly(a.a, f) + 2.0))
      displacement = max(displacement, abs(w.ly(a.b, f) + 2.0))
    let tension = float(w.tendonInfo(a.tendon).tension)
    r.near74(tension, 19.62, tol[T](0.01, 0.02), "S74-4 static pulley tension")
    r.le(displacement, tol[T](1e-4, 5e-4), "S74-4 static pulley displacement")
    echo &"  [S74-4 {prec[T]()}] static pulley tension={tension:.7f}, displacement={displacement:.3e}"

  block:
    var w = world74[T](true, f)
    let h = w.hang74(0.8, 1.0, tlHard, mass = 1.0, f = f)
    var impulse, mv = 0.0
    for _ in 1 .. 60:
      w.step(dt74[T]())
      w.checkHard(h.tendon, r, "catch", mv)
      impulse += float(w.tendonInfo(h.tendon).meanTension) / 60.0
    let speed = float(length(w.bodyLinVel(h.body)))
    r.near74(impulse, 9.81, vt, "S74-4 catch impulse")
    r.le(speed, tol[T](1e-4, 1e-3), "S74-4 catch final speed")
    echo &"  [S74-4 {prec[T]()}] catch impulse={impulse:.7f}, final speed={speed:.3e}, max violation={mv:.3e}"

  block:
    var w = world74[T](false, f)
    let h = w.hang74(1.02, 1.0, tlHard, mass = 1.0, f = f)
    var mv = 0.0
    for _ in 1 .. 60:
      w.step(dt74[T]())
      w.checkHard(h.tendon, r, "initial violation", mv, false)
    let info = w.tendonInfo(h.tendon)
    let violation = float(info.length - info.maxLength)
    r.le(violation, tol[T](0.001, 0.0015), "S74-4 corrected initial violation")
    echo &"  [S74-4 {prec[T]()}] initial violation after 1 s={violation:.3e}"
  result = r

proc gateFixed[T: SomeFloat](): Report =
  var r: Report
  block:
    var w = world74[T](true)
    let load = w.sphere74(v[T](3, -2), 2.0)
    let prism = w.guide74(load)
    let wheel = w.hinge74(0.5)
    # Separate the wheel spatially is unnecessary: collision filters are disabled.
    let t = w.addTendon(fixedDef74[T]([term74[T](prism, -1), term74[T](wheel.joint, -0.1)],
      1.0, tlHard, offset = 1.0))
    var mv = 0.0
    for _ in 1 .. 60:
      w.step(dt74[T]())
      let info = w.tendonInfo(t)
      mv = max(mv, float(info.length - T(1)))
      r.le(float(info.length - T(1)), tol[T](1e-4, 5e-4), "S74-5 drum violation")
    let acceleration = -float(w.bodyLinVel(load).y)
    let tension = float(w.tendonInfo(t).tension)
    r.near74(acceleration, 0.377308, tol[T](0.02, 0.03), "S74-5 drum acceleration")
    r.near74(tension, 18.865385, tol[T](0.02, 0.03), "S74-5 drum tension")
    r.expect(w.bodyAngVel(wheel.body).z > T(0), "S74-5 drum positive rotation")
    echo &"  [S74-5 {prec[T]()}] drum acceleration={acceleration:.7f}, tension={tension:.7f}, max violation={mv:.3e}"

  block:
    var w = world74[T](false)
    let h = w.hinge74(0.2)
    let plus = w.addTendon(fixedDef74[T]([term74[T](h.joint, 0.05)], 0.9, tlElastic, 100, 0, 1.0))
    let minus = w.addTendon(fixedDef74[T]([term74[T](h.joint, -0.05)], 0.9, tlElastic, 100, 0, 1.0))
    discard w.setBodyRot(h.body, quatFromAxisAngle(v[T](0, 0, 1), T(0.05)))
    var c: Crossing
    c.sample(0.0, 1.0/60.0)
    # Include the initial displacement as the first sample at time zero.
    c = Crossing()
    c.sample(0.05, 1.0/60.0)
    var minTension = Inf
    for _ in 1 .. 720:
      w.step(dt74[T]())
      minTension = min(minTension, min(float(w.tendonInfo(plus).tension), float(w.tendonInfo(minus).tension)))
      let angle = (float(w.tendonInfo(plus).length) - 1.0) / 0.05
      c.sample(angle, 1.0/60.0)
    let freq = c.frequency()
    r.near74(freq, 0.251646, tol[T](0.02, 0.03), "S74-5 antagonistic frequency")
    r.expect(minTension > 0.0, &"S74-5 antagonistic tendons remain taut: {minTension}")
    echo &"  [S74-5 {prec[T]()}] antagonistic frequency={freq:.7f} Hz, minimum tension={minTension:.5f}"

  for direction in [1, -1]:
    var w = world74[T](false)
    let h = w.hinge74(0.5, float(direction) * 4.0, true)
    let t = w.addTendon(fixedDef74[T]([term74[T](h.joint, 1)], 100.0, tlElastic, 0))
    for _ in 1 .. 120: w.step(dt74[T]())
    let angle = float(w.tendonInfo(t).length)
    r.close(angle, float(direction) * 8.0, tol[T](1e-5, 1e-3), "S74-5 unwrapped angle")
    echo &"  [S74-5 {prec[T]()}] motor direction={direction}, unwrapped angle={angle:.8f}"

  block:
    # Off-axis prismatic displacement along X, consistent with Note 294.
    template make(U: typedesc): untyped =
      block:
        var w = world74[U](false)
        let a = w.sphere74(zeroVec3[U]())
        let b = w.sphere74(v[U](0.3, 0.2))
        let j = w.addJoint(prismaticJointDef(a, b, zeroVec3[U](), zeroVec3[U](), v[U](1, 0)))
        let t = w.addTendon(fixedDef74[U]([term74[U](j, 1)], 0.3, tlBilateralElastic, 0))
        (w: w, a: a, b: b, t: t)
    let actual = make(T)
    var reference = make(float64)
    var maxErr = 0.0
    let eps = 1e-6
    for k in 0 .. 1:
      let ab = if k == 0: actual.a else: actual.b
      let rb = if k == 0: reference.a else: reference.b
      let entry = actual.w.jacobianEntry(actual.t, ab)
      let p0 = reference.w.bodyPos(rb)
      for j in 0 .. 5:
        var axis = zeroVec3[float64]()
        case j mod 3
        of 0: axis.x = 1
        of 1: axis.y = 1
        else: axis.z = 1
        var values: array[2, float64]
        for si in 0 .. 1:
          let sign = if si == 0: eps else: -eps
          if j < 3:
            discard reference.w.setBodyPos(rb, p0 + axis * sign)
          else:
            discard reference.w.setBodyRot(rb, quatFromAxisAngle(axis, sign))
          values[si] = reference.w.tendonInfo(reference.t).length
        discard reference.w.setBodyTransform(rb, p0, identityQuat[float64]())
        let fd = (values[0] - values[1]) / (2.0 * eps)
        let vec = fdv(if j < 3: entry.linear else: entry.angular)
        let analytic = case j mod 3
          of 0: vec.x
          of 1: vec.y
          else: vec.z
        maxErr = max(maxErr, abs(analytic - fd))
        r.le(abs(analytic - fd), tol[T](1e-6, 2e-3), &"S74-5 prismatic Jacobian body {k} dof {j}")
    var w = actual.w
    w.step(dt74[T]())
    r.close(float(w.tendonInfo(actual.t).length), 0.3, tol[T](1e-8, 1e-3), "S74-5 prismatic stepped length")
    echo &"  [S74-5 {prec[T]()}] prismatic Jacobian max error={maxErr:.3e}"

  block:
    var w = world74[T](false)
    let a = w.sphere74(v[T](-0.4, 0.2, 0.1), 2.0)
    let b = w.sphere74(v[T](-0.4, 0.2, 0.1), 3.0)
    let j = w.addJoint(hingeJointDef(a, b, zeroVec3[T](), zeroVec3[T](), v[T](0, 0, 1), v[T](0, 0, 1)))
    let t = w.addTendon(fixedDef74[T]([term74[T](j, 1)], 0.7, tlBilateralElastic, 10, 0.5))
    let initial = w.angularMomentum([a, b]).angular
    var maxDrift = 0.0
    var maxMotion = 0.0
    for frame in 1 .. 60:
      w.step(dt74[T]())
      let drift = float(length(w.angularMomentum([a, b]).angular - initial))
      maxDrift = max(maxDrift, drift)
      maxMotion = max(maxMotion, abs(float(w.tendonInfo(t).length)))
      r.le(drift, tol[T](1e-8, 1e-3), &"S74-5 free hinge angular momentum frame {frame}")
    r.expect(maxMotion > 0.1, "S74-5 bilateral tendon drove free hinge")
    echo &"  [S74-5 {prec[T]()}] free hinge angular momentum drift={maxDrift:.3e}, max angle={maxMotion:.5f}"
  result = r
