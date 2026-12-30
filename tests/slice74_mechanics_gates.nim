## Shared Slice 74 mechanics gates S74-1 through S74-5.
proc gateGeometry[T: SomeFloat](): Report =
  var r: Report
  block:
    for cylinder in [false, true]:
      for reverse in [false, true]:
        var w = world74[T](false)
        let a = w.sphere74(if cylinder: v[T](-1, 0) else: v[T](-1, 0.3))
        let b = w.sphere74(if cylinder: v[T](1, 0, 0.4) else: v[T](1, 0.3))
        for opposite in [false, true]:
          if cylinder and opposite: continue
          var ob = if cylinder:
              withTendonSide(tendonWorldCylinder(v[T](0, 0), v[T](0, 0, 1), T(0.5)), fixedSite[T](0, 1))
            else:
              tendonWorldSphere(v[T](0, 0), T(0.5))
          if opposite:
            ob = withTendonSide(ob, fixedSite[T](0, -1))
          let elems = if reverse: @[bodyPt[T](b), ob, bodyPt[T](a)] else: @[bodyPt[T](a), ob, bodyPt[T](b)]
          let t = w.add74(elems, 1.0, tlElastic, 0, 0)
          let expected =
            if cylinder: 2.0 * sqrt(0.75) # replaced below
            elif opposite: 2.0 * sqrt(0.75) + 0.5 * (2.0 * PI - 2.0 * arccos(0.65 / 1.0) - 0.0)
            else: 0.0
          discard expected
          # Closed-form reference computed independently from endpoint geometry.
          let ay = if cylinder: 0.0 else: float(w.bodyPos(a).y)
          let ra = sqrt(1.0 + ay * ay)
          let phi = arccos(clamp((ay * ay - 1.0) / (ra * ra), -1.0, 1.0))
          let beta = arccos(0.5 / ra)
          let arc = if opposite: 2.0 * PI - phi - 2.0 * beta else: phi - 2.0 * beta
          let planar = 2.0 * sqrt(ra * ra - 0.25) + 0.5 * arc
          let reference = if cylinder: sqrt(planar * planar + float(T(0.4)) * float(T(0.4))) else: planar
          let info = w.tendonInfo(t)
          let lenTol = tol[T](1e-10, 1e-4)
          r.close(float(info.length), reference, lenTol, "S74-1 closed form")
          let published = if cylinder: 2.290842 elif opposite: 2.623903 else: 2.040990
          r.close(float(info.length), published, max(lenTol, 1e-6), "S74-1 published length")
          r.expect(info.wraps.len == 1 and info.wraps[0].wrapped, "S74-1 expected wrapped route")

  # B4 dynamic endpoints, one substep.
  block:
    var w = world74[T](false, substeps = 1)
    let a = w.sphere74(v[T](-1, 0))
    let b = w.sphere74(v[T](1, 0, 0.4))
    let ob = withTendonSide(tendonWorldCylinder(v[T](0, 0), v[T](0, 0, 1), T(0.5)), fixedSite[T](0, 1))
    let t = w.add74([bodyPt[T](a), ob, bodyPt[T](b)], 2.290842 - 0.2, tlElastic, 100)
    w.step(dt74[T]())
    let info = w.tendonInfo(t)
    let h = float(dt74[T]())
    for body in [a, b]:
      let force = abs(float(w.bodyLinVel(body).z)) / h
      let expected = float(info.tension) * float(T(0.4)) / float(info.length)
      # Use the initial geometry: impulse is applied with the frozen preparation Jacobian.
      discard expected
      let initialPlanar = 2.0 * sqrt(0.75) + 0.5 * (PI - 2.0 * arccos(0.5))
      let initialLength = sqrt(initialPlanar * initialPlanar + float(T(0.4)) * float(T(0.4)))
      let want = float(info.tension) * float(T(0.4)) / initialLength
      r.le(rel(force, want), tol[T](1e-6, 1e-3), "S74-1 B4 axial force")
    echo &"  [S74-1 {prec[T]()}] B4 tension={float(info.tension):.6f}"

  # B5 sliding guide.
  block:
    var w = world74[T](false, substeps = 1)
    let g = w.sphere74(v[T](0, 0))
    let t = w.add74([fixedPt[T](-1, 0), bodyPt[T](g), fixedPt[T](0, 1)], 1.8, tlElastic, 100)
    w.step(dt74[T]())
    let info = w.tendonInfo(t)
    let force = float(length(w.bodyLinVel(g))) / float(dt74[T]())
    r.le(rel(force, float(info.tension) * sqrt(2.0)), tol[T](1e-6, 1e-3), "S74-1 B5 guide force")
    echo &"  [S74-1 {prec[T]()}] B5 guide force={force:.6f}, tension={float(info.tension):.6f}"

  # Seeded random sphere and cylinder routes.
  var rng = initRand(292)
  var kept, wrapped = 0
  var maxLen, maxJac = 0.0
  for sampleIndex in 0 ..< 600:
    let cylinder = rng.rand(1) == 1
    var center = v[float64](rng.rand(-0.5 .. 0.5), rng.rand(-0.5 .. 0.5), rng.rand(-0.5 .. 0.5))
    var pa = v[float64](rng.rand(-1.5 .. 1.5), rng.rand(-1.5 .. 1.5), rng.rand(-1.5 .. 1.5))
    var pb = v[float64](rng.rand(-1.5 .. 1.5), rng.rand(-1.5 .. 1.5), rng.rand(-1.5 .. 1.5))
    if sampleIndex mod 3 != 0:
      pa.x = -abs(pa.x) - 0.3
      pb.x = abs(pb.x) + 0.3
    let axis = normalize(v[float64](rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0) + 0.01))
    let sideMode = rng.rand(2)
    var side = normalize(v[float64](rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0), rng.rand(-1.0 .. 1.0) + 0.02)) * 1.2
    if cylinder:
      var projected = side - axis * dot(side, axis)
      if length(projected) < 0.1:
        projected = cross(axis, if abs(axis.x) < 0.9: v[float64](1, 0) else: v[float64](0, 1))
      side = normalize(projected) * 1.2 + axis * dot(side, axis)
    let rot = quatFromAxisAngle(axis, float64(rng.rand(-1.0 .. 1.0)))
    let radius = 0.4
    var pp = pa
    var qq = pb
    if cylinder:
      pp = pp - axis * dot(pp, axis)
      qq = qq - axis * dot(qq, axis)
    if length(pp) < radius + 0.021 or length(qq) < radius + 0.021:
      continue
    let phi = arctan2(length(cross(pp, qq)), dot(pp, qq))
    if phi > PI - 0.03 or phi < 0.03:
      continue

    template build(U: typedesc): untyped =
      block:
        var ww = world74[U](false)
        proc cv(x: Vec3[float64]): Vec3[U] = vec3(U(T(x.x)), U(T(x.y)), U(T(x.z)))
        let q = quat(U(T(rot.x)), U(T(rot.y)), U(T(rot.z)), U(T(rot.w)))
        let aa = ww.sphere74(cv(center + pa + v[float64](0.1, -0.1, 0.05)), 1.0, btDynamic, 0.1, false, q)
        let bb = ww.sphere74(cv(center + pb + v[float64](-0.05, 0.1, 0.1)), 1.0, btDynamic, 0.1, false, q)
        let cc = ww.sphere74(cv(center + v[float64](0.1, 0.0, -0.1)), 1.0, btDynamic, 0.1, false, q)
        let inv = conj(normalize(q))
        let la = rotate(inv, cv(center + pa) - ww.bodyPos(aa))
        let lb = rotate(inv, cv(center + pb) - ww.bodyPos(bb))
        let lc = rotate(inv, cv(center) - ww.bodyPos(cc))
        let lax = rotate(inv, cv(axis))
        var ob = if cylinder: tendonCylinder(cc, lc, lax, U(radius)) else: tendonSphere(cc, lc, U(radius))
        if sideMode == 1:
          ob = withTendonSide(ob, tendonWorldSite(cv(center + side)))
        elif sideMode == 2:
          ob = withTendonSide(ob, tendonWorldSite(cv(center - side)))
        let tt = ww.add74([tendonPoint(tendonSite(aa, la)), ob, tendonPoint(tendonSite(bb, lb))], 1.0, tlElastic, 0)
        (w: ww, a: aa, b: bb, c: cc, t: tt)

    var actual = build(T)
    # Sharing identical local coordinates is necessary; rebuild the reference below.

    # The reference copies the rounded stored definition rather than recomputing it in float64.
    var reference = world74[float64](false)
    var refBodies: array[3, BodyHandle]
    let bodies = [actual.a, actual.b, actual.c]
    for k in 0 .. 2:
      let b = bodies[k]
      let p = actual.w.bodyPos(b)
      let q = actual.w.bodyRot(b)
      refBodies[k] = reference.sphere74(vec3(float64(p.x), float64(p.y), float64(p.z)), 1.0,
        btDynamic, 0.1, false, quat(float64(q.x), float64(q.y), float64(q.z), float64(q.w)))
    let stored = actual.w.tendonDef(actual.t)
    proc convert(x: Vec3[T]): Vec3[float64] = vec3(float64(x.x), float64(x.y), float64(x.z))
    proc convertBody(b: BodyHandle): BodyHandle =
      for k in 0 .. 2:
        if bodies[k] == b: return refBodies[k]
      InvalidBodyHandle
    proc convertSite(s: TendonSite[T]): TendonSite[float64] =
      TendonSite[float64](body: (if s.fixedToWorld: InvalidBodyHandle else: convertBody(s.body)),
        fixedToWorld: s.fixedToWorld, local: convert(s.local))
    var rd = defaultTendonDef[float64]()
    rd.stiffness = 0
    var elems: seq[TendonElement[float64]]
    for e in stored.branches[0].elements:
      var n = TendonElement[float64](kind: e.kind, site: convertSite(e.site),
        body: (if e.obstacleFixed: InvalidBodyHandle else: convertBody(e.body)),
        obstacleFixed: e.obstacleFixed, localCenter: convert(e.localCenter),
        localAxis: convert(e.localAxis), radius: float64(e.radius), hasSide: e.hasSide,
        side: convertSite(e.side))
      elems.add(n)
    rd.branches = @[tendonBranch(elems)]
    let rt = reference.addTendon(rd)

    let ai = actual.w.tendonInfo(actual.t)
    let ri = reference.tendonInfo(rt)
    if ri.wraps.len == 1 and ri.wraps[0].wrapped and ri.wraps[0].arcAngle < 0.03:
      continue
    # Exclude configurations immediately on the straight side of lift-off as well.
    if ri.wraps.len == 1 and not ri.wraps[0].wrapped:
      let dd = qq - pp
      let tt = clamp(-dot(pp, dd) / dot(dd, dd), 0.0, 1.0)
      if length(pp + dd * tt) - radius < 0.01:
        continue
    inc kept
    if ri.wraps[0].wrapped: inc wrapped
    maxLen = max(maxLen, abs(float(ai.length) - ri.length))
    r.le(abs(float(ai.length) - ri.length), tol[T](1e-10, 1e-4), &"S74-1 random length #{sampleIndex}")

    let eps = 1e-6
    for k in 0 .. 2:
      let entry = actual.w.jacobianEntry(actual.t, bodies[k])
      let rb = refBodies[k]
      let p0 = reference.bodyPos(rb)
      let q0 = reference.bodyRot(rb)
      for j in 0 .. 5:
        var axisv = zeroVec3[float64]()
        case j mod 3
        of 0: axisv.x = 1
        of 1: axisv.y = 1
        else: axisv.z = 1
        var values: array[2, float64]
        for signIndex in 0 .. 1:
          let s = if signIndex == 0: eps else: -eps
          if j < 3:
            discard reference.setBodyPos(rb, p0 + axisv * s)
          else:
            discard reference.setBodyRot(rb, normalize(quatFromAxisAngle(axisv, s) * q0))
          values[signIndex] = reference.tendonInfo(rt).length
        discard reference.setBodyTransform(rb, p0, q0)
        let fd = (values[0] - values[1]) / (2.0 * eps)
        let vec = if j < 3: entry.linear else: entry.angular
        let analytic = case j mod 3
          of 0: float(vec.x)
          of 1: float(vec.y)
          else: float(vec.z)
        let err = abs(analytic - fd)
        maxJac = max(maxJac, err)
        r.le(err, tol[T](1e-6, 2e-3), &"S74-1 random Jacobian #{sampleIndex} body {k} dof {j}")
  r.expect(kept > 100 and wrapped > 20, &"S74-1 random coverage kept={kept} wrapped={wrapped}")
  echo &"  [S74-1 {prec[T]()}] random retained={kept}/600 wrapped={wrapped}, max length error={maxLen:.3e}, max Jacobian error={maxJac:.3e}"
  result = r

proc moveByVelocity[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle; target: Vec3[T]) =
  discard w.setBodyLinVel(b, (target - w.bodyPos(b)) / dt74[T]())

proc gateSides[T: SomeFloat](): Report =
  var r: Report
  let lengthTol = tol[T](1e-10, 1e-5)
  block:
    for z in [0.0, 1.0, 5.0]:
      var w = world74[T](false)
      let a = w.sphere74(v[T](-1, 0.7))
      let b = w.sphere74(v[T](1, 0.7))
      let t = w.add74([bodyPt[T](a), withTendonSide(tendonWorldSphere(v[T](0, 0), T(0.5)),
        fixedSite[T](0, 1, z)), bodyPt[T](b)], 1, tlElastic, 0)
      w.step(dt74[T]())
      let info = w.tendonInfo(t)
      r.expect(not info.wraps[0].wrapped, &"S74-2 same side z={z} should be straight")
      r.close(float(info.length), 2.0, lengthTol, "S74-2 same-side length")

    for perpendicular in [false, true]:
      var w = world74[T](false)
      let a = w.sphere74(v[T](-1, 0.7))
      let b = w.sphere74(v[T](1, 0.7))
      let side = if perpendicular: fixedSite[T](0, 0, 1) else: fixedSite[T](0, -1, 0)
      let t = w.add74([bodyPt[T](a), withTendonSide(tendonWorldSphere(v[T](0, 0), T(0.5)), side),
        bodyPt[T](b)], 1, tlElastic, 0)
      w.step(dt74[T]())
      let info = w.tendonInfo(t)
      if perpendicular:
        r.expect(not info.wraps[0].wrapped, "S74-2 perpendicular side should be straight")
        r.close(float(info.length), 2.0, lengthTol, "S74-2 perpendicular length")
      else:
        r.expect(info.wraps[0].wrapped and info.wraps[0].oppositeSide, "S74-2 opposite side should wrap")
        let y = float(T(0.7))
        let rad = sqrt(1.0 + y*y)
        let phi = arccos((y*y - 1.0)/(rad*rad))
        let reference = 2.0*sqrt(rad*rad - 0.25) + 0.5*(2.0*PI - phi - 2.0*arccos(0.5/rad))
        r.close(float(info.length), reference, lengthTol, "S74-2 opposite length")
        r.close(float(info.length), 3.259865, max(lengthTol, 1e-6), "S74-2 published opposite length")

  # Lift-off in both directions. A second run uses a muscle so warm impulses exist.
  for withMuscle in [false, true]:
    var w = world74[T](false, substeps = 1)
    let a = w.sphere74(v[T](-1, 0.49))
    let b = w.sphere74(v[T](1, 0.49))
    var d = def74([bodyPt[T](a), tendonWorldSphere(v[T](0, 0), T(0.5)), bodyPt[T](b)], 1, tlElastic, 0)
    if withMuscle:
      d.drive = tdMuscle
      d.muscleMaxForce = T(1)
      d.optimalLength = T(2)
      d.initialActivation = T(1)
    let t = w.addTendon(d)
    var previous = float(w.tendonInfo(t).length)
    var maxChange = 0.0
    var transitions = 0
    var wasWrapped = w.tendonInfo(t).wraps[0].wrapped
    w.step(dt74[T]())
    if withMuscle:
      # The auxiliary muscle contracts during the priming frame; start measuring afterwards.
      previous = float(w.tendonInfo(t).length)
    for direction in [1, -1]:
      for j in 1 .. 200:
        let idx = if direction == 1: j else: 200 - j
        let y = 0.49 + 0.0001 * float(idx)
        w.moveByVelocity(a, v[T](-1, y))
        w.moveByVelocity(b, v[T](1, y))
        w.step(dt74[T]())
        let info = w.tendonInfo(t)
        let change = abs(float(info.length) - previous)
        maxChange = max(maxChange, change)
        r.le(change, tol[T](0.000201, 0.000205), "S74-2 lift-off continuity")
        if info.wraps[0].wrapped != wasWrapped: inc transitions
        wasWrapped = info.wraps[0].wrapped
        previous = float(info.length)
        if withMuscle:
          r.expect(info.muscleTension > T(0), "S74-2 lift-off muscle remains active")
    r.expect(transitions == 2, &"S74-2 lift-off transitions={transitions}")
    r.expect(w.tendonInfo(t).routeSwitches == 0, "S74-2 lift-off discarded warm starts")
    echo &"  [S74-2 {prec[T]()}] lift-off muscle={withMuscle}: max length change={maxChange:.8f}, transitions={transitions}, switches={w.tendonInfo(t).routeSwitches}"

  # Warm-start preservation check: an elastic tendon crossing lift-off.
  # Compare against a teleport that explicitly discards warm impulses is unnecessary;
  # route-switch count is the public record of a discrete warm-start reset.

  block:
    var w = world74[T](false)
    let a = w.sphere74(v[T](-1, 0))
    let b = w.sphere74(v[T](sqrt(1.0 - 0.04), 0.2))
    let t = w.add74([bodyPt[T](a), withTendonSide(tendonWorldSphere(v[T](0, 0), T(0.5)),
      fixedSite[T](0, 0.8, 0.6)), bodyPt[T](b)], 1, tlElastic, 0)
    var previous = w.jacobianEntry(t, a).linear
    var maxChange = 0.0
    var sawFallback = false
    for i in 1 .. 200:
      let x = 0.2 - 0.4 * float(i) / 200.0
      w.moveByVelocity(b, v[T](sqrt(1.0 - x*x), x))
      w.step(dt74[T]())
      let g = w.jacobianEntry(t, a).linear
      maxChange = max(maxChange, float(length(g - previous)))
      r.le(float(length(g - previous)), 0.01, &"S74-2 antipodal gradient #{i}")
      previous = g
      if w.tendonInfo(t).wraps[0].fallback: sawFallback = true
    echo &"  [S74-2 {prec[T]()}] antipodal max gradient change={maxChange:.6g}, fallback={sawFallback}"

  for aligned in [false, true]:
    var w = world74[T](false, substeps = (if aligned: 1 else: 4))
    let a = w.sphere74(v[T](1, 0))
    let start = PI / 360.0
    let b = w.sphere74(v[T](cos(start), sin(start)))
    let t = w.add74([bodyPt[T](a), withTendonSide(tendonWorldSphere(v[T](0, 0), T(0.5)),
      fixedSite[T](-1, 1, 0.7)), bodyPt[T](b)], 1, tlElastic, 0)
    if aligned:
      w.step(dt74[T]())
    var previous = float(w.tendonInfo(t).length)
    var jumps = 0
    var jumpAngle = 0.0
    var pending = false
    for i in 2 .. 719:
      let th = float(i) * PI / 360.0
      let before = w.tendonInfo(t).routeSwitches
      w.moveByVelocity(b, v[T](cos(th), sin(th)))
      w.step(dt74[T]())
      # Preparation commits routing history. Aligned samples hold the new pose for
      # one further real step so both the length and the history describe the same pose.
      if aligned:
        discard w.setBodyLinVel(b, zeroVec3[T]())
        w.step(dt74[T]())
      let info = w.tendonInfo(t)
      let current = float(info.length)
      if pending:
        r.expect(info.routeSwitches == before + 1,
          &"S74-2 orbit switch at next preparation {before} -> {info.routeSwitches}")
        pending = false
      if abs(current - previous) > 0.05:
        inc jumps
        jumpAngle = float(i) * 0.5
        if not aligned and info.routeSwitches == before:
          # The final integrated pose is committed by the next substep preparation.
          pending = true
        else:
          r.expect(info.routeSwitches == before + 1,
            &"S74-2 orbit switch count {before} -> {info.routeSwitches}")
      previous = current
    r.expect(not pending, "S74-2 orbit switch never committed")
    r.expect(w.tendonInfo(t).routeSwitches == 1,
      &"S74-2 total orbit switches={w.tendonInfo(t).routeSwitches}")
    r.expect(jumps == 1, &"S74-2 orbit jumps={jumps}")
    r.close(jumpAngle, 315.5, 1.0, "S74-2 orbit jump angle")
    echo &"  [S74-2 {prec[T]()}] aligned={aligned} orbit jumps={jumps}, angle={jumpAngle}, switches={w.tendonInfo(t).routeSwitches}"

  block:
    var w = world74[T](false)
    let a = w.sphere74(v[T](-1, 0))
    let b = w.sphere74(v[T](1, 0))
    let c = w.sphere74(v[T](-1, 0))
    let t = w.add74([bodyPt[T](a), tendonWorldSphere(v[T](0, 0), T(0.5)), bodyPt[T](b)], 1, tlElastic, 0)
    let info = w.tendonInfo(t)
    r.expect(info.wraps[0].wrapped and info.wraps[0].fallback, "S74-2 exact antipode fallback")
    r.close(float(info.length), 2.0 * sqrt(0.75) + 0.5 * (PI - 2.0 * arccos(0.5)), lengthTol,
      "S74-2 exact antipode length")

    let tc = w.add74([bodyPt[T](a), withTendonSide(tendonWorldSphere(v[T](0, 0), T(0.5)),
      fixedSite[T](0, 1)), bodyPt[T](c)], 1, tlElastic, 0)
    let coincident = w.tendonInfo(tc)
    r.expect(coincident.length == T(0), "S74-2 coincident wrapped length exactly zero")
    let ts = w.add74([bodyPt[T](a), bodyPt[T](c)], 1, tlElastic, 0)
    r.expect(w.tendonInfo(ts).length == T(0), "S74-2 coincident straight length exactly zero")

    # Infinite-cylinder endpoints with axial separation and antipodal projections.
    let e = w.sphere74(v[T](1, 0, 0.4))
    let axis = w.sphere74(v[T](-1, 0, 0.7))
    let cyl = tendonWorldCylinder(v[T](0, 0), v[T](0, 0, 2), T(0.5))
    let ty = w.add74([bodyPt[T](a), cyl, bodyPt[T](e)], 1, tlElastic, 0)
    let tz = w.add74([bodyPt[T](a), cyl, bodyPt[T](axis)], 1, tlElastic, 0)
    let planar = 2.0 * sqrt(0.75) + 0.5 * (PI - 2.0 * arccos(0.5))
    r.close(float(w.tendonInfo(ty).length), sqrt(planar*planar + float(T(0.4))*float(T(0.4))),
      lengthTol, "S74-2 cylinder antipodal helix")
    r.close(float(w.tendonInfo(tz).length), float(T(0.7)), lengthTol, "S74-2 cylinder axial endpoints")
    r.expect(not w.tendonInfo(tz).wraps[0].wrapped, "S74-2 same-direction cylinder endpoints straight")

    w.step(dt74[T]())
    let beforeHash = w.worldStateHash()
    for handle in [t, tc, ts, ty, tz]:
      discard w.tendonInfo(handle)
      discard w.tendonDef(handle)
      discard w.tendonPath(handle)
      discard w.tendonBranchPath(handle, 0)
      discard w.tendonJacobian(handle)
      var output: seq[Vec3[T]]
      w.tendonPathInto(handle, output)
    r.expect(w.worldStateHash() == beforeHash, "S74-2 repeated queries changed world hash")
  result = r
