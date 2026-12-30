import std/[math, unittest]
import tendon3d_lib

proc suiteFor[T: SomeFloat](label: static string) =
  suite label:
    let lt = when T is float32: 1e-4 else: 1e-10
    let jt = when T is float32: 2e-3 else: 1e-6

    test "closed forms, reversal and sides":
      let a = pv(T(-1), T(0.3), T(0))
      let b = pv(T(1), T(0.3), T(0))
      var input = WrapInput[T](a: a, b: b, radius: T(0.5))
      let short = wrappedSegment(input)
      check short.status == psOk and short.wrapped
      check abs(float(short.length) - 2.040990) < max(lt, 1e-6)
      input.hasSide = true
      input.side = pv(T(0), T(-1), T(0))
      let long = wrappedSegment(input)
      check long.wrapped and long.opposite
      check abs(float(long.length) - 2.623903) < max(lt, 1e-6)
      var reverse = input
      reverse.a = b
      reverse.b = a
      check abs(float(wrappedSegment(reverse).length - long.length)) <= lt

      var c = WrapInput[T](a: pv(T(-1), T(0), T(0)), b: pv(T(1), T(0), T(0.4)),
        axis: pv(T(0), T(0), T(1)), radius: T(0.5), cylinder: true)
      let helix = wrappedSegment(c)
      check helix.wrapped
      let y = float(T(0.4))
      let planar = 2.0*sqrt(0.75) + 0.5*(PI-2.0*arccos(0.5))
      let expected = sqrt(planar*planar + y*y)
      check abs(float(helix.length) - expected) <= lt
      c.side = pv(T(0), T(1), T(0))
      c.hasSide = true
      swap(c.a, c.b)
      check abs(float(wrappedSegment(c).length) - expected) <= lt
      let p0 = arcPoint(helix, 0, 8)
      check abs(float(pnorm(pv(p0[0], p0[1], T(0)))) - 0.5) <= lt

      var clear = WrapInput[T](a: pv(T(-1), T(0.7), T(0)), b: pv(T(1), T(0.7), T(0)),
        radius: T(0.5), hasSide: true, side: pv(T(0), T(1), T(0)))
      check not wrappedSegment(clear).wrapped
      check abs(float(wrappedSegment(clear).length) - 2.0) <= lt
      clear.side = pv(T(0), T(-1), T(0))
      check wrappedSegment(clear).opposite

    test "lift-off, degenerate routes and errors":
      let initial = WrapInput[T](a: pv(T(-1), T(0.4999), T(0)), b: pv(T(1), T(0.4999), T(0)),
        radius: T(0.5))
      let wrapped = wrappedSegment(initial)
      var lifted = initial
      lifted.a[1] = T(0.5001)
      lifted.b[1] = T(0.5001)
      lifted.previous = WrapHistory[T](wrapped: wrapped.wrapped, opposite: wrapped.opposite,
        midpoint: wrapped.midpoint)
      let s = wrappedSegment(lifted)
      check wrapped.wrapped and not s.wrapped and not s.switched
      check abs(float(s.length) - float(wrapped.length)) < 0.00001

      var anti = WrapInput[T](a: pv(T(-1), T(0), T(0)), b: pv(T(1), T(0), T(0)), radius: T(0.5))
      let f = wrappedSegment(anti)
      check f.wrapped and f.fallback
      check abs(float(f.length) - (2.0*sqrt(0.75) + 0.5*(PI-2.0*arccos(0.5)))) <= lt

      anti.b = anti.a
      let same = wrappedSegment(anti)
      check same.length == T(0) and pnorm(same.gradA) == T(0)

      anti.b = pv(T(0.1), T(0), T(0))
      check wrappedSegment(anti).status == psInsideObstacle
      anti.b = pv(T(1), T(0), T(0))
      anti.hasSide = true
      anti.side = zeroPv[T]()
      check wrappedSegment(anti).status == psInsideObstacle
      anti.a[0] = T(NaN)
      check wrappedSegment(anti).status == psNonFinite
      check straightSegment(anti.a, anti.b).status == psNonFinite

    test "finite differences and balanced wrenches":
      for cylinder in [false, true]:
        var input = WrapInput[T](a: pv(T(-1), T(0.2), T(0.1)), b: pv(T(1.2), T(0.3), T(0.4)),
          axis: pv(T(0), T(0), T(1)), radius: T(0.5), cylinder: cylinder)
        let s = wrappedSegment(input)
        check s.wrapped
        var refInput = WrapInput[float64](radius: 0.5, cylinder: cylinder, axis: [0.0, 0.0, 1.0])
        for k in 0 .. 2:
          refInput.a[k] = float64(input.a[k])
          refInput.b[k] = float64(input.b[k])
        let eps = 1e-6
        for endpoint in 0 .. 1:
          for k in 0 .. 2:
            var plus = refInput
            var minus = refInput
            if endpoint == 0:
              plus.a[k] += eps
              minus.a[k] -= eps
            else:
              plus.b[k] += eps
              minus.b[k] -= eps
            let fd = (wrappedSegment(plus).length - wrappedSegment(minus).length) / (2.0*eps)
            let gradient = if endpoint == 0: s.gradA[k] else: s.gradB[k]
            check abs(float(gradient) - fd) <= jt

        var ws: seq[Wrench[T]]
        let o = obstacleWrench(s)
        addWrench(ws, 2, o.linear, o.angular)
        addWrench(ws, 0, s.gradA, pcross(input.a, s.gradA))
        addWrench(ws, 1, s.gradB, pcross(input.b, s.gradB))
        var force, torque = zeroPv[T]()
        for wren in ws:
          force = force + wren.linear
          torque = torque + wren.angular
        check ws.len == 3 and ws[0].key == 0 and ws[2].key == 2
        check float(pnorm(force)) <= lt
        check float(pnorm(torque)) <= lt
        addWrench(ws, 0, -s.gradA, -pcross(input.a, s.gradA))
        check ws.len == 3
        check float(pnorm(ws[0].linear)) <= lt
        let straight = straightSegment(input.a, input.b)
        check abs(float(straight.length) - float(pnorm(input.b-input.a))) <= lt

    test "projected elastic and hard impulses":
      let h = T(1) / T(240)
      let wMass = T(1)
      var first = T(0)
      for iteration in 0 ..< 8:
        # Iterate with consistent accumulated impulse and velocity.
        var velocity = T(0.2)
        var accumulated = T(0)
        for _ in 0 .. iteration:
          let n = elasticImpulse(T(0.1), T(200), T(2), velocity, wMass, accumulated, h, false)
          velocity = velocity - wMass * (n - accumulated)
          accumulated = n
        if iteration == 0: first = accumulated
        check accumulated >= T(0)
        let tolerance = when T is float32: 1e-5 else: 1e-12
        check abs(float(accumulated-first)) <= tolerance

      let bilateral = elasticImpulse(T(-0.1), T(200), T(2), T(0), wMass, T(0), h, true)
      check bilateral < T(0)
      check elasticImpulse(T(-0.1), T(200), T(2), T(-1), wMass, T(0.01), h, false) == T(0)
      check elasticImpulse(T(-0.001), T(1000), T(100), T(0.1), wMass, T(0), h, false) == T(0)
      check elasticImpulse(T(0), T(100), T(0), T(1), wMass, T(0), h, false) > T(0)
      check elasticImpulse(T(0), T(0), T(0), T(1), wMass, T(0.2), h, false) == T(0)

      let bias = hardBiased(T(1), T(1), T(1), T(0.2), T(4), h)
      check hardImpulse(T(1), bias, T(1), T(0)) > T(0)
      check hardImpulse(T(-1), hardRelaxed(T(0.9), T(1), T(1), h), T(1), T(0)) == T(0)
      var accumulated = T(0)
      var velocity = T(1)
      for _ in 0 ..< 4:
        let n = hardImpulse(velocity, T(0), T(1), accumulated)
        velocity -= n-accumulated
        accumulated = n
      check abs(float(velocity)) < 1e-6
      check abs(float(elasticEnergy(T(1.1), T(1), T(200))) - 1.0) < (when T is float32: 1e-5 else: 1e-10)
      check elasticEnergy(T(0.9), T(1), T(200)) == T(0)
      check elasticEnergy(T(0.9), T(1), T(200), true) > T(0)

    test "muscle and activation":
      let h = T(1) / T(240)
      var velocity = T(0)
      for _ in 0 ..< 40:
        let m = linearizeMuscle(T(1), velocity, T(500), T(1), T(1), T(0), T(0.45), T(2), T(1.4))
        let n = muscleImpulse(m, velocity, T(10), T(0), h)
        velocity -= T(10)*n
        check n >= T(0)
        check -float(velocity) <= 2.0001
      check -float(velocity) >= 1.98
      let zero = linearizeMuscle(T(1), T(0), T(500), T(0), T(1), T(0), T(0.45), T(2), T(1.4))
      check muscleImpulse(zero, T(0), T(1), T(0.1), h) == T(0)
      let curve = muscleCurve(T(-1), T(2), T(1.4))
      check abs(float(curve.factor) - 1.0/6.0) < 1e-6

      let on = advanceActivation(T(0), T(1), T(0.01), T(0.04), T(0.01))
      check abs(float(on) - (1.0-exp(-1.0))) < (when T is float32: 1e-5 else: 1e-6)
      let off = advanceActivation(on, T(0), T(0.01), T(0.04), T(0.04))
      check abs(float(off) - (1.0-exp(-1.0))*exp(-1.0)) < (when T is float32: 1e-5 else: 1e-6)

    test "repeated evaluation with preallocated output":
      var ws = newSeq[Wrench[T]](3)
      let input = WrapInput[T](a: pv(T(-1), T(0.2), T(0)), b: pv(T(1), T(0.2), T(0)), radius: T(0.5))
      var output = newSeq[PathVec[T]](9)
      when defined(nimAllocStats):
        GC_fullCollect()
        let before = getAllocStats()
      for _ in 0 ..< 1000:
        let s = wrappedSegment(input)
        ws.setLen(0)
        addWrench(ws, 0, s.gradA, zeroPv[T]())
        addWrench(ws, 1, s.gradB, zeroPv[T]())
        let o = obstacleWrench(s)
        addWrench(ws, 2, o.linear, o.angular)
        for k in 0 .. 8: output[k] = arcPoint(s, k, 8)
      when defined(nimAllocStats):
        let after = getAllocStats()
        check $(after - before) == $(before - before)
      check ws.len == 3
      check pfinite(output[8])

suiteFor[float64]("Tendon3D float64")
suiteFor[float32]("Tendon3D float32")
