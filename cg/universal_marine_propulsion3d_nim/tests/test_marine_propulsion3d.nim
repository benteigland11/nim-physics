import std/[unittest, math]
import marine_propulsion3d_lib

template suiteBoth(T: typedesc, label: string) =
  suite "marine propulsion kernels [" & label & "]":
    test "B4-70 bollard coefficients and bollard pull":
      let c = fourierCurve(b4_70Coeffs[T]())
      let rho = T(1025)
      let d = T(4)
      let a = evalPropeller(c, T(0), T(1), d, rho)
      let kt = a.thrust / (rho * d^4)
      let kq = a.torque / (rho * d^5)
      check abs(kt - T(0.4451)) < T(5e-5)
      check abs(kq - T(0.06660)) < T(5e-6)
      let b = evalPropeller(c, T(0), T(-1), d, rho)
      let ktr = abs(b.thrust / (rho * d^4))
      let kqr = abs(b.torque / (rho * d^5))
      check abs(ktr - T(0.3471)) < T(5e-5)
      check abs(kqr - T(0.06280)) < T(5e-6)
      let p = evalPropeller(c, T(0), T(2.05), d, rho)
      check abs(p.thrust / T(490.8e3) - T(1)) < T(1e-3)

    test "quadratic KT curve and n = 0 guard":
      let c = kvlcc2L7PropellerCurve[T]()
      let z = evalPropeller(c, T(1), T(0), T(0.216), T(1025))
      check z.thrust == T(0)
      check classify(z.thrust) != fcNan
      let e = evalPropeller(c, T(0), T(17.95), T(0.216), T(1025))
      let kt = e.thrust / (T(1025) * T(17.95)^2 * T(0.216)^4)
      check abs(kt - T(0.2931)) < T(1e-5)

    test "effective wake":
      check abs(effectiveWake(T(0.4), T(0), T(-0.69), T(0)) - T(0.4)) < T(1e-6)
      check effectiveWake(T(0.4), T(0.5), T(-0.69), T(0)) < T(0.4)

    test "bollard rudder inflow and Q1 agreement with MMG expression":
      let c = fourierCurve(b4_70Coeffs[T]())
      let rho = T(1025)
      let d = T(4)
      let eps = T(1.137)
      let kap = T(0.551)
      let eta = T(0.914)
      let w = T(0.39)
      let n = T(2.05)
      let ta = evalPropeller(c, T(0), n, d, rho)
      let ua = rudderSlipstreamUR(T(0), T(0), n, ta.thrust, d, rho, kap, eta, eps, T(0.1))
      check abs(ua - T(5.22866)) < T(1e-4)
      let tr = evalPropeller(c, T(0), -n, d, rho)
      let ur = rudderSlipstreamUR(T(0), T(0), -n, tr.thrust, d, rho, kap, eta, eps, T(0.1))
      check abs(ur - T(-3.76254)) < T(1e-4)
      var maxRel = T(0)
      for i in 1 .. 40:
        let u = T(i) * T(0.5)
        let va = (T(1) - w) * u
        let pr = evalPropeller(c, va, n, d, rho)
        let j = va / (n * d)
        let kt = pr.thrust / (rho * n * n * d^4)
        let mmg = eps * va * sqrt(eta * (T(1) + kap * (sqrt(T(1) + T(8) * kt / (T(PI) * j * j)) - T(1)))^2 + (T(1) - eta))
        let uni = rudderSlipstreamUR(va, va, n, pr.thrust, d, rho, kap, eta, eps, T(0.1))
        maxRel = max(maxRel, abs(uni - mmg) / abs(mmg))
      when T is float64:
        check maxRel < T(1e-12)
      else:
        check maxRel < T(1e-5)

    test "finiteness sweep over four quadrants":
      let c = fourierCurve(b4_70Coeffs[T]())
      var bad = 0
      for ui in -16 .. 16:
        for ni in -12 .. 12:
          for di in -6 .. 6:
            let va = T(ui) * T(0.5)
            let n = T(ni) * T(0.25)
            let pr = evalPropeller(c, va, n, T(4), T(1025))
            let ur = rudderSlipstreamUR(va, va, n, pr.thrust, T(4), T(1025), T(0.5), T(0.6), T(1.09), T(0.1))
            let rd = evalRudderMmg(kvlcc2L7Rudder[T](), T(1025), ur, abs(va), T(0.1), T(0.05), T(di) * T(15) * T(PI) / T(180))
            for x in [pr.thrust, pr.torque, ur, rd.x, rd.y, rd.nPerL, rd.fN]:
              if classify(x) in {fcNan, fcInf, fcNegInf}: inc bad
      check bad == 0

    test "hull and strips":
      let h = kvlcc2L7Hull[T]()
      let f = evalHullMmg(h, T(1025), T(1.179), T(0), T(0))
      let qd = T(0.5) * T(1025) * T(7) * T(0.46) * T(1.179)^2
      check abs(f.x + qd * T(0.022)) < T(1e-3) * qd
      check f.y == T(0)
      let z = evalHullMmg(h, T(1025), T(0), T(0), T(0))
      check z.x == T(0)
      let s = evalCrossFlowStrips(T(1025), T(0.8), T(0.46), T(7), 20, T(0.3), T(0))
      check s.y < T(0)
      check abs(s.n) < T(1e-3)

suiteBoth(float64, "float64")
suiteBoth(float32, "float32")
