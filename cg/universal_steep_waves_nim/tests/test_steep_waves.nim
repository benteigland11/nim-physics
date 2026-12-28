import std/[unittest, math]
import ../src/steep_waves_lib

suite "universal-steep-waves-nim — Stokes-5 (Fenton 1985)":
  test "external raschii 2.0.0 fixture rows (f64 <= 1e-10, f32 <= 1e-4)":
    const Fixtures = [
      (5.0, 12.73, 100.0, 13.0, 0.8, 0.7, 10.6379287432633, 15.9835375870467, 10.9835375870467, 2.1628614663643, 0.654320884575728),
      (10.0, 47.75, 100.0, 13.0, 0.8, 0.7, 13.1017666543621, 53.6565313588635, 43.6565313588635, 2.00769142412304, 0.495812730480689),
      (2.0, 159.15, 100.0, 13.0, 0.8, 0.7, 12.5199279909293, 160.181581293866, 158.181581293866, 0.102314937633327, 0.0278948046235372),
      (3.0, 15.0, 80.0, 21.5, 0.65, 1.3, 10.2832519868153, 16.682651743296, 13.682651743296, 0.849815080675307, 0.447103999702648),
      (8.0, 30.0, 120.0, 47.0, 0.9, 2.4, 13.4688872044219, 34.6177602777301, 26.6177602777301, 1.79064738376147, 1.68017255780791),
      (12.0, 100.0, 150.0, 33.0, 0.75, 0.5, 15.7912971288358, 106.818990478635, 94.8189904786354, 0.641512939557171, 1.13196727555742),
      (1.5, 25.0, 50.0, 11.0, 0.5, 3.1, 8.85853924707179, 25.7862990969921, 24.2862990969921, -0.0858637225560908, -0.144782293772236)
    ]
    for row in Fixtures:
      let (H, d, L, xp, zf, t, cRef, e0Ref, ehRef, uRef, vRef) = row
      let w64 = initStokes5FromLength[float64](H, d, L)
      check abs(w64.c - cRef) / abs(cRef) < 1e-10
      check abs(stokesEta(w64, 0.0, 0.0) - e0Ref) / abs(e0Ref) < 1e-10
      check abs(stokesEta(w64, L * 0.5, 0.0) - ehRef) / abs(ehRef) < 1e-10
      let (u64, v64) = stokesVel(w64, xp, d * zf, t)
      check abs(u64 - uRef) / max(1e-6, abs(uRef)) < 1e-10
      check abs(v64 - vRef) / max(1e-6, abs(vRef)) < 1e-10

      let w32 = initStokes5FromLength[float32](float32(H), float32(d), float32(L))
      check abs(float64(w32.c) - cRef) / abs(cRef) < 1e-4
      check abs(float64(stokesEta(w32, 0.0'f32, 0.0'f32)) - e0Ref) / abs(e0Ref) < 1e-4
      let (u32, v32) = stokesVel(w32, float32(xp), float32(d * zf), float32(t))
      check abs(float64(u32) - uRef) / max(1e-6, abs(uRef)) < 1e-4
      check abs(float64(v32) - vRef) / max(1e-6, abs(vRef)) < 1e-4

  test "period solver round-trip and Stokes 1st vs 2nd current definitions":
    let w1 = initStokes5FromLength[float64](6.0, 35.0, 100.0, scEulerian, 0.5)
    let w1FromT = initStokes5FromPeriod[float64](6.0, 35.0, w1.period, scEulerian, 0.5)
    check abs(w1FromT.wavelength - 100.0) < 1e-9
    check abs(w1FromT.c - w1.c) < 1e-9

    let w2 = initStokes5FromLength[float64](6.0, 35.0, 100.0, scMassTransport, 0.0)
    check w2.uEulerian < 0.0 # return current cancels positive Stokes drift
    let w2FromT = initStokes5FromPeriod[float64](6.0, 35.0, w2.period, scMassTransport, 0.0)
    check abs(w2FromT.wavelength - 100.0) < 1e-9

  test "kinematic & Bernoulli BC residuals converge at O(eps^6) and analytic accel matches FD":
    let L = 100.0
    let d = 3.0 * L / (2.0 * PI)
    var prevK, prevB = 0.0
    for eps in [0.1, 0.05, 0.025]:
      let H = 2.0 * eps / (2.0 * PI / L)
      let w = initStokes5FromLength[float64](H, d, L)
      var kinMax = 0.0
      var bMin = Inf
      var bMax = -Inf
      for i in 0 ..< 256:
        let x = L * float64(i) / 256.0
        let et = stokesEta(w, x, 0.0)
        let ex = stokesEtaSlope(w, x, 0.0)
        let (u, v) = stokesVel(w, x, et, 0.0)
        kinMax = max(kinMax, abs((u - w.c) * ex - v) / w.c)
        let bb = 0.5 * ((u - w.c) * (u - w.c) + v * v) + w.g * et
        bMin = min(bMin, bb)
        bMax = max(bMax, bb)
      let bern = (bMax - bMin) / (w.g / w.k)
      if prevK > 0.0:
        check log2(prevK / kinMax) >= 5.7
        check log2(prevB / bern) >= 5.7
      prevK = kinMax
      prevB = bern

    let w = initStokes5FromLength[float64](6.0, 40.0, 100.0)
    let dt = 1e-6
    let (uP, vP) = stokesVel(w, 17.0, 32.0, 1.0 + dt)
    let (uM, vM) = stokesVel(w, 17.0, 32.0, 1.0 - dt)
    let (ax, ay) = stokesAccel(w, 17.0, 32.0, 1.0)
    check abs(ax - (uP - uM) / (2.0 * dt)) < 1e-7
    check abs(ay - (vP - vM) / (2.0 * dt)) < 1e-7

  test "bed impermeability and surface pDyn consistency":
    let w = initStokes5FromLength[float64](5.0, 25.0, 90.0)
    let (_, vBed) = stokesVel(w, 12.3, 0.0, 0.4)
    check abs(vBed) <= 1e-12
    let eta0 = stokesEta(w, 0.0, 0.0)
    let pDyn0 = stokesPressureDyn(w, 0.0, eta0, 0.0, 1025.0)
    check abs(pDyn0 - 1025.0 * w.g * (eta0 - w.depth)) < 1e-9

suite "universal-steep-waves-nim — Gerstner (1802)":
  test "exactness: dynamic BC, Jacobian, 100T orbit, mean eta, damped inversion, pressure":
    let L = 100.0
    for krsTarget in [0.157, 0.446, 0.95]:
      let H = 2.0 * krsTarget / (2.0 * PI / L)
      let w = initGerstner[float64](H, L, 0.0)
      var dynMax = 0.0
      for i in 0 ..< 200:
        let a = L * float64(i) / 200.0
        let th = w.k * a - w.omega * 1.234
        let xa = 1.0 - w.k * w.rs * cos(th)
        let ya = -w.k * w.rs * sin(th)
        let (_, _, ax, ay) = gerstnerLabelVelAcc(w, a, 0.0, 1.234)
        dynMax = max(dynMax, abs(ax * xa + (ay + w.g) * ya) / (w.g * sqrt(xa * xa + ya * ya)))
      check dynMax <= 1e-12

      let (x0, y0) = gerstnerPos(w, 7.0, -2.0, 0.0)
      let (x1, y1) = gerstnerPos(w, 7.0, -2.0, 100.0 * w.period)
      check abs(x1 - x0) + abs(y1 - y0) <= 1e-9

      var meanEta = 0.0
      for i in 0 ..< 2000:
        meanEta += gerstnerEta(w, L * (float64(i) + 0.5) / 2000.0, 0.3)
      meanEta /= 2000.0
      check abs(meanEta) <= 1e-10 * H

      for b in [-0.001, -0.5, -5.0, -40.0]:
        for i in 0 ..< 25:
          let a = L * float64(i) / 25.0
          let (x, y) = gerstnerPos(w, a, b, 2.0)
          let (aa, bb, iters) = gerstnerInvert(w, x, y, 2.0)
          check abs(aa - a) + abs(bb - b) <= 1e-9
          check iters <= 12

      # Label-space pressure gradient check: dp/db = -rho * (a + g*yhat) . dX/db
      let b0 = -3.0
      let db = 1e-6
      let rho = 1025.0
      let dpdb = (gerstnerPressure(w, b0 + db, rho) - gerstnerPressure(w, b0 - db, rho)) / (2.0 * db)
      let th = w.k * 11.0 - w.omega * 0.5
      let rb = w.rs * exp(w.k * b0)
      let xb = -w.k * rb * sin(th)
      let yb = 1.0 + w.k * rb * cos(th)
      let (_, _, ax, ay) = gerstnerLabelVelAcc(w, 11.0, b0, 0.5)
      let rhs = -rho * (ax * xb + (ay + w.g) * yb)
      check abs(dpdb - rhs) / abs(rhs) < 1e-6

  test "steepValidity checks and degenerate H = 0":
    let vOk = steepValidity(5.0, 100.0, 30.0)
    check vOk.stokes5Ok and vOk.gerstnerOk
    let vBad = steepValidity(20.0, 100.0, 30.0)
    check not vBad.stokes5Ok and vBad.gerstnerOk
    let vZero = steepValidity(0.0, 100.0, 30.0)
    check vZero.stokes5Ok and vZero.gerstnerOk
    let w0 = initStokes5FromLength[float64](0.0, 30.0, 100.0)
    check stokesEta(w0, 5.0, 1.0) == 30.0
    check stokesVel(w0, 5.0, 20.0, 1.0) == (0.0, 0.0)
    let g0 = initGerstner[float64](0.0, 100.0, 0.0)
    check gerstnerEta(g0, 5.0, 1.0) == 0.0
