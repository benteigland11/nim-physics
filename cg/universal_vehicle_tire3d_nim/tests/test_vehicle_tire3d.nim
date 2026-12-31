import std/[unittest, math]
import vehicle_tire3d_lib

proc runAllTests[T: SomeFloat]() =
  let tire = defaultPassengerTire[T]()
  let sport = sportTire[T]()

  # 1. Pacejka symmetry, load sensitivity, friction ellipse, Y-up restoring Mz
  let fz0 = tire.fz0
  let oPos = evalPacejkaCombined(tire, fz0, T(0.10), T(0.08), T(0.0))
  let oNeg = evalPacejkaCombined(tire, fz0, T(-0.10), T(-0.08), T(0.0))
  check abs(oPos.fx + oNeg.fx) < T(1e-4)
  check abs(oPos.fy + oNeg.fy) < T(1e-4)
  check abs(oPos.mz + oNeg.mz) < T(1e-4)
  # Y-up restoring aligning torque: positive alpha -> negative fy -> negative mz (+t*fy)
  check oPos.fy < T(0.0)
  check oPos.trail > T(0.0)
  check oPos.mz < T(0.0)

  # Load sensitivity: peak mu decreases with higher load
  let oLow = evalPacejkaCombined(tire, fz0, T(0.12), T(0.0), T(0.0))
  let oHigh = evalPacejkaCombined(tire, T(2.0) * fz0, T(0.12), T(0.0), T(0.0))
  check (oHigh.fx / (T(2.0) * fz0)) < (oLow.fx / fz0)

  # Sport tire has higher lateral stiffness than passenger tire
  let (_, kyPass) = evalPacejkaLinearStiffness(tire, fz0)
  let (_, kySport) = evalPacejkaLinearStiffness(sport, fz0)
  check kySport > kyPass

  # Camber thrust & residual torque
  let oCam = evalPacejkaCombined(tire, fz0, T(0.0), T(0.0), T(0.05))
  check oCam.fy > T(0.0)
  check oCam.mz > T(0.0)

  # 2. Implicit relaxation & wheel-spin braking to rest without chatter
  var st = TireTransientState[T]()
  var w = T(60.0)
  for _ in 0 ..< 240:
    let outT = stepRelaxationAndWheelSpin(
      st, w, tire, fz0, T(15.0), T(0.0), tire.r0, T(1.2), T(0.0), T(0.0), T(4000.0), T(1.0 / 60.0)
    )
    check classify(outT.fx) != fcNan
    check classify(w) != fcNan
  check w == T(0.0)

  # 3. Bekker-Wong-Reece accuracy & saturation guard
  for soil in [apolloLunarSoil[T](), drySandSoil[T](), sandyLoamSoil[T]()]:
    let (z0, _) = bekkerSmallSinkage(soil, T(0.409), T(0.229), T(280.0))
    check z0 > T(0.0)
    let tm = evalBekkerWongReece(soil, T(0.409), T(0.229), T(280.0), T(0.20), T(0.0))
    check not tm.saturated
    let tol = when T is float64: T(1e-9) else: T(1e-3)
    check abs(tm.verticalLoad - T(280.0)) / T(280.0) < tol
    check tm.drawbarPull > T(0.0)

  let tmSat = evalBekkerWongReece(apolloLunarSoil[T](), T(0.32), T(0.20), T(30_000.0), T(0.20), T(0.0))
  check tmSat.saturated
  check tmSat.iters <= 2

  # 4. Ackermann & Differentials
  let (dL, dR) = evalAckermann(T(0.25), T(2.7), T(1.6), T(1.0))
  check dL > dR and dR > T(0.0)
  let (openL, openR) = evalDifferential(dkOpen, T(1000.0), T(20.0), T(10.0), T(0.0), T(1.0))
  check abs(openL - T(500.0)) < T(1e-4) and abs(openR - T(500.0)) < T(1e-4)
  let (lsL, lsR) = evalDifferential(dkLimitedSlip, T(1000.0), T(20.0), T(10.0), T(20.0), T(1.0))
  check lsR > lsL and abs((lsL + lsR) - T(1000.0)) < T(1e-3)
  let (tL, tR) = evalDifferential(dkTorsen, T(1000.0), T(20.0), T(10.0), T(0.0), T(3.0))
  check tR > tL and abs((tL + tR) - T(1000.0)) < T(1e-3)

proc runLowSpeedGripTests[T: SomeFloat]() =
  ## The low-speed carcass damping settles a parked car. It may never add up to more
  ## grip than the tire has, however fast the wheel spins or the contact patch slides.
  let h = T(1.0 / 240.0)
  let eps = T(1.0) + (when T is float64: T(1e-9) else: T(1e-4))
  for tire in [defaultPassengerTire[T](), sportTire[T]()]:
    for load in [T(0.5), T(1.0), T(1.8)]:
      let fz = load * tire.fz0
      let dfz = (fz - tire.fz0) / tire.fz0
      let dx = (tire.pDx1 + tire.pDx2 * dfz) * fz
      let dy = (tire.pDy1 + tire.pDy2 * dfz) * fz
      for vx in [T(-1.5), T(0.0), T(0.4), T(1.4), T(2.4), T(6.0)]:
        for vz in [T(-3.0), T(0.0), T(0.3), T(3.0)]:
          for rim in [T(-15.0), T(0.0), T(1.0), T(15.0)]:
            var st = TireTransientState[T]()
            var w = rim / tire.r0
            for _ in 0 ..< 30:
              let o = stepRelaxationAndWheelSpin(
                st, w, tire, fz, vx, vz, tire.r0, T(1.2), T(0.0), T(0.0), T(0.0), h)
              check hypot(o.fx / dx, o.fy / dy) <= eps

  # The road pushes the car about as hard as it holds the wheel back. The implicit wheel
  # solve leaves a gap near 18% at every speed; the damping must not widen it.
  let tire = sportTire[T]()
  let inertia = T(1.2)
  var st = TireTransientState[T]()
  var w = T(15.0) / tire.r0
  var lost, given = T(0.0)
  for _ in 0 ..< 24:
    let before = w
    let o = stepRelaxationAndWheelSpin(
      st, w, tire, tire.fz0, T(1.0), T(0.0), tire.r0, inertia, T(0.0), T(0.0), T(0.0), h)
    if w * tire.r0 < T(3.0): break
    lost += (before - w) * inertia
    given += (o.fx + tire.cRoll * tire.fz0) * tire.r0 * h
  check lost > T(0.0)
  check abs(given / lost - T(1.0)) < T(0.25)

  # A nearly still tire is still damped: inside the limit nothing has changed.
  st = TireTransientState[T]()
  w = T(0.0)
  let hold = stepRelaxationAndWheelSpin(
    st, w, tire, tire.fz0, T(0.0), T(0.02), tire.r0, inertia, T(0.0), T(0.0), T(0.0), h)
  let bare = evalPacejkaCombined(tire, tire.fz0, hold.kappaEff, hold.alphaEff, T(0.0))
  check hold.fy < bare.fy

suite "universal-vehicle-tire3d-nim":
  test "float64 kernels":
    runAllTests[float64]()
  test "float32 kernels":
    runAllTests[float32]()
  test "low-speed damping stays inside the friction ellipse (float64)":
    runLowSpeedGripTests[float64]()
  test "low-speed damping stays inside the friction ellipse (float32)":
    runLowSpeedGripTests[float32]()

proc complianceTests[T: SomeFloat]() =
  let tire = defaultPassengerTire[T]()
  let h = T(1.0 / 240.0)
  for drive in [T(0), T(200), T(-350)]:
    for brake in [T(0), T(100000)]:
      var s0, s1: TireTransientState[T]
      var w0 = T(30)
      var w1 = T(30)
      let a = stepRelaxationAndWheelSpin(s0, w0, tire, T(3200), T(10), T(0), T(0.32), T(1.2), T(0), T(0), T(0), h)
      let b = stepRelaxationAndWheelSpin(s1, w1, tire, T(3200), T(10), T(0), T(0.32), T(1.2), T(0), drive, brake, h)
      check b.spinCompliance > T(0)
      check b.spinCompliance <= h / T(1.2)
      check b.spinCompliance == a.spinCompliance
      if brake == T(0):
        let tol = when T is float32: T(2e-5) else: T(1e-11)
        check abs(w1 - (w0 + b.spinCompliance * drive)) <= tol
      else:
        check w1 == T(0)

suite "spin compliance":
  test "float64":
    complianceTests[float64]()
  test "float32":
    complianceTests[float32]()

proc clampingRegression[T: SomeFloat]() =
  let p = defaultPassengerTire[T]()
  let tol = when T is float32: 2e-4 else: 1e-10
  var clampedDifferent = 0
  for clampOn in [false, true]:
    for fz in [T(1), T(4000), T(40000)]:
      let dfz = clamp((fz - p.fz0) / p.fz0, T(-0.95), T(3))
      let dx = max(T(0.05), p.pDx1 + p.pDx2 * dfz) * fz
      let dy = max(T(0.05), p.pDy1 + p.pDy2 * dfz) * fz
      for vx in [T(-10), T(0), T(0.5), T(30)]:
        for vz in [T(0), T(3), T(40)]:
          for brake in [T(0), T(500)]:
            let h = T(1.0 / 120.0)
            var st = TireTransientState[T](u: T(0.01), v: T(-0.02))
            var omega = T(3)
            let o = stepRelaxationAndWheelSpin(st, omega, p, fz, vx, vz, T(0.32), T(1.2),
              T(0), T(300), brake, h, clampEllipse = clampOn)

            # Reconstruct the final force from the resulting carcass and wheel state.
            let wDamp =
              if abs(vx) < p.vDamp: T(0.5) * (T(1) + cos(T(PI) * abs(vx) / p.vDamp))
              else: T(0)
            let (kxLin, kyLin) = evalPacejkaLinearStiffness(p, fz)
            let m = max(fz / T(9.81), T(0.5))
            let cx = max(p.cLowX, T(1.2) * sqrt(m * kxLin / p.sigmaKappa)) * wDamp
            let cy = max(p.cLowY, T(1.2) * sqrt(m * kyLin / p.sigmaAlpha)) * wDamp
            let cStepX = cx / (T(1) + cx * h / m)
            let fyDamp = -(cy * vz) / (T(1) + cy * h / m)
            let raw = evalPacejkaCombined(p, fz, st.u / p.sigmaKappa, arctan(st.v / p.sigmaAlpha),
                                          T(0), clampEllipse=clampOn)
            let fxSum = raw.fx + cStepX * (omega * T(0.32) - vx)
            let fySum = raw.fy + fyDamp
            let ellipse = hypot(fxSum / max(dx, T(1e-6)), fySum / max(dy, T(1e-6)))
            let scale = if clampOn: max(T(1), ellipse) else: T(1)
            let expectedX = fxSum / scale
            let expectedY = fySum / scale
            for x in [o.fx, o.fy, o.mz, st.u, st.v, omega]:
              check classify(x) notin {fcNan, fcInf, fcNegInf}
            let magnitude = max(1.0, max(float(abs(fxSum)), float(abs(fySum))))
            check float(abs(o.fx - expectedX)) <= tol * magnitude
            check float(abs(o.fy - expectedY)) <= tol * magnitude
            if clampOn:
              let norm = hypot(o.fx / max(dx, T(1e-6)), o.fy / max(dy, T(1e-6)))
              check float(norm) <= 1.0 + tol
              if ellipse > T(1.001): inc clampedDifferent

    for (load, dt) in [(T(-1), T(0.01)), (T(0), T(0.01)), (T(4000), T(0)), (T(4000), T(-0.01))]:
      var st = TireTransientState[T](u: T(0.01), v: T(-0.02))
      var omega = T(3)
      let o = stepRelaxationAndWheelSpin(st, omega, p, load, T(0.5), T(3), T(0.32),
        T(1.2), T(0), T(300), T(0), dt, clampEllipse = clampOn)
      check o == TireOutput[T]()
      check st.u == T(0.01) and st.v == T(-0.02)
      check omega == T(3)
  check clampedDifferent > 0

suite "friction ellipse clamping on and off":
  test "float64":
    clampingRegression[float64]()
  test "float32":
    clampingRegression[float32]()
