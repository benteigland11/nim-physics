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

suite "universal-vehicle-tire3d-nim":
  test "float64 kernels":
    runAllTests[float64]()
  test "float32 kernels":
    runAllTests[float32]()
