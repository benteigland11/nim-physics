import std/[unittest, math]
import drivetrain_lib

proc testEngine[T: SomeFloat](): EngineParams[T] =
  result = EngineParams[T](
    inertia: T(0.2), maxTorque: T(150), idleRpm: T(800), maxRpm: T(6500),
    limiterBand: T(300), frictionB0: T(10), frictionB1: T(0.02),
    frictionEpsilon: T(0.0001), curveCount: 3, idleGain: T(4))
  result.curveRpm[0] = T(1000); result.curveFrac[0] = T(0.6)
  result.curveRpm[1] = T(4000); result.curveFrac[1] = T(1.0)
  result.curveRpm[2] = T(7000); result.curveFrac[2] = T(0.7)

proc testGearbox[T: SomeFloat](): TransmissionParams[T] =
  result = defaultTransmissionParams[T](T(800))
  result.gearCount = 3
  result.reverseRatio = T(-3)
  result.clutchCapacity = T(300)
  result.mode = tmAuto
  result.shiftUpRpm = T(5000)
  result.shiftDownRpm = T(2000)
  result.switchTime = T(0.25)
  result.clutchReleaseTime = T(0.25)
  result.switchLatency = T(0.5)
  result.launchRpm = T(2200)
  result.gearRatios[0] = T(3.5)
  result.gearRatios[1] = T(2.0)
  result.gearRatios[2] = T(1.0)

proc engagement[T: SomeFloat](h: T): tuple[heat, analytic, tLock, tAnalytic, slip: float64] =
  let iEngine = T(0.2)
  let iWheel = T(1.2)
  let jac = T(6)
  let capacity = T(250)
  var engine = T(300)
  var wl = T(0)
  var wr = T(0)
  let kc = T(1) / iEngine + T(2) * jac * jac / iWheel
  var heat = T(0)
  var t = T(0)
  var tLock = T(-1)
  for n in 0 ..< int(T(0.5) / h):
    let slip = engine - jac * (wl + wr)
    let (tau, stuck) = solveKarnopp(slip, h * kc, capacity)
    let engineNext = engine - h / iEngine * tau
    let wlNext = wl + h / iWheel * jac * tau
    let wrNext = wr + h / iWheel * jac * tau
    heat += clutchHeatStep(h, tau, (engine + engineNext) / T(2),
      jac * ((wl + wlNext) / T(2) + (wr + wrNext) / T(2)))
    engine = engineNext; wl = wlNext; wr = wrNext
    t += h
    if stuck and tLock < T(0):
      tLock = t
  (float64(heat), float64(T(300) * T(300) / (T(2) * kc)), float64(tLock),
   float64(T(300) / (capacity * kc)), float64(engine - jac * (wl + wr)))

proc runWidgets[T: SomeFloat]() =
  let tol = when T is float32: 2e-4 else: 1e-10
  suite "Drivetrain " & $T:
    test "Karnopp branches":
      let a = solveKarnopp(T(2), T(0.5), T(10))
      check abs(a.tau - T(4)) < T(tol)
      check a.stuck
      let b = solveKarnopp(T(20), T(0.5), T(10))
      check b.tau == T(10)
      check not b.stuck
      let c = solveKarnopp(T(-20), T(0.5), T(10))
      check c.tau == T(-10)
      check not c.stuck
      let boundary = solveKarnopp(T(-5), T(0.5), T(10))
      check boundary.stuck and boundary.tau == T(-10)
      let opened = solveKarnopp(T(3), T(0.5), T(0))
      check opened.tau == T(0) and not opened.stuck
      let rest = solveKarnopp(T(0), T(0.5), T(0))
      check rest.tau == T(0) and rest.stuck

    test "analytic two-inertia engagement":
      for hz in [60, 240]:
        let h = T(1) / T(hz)
        let e = engagement[T](h)
        check abs(e.analytic - 692.307692307692) < (when T is float32: 0.01 else: 1e-9)
        check abs(e.heat - e.analytic) <= abs(e.analytic) * (when T is float32: 1e-5 else: 1e-12)
        check e.tLock >= e.tAnalytic - 1e-5
        check e.tLock - e.tAnalytic <= float64(h) + 1e-5
        check abs(e.slip) < (when T is float32: 1e-3 else: 1e-10)

    test "curve interpolation and endpoints":
      var p = testEngine[T]()
      check abs(float64(evalTorqueCurve(p, T(0))) - 0.6) < tol
      check abs(float64(evalTorqueCurve(p, T(2500))) - 0.8) < tol
      check abs(float64(evalTorqueCurve(p, T(4000))) - 1.0) < tol
      check abs(float64(evalTorqueCurve(p, T(5500))) - 0.85) < tol
      check abs(float64(evalTorqueCurve(p, T(9000))) - 0.7) < tol
      p.curveCount = 1
      check abs(float64(evalTorqueCurve(p, T(3000))) - 0.6) < tol
      p.curveCount = 0
      check evalTorqueCurve(p, T(3000)) == T(1)

    test "idle governor, limiter and friction":
      let p = testEngine[T]()
      let ttol = when T is float32: 0.05 else: 1e-8
      check evalEngineTorque(p, T(0), T(1)) == T(0)
      check evalEngineTorque(p, T(-5), T(1)) == T(0)
      check abs(float64(evalEngineTorque(p, omegaFromRpm(T(600)), T(0))) - 0.6 * 150) < ttol
      check abs(float64(evalEngineTorque(p, omegaFromRpm(T(780)), T(0))) - 0.1 * 0.6 * 150) < ttol
      check abs(float64(evalEngineTorque(p, omegaFromRpm(T(4000)), T(0.5))) - 75) < ttol
      let atMax = evalEngineTorque(p, omegaFromRpm(T(6500)), T(1))
      check abs(float64(atMax) - 150 * (1 - 0.3 * 2500 / 3000)) < ttol
      let half = evalEngineTorque(p, omegaFromRpm(T(6650)), T(1))
      check abs(float64(half) - 0.5 * 150 * (1 - 0.3 * 2650 / 3000)) < ttol
      check evalEngineTorque(p, omegaFromRpm(T(6801)), T(1)) == T(0)
      check abs(float64(evalEngineFriction(p, T(100))) - 12) < ttol
      check abs(float64(evalEngineFriction(p, T(-100))) + 12) < ttol
      check evalEngineFriction(p, T(0)) == T(0)
      check abs(float64(evalEngineFriction(p, T(0.00005))) - 5.0000005) < ttol

    test "automatic upshift sequence and gates":
      let p = testGearbox[T]()
      var s = DrivetrainState[T](gear: 1, pendingGear: 1, clutchU: T(1), driveRpm: T(3000))
      let h = T(1) / T(16)
      s.updateAutoTransmission(p, h, T(5200), false, false, T(1), T(20))
      check s.gear == 1
      s.updateAutoTransmission(p, h, T(5200), true, true, T(1), T(20))
      check s.gear == 1
      s.updateAutoTransmission(p, h, T(5200), true, false, T(1), T(20))
      check s.gear == 2 and s.pendingGear == 2
      check s.clutchU == T(0)
      check currentGearRatio(p, s) == T(0)
      for i in 1 .. 3:
        s.updateAutoTransmission(p, h, T(5200), true, false, T(1), T(20))
        check s.gear == 2 and s.clutchU == T(0)
      s.updateAutoTransmission(p, h, T(3000), true, false, T(1), T(20))
      check s.switchLeft == T(0)
      check currentGearRatio(p, s) == T(2)
      s.updateAutoTransmission(p, h, T(3000), true, false, T(1), T(20))
      check abs(float64(s.clutchU) - 0.25) < tol
      for i in 1 .. 3:
        s.updateAutoTransmission(p, h, T(3000), true, false, T(1), T(20))
      check s.clutchU == T(1)
      s.updateAutoTransmission(p, h, T(5200), true, false, T(1), T(20))
      check s.gear == 2
      for i in 1 .. 8:
        s.updateAutoTransmission(p, h, T(3000), true, false, T(1), T(20))
      check s.latencyLeft == T(0)
      s.updateAutoTransmission(p, h, T(5100), true, false, T(1), T(30))
      check s.gear == 3
      for i in 1 .. 30:
        s.updateAutoTransmission(p, h, T(6000), true, false, T(1), T(40))
      check s.gear == 3
      s.updateAutoTransmission(p, h, T(1800), false, false, T(0), T(10))
      check s.gear == 2
      for i in 1 .. 30:
        s.updateAutoTransmission(p, h, T(1800), false, false, T(0), T(10))
      check s.gear == 1

    test "launch, standstill, reverse and manual":
      let p = testGearbox[T]()
      var s = DrivetrainState[T](gear: 1, pendingGear: 1)
      let h = T(1) / T(16)
      s.updateAutoTransmission(p, h, T(800), false, false, T(0), T(0))
      check s.clutchU == T(0)
      s.updateAutoTransmission(p, h, T(830), true, false, T(0), T(0))
      check s.clutchU == T(0)
      s.updateAutoTransmission(p, h, T(1500), true, false, T(0.5), T(0.1))
      check abs(float64(s.clutchU) - 0.5) < tol
      s.updateAutoTransmission(p, h, T(2300), true, false, T(1), T(1))
      check s.clutchU == T(1)
      s.driveRpm = T(3000)
      s.updateAutoTransmission(p, h, T(1500), false, false, T(0), T(5))
      check s.clutchU == T(1)
      s.updateAutoTransmission(p, h, T(3000), false, false, T(-1), T(5))
      check s.gear == 1
      s.driveRpm = T(0)
      s.updateAutoTransmission(p, h, T(800), false, false, T(-1), T(0))
      check s.gear == -1
      for i in 1 .. 30:
        s.updateAutoTransmission(p, h, T(2300), true, false, T(-1), T(-1))
      check s.gear == -1
      check currentGearRatio(p, s) == T(-3)
      check s.clutchU == T(1)
      s.updateAutoTransmission(p, h, T(800), false, false, T(1), T(0))
      check s.gear == 1
      s.updateManualTransmission(p, 3, T(0.25))
      check s.gear == 3 and currentGearRatio(p, s) == T(1)
      check abs(float64(s.clutchU) - 0.75) < tol
      s.updateManualTransmission(p, 0, T(0))
      check currentGearRatio(p, s) == T(0)

runWidgets[float32]()
runWidgets[float64]()

proc ledgerResidualTests[T: SomeFloat]() =
  check ledgerRelativeResidual(T(0), T(0)) == T(0)
  check ledgerRelativeResidual(T(0.5), T(0)) == T(Inf)
  check ledgerRelativeResidual(T(-2), T(8)) == T(0.25)
  let leak = when T is float32: T(1e-2) else: T(1e-8)
  let tol = when T is float32: T(2e-3) else: T(1e-11)
  check ledgerRelativeResidual(leak * T(100), T(100)) > tol
  check maxLedgerResidual(T(1), T(NaN)) != T(1)

ledgerResidualTests[float32]()
ledgerResidualTests[float64]()
