import std/[unittest, math]
import ../src/aerodynamics3d_lib

proc runSuite[T: SomeFloat](label: string) =
  let tol = when T is float32: T(1e-4) else: T(1e-10)

  suite "Aerodynamics3D (" & label & ")":
    test "ISA 1976 atmosphere and Sutherland viscosity":
      let sea = evalIsa1976(T(0.0))
      check abs(sea.density - T(1.225)) < T(1e-4)
      check abs(sea.temperature - T(288.15)) < tol
      check abs(sea.pressure - T(101325.0)) < T(1e-2)
      check abs(sea.dynViscosity - T(1.7894e-5)) < T(1e-7)
      let trop = evalIsa1976(T(11000.0))
      check abs(trop.density - T(0.363918)) < T(1e-4)
      check abs(trop.temperature - T(216.65)) < tol

    test "ISA 1976 geopotential layer bases, continuity and limits":
      for (h, temp, pressure) in [(11000, 216.65, 22632.04),
                                  (20000, 216.65, 5474.877),
                                  (25000, 221.65, 2511.017),
                                  (32000, 228.65, 868.016)]:
        let air = evalIsa1976(T(h))
        check abs(air.temperature - T(temp)) < T(0.0001)
        check abs(air.pressure / T(pressure) - T(1)) < T(1e-5)
      for h in [11000, 20000]:
        let below = evalIsa1976(T(h) - T(0.1))
        let above = evalIsa1976(T(h) + T(0.1))
        check abs(above.temperature - below.temperature) < T(0.001)
        check below.pressure > above.pressure
        check below.pressure / above.pressure < T(1.00005)
      var prev = evalIsa1976(T(20000))
      for h in countup(20100, 32000, 100):
        let air = evalIsa1976(T(h))
        check air.temperature > prev.temperature
        check air.pressure < prev.pressure
        check air.density < prev.density
        check air.dynViscosity > prev.dynViscosity
        check air.speedOfSound > prev.speedOfSound
        prev = air
      check evalIsa1976(T(50000)) == prev
      check evalIsa1976(T(-2000)) == evalIsa1976(T(-1000))

    test "360-degree airfoil polar, continuity, and strip drag":
      let p = AirfoilPolar[T](
        clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(15.0 * PI / 180.0),
        cd0: T(0.01), cm0: T(0.0), aspectRatio: T(8.0), oswaldE: T(0.9),
      )
      let pLo = evalAirfoil360(p, p.alphaStall - T(1e-5))
      let pHi = evalAirfoil360(p, p.alphaStall + T(1e-5))
      check abs(pLo.cl - pHi.cl) < T(1e-3)
      check abs(pLo.cd - pHi.cd) < T(1e-3)
      let p90 = evalAirfoil360(p, T(0.5 * PI))
      check abs(p90.cd - (T(1.11) + T(0.018) * T(8.0))) < T(1e-4)
      # stripDrag equals polar drag when sigmaGE = 1 even post-stall
      for deg in [16.0, 30.0, 60.0, 90.0]:
        let a = T(deg * PI / 180.0)
        let pol = evalAirfoil360(p, a)
        check abs(stripDrag(p, a, pol.cl, pol.cd, T(1.0)) - pol.cd) < tol

    test "Wagner unsteady indicial lift lag":
      var st = WagnerState[T](y1: T(0.0), y2: T(0.0))
      let eff0 = stepWagner(st, T(0.1), T(0.0))
      check abs(eff0 - T(0.05)) < tol
      let ds = T(5.0)
      let eff = stepWagner(st, T(0.1), ds)
      let exact = T(0.1) * (T(1.0) - T(0.165) * exp(-T(0.0455) * ds) - T(0.335) * exp(-T(0.300) * ds))
      check abs(eff - exact) < (when T is float32: T(1e-5) else: T(1e-12))
      var steady = initWagnerSteady(T(0.12))
      check abs(stepWagner(steady, T(0.12), T(2.0)) - T(0.12)) < tol

    test "Disk inflow ratio and Glauert axial branches":
      check abs(diskInflowRatio(T(0.0), T(0.0)) - T(1.0)) < T(1e-5)
      check abs(glauertAxialInflowRatio(T(1.0)) - (-T(0.5) + sqrt(T(1.25)))) < tol
      check abs(diskInflowRatio(T(1.0), T(0.0)) - glauertAxialInflowRatio(T(1.0))) < T(1e-5)
      check abs(diskInflowRatio(T(-3.0), T(0.0)) - glauertAxialInflowRatio(T(-3.0))) < T(1e-5)
      # VRS sweep has no NaN or negative values
      for k in 0 .. 40:
        let vz = -T(4.0) + T(k) * T(0.1)
        let v = diskInflowRatio(vz, T(0.2))
        check classify(v) notin {fcNan, fcInf, fcNegInf}
        check v >= T(0.0)

    test "Rotor BEMT hover, spin direction, and Cheeseman-Bennett":
      let polar = AirfoilPolar[T](
        clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(14.0 * PI / 180.0),
        cd0: T(0.012), cm0: T(0.0), aspectRatio: T(1000.0), oswaldE: T(1.0),
      )
      let rs = RotorSpec[T](
        numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
        theta0: T(10.0 * PI / 180.0), twist: T(0.0), polar: polar, nRadial: 20, nAzimuth: 72,
      )
      let rho = evalIsa1976(T(0.0)).density
      let hov = solveRotor(rs, T(200.0), T(0.0), T(0.0), rho)
      check hov.bracketed
      check abs(hov.thrust - T(54.4447)) < T(0.05)
      check abs(hov.vi - T(5.3192)) < T(0.01)
      let fwdPos = solveRotor(rs, T(200.0), T(20.0), T(0.0), rho)
      let fwdNeg = solveRotor(rs, T(-200.0), T(20.0), T(0.0), rho)
      check abs(fwdPos.thrust - fwdNeg.thrust) < T(1e-4)
      check abs(fwdPos.hForce - fwdNeg.hForce) < T(1e-4)
      check abs(fwdPos.yForce + fwdNeg.yForce) < T(1e-4)
      check abs(fwdPos.rollMoment + fwdNeg.rollMoment) < T(1e-4)
      check abs(cheesemanBennettRatio(T(0.5), T(0.25)) - T(4.0 / 3.0)) < tol

    test "Morrison sphere drag and Magnus lift":
      check abs(morrisonSphereCd(T(1e-3)) - T(24000.0)) / T(24000.0) < T(1e-3)
      check classify(morrisonSphereCd(T(1e9))) notin {fcNan, fcInf, fcNegInf}
      check abs(baseballLiftCl(T(0.2)) - T(0.21)) < tol

runSuite[float64]("float64")
runSuite[float32]("float32")

proc quadraticDragTests[T: SomeFloat]() =
  let c = quadraticDragCoefficient(T(0.8), T(1.225))
  check abs(float(c) - 0.49) < 1e-6
  check quadraticDragStepFactor(T(30), T(0), T(1.225), T(1.0 / 1300), T(1.0 / 240)) == T(0)
  var v = T(30)
  let h = T(1.0 / 240)
  for n in 1 .. 2400:
    let factor = quadraticDragStepFactor(abs(v), T(0.8), T(1.225), T(1.0 / 1300), h)
    check factor >= T(0) and factor < T(1)
    v -= v * factor
  let expected = 30.0 / (1.0 + (0.49 / 1300.0) * 30.0 * 10.0)
  check abs(float(v) - expected) / expected < (when T is float32: 2e-4 else: 1e-9)

quadraticDragTests[float32]()
quadraticDragTests[float64]()
