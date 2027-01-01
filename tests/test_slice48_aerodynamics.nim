## Build Slice 48 Verification Suite: 3D Aerodynamics, Unsteady Lifting Surfaces,
## Forward-Flight BEMT, Johnson VRS Inflow & PhysicsWorld Coupling.
##
## Gates S48-1 through S48-10 for both float64 and float32.

import std/[unittest, math, strformat]
import nim_physics

proc isFiniteT[T: SomeFloat](x: T): bool {.inline.} =
  classify(x) notin {fcNan, fcInf, fcNegInf}

proc isFiniteVec[T: SomeFloat](v: Vec3[T]): bool {.inline.} =
  isFiniteT(v.x) and isFiniteT(v.y) and isFiniteT(v.z)

proc defaultRotorSpec[T: SomeFloat](nRad = 20; nPsi = 72): RotorSpec[T] =
  let polar = AirfoilPolar[T](
    clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(14.0 * PI / 180.0),
    cd0: T(0.012), cm0: T(0.0), aspectRatio: T(1000.0), oswaldE: T(1.0),
  )
  RotorSpec[T](
    numBlades: 2, radius: T(0.5), rHub: T(0.08), chord: T(0.05),
    theta0: T(10.0 * PI / 180.0), twist: T(0.0),
    polar: polar, nRadial: nRad, nAzimuth: nPsi,
  )

proc makeAeroWorld[T: SomeFloat](substeps = 4; solveOrder = soCanonical): PhysicsWorld[T] =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0.0), T(-9.80665), T(0.0))
  cfg.substeps = substeps
  cfg.solveOrder = solveOrder
  initWorld[T](cfg)

proc runAllGates[T: SomeFloat](label: string) =
  let analyticTol = when T is float32: T(1e-5) else: T(1e-12)
  let looseTol = when T is float32: T(1e-4) else: T(1e-10)

  suite "Slice 48 — S48-1..S48-5 Kernel Invariants (" & label & ")":
    test "S48-1: ISA 1976 atmosphere, 360-deg polar continuity, reversed mirror & stripDrag":
      let sea = evalIsa1976(T(0.0))
      check abs(sea.density - T(1.225000)) < T(1e-5)
      check abs(sea.temperature - T(288.15)) < looseTol
      check abs(sea.pressure - T(101325.0)) < T(1e-2)
      let trop = evalIsa1976(T(11000.0))
      check abs(trop.density - T(0.363918)) < T(1e-5)
      check abs(trop.temperature - T(216.65)) < looseTol
      # Geopotential altitude at 85,000 ft, independently evaluated in SI.
      let high = evalIsa1976(T(25908))
      check abs(high.temperature - T(222.558)) < looseTol
      check abs(high.pressure - T(2183.704)) < T(0.02)
      check abs(high.density - T(0.03418130)) < T(1e-6)
      check abs(high.speedOfSound * T(3.2) - T(957.01016)) < T(0.001)
      check abs(high.dynViscosity - T(1.45389447e-5)) < T(1e-10)
      check IsaMinAltitudeM == -1000 and IsaMaxAltitudeM == 32000
      # Clamping outside [-1000, 32000]
      check abs(evalIsa1976(T(-5000.0)).density - evalIsa1976(T(-1000.0)).density) < analyticTol
      check abs(evalIsa1976(T(50000.0)).density - evalIsa1976(T(32000.0)).density) < analyticTol

      let p = AirfoilPolar[T](
        clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(15.0 * PI / 180.0),
        cd0: T(0.01), cm0: T(0.0), aspectRatio: T(8.0), oswaldE: T(0.9),
      )
      # C0 continuity across +alphaStall and -alphaStall
      for sgn in [T(1.0), T(-1.0)]:
        let eps = when T is float32: T(1e-4) else: T(1e-7)
        let a0 = sgn * p.alphaStall
        let pLo = evalAirfoil360(p, a0 - eps)
        let pHi = evalAirfoil360(p, a0 + eps)
        check abs(pLo.cl - pHi.cl) < T(1e-2)
        check abs(pLo.cd - pHi.cd) < T(1e-2)
      # CD(90 deg) = 1.11 + 0.018 * AR
      let p90 = evalAirfoil360(p, T(0.5 * PI))
      check abs(p90.cd - (T(1.11) + T(0.018) * T(8.0))) < T(1e-4)
      # Reversed flow mirror: CL(pi - a) == -CL(a), CD(pi - a) == CD(a)
      let aTest = T(0.2)
      let pFwd = evalAirfoil360(p, aTest)
      let pRev = evalAirfoil360(p, T(PI) - aTest)
      check abs(pRev.cl + pFwd.cl) < looseTol
      check abs(pRev.cd - pFwd.cd) < looseTol
      # stripDrag equals polar drag when sigma = 1 at post-stall angles
      for deg in [5.0, 16.0, 30.0, 60.0, 90.0]:
        let a = T(deg * PI / 180.0)
        let pol = evalAirfoil360(p, a)
        check abs(stripDrag(p, a, pol.cl, pol.cd, T(1.0)) - pol.cd) < looseTol
      # Ground effect reduces attached drag, leaves post-stall drag untouched
      let pol5 = evalAirfoil360(p, T(5.0 * PI / 180.0))
      check stripDrag(p, T(5.0 * PI / 180.0), pol5.cl, pol5.cd, T(0.5)) < pol5.cd
      let pol30 = evalAirfoil360(p, T(30.0 * PI / 180.0))
      check abs(stripDrag(p, T(30.0 * PI / 180.0), pol30.cl, pol30.cd, T(0.5)) - pol30.cd) < looseTol

    test "S48-2: Wagner step response, steady init, and large ds boundedness":
      var st = WagnerState[T](y1: T(0.0), y2: T(0.0))
      let a0 = T(0.1)
      let ds = T(4.0)
      let eff = stepWagner(st, a0, ds)
      let exact = a0 * (T(1.0) - T(0.165) * exp(-T(0.0455) * ds) - T(0.335) * exp(-T(0.300) * ds))
      check abs(eff - exact) < analyticTol * T(10.0)
      # Steady init stays steady
      var steady = initWagnerSteady(a0)
      for _ in 0 ..< 10:
        let e = stepWagner(steady, a0, T(0.5))
        check abs(e - a0) < looseTol
      # Large ds stays bounded and approaches a0
      var stBig = WagnerState[T](y1: T(0.0), y2: T(0.0))
      let effBig = stepWagner(stBig, a0, T(1e4))
      check isFiniteT(effBig)
      check abs(effBig - a0) < looseTol

    test "S48-3: Morrison sphere drag (Stokes to 1e9) and Magnus antisymmetry":
      for expI in -4 .. 9:
        let re = pow(T(10.0), T(expI))
        let cd = morrisonSphereCd(re)
        check isFiniteT(cd)
        check cd > T(0.0)
      # Stokes limit 24 / Re at Re = 1e-4
      let reLow = T(1e-4)
      let stokes = T(24.0) / reLow
      check abs(morrisonSphereCd(reLow) - stokes) / stokes < T(1e-3)
      # Magnus antisymmetry via PhysicsWorld sphere step
      proc runMagnus(spinZ: T): T =
        var w = makeAeroWorld[T](substeps = 1)
        w.cfg.gravity = zeroVec3[T]()
        let b = w.createSphereBody(T(0.0366), vec3(T(0.0), T(2.0), T(0.0)), mass = T(0.145))
        discard w.setBodyLinVel(b, vec3(T(35.0), T(0.0), T(0.0)))
        discard w.setBodyAngVel(b, vec3(T(0.0), T(0.0), spinZ))
        discard w.aeroSystem.addSphere(b, radius = T(0.0366), magnus = true)
        w.step(T(1.0 / 120.0))
        w.bodyLinVel(b).y
      let vyPos = runMagnus(T(200.0))
      let vyNeg = runMagnus(T(-200.0))
      check abs(vyPos) > T(0.01)
      check abs(vyPos + vyNeg) < looseTol

    test "S48-4: Disk inflow hover, axial branches, VRS safety, and vx symmetry":
      check abs(diskInflowRatio(T(0.0), T(0.0)) - T(1.0)) < T(1e-5)
      # Axial climb vs analytic
      for k in 0 .. 40:
        let vz = T(k) * T(0.1)
        let exact = glauertAxialInflowRatio(vz)
        check abs(diskInflowRatio(vz, T(0.0)) - exact) < T(1e-5)
      # Axial windmill vs analytic (at vz = -2.0 double root, float32 has O(sqrt(eps)) ~ 3e-4)
      for k in 0 .. 40:
        let vz = T(-2.0) - T(k) * T(0.1)
        let exact = glauertAxialInflowRatio(vz)
        let wTol = when T is float32: (if k == 0: T(5e-4) else: T(2e-5)) else: T(1e-5)
        check abs(diskInflowRatio(vz, T(0.0)) - exact) < wTol
      # VRS grid: finite, non-negative, symmetric in vx
      for ix in 0 .. 10:
        let vx = T(ix) * T(0.1)
        for iz in 0 .. 80:
          let vz = T(-4.0) + T(iz) * T(0.06)
          let vp = diskInflowRatio(vz, vx)
          let vn = diskInflowRatio(vz, -vx)
          check isFiniteT(vp)
          check vp >= T(0.0)
          check abs(vp - vn) < analyticTol

    test "S48-5: Rotor BEMT hover, 1188-case bounded bisection, spin reversal, IGE & azimuth conv":
      let rho = evalIsa1976(T(0.0)).density
      let rs = defaultRotorSpec[T]()
      let hov = solveRotor(rs, T(200.0), T(0.0), T(0.0), rho)
      check hov.bracketed
      check abs(hov.thrust - T(54.4447)) < T(0.05)
      check abs(hov.torque - T(1.91594)) < T(0.005)
      check abs(hov.vi - T(5.3192)) < T(0.01)

      # 1188-case wider sweep: Vz/vh in [-5, 1.5] (33 pts) x mu in [0, 1] (12 pts) x omega in {50, 200, 600} (3 pts)
      let maxAllowedEvals = when T is float32: 36 else: 64
      var maxEvals = 0
      var unbracketed = 0
      var sweepCount = 0
      let rsFast = defaultRotorSpec[T](nRad = 4, nPsi = 8)
      for om in [T(50.0), T(200.0), T(600.0)]:
        let vhScale = hov.vi * (om / T(200.0))
        let tip = om * rsFast.radius
        for im in 0 ..< 12:
          let mu = T(im) / T(11.0)
          let vx = mu * tip
          for iz in 0 ..< 33:
            let vzRatio = T(-5.0) + T(6.5) * (T(iz) / T(32.0))
            let ld = solveRotor(rsFast, om, vx, vzRatio * vhScale, rho)
            inc sweepCount
            if not ld.bracketed: inc unbracketed
            if ld.inflowEvals > maxEvals: maxEvals = ld.inflowEvals
            check isFiniteT(ld.thrust) and isFiniteT(ld.torque) and isFiniteT(ld.vi)
      check sweepCount == 1188
      check unbracketed == 0
      check maxEvals <= maxAllowedEvals

      # Omega -> 0 fallback finite
      let ldZero = solveRotor(rs, T(0.0), T(5.0), T(0.0), rho)
      check isFiniteT(ldZero.thrust) and isFiniteT(ldZero.torque) and isFiniteT(ldZero.vi)

      # T / rho constant across density
      let hovHalf = solveRotor(rs, T(200.0), T(0.0), T(0.0), rho * T(0.5))
      check abs((hovHalf.thrust / (rho * T(0.5))) - (hov.thrust / rho)) / (hov.thrust / rho) < T(1e-4)

      # Spin reversal: Y and M_roll flip sign; T, H, M_pitch, Q unchanged
      let fwdPos = solveRotor(rs, T(200.0), T(20.0), T(0.0), rho)
      let fwdNeg = solveRotor(rs, T(-200.0), T(20.0), T(0.0), rho)
      check abs(fwdPos.thrust - fwdNeg.thrust) < T(1e-4)
      check abs(fwdPos.torque - fwdNeg.torque) < T(1e-4)
      check abs(fwdPos.hForce - fwdNeg.hForce) < T(1e-4)
      check abs(fwdPos.pitchMoment - fwdNeg.pitchMoment) < T(1e-4)
      check abs(fwdPos.rollMoment) > T(0.1)
      check abs(fwdPos.yForce + fwdNeg.yForce) < T(1e-4)
      check abs(fwdPos.rollMoment + fwdNeg.rollMoment) < T(1e-4)

      # Cheeseman-Bennett = 4/3 at z = R/2
      check abs(cheesemanBennettRatio(T(0.5), T(0.25)) - T(4.0 / 3.0)) < looseTol

      # Azimuth convergence Npsi = 36 / 72 / 144
      let a36 = solveRotor(defaultRotorSpec[T](20, 36), T(200.0), T(20.0), T(0.0), rho)
      let a72 = solveRotor(defaultRotorSpec[T](20, 72), T(200.0), T(20.0), T(0.0), rho)
      let a144 = solveRotor(defaultRotorSpec[T](20, 144), T(200.0), T(20.0), T(0.0), rho)
      check abs(a72.rollMoment - a144.rollMoment) <= abs(a36.rollMoment - a144.rollMoment) + T(1e-5)

  suite "Slice 48 — S48-6..S48-8 End-to-End Flight & World Coupling (" & label & ")":
    test "S48-6: Lifting surface roll damping Cl_p and zero-airspeed zero force":
      var w = makeAeroWorld[T](substeps = 4)
      w.cfg.gravity = zeroVec3[T]()
      let mass = T(10.0)
      let body = w.createBoxBody(vec3(T(0.6), T(0.06), T(1.5)), vec3(T(0.0), T(500.0), T(0.0)), mass = mass)
      let polar = AirfoilPolar[T](
        clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(15.0 * PI / 180.0),
        cd0: T(0.0), cm0: T(0.0), aspectRatio: T(8.0), oswaldE: T(0.9),
      )
      discard w.aeroSystem.addLiftingSurface(body, span = T(3.0), chord = T(0.375), polar = polar, nStrips = 32, groundEffect = false)
      # Zero airspeed -> zero force
      w.step(T(1.0 / 120.0))
      check length(w.bodyLinVel(body)) == T(0.0)
      check length(w.bodyAngVel(body)) == T(0.0)

      # Roll damping time constant vs strip-integrated linear reference (rel < 2%)
      let V = T(25.0)
      discard w.setBodyLinVel(body, vec3(V, T(0.0), T(0.0)))
      discard w.setBodyAngVel(body, vec3(T(0.3), T(0.0), T(0.0)))
      let dt = T(1.0 / 240.0)
      var pA = T(0.0)
      var pB = T(0.0)
      for k in 1 .. 360:
        w.step(dt)
        if k == 120: pA = w.bodyAngVel(body).x
        if k == 360: pB = w.bodyAngVel(body).x
      let tauNum = -T(1.0) / ln(pB / pA)
      let ixx = mass * (T(0.06) * T(0.06) + T(1.5) * T(1.5)) / T(3.0)
      let clA3D = finiteWingLiftSlope(T(2.0 * PI), T(8.0), T(0.9))
      let clpAnalytic = -clA3D / T(6.0)
      let area = T(3.0) * T(0.375)
      let tauLin = -T(4.0) * ixx / (w.aeroSystem.rho * V * area * T(3.0) * T(3.0) * clpAnalytic)
      check abs(tauNum - tauLin) / tauLin < T(0.02)

    test "S48-7: Phugoid (a) constant-alpha Lanchester <1%, (b) free 6-DoF regression, (c) tailInc=0 finite":
      # (a) Constant-alpha 6-DoF glider with pitch slaved to gamma + alpha0 -> Lanchester period < 1%
      let polar = AirfoilPolar[T](
        clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(15.0 * PI / 180.0),
        cd0: T(0.0), cm0: T(0.0), aspectRatio: T(8.0), oswaldE: T(0.9),
      )
      let clA3D = finiteWingLiftSlope(T(2.0 * PI), T(8.0), T(0.9))
      let alphaTrim = arcsin(T(0.6) / clA3D)
      let S = T(3.0) * T(0.375)
      let vTrim = sqrt(T(2.0) * T(10.0) * T(9.80665) / (T(1.225) * S * T(0.6)))
      block:
        var w = makeAeroWorld[T](substeps = 1)
        let b = w.createBoxBody(vec3(T(0.6), T(0.06), T(1.5)), vec3(T(0.0), T(2000.0), T(0.0)), mass = T(10.0))
        discard w.aeroSystem.addLiftingSurface(b, span = T(3.0), chord = T(0.375), polar = polar, nStrips = 8, groundEffect = false)
        let polTrim = evalAirfoil360(polar, alphaTrim)
        let gammaEq = -arctan2(polTrim.cd, polTrim.cl)
        let vEqMag = sqrt(T(2.0) * T(10.0) * T(9.80665) * cos(gammaEq) / (T(1.225) * S * polTrim.cl))
        discard w.setBodyRot(b, quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), gammaEq + alphaTrim))
        discard w.setBodyLinVel(b, vec3(vEqMag * T(1.03) * cos(gammaEq), vEqMag * T(1.03) * sin(gammaEq), T(0.0)))
        let dt = T(1.0 / 60.0)
        var prevSpd = T(0.0)
        var prevPrevSpd = T(0.0)
        var peaks: seq[T] = @[]
        var spds: seq[T] = @[]
        for k in 1 .. 2100:
          let v = w.bodyLinVel(b)
          let vAfterG = v + vec3(T(0.0), T(-9.80665) * dt, T(0.0))
          let gamma = arctan2(vAfterG.y, vAfterG.x)
          discard w.setBodyRot(b, quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), gamma + alphaTrim))
          discard w.setBodyAngVel(b, zeroVec3[T]())
          w.step(dt)
          let spd = length(w.bodyLinVel(b))
          spds.add(spd)
          if k > 2 and prevSpd > prevPrevSpd and prevSpd > spd:
            peaks.add(T(k - 1) * dt)
          prevPrevSpd = prevSpd
          prevSpd = spd
        check peaks.len >= 4
        let period = peaks[2] - peaks[1]
        let i0 = int(peaks[1] / dt)
        let i1 = int(peaks[2] / dt)
        var vSum = T(0.0)
        for i in i0 ..< i1: vSum += spds[i]
        let vMean = vSum / T(i1 - i0)
        let tLanch = sqrt(T(2.0)) * T(PI) * vMean / T(9.80665)
        check abs(period - tLanch) / tLanch < T(0.01)

      # (b) Free 6-DoF glider regression (tailInc = -7 deg): period within 2% of 7.9917s, true alpha in [5, 9] deg
      block:
        var w = makeAeroWorld[T](substeps = 2)
        let b = w.createBoxBody(vec3(T(0.6), T(0.06), T(1.5)), vec3(T(0.0), T(5000.0), T(0.0)), mass = T(10.0))
        discard w.aeroSystem.addLiftingSurface(
          b, span = T(3.0), chord = T(0.375), polar = polar, nStrips = 16,
          tailArm = T(0.9), tailArea = T(0.25), tailIncidence = T(-7.0 * PI / 180.0), tailSlope = T(3.5),
          groundEffect = false,
        )
        discard w.setBodyRot(b, quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), alphaTrim))
        discard w.setBodyLinVel(b, vec3(vTrim, T(0.0), T(0.0)))
        let dt = T(1.0 / 60.0)
        # Settle 120 s then perturb +3%
        for _ in 1 .. 7200:
          w.step(dt)
        let vSettled = w.bodyLinVel(b)
        discard w.setBodyLinVel(b, vSettled * T(1.03))
        var prevSpd = T(0.0)
        var prevPrevSpd = T(0.0)
        var peaks: seq[T] = @[]
        var minAlphaDeg = T(1e9)
        var maxAlphaDeg = T(-1e9)
        var minPitchDeg = T(1e9)
        var maxPitchDeg = T(-1e9)
        for k in 1 .. 3000:
          w.step(dt)
          let v = w.bodyLinVel(b)
          let rot = w.bodyRot(b)
          let spd = length(v)
          let vb = rotate(conj(rot), v)
          let trueAlphaDeg = arctan2(-vb.y, vb.x) * T(180.0 / PI)
          minAlphaDeg = min(minAlphaDeg, trueAlphaDeg)
          maxAlphaDeg = max(maxAlphaDeg, trueAlphaDeg)
          let fwd = rotate(rot, vec3(T(1.0), T(0.0), T(0.0)))
          let pitchDeg = arctan2(fwd.y, fwd.x) * T(180.0 / PI)
          minPitchDeg = min(minPitchDeg, pitchDeg)
          maxPitchDeg = max(maxPitchDeg, pitchDeg)
          if k > 2 and prevSpd > prevPrevSpd and prevSpd > spd:
            peaks.add(T(k - 1) * dt)
          prevPrevSpd = prevSpd
          prevSpd = spd
        check isFiniteVec(w.bodyPos(b))
        check peaks.len >= 4
        let period = peaks[2] - peaks[1]
        check abs(period - T(7.9917)) / T(7.9917) < T(0.02)
        check minAlphaDeg >= T(5.0) and maxAlphaDeg <= T(9.0)
        check (maxPitchDeg - minPitchDeg) < T(20.0)

      # (c) Adversarial high-alpha departure (tailInc = 0 deg) remains finite
      block:
        var w = makeAeroWorld[T](substeps = 4)
        let b = w.createBoxBody(vec3(T(0.6), T(0.06), T(1.5)), vec3(T(0.0), T(5000.0), T(0.0)), mass = T(10.0))
        discard w.aeroSystem.addLiftingSurface(
          b, span = T(3.0), chord = T(0.375), polar = polar, nStrips = 16,
          tailArm = T(0.9), tailArea = T(0.25), tailIncidence = T(0.0), tailSlope = T(3.5),
          groundEffect = false,
        )
        discard w.setBodyRot(b, quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), alphaTrim))
        discard w.setBodyLinVel(b, vec3(vTrim, T(0.0), T(0.0)))
        for _ in 1 .. 600:
          w.step(T(1.0 / 60.0))
        check isFiniteVec(w.bodyPos(b)) and isFiniteVec(w.bodyLinVel(b))

    test "S48-8: End-to-end quadrotor hover/IGE/yaw, terminal velocity, substep invariance & sleep/destroy":
      let rs = defaultRotorSpec[T](nRad = 12, nPsi = 36)
      let rho = evalIsa1976(T(0.0)).density
      let hov = solveRotor(rs, T(200.0), T(0.0), T(0.0), rho)
      let hoverMass = T(4.0) * hov.thrust / T(9.80665)

      proc runQuad(y0: T; groundEffect: bool; yawDelta: T; steps = 120): tuple[y, vy, yawRate: T] =
        var w = makeAeroWorld[T](substeps = 4)
        w.aeroSystem.groundY = T(0.0)
        let body = w.createBoxBody(vec3(T(0.3), T(0.08), T(0.3)), vec3(T(0.0), y0, T(0.0)), mass = hoverMass)
        let arm = T(0.35)
        let offsets = [
          vec3(arm, T(0.0), arm),
          vec3(-arm, T(0.0), arm),
          vec3(-arm, T(0.0), -arm),
          vec3(arm, T(0.0), -arm),
        ]
        let omegas = [
          T(200.0) + yawDelta,
          -(T(200.0) - yawDelta),
          T(200.0) + yawDelta,
          -(T(200.0) - yawDelta),
        ]
        for i in 0 ..< 4:
          discard w.aeroSystem.addRotor(body, rs, omegas[i], hubOffset = offsets[i], groundEffect = groundEffect)
        for _ in 0 ..< steps:
          w.step(T(1.0 / 60.0))
        (y: w.bodyPos(body).y, vy: w.bodyLinVel(body).y, yawRate: w.bodyAngVel(body).y)

      # Hover stays near y0 = 10 m with tiny drift
      let qHov = runQuad(T(10.0), false, T(0.0))
      check abs(qHov.y - T(10.0)) < T(0.15)
      check abs(qHov.yawRate) < T(1e-4)

      # Ground-effect liftoff climbs significantly higher than OGE from y0 = 0.35 m
      let qOge = runQuad(T(0.35), false, T(0.0))
      let qIge = runQuad(T(0.35), true, T(0.0))
      check qIge.y > qOge.y + T(0.5)

      # Yaw imbalance spins airframe
      let qYaw = runQuad(T(10.0), false, T(15.0))
      check abs(qYaw.yawRate) > T(0.2)

      # Sphere terminal velocity vs bisection reference (relErr <= 5e-3)
      block:
        var w = makeAeroWorld[T](substeps = 4)
        let r = T(0.0366)
        let m = T(0.145)
        let b = w.createSphereBody(r, vec3(T(0.0), T(5000.0), T(0.0)), mass = m)
        discard w.aeroSystem.addSphere(b, radius = r, magnus = false)
        for _ in 0 ..< 1200:
          w.step(T(1.0 / 60.0))
        let vtSim = -w.bodyLinVel(b).y
        let mu = evalIsa1976(w.bodyPos(b).y).dynViscosity
        let area = T(PI) * r * r
        let mg = m * T(9.80665)
        var lo = T(0.1)
        var hi = T(55.0)
        for _ in 0 ..< 80:
          let mid = T(0.5) * (lo + hi)
          let re = w.aeroSystem.rho * mid * T(2.0) * r / mu
          let fd = T(0.5) * w.aeroSystem.rho * morrisonSphereCd(re) * area * mid * mid
          if fd < mg: lo = mid else: hi = mid
        let vtRef = T(0.5) * (lo + hi)
        check abs(vtSim - vtRef) / vtRef < T(5e-3)

      # Substep invariance: impulse path does NOT scale with substep count (1, 4, 8)
      block:
        proc runSubstepCheck(substeps: int): T =
          var w = makeAeroWorld[T](substeps = substeps)
          w.cfg.gravity = zeroVec3[T]()
          let b = w.createSphereBody(T(0.1), vec3(T(0.0), T(10.0), T(0.0)), mass = T(1.0))
          discard w.setBodyLinVel(b, vec3(T(20.0), T(0.0), T(0.0)))
          discard w.aeroSystem.addSphere(b, radius = T(0.1), magnus = false)
          w.step(T(1.0 / 60.0))
          w.bodyLinVel(b).x
        let vx1 = runSubstepCheck(1)
        let vx4 = runSubstepCheck(4)
        let vx8 = runSubstepCheck(8)
        check abs(vx4 - vx1) / T(20.0) < T(1e-3)
        check abs(vx8 - vx4) / T(20.0) < T(1e-3)

      # Destroyed body is skipped safely without crash
      block:
        var w = makeAeroWorld[T](substeps = 2)
        let b = w.createSphereBody(T(0.1), vec3(T(0.0), T(5.0), T(0.0)), mass = T(1.0))
        discard w.aeroSystem.addSphere(b, radius = T(0.1), magnus = false)
        discard w.destroyBody(b)
        w.step(T(1.0 / 60.0))

  suite "Slice 48 — S48-9..S48-10 Adversarial Sweeps & Determinism (" & label & ")":
    test "S48-9: Adversarial parameter sweeps stay finite":
      for ar in [T(1.0), T(4.0), T(15.0), T(50.0)]:
        let p = AirfoilPolar[T](
          clAlpha: T(2.0 * PI), alphaZero: T(0.0), alphaStall: T(14.0 * PI / 180.0),
          cd0: T(0.01), cm0: T(-0.02), aspectRatio: ar, oswaldE: T(0.85),
        )
        for deg in [-180, -135, -90, -45, -15, 0, 15, 45, 90, 135, 180]:
          let pol = evalAirfoil360(p, T(float(deg) * PI / 180.0))
          check isFiniteT(pol.cl) and isFiniteT(pol.cd) and isFiniteT(pol.cm)

      let rs = defaultRotorSpec[T](nRad = 8, nPsi = 16)
      for rho in [T(0.3), T(1.225), T(2.0)]:
        for vzR in [T(-8.0), T(-4.0), T(-2.0), T(-1.0), T(0.0)]:
          let ld = solveRotor(rs, T(150.0), T(10.0), vzR * T(4.0), rho)
          check isFiniteT(ld.thrust) and isFiniteT(ld.torque) and isFiniteT(ld.vi)
      # Near-zero velocity & omega -> 0
      let ldTiny = solveRotor(rs, T(1e-12), T(1e-12), T(0.0), T(1.225))
      check isFiniteT(ldTiny.thrust) and isFiniteT(ldTiny.torque)

      # Extreme mass ratios in PhysicsWorld with wind + lifting surface + sphere
      var w = makeAeroWorld[T](substeps = 2)
      let windFn: AeroWindFn[T] = proc (p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
        vec3(T(5.0) * sin(t), T(0.0), T(2.0))
      w.aeroSystem.setWind(windFn)
      let lightB = w.createSphereBody(T(0.05), vec3(T(0.0), T(20.0), T(0.0)), mass = T(0.05))
      let heavyB = w.createSphereBody(T(0.5), vec3(T(5.0), T(20.0), T(0.0)), mass = T(500.0))
      discard w.aeroSystem.addSphere(lightB, radius = T(0.05), magnus = true)
      discard w.aeroSystem.addSphere(heavyB, radius = T(0.5), magnus = true)
      for _ in 0 ..< 30:
        w.step(T(1.0 / 60.0))
      check isFiniteVec(w.bodyPos(lightB)) and isFiniteVec(w.bodyPos(heavyB))

    test "S48-10: Bit-exact determinism S == T1 == T4 == T8 across solve orders & inactive hash invariance":
      proc runMixedAero(order: SolveOrder; threads: int): uint64 =
        var w = makeAeroWorld[T](substeps = 4, solveOrder = order)
        discard w.createStaticBox(vec3(T(30.0), T(0.5), T(30.0)), vec3(T(0.0), T(-0.5), T(0.0)))
        let rs = defaultRotorSpec[T](nRad = 8, nPsi = 16)
        let qBody = w.createBoxBody(vec3(T(0.3), T(0.08), T(0.3)), vec3(T(0.0), T(5.0), T(0.0)), mass = T(2.0))
        discard w.aeroSystem.addRotor(qBody, rs, T(180.0), hubOffset = vec3(T(0.3), T(0.0), T(0.0)))
        discard w.aeroSystem.addRotor(qBody, rs, T(-180.0), hubOffset = vec3(T(-0.3), T(0.0), T(0.0)))
        let ball = w.createSphereBody(T(0.05), vec3(T(2.0), T(4.0), T(0.0)), mass = T(0.2))
        discard w.setBodyLinVel(ball, vec3(T(15.0), T(2.0), T(0.0)))
        discard w.setBodyAngVel(ball, vec3(T(0.0), T(0.0), T(100.0)))
        discard w.aeroSystem.addSphere(ball, radius = T(0.05), magnus = true)
        var pool: ForkJoinPool
        if threads > 0:
          pool = initForkJoinPool(threads)
        for _ in 0 ..< 25:
          if threads == 0:
            w.step(T(1.0 / 60.0))
          else:
            w.stepParallel(T(1.0 / 60.0), pool)
        w.worldStateHash()

      for order in [soCanonical, soColoredScalar, soColoredSimd]:
        let hS = runMixedAero(order, 0)
        let h1 = runMixedAero(order, 1)
        let h4 = runMixedAero(order, 4)
        let h8 = runMixedAero(order, 8)
        check hS == h1
        check hS == h4
        check hS == h8

runAllGates[float64]("float64")
runAllGates[float32]("float32")
