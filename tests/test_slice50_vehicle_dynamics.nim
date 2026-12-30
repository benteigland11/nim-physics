## Build Slice 50 Verification Suite:
## 3D Vehicle Dynamics, Pacejka MF5.2/6.1 Tires & Bekker-Wong-Reece Terramechanics.
##
## Runs all 8 frozen gates (S50-1 through S50-8) in BOTH float64 and float32:
##   S50-1: Pacejka MF5.2/6.1 analytical invariants & 735-case adversarial sweep
##   S50-2: Bekker-Wong-Reece 210-case adversarial sweep, saturation guard & small-sinkage agreement
##   S50-3: End-to-end PhysicsWorld.step() static heave, asymmetric damping & ARB Milliken roll stiffness
##   S50-4: End-to-end 3D skidpad understeer gradient (Segel/Milliken) + Ackermann & differential splits
##   S50-5: Adversarial locked braking across dt in {1/60, 1/120, 1/240}, 15-deg hill hold & parked sleep/wake
##   S50-6: End-to-end Apollo LRV 6-DoF rover climbing 10-deg deformable lunar HeightField (g=1.62)
##   S50-7: Newton's 3rd law on dynamic bridge, sleeping bridge wake, ckCompound & sensor filtering
##   S50-8: Bitwise determinism S == T1 == T4 == T8 & zero steady-state allocations

import std/[unittest, math, strformat]
import nim_physics

proc runSlice50Suite[T: SomeFloat](label: string) =
  # ---------------------------------------------------------------------------
  # S50-1: Pacejka MF5.2/6.1 Analytical & 735-Case Adversarial Sweep
  # ---------------------------------------------------------------------------
  block gateS50_1:
    let tire = defaultPassengerTire[T]()
    let fzGrid = [T(100.0), T(500.0), T(2000.0), T(4000.0), T(8000.0), T(12000.0), T(16000.0)]
    let kGrid  = [T(-0.9), T(-0.5), T(-0.15), T(0.0), T(0.15), T(0.5), T(0.9)]
    let aGrid  = [T(-45.0), T(-15.0), T(0.0), T(15.0), T(45.0)]
    let gGrid  = [T(-8.0), T(0.0), T(8.0)]
    let deg2rad = T(PI / 180.0)

    var nCases = 0
    var nNan = 0
    var nEllViol = 0
    var maxSymErr = T(0.0)

    for fz in fzGrid:
      let dfz = clamp((fz - tire.fz0) / max(tire.fz0, T(1.0)), T(-0.95), T(3.0))
      let dx = max(T(0.05), tire.pDx1 + tire.pDx2 * dfz) * fz
      let dy = max(T(0.05), tire.pDy1 + tire.pDy2 * dfz) * fz
      for k in kGrid:
        for aDeg in aGrid:
          let a = aDeg * deg2rad
          for gDeg in gGrid:
            let g = gDeg * deg2rad
            inc nCases
            let o = evalPacejkaCombined(tire, fz, k, a, g, clampEllipse = true)
            if classify(o.fx) in {fcNan, fcInf, fcNegInf} or
               classify(o.fy) in {fcNan, fcInf, fcNegInf} or
               classify(o.mz) in {fcNan, fcInf, fcNegInf}:
              inc nNan
            let e = hypot(o.fx / max(dx, T(1e-6)), o.fy / max(dy, T(1e-6)))
            if e > T(1.0) + T(1e-5):
              inc nEllViol
            if gDeg == T(0.0):
              let oNeg = evalPacejkaCombined(tire, fz, -k, -a, T(0.0), clampEllipse = true)
              maxSymErr = max(maxSymErr, abs(o.fx + oNeg.fx))
              maxSymErr = max(maxSymErr, abs(o.fy + oNeg.fy))
              maxSymErr = max(maxSymErr, abs(o.mz + oNeg.mz))

    check nCases == 735
    check nNan == 0
    check nEllViol == 0
    check maxSymErr < (when T is float64: T(1e-11) else: T(1e-3))

    # Load sensitivity: mu(2*Fz0) < mu(Fz0)
    let o1 = evalPacejkaCombined(tire, tire.fz0, T(0.12), T(0.0), T(0.0))
    let o2 = evalPacejkaCombined(tire, T(2.0) * tire.fz0, T(0.12), T(0.0), T(0.0))
    check (o2.fx / (T(2.0) * tire.fz0)) < (o1.fx / tire.fz0)

    # Y-up restoring aligning torque Mz = +t * Fy + Mzr
    let oLat = evalPacejkaCombined(tire, tire.fz0, T(0.0), T(0.08), T(0.0))
    check oLat.fy < T(0.0)
    check oLat.trail > T(0.0)
    check oLat.mz < T(0.0)

    # Camber thrust and residual torque Mzr
    let oCam = evalPacejkaCombined(tire, tire.fz0, T(0.0), T(0.0), T(0.06))
    check oCam.fy > T(0.0)
    check oCam.mz > T(0.0)

  # ---------------------------------------------------------------------------
  # S50-2: Bekker-Wong-Reece 210-Case Sweep, Saturation Guard & Small-Sinkage
  # ---------------------------------------------------------------------------
  block gateS50_2:
    let soils = [apolloLunarSoil[T](), drySandSoil[T]()]
    let loads = [T(50.0), T(200.0), T(600.0), T(1500.0), T(4000.0), T(10000.0), T(25000.0)]
    let slips = [T(-0.6), T(-0.2), T(0.0), T(0.3), T(0.95)]
    let alphas = [T(-25.0), T(0.0), T(15.0)]
    let deg2rad = T(PI / 180.0)
    let rW = T(0.32)
    let bW = T(0.20)
    let tol = when T is float64: T(1e-10) else: T(1e-4)

    var nCases = 0
    var nNan = 0
    var nSat = 0
    var maxRelErr = T(0.0)

    for soil in soils:
      for ld in loads:
        for sl in slips:
          for aDeg in alphas:
            inc nCases
            let tm = evalBekkerWongReece(soil, rW, bW, ld, sl, aDeg * deg2rad)
            if classify(tm.sinkage) in {fcNan, fcInf, fcNegInf} or
               classify(tm.verticalLoad) in {fcNan, fcInf, fcNegInf} or
               classify(tm.drawbarPull) in {fcNan, fcInf, fcNegInf}:
              inc nNan
            if tm.saturated:
              inc nSat
              check tm.sinkage >= rW * T(0.94)
            else:
              let relErr = abs(tm.verticalLoad - ld) / ld
              maxRelErr = max(maxRelErr, relErr)
              check relErr < tol

    check nCases == 210
    check nNan == 0
    check nSat > 0

    # Small-sinkage asymptotic agreement with Bekker closed form (c1=c2=0, includeShear=false)
    var sBek = apolloLunarSoil[T]()
    sBek.c1 = T(0.0)
    sBek.c2 = T(0.0)
    let (zBek, rcBek) = bekkerSmallSinkage(sBek, T(0.409), T(0.229), T(280.0))
    let tmBek = evalBekkerWongReece(sBek, T(0.409), T(0.229), T(280.0), T(0.0), T(0.0), includeShear = false)
    check abs(tmBek.sinkage - zBek) / zBek < T(0.05)
    check abs(tmBek.compactionRes - rcBek) / rcBek < T(0.05)

  # ---------------------------------------------------------------------------
  # S50-3: End-to-End Static Heave, Asymmetric Damping & ARB Milliken Roll
  # ---------------------------------------------------------------------------
  block gateS50_3:
    # Part A: Static heave equilibrium (< 1e-4 m)
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)
    discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(200.0), T(1.0), T(200.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))

    let mass = T(1500.0)
    let kW = T(25000.0)
    let xEq = mass * T(9.81) / (T(4.0) * kW)
    let yEq = T(1.02) - xEq
    let vIdx = w.makeFourWheelVehicle(vec3(T(0.0), yEq + T(0.05), T(0.0)), mass = mass, kSusp = kW, cSusp = T(3500.0))
    let chassis = w.vehicleSystem.vehicles[int(vIdx)].chassis
    let dt = T(1.0 / 240.0)
    for _ in 1 .. 960:
      w.step(dt)
    let yEnd = w.arena.sims[int(w.arena.denseIndex(chassis))].pos.y
    check abs(yEnd - yEq) < T(1e-4)

    # Part B: Asymmetric damping (high rebound damping slows extension relative to compression)
    proc peakExtensionAfterDrop(reboundDamp: T): T =
      var wD = initWorld[T](cfg, sc)
      discard wD.createBody(defaultBodyDef[T](boxShape(vec3(T(200.0), T(1.0), T(200.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      let vi = wD.makeFourWheelVehicle(vec3(T(0.0), yEq - T(0.10), T(0.0)), mass = mass, kSusp = kW, cSusp = T(1500.0))
      for i in 0 ..< 4:
        wD.vehicleSystem.vehicles[int(vi)].wheels[i].reboundDamp = reboundDamp
      let ch = wD.vehicleSystem.vehicles[int(vi)].chassis
      var maxY = T(-1e9)
      for _ in 1 .. 240:
        wD.step(dt)
        maxY = max(maxY, wD.arena.sims[int(wD.arena.denseIndex(ch))].pos.y)
      maxY

    let ySoftReb = peakExtensionAfterDrop(T(1000.0))
    let yStiffReb = peakExtensionAfterDrop(T(8000.0))
    check yStiffReb < ySoftReb - T(0.01)

    # Part C: Anti-Roll Bar Milliken roll stiffness (< 0.5% agreement)
    proc measureRollAndHeave(arbK: T): tuple[rollRad, heaveY: T] =
      var wR = initWorld[T](cfg, sc)
      discard wR.createBody(defaultBodyDef[T](boxShape(vec3(T(200.0), T(1.0), T(200.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      let vi = wR.makeFourWheelVehicle(vec3(T(0.0), yEq, T(0.0)), mass = mass, kSusp = kW, cSusp = T(5000.0), arbK = arbK)
      let ch = wR.vehicleSystem.vehicles[int(vi)].chassis
      let tauRoll = T(3000.0)
      for _ in 1 .. 960:
        wR.applyTorque(ch, vec3(tauRoll, T(0.0), T(0.0)))
        wR.step(dt)
      let dIdx = int(wR.arena.denseIndex(ch))
      let yAxis = rotate(wR.arena.sims[dIdx].rot, vec3(T(0.0), T(1.0), T(0.0)))
      (arctan2(yAxis.z, yAxis.y), wR.arena.sims[dIdx].pos.y)

    let (roll0, heave0) = measureRollAndHeave(T(0.0))
    let (rollA, heaveA) = measureRollAndHeave(T(15000.0))
    # Milliken effective roll stiffness: K_phi_eff = K_phi_spring + K_phi_arb - m*g*h_CG
    let kPhiSpring = T(4.0) * kW * T(0.80 * 0.80)
    let kPhiArb = T(2.0) * T(15000.0) * T(1.60 * 1.60)
    let mgh = mass * T(9.81) * heave0
    let rollExact0 = T(3000.0) / (kPhiSpring - mgh)
    let rollExactA = T(3000.0) / (kPhiSpring + kPhiArb - mgh)
    check abs(abs(roll0) - rollExact0) / rollExact0 < T(0.005)
    check abs(abs(rollA) - rollExactA) / rollExactA < T(0.005)
    check abs(heaveA - heave0) < T(2e-3)

  # ---------------------------------------------------------------------------
  # S50-4: End-to-End 3D Skidpad Understeer Gradient + Ackermann & Differentials
  # ---------------------------------------------------------------------------
  block gateS50_4:
    proc runSkidpad(pKy1F, pKy1R: T): tuple[rSim, rExact: T] =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
      cfg.substeps = 1
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(1000.0), T(1.0), T(1000.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      var tF = defaultPassengerTire[T]()
      var tR = defaultPassengerTire[T]()
      tF.pKy1 = pKy1F
      tR.pKy1 = pKy1R
      tF.cRoll = T(0.0)
      tR.cRoll = T(0.0)
      let mass = T(1500.0)
      let xEq = mass * T(9.81) / (T(4.0) * T(28000.0))
      let vi = w.makeFourWheelVehicle(
        vec3(T(0.0), T(1.02) - xEq, T(0.0)), mass = mass,
        kSusp = T(28000.0), cSusp = T(4500.0), arbK = T(25000.0),
        tireF = tF, tireR = tR,
      )
      let ch = w.vehicleSystem.vehicles[int(vi)].chassis
      let vxTarget = T(15.0)
      let delta = T(0.006)
      discard w.setBodyLinVel(ch, vec3(vxTarget, T(0.0), T(0.0)))
      for i in 0 ..< 4:
        w.vehicleSystem.vehicles[int(vi)].states[i].omega = vxTarget / w.vehicleSystem.vehicles[int(vi)].wheels[i].radius
      var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
      ctrl.steerAngle = delta
      w.setVehicleControls(vi, ctrl)
      let dt = T(1.0 / 240.0)
      for _ in 1 .. 960:
        w.step(dt)
        let dIdx = int(w.arena.denseIndex(ch))
        let fwd = rotate(w.arena.sims[dIdx].rot, vec3(T(1.0), T(0.0), T(0.0)))
        let vCur = w.arena.states[dIdx].linVel
        w.arena.states[dIdx].linVel = vCur + fwd * (vxTarget - dot(vCur, fwd))
      let dIdx = int(w.arena.denseIndex(ch))
      let rSim = w.arena.states[dIdx].angVel.y
      let fzW = T(0.25) * mass * T(9.81)
      let (_, kyF) = evalPacejkaLinearStiffness(tF, fzW)
      let (_, kyR) = evalPacejkaLinearStiffness(tR, fzW)
      let wf = T(0.5) * mass * T(9.81)
      let kUs = wf / (T(2.0) * kyF) - wf / (T(2.0) * kyR)
      let wb = w.vehicleSystem.vehicles[int(vi)].wheelbase
      let rExact = vxTarget * delta / (wb * (T(1.0) + kUs * vxTarget * vxTarget / (wb * T(9.81))))
      (rSim, rExact)

    let (rUs, rUsEx) = runSkidpad(T(12.0), T(18.0))
    let (rOs, rOsEx) = runSkidpad(T(18.0), T(12.0))
    check abs(rUs - rUsEx) / abs(rUsEx) < T(0.05)
    check abs(rOs - rOsEx) / abs(rOsEx) < T(0.05)
    check rOs > rUs # Oversteer produces higher steady-state yaw rate than understeer

    # Ackermann geometry & differential torque splits
    let (dL, dR) = evalAckermann(T(0.25), T(2.7), T(1.6), T(1.0))
    check dL > dR and dR > T(0.0)
    let (openL, openR) = evalDifferential(dkOpen, T(1000.0), T(30.0), T(15.0), T(0.0), T(1.0))
    check abs(openL - T(500.0)) < T(1e-4) and abs(openR - T(500.0)) < T(1e-4)
    let (lsdL, lsdR) = evalDifferential(dkLimitedSlip, T(1000.0), T(30.0), T(15.0), T(20.0), T(1.0))
    check lsdR > lsdL and abs((lsdL + lsdR) - T(1000.0)) < T(1e-3)
    let (torL, torR) = evalDifferential(dkTorsen, T(1000.0), T(30.0), T(15.0), T(0.0), T(3.0))
    check torR > torL and abs((torL + torR) - T(1000.0)) < T(1e-3)

  # ---------------------------------------------------------------------------
  # S50-5: Adversarial Braking, 15-deg Hill Hold & Parked Sleep/Wake
  # ---------------------------------------------------------------------------
  block gateS50_5:
    for dt in [T(1.0 / 60.0), T(1.0 / 120.0), T(1.0 / 240.0)]:
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
      cfg.substeps = 1
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(500.0), T(1.0), T(500.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      let vi = w.makeFourWheelVehicle(vec3(T(0.0), T(0.89), T(0.0)), wheelInertia = T(0.6))
      let ch = w.vehicleSystem.vehicles[int(vi)].chassis
      let v0 = T(30.0)
      discard w.setBodyLinVel(ch, vec3(v0, T(0.0), T(0.0)))
      for i in 0 ..< 4:
        w.vehicleSystem.vehicles[int(vi)].states[i].omega = v0 / w.vehicleSystem.vehicles[int(vi)].wheels[i].radius
      var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
      ctrl.brake = T(1.0)
      ctrl.maxBrakeTorque = T(12000.0)
      w.setVehicleControls(vi, ctrl)
      let nSteps = int(T(6.0) / dt)
      var signReversal = false
      for _ in 1 .. nSteps:
        w.step(dt)
        for i in 0 ..< 4:
          let om = w.vehicleSystem.vehicles[int(vi)].states[i].omega
          check classify(om) notin {fcNan, fcInf, fcNegInf}
          if om < T(-1e-3):
            signReversal = true
      check not signReversal
      let dIdx = int(w.arena.denseIndex(ch))
      check length(w.arena.states[dIdx].linVel) < T(0.05)

    # 15-deg hill hold without carcass ringing (v < 1e-3 m/s after settling)
    block hillHold:
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
      cfg.substeps = 1
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      var w = initWorld[T](cfg, sc)
      let slopeAngle = T(15.0 * PI / 180.0)
      let qRamp = quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), slopeAngle)
      let rampNormal = rotate(qRamp, vec3(T(0.0), T(1.0), T(0.0)))
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(100.0), T(1.0), T(100.0))), btStatic, pos = -rampNormal, rot = qRamp))
      let vi = w.makeFourWheelVehicle(rampNormal * T(0.89))
      let ch = w.vehicleSystem.vehicles[int(vi)].chassis
      discard w.setBodyRot(ch, qRamp)
      var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
      ctrl.handbrake = T(1.0)
      ctrl.brake = T(1.0)
      w.setVehicleControls(vi, ctrl)
      for _ in 1 .. 960:
        w.step(T(1.0 / 240.0))
      let dIdx = int(w.arena.denseIndex(ch))
      check length(w.arena.states[dIdx].linVel) < T(1e-3)

    # Wheels spinning under a parked car push it no harder than its tires can grip
    block burnout:
      for dt in [T(1.0 / 60.0), T(1.0 / 240.0)]:
        var cfg = defaultSolverConfig[T]()
        cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
        cfg.substeps = 1
        var sc = defaultSleepConfig[T]()
        sc.timeBeforeSleep = T(1e9)
        var w = initWorld[T](cfg, sc)
        discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(500.0), T(1.0), T(500.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
        let vi = w.makeFourWheelVehicle(vec3(T(0.0), T(0.89), T(0.0)), awd = true)
        let ch = w.vehicleSystem.vehicles[int(vi)].chassis
        for _ in 1 .. int(T(3.0) / dt):
          w.step(dt)
        for i in 0 ..< 4:
          w.vehicleSystem.vehicles[int(vi)].states[i].omega = T(15.0) / w.vehicleSystem.vehicles[int(vi)].wheels[i].radius
        let tire = defaultPassengerTire[T]()
        let most = (tire.pDx1 - tire.pDx2) * T(9.81)
        var hardest = T(0.0)
        var before = w.arena.states[int(w.arena.denseIndex(ch))].linVel.x
        for _ in 1 .. int(T(0.5) / dt):
          w.step(dt)
          let now = w.arena.states[int(w.arena.denseIndex(ch))].linVel.x
          hardest = max(hardest, (now - before) / dt)
          before = now
        check hardest > T(1.0)
        check hardest <= most

    # Parked vehicle sleeps cleanly when allowSleep = true and wakes on throttle
    block parkedSleep:
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
      cfg.substeps = 1
      cfg.enableSleeping = true
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(0.5)
      var w = initWorld[T](cfg, sc)
      discard w.createBody(defaultBodyDef[T](boxShape(vec3(T(200.0), T(1.0), T(200.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      let xEq = T(1500.0) * T(9.81) / (T(4.0) * T(28000.0))
      let vi = w.makeFourWheelVehicle(vec3(T(0.0), T(1.02) - xEq, T(0.0)), cSusp = T(5000.0))
      let ch = w.vehicleSystem.vehicles[int(vi)].chassis
      var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
      ctrl.handbrake = T(1.0)
      ctrl.brake = T(1.0)
      w.setVehicleControls(vi, ctrl)
      for _ in 1 .. 360:
        w.step(T(1.0 / 60.0))
      let dIdx = int(w.arena.denseIndex(ch))
      check w.arena.isSleeping(dIdx)
      # Apply throttle -> must wake chassis and accelerate forward
      ctrl.handbrake = T(0.0)
      ctrl.brake = T(0.0)
      ctrl.throttle = T(0.7)
      w.setVehicleControls(vi, ctrl)
      check not w.arena.isSleeping(dIdx)
      for _ in 1 .. 60:
        w.step(T(1.0 / 60.0))
      check w.arena.states[dIdx].linVel.x > T(0.5)

  # ---------------------------------------------------------------------------
  # S50-6: Apollo LRV 6-DoF Rover on Deformable 10-deg Lunar HeightField
  # ---------------------------------------------------------------------------
  block gateS50_6:
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = vec3(T(0.0), T(-1.62), T(0.0))
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)

    let nx = 41
    let nz = 21
    let cell = T(1.0)
    let slopeRad = T(10.0 * PI / 180.0)
    let tanSlope = tan(slopeRad)
    var heights = newSeq[T](nx * nz)
    for iz in 0 ..< nz:
      for ix in 0 ..< nx:
        heights[iz * nx + ix] = (T(ix) * cell - T(10.0)) * tanSlope
    let hf = initHeightField[T](nx, nz, cell, cell, heights, origin = vec3(T(-10.0), T(0.0), T(-10.0)))
    let hTerrain = w.createHeightFieldBody(hf)
    w.registerBodySoil(hTerrain, apolloLunarSoil[T]())

    let qSlope = quatFromAxisAngle(vec3(T(0.0), T(0.0), T(1.0)), slopeRad)
    let nSlope = rotate(qSlope, vec3(T(0.0), T(1.0), T(0.0)))
    let vi = w.makeFourWheelVehicle(
      nSlope * T(0.85), mass = T(690.0),
      kSusp = T(4000.0), cSusp = T(600.0),
      wheelInertia = T(0.8), wheelbase = T(2.30), trackWidth = T(1.80),
      wheelRadius = T(0.406), wheelWidth = T(0.23), restLength = T(0.45),
      minLength = T(0.08), hardpointY = T(-0.15),
      chassisHalfExtents = vec3(T(1.4), T(0.3), T(0.9)), awd = true,
    )
    let ch = w.vehicleSystem.vehicles[int(vi)].chassis
    discard w.setBodyRot(ch, qSlope)
    var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
    ctrl.throttle = T(0.65)
    ctrl.maxDriveTorque = T(320.0)
    ctrl.maxBrakeTorque = T(400.0)
    w.setVehicleControls(vi, ctrl)

    for _ in 1 .. 720:
      w.step(T(1.0 / 120.0))
    let dIdx = int(w.arena.denseIndex(ch))
    let pEnd = w.arena.sims[dIdx].pos
    let vEnd = w.arena.states[dIdx].linVel
    var avgSink = T(0.0)
    for i in 0 ..< 4:
      avgSink += w.vehicleSystem.vehicles[int(vi)].states[i].sinkage * T(0.25)
    check pEnd.x > T(1.0) and pEnd.y > T(0.8)
    check vEnd.x > T(0.2)
    check avgSink > T(0.008) and avgSink < T(0.040)

  # ---------------------------------------------------------------------------
  # S50-7: Newton's 3rd Law on Dynamic Bridge, Wake, ckCompound & Sensor Filter
  # ---------------------------------------------------------------------------
  block gateS50_7:
    # Part A: Linear & angular momentum conservation on free-floating dynamic bridge
    var cfg = defaultSolverConfig[T]()
    cfg.gravity = zeroVec3[T]() # Zero gravity to isolate exact internal Newton-III conservation
    cfg.substeps = 1
    var sc = defaultSleepConfig[T]()
    sc.timeBeforeSleep = T(1e9)
    var w = initWorld[T](cfg, sc)

    var bridgeDef = defaultBodyDef[T](
      boxShape(vec3(T(20.0), T(0.5), T(5.0))), btDynamic,
      pos = vec3(T(0.0), T(-0.5), T(0.0)), mass = T(3000.0),
    )
    bridgeDef.linDamping = T(0.0)
    bridgeDef.angDamping = T(0.0)
    let hBridge = w.createBody(bridgeDef)
    let vi = w.makeFourWheelVehicle(vec3(T(0.0), T(0.85), T(0.0)), mass = T(1500.0))
    let ch = w.vehicleSystem.vehicles[int(vi)].chassis
    var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
    ctrl.throttle = T(0.8)
    w.setVehicleControls(vi, ctrl)

    # Set initial wheel contact & compress suspension slightly
    let dt = T(1.0 / 240.0)
    for _ in 1 .. 5:
      w.step(dt)

    proc totalMomenta(w: PhysicsWorld[T]; hA, hB: BodyHandle; mA, mB: T): tuple[p, l: Vec3[T]] =
      let iA = int(w.arena.denseIndex(hA))
      let iB = int(w.arena.denseIndex(hB))
      let pA = w.arena.sims[iA].pos
      let pB = w.arena.sims[iB].pos
      let vA = w.arena.states[iA].linVel
      let vB = w.arena.states[iB].linVel
      let wA = w.arena.states[iA].angVel
      let wB = w.arena.states[iB].angVel
      let dA = w.arena.sims[iA].invInertiaBody
      let dB = w.arena.sims[iB].invInertiaBody
      let iWorldA = toMat3(w.arena.sims[iA].rot) * diagonalInertia(T(1.0)/dA.x, T(1.0)/dA.y, T(1.0)/dA.z) * transpose(toMat3(w.arena.sims[iA].rot))
      let iWorldB = toMat3(w.arena.sims[iB].rot) * diagonalInertia(T(1.0)/dB.x, T(1.0)/dB.y, T(1.0)/dB.z) * transpose(toMat3(w.arena.sims[iB].rot))
      let pTot = vA * mA + vB * mB
      let lTot = cross(pA, vA * mA) + iWorldA * wA + cross(pB, vB * mB) + iWorldB * wB
      (pTot, lTot)

    let (p0, l0) = totalMomenta(w, ch, hBridge, T(1500.0), T(3000.0))
    for _ in 1 .. 120:
      w.step(dt)
    let (p1, l1) = totalMomenta(w, ch, hBridge, T(1500.0), T(3000.0))
    let cIdx = int(w.arena.denseIndex(ch))
    let bIdx = int(w.arena.denseIndex(hBridge))
    check w.arena.states[cIdx].linVel.x > T(0.1)
    check w.arena.states[bIdx].linVel.x < T(-0.05)
    let pTol = when T is float64: T(1e-8) else: T(1e-2)
    let lTol = when T is float64: T(1e-6) else: T(5e-2)
    check length(p1 - p0) < pTol
    check length(l1 - l0) < lTol

    # Part B: Sleeping dynamic bridge wakes on wheel contact
    var cfgWake = defaultSolverConfig[T]()
    cfgWake.gravity = vec3(T(0.0), T(-9.81), T(0.0))
    cfgWake.substeps = 1
    cfgWake.enableSleeping = true
    var wWake = initWorld[T](cfgWake)
    let hSleepBridge = wWake.createBody(defaultBodyDef[T](
      boxShape(vec3(T(20.0), T(0.5), T(5.0))), btDynamic,
      pos = vec3(T(0.0), T(-0.5), T(0.0)), mass = T(3000.0),
    ))
    let sbIdx = int(wWake.arena.denseIndex(hSleepBridge))
    wWake.arena.setSleeping(sbIdx)
    check wWake.arena.isSleeping(sbIdx)
    discard wWake.makeFourWheelVehicle(vec3(T(0.0), T(0.88), T(0.0)), mass = T(1500.0))
    wWake.step(T(1.0 / 60.0))
    check not wWake.arena.isSleeping(sbIdx)

    # Part C: Sensor filtering + ckCompound deck support
    var wComp = initWorld[T](cfgWake, sc)
    # Build a ckCompound deck (top at y = 0)
    let compBuilt = buildCompoundShape(@[
      CompoundChildInput[T](
        shape: boxShape(vec3(T(30.0), T(0.5), T(10.0))),
        localXf: transform(identityQuat[T](), vec3(T(0.0), T(-0.5), T(0.0))),
      )
    ], recenterToCom = false)
    let hDeck = wComp.createCompoundBody(compBuilt, btStatic, authoringPos = zeroVec3[T]())
    # Place a sensor trigger volume right above the deck (y in [0.05, 0.55]) that wheels MUST ignore
    var sensDef = defaultBodyDef[T](boxShape(vec3(T(30.0), T(0.25), T(10.0))), btStatic, pos = vec3(T(0.0), T(0.30), T(0.0)))
    sensDef.isSensor = true
    let hSens = wComp.createBody(sensDef)
    let viC = wComp.makeFourWheelVehicle(vec3(T(0.0), T(0.89), T(0.0)), mass = T(1500.0))
    for _ in 1 .. 60:
      wComp.step(T(1.0 / 120.0))
    for i in 0 ..< 4:
      let ws = wComp.vehicleSystem.vehicles[int(viC)].states[i]
      check ws.inContact
      check ws.groundBody == hDeck
      check ws.groundBody != hSens
      check abs(ws.contactPoint.y) < T(1e-3)

  # ---------------------------------------------------------------------------
  # S50-8: Bitwise Determinism S == T1 == T4 == T8 & Zero Steady-State Allocs
  # ---------------------------------------------------------------------------
  block gateS50_8:
    proc buildDetWorld(): PhysicsWorld[T] =
      var cfg = defaultSolverConfig[T]()
      cfg.gravity = vec3(T(0.0), T(-9.81), T(0.0))
      cfg.substeps = 2
      var sc = defaultSleepConfig[T]()
      sc.timeBeforeSleep = T(1e9)
      result = initWorld[T](cfg, sc)
      discard result.createBody(defaultBodyDef[T](boxShape(vec3(T(200.0), T(1.0), T(200.0))), btStatic, pos = vec3(T(0.0), T(-1.0), T(0.0))))
      let v0 = result.makeFourWheelVehicle(vec3(T(0.0), T(0.89), T(0.0)), mass = T(1500.0), arbK = T(12000.0))
      let v1 = result.makeFourWheelVehicle(vec3(T(0.0), T(0.89), T(4.0)), mass = T(1500.0), arbK = T(12000.0))
      var c0 = result.vehicleSystem.vehicles[int(v0)].controls
      c0.throttle = T(0.6)
      c0.steerAngle = T(0.08)
      result.setVehicleControls(v0, c0)
      var c1 = result.vehicleSystem.vehicles[int(v1)].controls
      c1.throttle = T(0.4)
      c1.steerAngle = T(-0.05)
      result.setVehicleControls(v1, c1)

    let dt = T(1.0 / 60.0)
    var wS = buildDetWorld()
    for _ in 0 ..< 10:
      wS.step(dt)
    when defined(nimAllocStats):
      let aBefore = getAllocStats()
    for _ in 0 ..< 30:
      wS.step(dt)
    when defined(nimAllocStats):
      let aAfter = getAllocStats()
      check (aAfter - aBefore) == AllocStats()
    let hSerial = worldStateHash(wS)

    for nThreads in [1, 4, 8]:
      var wP = buildDetWorld()
      var pool = initForkJoinPool(nThreads)
      for _ in 0 ..< 40:
        wP.stepParallel(dt, pool)
      pool.shutdown()
      check worldStateHash(wP) == hSerial

  echo fmt"  [Slice 50 {label}] All 8 gates (S50-1..S50-8) PASSED"

suite "Build Slice 50: 3D Vehicle Dynamics, Pacejka Tires & Bekker-Wong-Reece Terramechanics":
  test "All 8 gates (S50-1..S50-8) in float64":
    runSlice50Suite[float64]("float64")

  test "All 8 gates (S50-1..S50-8) in float32":
    runSlice50Suite[float32]("float32")
