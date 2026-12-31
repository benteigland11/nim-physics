## Build Slice 82: opt-in vehicle drivetrain. Included by world.nim.

proc wakeDrivetrainChassis[T: SomeFloat](w: var PhysicsWorld[T]; vi: int) =
  let dIdx = int(w.arena.denseIndex(w.vehicleSystem.vehicles[vi].chassis))
  if dIdx >= 0 and w.arena.isSleeping(dIdx):
    w.wakeIslandOf(dIdx)

func validateDrivetrain*[T: SomeFloat](v: Vehicle[T]; d: Drivetrain[T]): DrivetrainError =
  if not d.enabled:
    return dtOk
  if v.wheels.len > MaxDrivetrainWheels:
    return dtTooManyWheels
  if v.states.len != v.wheels.len:
    return dtInvalidVehicle
  let e = d.engine
  if not allFinite([e.inertia, e.maxTorque, e.idleRpm, e.maxRpm, e.limiterBand,
                    e.frictionB0, e.frictionB1, e.frictionEpsilon, e.idleGain]):
    return dtInvalidEngine
  if e.inertia <= T(0) or e.maxTorque < T(0) or e.idleRpm <= T(0) or e.maxRpm <= e.idleRpm or
     e.limiterBand < T(0) or e.frictionB0 < T(0) or e.frictionB1 < T(0) or
     e.frictionEpsilon < T(0) or e.idleGain < T(0) or
     e.curveCount < 0 or e.curveCount > MaxCurvePoints:
    return dtInvalidEngine
  for i in 0 ..< int(e.curveCount):
    if not isFiniteBits(e.curveRpm[i]) or not isFiniteBits(e.curveFrac[i]) or
       e.curveRpm[i] < T(0) or e.curveFrac[i] < T(0):
      return dtInvalidEngine
    if i > 0 and e.curveRpm[i] <= e.curveRpm[i - 1]:
      return dtInvalidEngine

  let tr = d.transmission
  if tr.gearCount < 1 or tr.gearCount > MaxGears:
    return dtInvalidTransmission
  for i in 0 ..< int(tr.gearCount):
    if not isFiniteBits(tr.gearRatios[i]) or tr.gearRatios[i] <= T(0):
      return dtInvalidRatio
  if not isFiniteBits(tr.reverseRatio) or tr.reverseRatio >= T(0):
    return dtInvalidRatio
  for a in 0 ..< 4:
    if not isFiniteBits(d.axleFinalDrive[a]) or d.axleFinalDrive[a] <= T(0):
      return dtInvalidRatio

  let nonnegative = [tr.clutchCapacity, tr.switchTime, tr.clutchReleaseTime, tr.switchLatency,
                     tr.slipLimit, tr.directionChangeSpeed, tr.standstillSpeed]
  for x in nonnegative:
    if not isFiniteBits(x) or x < T(0):
      return dtInvalidTransmission
  if not allFinite([tr.shiftUpRpm, tr.shiftDownRpm, tr.launchRpm, tr.idleRpm, tr.standstillRpmFactor]):
    return dtInvalidTransmission
  if tr.shiftDownRpm <= T(0) or tr.shiftUpRpm <= tr.shiftDownRpm or tr.launchRpm <= e.idleRpm or
     tr.standstillRpmFactor < T(1):
    return dtInvalidTransmission
  if d.inputs.gearRequest < -1 or d.inputs.gearRequest > tr.gearCount or
     not isFiniteBits(d.inputs.clutchPedal) or d.inputs.clutchPedal < T(0) or d.inputs.clutchPedal > T(1):
    return dtInvalidInput

  var sum = T(0)
  var used: array[MaxDrivetrainWheels, bool]
  for a in 0 ..< 4:
    let split = d.axleTorqueSplit[a]
    if not isFiniteBits(split) or split < T(0):
      return dtInvalidSplit
    if split == T(0):
      continue
    if a >= v.axles.len:
      return dtInvalidSplit
    let ax = v.axles[a]
    if ax.diffKind != dkOpen:
      return dtUnsupportedDiff
    for wi in [ax.leftWheel, ax.rightWheel]:
      if wi < 0 or wi >= v.wheels.len:
        return dtInvalidSplit
      if used[wi]:
        return dtInvalidSplit
      used[wi] = true
    sum += split
  let splitTol = when T is float32: T(1e-5) else: T(1e-9)
  if abs(sum - T(1)) > splitTol:
    return dtInvalidSplit
  dtOk

proc setVehicleDrivetrain*[T: SomeFloat](w: var PhysicsWorld[T]; vIdx: int32; dt: Drivetrain[T]): DrivetrainError {.discardable.} =
  ## Validates and attaches a drivetrain, resetting its ledger and starting the engine at idle.
  ## Passing a disabled drivetrain restores the legacy torque path. Errors leave the vehicle unchanged.
  if vIdx < 0 or int(vIdx) >= w.vehicleSystem.vehicles.len:
    return dtInvalidVehicle
  let vi = int(vIdx)
  let err = validateDrivetrain(w.vehicleSystem.vehicles[vi], dt)
  if err != dtOk:
    return err
  if not dt.enabled:
    w.vehicleSystem.vehicles[vi].drivetrain = Drivetrain[T]()
    return dtOk
  var d = dt
  d.state = DrivetrainState[T]()
  d.heldViolations = 0
  d.ledgerAbsResidualMax = 0.0
  d.ledgerFlowResidualMax = 0.0
  d.lastFlowResidual = 0.0
  d.lastAbsResidual = 0.0
  d.lastLedgerBalance = 0.0
  d.lastLedgerFlow = 0.0
  d.engineStart = T(0)
  d.frictionTorque = T(0)
  d.clutchSlipFree = T(0)
  for i in 0 ..< MaxDrivetrainWheels:
    d.wheelJ[i] = T(0)
    d.wheelFree[i] = T(0)
    d.wheelCompliance[i] = T(0)
    d.wheelStart[i] = T(0)
    d.wheelVx[i] = T(0)
    d.wheelHeld[i] = false
  d.transmission.idleRpm = d.engine.idleRpm
  d.state.omegaE = omegaFromRpm(d.engine.idleRpm)
  if d.transmission.mode == tmManual:
    d.state.updateManualTransmission(d.transmission, d.inputs.gearRequest, d.inputs.clutchPedal)
  else:
    d.state.gear = 1
    d.state.pendingGear = 1
    d.state.clutchU = T(0)
  w.vehicleSystem.vehicles[vi].drivetrain = d
  w.wakeDrivetrainChassis(vi)
  dtOk

proc setDrivetrainInputs*[T: SomeFloat](w: var PhysicsWorld[T]; vIdx: int32; gearRequest: int32; clutchPedal: T): DrivetrainError {.discardable.} =
  ## Manual gearbox request and clutch pedal. Invalid requests are rejected without changing inputs.
  if vIdx < 0 or int(vIdx) >= w.vehicleSystem.vehicles.len:
    return dtInvalidVehicle
  let d = addr w.vehicleSystem.vehicles[int(vIdx)].drivetrain
  if not d[].enabled:
    return dtInvalidVehicle
  if gearRequest < -1 or gearRequest > d[].transmission.gearCount or
     not isFiniteBits(clutchPedal) or clutchPedal < T(0) or clutchPedal > T(1):
    return dtInvalidInput
  d[].inputs = DrivetrainInputs[T](gearRequest: gearRequest, clutchPedal: clutchPedal)
  if d[].transmission.mode == tmManual:
    d[].state.updateManualTransmission(d[].transmission, gearRequest, clutchPedal)
  w.wakeDrivetrainChassis(int(vIdx))
  dtOk

proc vehicleDrivetrainState*[T: SomeFloat](w: PhysicsWorld[T]; vIdx: int32): DrivetrainReport[T] =
  if vIdx < 0 or int(vIdx) >= w.vehicleSystem.vehicles.len:
    return
  let d = unsafeAddr w.vehicleSystem.vehicles[int(vIdx)].drivetrain
  if not d[].enabled:
    return
  let s = d[].state
  DrivetrainReport[T](
    enabled: true, rpm: rpmFromOmega(s.omegaE), gear: s.gear, clutchU: s.clutchU,
    stuck: s.stuck, engineTorque: s.engineTorque, clutchTorque: s.clutchTorque,
    clutchHeat: s.clutchHeat, engineWork: s.engineWork, frictionWork: s.frictionWork,
    driveWork: s.driveWork, ledgerResidualMax: s.ledgerResidualMax,
    aeroHeat: w.vehicleSystem.vehicles[int(vIdx)].aeroLedger.heat,
    ledgerAbsResidualMax: d[].ledgerAbsResidualMax,
    heldViolations: d[].heldViolations)

proc solveVehicleDrivetrain[T: SomeFloat](w: var PhysicsWorld[T]; vi, dIdx: int; h: T;
  pos: Vec3[T]; rot: Quat[T]; chassisFwd, linVel, angVel: Vec3[T]) =
  let nW = w.vehicleSystem.vehicles[vi].wheels.len
  let gMag = max(length(w.cfg.gravity), T(0.1))
  let d = addr w.vehicleSystem.vehicles[vi].drivetrain
  let g = currentGearRatio(d[].transmission, d[].state)
  for i in 0 ..< MaxDrivetrainWheels:
    d[].wheelJ[i] = T(0)
    d[].wheelDriven[i] = false

  var unbraked, rawCompliance, brakeDelta: array[MaxDrivetrainWheels, T]
  var anyBrake = false
  # --- Pass 3a: free driven-wheel prediction with zero drive torque ---
  for a in 0 ..< min(4, w.vehicleSystem.vehicles[vi].axles.len):
    let split = d[].axleTorqueSplit[a]
    if split <= T(0):
      continue
    let ax = w.vehicleSystem.vehicles[vi].axles[a]
    for i in [ax.leftWheel, ax.rightWheel]:
      if i < 0 or i >= nW or i >= MaxDrivetrainWheels:
        continue
      let wc = unsafeAddr w.vehicleSystem.vehicles[vi].wheels[i]
      let wheel = unsafeAddr w.vehicleSystem.vehicles[vi].states[i]
      let iW = max(wc[].inertia, T(1e-4))
      d[].wheelJ[i] = g * d[].axleFinalDrive[a] * split / T(2)
      d[].wheelDriven[i] = true
      d[].wheelStart[i] = wheel[].omega
      var pre = wheel[].omega
      var compliance = T(0)
      var advances = true
      d[].wheelVx[i] = T(0)
      if not wheel[].inContact:
        compliance = h / iW
        d[].wheelVx[i] = dot(linVel, chassisFwd)
      else:
        let kin = wheelContactKinematics(w, vi, i, dIdx, h, pos, rot, chassisFwd, linVel, angVel)
        d[].wheelVx[i] = kin.vx
        if kin.fz <= T(1e-9):
          # The final wheel pass leaves a contact wheel with no load unchanged.
          advances = false
        elif kin.soilIdx >= 0:
          let soil = w.vehicleSystem.soils[kin.soilIdx].soil
          let rE = wc[].radius
          let vWheel = wheel[].omega * rE
          let vDenom = max(max(abs(vWheel), abs(kin.vx)), T(0.05))
          let slip = clamp((vWheel - kin.vx) / vDenom, T(-0.99), T(0.99))
          let alpha = arctan2(kin.vz, max(abs(kin.vx), T(0.05)))
          let tm = evalBekkerWongReece(soil, rE, wc[].width, kin.fz, slip, alpha)
          let dSlipDw = rE / vDenom
          let tmPlus = evalBekkerWongReece(soil, rE, wc[].width, kin.fz, min(slip + T(0.02), T(0.99)), alpha)
          let dTwDw = max(T(0.0), (tmPlus.driveTorque - tm.driveTorque) / T(0.02)) * dSlipDw
          let denomW = iW + h * dTwDw
          pre = wheel[].omega + h * (T(0) - tm.driveTorque) / denomW
          compliance = h / denomW
        else:
          var tireCopy = wheel[].transient
          var tireParams = wc[].tire
          if d[].useGroundFriction:
            tireParams = groundScaledTire(w, wc[].tire, wheel[].groundDenseIdx)
          let predicted = stepRelaxationAndWheelSpin(
            tireCopy, pre, tireParams, kin.fz, kin.vx, kin.vz, wc[].radius, iW,
            wc[].camberAngle, T(0), T(0), h, gMag, wc[].clampEllipse)
          compliance = predicted.spinCompliance
      d[].wheelHeld[i] = false
      if advances:
        let dB = (h / iW) * max(w.vehicleSystem.scratchBrakeTau[i], T(0))
        unbraked[i] = pre
        rawCompliance[i] = compliance
        brakeDelta[i] = dB
        if dB > T(0): anyBrake = true
        if dB > T(0) and abs(pre) <= dB:
          pre = T(0)
          compliance = T(0)
          d[].wheelHeld[i] = true
        elif dB > T(0):
          pre -= (if pre > T(0): dB else: -dB)
      d[].wheelFree[i] = pre
      d[].wheelCompliance[i] = compliance

  # --- Pass 3b: explicit engine step and Karnopp clutch over the driveline Jacobian ---
  let throttle = abs(w.vehicleSystem.vehicles[vi].controls.throttle)
  let e = unsafeAddr d[].engine
  let engineStart = d[].state.omegaE
  let torqueE = evalEngineTorque(e[], engineStart, throttle)
  let torqueF = evalEngineFriction(e[], engineStart)
  let engineFree = engineStart + h * (torqueE - torqueF) / e[].inertia
  var capacity = d[].state.clutchU * d[].transmission.clutchCapacity
  if d[].transmission.mode == tmManual:
    capacity = (T(1) - d[].inputs.clutchPedal) * d[].transmission.clutchCapacity
  if g == T(0):
    capacity = T(0)
  var slipStar = engineFree
  var totalK = h / e[].inertia
  for i in 0 ..< min(nW, MaxDrivetrainWheels):
    let jac = d[].wheelJ[i]
    if jac != T(0):
      slipStar -= jac * d[].wheelFree[i]
      totalK += jac * jac * d[].wheelCompliance[i]
  var solved = solveKarnopp(slipStar, totalK, capacity)
  var tau = solved.tau
  if g == T(0):
    tau = T(0)

  # Resolve Coulomb-brake branches that change under the clutch torque.
  # Each wheel's final speed is piecewise affine in drive torque. Use the branch
  # consistent with the final wheel update so the clutch phase remains passive.
  if anyBrake and g != T(0):
    for iteration in 0 ..< 4 * MaxDrivetrainWheels:
      var changed = false
      for i in 0 ..< min(nW, MaxDrivetrainWheels):
        let jac = d[].wheelJ[i]
        if not d[].wheelDriven[i] or jac == T(0) or brakeDelta[i] <= T(0):
          continue
        let x = unbraked[i] + rawCompliance[i] * (jac * tau)
        var nextFree, nextCompliance: T
        var nextHeld = false
        if abs(x) <= brakeDelta[i]:
          nextFree = T(0)
          nextCompliance = T(0)
          nextHeld = true
        else:
          nextFree = unbraked[i] - (if x > T(0): brakeDelta[i] else: -brakeDelta[i])
          nextCompliance = rawCompliance[i]
        if nextFree != d[].wheelFree[i] or nextCompliance != d[].wheelCompliance[i]:
          d[].wheelFree[i] = nextFree
          d[].wheelCompliance[i] = nextCompliance
          d[].wheelHeld[i] = nextHeld
          changed = true
          # Deterministic single-wheel update before resolving the clutch.
          break
      if not changed:
        break
      slipStar = engineFree
      totalK = h / e[].inertia
      for i in 0 ..< min(nW, MaxDrivetrainWheels):
        let jac = d[].wheelJ[i]
        if jac != T(0):
          slipStar -= jac * d[].wheelFree[i]
          totalK += jac * jac * d[].wheelCompliance[i]
      let nextSolved = solveKarnopp(slipStar, totalK, capacity)
      tau = nextSolved.tau
      solved = nextSolved
  d[].state.omegaE = engineFree - (h / e[].inertia) * tau
  d[].state.stuck = solved.stuck and g != T(0)
  d[].state.engineTorque = torqueE
  d[].engineStart = engineStart
  d[].clutchSlipFree = slipStar
  d[].frictionTorque = torqueF
  d[].state.clutchTorque = tau
  for i in 0 ..< min(nW, MaxDrivetrainWheels):
    if d[].wheelJ[i] != T(0):
      w.vehicleSystem.scratchDriveTau[i] = d[].wheelJ[i] * tau

proc finishVehicleDrivetrain[T: SomeFloat](w: var PhysicsWorld[T]; vi: int; h, forwardSpeed: T) =
  let nW = min(w.vehicleSystem.vehicles[vi].wheels.len, MaxDrivetrainWheels)
  let d = addr w.vehicleSystem.vehicles[vi].drivetrain
  let torqueE = d[].state.engineTorque
  let torqueF = d[].frictionTorque
  let tau = d[].state.clutchTorque
  let engineStart = d[].engineStart
  let engineEnd = d[].state.omegaE
  # Phase-consistent ledger (Note 330 amendment).
  # Phase 1: engine torque and engine friction move the engine from start to free speed;
  # tires and brakes independently move the wheels to their free speeds.
  # Phase 2: the clutch alone moves the engine and wheels from free speeds to final speeds.
  let engineFree = engineStart + h * (torqueE - torqueF) / d[].engine.inertia
  let engineFreeMid = (engineStart + engineFree) / T(2)
  let engineClutchMid = (engineFree + engineEnd) / T(2)
  var driveMid = T(0)
  var driveWork = T(0)
  var slipping = false

  for i in 0 ..< nW:
    if not d[].wheelDriven[i]:
      continue
    let wheel = unsafeAddr w.vehicleSystem.vehicles[vi].states[i]
    let mid = (d[].wheelFree[i] + wheel[].omega) / T(2)
    let jac = d[].wheelJ[i]
    driveMid += jac * mid
    driveWork += h * jac * tau * mid
    if d[].wheelHeld[i] and wheel[].omega != T(0):
      inc d[].heldViolations
    if wheel[].inContact:
      let tireSpeed = wheel[].omega * w.vehicleSystem.vehicles[vi].wheels[i].radius
      let denom = max(max(abs(d[].wheelVx[i]), abs(tireSpeed)), T(0.05))
      let slipRatio = abs(tireSpeed - d[].wheelVx[i]) / denom
      if slipRatio > d[].transmission.slipLimit:
        slipping = true

  let engineWork = h * torqueE * engineFreeMid
  let frictionWork = h * torqueF * engineFreeMid
  let heat = clutchHeatStep(h, tau, engineClutchMid, driveMid)
  let inertia = d[].engine.inertia
  let deltaEnginePhase = T(0.5) * inertia * (engineFree - engineStart) * (engineFree + engineStart)
  let deltaClutchPhase = T(0.5) * inertia * (engineEnd - engineFree) * (engineEnd + engineFree)
  let deltaEnergy = T(0.5) * inertia * (engineEnd - engineStart) * (engineEnd + engineStart)
  let balanceEnginePhase = engineWork - frictionWork - deltaEnginePhase
  let balanceClutchPhase = -heat - driveWork - deltaClutchPhase
  let balance = engineWork - frictionWork - heat - driveWork - deltaEnergy
  let scale = abs(engineWork) + abs(frictionWork) + abs(heat) + abs(driveWork) +
              abs(deltaEnginePhase) + abs(deltaClutchPhase)
  # Every phase, and their telescoping sum, is gated on the same step-wide energy flow.
  # Gating phases separately prevents errors in opposite phases from cancelling.
  let absStep = maxLedgerResidual(
    maxLedgerResidual(maxLedgerResidual(abs(balance), abs(balanceEnginePhase)), abs(balanceClutchPhase)),
    abs(deltaEnergy - deltaEnginePhase - deltaClutchPhase))
  let residual = ledgerRelativeResidual(absStep, scale)

  let flow = max(max(max(abs(float64(engineWork)), abs(float64(frictionWork))),
                     max(abs(float64(heat)), abs(float64(driveWork)))),
                 max(abs(float64(deltaEnergy)), max(abs(float64(deltaEnginePhase)), abs(float64(deltaClutchPhase)))))
  let absBalance = float64(absStep)
  d[].lastFlowResidual = ledgerRelativeResidual(absBalance, flow)
  d[].lastAbsResidual = absBalance
  d[].lastLedgerBalance = float64(balance)
  d[].lastLedgerFlow = float64(scale)
  d[].ledgerAbsResidualMax = maxLedgerResidual(d[].ledgerAbsResidualMax, absBalance)
  d[].ledgerFlowResidualMax = maxLedgerResidual(d[].ledgerFlowResidualMax, d[].lastFlowResidual)

  d[].state.engineWork += engineWork
  d[].state.frictionWork += frictionWork
  d[].state.clutchHeat += heat
  d[].state.driveWork += driveWork
  d[].state.lastEngineWork = engineWork
  d[].state.lastClutchHeat = heat
  d[].state.lastResidual = residual
  if residual > d[].state.ledgerResidualMax or residual != residual:
    d[].state.ledgerResidualMax = residual

  # Driven-side speed in the currently selected gear, including while that gear is being switched in.
  var selectedRatio = T(0)
  if d[].state.gear < 0:
    selectedRatio = d[].transmission.reverseRatio
  elif d[].state.gear > 0 and d[].state.gear <= d[].transmission.gearCount:
    selectedRatio = d[].transmission.gearRatios[int(d[].state.gear) - 1]
  var outputSpeed = T(0)
  for a in 0 ..< min(4, w.vehicleSystem.vehicles[vi].axles.len):
    let split = d[].axleTorqueSplit[a]
    if split > T(0):
      let ax = w.vehicleSystem.vehicles[vi].axles[a]
      for i in [ax.leftWheel, ax.rightWheel]:
        if i >= 0 and i < nW:
          outputSpeed += selectedRatio * d[].axleFinalDrive[a] * split / T(2) *
                         w.vehicleSystem.vehicles[vi].states[i].omega
  d[].state.driveRpm = abs(rpmFromOmega(outputSpeed))

  let throttle = w.vehicleSystem.vehicles[vi].controls.throttle
  if d[].transmission.mode == tmAuto:
    updateAutoTransmission(d[].state, d[].transmission, h, rpmFromOmega(engineEnd),
      engineEnd >= engineStart, slipping, throttle, forwardSpeed)
  else:
    updateManualTransmission(d[].state, d[].transmission, d[].inputs.gearRequest, d[].inputs.clutchPedal)
