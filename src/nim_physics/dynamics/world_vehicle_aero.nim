## Build Slice 82 amendment: opt-in quadratic aerodynamic drag on the vehicle chassis.

proc setVehicleAeroDrag*[T: SomeFloat](w: var PhysicsWorld[T]; vIdx: int32; cdA: T;
                                      airDensity: T = T(1.225)): bool {.discardable.} =
  ## Sets drag area [m^2] and air density [kg/m^3]. cdA = 0 disables drag.
  ## Air density 0 selects standard air. Accumulated dissipation is retained.
  if vIdx < 0 or int(vIdx) >= w.vehicleSystem.vehicles.len: return false
  if not isFiniteBits(cdA) or not isFiniteBits(airDensity) or cdA < T(0) or airDensity < T(0):
    return false
  let v = addr w.vehicleSystem.vehicles[int(vIdx)]
  v[].aeroCdA = cdA
  v[].aeroAirDensity = airDensity
  true

proc applyVehicleAeroDrag[T: SomeFloat](w: var PhysicsWorld[T]; vi, dIdx: int; h: T; initialVel, chassisWheelForce: Vec3[T]) =
  ## Separate chassis phase in still air. Drag acts through the centre of mass.
  let v = addr w.vehicleSystem.vehicles[vi]
  let cdA = v[].aeroCdA
  let rho = if v[].aeroAirDensity == T(0): T(vehicleAero.StandardAirDensity) else: v[].aeroAirDensity
  if not isFiniteBits(cdA) or not isFiniteBits(rho) or cdA < T(0) or rho < T(0):
    # Direct assignment of invalid parameters must not silently pass the energy ledger.
    v[].aeroLedger.residualMax = T(Inf)
    v[].aeroLedger.absResidualMax = Inf
    return
  let invM = w.arena.states[dIdx].invMass
  let before = w.arena.states[dIdx].linVel
  let speed = length(before)
  let factor = vehicleAero.quadraticDragStepFactor(speed, cdA, rho, invM, h)
  let mass = if invM > T(0): T(1) / invM else: T(0)
  var force = zeroVec3[T]()
  var heat, deltaKE = T(0)
  if factor != T(0):
    let endFactor = T(1) - factor
    let c = vehicleAero.quadraticDragCoefficient(cdA, rho)
    # Mean drag uses the initial speed as its coefficient and the implied final velocity.
    force = before * (-c * speed * endFactor)
    let after = before - before * factor
    w.arena.states[dIdx].linVel = after
    let actual = w.arena.states[dIdx].linVel
    let mid = (before + actual) * T(0.5)
    heat = -h * dot(force, mid)
    deltaKE = T(0.5) * mass * dot(actual - before, actual + before)
  let balance = -heat - deltaKE
  let aeroFlow = abs(heat) + abs(deltaKE)
  let residual = ledgerRelativeResidual(balance, aeroFlow)

  # Combined vehicle ledger: drivetrain phases, wheel forces on the chassis, and aerodynamic drag.
  let wheelWork = h * dot(chassisWheelForce, (initialVel + before) * T(0.5))
  let wheelDeltaKE = T(0.5) * mass * dot(before - initialVel, before + initialVel)
  var combinedFlow = float64(aeroFlow) + abs(float64(wheelWork)) + abs(float64(wheelDeltaKE))
  var combinedAbs = maxLedgerResidual(abs(float64(balance)),
    abs(float64(wheelWork) - float64(wheelDeltaKE)))
  var combinedBalance = float64(balance) + float64(wheelWork) - float64(wheelDeltaKE)
  if v[].drivetrain.enabled:
    let d = addr v[].drivetrain
    combinedFlow += d[].lastLedgerFlow
    combinedAbs = maxLedgerResidual(combinedAbs, d[].lastAbsResidual)
    combinedBalance += d[].lastLedgerBalance
  combinedAbs = maxLedgerResidual(combinedAbs, abs(combinedBalance))
  let combined = T(ledgerRelativeResidual(combinedAbs, combinedFlow))

  v[].aeroLedger.force = force
  v[].aeroLedger.lastHeat = heat
  v[].aeroLedger.heat += heat
  v[].aeroLedger.lastDeltaKE = deltaKE
  v[].aeroLedger.residualMax = maxLedgerResidual(v[].aeroLedger.residualMax, residual)
  v[].aeroLedger.vehicleResidualLast = combined
  v[].aeroLedger.vehicleResidualMax = maxLedgerResidual(v[].aeroLedger.vehicleResidualMax, combined)
  v[].aeroLedger.lastAbsResidual = abs(float64(balance))
  v[].aeroLedger.absResidualMax = maxLedgerResidual(v[].aeroLedger.absResidualMax, abs(float64(balance)))
  if v[].drivetrain.enabled:
    let d = addr v[].drivetrain
    d[].state.lastResidual = maxLedgerResidual(d[].state.lastResidual, combined)
    d[].state.ledgerResidualMax = maxLedgerResidual(d[].state.ledgerResidualMax, combined)
    d[].lastAbsResidual = maxLedgerResidual(d[].lastAbsResidual, combinedAbs)
    d[].ledgerAbsResidualMax = maxLedgerResidual(d[].ledgerAbsResidualMax, combinedAbs)
