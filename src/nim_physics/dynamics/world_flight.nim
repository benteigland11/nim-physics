## DF-1 flight integration. Included from world.nim.

type
  AircraftState*[T: SomeFloat] = object
    body*: BodyHandle
    position*, velocity*: Vec3[T]
    orientation*: Quat[T]              ## aerodynamic; export order x,y,z,w
    rates*: Vec3[T]                    ## aerospace
    heading*, pitch*, bank*: T
    airspeed*, alpha*, beta*, mach*, altitudeM*: T
    loadFactors*: Vec3[T]              ## nx, ny, nz
    surfaces*, controls*: FlightCommand[T]
    power*, thrust*, mass*: T
    mode*: FlightControlMode
    controllerUpdates*: uint64
    controllerIntegrals*: tuple[alpha, speed: T]
    flags*, stickyFlags*: FlightFlags


const FlightEnvelopeFlags = {ffAlpha, ffBeta, ffElevator, ffAileron, ffRudder, ffThrottle,
  ffAtmosphere, ffEngineAltitude, ffMach}

func flIndex[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): int =
  let k = int(id.slot)
  checkFlight(k < w.flight.slots.len, "stale aircraft identifier")
  let a = addr w.flight.slots[k]
  checkFlight(a.active and a.generation == id.generation and a.body == id.body,
    "stale aircraft identifier")
  k

func flLive[T: SomeFloat](w: PhysicsWorld[T]; i: int): FlightCheckpoint[T] {.inline.} =
  let p = w.emLivePose(i)
  FlightCheckpoint[T](pos: p.pos, rot: p.rot, linVel: w.arena.states[i].linVel,
    angVel: w.arena.states[i].angVel)

func flCommitted[T: SomeFloat](w: PhysicsWorld[T]; i: int): FlightCheckpoint[T] {.inline.} =
  FlightCheckpoint[T](pos: w.arena.sims[i].pos, rot: w.arena.sims[i].rot,
    linVel: w.arena.states[i].linVel, angVel: w.arena.states[i].angVel)

func flAeroOrientation[T: SomeFloat](a: AircraftRecord[T]; c: FlightCheckpoint[T]): Quat[T] {.inline.} =
  c.rot * conj(a.principalRot)

func flAirBody[T: SomeFloat](qa: Quat[T]; v, wind: Vec3[T]): Vec3[T] {.inline.} =
  engineToAerospace(rotate(conj(qa), v - wind))

func flRates[T: SomeFloat](qa: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  engineToAerospace(rotate(conj(qa), v))

func flEvaluate[T: SomeFloat](s: AircraftSet[T]; env: FlightEnvironment[T]; c: FlightCheckpoint[T];
    principalRot: Quat[T]; power: T; surfaces: FlightCommand[T]; loadMode: FlightLoadMode): FlightWrench[T] =
  let qa = c.rot * conj(principalRot)
  let av = flAirBody(qa, c.linVel, env.wind)
  if loadMode == flmRigidOnly:
    let ad = airAngles(av)
    result.air = flightAir(env.atmosphere, c.pos.y, ad.speed)
    result.flags = result.air.flags
    if ad.speed < T(5): result.flags.incl ffLowSpeed
    return
  aircraftWrench(s, av, flRates(qa, c.angVel), c.pos.y, power, surfaces, env.atmosphere, env.boundary)

func flDiagnostic(fault: NumericalFault; phase: NumericalPhase; i: int; field: cstring): NumericalDiagnostic =
  numericalDiagnostic(fault, phase, nsFlight, i, field)

proc flLatch[T: SomeFloat](w: var PhysicsWorld[T]; fault: NumericalFault; i: int; field: cstring) =
  if w.flight.fault.isOk:
    w.flight.fault = flDiagnostic(fault, npPostStep, i, field)
    if i >= 0 and i < w.arena.sims.len:
      w.flight.fault.handle = packBodyHandle(w.arena.sims[i].handle)

func flConflict[T: SomeFloat](w: PhysicsWorld[T]; h: BodyHandle): bool =
  for k in 0 ..< w.aeroSystem.attachments.len:
    if w.aeroSystem.attachments[k].active and w.aeroSystem.attachments[k].body == h: return true
  for k in 0 ..< w.variableMassSystem.vehicles.len:
    if w.variableMassSystem.vehicles[k].alive and w.variableMassSystem.vehicles[k].body == h: return true
  for k in 0 ..< w.propulsionSystem.propellers.len:
    if w.propulsionSystem.propellers[k].body == h: return true
  for k in 0 ..< w.propulsionSystem.rudders.len:
    if w.propulsionSystem.rudders[k].body == h: return true
  for k in 0 ..< w.propulsionSystem.hulls.len:
    if w.propulsionSystem.hulls[k].body == h: return true
  false

func flRecordFinite[T: SomeFloat](a: AircraftRecord[T]): bool =
  finiteFlightData(a.power) and finiteCommand(a.surfaces) and finiteCommand(a.direct) and
    finiteFlightData(a.autopilot) and finiteFlightData(a.controller) and finiteWrench(a.wrench) and
    finiteFlightData(a.ledger) and finiteCheckpoint(a.checkpoint) and finiteCommand(default(FlightCommand[T]))

func flFiniteDiagnostic[T: SomeFloat](w: PhysicsWorld[T]; phase: NumericalPhase): NumericalDiagnostic =
  let f = addr w.flight
  if not isFiniteBits(f.timeS) or not finiteVec(f.env.wind):
    return flDiagnostic(nfNonFinite, phase, -1, cstring("flight.environment"))
  for k in 0 ..< f.slots.len:
    if not f.slots[k].active: continue
    template a: untyped = f.slots[k]
    let i = int(w.arena.denseIndex(a.body))
    if not flRecordFinite(a):
      return flDiagnostic(nfNonFinite, phase, i, cstring("flight.state"))

func flightDiagnostic[T: SomeFloat](w: PhysicsWorld[T]; phase: NumericalPhase): NumericalDiagnostic =
  if not w.flight.flightUsed: return
  if phase != npPreStep:
    result = flFiniteDiagnostic(w, phase)
    return
  result = flFiniteDiagnostic(w, phase)
  if not result.isOk: return
  if w.flight.liveCount == 0: return
  let g = w.cfg.gravity
  let zeroG = g.x == T(0) and g.y == T(0) and g.z == T(0)
  for k in 0 ..< w.flight.slots.len:
    if not w.flight.slots[k].active: continue
    template a: untyped = w.flight.slots[k]
    let i = int(w.arena.denseIndex(a.body))
    if not w.arena.isAlive(a.body) or i < 0:
      return flDiagnostic(nfOutOfRange, phase, -1, cstring("flight.body"))
    template sim: untyped = w.arena.sims[i]
    let c = flCommitted(w, i)
    if not finiteCheckpoint(c):
      return flDiagnostic(nfNonFinite, phase, i, cstring("flight.bodyState"))
    if sim.kind != btDynamic:
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.dynamicBody"))
    if w.cfg.gyroMode != gmImplicitEuler:
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.gyroMode"))
    if sim.linDamping != T(0) or sim.angDamping != T(0):
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.damping"))
    if sim.gravityScale != T(1):
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.gravityScale"))
    if w.arena.states[i].invMass != a.installedInvMass or sim.invMass != a.installedInvMass or
        sim.invInertiaBody != a.installedInvInertia:
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.massProperties"))
    if not finiteVec(g) or not (zeroG or (g.x == T(0) and g.z == T(0) and g.y < T(0))):
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.gravity"))
    if a.mode == fcmAutopilot and zeroG:
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.autopilotGravity"))
    if flConflict(w, a.body):
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.conflictingAttachment"))
    try:
      var surfaces = a.surfaces
      if a.mode == fcmDirectBypassActuators: surfaces = a.direct
      let wr = flEvaluate(w.flight.sets[k], w.flight.env, c, a.principalRot, a.power, surfaces, a.loadMode)
      if not finiteWrench(wr):
        return flDiagnostic(nfNonFinite, phase, i, cstring("flight.wrench"))
      if w.flight.env.boundary == bpStrict and (wr.flags * FlightEnvelopeFlags) != {}:
        return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.envelope"))
    except FlightError:
      return flDiagnostic(nfOutOfRange, phase, i, cstring("flight.altitude"))

proc setFlightEnvironment*[T: SomeFloat](w: var PhysicsWorld[T]; env: FlightEnvironment[T]) =
  assertFlightFloat(T)
  checkFlight(finiteVec(env.wind), "flight wind is not finite")
  w.flight.env = env

func flightEnvironment*[T: SomeFloat](w: PhysicsWorld[T]): FlightEnvironment[T] = w.flight.env
func flightTime*[T: SomeFloat](w: PhysicsWorld[T]): float64 = w.flight.timeS

proc flEnterAutopilot[T: SomeFloat](a: var AircraftRecord[T]; cmd: AutopilotCommand[T]) =
  if a.mode != fcmAutopilot:
    var previous = a.direct
    previous.elevator = a.surfaces.elevator
    previous.aileron = a.surfaces.aileron
    previous.rudder = a.surfaces.rudder
    resetAutopilot(a.controller, previous)
  a.mode = fcmAutopilot
  a.autopilot = cmd

proc addAircraft*[T: SomeFloat](w: var PhysicsWorld[T]; s: AircraftSet[T];
    init: AircraftInit[T]): AircraftId =
  assertFlightFloat(T)
  validateAircraftSet(s)
  checkFlight(finiteVec(init.position) and finiteVec(init.velocity) and finiteVec(init.rates),
    "initial aircraft state is not finite")
  let q = init.orientation
  checkFlight(allFinite4(q.x, q.y, q.z, q.w), "initial aircraft orientation is not finite")
  let qn = sqrt(float64(q.x)*float64(q.x) + float64(q.y)*float64(q.y) +
    float64(q.z)*float64(q.z) + float64(q.w)*float64(q.w))
  checkFlight(abs(qn - 1.0) <= 1e-4, "initial aircraft orientation must be a unit quaternion")
  checkFlight(isFiniteBits(init.power) and init.power >= T(0) and init.power <= T(100),
    "initial engine power must be in [0, 100]")
  let command = limitFlightCommand(s, init.command, w.flight.env.boundary)
  let surfaces = limitFlightCommand(s, init.surfaces, w.flight.env.boundary)
  checkFlight(isFiniteBits(T(1) / s.mass), "aircraft mass is too small")
  let orientation = normalize(q)
  let children = [
    compoundChildInput(boxShape(vec3(T(7.5), T(1.0), T(1.0))), mass = s.mass * T(0.8)),
    compoundChildInput(boxShape(vec3(T(2.0), T(0.2), T(4.572))),
      localXf = transform(identityQuat[T](), vec3(T(-1), T(0), T(0))), mass = s.mass * T(0.2))]
  let built = buildCompoundShapeWithMass[T](children, s.mass, inertiaToEngine(s.inertiaBody))
  let omega = rotate(orientation, aerospaceToEngine(init.rates))
  checkFlight(finiteVec(omega), "initial aircraft angular velocity is not finite")
  let initial = FlightCheckpoint[T](pos: init.position, rot: orientation, linVel: init.velocity, angVel: omega)
  let wr = flEvaluate(s, w.flight.env, initial, identityQuat[T](), init.power, surfaces.cmd, init.loadMode)
  checkFlight(finiteWrench(wr), "initial aircraft loads are not finite")

  var copied = s
  let digest = aircraftDigest(copied)
  var slot = -1
  for k in 0 ..< w.flight.slots.len:
    if not w.flight.slots[k].active:
      slot = k
      break

  let body = w.createCompoundBody(built, authoringPos = init.position, authoringRot = orientation,
    linVel = init.velocity, angVel = omega, linDamping = T(0), angDamping = T(0),
    gravityScale = T(1), ccdEnabled = true)
  let i = int(w.arena.denseIndex(body))
  var generation = 1'u32
  if slot >= 0: generation = w.flight.slots[slot].generation
  var a = AircraftRecord[T](
    active: true, generation: generation, body: body,
    principalRot: built.massProps.principalRot, principalInertia: built.massProps.principalInertia,
    installedInvMass: w.arena.states[i].invMass, installedInvInertia: w.arena.sims[i].invInertiaBody,
    power: init.power, surfaces: surfaces.cmd, direct: command.cmd, mode: init.mode,
    loadMode: init.loadMode, commandFlags: command.flags + surfaces.flags)
  a.flags = command.flags + surfaces.flags
  a.stickyFlags = a.flags
  if init.mode == fcmAutopilot:
    resetAutopilot(a.controller, a.surfaces)
  a.checkpoint = flCommitted(w, i)
  a.ledger.initialEnergyJ = flightEnergy(a, float64(s.mass), w.cfg.gravity, a.checkpoint)
  if slot < 0:
    slot = w.flight.slots.len
    w.flight.slots.add a
    w.flight.sets.add move(copied)
    w.flight.digests.add digest
    w.flight.scratch.add FlightScratch[T]()
  else:
    w.flight.slots[slot] = a
    w.flight.sets[slot] = move(copied)
    w.flight.digests[slot] = digest
    w.flight.scratch[slot] = FlightScratch[T]()
  inc w.flight.liveCount
  AircraftId(body: body, slot: uint32(slot), generation: generation)

proc flDeactivate[T: SomeFloat](w: var PhysicsWorld[T]; k: int) =
  let generation = w.flight.slots[k].generation + 1'u32
  w.flight.slots[k] = AircraftRecord[T](active: false, generation: generation)
  dec w.flight.liveCount

proc removeAircraft*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId) =
  let k = flIndex(w, id)
  flDeactivate(w, k)

proc flightDestroyBody[T](w: var PhysicsWorld[T]; h: BodyHandle) =
  for k in 0 ..< w.flight.slots.len:
    if w.flight.slots[k].active and w.flight.slots[k].body == h:
      flDeactivate(w, k)

proc setControls*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId;
    cmd: FlightCommand[T]; bypassActuators: bool = false) =
  let k = flIndex(w, id)
  let c = limitFlightCommand(w.flight.sets[k], cmd, w.flight.env.boundary)
  template a: untyped = w.flight.slots[k]
  a.direct = c.cmd
  a.mode = if bypassActuators: fcmDirectBypassActuators else: fcmDirect
  a.commandFlags = c.flags
  a.flags = a.flags + c.flags
  a.stickyFlags = a.stickyFlags + c.flags

proc setAutopilot*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId;
    cmd: AutopilotCommand[T]) =
  let k = flIndex(w, id)
  checkFlight(finiteAutopilot(cmd), "autopilot command is not finite")
  flEnterAutopilot(w.flight.slots[k], cmd)
  w.flight.slots[k].commandFlags = {}

proc setFlightSchedule*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId;
    schedule: FlightSchedule[T]) =
  let k = flIndex(w, id)
  var checked = schedule
  for j in 0 ..< checked.len:
    template e: untyped = checked[j]
    checkFlight(isFiniteBits(e.timeS) and e.timeS >= 0.0, "flight schedule time must be finite and non-negative")
    if j > 0:
      checkFlight(e.timeS > checked[j - 1].timeS, "flight schedule times must be strictly increasing")
    checkFlight(finiteCommand(e.controls) and finiteAutopilot(e.autopilot), "flight schedule command is not finite")
    if e.mode != fcmAutopilot:
      let c = limitFlightCommand(w.flight.sets[k], e.controls, w.flight.env.boundary)
      e.controls = c.cmd
  let tol = flightTimeTolerance[T](w.flight.timeS)
  var cursor = 0
  while cursor < checked.len and checked[cursor].timeS < w.flight.timeS - tol:
    inc cursor
  # Preserve unclamped schedule entries so that clamping is flagged when each entry is applied.
  w.flight.slots[k].schedule = schedule
  w.flight.slots[k].scheduleCursor = cursor

func flLoadFactors[T: SomeFloat](wr: FlightWrench[T]; mass: T; g: Vec3[T]): Vec3[T] =
  let gm = length(flightVec64(g))
  if gm == 0.0: return zeroVec3[T]()
  let f = wr.aeroForce + wr.thrustForce
  let d = float64(mass) * gm
  vec3(T(float64(f.x) / d), T(float64(f.y) / d), T(-float64(f.z) / d))

func aircraftState*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): AircraftState[T] =
  let k = flIndex(w, id)
  template a: untyped = w.flight.slots[k]
  template s: untyped = w.flight.sets[k]
  let i = int(w.arena.denseIndex(a.body))
  checkFlight(i >= 0, "aircraft body no longer exists")
  let c = flCommitted(w, i)
  let qa = flAeroOrientation(a, c)
  let av = flAirBody(qa, c.linVel, w.flight.env.wind)
  let ad = airAngles(av)
  let air = flightAir(w.flight.env.atmosphere, c.pos.y, ad.speed)
  let e = flightEuler(qa)
  var wr = a.wrench
  var flags = a.flags
  if not w.flight.scratch[k].started:
    wr = flEvaluate(s, w.flight.env, c, a.principalRot, a.power, a.surfaces, a.loadMode)
    flags = wr.flags + a.commandFlags
  result = AircraftState[T](body: a.body, position: c.pos, velocity: c.linVel, orientation: qa,
    rates: flRates(qa, c.angVel), heading: e.heading, pitch: e.pitch, bank: e.bank,
    airspeed: ad.speed, alpha: ad.alpha, beta: ad.beta, mach: air.mach, altitudeM: c.pos.y,
    loadFactors: flLoadFactors(wr, s.mass, w.cfg.gravity), surfaces: a.surfaces,
    controls: (if a.mode == fcmAutopilot and a.controller.started: a.controller.held else: a.direct),
    power: a.power, thrust: wr.thrust, mass: s.mass, mode: a.mode,
    controllerUpdates: a.controller.updates,
    controllerIntegrals: (alpha: a.controller.alphaIntegral, speed: a.controller.speedIntegral),
    flags: flags, stickyFlags: a.stickyFlags)

func aircraftLastWrench*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): FlightWrench[T] =
  ## Last stored flight evaluation, or the initial evaluation before the first step.
  let k = flIndex(w, id)
  template a: untyped = w.flight.slots[k]
  if w.flight.scratch[k].started: a.wrench
  else: flEvaluate(w.flight.sets[k], w.flight.env, a.checkpoint, a.principalRot,
    a.power, a.surfaces, a.loadMode)

func aircraftLastEntry*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): tuple[
    position, velocity, rates: Vec3[T]; orientation: Quat[T]] =
  ## Live aerodynamic state used by the last flight evaluation.
  let k = flIndex(w, id)
  let c = w.flight.scratch[k].entry
  let qa = flAeroOrientation(w.flight.slots[k], c)
  (c.pos, c.linVel, flRates(qa, c.angVel), qa)

func flightEnergyLedger*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): FlightEnergyLedger =
  w.flight.slots[flIndex(w, id)].ledger

func flightEnergyClosure*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): FlightClosure =
  let k = flIndex(w, id)
  template a: untyped = w.flight.slots[k]
  let i = int(w.arena.denseIndex(a.body))
  checkFlight(i >= 0, "aircraft body no longer exists")
  let c = if w.flight.inFrame: flLive(w, i) else: flCommitted(w, i)
  closure(a.ledger, flightEnergy(a, float64(w.flight.sets[k].mass), w.cfg.gravity, c))

func flightIslandRuns*[T: SomeFloat](w: PhysicsWorld[T]): uint64 =
  ## Number of outer steps dispatched to the island-parallel solver.
  w.flight.islandRuns

func flightKernelSubsteps*[T: SomeFloat](w: PhysicsWorld[T]; kernel: FlightKernel): uint64 =
  w.flight.kernelSubsteps[kernel]

proc clearAircraftStickyFlags*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId) =
  let k = flIndex(w, id)
  w.flight.slots[k].stickyFlags = {}

func flightIslandEligibleForTest*[T: SomeFloat](w: PhysicsWorld[T]): bool =
  ## Reports whether the world's active subsystems permit island-parallel stepping,
  ## excluding the contact and island-count thresholds.
  w.flight.liveCount == 0 and not w.hasActivePreSolveFields() and
    not w.hasActivePostSolveSubsystems() and w.hydro.count == 0

proc beginFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T; kernel: FlightKernel) =
  let first = not w.flight.inFrame
  w.flight.inFrame = true
  inc w.flight.kernelSubsteps[kernel]
  let timeS = w.flight.timeS
  let tol = flightTimeTolerance[T](timeS)
  for k in 0 ..< w.flight.slots.len:
    if not w.flight.slots[k].active: continue
    template a: untyped = w.flight.slots[k]
    template s: untyped = w.flight.sets[k]
    template sc: untyped = w.flight.scratch[k]
    let i = int(w.arena.denseIndex(a.body))
    if i < 0 or not w.arena.isAlive(a.body):
      flLatch(w, nfOutOfRange, -1, cstring("flight.body"))
      continue
    let c = flLive(w, i)
    let m = float64(s.mass)
    if first:
      a.flags.excl ffContact
    if not sameFlightCheckpoint(c, a.checkpoint):
      let de = flightKineticDelta(a, m, a.checkpoint, c) +
        flightPotentialDelta(m, w.cfg.gravity, a.checkpoint.pos, c.pos)
      if first: addDiscrete(a.ledger, dwExternalEdit, de)
      else: addDiscrete(a.ledger, dwOther, de)
    if w.arena.isSleeping(i):
      w.wakeBody(a.body)
    sc.start = c
    sc.afterFlight = c

    while a.scheduleCursor < a.schedule.len and a.schedule[a.scheduleCursor].timeS <= timeS + tol:
      let e = a.schedule[a.scheduleCursor]
      inc a.scheduleCursor
      if e.mode == fcmAutopilot:
        flEnterAutopilot(a, e.autopilot)
        a.commandFlags = {}
      else:
        let lc = limitFlightCommand(s, e.controls, bpClampFlag)
        a.direct = lc.cmd
        a.mode = e.mode
        a.commandFlags = lc.flags

    if a.mode == fcmAutopilot and w.flight.fault.isOk:
      try:
        let qa = flAeroOrientation(a, c)
        let before = a.controller.updates
        let ctlOut = updateAutopilot(a.controller, s, a.autopilot,
          ControllerInput[T](position: c.pos, velocity: c.linVel, rates: flRates(qa, c.angVel),
            orientation: qa, surfaces: a.surfaces),
          w.flight.env.atmosphere, w.flight.env.wind, -w.cfg.gravity.y, timeS)
        if a.controller.updates != before or ffLowSpeed in ctlOut.flags:
          sc.controllerFlags = ctlOut.flags
        if not finiteCommand(ctlOut.cmd) or not finiteFlightData(a.controller):
          flLatch(w, nfNonFinite, i, cstring("flight.controller"))
      except FlightError:
        flLatch(w, nfOutOfRange, i, cstring("flight.controller"))
    elif a.mode != fcmAutopilot:
      sc.controllerFlags = {}

    if a.mode == fcmDirectBypassActuators:
      a.surfaces = a.direct

func flAngularDelta64[T: SomeFloat](w: PhysicsWorld[T]; i: int; torque: Vec3[T]; h: T): Vec3[T] {.inline.} =
  (w.arena.sims[i].invInertiaWorld * torque) * h

proc stepFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  let g = w.cfg.gravity
  for k in 0 ..< w.flight.slots.len:
    if not w.flight.slots[k].active: continue
    template a: untyped = w.flight.slots[k]
    template s: untyped = w.flight.sets[k]
    template sc: untyped = w.flight.scratch[k]
    let i = int(w.arena.denseIndex(a.body))
    if i < 0: 
      flLatch(w, nfOutOfRange, -1, cstring("flight.body"))
      continue
    let m = float64(s.mass)
    let p = flightVec64(a.principalInertia)
    let c0 = sc.start
    let c1 = flLive(w, i)
    let v0 = flightVec64(c0.linVel)
    let v1 = flightVec64(c1.linVel)
    let userForce = w.arena.sims[i].force
    let userTorque = w.arena.sims[i].torque
    var attributed = 0.0
    var dGravity, dExternal = 0.0
    if userForce == zeroVec3[T]():
      dGravity = linearKineticDelta(m, v0, v1)
    else:
      let vg = v0 + flightVec64(g) * float64(w.arena.sims[i].gravityScale) * float64(h)
      dGravity = linearKineticDelta(m, v0, vg)
      dExternal = linearKineticDelta(m, vg, v1)
    if lengthSq(userTorque) > T(0):
      let torqueDelta = flAngularDelta64(w, i, userTorque, h)
      let wa = principalAngularRate(c0, c0.angVel)
      let wb = principalAngularRate(c0, torqueDelta)
      dExternal += angularKineticDelta(p, wa, wa + wb)
    attributed = dGravity + dExternal
    if dGravity != 0.0: addDiscrete(a.ledger, dwGravity, dGravity)
    if dExternal != 0.0: addDiscrete(a.ledger, dwExternal, dExternal)
    let baseRemainder = flightKineticDelta(a, m, c0, c1) - attributed
    if baseRemainder != 0.0: addDiscrete(a.ledger, dwBaseRemainder, baseRemainder)
    sc.afterFlight = c1

    if not w.flight.fault.isOk: continue
    try:
      if not finiteCheckpoint(c1):
        raise newException(FlightError, "non-finite aircraft state")
      let wr = flEvaluate(s, w.flight.env, c1, a.principalRot, a.power, a.surfaces, a.loadMode)
      sc.entry = c1
      if not finiteWrench(wr):
        flLatch(w, nfNonFinite, i, cstring("flight.wrench"))
        continue
      a.wrench = wr
      a.flags = wr.flags + a.commandFlags + sc.controllerFlags + (a.flags * {ffContact})
      a.stickyFlags = a.stickyFlags + a.flags
      sc.started = true
      if w.flight.env.boundary == bpStrict and (wr.flags * FlightEnvelopeFlags) != {}:
        flLatch(w, nfOutOfRange, i, cstring("flight.envelope"))
        continue
      if a.loadMode == flmFull:
        let qa = flAeroOrientation(a, c1)
        let forces = [wr.thrustForce, wr.aeroForce]
        let moments = [wr.aeroMoment, wr.engineMoment]
        let invWorld = w.emLiveInvInertiaWorld(i, c1.rot)
        for j in 0 .. 1:
          let fw = rotate(qa, aerospaceToEngine(forces[j]))
          addPhysical(a.ledger, [fwThrust, fwAero][j], float64(h) * dot(flightVec64(fw), v1))
          let before = flightVec64(w.arena.states[i].linVel)
          w.arena.states[i].linVel = w.arena.states[i].linVel + (fw / s.mass) * h
          let after = flightVec64(w.arena.states[i].linVel)
          addDiscrete(a.ledger, [dwThrust, dwAero][j], linearKineticDelta(m, before, after))
        for j in 0 .. 1:
          let mw = rotate(qa, aerospaceToEngine(moments[j]))
          addPhysical(a.ledger, [fwAeroMoment, fwEngineMoment][j],
            float64(h) * dot(flightVec64(mw), flightVec64(c1.angVel)))
          let before = principalAngularRate(c1, w.arena.states[i].angVel)
          w.arena.states[i].angVel = w.arena.states[i].angVel + invWorld * (mw * h)
          let after = principalAngularRate(c1, w.arena.states[i].angVel)
          addDiscrete(a.ledger, [dwAeroMoment, dwEngineMoment][j], angularKineticDelta(p, before, after))
      sc.afterFlight = flLive(w, i)
      let cmd =
        if a.mode == fcmAutopilot:
          (if a.controller.started: a.controller.held else: limitFlightCommand(s, a.controller.held, bpClampFlag).cmd)
        else: a.direct
      a.power = enginePowerStep(a.power, cmd.throttle, h)
      if a.mode != fcmDirectBypassActuators:
        advanceFlightActuators(s, a.surfaces, cmd, h)
      if not finiteCheckpoint(sc.afterFlight) or not isFiniteBits(a.power) or not finiteCommand(a.surfaces):
        flLatch(w, nfNonFinite, i, cstring("flight.state"))
    except FlightError:
      sc.afterFlight = flLive(w, i)
      flLatch(w, nfNonFinite, i, cstring("flight.evaluation"))

proc flClose[T: SomeFloat](w: var PhysicsWorld[T]; k: int; current: FlightCheckpoint[T];
    previous: FlightCheckpoint[T]) =
  template a: untyped = w.flight.slots[k]
  let m = float64(w.flight.sets[k].mass)
  let dk = flightKineticDelta(a, m, previous, current)
  let dp = flightPotentialDelta(m, w.cfg.gravity, previous.pos, current.pos)
  if dk != 0.0: addDiscrete(a.ledger, dwOther, dk)
  if dp != 0.0: addDiscrete(a.ledger, dwPotential, dp)
  a.checkpoint = current

proc endFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  for k in 0 ..< w.flight.slots.len:
    if not w.flight.slots[k].active: continue
    let i = int(w.arena.denseIndex(w.flight.slots[k].body))
    if i < 0: continue
    let c = flLive(w, i)
    flClose(w, k, c, w.flight.scratch[k].afterFlight)
    if not finiteCheckpoint(c):
      flLatch(w, nfNonFinite, i, cstring("flight.state"))
  w.flight.timeS += float64(h)
  inc w.flight.substeps

proc finishFlightFrame[T: SomeFloat](w: var PhysicsWorld[T]) =
  if not w.flight.inFrame: return
  for k in 0 ..< w.flight.slots.len:
    if not w.flight.slots[k].active: continue
    let i = int(w.arena.denseIndex(w.flight.slots[k].body))
    if i >= 0:
      flClose(w, k, flLive(w, i), w.flight.slots[k].checkpoint)

proc commitFlightFrame[T: SomeFloat](w: var PhysicsWorld[T]) =
  if not w.flight.inFrame: return
  for k in 0 ..< w.flight.slots.len:
    if not w.flight.slots[k].active: continue
    let i = int(w.arena.denseIndex(w.flight.slots[k].body))
    if i >= 0:
      flClose(w, k, flCommitted(w, i), w.flight.slots[k].checkpoint)
  w.flight.inFrame = false

proc flCollectContacts[T: SomeFloat](w: var PhysicsWorld[T]) =
  template mark(events: untyped) =
    for j in 0 ..< events.len:
      for k in 0 ..< w.flight.slots.len:
        if w.flight.slots[k].active and
            (events[j].bodyA == w.flight.slots[k].body or events[j].bodyB == w.flight.slots[k].body):
          w.flight.slots[k].flags.incl ffContact
          w.flight.slots[k].stickyFlags.incl ffContact
  mark(w.lastContactEvents.beginEvents)
  mark(w.lastContactEvents.persistEvents)
  mark(w.lastContactEvents.hitEvents)

proc hashFlight[T](hs: var StateHasher; w: PhysicsWorld[T]) =
  hashFlightSystem(hs, w.flight)

func worldHasFlight*[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  ## True when the world contains flight state that DF-1 snapshots cannot save.
  w.flight.flightUsed

proc clearWorldFlight*[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Internal restore hook: DF-1 snapshots never contain flight state.
  w.flight = FlightSystem[T]()
