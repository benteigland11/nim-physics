## Cycle 265 prototype: world-wide pre/post validation wrappers over live src/.
import nim_physics
import cycle265_finite_check
export cycle265_finite_check

type
  NumericalPhase* = enum npPreStep, npPostStep, npApi, npCallback
  NumericalFault* = enum nfNone, nfNonFinite, nfOutOfRange, nfInvalidRotation
  NumericalPolicy* = enum npStrict, npSkipReported, npLegacyOff
  NumericalSubsystem* = enum
    nsNone, nsTime, nsConfig, nsBody, nsJoint, nsArticulation, nsGranular, nsMpm,
    nsEulerian, nsRod, nsEm, nsAero, nsVehicle, nsOrbital, nsMarine, nsMooring,
    nsPropulsion, nsFracture, nsStaticMesh, nsHeightField, nsCompound, nsCallback

  NumericalDiagnostic* = object
    fault*: NumericalFault
    phase*: NumericalPhase
    subsystem*: NumericalSubsystem
    index*, subIndex*: int32
    handle*: uint64
    field*, component*: cstring

  NumericalError* = object of ValueError
    diagnostic*: NumericalDiagnostic

  ## Process configuration; proposed as extra fields on PhysicsWorld, outside snapshots and hashes.
  ValidationState* = object
    policy*: NumericalPolicy
    last*: NumericalDiagnostic
    latched*: bool
    checkStaticGeometry*: bool

func describe*(d: NumericalDiagnostic): string =
  if d.fault == nfNone: return "ok"
  result = $d.phase & " " & $d.fault & " " & $d.subsystem & "[" & $d.index & "]." & $d.field
  if d.subIndex >= 0: result.add "[" & $d.subIndex & "]"
  if d.component != nil: result.add "." & $d.component

func hasBad*[X](x: X): bool =
  when X is float32 or X is float64:
    not isFiniteBits(x)
  elif X is (SomeOrdinal or string or pointer or proc):
    false
  elif X is distinct:
    false
  elif X is seq:
    when type(x[0]) is float32 or type(x[0]) is float64:
      firstBad(x) >= 0
    else:
      for i in 0 ..< x.len:
        if hasBad(x[i]): return true
      false
  elif X is array:
    for i in x.low .. x.high:
      if hasBad(x[i]): return true
    false
  elif X is object or X is tuple:
    for k, v in fieldPairs(x):
      if hasBad(v): return true
    false
  else:
    false

func locate[X](x: X; d: var NumericalDiagnostic; depth: int): bool =
  when X is float32 or X is float64:
    not isFiniteBits(x)
  elif X is (SomeOrdinal or string or pointer or proc):
    false
  elif X is distinct:
    false
  elif X is seq or X is array:
    for i in x.low .. x.high:
      if hasBad(x[i]):
        if d.subIndex < 0: d.subIndex = int32(i)
        return locate(x[i], d, depth + 1)
    false
  elif X is object or X is tuple:
    for k, v in fieldPairs(x):
      if hasBad(v):
        d.component = cstring(k)
        return locate(v, d, depth + 1)
    false
  else:
    false

func checkWorldFinite*[T](w: PhysicsWorld[T]; dt: T; phase = npPreStep;
                          includeStatic = true): NumericalDiagnostic =
  var d = NumericalDiagnostic(phase: phase, index: -1, subIndex: -1)
  template fail(f: NumericalFault; sub: NumericalSubsystem; idx: int; name: untyped) =
    d.fault = f
    d.subsystem = sub
    d.index = int32(idx)
    d.field = cstring(astToStr(name))
    return d

  template chk(sub: NumericalSubsystem; idx: int; obj: untyped; name: untyped) =
    if hasBad(obj.name):
      d.fault = nfNonFinite
      d.subsystem = sub
      d.index = int32(idx)
      d.field = cstring(astToStr(name))
      discard locate(obj.name, d, 0)
      when sub == nsBody:
        d.handle = packBodyHandle(w.arena.sims[idx].handle)
      return d

  let pre = phase == npPreStep
  if pre:
    if not isFiniteBits(dt): fail(nfNonFinite, nsTime, -1, dt)
    if dt <= T(0): return d
    chk(nsConfig, -1, w.cfg, gravity)
    chk(nsConfig, -1, w.cfg, contactHertz)
    chk(nsConfig, -1, w.cfg, contactDampingRatio)
    chk(nsConfig, -1, w.cfg, maxPenetrationBias)
    chk(nsConfig, -1, w.cfg, restitutionThreshold)
    chk(nsConfig, -1, w.cfg, hitEventThreshold)
    chk(nsConfig, -1, w.cfg, speculativeMargin)
    chk(nsConfig, -1, w.sleepCfg, maxMovement)
    chk(nsConfig, -1, w.sleepCfg, timeBeforeSleep)

  for i in 0 ..< w.arena.len:
    template b: untyped = w.arena.sims[i]
    template s: untyped = w.arena.states[i]
    chk(nsBody, i, b, pos)
    chk(nsBody, i, b, rot)
    chk(nsBody, i, s, linVel)
    chk(nsBody, i, s, angVel)
    chk(nsBody, i, b, force)
    chk(nsBody, i, b, torque)
    if pre:
      if b.rot.x == T(0) and b.rot.y == T(0) and b.rot.z == T(0) and b.rot.w == T(0):
        d.handle = packBodyHandle(b.handle)
        fail(nfInvalidRotation, nsBody, i, rot)
      chk(nsBody, i, s, invMass)
      chk(nsBody, i, b, invMass)
      chk(nsBody, i, b, invInertiaBody)
      chk(nsBody, i, b, friction)
      chk(nsBody, i, b, restitution)
      chk(nsBody, i, b, linDamping)
      chk(nsBody, i, b, angDamping)
      chk(nsBody, i, b, gravityScale)
      chk(nsBody, i, b, shape)

  if pre:
    for i in 0 ..< w.joints.len:
      if w.joints[i].alive and not w.joints[i].broken:
        chk(nsJoint, i, w.joints[i], def)
    if includeStatic:
      for i in 0 ..< w.staticMeshes.len:
        chk(nsStaticMesh, i, w.staticMeshes[i], verts)
      for i in 0 ..< w.heightFields.len:
        template hf: untyped = w.heightFields[i]
        chk(nsHeightField, i, hf, cellSizeX)
        chk(nsHeightField, i, hf, cellSizeZ)
        chk(nsHeightField, i, hf, origin)
        chk(nsHeightField, i, hf, heights)
  for i in 0 ..< w.compounds.len:
    # Compound children are geometry; still scan them before a step.
    if pre:
      for j in 0 ..< w.compounds[i].children.len:
        if hasBad(w.compounds[i].children[j]):
          d.fault = nfNonFinite
          d.subsystem = nsCompound
          d.index = int32(i)
          d.subIndex = int32(j)
          d.field = cstring("children")
          discard locate(w.compounds[i].children[j], d, 0)
          return d

  for i in 0 ..< w.articulations.len:
    template a: untyped = w.articulations[i]
    if a.alive:
      chk(nsArticulation, i, a, basePos)
      chk(nsArticulation, i, a, baseRot)
      chk(nsArticulation, i, a, baseVel)
      chk(nsArticulation, i, a, q)
      chk(nsArticulation, i, a, dq)
      if pre:
        chk(nsArticulation, i, a, tau)
        chk(nsArticulation, i, a, fExt)
        chk(nsArticulation, i, a, links)

  for i in 0 ..< w.granularSystems.len:
    template g: untyped = w.granularSystems[i]
    chk(nsGranular, i, g, pos)
    chk(nsGranular, i, g, vel)
    chk(nsGranular, i, g, omega)
    if g.pos.len > 0:
      let skin = if g.cfg.skin > T(0): g.cfg.skin else: T(0.3) * g.rMax
      let cell = T(2) * g.rMax + skin
      if not isFiniteBits(cell) or cell <= T(0):
        fail(nfOutOfRange, nsGranular, i, rMax)
      for j in 0 ..< g.pos.len:
        let p = g.pos[j]
        if not (abs(p.x / cell) < T(1e9) and abs(p.y / cell) < T(1e9) and abs(p.z / cell) < T(1e9)):
          d.subIndex = int32(j)
          fail(nfOutOfRange, nsGranular, i, pos)
    if pre:
      chk(nsGranular, i, g, cfg)
      chk(nsGranular, i, g, materials)
      chk(nsGranular, i, g, planes)
      chk(nsGranular, i, g, radius)
      chk(nsGranular, i, g, mass)
      chk(nsGranular, i, g, inertia)

  for i in 0 ..< w.mpmSystems.len:
    template m: untyped = w.mpmSystems[i].core
    if pre:
      chk(nsMpm, i, m, cfg)
      chk(nsMpm, i, m, materials)
    chk(nsMpm, i, m, particles)
    chk(nsMpm, i, m, particleTau)

  for i in 0 ..< w.eulerianFluids.len:
    template f: untyped = w.eulerianFluids[i]
    if pre:
      chk(nsEulerian, i, f, cfg)
    chk(nsEulerian, i, f, u)
    chk(nsEulerian, i, f, v)
    chk(nsEulerian, i, f, w)
    chk(nsEulerian, i, f, density)
    chk(nsEulerian, i, f, temperature)

  for i in 0 ..< w.cosseratRods.len:
    template r: untyped = w.cosseratRods[i].core
    chk(nsRod, i, r, pos)
    chk(nsRod, i, r, vel)
    chk(nsRod, i, r, rot)
    chk(nsRod, i, r, angVel)
    if pre:
      chk(nsRod, i, r, prevPos)
      chk(nsRod, i, r, prevRot)
      chk(nsRod, i, r, extForce)
      chk(nsRod, i, r, extTorque)
      chk(nsRod, i, w.cosseratRods[i], attachments)

  template em: untyped = w.emSystem
  if em.dipoles.len + em.conductors.len + em.sheets.len + em.loops.len + em.segments.len + em.particles.len > 0:
    chk(nsEm, -1, em, uniformB)
    chk(nsEm, -1, em, uniformE)
    for j in 0 ..< em.particles.len:
      chk(nsEm, j, em.particles[j], pos)
      chk(nsEm, j, em.particles[j], vel)
      if pre:
        chk(nsEm, j, em.particles[j], qOverM)
    if pre:
      for j in 0 ..< em.dipoles.len:
        chk(nsEm, j, em.dipoles[j], momentLocal)
        chk(nsEm, j, em.dipoles[j], softening)
      chk(nsEm, -1, em, conductors)
      chk(nsEm, -1, em, sheets)
      chk(nsEm, -1, em, loops)
      chk(nsEm, -1, em, segments)

  template ae: untyped = w.aeroSystem
  if ae.attachments.len > 0:
    if pre:
      chk(nsAero, -1, ae, rho)
      chk(nsAero, -1, ae, groundY)
    for j in 0 ..< ae.attachments.len:
      template at: untyped = ae.attachments[j]
      if at.active:
        if pre:
          chk(nsAero, j, at, incidence)
          chk(nsAero, j, at, controlDeflection)
          chk(nsAero, j, at, polar)
        chk(nsAero, j, at, wagY1)
        chk(nsAero, j, at, wagY2)
        chk(nsAero, j, at, omega)

  for j in 0 ..< w.vehicleSystem.vehicles.len:
    template v: untyped = w.vehicleSystem.vehicles[j]
    chk(nsVehicle, j, v, states)
    if pre:
      chk(nsVehicle, j, v, wheels)
      chk(nsVehicle, j, v, axles)
      chk(nsVehicle, j, v, controls)

  template ob: untyped = w.orbitalSystem
  if pre and ob.centrals.len + ob.spacecraft.len + ob.nbodyBodies.len > 0:
    chk(nsOrbital, -1, ob, centrals)
    chk(nsOrbital, -1, ob, spacecraft)
    chk(nsOrbital, -1, ob, nbodyG)
    chk(nsOrbital, -1, ob, nbodyEps)
    chk(nsOrbital, -1, ob, nbodyTheta)

  for j in 0 ..< w.marineSystem.bodies.len:
    chk(nsMarine, j, w.marineSystem.bodies[j], pronyStates)
    if pre:
      chk(nsMarine, j, w.marineSystem.bodies[j], addedMass)
      chk(nsMarine, j, w.marineSystem.bodies[j], morison)
  if pre and w.marineSystem.bodies.len > 0:
    chk(nsMarine, -1, w.marineSystem, env)
    chk(nsMarine, -1, w.marineSystem, steep)

  for j in 0 ..< w.mooringSystem.lines.len:
    if w.mooringSystem.lines[j].active:
      chk(nsMooring, j, w.mooringSystem.lines[j], pos)
      chk(nsMooring, j, w.mooringSystem.lines[j], vel)
      if pre:
        chk(nsMooring, j, w.mooringSystem.lines[j], extForce)
        chk(nsMooring, j, w.mooringSystem.lines[j], lineType)
        chk(nsMooring, -1, w.mooringSystem, env)

  for j in 0 ..< w.propulsionSystem.propellers.len:
    chk(nsPropulsion, j, w.propulsionSystem.propellers[j], rps)
    if pre:
      chk(nsPropulsion, j, w.propulsionSystem.propellers[j], cmdRps)
      chk(nsPropulsion, j, w.propulsionSystem.propellers[j], localPos)
      chk(nsPropulsion, j, w.propulsionSystem.propellers[j], axis)
  if pre:
    for j in 0 ..< w.propulsionSystem.rudders.len:
      chk(nsPropulsion, j, w.propulsionSystem.rudders[j], angle)
      chk(nsPropulsion, j, w.propulsionSystem.rudders[j], cmdAngle)
    chk(nsPropulsion, -1, w.propulsionSystem, hulls)

  if pre:
    for j in 0 ..< w.fractureSystem.bodies.len:
      if w.fractureSystem.bodies[j].active:
        chk(nsFracture, j, w.fractureSystem.bodies[j], desc)
  d

proc failWith*(vs: var ValidationState; d: NumericalDiagnostic): NumericalDiagnostic =
  vs.last = d
  if d.phase in {npPostStep, npCallback}: vs.latched = true
  result = d
  if vs.policy == npStrict:
    var e = newException(NumericalError, describe(d))
    e.diagnostic = d
    raise e

template guardedImpl(w, vs, dt, call) =
  block:
    var answer = default(NumericalDiagnostic)
    if vs.policy == npLegacyOff:
      call
    elif vs.latched:
      answer = vs.last
      if vs.policy == npStrict:
        var e = newException(NumericalError, "latched: " & describe(answer))
        e.diagnostic = answer
        raise e
    else:
      answer = checkWorldFinite(w, dt, npPreStep, vs.checkStaticGeometry)
      if answer.fault != nfNone:
        answer = failWith(vs, answer)
      elif dt > type(dt)(0):
        call
        answer = checkWorldFinite(w, dt, npPostStep)
        if answer.fault != nfNone:
          answer = failWith(vs, answer)
    answer

proc guardedStep*[T](w: var PhysicsWorld[T]; vs: var ValidationState; dt: T): NumericalDiagnostic =
  guardedImpl(w, vs, dt, w.step(dt))

proc guardedStepParallel*[T](w: var PhysicsWorld[T]; vs: var ValidationState; dt: T;
                             pool: var ForkJoinPool): NumericalDiagnostic =
  guardedImpl(w, vs, dt, w.stepParallel(dt, pool))

func initValidationState*(policy = npSkipReported; staticGeometry = true): ValidationState =
  ValidationState(policy: policy, checkStaticGeometry: staticGeometry)
