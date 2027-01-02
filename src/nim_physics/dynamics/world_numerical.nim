## Included by world.nim. World-wide numerical scans (Slice 67).

func geometryNeedsScan[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.numerical.geometryDirty or
  w.staticMeshes.len != w.numerical.meshCount or
  w.heightFields.len != w.numerical.heightFieldCount or
  w.compounds.len != w.numerical.compoundCount

func outsideDiagnostic[X, T](x: X; bound: T; d: var NumericalDiagnostic): bool =
  when X is (float32 or float64):
    abs(x) > T(bound)
  elif X is (SomeOrdinal or string or pointer or proc or cstring or distinct):
    false
  elif X is seq:
    block:
      var found = false
      when type(x[0]) is (float32 or float64):
        for i in 0 ..< x.len:
          if abs(x[i]) > bound:
            if d.subIndex < 0: d.subIndex = int32(i)
            found = true
            break
      else:
        for i in 0 ..< x.len:
          if outsideDiagnostic(x[i], bound, d):
            if d.subIndex < 0: d.subIndex = int32(i)
            found = true
            break
      found
  elif X is array:
    block:
      var found = false
      for i in low(X) .. high(X):
        if outsideDiagnostic(x[i], bound, d):
          if d.subIndex < 0: d.subIndex = int32(i)
          found = true
          break
      found
  elif X is (object or tuple):
    block:
      var found = false
      for k, v in fieldPairs(x):
        if not found and outsideDiagnostic(v, bound, d):
          if d.component == nil: d.component = cstring(k)
          found = true
      found
  else:
    false

func isOutside[X, T](x: X; bound: T): bool {.inline.} =
  when X is (float32 or float64):
    abs(x) > bound
  elif X is (SomeOrdinal or string or pointer or proc or cstring or distinct):
    false
  elif X is (seq or array):
    block:
      var found = false
      for i in 0 ..< x.len:
        when X is array:
          if isOutside(x[low(X) + i], bound):
            found = true
            break
        else:
          if isOutside(x[i], bound):
            found = true
            break
      found
  elif X is (object or tuple):
    block:
      var found = false
      for _, v in fieldPairs(x):
        if not found:
          found = isOutside(v, bound)
      found
  else:
    false

func scanStaticGeometry[T: SomeFloat](w: PhysicsWorld[T]; phase: NumericalPhase): NumericalDiagnostic =
  template chk(sub: NumericalSubsystem; idx: int; obj: untyped; name: untyped) =
    if hasNonFinite(obj.name):
      result = numericalDiagnostic(nfNonFinite, phase, sub, idx, cstring(astToStr(name)))
      discard locateNonFinite(obj.name, result)
      return result
  for i in 0 ..< w.staticMeshes.len:
    chk(nsStaticMesh, i, w.staticMeshes[i], verts)
  for i in 0 ..< w.heightFields.len:
    template hf: untyped = w.heightFields[i]
    chk(nsHeightField, i, hf, cellSizeX)
    chk(nsHeightField, i, hf, cellSizeZ)
    chk(nsHeightField, i, hf, origin)
    chk(nsHeightField, i, hf, heights)
  for i in 0 ..< w.compounds.len:
    for j in 0 ..< w.compounds[i].children.len:
      template ch: untyped = w.compounds[i].children[j]
      if hasNonFinite(ch.shape):
        result = numericalDiagnostic(nfNonFinite, phase, nsCompound, i, cstring("children"), j)
        discard locateNonFinite(ch.shape, result)
        return result
      if hasNonFinite(ch.localXf):
        result = numericalDiagnostic(nfNonFinite, phase, nsCompound, i, cstring("children"), j)
        discard locateNonFinite(ch.localXf, result)
        return result
  result = default(NumericalDiagnostic)

func bodyBadBits[T: SomeFloat](b: BodySim[T]; s: BodyState[T]; pre: static bool): uint64 {.inline.} =
  result = badBit(b.pos.x) or badBit(b.pos.y) or badBit(b.pos.z)
  result = result or badBit(b.rot.x) or badBit(b.rot.y) or badBit(b.rot.z) or badBit(b.rot.w)
  result = result or badBit(s.linVel.x) or badBit(s.linVel.y) or badBit(s.linVel.z)
  result = result or badBit(s.angVel.x) or badBit(s.angVel.y) or badBit(s.angVel.z)
  result = result or badBit(b.force.x) or badBit(b.force.y) or badBit(b.force.z)
  result = result or badBit(b.torque.x) or badBit(b.torque.y) or badBit(b.torque.z)
  when pre:
    result = result or uint64(b.rot.x == T(0) and b.rot.y == T(0) and b.rot.z == T(0) and b.rot.w == T(0))
    result = result or badBit(s.invMass) or badBit(b.invMass)
    result = result or badBit(b.invInertiaBody.x) or badBit(b.invInertiaBody.y) or badBit(b.invInertiaBody.z)
    result = result or badBit(b.friction) or badBit(b.restitution) or badBit(b.linDamping) or
             badBit(b.angDamping) or badBit(b.gravityScale)
    case b.shape.kind
    of skSphere:
      result = result or badBit(b.shape.radius) or badBit(b.shape.convexRadius)
    of skBox:
      result = result or badBit(b.shape.halfExtents.x) or badBit(b.shape.halfExtents.y) or
               badBit(b.shape.halfExtents.z) or badBit(b.shape.convexRadius)
    of skCapsule:
      result = result or badBit(b.shape.halfHeight) or badBit(b.shape.capsuleRadius) or
               badBit(b.shape.convexRadius)
    of skConvexHull:
      result = result or uint64(hasNonFinite(b.shape))

func firstBadBody[T: SomeFloat](w: PhysicsWorld[T]; pre: static bool; bounded: static bool): int {.noinline.} =
  let n = w.arena.sims.len
  if n == 0: return -1
  let sims = cast[ptr UncheckedArray[BodySim[T]]](unsafeAddr w.arena.sims[0])
  let states = cast[ptr UncheckedArray[BodyState[T]]](unsafeAddr w.arena.states[0])
  let bound = w.numerical.cfg.maxMagnitude
  for i in 0 ..< n:
    var bad = bodyBadBits[T](sims[i], states[i], pre)
    when bounded:
      template bp: untyped = sims[i]
      template sp: untyped = states[i]
      bad = bad or uint64(abs(bp.pos.x) > bound) or uint64(abs(bp.pos.y) > bound) or uint64(abs(bp.pos.z) > bound)
      bad = bad or uint64(abs(sp.linVel.x) > bound) or uint64(abs(sp.linVel.y) > bound) or uint64(abs(sp.linVel.z) > bound)
      bad = bad or uint64(abs(sp.angVel.x) > bound) or uint64(abs(sp.angVel.y) > bound) or uint64(abs(sp.angVel.z) > bound)
    if bad != 0: return i
  -1

func scanWorld[T: SomeFloat](w: PhysicsWorld[T]; dt: T; phase: NumericalPhase;
                             forceGeometry = false): NumericalDiagnostic =
  var d = NumericalDiagnostic(phase: phase, index: -1, subIndex: -1)
  let pre = phase != npPostStep
  let bound = w.numerical.cfg.maxMagnitude
  let limited = bound > T(0)

  template fail(f: NumericalFault; sub: NumericalSubsystem; idx: int; fieldName: string) =
    d.fault = f
    d.subsystem = sub
    d.index = int32(idx)
    d.field = cstring(fieldName)
    when sub == nsBody:
      if idx >= 0: d.handle = packBodyHandle(w.arena.sims[idx].handle)
    return d

  template chk(sub: NumericalSubsystem; idx: int; obj: untyped; name: untyped) =
    if hasNonFinite(obj.name):
      discard locateNonFinite(obj.name, d)
      fail(nfNonFinite, sub, idx, astToStr(name))

  template bounded(sub: NumericalSubsystem; idx: int; obj: untyped; name: untyped) =
    chk(sub, idx, obj, name)
    if limited:
      if isOutside(obj.name, bound):
        discard outsideDiagnostic(obj.name, bound, d)
        fail(nfOutOfRange, sub, idx, astToStr(name))

  if pre:
    if not isFiniteBits(dt): fail(nfNonFinite, nsTime, -1, "dt")
    if dt <= T(0): return default(NumericalDiagnostic)
    if w.numerical.cfg.maxDt > T(0) and dt > w.numerical.cfg.maxDt:
      fail(nfOutOfRange, nsTime, -1, "dt")
    chk(nsConfig, -1, w.cfg, gravity)
    chk(nsConfig, -1, w.cfg, contactHertz)
    chk(nsConfig, -1, w.cfg, contactDampingRatio)
    chk(nsConfig, -1, w.cfg, maxPenetrationBias)
    chk(nsConfig, -1, w.cfg, restitutionThreshold)
    chk(nsConfig, -1, w.cfg, hitEventThreshold)
    chk(nsConfig, -1, w.cfg, speculativeMargin)
    chk(nsConfig, -1, w.sleepCfg, maxMovement)
    chk(nsConfig, -1, w.sleepCfg, timeBeforeSleep)

  # 2. Rigid bodies: one fused pass; locate the offending field only on failure.
  if w.arena.sims.len > 0:
    var badBody = -1
    if pre:
      if limited: badBody = firstBadBody[T](w, true, true)
      else: badBody = firstBadBody[T](w, true, false)
    else:
      if limited: badBody = firstBadBody[T](w, false, true)
      else: badBody = firstBadBody[T](w, false, false)
    if badBody >= 0:
      let i = badBody
      template b: untyped = w.arena.sims[i]
      template s: untyped = w.arena.states[i]
      bounded(nsBody, i, b, pos)
      chk(nsBody, i, b, rot)
      bounded(nsBody, i, s, linVel)
      bounded(nsBody, i, s, angVel)
      chk(nsBody, i, b, force)
      chk(nsBody, i, b, torque)
      if pre:
        if b.rot.x == T(0) and b.rot.y == T(0) and b.rot.z == T(0) and b.rot.w == T(0):
          fail(nfInvalidRotation, nsBody, i, "rot")
        chk(nsBody, i, s, invMass)
        chk(nsBody, i, b, invMass)
        chk(nsBody, i, b, invInertiaBody)
        chk(nsBody, i, b, friction)
        chk(nsBody, i, b, restitution)
        chk(nsBody, i, b, linDamping)
        chk(nsBody, i, b, angDamping)
        chk(nsBody, i, b, gravityScale)
        chk(nsBody, i, b, shape)

  # 3. Joints
  if pre and w.joints.len > 0:
    for i in 0 ..< w.joints.len:
      if w.joints[i].alive and not w.joints[i].broken:
        chk(nsJoint, i, w.joints[i], def)

  # 4. Registered static geometry
  if pre and (forceGeometry or geometryNeedsScan(w)):
    let g = scanStaticGeometry(w, phase)
    if not g.isOk: return g

  # 5. Articulations
  if w.articulations.len > 0:
    for i in 0 ..< w.articulations.len:
      template a: untyped = w.articulations[i]
      if a.alive:
        bounded(nsArticulation, i, a, basePos)
        chk(nsArticulation, i, a, baseRot)
        chk(nsArticulation, i, a, baseVel)
        bounded(nsArticulation, i, a, q)
        bounded(nsArticulation, i, a, dq)
        if pre:
          chk(nsArticulation, i, a, tau)
          chk(nsArticulation, i, a, fExt)
          chk(nsArticulation, i, a, links)

  # 6. Granular
  if w.granularSystems.len > 0:
    for i in 0 ..< w.granularSystems.len:
      template g: untyped = w.granularSystems[i]
      bounded(nsGranular, i, g, pos)
      bounded(nsGranular, i, g, vel)
      chk(nsGranular, i, g, omega)
      if g.pos.len > 0:
        let skin = if g.cfg.skin > T(0): g.cfg.skin else: T(0.3) * g.rMax
        let cell = T(2) * g.rMax + skin
        if not isFiniteBits(cell) or cell <= T(0):
          fail(nfOutOfRange, nsGranular, i, "rMax")
        for j in 0 ..< g.pos.len:
          template p: untyped = g.pos[j]
          let okx = abs(p.x / cell) < T(1e9)
          let oky = abs(p.y / cell) < T(1e9)
          let okz = abs(p.z / cell) < T(1e9)
          if not (okx and oky and okz):
            d.subIndex = int32(j)
            d.component = if not okx: cstring("x") elif not oky: cstring("y") else: cstring("z")
            fail(nfOutOfRange, nsGranular, i, "pos")
      if pre:
        chk(nsGranular, i, g, cfg)
        chk(nsGranular, i, g, materials)
        chk(nsGranular, i, g, planes)
        chk(nsGranular, i, g, radius)
        chk(nsGranular, i, g, mass)
        chk(nsGranular, i, g, inertia)

  # 7. MPM
  if w.mpmSystems.len > 0:
    for i in 0 ..< w.mpmSystems.len:
      template m: untyped = w.mpmSystems[i].core
      chk(nsMpm, i, m, particles)
      chk(nsMpm, i, m, particleTau)
      if pre:
        chk(nsMpm, i, m, cfg)
        chk(nsMpm, i, m, materials)
        chk(nsMpm, i, m, invH)

  # 8. Eulerian fluids
  if w.eulerianFluids.len > 0:
    for i in 0 ..< w.eulerianFluids.len:
      template f: untyped = w.eulerianFluids[i]
      chk(nsEulerian, i, f, u)
      chk(nsEulerian, i, f, v)
      chk(nsEulerian, i, f, w)
      chk(nsEulerian, i, f, density)
      chk(nsEulerian, i, f, temperature)
      if f.twoWay.len > 0:
        chk(nsEulerian, i, f, twoWay)   # Slice 68: coupled velocities and wrench telemetry
      if pre:
        chk(nsEulerian, i, f, cfg)
        chk(nsEulerian, i, f, userSolidVel)
      if f.freeSurface.enabled:
        var liq = f.fsStateIssue(not pre)
        if pre and phase == npPreStep:
          let issue = f.freeSurfaceSupportIssue(w.cfg.gravity)
          if issue != nil: liq = (fault: nfOutOfRange, field: issue)
        if liq.fault != nfNone:
          d.fault = liq.fault
          d.subsystem = nsEulerian
          d.index = int32(i)
          d.field = liq.field
          return d

  # 9. Rods
  if w.cosseratRods.len > 0:
    for i in 0 ..< w.cosseratRods.len:
      template r: untyped = w.cosseratRods[i].core
      bounded(nsRod, i, r, pos)
      bounded(nsRod, i, r, vel)
      chk(nsRod, i, r, rot)
      chk(nsRod, i, r, angVel)
      if pre:
        chk(nsRod, i, r, prevPos)
        chk(nsRod, i, r, prevRot)
        chk(nsRod, i, r, extForce)
        chk(nsRod, i, r, extTorque)
        chk(nsRod, i, w.cosseratRods[i], attachments)

  # 10. Electromagnetics
  block:
    template em: untyped = w.emSystem
    if em.particles.len + em.dipoles.len + em.conductors.len + em.sheets.len + em.loops.len + em.segments.len > 0:
      chk(nsEm, -1, em, uniformB)
      chk(nsEm, -1, em, uniformE)
      if pre:
        chk(nsEm, -1, em, cfg)
      for j in 0 ..< em.particles.len:
        bounded(nsEm, j, em.particles[j], pos)
        bounded(nsEm, j, em.particles[j], vel)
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

  # 11. Aerodynamics
  block:
    template ae: untyped = w.aeroSystem
    if ae.attachments.len > 0:
      chk(nsAero, -1, ae, time)
      if pre:
        chk(nsAero, -1, ae, rho)
        chk(nsAero, -1, ae, groundY)
      for j in 0 ..< ae.attachments.len:
        template at: untyped = ae.attachments[j]
        if at.active:
          chk(nsAero, j, at, wagY1)
          chk(nsAero, j, at, wagY2)
          chk(nsAero, j, at, omega)
          chk(nsAero, j, at, lastVi)
          chk(nsAero, j, at, lastThrust)
          chk(nsAero, j, at, lastTorque)
          if pre:
            chk(nsAero, j, at, span)
            chk(nsAero, j, at, chord)
            chk(nsAero, j, at, incidence)
            chk(nsAero, j, at, dihedral)
            chk(nsAero, j, at, controlDeflection)
            chk(nsAero, j, at, polar)
            chk(nsAero, j, at, tailArm)
            chk(nsAero, j, at, tailArea)
            chk(nsAero, j, at, tailIncidence)
            chk(nsAero, j, at, tailSlope)
            chk(nsAero, j, at, rotor)
            chk(nsAero, j, at, hubOffset)
            chk(nsAero, j, at, shaftAxis)
            chk(nsAero, j, at, radius)

  # 12. Vehicles
  if w.vehicleSystem.vehicles.len > 0:
    for j in 0 ..< w.vehicleSystem.vehicles.len:
      template v: untyped = w.vehicleSystem.vehicles[j]
      chk(nsVehicle, j, v, states)
      if pre:
        chk(nsVehicle, j, v, wheelbase)
        chk(nsVehicle, j, v, wheels)
        chk(nsVehicle, j, v, axles)
        chk(nsVehicle, j, v, controls)
    if pre:
      chk(nsVehicle, -1, w.vehicleSystem, soils)

  # 13. Orbital
  block:
    template ob: untyped = w.orbitalSystem
    if ob.centrals.len + ob.spacecraft.len + ob.nbodyBodies.len > 0:
      chk(nsOrbital, -1, ob, spacecraft)
      chk(nsOrbital, -1, ob, time)
      if pre:
        chk(nsOrbital, -1, ob, centrals)
        chk(nsOrbital, -1, ob, nbodyG)
        chk(nsOrbital, -1, ob, nbodyEps)
        chk(nsOrbital, -1, ob, nbodyTheta)
      else:
        if hasNonFinite(ob.bhTree.nodes):
          discard locateNonFinite(ob.bhTree.nodes, d)
          fail(nfNonFinite, nsOrbital, -1, "bhTree.nodes")

  # 14. Marine
  if w.marineSystem.bodies.len > 0:
    for j in 0 ..< w.marineSystem.bodies.len:
      template m: untyped = w.marineSystem.bodies[j]
      chk(nsMarine, j, m, pronyStates)
      if pre:
        chk(nsMarine, j, m, parts)
        chk(nsMarine, j, m, addedMass)
        chk(nsMarine, j, m, morison)
        chk(nsMarine, j, m, pronyTerms)
        chk(nsMarine, j, m, wakeTol)
      else:
        chk(nsMarine, j, m, lastSubmergedVol)
        chk(nsMarine, j, m, lastBuoyancyForce)
        chk(nsMarine, j, m, lastHydroTorque)
        chk(nsMarine, j, m, lastRadiationForce)
    if pre:
      chk(nsMarine, -1, w.marineSystem, env)
      chk(nsMarine, -1, w.marineSystem, steep)

  # 15. Mooring
  if w.mooringSystem.lines.len > 0:
    var anyActive = false
    for j in 0 ..< w.mooringSystem.lines.len:
      template l: untyped = w.mooringSystem.lines[j]
      if l.active:
        anyActive = true
        bounded(nsMooring, j, l, pos)
        bounded(nsMooring, j, l, vel)
        if pre:
          chk(nsMooring, j, l, extForce)
          chk(nsMooring, j, l, lineType)
    if pre and anyActive:
      chk(nsMooring, -1, w.mooringSystem, env)

  # 16. Propulsion
  template ps: untyped = w.propulsionSystem
  if ps.propellers.len > 0:
    for j in 0 ..< ps.propellers.len:
      template p: untyped = ps.propellers[j]
      chk(nsPropulsion, j, p, rps)
      if pre:
        chk(nsPropulsion, j, p, localPos)
        chk(nsPropulsion, j, p, axis)
        chk(nsPropulsion, j, p, diameter)
        chk(nsPropulsion, j, p, wP0)
        chk(nsPropulsion, j, p, tP)
        chk(nsPropulsion, j, p, xPdash)
        chk(nsPropulsion, j, p, curve)
        chk(nsPropulsion, j, p, shaftTau)
        chk(nsPropulsion, j, p, cmdRps)
      else:
        chk(nsPropulsion, j, p, lastThrust)
        chk(nsPropulsion, j, p, lastTorque)
        chk(nsPropulsion, j, p, lastVa)
        chk(nsPropulsion, j, p, lastUR)
  if ps.rudders.len > 0:
    for j in 0 ..< ps.rudders.len:
      template r: untyped = ps.rudders[j]
      if pre:
        chk(nsPropulsion, j, r, coeffs)
        chk(nsPropulsion, j, r, maxAngle)
        chk(nsPropulsion, j, r, maxRate)
        chk(nsPropulsion, j, r, cmdAngle)
        chk(nsPropulsion, j, r, angle)
      else:
        chk(nsPropulsion, j, r, lastFN)
        chk(nsPropulsion, j, r, lastUR)
        chk(nsPropulsion, j, r, lastAlphaR)
  if pre and ps.hulls.len > 0:
    chk(nsPropulsion, -1, ps, hulls)

  # 17. Fracture
  if pre and w.fractureSystem.bodies.len > 0:
    for j in 0 ..< w.fractureSystem.bodies.len:
      if w.fractureSystem.bodies[j].active:
        chk(nsFracture, j, w.fractureSystem.bodies[j], desc)

  # 18. Flight
  if w.flight.flightUsed:
    let fd = flFiniteDiagnostic(w, phase)
    if not fd.isOk: return fd

  default(NumericalDiagnostic)

func checkWorldFinite*[T: SomeFloat](w: PhysicsWorld[T]; dt: T;
                                     phase: NumericalPhase = npPreStep): NumericalDiagnostic =
  ## Read-only scan; independent of policy and of any latched fault.
  scanWorld(w, dt, phase)

proc markGeometryClean[T: SomeFloat](w: var PhysicsWorld[T]) {.inline.} =
  w.numerical.geometryDirty = false
  w.numerical.meshCount = w.staticMeshes.len
  w.numerical.heightFieldCount = w.heightFields.len
  w.numerical.compoundCount = w.compounds.len

proc apiFault[T: SomeFloat](w: var PhysicsWorld[T]; d: NumericalDiagnostic) {.noinline.} =
  if not w.numerical.latched:
    w.numerical.last = d
  raiseNumerical(d)

proc setNumericalConfig*[T: SomeFloat](w: var PhysicsWorld[T]; cfg: NumericalConfig[T]) =
  if not isFiniteBits(cfg.maxMagnitude):
    w.apiFault(numericalDiagnostic(nfNonFinite, npApi, nsConfig, -1, cstring("maxMagnitude")))
  if cfg.maxMagnitude < T(0):
    w.apiFault(numericalDiagnostic(nfOutOfRange, npApi, nsConfig, -1, cstring("maxMagnitude")))
  if not isFiniteBits(cfg.maxDt):
    w.apiFault(numericalDiagnostic(nfNonFinite, npApi, nsConfig, -1, cstring("maxDt")))
  if cfg.maxDt < T(0):
    w.apiFault(numericalDiagnostic(nfOutOfRange, npApi, nsConfig, -1, cstring("maxDt")))
  var c = cfg
  if c.maxMagnitude == T(0): c.maxMagnitude = T(0)
  if c.maxDt == T(0): c.maxDt = T(0)
  w.numerical.cfg = c

proc setNumericalPolicy*[T: SomeFloat](w: var PhysicsWorld[T]; policy: NumericalPolicy) =
  w.numerical.cfg.policy = policy

func numericalConfig*[T: SomeFloat](w: PhysicsWorld[T]): NumericalConfig[T] = w.numerical.cfg
func lastNumericalDiagnostic*[T: SomeFloat](w: PhysicsWorld[T]): NumericalDiagnostic = w.numerical.last
func isNumericallyFaulted*[T: SomeFloat](w: PhysicsWorld[T]): bool = w.numerical.latched

proc markStaticGeometryDirty*[T: SomeFloat](w: var PhysicsWorld[T]) =
  w.numerical.geometryDirty = true

proc revalidateStaticGeometry*[T: SomeFloat](w: var PhysicsWorld[T]): NumericalDiagnostic =
  result = scanStaticGeometry(w, npPreStep)
  if result.isOk:
    w.markGeometryClean()
  else:
    w.numerical.geometryDirty = true

proc clearNumericalFault*[T: SomeFloat](w: var PhysicsWorld[T]): NumericalDiagnostic =
  let dt = T(1) / T(60)
  result = scanWorld(w, dt, npPreStep, forceGeometry = true)
  if not result.isOk: return result
  result = scanWorld(w, dt, npPostStep)
  if not result.isOk: return result
  if w.tendonSystem.slots.len > 0:
    result = w.tdInvalidGeometry()
    if not result.isOk: return result
    # Tendon faults are cleared together with the latched diagnostic.
    for ti in 0 ..< w.tendonSystem.slots.len:
      w.tendonSystem.slots[ti].fault = default(NumericalDiagnostic)
  if w.flight.flightUsed:
    result = flightDiagnostic(w, npPreStep)
    if not result.isOk: return result
  w.flight.fault = default(NumericalDiagnostic)
  w.numerical.latched = false
  w.numerical.last = default(NumericalDiagnostic)
  w.markGeometryClean()

proc numericalAfterRestore*[T: SomeFloat](w: var PhysicsWorld[T]; hadStatic: bool) =
  ## Internal snapshot hook. The destination configuration is retained.
  w.numerical.meshCount = w.staticMeshes.len
  w.numerical.heightFieldCount = w.heightFields.len
  w.numerical.compoundCount = w.compounds.len
  if hadStatic:
    w.numerical.geometryDirty = false
  w.numerical.callbackKey.store(0'u64)
  w.numerical.collisionKey.store(0'u64)
  w.numerical.fragment = default(NumericalDiagnostic)
  if w.numerical.latched:
    let dt = T(1) / T(60)
    var d = scanWorld(w, dt, npPreStep, forceGeometry = true)
    if d.isOk:
      d = scanWorld(w, dt, npPostStep)
    if d.isOk:
      w.numerical.latched = false
      w.numerical.last = default(NumericalDiagnostic)
    else:
      w.numerical.last = d
  else:
    w.numerical.last = default(NumericalDiagnostic)

proc numericalRollbackUnavailable*[T: SomeFloat](w: var PhysicsWorld[T]): NumericalDiagnostic =
  result = numericalDiagnostic(nfRollbackUnavailable, npPreStep, nsNone, -1, cstring("checkpoint"))
  w.numerical.last = result

proc numericalCouplerPreflight*[T: SomeFloat](w: var PhysicsWorld[T]; gravity: Vec3[T]; dt: T): bool =
  ## Returns false when the coupler must stop before mutating anything.
  result = true
  if w.numerical.cfg.policy == npLegacyOff and not w.numerical.latched:
    return true
  var d = default(NumericalDiagnostic)
  if not isFiniteBits(dt):
    d = numericalDiagnostic(nfNonFinite, npPreStep, nsTime, -1, cstring("dt"))
  elif hasNonFinite(gravity):
    d = numericalDiagnostic(nfNonFinite, npPreStep, nsConfig, -1, cstring("gravity"))
    discard locateNonFinite(gravity, d)
  elif dt <= T(0):
    return true
  elif w.numerical.latched:
    d = w.numerical.last
  if not d.isOk:
    if not w.numerical.latched:
      w.numerical.last = d
    if w.numerical.cfg.policy == npStrict:
      raiseNumerical(d)
    return false
