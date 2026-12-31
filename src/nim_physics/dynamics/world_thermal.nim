## Build Slice 78 (Notes 309-311): thermal rigid bodies in PhysicsWorld. Included by world.nim.
##
## After the mechanical step: (1) mechanical energy removed by contacts becomes heat, measured
## per contact component as E_pre - E_post (kinetic + gravitational) and split over its contacts
## by sum(|impulse| * mean |relative speed|), then between the two bodies by effusivity;
## (2) contacts conduct heat through Hertz spots (G = 2*a*k_s); (3) convection and radiation to
## ambient; (4) one backward-Euler network step (universal-thermal-network-nim). Components with
## joints, applied forces, hydroelastic bodies, kinematic or non-thermal dynamic partners, or
## worlds with coupled subsystems cannot attribute energy and book it as ledger.unaccounted.
## E* comes from universal-hertz-mindlin-contact-nim (effectiveModulus).

func thIsSlot[T](w: PhysicsWorld[T]; h: BodyHandle): bool {.inline.} =
  let i = int(h.index)
  i < w.thermal.slots.len and w.thermal.slots[i].active and w.thermal.slots[i].handle == h and w.arena.isAlive(h)

func thShapeVolumeArea[T](sim: BodySim[T]; density: T): tuple[v, a: T] =
  let s = sim.shape
  case s.kind
  of skSphere:
    (T(4) / T(3) * T(PI) * s.radius * s.radius * s.radius, T(4) * T(PI) * s.radius * s.radius)
  of skBox:
    let e = s.halfExtents
    (T(8) * e.x * e.y * e.z, T(8) * (e.x * e.y + e.y * e.z + e.x * e.z))
  of skCapsule:
    let r = s.capsuleRadius
    (T(PI) * r * r * (T(4) / T(3) * r + T(2) * s.halfHeight), T(4) * T(PI) * r * r + T(4) * T(PI) * r * s.halfHeight)
  of skConvexHull:
    # Sphere-equivalent proxy from mass and density (documented approximation).
    let m = if sim.invMass > T(0): T(1) / sim.invMass else: T(0)
    let v = if density > T(0): m / density else: T(0)
    (v, T(4.835975862049408) * pow(v, T(2) / T(3)))

func thCurvature[T](sim: BodySim[T]): T {.inline.} =
  case sim.shape.kind
  of skSphere: T(1) / sim.shape.radius
  of skCapsule: T(1) / sim.shape.capsuleRadius
  else: T(0)

func thMass[T](sim: BodySim[T]): T {.inline.} =
  if sim.invMass > T(0): T(1) / sim.invMass else: T(0)

func thDensity[T](sim: BodySim[T]; m: ThermalMaterial[T]): T =
  if m.density > T(0): return m.density
  let va = thShapeVolumeArea(sim, T(0))
  if va.v > T(0): thMass(sim) / va.v else: T(0)

func thEnergy[T](w: PhysicsWorld[T]; i: int): float64 =
  let sim = w.arena.sims[i]
  let st = w.arena.states[i]
  # Evaluated in float64 from the T-precision state to limit cancellation in E_pre - E_post.
  let m = float64(thMass(sim))
  let wb = rotate(inverse(sim.rot), st.angVel)
  var rot = 0.0
  if sim.invInertiaBody.x > T(0): rot += float64(wb.x) * float64(wb.x) / float64(sim.invInertiaBody.x)
  if sim.invInertiaBody.y > T(0): rot += float64(wb.y) * float64(wb.y) / float64(sim.invInertiaBody.y)
  if sim.invInertiaBody.z > T(0): rot += float64(wb.z) * float64(wb.z) / float64(sim.invInertiaBody.z)
  let v = st.linVel
  let g = w.cfg.gravity
  let p = sim.pos
  0.5 * m * (float64(v.x) * float64(v.x) + float64(v.y) * float64(v.y) + float64(v.z) * float64(v.z)) + 0.5 * rot -
    m * float64(sim.gravityScale) * (float64(g.x) * float64(p.x) + float64(g.y) * float64(p.y) + float64(g.z) * float64(p.z))

proc setThermal*[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle; m: ThermalMaterial[T]; temperature: T) =
  ## Makes body b thermal with lumped temperature (K). Static and kinematic bodies act as
  ## fixed-temperature reservoirs.
  doAssert w.arena.isAlive(b), "setThermal: dead body handle"
  doAssert m.heatCapacity > T(0) and m.conductivity > T(0), "setThermal: heatCapacity and conductivity must be > 0"
  doAssert m.emissivity >= T(0) and m.emissivity <= T(1) and m.convectionCoeff >= T(0), "setThermal: bad emissivity or convection"
  doAssert m.youngsModulus > T(0) and m.poisson >= T(0) and m.poisson < T(0.5), "setThermal: bad elastic constants"
  doAssert m.flatContactRadius > T(0) and m.partitionWeight >= T(0), "setThermal: bad contact radius or partition"
  doAssert temperature > T(0), "setThermal: temperature must be > 0 K"
  let idx = int(b.index)
  if w.thermal.slots.len <= idx: w.thermal.slots.setLen(idx + 1)
  if not w.thermal.slots[idx].active: inc w.thermal.count
  w.thermal.slots[idx] = ThermalSlot[T](handle: b, active: true, material: m, temperature: float64(temperature))

proc clearThermal*[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle) =
  let idx = int(b.index)
  if idx < w.thermal.slots.len and w.thermal.slots[idx].active and w.thermal.slots[idx].handle == b:
    w.thermal.slots[idx].active = false
    dec w.thermal.count

func isThermal*[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): bool = w.thIsSlot(b)

func temperature*[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): T =
  doAssert w.thIsSlot(b), "temperature: body is not thermal"
  T(w.thermal.slots[int(b.index)].temperature)

proc setTemperature*[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle; t: T) =
  doAssert w.thIsSlot(b) and t > T(0), "setTemperature: body is not thermal or t <= 0"
  w.thermal.slots[int(b.index)].temperature = float64(t)

proc addHeat*[T: SomeFloat](w: var PhysicsWorld[T]; b: BodyHandle; joules: T) =
  ## Queues external heat (J) for the next step; counted in ledger.externalHeat.
  doAssert w.thIsSlot(b), "addHeat: body is not thermal"
  w.thermal.slots[int(b.index)].pendingHeat += float64(joules)

func thermalMaterial*[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): ThermalMaterial[T] =
  doAssert w.thIsSlot(b), "thermalMaterial: body is not thermal"
  w.thermal.slots[int(b.index)].material

func heatCapacityOf*[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): T =
  ## C = m * c_p (J/K) of a dynamic thermal body.
  doAssert w.thIsSlot(b), "heatCapacityOf: body is not thermal"
  let sim = w.arena.sims[int(w.arena.denseIndex(b))]
  thMass(sim) * w.thermal.slots[int(b.index)].material.heatCapacity

func biotNumber*[T: SomeFloat](w: PhysicsWorld[T]; b: BodyHandle): T =
  ## Bi = h * (V/A) / k; the lumped model is accurate for Bi < 0.1.
  doAssert w.thIsSlot(b), "biotNumber: body is not thermal"
  let m = w.thermal.slots[int(b.index)].material
  let sim = w.arena.sims[int(w.arena.denseIndex(b))]
  let va = thShapeVolumeArea(sim, thDensity(sim, m))
  biotNumber(m.convectionCoeff, (if va.a > T(0): va.v / va.a else: T(0)), m.conductivity)

proc setThermalEnvironment*[T: SomeFloat](w: var PhysicsWorld[T]; ambient: T; enabled = true) =
  doAssert ambient >= T(0), "setThermalEnvironment: ambient must be >= 0 K"
  w.thermal.ambient = float64(ambient)
  w.thermal.environment = enabled

func thermalLedger*[T: SomeFloat](w: PhysicsWorld[T]): ThermalLedger = w.thermal.ledger

func thermalEnergy*[T: SomeFloat](w: PhysicsWorld[T]): float64 =
  ## sum(C*T) over dynamic thermal bodies (J), in float64.
  for i in 0 ..< w.arena.len:
    let h = w.arena.handleAt(i)
    if w.thIsSlot(h) and w.arena.sims[i].kind == btDynamic:
      result += float64(thMass(w.arena.sims[i])) * float64(w.thermal.slots[int(h.index)].material.heatCapacity) *
                w.thermal.slots[int(h.index)].temperature

proc restoreThermal*[T: SomeFloat](w: var PhysicsWorld[T]; slots: openArray[ThermalSlot[T]]; ambient: float64;
                                   environment: bool; ledger: ThermalLedger) =
  ## Snapshot restore (THRM).
  w.thermal.slots.setLen(0)
  w.thermal.count = 0
  for s in slots:
    let idx = int(s.handle.index)
    if w.thermal.slots.len <= idx: w.thermal.slots.setLen(idx + 1)
    w.thermal.slots[idx] = s
    w.thermal.slots[idx].active = true
    inc w.thermal.count
  w.thermal.ambient = ambient
  w.thermal.environment = environment
  w.thermal.ledger = ledger

proc thermalPreStep[T: SomeFloat](w: var PhysicsWorld[T]) =
  let n = w.arena.len
  w.thermal.preE.setLen(n); w.thermal.preLin.setLen(n); w.thermal.preAng.setLen(n)
  w.thermal.preForced.setLen(n)
  for i in 0 ..< n:
    w.thermal.preE[i] = w.thEnergy(i)
    w.thermal.preLin[i] = w.arena.states[i].linVel
    w.thermal.preAng[i] = w.arena.states[i].angVel
    w.thermal.preForced[i] = lengthSq(w.arena.sims[i].force) > T(0) or lengthSq(w.arena.sims[i].torque) > T(0)

func thFind(uf: var seq[int32]; i: int32): int32 =
  var r = i
  while uf[r] != r: r = uf[r]
  var c = i
  while uf[c] != r:
    let nx = uf[c]
    uf[c] = r
    c = nx
  r

proc thermalPostStep[T: SomeFloat](w: var PhysicsWorld[T]; dt: T) =
  let n = w.arena.len
  if w.thermal.preE.len != n: return  # body set changed during the step: skip the ledger safely
  template th: untyped = w.thermal
  th.slotOfDense.setLen(n); th.nodeOfDense.setLen(n); th.uf.setLen(n)
  th.compQ.setLen(n); th.compW.setLen(n); th.compBad.setLen(n); th.compTouched.setLen(n)
  th.nodes.setLen(0); th.edges.setLen(0)
  let globalBad = w.articulations.len > 0 or w.cosseratRods.len > 0 or w.mpmSystems.len > 0 or
    w.granularSystems.len > 0 or w.eulerianFluids.len > 0 or w.emSystem.isActive() or
    w.aeroSystem.isActive() or w.marineSystem.isActive() or w.mooringSystem.isActive() or
    w.propulsionSystem.isActive() or w.orbitalSystem.isActive() or w.vehicleSystem.vehicles.len > 0 or
    w.variableMassSystem.vehicles.len > 0 or w.tendonSystem.slots.len > 0 or w.fractureSystem.enabled
  let env = th.environment
  var ext = 0.0
  for i in 0 ..< n:
    th.uf[i] = int32(i)
    th.compQ[i] = 0.0; th.compW[i] = 0.0; th.compBad[i] = false; th.compTouched[i] = false
    let h = w.arena.handleAt(i)
    if not w.thIsSlot(h):
      th.slotOfDense[i] = -1; th.nodeOfDense[i] = -1
      continue
    let si = int(h.index)
    th.slotOfDense[i] = int32(si)
    th.nodeOfDense[i] = int32(th.nodes.len)
    let sim = w.arena.sims[i]
    let mat = th.slots[si].material
    var nd = HeatNode[float64](temperature: th.slots[si].temperature)
    if sim.kind == btDynamic:
      nd.capacity = float64(thMass(sim)) * float64(mat.heatCapacity)
      let va = thShapeVolumeArea(sim, thDensity(sim, mat))
      if env:
        nd.convectionHA = float64(mat.convectionCoeff) * float64(va.a)
        nd.radiationEpsA = float64(mat.emissivity) * float64(va.a)
      nd.source = th.slots[si].pendingHeat
      ext += nd.source
    else:
      nd.reservoir = true
    th.slots[si].pendingHeat = 0.0
    th.nodes.add nd
    if sim.kind == btDynamic and (th.preForced[i] or globalBad or
        (int(h.index) < w.hydro.slots.len and w.hydro.slots[int(h.index)].active)):
      th.compBad[i] = true
  for ji in 0 ..< w.joints.len:
    if not w.joints[ji].alive: continue
    let ia = w.joints[ji].idxA
    let ib = w.joints[ji].idxB
    if ia >= 0 and int(ia) < n: th.compBad[ia] = true
    if ib >= 0 and int(ib) < n: th.compBad[ib] = true
  # Components over dynamic thermal bodies joined by contacts.
  template thDyn(i: int): bool = th.nodeOfDense[i] >= 0 and w.arena.sims[i].kind == btDynamic
  let nc = w.scratch.contacts.len
  th.contactW.setLen(nc)
  for ci in 0 ..< nc:
    let a = int(w.scratch.contacts[ci].bodyA)
    let b = int(w.scratch.contacts[ci].bodyB)
    if thDyn(a) and thDyn(b):
      let ra = thFind(th.uf, int32(a))
      let rb = thFind(th.uf, int32(b))
      if ra != rb:
        if ra < rb: th.uf[rb] = ra else: th.uf[ra] = rb
  for i in 0 ..< n:
    if thDyn(i):
      let r = thFind(th.uf, int32(i))
      if th.compBad[i]: th.compBad[r] = true
  # Contact weights; a component is "touched" when one of its bodies has a contact.
  for ci in 0 ..< nc:
    th.contactW[ci] = 0.0
    let c = w.scratch.contacts[ci]
    let a = int(c.bodyA)
    let b = int(c.bodyB)
    let da = thDyn(a)
    let db = thDyn(b)
    if not (da or db): continue
    let root = int(thFind(th.uf, int32(if da: a else: b)))
    th.compTouched[root] = true
    for side in [a, b]:
      let other = if side == a: b else: a
      if thDyn(side):
        let ok = w.arena.sims[other].kind == btStatic or thDyn(other)
        if not ok: th.compBad[root] = true
    var wsum = 0.0
    for p in 0 ..< c.count:
      let pt = c.points[p]
      template vAt(i: int; lin, ang: Vec3[T]; r: Vec3[T]): Vec3[T] =
        (if w.arena.sims[i].kind == btDynamic: lin + cross(ang, r) else: zeroVec3[T]())
      let vPre = vAt(b, th.preLin[b], th.preAng[b], pt.rB) - vAt(a, th.preLin[a], th.preAng[a], pt.rA)
      let vPost = vAt(b, w.arena.states[b].linVel, w.arena.states[b].angVel, pt.rB) -
                  vAt(a, w.arena.states[a].linVel, w.arena.states[a].angVel, pt.rA)
      let imp = abs(pt.totalNormalImpulse) + abs(pt.tImpulse1) + abs(pt.tImpulse2)
      wsum += float64(imp) * 0.5 * (float64(length(vPre)) + float64(length(vPost)))
    th.contactW[ci] = wsum
    th.compW[root] += wsum
  # Component energy change.
  for i in 0 ..< n:
    if thDyn(i):
      let r = int(thFind(th.uf, int32(i)))
      th.compQ[r] += th.preE[i] - w.thEnergy(i)
  for i in 0 ..< n:
    if not thDyn(i) or int(thFind(th.uf, int32(i))) != i or not th.compTouched[i]: continue
    let q = th.compQ[i]
    if th.compBad[i]:
      th.ledger.unaccounted += q
      inc th.ledger.ineligibleSteps
    elif th.compW[i] <= 0.0:
      th.ledger.noImpulseEnergy += q
    elif q < 0.0:
      th.ledger.numericalGain -= q
  # Distribute heat to contacts of eligible components.
  for ci in 0 ..< nc:
    let c = w.scratch.contacts[ci]
    let a = int(c.bodyA)
    let b = int(c.bodyB)
    let da = thDyn(a)
    let db = thDyn(b)
    if not (da or db): continue
    let root = int(thFind(th.uf, int32(if da: a else: b)))
    if th.compBad[root] or th.compQ[root] <= 0.0 or th.compW[root] <= 0.0: continue
    let q = th.compQ[root] * th.contactW[ci] / th.compW[root]
    if q == 0.0: continue
    th.ledger.dissipationHeat += q
    let ta = th.nodeOfDense[a] >= 0
    let tb = th.nodeOfDense[b] >= 0
    var fA = 1.0
    if ta and tb:
      let ma = th.slots[th.slotOfDense[a]].material
      let mb = th.slots[th.slotOfDense[b]].material
      let ea = if ma.partitionWeight > T(0): float64(ma.partitionWeight)
               else: float64(effusivity(ma.conductivity, thDensity(w.arena.sims[a], ma), ma.heatCapacity))
      let eb = if mb.partitionWeight > T(0): float64(mb.partitionWeight)
               else: float64(effusivity(mb.conductivity, thDensity(w.arena.sims[b], mb), mb.heatCapacity))
      fA = effusivitySplit(ea, eb)
    elif tb:
      fA = 0.0
    for (side, frac) in [(a, fA), (b, 1.0 - fA)]:
      if frac == 0.0 or th.nodeOfDense[side] < 0: continue
      let share = q * frac
      if thDyn(side): th.nodes[th.nodeOfDense[side]].source += share
      else: th.ledger.reservoirHeat += share
  # Conduction edges through Hertz spots.
  let invDt = if dt > T(0): T(1) / dt else: T(0)
  for ci in 0 ..< nc:
    let c = w.scratch.contacts[ci]
    let a = int(c.bodyA)
    let b = int(c.bodyB)
    if th.nodeOfDense[a] < 0 or th.nodeOfDense[b] < 0: continue
    if not (thDyn(a) or thDyn(b)): continue
    let ma = th.slots[th.slotOfDense[a]].material
    let mb = th.slots[th.slotOfDense[b]].material
    let es = effectiveModulus(ma.youngsModulus, ma.poisson, mb.youngsModulus, mb.poisson)
    let rs = effectiveCurvatureRadius(thCurvature(w.arena.sims[a]), thCurvature(w.arena.sims[b]),
                             min(ma.flatContactRadius, mb.flatContactRadius))
    var g = 0.0
    for p in 0 ..< c.count:
      let f = c.points[p].totalNormalImpulse * invDt
      g += float64(constrictionConductance(hertzSpotRadius(f, rs, es), ma.conductivity, mb.conductivity))
    if g > 0.0:
      th.edges.add HeatEdge[float64](a: th.nodeOfDense[a], b: th.nodeOfDense[b], conductance: g)
  th.ledger.externalHeat += ext
  let stats = solveImplicitHeat(th.nodes, th.edges, th.ambient, float64(dt), 1e-12, 200, th.heat)
  th.ledger.convectionLoss += stats.convectionLoss
  th.ledger.radiationLoss += stats.radiationLoss
  th.ledger.reservoirHeat += stats.reservoirHeat
  th.ledger.lastIterations = stats.iterations
  th.ledger.lastConverged = stats.converged
  th.ledger.lastResidual = stats.residual
  if not stats.converged: inc th.ledger.solveFailures
  for i in 0 ..< n:
    let ni = th.nodeOfDense[i]
    if ni >= 0 and not th.nodes[ni].reservoir:
      th.slots[th.slotOfDense[i]].temperature = th.nodes[ni].temperature
