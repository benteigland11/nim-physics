## World integration of floating-frame flexible beams (Slice 88). Included from world.nim.
## Pending reactions are applied at the start of the following substep; modal states
## advance after the rigid solve, in lockstep with the other post-solve subsystems.

type
  FlexParallelCtx[T: SomeFloat] = object
    world: ptr PhysicsWorld[T]
    h: T

func fxIndex[T](w: PhysicsWorld[T]; h: FlexHandle): int =
  let i = int(h.index)
  if i < w.flex.slots.len and w.flex.slots[i].alive and w.flex.slots[i].gen == h.gen: i
  else: raise newException(ValueError, "flex beam: invalid or removed handle")

func isFlexBeamAlive*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): bool =
  let i = int(h.index)
  i < w.flex.slots.len and w.flex.slots[i].alive and w.flex.slots[i].gen == h.gen

func flexBeamCount*[T: SomeFloat](w: PhysicsWorld[T]): int = w.flex.liveCount

proc fxReserve[T](w: var PhysicsWorld[T]) =
  if w.flex.capture.len < w.flex.slots.len:
    w.flex.capture.setLen(w.flex.slots.len)

proc fxWakeHost[T](w: var PhysicsWorld[T]; host: BodyHandle) =
  let d = int(w.arena.denseIndex(host))
  if d >= 0 and w.arena.sims[d].kind == btDynamic and w.arena.isSleeping(d):
    w.wakeIslandOf(d)

proc addFlexBeam*[T: SomeFloat](w: var PhysicsWorld[T]; def: FlexBeamDef[T]): FlexHandle =
  ## Attaches a clamped reduced beam. The caller adds flexBeamMassProperties(def)
  ## to the host mass and inertia.
  let d = int(w.arena.denseIndex(def.host))
  if d < 0: raise newException(ValueError, "addFlexBeam: invalid host body")
  var body = initFlexBody(def)
  body.state.ledger.initial = body.flexEnergyValue()
  var slot = -1
  for i in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i].alive:
      slot = i
      break
  if slot < 0:
    slot = w.flex.slots.len
    w.flex.slots.add(FlexSlot[T](gen: 1'u32))
  w.flex.slots[slot].alive = true
  w.flex.slots[slot].body = move(body)
  inc w.flex.liveCount
  w.fxReserve()
  w.fxWakeHost(def.host)
  FlexHandle(index: uint32(slot), gen: w.flex.slots[slot].gen)

proc fxRemoveIndex[T](w: var PhysicsWorld[T]; i: int) =
  if w.flex.slots[i].alive:
    w.flex.slots[i].alive = false
    inc w.flex.slots[i].gen
    w.flex.slots[i].body = FlexBody[T]()
    dec w.flex.liveCount

proc removeFlexBeam*[T: SomeFloat](w: var PhysicsWorld[T]; h: FlexHandle): bool {.discardable.} =
  if not w.isFlexBeamAlive(h): return false
  w.fxRemoveIndex(int(h.index))
  true

proc fxDestroyBody[T](w: var PhysicsWorld[T]; h: BodyHandle) =
  for i in 0 ..< w.flex.slots.len:
    if w.flex.slots[i].alive and w.flex.slots[i].body.def.host == h:
      w.fxRemoveIndex(i)

proc fxKinematicChanged[T](w: var PhysicsWorld[T]; h: BodyHandle) =
  ## Preserve the velocity preceding a user change before the first substep.
  let d = int(w.arena.denseIndex(h))
  if d < 0 or w.arena.sims[d].kind != btKinematic: return
  for i in 0 ..< w.flex.slots.len:
    if w.flex.slots[i].alive and w.flex.slots[i].body.def.host == h:
      if not w.flex.slots[i].body.state.hasPrev:
        w.flex.slots[i].body.state.prevLin = w.arena.states[d].linVel
        w.flex.slots[i].body.state.prevAng = w.arena.states[d].angVel
        w.flex.slots[i].body.state.hasPrev = true

proc setFlexStiffening*[T: SomeFloat](w: var PhysicsWorld[T]; h: FlexHandle; on: bool) =
  let i = w.fxIndex(h)
  let b = addr w.flex.slots[i].body
  if b.state.stiffening != on:
    let before = b[].flexEnergyValue()
    b.state.stiffening = on
    if b.state.started:
      let (c, a) = b[].prestressCoeffs(b.state.frame)
      b.state.prevCent = c
      b.state.prevAxial = a
      let n = b.nm
      for x in 0 ..< n:
        var pot = T(0)
        for y in 0 ..< n:
          var kp = c*b.g1[x*n+y] + a*b.g2[x*n+y]
          if x == y: kp += b.lambda[x]
          pot -= kp*b.state.q[y]
        b.state.prevForces[4*n+x] = pot
    b.state.ledger.prestressWork.add(b[].flexEnergyValue() - before)

proc flexModeFrequencies*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): seq[T] =
  ## Undeformed modal angular frequencies in rad/s.
  let i = w.fxIndex(h)
  for x in w.flex.slots[i].body.lambda: result.add(sqrt(x))

proc fxNode[T](w: PhysicsWorld[T]; h: FlexHandle; node: int): int =
  result = w.fxIndex(h)
  if node < 0 or node > w.flex.slots[result].body.def.elements:
    raise newException(ValueError, "flex beam: node index out of range")

func fxNodeLocal[T](b: FlexBody[T]; node: int; velocity: bool): Vec3[T] =
  var u = zeroVec3[T]()
  for m in 0 ..< b.nm:
    let q = if velocity: b.state.qd[m] else: b.state.q[m]
    u.x += b.phi[(node*6+0)*b.nm+m]*q
    u.y += b.phi[(node*6+1)*b.nm+m]*q
    u.z += b.phi[(node*6+2)*b.nm+m]*q
  u

proc fxHost[T](w: PhysicsWorld[T]; i: int): int =
  result = int(w.arena.denseIndex(w.flex.slots[i].body.def.host))
  if result < 0: raise newException(ValueError, "flex beam: host body no longer exists")

proc flexNodeWorldPos*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle; node: int): Vec3[T] =
  let i = w.fxNode(h, node)
  let d = w.fxHost(i)
  let xf = w.bodySubstepTransform(d)
  let b = unsafeAddr w.flex.slots[i].body
  transformPoint(xf, b.nodes[node] + fxNodeLocal(b[], node, false))

proc flexNodeWorldVel*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle; node: int): Vec3[T] =
  let i = w.fxNode(h, node)
  let d = w.fxHost(i)
  let xf = w.bodySubstepTransform(d)
  let b = unsafeAddr w.flex.slots[i].body
  let r = rotate(xf.rotation, b.nodes[node] + fxNodeLocal(b[], node, false))
  if w.arena.sims[d].kind == btStatic:
    return rotate(xf.rotation, fxNodeLocal(b[], node, true))
  w.arena.states[d].linVel + cross(w.arena.states[d].angVel, r) +
    rotate(xf.rotation, fxNodeLocal(b[], node, true))

proc flexTipDeflectionLocal*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): Vec3[T] =
  ## Tip displacement in the beam's own (x, y, z) axes.
  let i = w.fxIndex(h)
  let b = unsafeAddr w.flex.slots[i].body
  let u = fv(fxNodeLocal(b[], b.def.elements, false))
  vec3(fdot(u, b.axes[0]), fdot(u, b.axes[1]), fdot(u, b.axes[2]))

proc flexEnergy*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): FlexEnergy[T] =
  let i = w.fxIndex(h)
  let e = w.flex.slots[i].body.energyParts()
  FlexEnergy[T](kinetic: e[0], elastic: e[1], prestress: e[2], total: e[0]+e[1]+e[2])

proc flexLedger*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): FlexLedger =
  w.flex.slots[w.fxIndex(h)].body.state.ledger

proc flexLedgerResidual*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): float64 =
  w.flex.slots[w.fxIndex(h)].body.ledgerResidual()

proc flexBodyView*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): lent FlexBody[T] =
  w.flex.slots[w.fxIndex(h)].body

proc flexModalGrowth*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): bool =
  ## Latched after any detected instability; cleared when the beam is removed.
  w.flex.slots[w.fxIndex(h)].body.state.growthCount > 0

func flexCouplingWarning*[T: SomeFloat](w: PhysicsWorld[T]): uint32 =
  ## Number of beam substeps for which lagged coupling was flagged.
  w.flex.couplingWarnings

proc setFlexModalState*[T: SomeFloat](w: var PhysicsWorld[T]; h: FlexHandle;
                                     q, qd: openArray[T]) =
  let i = w.fxIndex(h)
  let b = addr w.flex.slots[i].body
  if q.len != b.nm or qd.len != b.nm:
    raise newException(ValueError, "setFlexModalState: wrong number of modes")
  for m in 0 ..< b.nm:
    if not flexFinite(q[m]) or not flexFinite(qd[m]):
      raise newException(ValueError, "setFlexModalState: non-finite value")
  let before = b[].flexEnergyValue()
  for m in 0 ..< b.nm:
    b.state.q[m] = q[m]
    b.state.qd[m] = qd[m]
    b.state.qdd[m] = T(0)
  let after = b[].flexEnergyValue()
  if not b.state.started:
    b.state.ledger.initial += after - before
  else:
    b.state.ledger.pointWork.add(after - before)
    b.state.started = false
  w.fxWakeHost(b.def.host)

proc applyFlexNodeForce*[T: SomeFloat](w: var PhysicsWorld[T]; h: FlexHandle; node: int; fWorld: Vec3[T]) =
  ## Force acting over the next world frame, like applyForce.
  let i = w.fxNode(h, node)
  if not flexFinite(fWorld): raise newException(ValueError, "applyFlexNodeForce: non-finite force")
  let d = w.fxHost(i)
  let xf = w.bodySubstepTransform(d)
  let b = addr w.flex.slots[i].body
  let fl = rotate(conj(xf.rotation), fWorld)
  for m in 0 ..< b.nm:
    b.state.loads[m] += b.phi[(node*6+0)*b.nm+m]*fl.x +
                        b.phi[(node*6+1)*b.nm+m]*fl.y +
                        b.phi[(node*6+2)*b.nm+m]*fl.z
  b.state.hasLoads = true
  let host = b.def.host
  let moment = cross(rotate(xf.rotation, b.nodes[node]), fWorld)
  w.applyForce(host, fWorld)
  w.applyTorque(host, moment)

proc flexRelativeMomentum*[T: SomeFloat](w: PhysicsWorld[T]; h: FlexHandle): tuple[linear, angular: Vec3[T]] =
  ## World-space deformation momentum; angular momentum is about the host origin.
  let i = w.fxIndex(h)
  let d = w.fxHost(i)
  let xf = w.bodySubstepTransform(d)
  let om = rotate(conj(xf.rotation), w.arena.states[d].angVel)
  let m = w.flex.slots[i].body.flexMomentum(fv(om))
  (rotate(xf.rotation, toVec(m.linear)), rotate(xf.rotation, toVec(m.angular)))

proc beginFlexSubstep[T: SomeFloat](w: var PhysicsWorld[T]) =
  ## Capture host velocities, then apply the reactions computed in the previous substep.
  for i in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i].alive: continue
    let b = addr w.flex.slots[i].body
    let d = int(w.arena.denseIndex(b.def.host))
    if d < 0: continue
    case w.arena.sims[d].kind
    of btStatic:
      w.flex.capture[i] = FlexCapture[T]()
    of btKinematic:
      if b.state.hasPrev:
        w.flex.capture[i] = FlexCapture[T](lin: b.state.prevLin, ang: b.state.prevAng)
      else:
        w.flex.capture[i] = FlexCapture[T](lin: w.arena.states[d].linVel, ang: w.arena.states[d].angVel)
    of btDynamic:
      w.flex.capture[i] = FlexCapture[T](lin: w.arena.states[d].linVel, ang: w.arena.states[d].angVel)

  for i in 0 ..< w.flex.slots.len:
    if w.flex.slots[i].alive:
      let b = addr w.flex.slots[i].body
      let d = int(w.arena.denseIndex(b.def.host))
      if d >= 0 and w.arena.sims[d].kind == btDynamic:
        let xf = w.bodySubstepTransform(d)
        let inv = conj(xf.rotation)
        let om = w.arena.states[d].angVel
        let m = b[].flexMomentum(fv(rotate(inv, om)))
        w.flex.capture[i].pos = xf.translation
        w.flex.capture[i].momentum = rotate(xf.rotation, toVec(m.linear))
        w.flex.capture[i].angular = rotate(xf.rotation, toVec(m.angular))
        w.flex.capture[i].offset = rotate(xf.rotation, b[].flexDeflectionMoment())

  for i in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i].alive or not w.flex.slots[i].body.state.pending: continue
    let b = addr w.flex.slots[i].body
    let d = int(w.arena.denseIndex(b.def.host))
    let j = b.state.pendingForce
    let l = b.state.pendingTorque
    b.state.pending = false
    b.state.pendingForce = zeroVec3[T]()
    b.state.pendingTorque = zeroVec3[T]()
    if d < 0: continue
    if w.arena.sims[d].kind == btDynamic:
      w.fxWakeHost(b.def.host)
      let v0 = w.arena.states[d].linVel
      let a0 = w.arena.states[d].angVel
      let v1 = v0 + j*w.arena.states[d].invMass
      let a1 = a0 + w.arena.sims[d].invInertiaWorld*l
      w.arena.states[d].linVel = v1
      w.arena.states[d].angVel = a1
      let vm = (v0+v1)*T(0.5)
      let am = (a0+a1)*T(0.5)
      b.state.ledger.reactionAngularImpulse[0].add(float64(l.x))
      b.state.ledger.reactionAngularImpulse[1].add(float64(l.y))
      b.state.ledger.reactionAngularImpulse[2].add(float64(l.z))
      b.state.ledger.reactionWork.add(float64(j.x)*float64(vm.x) + float64(j.y)*float64(vm.y) +
        float64(j.z)*float64(vm.z) + float64(l.x)*float64(am.x) + float64(l.y)*float64(am.y) +
        float64(l.z)*float64(am.z))
    elif w.arena.sims[d].kind == btKinematic:
      # Work exchanged with a prescribed support; the support itself is not changed.
      let v = w.arena.states[d].linVel
      let a = w.arena.states[d].angVel
      b.state.ledger.reactionWork.add(float64(j.x)*float64(v.x) + float64(j.y)*float64(v.y) +
        float64(j.z)*float64(v.z) + float64(l.x)*float64(a.x) + float64(l.y)*float64(a.y) +
        float64(l.z)*float64(a.z))

proc fxAdvanceOne[T: SomeFloat](w: ptr PhysicsWorld[T]; i: int; h: T) {.gcsafe.} =
  if not w.flex.slots[i].alive: return
  let b = addr w.flex.slots[i].body
  let d = int(w.arena.denseIndex(b.def.host))
  if d < 0: return
  let xf = w[].bodySubstepTransform(d)
  var v1, om1 = zeroVec3[T]()
  if w.arena.sims[d].kind != btStatic:
    v1 = w.arena.states[d].linVel
    om1 = w.arena.states[d].angVel
  let inv = conj(xf.rotation)
  let omega = fv(rotate(inv, om1))
  let alpha = fv(rotate(inv, (om1 - w.flex.capture[i].ang)/h))
  let acom = fv(rotate(inv, (v1 - w.flex.capture[i].lin)/h))
  let g = fv(rotate(inv, w.cfg.gravity))
  let root = fv(b.def.rootLocal)
  let euler = fcross(alpha, root)
  let centri = fcross(omega, fcross(omega, root))
  var f: FlexFrame[T]
  f.omega = omega
  f.alpha = alpha
  f.gravity = g
  for k in 0 ..< 3:
    f.a0[k] = acom[k] + euler[k] + centri[k] - g[k]
    f.aCom[k] = acom[k] - g[k]
  let r = b[].advanceFlex(f, h)
  var jf = rotate(xf.rotation, toVec(r.force))*h
  var jt = rotate(xf.rotation, toVec(r.torque))*h
  if w[].arena.sims[d].kind == btDynamic:
    # Integrate the specified reaction as a momentum balance. Endpoint sampling
    # alone leaves a first-order momentum error that accumulates over long runs.
    let c = addr w[].flex.capture[i]
    let m = b[].flexMomentum(omega)
    let p1 = rotate(xf.rotation, toVec(m.linear))
    let h1 = rotate(xf.rotation, toVec(m.angular))
    let u1 = rotate(xf.rotation, b[].flexDeflectionMoment())
    jf = c.momentum - p1
    jt = c.angular - h1 + cross(c.offset, c.lin) - cross(u1, v1) -
         cross(xf.translation - c.pos, c.momentum)
    # Gravity acts on the displaced mass; the undeformed part is carried by the host.
    jt = jt + cross((c.offset + u1)*T(0.5), w[].cfg.gravity)*h

  if flexFinite(jf) and flexFinite(jt):
    b.state.pendingForce = jf
    b.state.pendingTorque = jt
    b.state.pending = true
  else:
    b[].markGrowth()
  b.state.prevLin = v1
  b.state.prevAng = om1
  b.state.hasPrev = true

proc fxParallelWorker[T: SomeFloat](startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr FlexParallelCtx[T]](ctx)
  for i in startIdx ..< endIdx:
    fxAdvanceOne(c.world, i, c.h)

proc stepFlexSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  if w.flex.poolPtr != nil and w.flex.liveCount > 1:
    var ctx = FlexParallelCtx[T](world: addr w, h: h)
    let pool = cast[ptr ForkJoinPool](w.flex.poolPtr)
    pool[].parallelFor(w.flex.slots.len, 1, fxParallelWorker[T], addr ctx)
  else:
    for i in 0 ..< w.flex.slots.len:
      fxAdvanceOne(addr w, i, h)

  # Deterministic serial diagnostics of the lagged coupling.
  for i in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i].alive: continue
    let b = addr w.flex.slots[i].body
    let d = int(w.arena.denseIndex(b.def.host))
    if d < 0 or w.arena.sims[d].kind != btDynamic: continue
    var attached = T(0)
    for j in 0 ..< w.flex.slots.len:
      if w.flex.slots[j].alive and w.flex.slots[j].body.def.host == b.def.host:
        attached += w.flex.slots[j].body.mass
    let hostMass = if w.arena.states[d].invMass > T(0): T(1)/w.arena.states[d].invMass else: T(0)
    # Compare against the host's own mass excluding the attached beams when possible.
    let bare = hostMass - attached
    let ratioMass = if bare > T(1e-6)*hostMass: attached/bare else: attached/max(hostMass, T(1e-30))
    let dv = b.state.pendingForce*w.arena.states[d].invMass
    let dw = w.arena.sims[d].invInertiaWorld*b.state.pendingTorque
    var warn = ratioMass > T(3)
    # A reaction that changes the host velocity abruptly relative to the modal motion.
    let tipLen = b.def.L
    var modalSpeed = T(0)
    for m in 0 ..< b.nm: modalSpeed += b.state.qd[m]*b.state.qd[m]
    modalSpeed = sqrt(modalSpeed/max(b.mass, T(1e-30)))
    let kick = length(dv) + length(dw)*tipLen
    let frameSpeed = length(w.arena.states[d].angVel)*tipLen
    if kick > T(0.5)*(modalSpeed + frameSpeed) + T(1e-5) and kick > T(0):
      if ratioMass > T(1): warn = true
    if warn:
      inc b.state.couplingWarnings
      inc w.flex.couplingWarnings

proc finishFlexFrame[T: SomeFloat](w: var PhysicsWorld[T]) =
  for i in 0 ..< w.flex.slots.len:
    if w.flex.slots[i].alive and w.flex.slots[i].body.state.hasLoads:
      for m in 0 ..< w.flex.slots[i].body.nm:
        w.flex.slots[i].body.state.loads[m] = T(0)
      w.flex.slots[i].body.state.hasLoads = false

proc flexSystemView*[T: SomeFloat](w: PhysicsWorld[T]): lent FlexSystem[T] = w.flex

proc restoreFlexSystem*[T: SomeFloat](w: var PhysicsWorld[T]; s: sink FlexSystem[T]) =
  w.flex = s
  w.flex.poolPtr = nil
  w.fxReserve()

proc hashFlexValue[A](hs: var StateHasher; a: A) =
  when A is SomeFloat:
    hs.update(a)
  elif A is bool:
    hs.updateUint64(if a: 1'u64 else: 0'u64)
  elif A is SomeInteger:
    hs.updateUint64(cast[uint64](int64(a)))
  elif A is object or A is tuple:
    for name, value in a.fieldPairs:
      hashFlexValue(hs, value)
  elif A is seq or A is array:
    hs.updateUint64(uint64(a.len))
    for i in 0 ..< a.len: hashFlexValue(hs, a[i])
  else:
    {.error: "unsupported flex hash field".}

proc hashFlex[T](hs: var StateHasher; w: PhysicsWorld[T]) =
  hs.updateUint64(uint64(w.flex.slots.len))
  hs.updateUint64(uint64(w.flex.liveCount))
  hs.updateUint64(uint64(w.flex.couplingWarnings))
  for i in 0 ..< w.flex.slots.len:
    let s = unsafeAddr w.flex.slots[i]
    hashFlexValue(hs, s.alive)
    hashFlexValue(hs, s.gen)
    if s.alive:
      hashFlexValue(hs, s.body.def)
      hashFlexValue(hs, s.body.state)
