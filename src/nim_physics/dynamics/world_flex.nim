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
  ## Sizes transient per-slot buffers; called on add and restore only (allocates here, never in step).
  if w.flex.capture.len < w.flex.slots.len:
    w.flex.capture.setLen(w.flex.slots.len)
  if w.flex.dry.len < w.flex.slots.len:
    w.flex.dry.setLen(w.flex.slots.len)
  for i in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i].alive: continue
    let b = addr w.flex.slots[i].body
    let n = b.nm
    let dr = addr w.flex.dry[i]
    dr.q.setLen(n)
    dr.qd.setLen(n)
    dr.qdd.setLen(n)
    dr.prevForces.setLen(5*n)
    dr.part.setLen(n)
    for m in 0 ..< n: dr.part[m] = b[].flexParticipation(m)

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

proc fxPredict[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc beginFlexSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Capture host velocities, apply the residual reactions owed from the previous substep,
  ## then apply the condensed predicted reaction for dynamic hosts (Slice 89, Note 363).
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

  w.fxPredict(h)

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
  let r = b[].advanceFlex(f, h, w.flex.capture[i].condensed)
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
    # Only the part not already delivered by the condensed prediction is still owed.
    if c.hasPred:
      jf = jf - c.predF
      jt = jt - c.predT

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

  # Deterministic serial diagnostics. After Slice 89 the condensed coupling is verified for
  # free hosts spinning about axes normal to the beams; a large coupling number combined with a
  # spin component along a beam axis remains outside the verified regime (OQ-S89-4).
  for i in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i].alive: continue
    let b = addr w.flex.slots[i].body
    let d = int(w.arena.denseIndex(b.def.host))
    if d < 0 or w.arena.sims[d].kind != btDynamic: continue
    let c = w.flex.capture[i]
    if c.kappa <= T(0.5): continue
    if c.constrained or not c.hasPred:
      inc b.state.couplingWarnings
      inc w.flex.couplingWarnings
      continue
    let om = w.arena.states[d].angVel
    let wn = length(om)
    if wn <= T(0): continue
    let ax = rotate(w.bodySubstepTransform(d).rotation, toVec(b.axes[0]))
    if abs(dot(om, ax)) > T(0.05)*wn:
      inc b.state.couplingWarnings
      inc w.flex.couplingWarnings

proc fxSaveDry[T: SomeFloat](w: var PhysicsWorld[T]; i: int) =
  let s = addr w.flex.slots[i].body.state
  let dr = addr w.flex.dry[i]
  for m in 0 ..< s.q.len:
    dr.q[m] = s.q[m]
    dr.qd[m] = s.qd[m]
    dr.qdd[m] = s.qdd[m]
  for m in 0 ..< s.prevForces.len: dr.prevForces[m] = s.prevForces[m]
  dr.ledger = s.ledger
  dr.frame = s.frame
  dr.prevCent = s.prevCent
  dr.prevAxial = s.prevAxial
  dr.started = s.started
  dr.modalGrowth = s.modalGrowth
  dr.growthCount = s.growthCount
  dr.pending = s.pending
  dr.pendingForce = s.pendingForce
  dr.pendingTorque = s.pendingTorque
  dr.hasPrev = s.hasPrev
  dr.prevLin = s.prevLin
  dr.prevAng = s.prevAng

proc fxRestoreDry[T: SomeFloat](w: var PhysicsWorld[T]; i: int) =
  let s = addr w.flex.slots[i].body.state
  let dr = addr w.flex.dry[i]
  for m in 0 ..< s.q.len:
    s.q[m] = dr.q[m]
    s.qd[m] = dr.qd[m]
    s.qdd[m] = dr.qdd[m]
  for m in 0 ..< s.prevForces.len: s.prevForces[m] = dr.prevForces[m]
  s.ledger = dr.ledger
  s.frame = dr.frame
  s.prevCent = dr.prevCent
  s.prevAxial = dr.prevAxial
  s.started = dr.started
  s.modalGrowth = dr.modalGrowth
  s.growthCount = dr.growthCount
  s.pending = dr.pending
  s.pendingForce = dr.pendingForce
  s.pendingTorque = dr.pendingTorque
  s.hasPrev = dr.hasPrev
  s.prevLin = dr.prevLin
  s.prevAng = dr.prevAng

proc fxDryReaction[T: SomeFloat](w: var PhysicsWorld[T]; i, d: int; h: T; dv, dw: Vec3[T]): array[6, float64] =
  ## Reaction impulse the beam would deliver if the host velocity changed by (dv, dw) this substep.
  let v0 = w.arena.states[d].linVel
  let a0 = w.arena.states[d].angVel
  w.arena.states[d].linVel = v0 + dv
  w.arena.states[d].angVel = a0 + dw
  w.fxSaveDry(i)
  let hp = w.flex.capture[i].hasPred
  w.flex.capture[i].hasPred = false
  fxAdvanceOne(addr w, i, h)
  let st = addr w.flex.slots[i].body.state
  if st.pending:
    result = [float64(st.pendingForce.x), float64(st.pendingForce.y), float64(st.pendingForce.z),
              float64(st.pendingTorque.x), float64(st.pendingTorque.y), float64(st.pendingTorque.z)]
  w.fxRestoreDry(i)
  w.flex.capture[i].hasPred = hp
  w.arena.states[d].linVel = v0
  w.arena.states[d].angVel = a0

func fxM3[T](m: Mat3[T]; r, c: int): float64 {.inline.} =
  let col = m.cols[c]
  float64(if r == 0: col.x elif r == 1: col.y else: col.z)

proc fxAnalyticK[T: SomeFloat](w: PhysicsWorld[T]; i: int; h: T; rot: Quat[T]; k: var array[6, array[6, float64]]) =
  ## Sensitivity of the reaction impulse to the host velocity change: sum_m c_m b_m b_m^T with
  ## world-frame unit-mass participation b_m and c_m = (1 + 1/(1 + h^2 w_m^2/4))/2 (restart Newmark).
  let b = unsafeAddr w.flex.slots[i].body
  let hh = float64(h)
  for m in 0 ..< b.nm:
    let p = w.flex.dry[i].part[m]
    let l = rotate(rot, vec3(p[0], p[1], p[2]))
    let a = rotate(rot, vec3(p[3], p[4], p[5]))
    let bw = [float64(l.x), float64(l.y), float64(l.z), float64(a.x), float64(a.y), float64(a.z)]
    let lam = max(float64(b.lambda[m]), 0.0)
    let cm = 0.5*(1.0 + 1.0/(1.0 + 0.25*hh*hh*lam))
    for r in 0 ..< 6:
      for c in 0 ..< 6: k[r][c] += cm*bw[r]*bw[c]

func fxSpectralRadius(mi, k: array[6, array[6, float64]]): float64 =
  ## rho(Minv K) by power iteration; the eigenvalues are real and non-negative (similar to a PSD matrix).
  var g: array[6, array[6, float64]]
  for r in 0 ..< 6:
    for c in 0 ..< 6:
      for j in 0 ..< 6: g[r][c] += mi[r][j]*k[j][c]
  var x = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5]
  for it in 0 ..< 100:
    var y: array[6, float64]
    var nrm = 0.0
    for r in 0 ..< 6:
      for c in 0 ..< 6: y[r] += g[r][c]*x[c]
      nrm += y[r]*y[r]
    nrm = sqrt(nrm)
    if not (nrm > 0.0): return 0.0
    result = nrm
    for r in 0 ..< 6: x[r] = y[r]/nrm

proc fxHostConstrained[T: SomeFloat](w: PhysicsWorld[T]; d: int): bool =
  for j in 0 ..< w.joints.len:
    if w.joints[j].alive and not w.joints[j].broken and
       (int(w.joints[j].idxA) == d or int(w.joints[j].idxB) == d): return true
  for c in 0 ..< w.scratch.contacts.len:
    if int(w.scratch.contacts[c].bodyA) == d or int(w.scratch.contacts[c].bodyB) == d: return true
  false

proc fxPredict[T: SomeFloat](w: var PhysicsWorld[T]; h: T) =
  ## Condensed flex-host coupling: solve (I - M^-1 K) delta = M^-1 J0 per dynamic host, where J0 is the
  ## beams' reaction for the host's external velocity change this substep, and apply delta now.
  for i in 0 ..< w.flex.slots.len:
    w.flex.capture[i].hasPred = false
    w.flex.capture[i].condensed = false
    w.flex.capture[i].constrained = false
    w.flex.capture[i].kappa = T(0)
  if w.flex.lagged: return
  for i0 in 0 ..< w.flex.slots.len:
    if not w.flex.slots[i0].alive: continue
    let host = w.flex.slots[i0].body.def.host
    let d = int(w.arena.denseIndex(host))
    if d < 0 or w.arena.sims[d].kind != btDynamic or w.arena.isSleeping(d): continue
    var seen = false
    for j in 0 ..< i0:
      if w.flex.slots[j].alive and w.flex.slots[j].body.def.host == host:
        seen = true
        break
    if seen: continue
    let im = w.arena.states[d].invMass
    let II = w.arena.sims[d].invInertiaWorld
    let rot = w.bodySubstepTransform(d).rotation
    # Coupling number from the analytic sensitivity (also for constrained hosts, for the warning).
    var mi: array[6, array[6, float64]]
    for k in 0 ..< 3: mi[k][k] = float64(im)
    for r in 0 ..< 3:
      for c in 0 ..< 3: mi[3+r][3+c] = fxM3(II, r, c)
    var kA: array[6, array[6, float64]]
    for i in i0 ..< w.flex.slots.len:
      if w.flex.slots[i].alive and w.flex.slots[i].body.def.host == host:
        w.fxAnalyticK(i, h, rot, kA)
    let kap = fxSpectralRadius(mi, kA)
    let constrained = w.fxHostConstrained(d)
    for i in i0 ..< w.flex.slots.len:
      if w.flex.slots[i].alive and w.flex.slots[i].body.def.host == host:
        w.flex.capture[i].kappa = T(kap)
        w.flex.capture[i].constrained = constrained
        w.flex.capture[i].condensed = not constrained
    if constrained: continue   # joints/contacts: keep the lagged coupling (OQ-S89-2)
    let dvExt = (w.cfg.gravity*w.arena.sims[d].gravityScale + w.arena.sims[d].force*im)*h
    let dwExt = if lengthSq(w.arena.sims[d].torque) > T(0): (II*w.arena.sims[d].torque)*h else: zeroVec3[T]()
    var J: array[6, float64]
    var K: array[6, array[6, float64]]
    for i in i0 ..< w.flex.slots.len:
      if not w.flex.slots[i].alive or w.flex.slots[i].body.def.host != host: continue
      let j0 = w.fxDryReaction(i, d, h, dvExt, dwExt)
      w.flex.capture[i].predF = vec3(T(j0[0]), T(j0[1]), T(j0[2]))
      w.flex.capture[i].predT = vec3(T(j0[3]), T(j0[4]), T(j0[5]))
      for r in 0 ..< 6: J[r] += j0[r]
      if w.flex.fdSensitivity:
        const eps = 1e-3
        for c in 0 ..< 6:
          var dv = dvExt
          var dw = dwExt
          case c
          of 0: dv.x += T(eps)
          of 1: dv.y += T(eps)
          of 2: dv.z += T(eps)
          of 3: dw.x += T(eps)
          of 4: dw.y += T(eps)
          else: dw.z += T(eps)
          let jc = w.fxDryReaction(i, d, h, dv, dw)
          for r in 0 ..< 6:
            let kv = (jc[r] - j0[r])/eps
            w.flex.dry[i].kfd[r][c] = kv
            K[r][c] += kv
      else:
        w.fxAnalyticK(i, h, rot, K)
    var a: array[6, array[7, float64]]
    var g: array[6, array[6, float64]]   # Minv K
    for r in 0 ..< 6:
      for c in 0 ..< 6:
        var s = 0.0
        for k in 0 ..< 6: s += mi[r][k]*K[k][c]
        g[r][c] = s
        a[r][c] = (if r == c: 1.0 else: 0.0) - s
      var s = 0.0
      for k in 0 ..< 6: s += mi[r][k]*J[k]
      a[r][6] = s
    var ok = true
    for p in 0 ..< 6:
      var best = p
      for r in p+1 ..< 6:
        if abs(a[r][p]) > abs(a[best][p]): best = r
      if not (abs(a[best][p]) > 1e-12): ok = false; break
      if best != p: swap(a[p], a[best])
      for r in 0 ..< 6:
        if r != p:
          let f = a[r][p]/a[p][p]
          if f != 0.0:
            for c in p .. 6: a[r][c] -= f*a[p][c]
    if not ok: continue      # fall back to the lagged reaction for this host
    var delta: array[6, float64]
    for r in 0 ..< 6: delta[r] = a[r][6]/a[r][r]
    if not (delta[0] == delta[0]) or abs(delta[0]) == Inf: continue
    # Per-beam predicted impulses and application to the host.
    w.fxWakeHost(host)
    let v0 = w.arena.states[d].linVel
    let a0 = w.arena.states[d].angVel
    let v1 = v0 + vec3(T(delta[0]), T(delta[1]), T(delta[2]))
    let a1 = a0 + vec3(T(delta[3]), T(delta[4]), T(delta[5]))
    w.arena.states[d].linVel = v1
    w.arena.states[d].angVel = a1
    let vm = (v0+v1)*T(0.5)
    let am = (a0+a1)*T(0.5)
    for i in i0 ..< w.flex.slots.len:
      if not w.flex.slots[i].alive or w.flex.slots[i].body.def.host != host: continue
      var jf = w.flex.capture[i].predF
      var jt = w.flex.capture[i].predT
      # The delivered prediction must be exactly J0_i + K_i delta so that the host's velocity change
      # M delta equals the sum of the booked impulses (momentum is conserved to round-off).
      block:
        var ki: array[6, array[6, float64]]
        if w.flex.fdSensitivity: ki = w.flex.dry[i].kfd
        else: w.fxAnalyticK(i, h, rot, ki)
        var e: array[6, float64]
        for r in 0 ..< 6:
          for c in 0 ..< 6: e[r] += ki[r][c]*delta[c]
        jf = jf + vec3(T(e[0]), T(e[1]), T(e[2]))
        jt = jt + vec3(T(e[3]), T(e[4]), T(e[5]))
      let c = addr w.flex.capture[i]
      c.predF = jf
      c.predT = jt
      c.hasPred = true
      let b = addr w.flex.slots[i].body
      b.state.ledger.reactionAngularImpulse[0].add(float64(jt.x))
      b.state.ledger.reactionAngularImpulse[1].add(float64(jt.y))
      b.state.ledger.reactionAngularImpulse[2].add(float64(jt.z))
      b.state.ledger.reactionWork.add(float64(jf.x)*float64(vm.x) + float64(jf.y)*float64(vm.y) +
        float64(jf.z)*float64(vm.z) + float64(jt.x)*float64(am.x) + float64(jt.y)*float64(am.y) +
        float64(jt.z)*float64(am.z))

proc setFlexVerificationCoupling*[T: SomeFloat](w: var PhysicsWorld[T]; lagged = false; fdSensitivity = false) =
  ## Verification controls only. lagged = true restores the Slice 88 one-substep-lagged coupling for
  ## every host (unstable for large coupling numbers; used as a negative control). fdSensitivity = true
  ## builds the condensed sensitivity by finite differences instead of the analytic form.
  w.flex.lagged = lagged
  w.flex.fdSensitivity = fdSensitivity

proc flexCouplingNumber*[T: SomeFloat](w: PhysicsWorld[T]; host: BodyHandle): T =
  ## Coupling number rho(M^-1 K) of a dynamic host with its flexible beams, as of the last
  ## substep (0 for static, kinematic, sleeping or beam-free hosts). Values near 1 mean the
  ## beams' modal mass dominates the host; the condensed coupling keeps such hosts stable.
  for i in 0 ..< w.flex.slots.len:
    if w.flex.slots[i].alive and w.flex.slots[i].body.def.host == host and
       i < w.flex.capture.len:
      return w.flex.capture[i].kappa
  T(0)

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
