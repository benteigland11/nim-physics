## Slice 74 TEND snapshot chunk, included by snapshot.nim.
proc encodeTendons[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagTend)
  let systemPtr = unsafeAddr wld.tendonSystemView()
  template system: untyped = systemPtr[]
  w.putU32(1'u32)
  w.putU32(uint32(system.slots.len))
  for i in 0 ..< system.slots.len:
    w.putBool(system.slots[i].alive)
    w.putU32(system.slots[i].gen)
    if system.slots[i].alive:
      w.putU32(uint32(system.slots[i].def.branches.len))
      for bi in 0 ..< system.slots[i].def.branches.len:
        w.putFloat(system.slots[i].def.branches[bi].weight)
        w.putU32(uint32(system.slots[i].def.branches[bi].elements.len))
        for ei in 0 ..< system.slots[i].def.branches[bi].elements.len:
          w.putU8(uint8(ord(system.slots[i].def.branches[bi].elements[ei].kind)))
          if system.slots[i].def.branches[bi].elements[ei].kind == teSite:
            w.putBool(system.slots[i].def.branches[bi].elements[ei].site.fixedToWorld)
            w.wrBodyHandle(system.slots[i].def.branches[bi].elements[ei].site.body)
            w.wrVec3(system.slots[i].def.branches[bi].elements[ei].site.local)
          else:
            w.putBool(system.slots[i].def.branches[bi].elements[ei].obstacleFixed)
            w.wrBodyHandle(system.slots[i].def.branches[bi].elements[ei].body)
            w.wrVec3(system.slots[i].def.branches[bi].elements[ei].localCenter)
            w.putFloat(system.slots[i].def.branches[bi].elements[ei].radius)
            if system.slots[i].def.branches[bi].elements[ei].kind == teCylinder:
              w.wrVec3(system.slots[i].def.branches[bi].elements[ei].localAxis)
            w.putBool(system.slots[i].def.branches[bi].elements[ei].hasSide)
            if system.slots[i].def.branches[bi].elements[ei].hasSide:
              w.putBool(system.slots[i].def.branches[bi].elements[ei].side.fixedToWorld)
              w.wrBodyHandle(system.slots[i].def.branches[bi].elements[ei].side.body)
              w.wrVec3(system.slots[i].def.branches[bi].elements[ei].side.local)
      w.putU32(uint32(system.slots[i].def.jointTerms.len))
      for ji in 0 ..< system.slots[i].def.jointTerms.len:
        w.wrJointHandle(system.slots[i].def.jointTerms[ji].joint)
        w.putFloat(system.slots[i].def.jointTerms[ji].coef)
      w.putFloat(system.slots[i].def.offset)
      w.putFloat(system.slots[i].def.restLength)
      w.putFloat(system.slots[i].def.stiffness)
      w.putFloat(system.slots[i].def.damping)
      w.putFloat(system.slots[i].def.maxLength)
      w.putFloat(system.slots[i].def.winchMaxForce)
      w.putFloat(system.slots[i].def.winchMaxRate)
      w.putFloat(system.slots[i].def.minRestLength)
      w.putFloat(system.slots[i].def.maxRestLength)
      w.putFloat(system.slots[i].def.muscleMaxForce)
      w.putFloat(system.slots[i].def.optimalLength)
      w.putFloat(system.slots[i].def.tendonSlackLength)
      w.putFloat(system.slots[i].def.maxShorteningVel)
      w.putFloat(system.slots[i].def.eccentricRatio)
      w.putFloat(system.slots[i].def.activationTime)
      w.putFloat(system.slots[i].def.deactivationTime)
      w.putFloat(system.slots[i].def.initialActivation)
      w.putFloat(system.slots[i].def.breakForce)
      w.putU8(uint8(ord(system.slots[i].def.law)))
      w.putBool(system.slots[i].def.enableHardLimit)
      w.putU8(uint8(ord(system.slots[i].def.drive)))
      for ki in 0 ..< system.slots[i].hinges.len:
        w.putFloat(system.slots[i].hinges[ki].previous)
        w.putFloat(system.slots[i].hinges[ki].unwrapped)
      for wi in 0 ..< system.slots[i].wraps.len:
        w.putBool(system.slots[i].wraps[wi].wrapped)
        w.putBool(system.slots[i].wraps[wi].opposite)
        w.wrVec3(tendonVec(system.slots[i].wraps[wi].midpoint))
      for q in 0 .. 2:
        w.putFloat(system.slots[i].impulses[q])
        w.putFloat(system.slots[i].reportedImpulses[q])
        w.putFloat(system.slots[i].tensions[q])
      w.putFloat(system.slots[i].previousH)
      w.putBool(system.slots[i].hasPreviousH)
      w.putU8(uint8(ord(system.slots[i].winchMode)))
      w.putFloat(system.slots[i].winchRate)
      w.putFloat(system.slots[i].winchTarget)
      w.putBool(system.slots[i].winchStalled)
      w.putFloat(system.slots[i].activation)
      w.putFloat(system.slots[i].excitation)
      w.putBool(system.slots[i].broken)
      w.putFloat(system.slots[i].winchWork)
      w.putFloat(system.slots[i].muscleWork)
      w.putFloat(system.slots[i].meanTension)
      w.putU32(system.slots[i].routeSwitches)
      w.putBool(system.slots[i].sleeping)
  w.putU32(uint32(system.events.len))
  for vi in 0 ..< system.events.len:
    w.putU32(system.events[vi].tendon.index)
    w.putU32(system.events[vi].tendon.gen)
    w.putI32(int32(system.events[vi].substep))
    w.putFloat(system.events[vi].tension)
  w.endChunk(tok)


proc validateTendonSnapshot[T: SomeFloat](system: var TendonSystem[T]; i: int;
                                         st: SnapshotStage[T]): SnapshotError =
  template r: untyped = system.slots[i]
  var nonFinite = false
  template checkFinite(x: untyped) =
    if not tendonFinite(x): nonFinite = true
  for name, value in r.def.fieldPairs:
    when typeof(value) is SomeFloat:
      checkFinite(value)
  for b in r.def.branches:
    checkFinite(b.weight)
    for e in b.elements:
      if e.kind == teSite:
        checkFinite(e.site.local)
      else:
        checkFinite(e.localCenter); checkFinite(e.radius)
        if e.kind == teCylinder: checkFinite(e.localAxis)
        if e.hasSide: checkFinite(e.side.local)
  for j in r.def.jointTerms: checkFinite(j.coef)
  for h in r.hinges:
    checkFinite(h.previous); checkFinite(h.unwrapped)
  for wr in r.wraps: checkFinite(tendonVec(wr.midpoint))
  for q in 0 .. 2:
    checkFinite(r.impulses[q]); checkFinite(r.reportedImpulses[q]); checkFinite(r.tensions[q])
  checkFinite(r.previousH); checkFinite(r.winchRate); checkFinite(r.winchTarget)
  checkFinite(r.activation); checkFinite(r.excitation)
  checkFinite(r.winchWork); checkFinite(r.muscleWork); checkFinite(r.meanTension)
  if nonFinite: return seNonFiniteValue
  if tendonDefinitionError(r.def).len > 0: return seInconsistentState

  let unitTol = when T is float32: T(1e-3) else: T(1e-8)
  template checkBody(h: BodyHandle) =
    if not snapAlive(st.slotSnap, h.index, h.gen):
      return seInconsistentState
  template checkSite(s: TendonSite[T]) =
    if s.fixedToWorld:
      if s.body.index != InvalidBodyHandle.index or s.body.gen != InvalidBodyHandle.gen: return seInconsistentState
    else:
      checkBody(s.body)

  for b in r.def.branches:
    for e in b.elements:
      if e.kind == teSite:
        checkSite(e.site)
      else:
        if e.obstacleFixed:
          if e.body.index != InvalidBodyHandle.index or e.body.gen != InvalidBodyHandle.gen: return seInconsistentState
        else:
          checkBody(e.body)
        if e.kind == teCylinder and abs(length(e.localAxis) - T(1)) > unitTol:
          return seInconsistentState
        if e.hasSide:
          checkSite(e.side)
  for term in r.def.jointTerms:
    let ji = int(term.joint.index)
    if ji >= st.joints.len: return seInconsistentState
    template j: untyped = st.joints[ji]
    if not j.alive or j.broken or j.gen != term.joint.gen or j.def.kind notin {jkHinge, jkPrismatic}:
      return seInconsistentState
    checkBody(j.def.bodyA)
    checkBody(j.def.bodyB)

  var flat = 0
  for b in 0 ..< r.def.branches.len:
    for ei in 0 ..< r.def.branches[b].elements.len:
      let wr = r.wraps[flat]
      if wr.wrapped:
        if r.def.branches[b].elements[ei].kind == teSite: return seInconsistentState
        if abs(length(tendonVec(wr.midpoint)) - T(1)) > unitTol: return seInconsistentState
      else:
        if wr.opposite or wr.midpoint != [T(0), T(0), T(0)]: return seInconsistentState
      inc flat

  for q in 0 .. 2:
    if q == 0 and r.def.law == tlBilateralElastic: continue
    if r.impulses[q] < T(0) or r.reportedImpulses[q] < T(0) or r.tensions[q] < T(0):
      return seInconsistentState
  if r.previousH < T(0) or (r.hasPreviousH and r.previousH <= T(0)):
    return seInconsistentState
  if not tendonRange(r.activation, 0, 1) or not tendonRange(r.excitation, 0, 1):
    return seInconsistentState
  if r.def.drive == tdWinch:
    if abs(r.winchRate) > r.def.winchMaxRate: return seInconsistentState
    if r.winchMode == twTarget and
       (r.winchTarget < r.def.minRestLength or r.winchTarget > r.def.maxRestLength):
      return seInconsistentState
  if r.broken:
    for q in 0 .. 2:
      if r.impulses[q] != T(0): return seInconsistentState
  seOk

proc decodeTendons[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  var system = TendonSystem[T]()
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  let slotCount = rdCount(sr, d, min(limits.maxTendonSlots, MaxTendonSlots), 5)
  if not sr.ok(): return sr.err
  if slotCount == 0: return seInconsistentState
  system.slots = newSeq[TendonRecord[T]](slotCount)
  for i in 0 ..< system.slots.len:
    system.slots[i].alive = rdBool(sr, d)
    system.slots[i].gen = rdU32(sr, d)
    if sr.ok() and system.slots[i].gen == 0'u32: return seInconsistentState
    if system.slots[i].alive:
      let branchCount = rdCount(sr, d, 8, sizeof(T) + 4)
      if not sr.ok(): return sr.err
      system.slots[i].def.branches = newSeq[TendonBranch[T]](branchCount)
      for bi in 0 ..< system.slots[i].def.branches.len:
        system.slots[i].def.branches[bi].weight = rdScalar[T](sr, d)
        let elementCount = rdCount(sr, d, 32, 1 + 8 + 3 * sizeof(T))
        if not sr.ok(): return sr.err
        system.slots[i].def.branches[bi].elements = newSeq[TendonElement[T]](elementCount)
        for ei in 0 ..< system.slots[i].def.branches[bi].elements.len:
          system.slots[i].def.branches[bi].elements[ei].kind = rdEnum[TendonElementKind](sr, d)
          if system.slots[i].def.branches[bi].elements[ei].kind == teSite:
            system.slots[i].def.branches[bi].elements[ei].site.fixedToWorld = rdBool(sr, d)
            system.slots[i].def.branches[bi].elements[ei].site.body = rdBodyHandle(sr, d)
            system.slots[i].def.branches[bi].elements[ei].site.local = rdVec3[T](sr, d)
          else:
            system.slots[i].def.branches[bi].elements[ei].obstacleFixed = rdBool(sr, d)
            system.slots[i].def.branches[bi].elements[ei].body = rdBodyHandle(sr, d)
            system.slots[i].def.branches[bi].elements[ei].localCenter = rdVec3[T](sr, d)
            system.slots[i].def.branches[bi].elements[ei].radius = rdScalar[T](sr, d)
            if system.slots[i].def.branches[bi].elements[ei].kind == teCylinder:
              system.slots[i].def.branches[bi].elements[ei].localAxis = rdVec3[T](sr, d)
            system.slots[i].def.branches[bi].elements[ei].hasSide = rdBool(sr, d)
            if system.slots[i].def.branches[bi].elements[ei].hasSide:
              system.slots[i].def.branches[bi].elements[ei].side.fixedToWorld = rdBool(sr, d)
              system.slots[i].def.branches[bi].elements[ei].side.body = rdBodyHandle(sr, d)
              system.slots[i].def.branches[bi].elements[ei].side.local = rdVec3[T](sr, d)
          if not sr.ok(): return sr.err
        if not sr.ok(): return sr.err
      let jointCount = rdCount(sr, d, 16, 8 + sizeof(T))
      if not sr.ok(): return sr.err
      system.slots[i].def.jointTerms = newSeq[TendonJointTerm[T]](jointCount)
      for ji in 0 ..< system.slots[i].def.jointTerms.len:
        system.slots[i].def.jointTerms[ji].joint = rdJointHandle(sr, d)
        system.slots[i].def.jointTerms[ji].coef = rdScalar[T](sr, d)
        if not sr.ok(): return sr.err
      system.slots[i].def.offset = rdScalar[T](sr, d)
      system.slots[i].def.restLength = rdScalar[T](sr, d)
      system.slots[i].def.stiffness = rdScalar[T](sr, d)
      system.slots[i].def.damping = rdScalar[T](sr, d)
      system.slots[i].def.maxLength = rdScalar[T](sr, d)
      system.slots[i].def.winchMaxForce = rdScalar[T](sr, d)
      system.slots[i].def.winchMaxRate = rdScalar[T](sr, d)
      system.slots[i].def.minRestLength = rdScalar[T](sr, d)
      system.slots[i].def.maxRestLength = rdScalar[T](sr, d)
      system.slots[i].def.muscleMaxForce = rdScalar[T](sr, d)
      system.slots[i].def.optimalLength = rdScalar[T](sr, d)
      system.slots[i].def.tendonSlackLength = rdScalar[T](sr, d)
      system.slots[i].def.maxShorteningVel = rdScalar[T](sr, d)
      system.slots[i].def.eccentricRatio = rdScalar[T](sr, d)
      system.slots[i].def.activationTime = rdScalar[T](sr, d)
      system.slots[i].def.deactivationTime = rdScalar[T](sr, d)
      system.slots[i].def.initialActivation = rdScalar[T](sr, d)
      system.slots[i].def.breakForce = rdScalar[T](sr, d)
      system.slots[i].def.law = rdEnum[TendonLaw](sr, d)
      system.slots[i].def.enableHardLimit = rdBool(sr, d)
      system.slots[i].def.drive = rdEnum[TendonDrive](sr, d)
      if not sr.ok(): return sr.err
      var totalElements = 0
      for bi in 0 ..< system.slots[i].def.branches.len:
        totalElements += system.slots[i].def.branches[bi].elements.len
      if totalElements > min(limits.maxTendonElements, MaxTendonElements):
        return seLimitExceeded
      for ji in 0 ..< system.slots[i].def.jointTerms.len:
        if int(system.slots[i].def.jointTerms[ji].joint.index) >= st.joints.len:
          return seInconsistentState
      system.slots[i].allocateTendonCaches(st.joints)
      for ki in 0 ..< system.slots[i].hinges.len:
        system.slots[i].hinges[ki].previous = rdScalar[T](sr, d)
        system.slots[i].hinges[ki].unwrapped = rdScalar[T](sr, d)
        if not sr.ok(): return sr.err
      for wi in 0 ..< system.slots[i].wraps.len:
        system.slots[i].wraps[wi].wrapped = rdBool(sr, d)
        system.slots[i].wraps[wi].opposite = rdBool(sr, d)
        system.slots[i].wraps[wi].midpoint = tendonArr(rdVec3[T](sr, d))
        if not sr.ok(): return sr.err
      for q in 0 .. 2:
        system.slots[i].impulses[q] = rdScalar[T](sr, d)
        system.slots[i].reportedImpulses[q] = rdScalar[T](sr, d)
        system.slots[i].tensions[q] = rdScalar[T](sr, d)
        if not sr.ok(): return sr.err
      system.slots[i].previousH = rdScalar[T](sr, d)
      system.slots[i].hasPreviousH = rdBool(sr, d)
      system.slots[i].winchMode = rdEnum[TendonWinchMode](sr, d)
      system.slots[i].winchRate = rdScalar[T](sr, d)
      system.slots[i].winchTarget = rdScalar[T](sr, d)
      system.slots[i].winchStalled = rdBool(sr, d)
      system.slots[i].activation = rdScalar[T](sr, d)
      system.slots[i].excitation = rdScalar[T](sr, d)
      system.slots[i].broken = rdBool(sr, d)
      system.slots[i].winchWork = rdScalar[T](sr, d)
      system.slots[i].muscleWork = rdScalar[T](sr, d)
      system.slots[i].meanTension = rdScalar[T](sr, d)
      system.slots[i].routeSwitches = rdU32(sr, d)
      system.slots[i].sleeping = rdBool(sr, d)
      if not sr.ok(): return sr.err
      let validation = validateTendonSnapshot(system, i, st)
      if validation != seOk: return validation
    if not sr.ok(): return sr.err
  let eventCount = rdCount(sr, d, system.slots.len, 12 + sizeof(T))
  if not sr.ok(): return sr.err
  system.events = newSeq[TendonBreakEvent[T]](eventCount)
  for vi in 0 ..< system.events.len:
    system.events[vi].tendon.index = rdU32(sr, d)
    system.events[vi].tendon.gen = rdU32(sr, d)
    system.events[vi].substep = rdNonNegI32(sr, d)
    system.events[vi].tension = rdScalar[T](sr, d)
    if not sr.ok(): return sr.err

  if not sr.ok(): return sr.err
  for vi in 0 ..< system.events.len:
    let ev = system.events[vi]
    if not tendonFinite(ev.tension): return seNonFiniteValue
    if int(ev.tendon.index) >= system.slots.len: return seInconsistentState
    if vi > 0:
      let prev = system.events[vi - 1]
      if prev.substep > ev.substep or
         (prev.substep == ev.substep and prev.tendon.index >= ev.tendon.index):
        return seInconsistentState
    system.broken.add(ev.tendon)
  for i in 0 ..< system.slots.len:
    if system.slots[i].alive:
      inc system.liveCount
      if not system.slots[i].broken: inc system.intactCount
  let finished = finishSpan(sr)
  if finished != seOk: return finished
  st.tendons = move(system)
  seOk
