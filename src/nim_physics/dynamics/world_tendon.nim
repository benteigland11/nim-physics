## Slice 74 — included by world.nim after world_variable_mass.
## Handle-based world API and solver passes for tendons, pulleys, winches and muscles.

from cg/universal_tendon3d_nim/src/tendon3d_lib as tdLib import nil
from cg/universal_onb3d_nim/src/onb3d_lib as tdOnb import nil

type
  TdPose[T] = object
    pos: Vec3[T]
    rot: Quat[T]
    index: int32

type
  TdEval[T] = object
    ok: bool
    length: T
    switched: bool
    fault: NumericalDiagnostic

func hasActiveTendons[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.tendonSystem.intactCount > 0

func isTendonAlive*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): bool =
  let i = int(h.index)
  i >= 0 and i < w.tendonSystem.slots.len and w.tendonSystem.slots[i].alive and
    w.tendonSystem.slots[i].gen == h.gen

func tendonCount*[T: SomeFloat](w: PhysicsWorld[T]): int = w.tendonSystem.liveCount

func tendonHandles*[T: SomeFloat](w: PhysicsWorld[T]): seq[TendonHandle] =
  for i in 0 ..< w.tendonSystem.slots.len:
    if w.tendonSystem.slots[i].alive:
      result.add(TendonHandle(index: uint32(i), gen: w.tendonSystem.slots[i].gen))

func brokenTendons*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[TendonHandle] =
  w.tendonSystem.broken

func tendonBreakEvents*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[TendonBreakEvent[T]] =
  w.tendonSystem.events

func tdBodyPose[T](w: PhysicsWorld[T]; body: BodyHandle; fixed: bool; substep: bool): TdPose[T] {.inline.} =
  if fixed:
    return TdPose[T](pos: zeroVec3[T](), rot: identityQuat[T](), index: -1)
  let i = w.arena.denseIndex(body)
  if i < 0:
    return TdPose[T](pos: zeroVec3[T](), rot: identityQuat[T](), index: -2)
  if substep:
    let xf = w.bodySubstepTransform(int(i))
    TdPose[T](pos: xf.translation, rot: xf.rotation, index: i)
  else:
    TdPose[T](pos: w.arena.sims[i].pos, rot: w.arena.sims[i].rot, index: i)

func tdSitePose[T](w: PhysicsWorld[T]; s: TendonSite[T]; substep: bool): TdPose[T] {.inline.} =
  w.tdBodyPose(s.body, s.fixedToWorld, substep)

func tdWorldPoint[T](p: TdPose[T]; local: Vec3[T]): Vec3[T] {.inline.} =
  if p.index == -1: local else: p.pos + rotate(p.rot, local)

func tdRelative[T](a: TdPose[T]; la: Vec3[T]; c: TdPose[T]; lc: Vec3[T]): Vec3[T] {.inline.} =
  if a.index == c.index:
    if a.index == -1: return la - lc
    return rotate(a.rot, la - lc)
  let va = if a.index == -1: la else: rotate(a.rot, la)
  let vc = if c.index == -1: lc else: rotate(c.rot, lc)
  (a.pos - c.pos) + va - vc

func tdAdd[T](jac: ptr seq[tdLib.Wrench[T]]; p: TdPose[T]; local: Vec3[T]; g: Vec3[T]; weight: T) =
  if jac != nil and p.index >= 0:
    let gw = g * weight
    let lever = rotate(p.rot, local)
    tdLib.addWrench(jac[], p.index, tendonArr(gw), tendonArr(cross(lever, gw)))

func tdJointValid[T](w: PhysicsWorld[T]; h: JointHandle): bool =
  let i = int(h.index)
  if i < 0 or i >= w.joints.len: return false
  template j: untyped = w.joints[i]
  j.alive and not j.broken and j.gen == h.gen and
    j.def.kind in {jkHinge, jkPrismatic} and
    w.arena.isAlive(j.def.bodyA) and w.arena.isAlive(j.def.bodyB)

func tdFault(fault: NumericalFault; ti, sub: int): NumericalDiagnostic =
  if fault == nfOutOfRange:
    numericalDiagnostic(nfOutOfRange, npPostStep, nsTendon, ti, cstring("tendon.wrap"), sub)
  else:
    numericalDiagnostic(nfNonFinite, npPostStep, nsTendon, ti, cstring("tendon.state"), -1)


proc tdEvaluateCore[T](w: PhysicsWorld[T]; ti: int; substep: bool;
    jac: ptr seq[tdLib.Wrench[T]];
    path: ptr seq[Vec3[T]]; pathBranch: int;
    wraps: ptr seq[TendonWrapInfo[T]];
    commitWraps: ptr seq[tdLib.WrapHistory[T]];
    commitHinges: ptr seq[TendonHingeHistory[T]]): TdEval[T] =
  template r: untyped = w.tendonSystem.slots[ti]
  result.ok = true
  if jac != nil: jac[].setLen(0)

  if r.def.jointTerms.len > 0:
    result.length = r.def.offset
    for k in 0 ..< r.def.jointTerms.len:
      let term = r.def.jointTerms[k]
      if not w.tdJointValid(term.joint):
        result.ok = false
        result.fault = tdFault(nfNonFinite, ti, -1)
        return
      let ji = int(term.joint.index)
      template j: untyped = w.joints[ji].def
      let pa = w.tdBodyPose(j.bodyA, false, substep)
      let pb = w.tdBodyPose(j.bodyB, false, substep)
      if j.kind == jkHinge:
        let ha = tendonHingeAngle(j, pa.rot, pb.rot)
        let updated = r.hinges[k].unwrapped + wrapTendonAngle(ha.angle - r.hinges[k].previous)
        result.length += term.coef * updated
        if commitHinges != nil:
          commitHinges[][k].previous = ha.angle
          commitHinges[][k].unwrapped = updated
        if jac != nil:
          tdLib.addWrench(jac[], pa.index, tdLib.zeroPv[T](), tendonArr(ha.axis * (-term.coef)))
          tdLib.addWrench(jac[], pb.index, tdLib.zeroPv[T](), tendonArr(ha.axis * term.coef))
      else:
        let a = tendonPrismaticAxis(j, pa.rot)
        let ra = rotate(pa.rot, j.localAnchorA)
        let rb = rotate(pb.rot, j.localAnchorB)
        let d = (pb.pos - pa.pos) + rb - ra
        result.length += term.coef * dot(d, a)
        if jac != nil:
          let c = term.coef
          tdLib.addWrench(jac[], pb.index, tendonArr(a * c), tendonArr(cross(rb, a) * c))
          tdLib.addWrench(jac[], pa.index, tendonArr(a * (-c)),
                          tendonArr(( -cross(ra, a) + cross(a, d) ) * c))
  else:
    var flat = 0
    for b in 0 ..< r.def.branches.len:
      template branch: untyped = r.def.branches[b]
      let weight = branch.weight
      let wantPath = path != nil and (pathBranch < 0 or pathBranch == b)
      var branchLength = T(0)
      let first = branch.elements[0].site
      if wantPath:
        path[].add(tdWorldPoint(w.tdSitePose(first, substep), first.local))
      var i = 0
      while i < branch.elements.len - 1:
        let sa = branch.elements[i].site
        let pa = w.tdSitePose(sa, substep)
        if pa.index == -2:
          result.ok = false
          result.fault = tdFault(nfNonFinite, ti, -1)
          return
        let nextKind = branch.elements[i + 1].kind
        if nextKind == teSite:
          let sb = branch.elements[i + 1].site
          let pb = w.tdSitePose(sb, substep)
          if pb.index == -2:
            result.ok = false
            result.fault = tdFault(nfNonFinite, ti, -1)
            return
          let d = tdRelative(pb, sb.local, pa, sa.local)
          let seg = tdLib.straightSegment(tdLib.zeroPv[T](), tendonArr(d))
          if seg.status != tdLib.psOk:
            result.ok = false
            result.fault = tdFault(nfNonFinite, ti, -1)
            return
          branchLength += seg.length
          if jac != nil and seg.length > T(0):
            tdAdd(jac, pa, sa.local, tendonVec(seg.gradA), weight)
            tdAdd(jac, pb, sb.local, tendonVec(seg.gradB), weight)
          if wantPath:
            path[].add(tdWorldPoint(pb, sb.local))
          inc i
        else:
          let oi = i + 1
          template ob: untyped = branch.elements[oi]
          let sb = branch.elements[i + 2].site
          let pb = w.tdSitePose(sb, substep)
          let pc = w.tdBodyPose(ob.body, ob.obstacleFixed, substep)
          if pb.index == -2 or pc.index == -2:
            result.ok = false
            result.fault = tdFault(nfNonFinite, ti, -1)
            return
          var input = tdLib.WrapInput[T](
            a: tendonArr(tdRelative(pa, sa.local, pc, ob.localCenter)),
            b: tendonArr(tdRelative(pb, sb.local, pc, ob.localCenter)),
            radius: ob.radius,
            cylinder: ob.kind == teCylinder,
            hasSide: ob.hasSide)
          if ob.kind == teCylinder:
            input.axis = tendonArr(if ob.obstacleFixed: ob.localAxis else: rotate(pc.rot, ob.localAxis))
          if ob.hasSide:
            let ps = w.tdSitePose(ob.side, substep)
            if ps.index == -2:
              result.ok = false
              result.fault = tdFault(nfNonFinite, ti, -1)
              return
            input.side = tendonArr(tdRelative(ps, ob.side.local, pc, ob.localCenter))
          let hi = flat + oi
          let hist = r.wraps[hi]
          input.previous = hist
          if hist.wrapped and not ob.obstacleFixed:
            input.previous.midpoint = tendonArr(rotate(pc.rot, tendonVec(hist.midpoint)))
          let seg = tdLib.wrappedSegmentWith(input, TdBasis[T](rot: pc.rot))
          if seg.status != tdLib.psOk:
            result.ok = false
            if seg.status == tdLib.psInsideObstacle:
              result.fault = tdFault(nfOutOfRange, ti, b * 32 + oi)
            else:
              result.fault = tdFault(nfNonFinite, ti, -1)
            return
          branchLength += seg.length
          if seg.switched: result.switched = true
          if jac != nil and seg.length > T(0):
            tdAdd(jac, pa, sa.local, tendonVec(seg.gradA), weight)
            tdAdd(jac, pb, sb.local, tendonVec(seg.gradB), weight)
            if seg.wrapped and pc.index >= 0:
              let ow = tdLib.obstacleWrench(seg)
              let g = tendonVec(ow.linear)
              let torque = tendonVec(ow.angular) + cross(rotate(pc.rot, ob.localCenter), g)
              tdLib.addWrench(jac[], pc.index, tendonArr(g * weight), tendonArr(torque * weight))
          if wraps != nil:
            wraps[].add(TendonWrapInfo[T](branch: b, element: oi, wrapped: seg.wrapped,
              fallback: seg.fallback, oppositeSide: seg.opposite, arcAngle: seg.arc))
          if wantPath:
            if seg.wrapped:
              let center = tdWorldPoint(pc, ob.localCenter)
              for k in 0 .. 8:
                path[].add(center + tendonVec(tdLib.arcPoint(seg, k, 8)))
            path[].add(tdWorldPoint(pb, sb.local))
          if commitWraps != nil:
            var next = tdLib.WrapHistory[T]()
            if seg.wrapped:
              next.wrapped = true
              next.opposite = seg.opposite
              next.midpoint = seg.midpoint
              if not ob.obstacleFixed:
                next.midpoint = tendonArr(rotate(conj(pc.rot), tendonVec(seg.midpoint)))
            commitWraps[][hi] = next
          i += 2
      result.length += weight * branchLength
      flat += branch.elements.len

  if not tendonFinite(result.length):
    result.ok = false
    result.fault = tdFault(nfNonFinite, ti, -1)
    return
  if jac != nil:
    for k in 0 ..< jac[].len:
      if not tdLib.pfinite(jac[][k].linear) or not tdLib.pfinite(jac[][k].angular):
        result.ok = false
        result.fault = tdFault(nfNonFinite, ti, -1)
        return

func tdJointOrBodyDead[T](w: PhysicsWorld[T]; ti: int): bool =
  template r: untyped = w.tendonSystem.slots[ti]
  for p in r.participants:
    if not w.arena.isAlive(p): return true
  for j in r.def.jointTerms:
    if not w.tdJointValid(j.joint): return true
  false

proc tdEval[T](w: PhysicsWorld[T]; ti: int; substep: bool): TdEval[T] =
  tdEvaluateCore(w, ti, substep,
    cast[ptr seq[tdLib.Wrench[T]]](nil),
    cast[ptr seq[Vec3[T]]](nil), -1,
    cast[ptr seq[TendonWrapInfo[T]]](nil),
    cast[ptr seq[tdLib.WrapHistory[T]]](nil),
    cast[ptr seq[TendonHingeHistory[T]]](nil))

proc tdCommit[T](w: var PhysicsWorld[T]; ti: int; substep: bool): TdEval[T] =
  tdEvaluateCore(w, ti, substep,
    addr w.tendonSystem.slots[ti].wrenches,
    cast[ptr seq[Vec3[T]]](nil), -1,
    cast[ptr seq[TendonWrapInfo[T]]](nil),
    addr w.tendonSystem.slots[ti].wraps,
    addr w.tendonSystem.slots[ti].hinges)

proc tdWake[T](w: var PhysicsWorld[T]; ti: int; exclude = InvalidBodyHandle) =
  for k in 0 ..< w.tendonSystem.slots[ti].participants.len:
    let p = w.tendonSystem.slots[ti].participants[k]
    if p == exclude: continue
    let i = int(w.arena.denseIndex(p))
    if i >= 0 and w.arena.sims[i].kind == btDynamic:
      w.arena.setAwake(i)
      w.sleepTrackers[i].resetSleepTracker()

func tdDynamicState[T](w: PhysicsWorld[T]; ti: int): tuple[first: int, dynamic: bool, asleep: bool] =
  result.first = -1
  result.asleep = true
  for p in w.tendonSystem.slots[ti].participants:
    let i = int(w.arena.denseIndex(p))
    if i >= 0 and w.arena.sims[i].kind == btDynamic:
      if result.first < 0: result.first = i
      result.dynamic = true
      if not w.arena.isSleeping(i): result.asleep = false
  if not result.dynamic: result.asleep = false

func tdWinchCanMove[T](r: TendonRecord[T]): bool =
  if r.def.drive != tdWinch: return false
  if r.winchMode == twTarget:
    return r.winchTarget != r.def.restLength
  if r.winchRate < T(0): return r.def.restLength > r.def.minRestLength
  if r.winchRate > T(0): return r.def.restLength < r.def.maxRestLength
  false

func tdDriven[T](w: PhysicsWorld[T]; ti: int): bool =
  template r: untyped = w.tendonSystem.slots[ti]
  if not r.alive or r.broken: return false
  if tdWinchCanMove(r): return true
  if r.def.drive == tdMuscle and abs(r.activation - r.excitation) > T(1e-4): return true
  for p in r.participants:
    let i = int(w.arena.denseIndex(p))
    if i >= 0 and w.arena.sims[i].kind == btKinematic:
      if lengthSq(w.arena.states[i].linVel) > T(0) or lengthSq(w.arena.states[i].angVel) > T(0):
        return true
  false

proc tdEnsure[X](s: var seq[X]; reserved: var int; needed: int) =
  if reserved >= needed: return
  var copy = newSeqOfCap[X](max(needed, 8))
  for i in 0 ..< s.len: copy.add(s[i])
  s = move(copy)
  reserved = max(needed, 8)

proc reserveTendonScratch[T: SomeFloat](w: var PhysicsWorld[T]) =
  let n = w.tendonSystem.slots.len
  if n == 0: return
  tdEnsure(w.tendonSystem.events, w.tendonSystem.eventCapacity, n)
  tdEnsure(w.tendonSystem.broken, w.tendonSystem.brokenCapacity, n)
  tdEnsure(w.tendonSystem.nonDynamic, w.tendonSystem.nonDynamicCapacity, n)

  var edgeNeed = 0
  for ti in 0 ..< n:
    if w.tendonSystem.slots[ti].alive:
      edgeNeed += w.tendonSystem.slots[ti].participants.len
  let baseEdges = max(w.tendonSystem.baseEdgeCapacity, 16)
  let total = baseEdges + edgeNeed
  if w.tendonSystem.edgeCapacity < total:
    tdEnsure(w.scratch.islandEdges, w.tendonSystem.edgeCapacity, total)

  let cap = max(8, max(w.lastIslands.islandCount, w.scratch.islandContacts.len))
  if w.scratch.islandTendons.len < cap:
    w.scratch.islandTendons.setLen(cap)
  for isl in 0 ..< w.lastIslands.islandCount:
    if w.scratch.islandTendons[isl].len == 0:
      # Partitioning grows individual lists when an island first receives tendons.
      discard

proc tdRemoveIndex[T](w: var PhysicsWorld[T]; ti: int; exclude = InvalidBodyHandle) =
  w.tdWake(ti, exclude)
  let gen0 = w.tendonSystem.slots[ti].gen
  let nextGen = if gen0 == high(uint32): 1'u32 else: gen0 + 1'u32
  if not w.tendonSystem.slots[ti].broken:
    dec w.tendonSystem.intactCount
  dec w.tendonSystem.liveCount
  w.tendonSystem.slots[ti] = TendonRecord[T](alive: false, gen: nextGen)

proc removeTendon*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle): bool =
  if not w.isTendonAlive(h): return false
  w.tdRemoveIndex(int(h.index))
  true

func tdClearReported[T](r: var TendonRecord[T]) =
  for k in 0 .. 2:
    r.impulses[k] = T(0)
    r.reportedImpulses[k] = T(0)
    r.tensions[k] = T(0)

proc cutTendon*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle): bool =
  if not w.isTendonAlive(h): return false
  let ti = int(h.index)
  if w.tendonSystem.slots[ti].broken: return false
  w.tendonSystem.slots[ti].broken = true
  tdClearReported(w.tendonSystem.slots[ti])
  w.tendonSystem.slots[ti].meanTension = T(0)
  w.tendonSystem.slots[ti].frameImpulse = T(0)
  dec w.tendonSystem.intactCount
  w.tdWake(ti)
  true

proc tdDestroyBody[T](w: var PhysicsWorld[T]; h: BodyHandle) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    if w.tendonSystem.slots[ti].alive and w.tendonSystem.slots[ti].tendonReferencesBody(h):
      w.tdRemoveIndex(ti, h)

proc tdRemoveJoint[T](w: var PhysicsWorld[T]; h: JointHandle) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    if w.tendonSystem.slots[ti].alive and w.tendonSystem.slots[ti].tendonReferencesJoint(h):
      w.tdRemoveIndex(ti)

proc tdTeleport[T](w: var PhysicsWorld[T]; h: BodyHandle) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    if not r.alive or not r.tendonReferencesBody(h): continue
    for k in 0 .. 2: r.impulses[k] = T(0)
    for k in 0 ..< r.wraps.len: tdLib.clearHistory(r.wraps[k])
    r.cacheValid = false
    for k in 0 ..< r.def.jointTerms.len:
      let jh = r.def.jointTerms[k].joint
      if w.tdJointValid(jh):
        let ji = int(jh.index)
        if w.joints[ji].def.kind == jkHinge:
          let a = w.tdBodyPose(w.joints[ji].def.bodyA, false, false)
          let b = w.tdBodyPose(w.joints[ji].def.bodyB, false, false)
          let angle = tendonHingeAngle(w.joints[ji].def, a.rot, b.rot).angle
          r.hinges[k].unwrapped += wrapTendonAngle(angle - r.hinges[k].previous)
          r.hinges[k].previous = angle
    w.tdWake(ti)

proc tdKinematicChanged[T](w: var PhysicsWorld[T]; h: BodyHandle) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    if w.tendonSystem.slots[ti].alive and not w.tendonSystem.slots[ti].broken and
        w.tendonSystem.slots[ti].tendonReferencesBody(h):
      w.tdWake(ti)

proc addTendon*[T: SomeFloat](w: var PhysicsWorld[T]; def: TendonDef[T]): TendonHandle =
  let err = tendonDefinitionError(def)
  if err.len > 0:
    raise newException(TendonError, err)
  for b in def.branches:
    for e in b.elements:
      if e.kind == teSite:
        if not e.site.fixedToWorld and not w.arena.isAlive(e.site.body):
          raise newException(TendonError, "tendon site references a dead body")
      else:
        if not e.obstacleFixed and not w.arena.isAlive(e.body):
          raise newException(TendonError, "tendon obstacle references a dead body")
        if e.hasSide and not e.side.fixedToWorld and not w.arena.isAlive(e.side.body):
          raise newException(TendonError, "tendon side site references a dead body")
  for j in def.jointTerms:
    if not w.tdJointValid(j.joint):
      raise newException(TendonError, "tendon requires a live, unbroken hinge or prismatic joint")

  var slot = -1
  for i in 0 ..< w.tendonSystem.slots.len:
    if not w.tendonSystem.slots[i].alive:
      slot = i
      break
  if slot < 0 and w.tendonSystem.slots.len >= MaxTendonSlots:
    raise newException(TendonError, "tendon slot limit reached")

  var rec = TendonRecord[T]()
  rec.alive = true
  rec.gen = if slot >= 0: w.tendonSystem.slots[slot].gen else: 1'u32
  rec.def = copyTendonDef(def)
  normalizeTendonDef(rec.def)
  rec.allocateTendonCaches(w.joints)
  rec.winchMode = twRate
  rec.activation = def.initialActivation
  rec.excitation = def.initialActivation
  for k in 0 ..< rec.def.jointTerms.len:
    let ji = int(rec.def.jointTerms[k].joint.index)
    if w.joints[ji].def.kind == jkHinge:
      let a = w.tdBodyPose(w.joints[ji].def.bodyA, false, false)
      let b = w.tdBodyPose(w.joints[ji].def.bodyB, false, false)
      let angle = tendonHingeAngle(w.joints[ji].def, a.rot, b.rot).angle
      rec.hinges[k] = TendonHingeHistory[T](previous: angle, unwrapped: angle)

  # Evaluate against a temporary insertion; restore exactly if insertion geometry fails.
  let appended = slot < 0
  var previous = TendonRecord[T]()
  if appended:
    slot = w.tendonSystem.slots.len
    w.tendonSystem.slots.add(move(rec))
  else:
    previous = move(w.tendonSystem.slots[slot])
    w.tendonSystem.slots[slot] = move(rec)

  let evaluation = w.tdCommit(slot, false)
  if not evaluation.ok:
    if appended:
      w.tendonSystem.slots.setLen(w.tendonSystem.slots.len - 1)
    else:
      w.tendonSystem.slots[slot] = move(previous)
    if evaluation.fault.fault == nfOutOfRange:
      raise newException(TendonError, "tendon endpoint or side site is inside or on a wrapping obstacle")
    raise newException(TendonError, "non-finite tendon geometry")

  inc w.tendonSystem.liveCount
  inc w.tendonSystem.intactCount
  w.reserveTendonScratch()
  w.tdWake(slot)
  TendonHandle(index: uint32(slot), gen: w.tendonSystem.slots[slot].gen)


func tdMutable[T](w: PhysicsWorld[T]; h: TendonHandle): bool {.inline.} =
  w.isTendonAlive(h) and not w.tendonSystem.slots[int(h.index)].broken

proc setTendonWinch*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; rate: T): bool =
  if not w.tdMutable(h) or not tendonFinite(rate): return false
  let ti = int(h.index)
  template r: untyped = w.tendonSystem.slots[ti]
  if r.def.drive != tdWinch: return false
  let value = clamp(rate, -r.def.winchMaxRate, r.def.winchMaxRate)
  let changed = r.winchMode != twRate or r.winchRate != value
  r.winchMode = twRate
  r.winchRate = value
  if changed:
    r.winchStalled = false
    w.tdWake(ti)
  true

proc setTendonWinchTarget*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; target: T): bool =
  if not w.tdMutable(h) or not tendonFinite(target): return false
  let ti = int(h.index)
  template r: untyped = w.tendonSystem.slots[ti]
  if r.def.drive != tdWinch or target < r.def.minRestLength or target > r.def.maxRestLength:
    return false
  let changed = r.winchMode != twTarget or r.winchTarget != target
  r.winchMode = twTarget
  r.winchTarget = target
  r.winchRate = T(0)
  if changed:
    r.winchStalled = false
    w.tdWake(ti)
  true

proc setTendonExcitation*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; excitation: T): bool =
  if not w.tdMutable(h) or not tendonRange(excitation, 0, 1): return false
  let ti = int(h.index)
  template r: untyped = w.tendonSystem.slots[ti]
  if r.def.drive != tdMuscle: return false
  let changed = r.excitation != excitation
  r.excitation = excitation
  if changed: w.tdWake(ti)
  true

proc setTendonRestLength*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; restLength: T): bool =
  if not w.tdMutable(h) or not tendonFinite(restLength): return false
  let ti = int(h.index)
  template r: untyped = w.tendonSystem.slots[ti]
  if not tendonRestValid(r.def, restLength): return false
  let delta = restLength - r.def.restLength
  if r.def.enableHardLimit and not tendonBounded(r.def.maxLength + delta): return false
  if delta != T(0):
    r.def.restLength = restLength
    if r.def.enableHardLimit:
      r.def.maxLength += delta
    for k in 0 .. 2: r.impulses[k] = T(0)
    w.tdWake(ti)
  true

proc setTendonMaterial*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; stiffness, damping: T): bool =
  if not w.tdMutable(h): return false
  let ti = int(h.index)
  template r: untyped = w.tendonSystem.slots[ti]
  if r.def.law notin {tlElastic, tlBilateralElastic}: return false
  if not tendonRange(stiffness, 0, 1e9) or not tendonRange(damping, 0, 1e9): return false
  let changed = r.def.stiffness != stiffness or r.def.damping != damping
  r.def.stiffness = stiffness
  r.def.damping = damping
  for k in 0 .. 2: r.impulses[k] = T(0)
  if changed: w.tdWake(ti)
  true

func tendonDef*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): TendonDef[T] =
  if w.isTendonAlive(h):
    result = copyTendonDef(w.tendonSystem.slots[int(h.index)].def)

proc tdRate[T](w: PhysicsWorld[T]; jac: seq[tdLib.Wrench[T]]): T =
  for k in 0 ..< jac.len:
    let i = int(jac[k].key)
    if w.arena.sims[i].kind != btStatic:
      result += dot(tendonVec(jac[k].linear), w.arena.states[i].linVel) +
                dot(tendonVec(jac[k].angular), w.arena.states[i].angVel)

proc tendonInfo*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): TendonInfo[T] =
  if not w.isTendonAlive(h): return
  let ti = int(h.index)
  template r: untyped = w.tendonSystem.slots[ti]
  result.valid = true
  result.restLength = r.def.restLength
  result.maxLength = if r.def.law == tlHard: r.def.restLength else: r.def.maxLength
  result.elasticTension = r.tensions[0]
  result.hardTension = r.tensions[1]
  result.muscleTension = r.tensions[2]
  result.tension = r.tensions[0] + r.tensions[1] + r.tensions[2]
  result.elasticImpulse = r.reportedImpulses[0]
  result.hardImpulse = r.reportedImpulses[1]
  result.muscleImpulse = r.reportedImpulses[2]
  result.meanTension = r.meanTension
  result.activation = r.activation
  result.excitation = r.excitation
  result.winchMode = r.winchMode
  result.winchRate = r.winchRate
  result.winchTarget = r.winchTarget
  result.winchStalled = r.winchStalled
  result.broken = r.broken
  result.slack = not r.broken and result.tension == T(0)
  result.sleeping = w.tdDynamicState(ti).asleep
  result.winchWork = r.winchWork
  result.muscleWork = r.muscleWork
  result.routeSwitches = r.routeSwitches
  var jac: seq[tdLib.Wrench[T]]
  var wraps: seq[TendonWrapInfo[T]]
  let ev = tdEvaluateCore(w, ti, false, addr jac,
    cast[ptr seq[Vec3[T]]](nil), -1, addr wraps,
    cast[ptr seq[tdLib.WrapHistory[T]]](nil),
    cast[ptr seq[TendonHingeHistory[T]]](nil))
  result.geometryValid = ev.ok
  if ev.ok:
    result.length = ev.length
    result.lengthRate = w.tdRate(jac)
    result.wraps = move(wraps)
    if r.def.law in {tlElastic, tlBilateralElastic} and not r.broken:
      result.elasticEnergy = tdLib.elasticEnergy(ev.length, r.def.restLength, r.def.stiffness,
        r.def.law == tlBilateralElastic)

proc tdPath[T](w: PhysicsWorld[T]; h: TendonHandle; branch: int; output: var seq[Vec3[T]]) =
  output.setLen(0)
  if not w.isTendonAlive(h): return
  let ti = int(h.index)
  if w.tendonSystem.slots[ti].def.jointTerms.len > 0: return
  if branch < -1 or branch >= w.tendonSystem.slots[ti].def.branches.len: return
  let ev = tdEvaluateCore(w, ti, false, cast[ptr seq[tdLib.Wrench[T]]](nil),
    addr output, branch, cast[ptr seq[TendonWrapInfo[T]]](nil),
    cast[ptr seq[tdLib.WrapHistory[T]]](nil),
    cast[ptr seq[TendonHingeHistory[T]]](nil))
  if not ev.ok: output.setLen(0)

proc tendonPathInto*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle; output: var seq[Vec3[T]]) =
  w.tdPath(h, -1, output)

proc tendonPath*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): seq[Vec3[T]] =
  w.tdPath(h, -1, result)

proc tendonBranchPath*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle; branch: int): seq[Vec3[T]] =
  if branch < 0: return
  w.tdPath(h, branch, result)

proc tendonJacobian*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): seq[TendonJacobianEntry[T]] =
  if not w.isTendonAlive(h): return
  let ti = int(h.index)
  var jac: seq[tdLib.Wrench[T]]
  let ev = tdEvaluateCore(w, ti, false, addr jac,
    cast[ptr seq[Vec3[T]]](nil), -1, cast[ptr seq[TendonWrapInfo[T]]](nil),
    cast[ptr seq[tdLib.WrapHistory[T]]](nil),
    cast[ptr seq[TendonHingeHistory[T]]](nil))
  if not ev.ok: return
  for e in jac:
    let entry = TendonJacobianEntry[T](body: w.arena.handleAt(int(e.key)),
      linear: tendonVec(e.linear), angular: tendonVec(e.angular))
    var i = result.len
    result.add(entry)
    while i > 0 and result[i - 1].body.index > entry.body.index:
      result[i] = result[i - 1]
      dec i
    result[i] = entry

func tdHasHard[T](d: TendonDef[T]): bool {.inline.} =
  d.law == tlHard or (d.law == tlElastic and d.enableHardLimit)

func tdLimit[T](d: TendonDef[T]): T {.inline.} =
  if d.law == tlHard: d.restLength else: d.maxLength

proc tdSetFault[T](w: var PhysicsWorld[T]; ti: int; f: NumericalDiagnostic) =
  template r: untyped = w.tendonSystem.slots[ti]
  r.fault = f
  r.skip = true
  for k in 0 .. 2:
    r.impulses[k] = T(0)
    r.reportedImpulses[k] = T(0)
    r.tensions[k] = T(0)

proc prepareTendon[T](w: var PhysicsWorld[T]; ti: int; h: T) =
  template r: untyped = w.tendonSystem.slots[ti]
  if not r.alive or r.broken: return
  r.prepared = false
  if r.skip: return
  let ds = w.tdDynamicState(ti)
  if ds.dynamic and ds.asleep:
    r.sleeping = true
    return
  r.sleeping = false

  let ev = w.tdCommit(ti, true)
  if not ev.ok:
    w.tdSetFault(ti, ev.fault)
    return
  r.length = ev.length
  if ev.switched:
    for k in 0 .. 2: r.impulses[k] = T(0)
    inc r.routeSwitches

  r.oldLimit = tdLimit(r.def)
  r.winchDelta = T(0)
  if r.def.drive == tdWinch:
    let rest = r.def.restLength
    var proposed = rest
    if r.winchMode == twRate:
      proposed = rest + r.winchRate * h
    else:
      let stepLen = r.def.winchMaxRate * h
      let diff = r.winchTarget - rest
      if abs(diff) <= stepLen: proposed = r.winchTarget
      elif diff > T(0): proposed = rest + stepLen
      else: proposed = rest - stepLen
    proposed = clamp(proposed, r.def.minRestLength, r.def.maxRestLength)
    var delta = proposed - rest
    let previousTension = abs(r.tensions[0] + r.tensions[1] + r.tensions[2])
    if delta < T(0) and r.def.winchMaxForce > T(0) and previousTension > r.def.winchMaxForce:
      r.winchStalled = true
      delta = T(0)
    else:
      r.winchStalled = false
      if delta != T(0):
        if r.def.law in {tlElastic, tlBilateralElastic}:
          let bilateral = r.def.law == tlBilateralElastic
          r.winchWork += tdLib.elasticEnergy(r.length, proposed, r.def.stiffness, bilateral) -
                         tdLib.elasticEnergy(r.length, rest, r.def.stiffness, bilateral)
        r.def.restLength = proposed
        if r.def.enableHardLimit:
          r.def.maxLength += delta
        r.winchDelta = delta
  elif r.def.drive == tdMuscle:
    r.activation = tdLib.advanceActivation(r.activation, r.excitation, r.def.activationTime,
                                           r.def.deactivationTime, h)
  r.newLimit = tdLimit(r.def)
  r.constraint = r.length - r.def.restLength

  var inverseMass = T(0)
  for k in 0 ..< r.wrenches.len:
    let i = int(r.wrenches[k].key)
    r.response[k] = zeroVec3[T]()
    r.linearResponse[k] = T(0)
    if w.arena.sims[i].kind == btDynamic:
      let im = w.arena.states[i].invMass
      var invI = w.arena.sims[i].invInertiaWorld
      let dTheta = w.arena.states[i].deltaRotVec
      if lengthSq(dTheta) > T(0):
        let q = normalize(quatFromRotationVector(dTheta) * w.arena.sims[i].rot)
        let d = w.arena.sims[i].invInertiaBody
        invI = inertiaWorldInv(diagonalInertia(d.x, d.y, d.z), toMat3(q))
      let g = tendonVec(r.wrenches[k].linear)
      let ga = tendonVec(r.wrenches[k].angular)
      r.response[k] = invI * ga
      r.linearResponse[k] = im
      inverseMass += im * dot(g, g) + dot(ga, r.response[k])
  r.inverseMass = inverseMass

  if r.def.drive == tdMuscle:
    let v0 = w.tdRate(r.wrenches)
    var zeroLength = r.def.branches.len > 0 and r.length == T(0)
    r.muscle = tdLib.linearizeMuscle(r.length, v0, r.def.muscleMaxForce, r.activation,
      r.def.optimalLength, r.def.tendonSlackLength, T(0.45), r.def.maxShorteningVel,
      r.def.eccentricRatio)
    if zeroLength:
      r.muscle = tdLib.MuscleLinearization[T]()
    if not tendonFinite(r.muscle.amplitude) or not tendonFinite(r.muscle.force) or
        not tendonFinite(r.muscle.slope):
      w.tdSetFault(ti, tdFault(nfNonFinite, ti, -1))
      return

  if not tendonFinite(inverseMass) or not tendonFinite(r.constraint) or
      not tendonFinite(r.activation) or not tendonFinite(r.winchWork):
    w.tdSetFault(ti, tdFault(nfNonFinite, ti, -1))
    return

  r.cacheValid = true
  r.prepared = true
  if inverseMass == T(0):
    for k in 0 .. 2: r.impulses[k] = T(0)

proc tdApply[T](w: var PhysicsWorld[T]; ti: int; impulse: T) =
  if impulse == T(0): return
  template r: untyped = w.tendonSystem.slots[ti]
  for k in 0 ..< r.wrenches.len:
    let i = int(r.wrenches[k].key)
    if w.arena.sims[i].kind == btDynamic and not w.arena.isSleeping(i):
      w.arena.states[i].linVel = w.arena.states[i].linVel -
        tendonVec(r.wrenches[k].linear) * (impulse * r.linearResponse[k])
      w.arena.states[i].angVel = w.arena.states[i].angVel - r.response[k] * impulse

proc tdChangeRow[T](w: var PhysicsWorld[T]; ti: int; row: int; value: T) =
  template r: untyped = w.tendonSystem.slots[ti]
  if not tendonFinite(value):
    w.tdSetFault(ti, tdFault(nfNonFinite, ti, -1))
    return
  let delta = value - r.impulses[row]
  if row == 2 and delta != T(0):
    let before = w.tdRate(r.wrenches)
    w.tdApply(ti, delta)
    let after = w.tdRate(r.wrenches)
    r.muscleWork += -delta * (before + after) / T(2)
  else:
    w.tdApply(ti, delta)
  r.impulses[row] = value

proc warmStartTendon[T](w: var PhysicsWorld[T]; ti: int) =
  template r: untyped = w.tendonSystem.slots[ti]
  if not r.alive or r.broken or r.skip or not r.prepared: return
  let h = w.tendonSystem.currentH
  if not w.cfg.enableWarmStarting:
    for k in 0 .. 2: r.impulses[k] = T(0)
    r.previousH = h
    r.hasPreviousH = true
    return
  if r.hasPreviousH and r.previousH > T(0) and h != r.previousH:
    let scale = h / r.previousH
    for k in 0 .. 2: r.impulses[k] *= scale
  r.previousH = h
  r.hasPreviousH = true
  if r.inverseMass == T(0):
    for k in 0 .. 2: r.impulses[k] = T(0)
    return
  let passive = r.impulses[0] + r.impulses[1]
  let muscle = r.impulses[2]
  let total = passive + muscle
  if muscle != T(0):
    let before = w.tdRate(r.wrenches)
    w.tdApply(ti, total)
    let passiveEnd = before - r.inverseMass * passive
    let after = w.tdRate(r.wrenches)
    r.muscleWork += -muscle * (passiveEnd + after) / T(2)
  else:
    w.tdApply(ti, total)

proc solveTendon[T](w: var PhysicsWorld[T]; ti: int; h: T; useBias: bool) =
  template r: untyped = w.tendonSystem.slots[ti]
  if not r.alive or r.broken or r.skip or not r.prepared: return
  if r.inverseMass == T(0):
    for k in 0 .. 2: r.impulses[k] = T(0)
    return

  if r.def.law in {tlElastic, tlBilateralElastic}:
    if r.def.stiffness != T(0) or r.def.damping != T(0) or r.impulses[0] != T(0):
      let v = w.tdRate(r.wrenches)
      let n = tdLib.elasticImpulse(r.constraint, r.def.stiffness, r.def.damping, v,
        r.inverseMass, r.impulses[0], h, r.def.law == tlBilateralElastic)
      w.tdChangeRow(ti, 0, n)
      if r.skip: return

  if tdHasHard(r.def):
    var bias = T(0)
    if useBias:
      bias = tdLib.hardBiased(r.length, r.oldLimit, r.newLimit, T(0.2), T(4), h)
    else:
      let ev = tdEvaluateCore(w, ti, true,
        cast[ptr seq[tdLib.Wrench[T]]](nil), cast[ptr seq[Vec3[T]]](nil), -1,
        cast[ptr seq[TendonWrapInfo[T]]](nil), cast[ptr seq[tdLib.WrapHistory[T]]](nil),
        cast[ptr seq[TendonHingeHistory[T]]](nil))
      if not ev.ok:
        w.tdSetFault(ti, ev.fault)
        return
      bias = tdLib.hardRelaxed(ev.length, r.oldLimit, r.newLimit, h)
    let v = w.tdRate(r.wrenches)
    let n = tdLib.hardImpulse(v, bias, r.inverseMass, r.impulses[1])
    w.tdChangeRow(ti, 1, n)
    if r.skip: return

  if r.def.drive == tdMuscle:
    let v = w.tdRate(r.wrenches)
    let n = tdLib.muscleImpulse(r.muscle, v, r.inverseMass, r.impulses[2], h)
    w.tdChangeRow(ti, 2, n)

proc accumulateTendon[T](w: var PhysicsWorld[T]; ti: int; h: T; substep: int) =
  template r: untyped = w.tendonSystem.slots[ti]
  if not r.alive or r.broken or r.skip or not r.prepared: return
  let total = r.impulses[0] + r.impulses[1] + r.impulses[2]
  if not tendonFinite(total) or not tendonFinite(total / h) or not tendonFinite(r.muscleWork):
    w.tdSetFault(ti, tdFault(nfNonFinite, ti, -1))
    return
  for k in 0 .. 2:
    r.reportedImpulses[k] = r.impulses[k]
    r.tensions[k] = r.impulses[k] / h
  r.frameImpulse += total
  if tdHasHard(r.def) and r.winchDelta != T(0):
    r.winchWork += -r.tensions[1] * r.winchDelta

  if r.def.breakForce > T(0) and abs(total) / h > r.def.breakForce:
    r.broken = true
    r.pendingBreak = true
    r.breakEvent = TendonBreakEvent[T](
      tendon: TendonHandle(index: uint32(ti), gen: r.gen),
      substep: substep, tension: total / h)
    for k in 0 .. 2: r.impulses[k] = T(0)
    # The world-wide intact count is derived at frame end: parallel islands
    # must not perform a shared read-modify-write here.
    w.tdWake(ti)

proc tdBeginFrame[T](w: var PhysicsWorld[T]; dt: T) =
  w.tendonSystem.events.setLen(0)
  w.tendonSystem.broken.setLen(0)
  w.tendonSystem.nonDynamic.setLen(0)
  w.tendonSystem.currentH = dt / T(max(1, w.cfg.substeps))
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    if not r.alive: continue
    r.skip = false
    r.prepared = false
    r.pendingBreak = false
    r.frameImpulse = T(0)

proc tdPrepareIslands[T](w: var PhysicsWorld[T]) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    if not w.tendonSystem.slots[ti].alive: continue
    if w.tdJointOrBodyDead(ti):
      w.tdRemoveIndex(ti)
      continue
    if w.tendonSystem.slots[ti].broken: continue
    if w.tdDriven(ti):
      let ds = w.tdDynamicState(ti)
      if ds.dynamic: w.tdWake(ti)

    var first = -1'i32
    for p in w.tendonSystem.slots[ti].participants:
      let i = w.arena.denseIndex(p)
      if i >= 0 and w.arena.sims[i].kind == btDynamic:
        if first < 0: first = i
        else: w.scratch.islandEdges.add((first, i))

  var changed = true
  while changed:
    changed = false
    for ti in 0 ..< w.tendonSystem.slots.len:
      template r: untyped = w.tendonSystem.slots[ti]
      if not r.alive or r.broken: continue
      var awake, asleep = false
      for p in r.participants:
        let i = int(w.arena.denseIndex(p))
        if i >= 0 and w.arena.sims[i].kind == btDynamic:
          if w.arena.isSleeping(i): asleep = true
          else: awake = true
      if awake and asleep:
        w.tdWake(ti)
        changed = true

proc tdAssignIslands[T](w: var PhysicsWorld[T]) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    r.island = -1
    if not r.alive or r.broken: continue
    let ds = w.tdDynamicState(ti)
    if ds.first >= 0:
      r.island = w.lastIslands.islandOf[ds.first]
      var count = 0
      for p in r.participants:
        if w.arena.isAlive(p): inc count
      if r.wrenches.len > 0: count = r.wrenches.len
      # Work weight is added after partitioning resets island work.
      discard count

proc tdPartition[T](w: var PhysicsWorld[T]) =
  let nIsl = w.lastIslands.islandCount
  if w.scratch.islandTendons.len < nIsl:
    w.scratch.islandTendons.setLen(nIsl)
  for isl in 0 ..< w.scratch.islandTendons.len:
    w.scratch.islandTendons[isl].setLen(0)
  w.tendonSystem.nonDynamic.setLen(0)
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    if not r.alive or r.broken: continue
    let ds = w.tdDynamicState(ti)
    if ds.first < 0:
      w.tendonSystem.nonDynamic.add(int32(ti))
    else:
      let isl = int(w.lastIslands.islandOf[ds.first])
      w.scratch.islandTendons[isl].add(int32(ti))
      var count = r.wrenches.len
      if count == 0: count = r.participants.len
      w.scratch.islandWork[isl] += int32(4 + count)

proc tdPrepareAll[T](w: var PhysicsWorld[T]; h: T) =
  w.tendonSystem.currentH = h
  for ti in 0 ..< w.tendonSystem.slots.len:
    w.prepareTendon(ti, h)

proc tdWarmAll[T](w: var PhysicsWorld[T]) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    w.warmStartTendon(ti)

proc tdSolveAll[T](w: var PhysicsWorld[T]; h: T; useBias: bool) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    w.solveTendon(ti, h, useBias)

proc tdAccumulateAll[T](w: var PhysicsWorld[T]; h: T; substep: int) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    w.accumulateTendon(ti, h, substep)

proc tdAdvanceNonDynamic[T](w: var PhysicsWorld[T]; substeps: int; h: T) =
  for k in 0 ..< w.tendonSystem.nonDynamic.len:
    let ti = int(w.tendonSystem.nonDynamic[k])
    for s in 0 ..< substeps:
      w.prepareTendon(ti, h)
      w.warmStartTendon(ti)
      w.accumulateTendon(ti, h, s)

proc tdFinishFrame[T](w: var PhysicsWorld[T]; dt: T) =
  var intact = 0
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    if not r.alive: continue
    if not r.broken: inc intact
    if r.pendingBreak:
      let event = r.breakEvent
      w.tendonSystem.events.add(event)
      var j = w.tendonSystem.events.len - 1
      while j > 0:
        let prev = w.tendonSystem.events[j - 1]
        if prev.substep > event.substep or
            (prev.substep == event.substep and prev.tendon.index > event.tendon.index):
          w.tendonSystem.events[j] = prev
          dec j
        else: break
      w.tendonSystem.events[j] = event
      r.pendingBreak = false
    let ds = w.tdDynamicState(ti)
    if not r.broken:
      r.sleeping = ds.dynamic and ds.asleep
    if not r.sleeping:
      r.meanTension = r.frameImpulse / dt
  w.tendonSystem.intactCount = intact
  for e in w.tendonSystem.events:
    w.tendonSystem.broken.add(e.tendon)


func tdIslandDriven[T](w: PhysicsWorld[T]; isl: int): bool =
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    if r.alive and not r.broken and int(r.island) == isl and w.tdDriven(ti):
      return true
  false

func tdCurrentFault[T](w: PhysicsWorld[T]): NumericalDiagnostic =
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    if r.alive and not r.fault.isOk:
      return r.fault

proc tdClearFaults[T](w: var PhysicsWorld[T]) =
  for ti in 0 ..< w.tendonSystem.slots.len:
    w.tendonSystem.slots[ti].fault = default(NumericalDiagnostic)

func tdInvalidGeometry[T](w: PhysicsWorld[T]): NumericalDiagnostic =
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    if r.alive and not r.broken:
      let ev = w.tdEval(ti, false)
      if not ev.ok: return ev.fault

proc tendonSystemView*[T: SomeFloat](w: PhysicsWorld[T]): lent TendonSystem[T] =
  ## Internal snapshot access.
  w.tendonSystem

proc restoreTendonSystem*[T: SomeFloat](w: var PhysicsWorld[T]; s: sink TendonSystem[T]) =
  let base = w.tendonSystem.baseEdgeCapacity
  let edges = w.tendonSystem.edgeCapacity
  w.tendonSystem = s
  w.tendonSystem.baseEdgeCapacity = base
  w.tendonSystem.edgeCapacity = edges
  for ti in 0 ..< w.tendonSystem.slots.len:
    w.tendonSystem.slots[ti].cacheValid = false
  w.reserveTendonScratch()

proc hashTendons[T](hs: var StateHasher; w: PhysicsWorld[T]) =
  const marker = "TEND"
  for ch in marker:
    hs.updateUint64(uint64(ord(ch)))
  template hb(x: bool) =
    hs.updateUint64(if x: 1'u64 else: 0'u64)
  template hh(x: BodyHandle) =
    hs.updateUint64(packBodyHandle(x))
  hs.updateUint64(uint64(w.tendonSystem.slots.len))
  for ti in 0 ..< w.tendonSystem.slots.len:
    template r: untyped = w.tendonSystem.slots[ti]
    hb(r.alive)
    hs.updateUint64(uint64(r.gen))
    if not r.alive: continue
    template d: untyped = r.def
    hs.updateUint64(uint64(d.branches.len))
    for b in d.branches:
      hs.update(b.weight)
      hs.updateUint64(uint64(b.elements.len))
      for e in b.elements:
        hs.updateUint64(uint64(ord(e.kind)))
        if e.kind == teSite:
          hb(e.site.fixedToWorld); hh(e.site.body); hs.update(e.site.local)
        else:
          hb(e.obstacleFixed); hh(e.body); hs.update(e.localCenter)
          hs.update(e.radius)
          if e.kind == teCylinder: hs.update(e.localAxis)
          hb(e.hasSide)
          if e.hasSide:
            hb(e.side.fixedToWorld); hh(e.side.body); hs.update(e.side.local)
    hs.updateUint64(uint64(d.jointTerms.len))
    for j in d.jointTerms:
      hs.updateUint64((uint64(j.joint.index) shl 32) or uint64(j.joint.gen))
      hs.update(j.coef)
    hs.update(d.offset)
    hs.updateUint64(uint64(ord(d.law)))
    hs.update(d.restLength); hs.update(d.stiffness); hs.update(d.damping)
    hb(d.enableHardLimit); hs.update(d.maxLength)
    hs.updateUint64(uint64(ord(d.drive)))
    hs.update(d.winchMaxForce); hs.update(d.winchMaxRate)
    hs.update(d.minRestLength); hs.update(d.maxRestLength)
    hs.update(d.muscleMaxForce); hs.update(d.optimalLength)
    hs.update(d.tendonSlackLength); hs.update(d.maxShorteningVel)
    hs.update(d.eccentricRatio); hs.update(d.activationTime)
    hs.update(d.deactivationTime); hs.update(d.initialActivation)
    hs.update(d.breakForce)
    for jh in r.hinges:
      hs.update(jh.previous); hs.update(jh.unwrapped)
    for wr in r.wraps:
      hb(wr.wrapped); hb(wr.opposite); hs.update(tendonVec(wr.midpoint))
    for k in 0 .. 2:
      hs.update(r.impulses[k])
      hs.update(r.reportedImpulses[k])
      hs.update(r.tensions[k])
    hs.update(r.previousH); hb(r.hasPreviousH)
    hs.updateUint64(uint64(ord(r.winchMode)))
    hs.update(r.winchRate); hs.update(r.winchTarget); hb(r.winchStalled)
    hs.update(r.activation); hs.update(r.excitation)
    hb(r.broken)
    hs.update(r.winchWork); hs.update(r.muscleWork)
    hs.update(r.meanTension)
    hs.updateUint64(uint64(r.routeSwitches))
    hb(r.sleeping)
  hs.updateUint64(uint64(w.tendonSystem.events.len))
  for e in w.tendonSystem.events:
    hs.updateUint64(uint64(e.tendon.index)); hs.updateUint64(uint64(e.tendon.gen))
    hs.updateUint64(cast[uint64](int64(e.substep)))
    hs.update(e.tension)
