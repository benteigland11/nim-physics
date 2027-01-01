## World procedures for hydraulic cylinders (Slice 86). Included from world.nim.
## Each cylinder is one soft axial row between a barrel body (or the world) and a rod body,
## solved in the TGS substep loop after tendons (serial, team and island-parallel paths).

func hasActiveHydraulics[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} = w.hydraulics.liveCount > 0

func hyIndex[T](w: PhysicsWorld[T]; h: HydraulicHandle): int =
  let i = int(h.index)
  if i < w.hydraulics.slots.len and w.hydraulics.slots[i].alive and w.hydraulics.slots[i].gen == h.gen: i
  else: -1

func isHydraulicAlive*[T: SomeFloat](w: PhysicsWorld[T]; h: HydraulicHandle): bool = w.hyIndex(h) >= 0
func hydraulicCount*[T: SomeFloat](w: PhysicsWorld[T]): int = w.hydraulics.liveCount

func hyPoint[T](w: PhysicsWorld[T]; idx: int32; local: Vec3[T]): tuple[p, r: Vec3[T]] {.inline.} =
  if idx < 0: return (local, zeroVec3[T]())
  let xf = w.bodySubstepTransform(int(idx))
  let r = rotate(xf.rotation, local)
  (xf.translation + r, r)

func hyDyn[T](w: PhysicsWorld[T]; idx: int32): bool {.inline.} =
  idx >= 0 and w.arena.sims[idx].kind == btDynamic and not w.arena.isSleeping(int(idx))

func hyPointVel[T](w: PhysicsWorld[T]; idx: int32; r: Vec3[T]): Vec3[T] {.inline.} =
  if idx < 0: zeroVec3[T]()
  else: w.arena.states[idx].linVel + cross(w.arena.states[idx].angVel, r)

func hyRate[T](w: PhysicsWorld[T]; ri: int): T {.inline.} =
  let r = w.hydraulics.slots[ri].addr
  dot(r.n, w.hyPointVel(r.ib, r.rB) - w.hyPointVel(r.ia, r.rA))

func hyExtAcc[T](w: PhysicsWorld[T]; idx: int32; r: Vec3[T]): Vec3[T] {.inline.} =
  ## Point acceleration from gravity, applied force and torque (already integrated this substep).
  if idx < 0 or w.arena.sims[idx].kind != btDynamic or w.arena.isSleeping(int(idx)): return zeroVec3[T]()
  let s = w.arena.sims[idx].addr
  result = w.cfg.gravity * s.gravityScale + s.force * w.arena.states[idx].invMass
  if lengthSq(s.torque) > T(0):
    result = result + cross(s.invInertiaWorld * s.torque, r)

proc hyApply[T](w: var PhysicsWorld[T]; ri: int; imp: T) {.inline.} =
  template r: untyped = w.hydraulics.slots[ri]
  if w.hyDyn(r.ib):
    let i = int(r.ib)
    w.arena.states[i].linVel = w.arena.states[i].linVel + r.n * (imp * w.arena.states[i].invMass)
    w.arena.states[i].angVel = w.arena.states[i].angVel + r.wB * imp
  if w.hyDyn(r.ia):
    let i = int(r.ia)
    w.arena.states[i].linVel = w.arena.states[i].linVel - r.n * (imp * w.arena.states[i].invMass)
    w.arena.states[i].angVel = w.arena.states[i].angVel - r.wA * imp

proc hyResolve[T](w: PhysicsWorld[T]; ri: int): bool =
  ## Refresh dense indices; false when a mount body no longer exists.
  template r: untyped = w.hydraulics.slots[ri]
  let ib = w.arena.denseIndex(r.def.bodyB)
  if ib < 0: return false
  var ia = -1'i32
  if r.def.bodyA != InvalidBodyHandle:
    ia = w.arena.denseIndex(r.def.bodyA)
    if ia < 0: return false
  let p = unsafeAddr w.hydraulics.slots[ri]
  cast[ptr HydraulicRecord[T]](p).ia = ia
  cast[ptr HydraulicRecord[T]](p).ib = ib
  true

proc hyWake[T](w: var PhysicsWorld[T]; ri: int) =
  template r: untyped = w.hydraulics.slots[ri]
  for idx in [r.ia, r.ib]:
    if idx >= 0 and w.arena.sims[idx].kind == btDynamic and w.arena.isSleeping(int(idx)):
      w.wakeIslandOf(int(idx))

proc hyGeometry[T](w: PhysicsWorld[T]; r: HydraulicRecord[T]): tuple[x, volA, volB: T; n, rA, rB: Vec3[T]; ok: bool] =
  let a = w.hyPoint(r.ia, r.def.anchorA)
  let b = w.hyPoint(r.ib, r.def.anchorB)
  let d = b.p - a.p
  let L = length(d)
  if not (L > T(1e-9)) or classify(L) == fcInf:
    return (T(0), T(0), T(0), zeroVec3[T](), a.r, b.r, false)
  let x = L - r.def.closedLength
  let xc = min(max(x, T(0)), r.def.stroke)
  (x, r.def.boreArea * xc + r.def.deadVolumeA, r.def.rodSideArea * (r.def.stroke - xc) + r.def.deadVolumeB,
   d / L, a.r, b.r, true)

proc addHydraulicCylinder*[T: SomeFloat](w: var PhysicsWorld[T]; def: HydraulicCylinderDef[T];
                                        valve: ValveDef[T]; supply: HydraulicSupply[T]): HydraulicHandle =
  ## Adds a valve-driven double-acting cylinder. Raises HydraulicError on invalid input.
  validateHydraulic(def, valve, supply)
  if w.arena.denseIndex(def.bodyB) < 0:
    raise newException(HydraulicError, "bodyB must be a live body")
  if def.bodyA != InvalidBodyHandle:
    if w.arena.denseIndex(def.bodyA) < 0:
      raise newException(HydraulicError, "bodyA must be a live body or InvalidBodyHandle (world)")
    if def.bodyA == def.bodyB:
      raise newException(HydraulicError, "bodyA and bodyB must differ")
  var rec = HydraulicRecord[T](alive: true, def: def, valve: valve, supply: supply, island: -1)
  if def.initialPressureA == T(0) and def.initialPressureB == T(0):
    rec.pA = supply.tankPressure
    rec.pB = supply.tankPressure
  else:
    rec.pA = def.initialPressureA
    rec.pB = def.initialPressureB
  var idx: int
  if w.hydraulics.free.len > 0:
    idx = int(w.hydraulics.free.pop())
    rec.gen = w.hydraulics.slots[idx].gen + 1
    w.hydraulics.slots[idx] = rec
  else:
    idx = w.hydraulics.slots.len
    rec.gen = 1
    w.hydraulics.slots.add rec
  inc w.hydraulics.liveCount
  discard w.hyResolve(idx)
  let g = w.hyGeometry(w.hydraulics.slots[idx])
  w.hydraulics.slots[idx].x = g.x
  w.hydraulics.slots[idx].volA = g.volA
  w.hydraulics.slots[idx].volB = g.volB
  w.hydraulics.slots[idx].ledger.fluidStorage = fp.storageEnergy(g.volA, rec.pA, def.bulkModulus) +
    fp.storageEnergy(g.volB, rec.pB, def.bulkModulus)
  w.hyWake(idx)
  HydraulicHandle(index: uint32(idx), gen: w.hydraulics.slots[idx].gen)

proc hyRemoveIndex[T](w: var PhysicsWorld[T]; ri: int) =
  w.hydraulics.slots[ri].alive = false
  w.hydraulics.slots[ri].prepared = false
  w.hydraulics.free.add uint32(ri)
  dec w.hydraulics.liveCount

proc removeHydraulicCylinder*[T: SomeFloat](w: var PhysicsWorld[T]; h: HydraulicHandle): bool =
  let ri = w.hyIndex(h)
  if ri < 0: return false
  if w.hyResolve(ri): w.hyWake(ri)
  w.hyRemoveIndex(ri)
  true

proc setValveCommand*[T: SomeFloat](w: var PhysicsWorld[T]; h: HydraulicHandle; command: T): bool =
  ## Spool command in [-1, 1] (+ extends). Values outside are clamped; non-finite raises.
  let ri = w.hyIndex(h)
  if ri < 0: return false
  if classify(command) in {fcNan, fcInf}:
    raise newException(HydraulicError, "valve command must be finite")
  let u = min(max(command, T(-1)), T(1))
  if u != w.hydraulics.slots[ri].command:
    w.hydraulics.slots[ri].command = u
    if w.hyResolve(ri): w.hyWake(ri)
  true

func hydraulicState*[T: SomeFloat](w: PhysicsWorld[T]; h: HydraulicHandle): HydraulicState[T] =
  let ri = w.hyIndex(h)
  if ri < 0: raise newException(HydraulicError, "dead hydraulic handle")
  let r = w.hydraulics.slots[ri]
  HydraulicState[T](pressureA: r.pA, pressureB: r.pB, extension: r.x, extensionRate: r.rate,
    force: r.force, command: r.command, cavitatingA: r.cavA, cavitatingB: r.cavB, endStop: r.endStop, endStopEvents: r.endStopEvents)

func hydraulicLedger*[T: SomeFloat](w: PhysicsWorld[T]; h: HydraulicHandle): HydraulicLedger[T] =
  let ri = w.hyIndex(h)
  if ri < 0: raise newException(HydraulicError, "dead hydraulic handle")
  w.hydraulics.slots[ri].ledger

func hydraulicDef*[T: SomeFloat](w: PhysicsWorld[T]; h: HydraulicHandle): HydraulicCylinderDef[T] =
  let ri = w.hyIndex(h)
  if ri < 0: raise newException(HydraulicError, "dead hydraulic handle")
  w.hydraulics.slots[ri].def

func finHy[T](x: T): bool {.inline.} = classify(x) notin {fcNan, fcInf}

func hyReliefLinear[T: SomeFloat](s: HydraulicSupply[T]; v: ValveDef[T]; p, at, theta: T): tuple[q, g: T] =
  ## Tangent of the relief outflow at pressure `at`, rewritten as q + theta*g*(pNew - p).
  let area = fp.reliefArea(at, s.reliefCrack, s.reliefFull, s.reliefArea)
  if area <= T(0):
    return (T(0), T(0))
  let unit = fp.orificeFlow(v.dischargeCoeff, T(1), s.fluidDensity, at - s.tankPressure, v.transitionPressure)
  let dUnit = fp.orificeConductance(v.dischargeCoeff, T(1), s.fluidDensity, at - s.tankPressure, v.transitionPressure)
  var dArea = T(0)
  if at < s.reliefFull:
    dArea = s.reliefArea / (s.reliefFull - s.reliefCrack)
  let slope = max(T(0), dArea * unit + area * dUnit)
  ((area * unit + slope * (p - at)), slope / theta)

func hyCavCoeff[T: SomeFloat](p, floorP, pFree, theta: T): fp.ChamberCoeff[T] =
  ## A chamber that reaches the vapour floor during the step is pressurized for only
  ## alpha of it. With a linear pressure path the time average is floor + alpha*(p-floor)/2.
  ## Return an effective end pressure whose theta-weighted force equals that average.
  if p <= floorP or pFree >= floorP:
    return fp.fixedCoeff(p, floorP)
  let alpha = clamp((p - floorP) / (p - pFree), T(0), T(1))
  let pAvg = floorP + T(0.5) * alpha * (p - floorP)
  let pEff = (pAvg - (T(1) - theta) * p) / theta
  fp.fixedCoeff(p, min(pEff, floorP))

proc prepareHydraulic[T](w: var PhysicsWorld[T]; ri: int; h: T) =
  template r: untyped = w.hydraulics.slots[ri]
  r.prepared = false
  if not r.alive: return
  if not w.hyDyn(r.ia) and not w.hyDyn(r.ib): return
  let g = w.hyGeometry(r)
  if not g.ok: return
  r.n = g.n; r.rA = g.rA; r.rB = g.rB; r.x = g.x; r.volA = g.volA; r.volB = g.volB
  r.kInv = T(0)
  r.wA = zeroVec3[T](); r.wB = zeroVec3[T]()
  if w.hyDyn(r.ib):
    let i = int(r.ib)
    let rn = cross(r.rB, r.n)
    r.wB = w.arena.sims[i].invInertiaWorld * rn
    r.kInv += w.arena.states[i].invMass + dot(rn, r.wB)
  if w.hyDyn(r.ia):
    let i = int(r.ia)
    let rn = cross(r.rA, r.n)
    r.wA = w.arena.sims[i].invInertiaWorld * rn
    r.kInv += w.arena.states[i].invMass + dot(rn, r.wA)
  # theta-row start velocity: undo this substep's external kick (integrateBodyForces ran first),
  # so the external impulse is part of the step's momentum balance as in the implicit row (Note 345)
  r.vOld = w.hyRate(ri) - h * dot(r.n, w.hyExtAcc(r.ib, r.rB) - w.hyExtAcc(r.ia, r.rA))
  let s = r.supply
  var va = fp.valve43Areas(r.command, r.valve.maxArea, r.valve.overlap, r.valve.leakArea)
  if r.valve.openCenter:
    let ext = T(0.5) * (T(1) + r.command) * r.valve.maxArea + r.valve.leakArea
    let ret = T(0.5) * (T(1) - r.command) * r.valve.maxArea + r.valve.leakArea
    va = fp.ValveAreas[T](pa: ext, at: ret, pb: ret, bt: ext)
  let baseValve = va
  let th = r.def.theta
  let floorP = s.cavitationPressure
  var reliefPA = r.pA
  var reliefPB = r.pB
  let passes = if s.reliefArea > T(0): 8 else: 6
  let currentRate = w.hyRate(ri)
  var fixA = false
  var fixB = false
  var nonlinear = false
  var prevVb = currentRate
  var predVA = r.pA
  var predVB = r.pB
  for pass in 0 ..< passes:
    r.flows = fp.chamberFlows(r.pA, r.pB, baseValve, s.supplyPressure, s.tankPressure,
                              r.valve.dischargeCoeff, s.fluidDensity, r.valve.transitionPressure)
    r.reliefQA = T(0); r.reliefGA = T(0); r.reliefQB = T(0); r.reliefGB = T(0)
    if nonlinear:
      # Newton linearization of the orifice law at the predicted theta-weighted pressure,
      # rewritten in the form q + theta*g*(pNew - p) used by the chamber row and ledger.
      let atA = r.pA + th * (predVA - r.pA)
      let atB = r.pB + th * (predVB - r.pB)
      let f = fp.chamberFlows(atA, atB, baseValve, s.supplyPressure, s.tankPressure,
                              r.valve.dischargeCoeff, s.fluidDensity, r.valve.transitionPressure)
      r.flows = f
      r.flows.qPA = f.qPA + th * f.gPA * (predVA - r.pA)
      r.flows.qAT = f.qAT - th * f.gAT * (predVA - r.pA)
      r.flows.qPB = f.qPB + th * f.gPB * (predVB - r.pB)
      r.flows.qBT = f.qBT - th * f.gBT * (predVB - r.pB)
      r.flows.qA = r.flows.qPA - r.flows.qAT
      r.flows.qB = r.flows.qPB - r.flows.qBT
    if s.reliefArea > T(0):
      # Linearize the relief valve about the predicted pressure, so it opens in the
      # same substep in which a load drives the chamber past its cracking pressure.
      let la = hyReliefLinear(s, r.valve, r.pA, reliefPA, th)
      let lb = hyReliefLinear(s, r.valve, r.pB, reliefPB, th)
      r.reliefQA = la.q; r.reliefGA = la.g
      r.reliefQB = lb.q; r.reliefGB = lb.g
      r.flows.qAT += la.q; r.flows.gAT += la.g
      r.flows.qBT += lb.q; r.flows.gBT += lb.g
      r.flows.qA -= la.q; r.flows.gA -= la.g
      r.flows.qB -= lb.q; r.flows.gB -= lb.g
    if r.plantedFault == 2'u8:
      # S86-4 negative control: 1% extra supply flow into chamber A, omitted from the booked flows.
      r.flows.qA += T(0.01) * r.flows.qPA
      r.flows.gA -= T(0.01) * r.flows.gPA
    let freeA = fp.chamberCoeff(th, h, r.def.bulkModulus, r.volA, r.flows.qA, r.flows.gA, r.def.boreArea, T(1))
    let freeB = fp.chamberCoeff(th, h, r.def.bulkModulus, r.volB, r.flows.qB, r.flows.gB, r.def.rodSideArea, T(-1))
    if pass == 0:
      fixA = r.pA + freeA.e + freeA.k * r.vOld < floorP
      fixB = r.pB + freeB.e + freeB.k * r.vOld < floorP
    var ca = freeA
    var cb = freeB
    if fixA:
      ca = if pass == 0: fp.fixedCoeff(r.pA, floorP)
           else: hyCavCoeff(r.pA, floorP, r.pA + freeA.e + freeA.k * prevVb, th)
    if fixB:
      cb = if pass == 0: fp.fixedCoeff(r.pB, floorP)
           else: hyCavCoeff(r.pB, floorP, r.pB + freeB.e + freeB.k * prevVb, th)
    r.cavA = fixA
    r.cavB = fixB
    r.row = fp.actuatorRow(th, h, r.pA, r.pB, r.def.boreArea, r.def.rodSideArea, r.def.viscousFriction, r.vOld, ca, cb)
    if pass + 1 >= passes: break
    let den = T(1) + h * r.row.c * r.kInv
    if not finHy(den) or den <= T(0): break
    var vp = (currentRate + h * r.row.f0 * r.kInv) / den
    vp = min(max(vp, -r.x / h), (r.def.stroke - r.x) / h)
    let vb = fp.vBar(th, vp, r.vOld)
    let pp = fp.pressuresAt(r.row, r.pA, r.pB, vb)
    if not finHy(pp.pA) or not finHy(pp.pB): break
    let na = max(pp.pA, floorP)
    let nb = max(pp.pB, floorP)
    let ua = r.pA + freeA.e + freeA.k * vb
    let ub = r.pB + freeB.e + freeB.k * vb
    let nextA = ua < floorP
    let nextB = ub < floorP
    let change = max(abs(na - predVA), abs(nb - predVB))
    let reliefDone = s.reliefArea <= T(0) or
      (pass == 0 and na <= s.reliefCrack and nb <= s.reliefCrack and r.pA <= s.reliefCrack and r.pB <= s.reliefCrack) or
      (pass > 0 and max(abs(na - reliefPA), abs(nb - reliefPB)) < T(1))
    if pass > 0 and nextA == fixA and nextB == fixB and change < T(1) and reliefDone:
      break
    if s.reliefArea > T(0):
      if pass == 0:
        reliefPA = na; reliefPB = nb
      else:
        reliefPA = T(0.5) * (reliefPA + na)
        reliefPB = T(0.5) * (reliefPB + nb)
    predVA = na
    predVB = nb
    prevVb = vb
    # Relief keeps its own linearization; ordinary valves use Newton iterations.
    nonlinear = s.reliefArea <= T(0)
    if pass < 3:
      fixA = nextA
      fixB = nextB
  r.impulse = T(0)
  r.limitImpulse = T(0)
  r.prepared = true

proc solveHydraulic[T](w: var PhysicsWorld[T]; ri: int; h: T; useBias = true) =
  template r: untyped = w.hydraulics.slots[ri]
  if not r.prepared or r.kInv == T(0): return
  let v = w.hyRate(ri)
  var vMax = (r.def.stroke - r.x) / h
  var vMin = -r.x / h
  if not useBias and (r.limitImpulse != T(0) or r.x < T(0) or r.x > r.def.stroke):
    let g = w.hyGeometry(r)
    if g.ok:
      # Relaxation removes the corrective velocity used to recover penetration.
      if r.limitImpulse < T(0) or g.x >= r.def.stroke:
        vMax = T(0)
      if r.limitImpulse > T(0) or g.x <= T(0):
        vMin = T(0)
  let dl = (h * (r.row.f0 - r.row.c * v) - r.impulse) / (T(1) + h * r.row.c * r.kInv)
  if classify(dl) in {fcNan, fcInf}: return
  if r.limitImpulse == T(0):
    let vn = v + r.kInv * dl
    if vn <= vMax and vn >= vMin:
      w.hyApply(ri, dl)
      r.impulse += dl
      return

  # Solve the hydraulic row and the two speculative end stops together (same axis).
  let vFree = v - r.kInv * (r.impulse + r.limitImpulse)
  let vu = (vFree + h * r.kInv * r.row.f0) / (T(1) + h * r.row.c * r.kInv)
  let vf = min(max(vu, vMin), vMax)
  let newImpulse = h * (r.row.f0 - r.row.c * vf)
  let newLimit =
    if vu > vMax or vu < vMin: (vf - vFree) / r.kInv - newImpulse
    else: T(0)
  if not finHy(newImpulse) or not finHy(newLimit): return
  w.hyApply(ri, newImpulse - r.impulse)
  r.impulse = newImpulse
  let dLimit = newLimit - r.limitImpulse
  if dLimit != T(0):
    w.hyApply(ri, dLimit)
  r.limitImpulse = newLimit

func hyFloorMismatch[T](th, h, beta, vol, volNew, oldP, newP, qP, qT, gP, gT, signedArea, vb: T): T {.inline.} =
  let dp = newP - oldP
  let pm = T(0.5) * (oldP + newP)
  let qPl = qP - th * gP * dp
  let qTl = qT + th * gT * dp
  let storage = fp.storageEnergy(volNew, newP, beta) - fp.storageEnergy(vol, oldP, beta)
  h * pm * (qPl - qTl) - h * pm * signedArea * vb +
    (volNew - vol) * newP * newP / (T(2) * beta) - storage

proc accumulateHydraulic[T](w: var PhysicsWorld[T]; ri: int; h: T) =
  template r: untyped = w.hydraulics.slots[ri]
  if not r.prepared: return
  let vNew = w.hyRate(ri)
  let th = r.def.theta
  let vb = fp.vBar(th, vNew, r.vOld)
  when defined(hydraulicPlantedMode2):
    # S86-7(b) negative control only: recover pressures from v+ (forbidden mode 2).
    let p = fp.pressuresAt(r.row, r.pA, r.pB, vNew)
  else:
    var p = fp.pressuresAt(r.row, r.pA, r.pB, vb)
  if r.plantedFault == 1'u8:
    # S86-7(b) negative control: recover pressures from v+ (forbidden mode 2).
    p = fp.pressuresAt(r.row, r.pA, r.pB, vNew)
  let floorP = r.supply.cavitationPressure
  let pAn = if r.row.a.fixed: floorP else: max(p.pA, floorP)
  let pBn = if r.row.b.fixed: floorP else: max(p.pB, floorP)
  if classify(pAn) in {fcNan, fcInf} or classify(pBn) in {fcNan, fcInf}: return
  let g = w.hyGeometry(r)
  let (xn, volAn, volBn) = if g.ok: (g.x, g.volA, g.volB) else: (r.x, r.volA, r.volB)
  let s = r.supply
  var se = fp.stepEnergy(th, h, r.def.bulkModulus, r.flows, r.pA, r.pB, pAn, pBn, r.volA, r.volB, volAn, volBn,
                         r.def.boreArea, r.def.rodSideArea, s.supplyPressure, s.tankPressure, vb)
  # Only cavitation is a floor loss. Any other continuity mismatch must remain visible
  # as a ledger residual instead of being absorbed by floorLoss.
  if not r.row.a.fixed and p.pA >= floorP:
    se.floorLoss -= hyFloorMismatch(th, h, r.def.bulkModulus, r.volA, volAn, r.pA, pAn,
      r.flows.qPA, r.flows.qAT, r.flows.gPA, r.flows.gAT, r.def.boreArea, vb)
  if not r.row.b.fixed and p.pB >= floorP:
    se.floorLoss -= hyFloorMismatch(th, h, r.def.bulkModulus, r.volB, volBn, r.pB, pBn,
      r.flows.qPB, r.flows.qBT, r.flows.gPB, r.flows.gBT, -r.def.rodSideArea, vb)
  # Book the transition into cavitation at the same average pressure that drove the impulse.
  template adjustCav(fixed: bool; effective, oldP, newP, qP, qT, gP, gT, signedArea: T) =
    if fixed:
      let avg = (T(1) - th) * oldP + th * effective
      let delta = avg - T(0.5) * (oldP + newP)
      if delta != T(0):
        let net = (qP - th * gP * (newP - oldP)) - (qT + th * gT * (newP - oldP))
        se.throttle -= h * delta * net
        se.rodWork += h * delta * signedArea * vb
        se.floorLoss += h * delta * (net - signedArea * vb)
  adjustCav(r.row.a.fixed, p.pA, r.pA, pAn, r.flows.qPA, r.flows.qAT, r.flows.gPA, r.flows.gAT, r.def.boreArea)
  adjustCav(r.row.b.fixed, p.pB, r.pB, pBn, r.flows.qPB, r.flows.qBT, r.flows.gPB, r.flows.gBT, -r.def.rodSideArea)
  r.ledger.pumpWork += se.supply
  r.ledger.throttleLoss += se.throttle
  r.ledger.compression += se.compression
  r.ledger.floorLoss += se.floorLoss
  r.ledger.mechanicalWork += se.rodWork
  r.ledger.sealLoss += h * r.def.viscousFriction * vb * vb
  # Work over the whole substep, using the mean of its start and end axial velocities.
  # This is independent of intermediate solver iterations.
  let meanV = T(0.5) * (r.vOld + vNew)
  r.ledger.endStopWork -= r.limitImpulse * meanV
  let coupling = r.impulse * meanV - (se.rodWork - h * r.def.viscousFriction * vb * vb)
  if coupling < T(0): r.ledger.numericalLoss -= coupling
  else: r.ledger.numericalGain += coupling
  r.ledger.fluidStorage = fp.storageEnergy(volAn, pAn, r.def.bulkModulus) + fp.storageEnergy(volBn, pBn, r.def.bulkModulus)
  if s.reliefArea > T(0):
    let cd = r.valve.dischargeCoeff
    let pl = r.valve.transitionPressure
    r.ledger.reliefFlowVolume += h * (
      r.reliefQA + th * r.reliefGA * (pAn - r.pA) +
      r.reliefQB + th * r.reliefGB * (pBn - r.pB))
  r.cavA = p.pA < floorP or r.row.a.fixed
  r.cavB = p.pB < floorP or r.row.b.fixed
  r.pA = pAn
  r.pB = pBn
  r.x = xn
  r.volA = volAn
  r.volB = volBn
  r.rate = vNew
  r.force = r.impulse / h
  let side = if r.limitImpulse < T(0): 1'i32 elif r.limitImpulse > T(0): -1'i32 else: 0'i32
  if side != 0 and side != r.endStop: inc r.endStopEvents
  r.endStop = side

proc hyPrepareIslands[T](w: var PhysicsWorld[T]) =
  for ri in 0 ..< w.hydraulics.slots.len:
    if not w.hydraulics.slots[ri].alive: continue
    if not w.hyResolve(ri):
      w.hyRemoveIndex(ri)
      continue
    let ia = w.hydraulics.slots[ri].ia
    let ib = w.hydraulics.slots[ri].ib
    let dynA = ia >= 0 and w.arena.sims[ia].kind == btDynamic
    let dynB = w.arena.sims[ib].kind == btDynamic
    # a commanded valve keeps its bodies awake
    if w.hydraulics.slots[ri].command != T(0) or (dynA and dynB and w.arena.isSleeping(int(ia)) != w.arena.isSleeping(int(ib))):
      w.hyWake(ri)
    if dynA and dynB:
      w.scratch.islandEdges.add((ia, ib))

proc hyPartition[T](w: var PhysicsWorld[T]) =
  let nIsl = w.lastIslands.islandCount
  if w.hydraulics.islandLists.len < nIsl: w.hydraulics.islandLists.setLen(nIsl)
  for isl in 0 ..< w.hydraulics.islandLists.len: w.hydraulics.islandLists[isl].setLen(0)
  w.hydraulics.nonDynamic.setLen(0)
  for ri in 0 ..< w.hydraulics.slots.len:
    template r: untyped = w.hydraulics.slots[ri]
    if not r.alive: continue
    let first = if r.ib >= 0 and w.arena.sims[r.ib].kind == btDynamic: r.ib
                elif r.ia >= 0 and w.arena.sims[r.ia].kind == btDynamic: r.ia
                else: -1'i32
    if first < 0:
      w.hydraulics.nonDynamic.add int32(ri)
    else:
      let isl = int(w.lastIslands.islandOf[first])
      r.island = int32(isl)
      w.hydraulics.islandLists[isl].add int32(ri)
      w.scratch.islandWork[isl] += 6

proc hyPrepareAll[T](w: var PhysicsWorld[T]; h: T) =
  for ri in 0 ..< w.hydraulics.slots.len: w.prepareHydraulic(ri, h)

proc hySolveAll[T](w: var PhysicsWorld[T]; h: T; useBias = true) =
  for ri in 0 ..< w.hydraulics.slots.len: w.solveHydraulic(ri, h, useBias)

proc hyAccumulateAll[T](w: var PhysicsWorld[T]; h: T) =
  for ri in 0 ..< w.hydraulics.slots.len: w.accumulateHydraulic(ri, h)

proc hydraulicSystemView*[T: SomeFloat](w: PhysicsWorld[T]): lent HydraulicSystem[T] =
  ## Internal snapshot access.
  w.hydraulics

proc restoreHydraulicSystem*[T: SomeFloat](w: var PhysicsWorld[T]; s: sink HydraulicSystem[T]) =
  w.hydraulics = s

proc hashHydraulicValue[A](hs: var StateHasher; a: A) =
  when A is SomeFloat:
    hs.update(a)
  elif A is bool:
    hs.updateUint64(if a: 1'u64 else: 0'u64)
  elif A is SomeInteger:
    hs.updateUint64(cast[uint64](int64(a)))
  elif A is object:
    for name, value in a.fieldPairs:
      hashHydraulicValue(hs, value)
  else:
    {.error: "unsupported hydraulic hash field".}

proc hashHydraulics[T](hs: var StateHasher; w: PhysicsWorld[T]) =
  hs.updateUint64(uint64(w.hydraulics.slots.len))
  hs.updateUint64(uint64(w.hydraulics.liveCount))
  for r in w.hydraulics.slots:
    for name, value in r.fieldPairs:
      when name != "island": # island is a parallel partition cache, rebuilt every frame
        hashHydraulicValue(hs, value)
  for f in w.hydraulics.free:
    hs.updateUint64(uint64(f))

proc plantHydraulicFault*[T: SomeFloat](w: var PhysicsWorld[T]; h: HydraulicHandle; fault: uint8) =
  ## For negative-control tests only. 0 restores normal operation.
  let ri = w.hyIndex(h)
  if ri < 0 or fault > 2'u8: raise newException(HydraulicError, "invalid hydraulic fault control")
  w.hydraulics.slots[ri].plantedFault = fault
