## Slice 72 (vault Note 287) — included by world.nim. Variable-mass rigid bodies:
## compound dynamic bodies with liquid tanks (optional Dodge/Bauer first-mode slosh bob) and
## gimbaled engines. Runs every substep inside stepPreSolveFieldsSubstep (after marine,
## before Eulerian buoyancy). Worlds without a component never enter this file's code.

func vmIndex[T](w: PhysicsWorld[T]; h: VariableMassHandle): int {.inline.} =
  let i = int(int32(h))
  if i < 0 or i >= w.variableMassSystem.vehicles.len or not w.variableMassSystem.vehicles[i].alive: -1
  else: i

func vmBodyIndex[T](w: PhysicsWorld[T]; vi: int): int {.inline.} =
  let b = w.variableMassSystem.vehicles[vi].body
  if not w.arena.isAlive(b): -1 else: int(w.arena.denseIndex(b))

func vmFinite[T](x: T): bool {.inline.} = x == x and x - x == T(0)
func vmFiniteV[T](v: Vec3[T]): bool {.inline.} = vmFinite(v.x) and vmFinite(v.y) and vmFinite(v.z)

func vmBoundaryPose[T](w: PhysicsWorld[T]; idx: int): tuple[pos: Vec3[T], rot: Quat[T]] {.inline.} =
  ## Pose between steps (deltaPos is committed into sims.pos at the end of a step and only
  ## cleared at the start of the next one, so emLivePose is for use inside substeps only).
  (pos: w.arena.sims[idx].pos, rot: w.arena.sims[idx].rot)

func vmHFromSpin[T](rot: Quat[T]; inertia, om: Vec3[T]): Vec3[T] {.inline.} =
  let ob = rotate(conj(rot), om)
  rotate(rot, vec3(ob.x * inertia.x, ob.y * inertia.y, ob.z * inertia.z))

func vmSpinFromH[T](rot: Quat[T]; inertia, hW: Vec3[T]): Vec3[T] {.inline.} =
  let hb = rotate(conj(rot), hW)
  rotate(rot, vec3(hb.x / inertia.x, hb.y / inertia.y, hb.z / inertia.z))

proc vmUpdateMode[T](t: var VmTank[T]) =
  ## First-mode parameters for the current depth (Dodge Table 3.2); bob mass m1 = prop * ratio.
  if t.desc.slosh and t.prop > T(0) and vmLiquidHeight(t.desc, t.prop) > T(VmSloshMinDepthRatio) * t.desc.radius:
    let m = vmSloshMode(t.desc, t.prop)
    t.m1 = t.prop * m.massRatio
    t.L1 = m.length
    t.H1 = m.hingeHeight
    t.H0 = vmRigidOffset(t.prop, m.massRatio, m.length, m.hingeHeight)
  else:
    t.m1 = T(0); t.L1 = T(0); t.H1 = T(0); t.H0 = T(0)

func vmUp[T](t: VmTank[T]): Vec3[T] {.inline.} = vmAxisUnit[T](t.desc.axis, t.desc.axisSign)

proc vmClampBob[T](t: var VmTank[T]; bodyMass: T; bodyInertia: Vec3[T]) =
  ## Note 287 section 6 fallback, generalised to the effective body mass at the bob lever:
  ## bobMass <= VmBobCouplingClamp / (1/M + lever^2/I_min). The excess stays in the rigid part,
  ## whose offset is re-solved so the model CoM identity m0 H0 + mb (H1 - L1) = 0 still holds.
  if t.m1 <= T(0):
    t.bobMass = T(0)
    return
  let lev = length(vmLiquidCom(t.desc, t.center, t.prop) + vmUp(t) * t.H1) + t.L1
  let iMin = min(bodyInertia.x, min(bodyInertia.y, bodyInertia.z))
  let mEff = T(1) / (T(1) / bodyMass + lev * lev / iMin)
  t.bobMass = min(t.m1, T(VmBobCouplingClamp) * mEff)
  if t.bobMass < t.m1:
    t.H0 = vmRigidOffset(t.prop, t.bobMass / t.prop, t.L1, t.H1)

func vmHingeBody[T](t: VmTank[T]): Vec3[T] {.inline.} =
  ## Hinge on the tank axis, H1 above the liquid centre of mass (body COM frame).
  vmLiquidCom(t.desc, t.center, t.prop) + vmUp(t) * t.H1

func vmBobRestBody[T](t: VmTank[T]): Vec3[T] {.inline.} =
  vmHingeBody(t) - vmUp(t) * t.L1

proc vmFillParts[T](w: var PhysicsWorld[T]; vi: int; includeBobs: bool) =
  template veh: untyped = w.variableMassSystem.vehicles[vi]
  w.variableMassSystem.parts.setLen(0)
  w.variableMassSystem.parts.add(vmPart(veh.dryMass, veh.dryCom, veh.dryInertia))
  for k in 0 ..< veh.tanks.len:
    let t = veh.tanks[k]
    if t.prop <= T(0): continue
    if t.bobMass > T(0):
      let rigid = t.prop - t.bobMass
      if rigid > T(0):
        let c = vmColumn(t.desc, t.center, t.prop, rigid, t.H0)
        w.variableMassSystem.parts.add(vmPart(c.mass, c.com, c.inertia))
      if includeBobs:
        w.variableMassSystem.parts.add(vmPart(t.bobMass, vmBobRestBody(t), zeroVec3[T]()))
    else:
      let c = vmColumn(t.desc, t.center, t.prop)
      w.variableMassSystem.parts.add(vmPart(c.mass, c.com, c.inertia))

proc vmShiftBody[T](w: var PhysicsWorld[T]; vi, idx: int; dc: Vec3[T]; rot: Quat[T]) =
  ## CoM re-reference by dc (body frame): the body origin moves to the new CoM while every
  ## material point keeps its world position (Note 287 step 4). Velocities are handled by the caller.
  template veh: untyped = w.variableMassSystem.vehicles[vi]
  if dc.x == T(0) and dc.y == T(0) and dc.z == T(0): return
  w.arena.sims[idx].pos = w.arena.sims[idx].pos + rotate(rot, dc)
  let ci = int(veh.compound)
  if ci >= 0 and ci < w.compounds.len:
    for k in 0 ..< w.compounds[ci].children.len:
      w.compounds[ci].children[k].localXf.translation = w.compounds[ci].children[k].localXf.translation - dc
      w.compounds[ci].children[k].localAabb.min = w.compounds[ci].children[k].localAabb.min - dc
      w.compounds[ci].children[k].localAabb.max = w.compounds[ci].children[k].localAabb.max - dc
    for k in 0 ..< w.compounds[ci].nodes.len:
      w.compounds[ci].nodes[k].bmin = w.compounds[ci].nodes[k].bmin - dc
      w.compounds[ci].nodes[k].bmax = w.compounds[ci].nodes[k].bmax - dc
    w.compounds[ci].localBounds.min = w.compounds[ci].localBounds.min - dc
    w.compounds[ci].localBounds.max = w.compounds[ci].localBounds.max - dc
  let hb = veh.body
  if w.tendonSystem.slots.len > 0:
    shiftTendonAttachments(w.tendonSystem, hb, dc)
  for j in 0 ..< w.joints.len:
    if not w.joints[j].alive: continue
    if w.joints[j].def.bodyA == hb: w.joints[j].def.localAnchorA = w.joints[j].def.localAnchorA - dc
    if w.joints[j].def.bodyB == hb: w.joints[j].def.localAnchorB = w.joints[j].def.localAnchorB - dc
  let i32 = int32(idx)
  for c in 0 ..< w.scratch.contacts.len:
    let ce = w.scratch.contacts[c].cacheIdx
    if ce < 0 or ce >= w.cache.curr.len: continue
    if w.scratch.contacts[c].bodyA == i32:
      for p in 0 ..< w.cache.curr[ce].manifold.count:
        w.cache.curr[ce].manifold.points[p].localA = w.cache.curr[ce].manifold.points[p].localA - dc
    if w.scratch.contacts[c].bodyB == i32:
      for p in 0 ..< w.cache.curr[ce].manifold.count:
        w.cache.curr[ce].manifold.points[p].localB = w.cache.curr[ce].manifold.points[p].localB - dc
  veh.dryCom = veh.dryCom - dc
  for k in 0 ..< veh.tanks.len:
    veh.tanks[k].center = veh.tanks[k].center - dc
  for e in 0 ..< veh.engines.len:
    veh.engines[e].nozzle = veh.engines[e].nozzle - dc
  veh.comShift = veh.comShift + dc
  let proxy = w.arena.metas[idx].proxyId
  if int32(proxy) != int32(NullProxy):
    discard w.bvh.update(proxy, w.computeBodyAabb(idx), zeroVec3[T]())

proc vmApplyImpulseAt[T](v, om: var Vec3[T]; rot: Quat[T]; mass: T; inertia: Vec3[T]; com, at, j: Vec3[T]) {.inline.} =
  v = v + j * (T(1) / mass)
  om = om + vmSpinFromH(rot, inertia, cross(at - com, j))

proc vmStepVehicle[T](w: var PhysicsWorld[T]; vi: int; h: T) =
  template veh: untyped = w.variableMassSystem.vehicles[vi]
  if not veh.alive: return
  let idx = w.vmBodyIndex(vi)
  if idx < 0 or w.arena.sims[idx].kind != btDynamic: return
  var burning = false
  for e in 0 ..< veh.engines.len:
    let t = veh.engines[e].desc.tank
    if (veh.engines[e].throttle > T(0) or veh.engines[e].hoverAccel > T(0)) and veh.tanks[t].prop > T(0):
      burning = true
  if w.arena.isSleeping(idx):
    if not burning: return
    w.wakeIslandOf(idx)
  inc veh.substeps
  let pose = w.emLivePose(idx)
  let rot = pose.rot
  let c0 = pose.pos
  let v0 = w.arena.states[idx].linVel
  let om0 = w.arena.states[idx].angVel
  let m0 = veh.bodyMass
  let i0 = veh.bodyInertia
  let gWorld = w.cfg.gravity * w.arena.sims[idx].gravityScale
  let h0w = vmHFromSpin(rot, i0, om0)
  var bobM = T(0)
  var pBefore = v0 * m0
  var lBefore = cross(c0, v0 * m0) + h0w
  for k in 0 ..< veh.tanks.len:
    let mb = veh.tanks[k].bobMass
    if mb > T(0):
      bobM += mb
      pBefore = pBefore + veh.tanks[k].bobVel * mb
      lBefore = lBefore + cross(veh.tanks[k].bobPos, veh.tanks[k].bobVel * mb)
  let anySlosh = bobM > T(0) or (block:
    var s = false
    for k in 0 ..< veh.tanks.len:
      if veh.tanks[k].desc.slosh and veh.tanks[k].prop > T(0): s = true
    s)

  # 1. Gimbal (rate then angle limit)
  for e in 0 ..< veh.engines.len:
    let d = veh.engines[e].desc
    veh.engines[e].pitch = vmGimbalStep(veh.engines[e].pitch, veh.engines[e].cmdPitch, d.gimbalRateMax, d.gimbalMax, h)
    veh.engines[e].yaw = vmGimbalStep(veh.engines[e].yaw, veh.engines[e].cmdYaw, d.gimbalRateMax, d.gimbalMax, h)

  # 2. Burns (engine order), exact Tsiolkovsky substep
  var mVeh = m0 + bobM
  var jTot = zeroVec3[T]()
  var dH = zeroVec3[T]()
  var dJet = zeroVec3[T]()
  var dPex = zeroVec3[T]()
  var dLex = zeroVec3[T]()
  for e in 0 ..< veh.engines.len:
    veh.engines[e].lastDm = T(0)
    veh.engines[e].lastDv = T(0)
    let k = veh.engines[e].desc.tank
    let d = veh.engines[e].desc
    var thr = veh.engines[e].throttle
    if veh.engines[e].hoverAccel > T(0):
      thr = clamp(mVeh * veh.engines[e].hoverAccel / (d.mdotMax * d.exhaustVel), T(0), T(1))
    let mdot = thr * d.mdotMax
    let propOld = veh.tanks[k].prop
    if mdot <= T(0) or propOld <= T(0): continue
    let dryPart = mVeh - propOld
    let burn = tsiolkovskySubstep(dryPart, propOld, mdot, d.exhaustVel, h)
    # Slice 72: the widget's ln(mOld / newMass) loses most f32 digits when dm/m ~ 1e-6
    # (the ratio rounds to 1 + k*eps32). Re-evaluate the log in float64 from the same masses;
    # bit-identical for T = float64. OQ-S72-10 tracks the upstream widget fix.
    let mOldF = float64(dryPart + propOld)
    let dvMag = if burn.newMass > T(0) and mOldF > float64(burn.newMass):
                  T(float64(d.exhaustVel) * ln(mOldF / float64(burn.newMass)))
                else: T(0)
    let dm = propOld - burn.newPropRem
    veh.tanks[k].prop = burn.newPropRem
    mVeh = burn.newMass
    let dW = rotate(rot, vmGimbalDirection(veh.engines[e]))
    let j = dW * (burn.newMass * dvMag)
    let rE = rotate(rot, veh.engines[e].nozzle)
    let jet = vmJetDamping(dm, rE, om0)
    dH = dH + vmThrustMoment(rE, j) + jet
    dJet = dJet + jet
    let rS = rotate(rot, vmSliceCenter(veh.tanks[k].desc, veh.tanks[k].center, propOld, burn.newPropRem))
    var lm = veh.ledgerMass
    var ll = veh.ledgerLin
    var la = veh.ledgerAng
    let dp = vmLedgerStep(lm, ll, la, dm, v0 + cross(om0, rS), j, c0 + rE)
    veh.ledgerMass = lm; veh.ledgerLin = ll
    dLex = dLex + (la - veh.ledgerAng)
    veh.ledgerAng = la
    dPex = dPex + dp
    jTot = jTot + j
    veh.engines[e].lastDm = dm
    veh.engines[e].lastDv = dvMag
    veh.engines[e].lastDir = dW
  veh.lastAngImpulse = dH
  veh.lastJetDamping = dJet

  # 3. Mass properties (slosh split at the new depth) and bob re-seat
  for k in 0 ..< veh.tanks.len:
    vmUpdateMode(veh.tanks[k])
    let oldMb = veh.tanks[k].bobMass
    vmClampBob(veh.tanks[k], m0, i0)
    let newMb = veh.tanks[k].bobMass
    if newMb > T(0):
      let hingeW = c0 + rotate(rot, vmHingeBody(veh.tanks[k]))
      if oldMb > T(0):
        let rel = veh.tanks[k].bobPos - hingeW
        let rl = length(rel)
        if rl > T(0):
          veh.tanks[k].bobPos = hingeW + rel * (veh.tanks[k].L1 / rl)
      else:
        let rest = c0 + rotate(rot, vmBobRestBody(veh.tanks[k]))
        veh.tanks[k].bobPos = rest
        veh.tanks[k].bobVel = v0 + cross(om0, rest - c0)
  w.vmFillParts(vi, false)
  let comp = vmCombine(w.variableMassSystem.parts)
  let m1 = comp.mass
  let i1 = comp.diag

  # 4. CoM re-reference
  let dc = comp.com
  let dcW = rotate(rot, dc)
  w.vmShiftBody(vi, idx, dc, rot)
  let c1 = c0 + dcW
  veh.bodyMass = m1
  veh.bodyInertia = i1
  w.arena.setBodyMassProperties(idx, m1, i1)

  # 5. Velocities: kinematic CoM velocity + thrust; spin from tracked H (Thomson)
  var v1 = v0 + cross(om0, dcW) + jTot * (T(1) / m1)
  var om1 = vmSpinFromH(rot, i1, h0w + dH)
  veh.lastMomentumFix = zeroVec3[T]()
  if anySlosh:
    var pAfter = v1 * m1 + dPex
    for k in 0 ..< veh.tanks.len:
      if veh.tanks[k].bobMass > T(0):
        pAfter = pAfter + veh.tanks[k].bobVel * veh.tanks[k].bobMass
    let fix = pBefore - pAfter
    v1 = v1 + fix * (T(1) / m1)
    veh.lastMomentumFix = fix
  block:
    var lAfter = cross(c1, v1 * m1) + vmHFromSpin(rot, i1, om1) + dLex
    for k in 0 ..< veh.tanks.len:
      if veh.tanks[k].bobMass > T(0):
        lAfter = lAfter + cross(veh.tanks[k].bobPos, veh.tanks[k].bobVel * veh.tanks[k].bobMass)
    veh.feedAng = veh.feedAng + (lBefore - lAfter)

  # 6. Slosh bobs: apparent gravity from the lagged measured acceleration
  let vMeas = v0 - gWorld * h
  let aBody = if veh.hasPrev: (vMeas - veh.prevVmeas) * (T(1) / h) else: zeroVec3[T]()
  # Lagged estimate of what the contact/joint solver will add this substep (zero in free flight,
  # about -g h for a body resting on the ground), so the SHAKE target follows the real hinge.
  let solverDv = if veh.hasPrev: vMeas - veh.prevV1 else: zeroVec3[T]()
  veh.prevVmeas = vMeas
  veh.hasPrev = true
  let gApp = gWorld - aBody
  let gMag = length(gApp)
  for k in 0 ..< veh.tanks.len:
    veh.tanks[k].lastReaction = zeroVec3[T]()
    let mb = veh.tanks[k].bobMass
    if mb <= T(0):
      veh.tanks[k].sloshActive = false
      continue
    let hingeW = c1 + rotate(rot, vmHingeBody(veh.tanks[k]))
    let vHinge = v1 + solverDv + cross(om1, hingeW - c1)
    var jb: Vec3[T]
    var at: Vec3[T]
    if gMag < T(VmSloshFreezeAccel):
      veh.tanks[k].sloshActive = false
      veh.tanks[k].gamma = T(0)
      veh.tanks[k].omega1 = T(0)
      at = veh.tanks[k].bobPos
      let vRigid = v1 + cross(om1, at - c1)
      jb = (vRigid - veh.tanks[k].bobVel) * mb
      veh.tanks[k].bobVel = vRigid
      veh.tanks[k].bobPos = veh.tanks[k].bobPos + vRigid * h
    else:
      veh.tanks[k].sloshActive = true
      let om = sqrt(gMag / veh.tanks[k].L1)
      let gam = vmMikishev(veh.tanks[k].desc, veh.tanks[k].prop, gMag)
      veh.tanks[k].omega1 = om
      veh.tanks[k].gamma = gam
      var xb = veh.tanks[k].bobPos
      var vb = veh.tanks[k].bobVel
      let r = vmBobStep(xb, vb, mb, hingeW, vHinge, m1, gWorld, veh.tanks[k].L1, T(2) * gam * om, h)
      veh.tanks[k].bobPos = xb
      veh.tanks[k].bobVel = vb
      jb = r.impulse
      at = r.at
    vmApplyImpulseAt(v1, om1, rot, m1, i1, c1, at, -jb)
    veh.tanks[k].lastReaction = -jb

  veh.prevV1 = v1
  w.arena.states[idx].linVel = v1
  w.arena.states[idx].angVel = om1

proc stepVariableMassSubstep[T](w: var PhysicsWorld[T]; h: T) =
  if not w.variableMassSystem.isActive() or h <= T(0): return
  for vi in 0 ..< w.variableMassSystem.vehicles.len:
    w.vmStepVehicle(vi, h)

# --- Public API (Note 287 section 1) ---

proc addVariableMass*[T: SomeFloat](w: var PhysicsWorld[T]; body: BodyHandle; dryMass: T; dryCom: Vec3[T];
    dryPrincipalInertia: Vec3[T]; tanks: openArray[VmTankDesc[T]]; engines: openArray[VmEngineDesc[T]]): VmAttach =
  ## Attaches a variable-mass component to a dynamic compound body. On success the body's mass and
  ## inertia are replaced by the composite (dry + liquid rigid parts; slosh bobs are separate point
  ## masses) and the body is re-referenced to the composite CoM. Contacts and joints persist.
  result = VmAttach(handle: VariableMassHandle(-1'i32), err: vmOk)
  if not w.arena.isAlive(body):
    result.err = vmBadHandle; return
  let idx = int(w.arena.denseIndex(body))
  if w.arena.sims[idx].kind != btDynamic:
    result.err = vmNotDynamic; return
  if w.arena.sims[idx].colliderKind != ckCompound:
    result.err = vmNotCompound; return
  for v in w.variableMassSystem.vehicles:
    if v.alive and v.body == body:
      result.err = vmBadParam; return
  if not (vmFinite(dryMass) and dryMass > T(0) and vmFiniteV(dryCom) and vmFiniteV(dryPrincipalInertia) and
          dryPrincipalInertia.x > T(0) and dryPrincipalInertia.y > T(0) and dryPrincipalInertia.z > T(0)):
    result.err = vmBadParam; return
  for t in tanks:
    if t.axis < 0 or t.axis > 2:
      result.err = vmMisalignedTank; return
    if not (vmFiniteV(t.centerBody) and vmFinite(t.radius) and t.radius > T(0) and vmFinite(t.height) and
            t.height > T(0) and vmFinite(t.density) and t.density > T(0) and vmFinite(t.propMass) and
            t.propMass >= T(0) and (t.axisSign == T(1) or t.axisSign == T(-1)) and
            vmFinite(t.kinViscosity) and t.kinViscosity >= T(0)):
      result.err = vmBadParam; return
    if t.propMass > vmCapacity(t) * (T(1) + T(1e-6)):
      result.err = vmBadParam; return
  for e in engines:
    if e.tank < 0 or e.tank >= tanks.len or not vmFiniteV(e.nozzleBody) or not vmFiniteV(e.axisBody) or
        lengthSq(e.axisBody) <= T(0) or not (vmFinite(e.mdotMax) and e.mdotMax > T(0)) or
        not (vmFinite(e.exhaustVel) and e.exhaustVel > T(0)) or
        not (vmFinite(e.gimbalMax) and e.gimbalMax >= T(0)) or
        not (vmFinite(e.gimbalRateMax) and e.gimbalRateMax >= T(0)):
      result.err = vmBadParam; return
  var veh = VmVehicle[T](alive: true, body: body, compound: w.arena.sims[idx].staticColliderIdx,
                         dryMass: dryMass, dryCom: dryCom, dryInertia: dryPrincipalInertia)
  for t in tanks:
    var ts = VmTank[T](desc: t, center: t.centerBody, prop: min(t.propMass, vmCapacity(t)))
    vmUpdateMode(ts)
    ts.bobMass = ts.m1
    veh.tanks.add ts
  for e in engines:
    let ax = normalize(e.axisBody)
    let b = vmGimbalBasis(ax)
    veh.engines.add VmEngine[T](desc: e, nozzle: e.nozzleBody, axis: ax, a1: b.a1, a2: b.a2)
  let vi = w.variableMassSystem.vehicles.len
  w.variableMassSystem.vehicles.add veh
  if w.variableMassSystem.parts.len < 2 * tanks.len + 1:
    w.variableMassSystem.parts = newSeqOfCap[VmPart[T]](2 * tanks.len + 1)
  # Alignment check on the full vehicle (bobs at rest).
  w.vmFillParts(vi, true)
  let full = vmCombine(w.variableMassSystem.parts)
  let tr = full.diag.x + full.diag.y + full.diag.z
  let tol = when T is float32: T(2e-5) else: T(1e-9)
  if not (full.offMax <= tol * tr):
    w.variableMassSystem.vehicles.setLen(vi)
    result.err = vmMisalignedTank; return
  w.vmFillParts(vi, false)
  let pre = vmCombine(w.variableMassSystem.parts)
  for k in 0 ..< w.variableMassSystem.vehicles[vi].tanks.len:
    vmClampBob(w.variableMassSystem.vehicles[vi].tanks[k], pre.mass, pre.diag)
  w.vmFillParts(vi, false)
  let comp = vmCombine(w.variableMassSystem.parts)
  let pose = w.vmBoundaryPose(idx)
  let om = w.arena.states[idx].angVel
  let dcW = rotate(pose.rot, comp.com)
  w.vmShiftBody(vi, idx, comp.com, pose.rot)
  w.arena.states[idx].linVel = w.arena.states[idx].linVel + cross(om, dcW)
  w.variableMassSystem.vehicles[vi].bodyMass = comp.mass
  w.variableMassSystem.vehicles[vi].bodyInertia = comp.diag
  w.arena.setBodyMassProperties(idx, comp.mass, comp.diag)
  let c1 = pose.pos + dcW
  let v = w.arena.states[idx].linVel
  for k in 0 ..< w.variableMassSystem.vehicles[vi].tanks.len:
    if w.variableMassSystem.vehicles[vi].tanks[k].bobMass > T(0):
      let rest = c1 + rotate(pose.rot, vmBobRestBody(w.variableMassSystem.vehicles[vi].tanks[k]))
      w.variableMassSystem.vehicles[vi].tanks[k].bobPos = rest
      w.variableMassSystem.vehicles[vi].tanks[k].bobVel = v + cross(om, rest - c1)
  inc w.variableMassSystem.activeCount
  result.handle = VariableMassHandle(int32(vi))
  if w.arena.isSleeping(idx): w.wakeIslandOf(idx)

proc removeVariableMass*[T: SomeFloat](w: var PhysicsWorld[T]; h: VariableMassHandle): VmError =
  ## Detaches the component. The body keeps its current mass properties; slosh bobs are discarded.
  let i = w.vmIndex(h)
  if i < 0: return vmBadHandle
  w.variableMassSystem.vehicles[i].alive = false
  dec w.variableMassSystem.activeCount
  vmOk

proc setEngineThrottle*[T: SomeFloat](w: var PhysicsWorld[T]; h: VariableMassHandle; engine: int; throttle: T): VmError =
  ## Throttle must lie in [0, 1] (vmBadParam otherwise). Clears the hover feed-forward mode.
  let i = w.vmIndex(h)
  if i < 0: return vmBadHandle
  if engine < 0 or engine >= w.variableMassSystem.vehicles[i].engines.len or not vmFinite(throttle) or
      throttle < T(0) or throttle > T(1): return vmBadParam
  w.variableMassSystem.vehicles[i].engines[engine].throttle = throttle
  w.variableMassSystem.vehicles[i].engines[engine].hoverAccel = T(0)
  vmOk

proc setEngineHover*[T: SomeFloat](w: var PhysicsWorld[T]; h: VariableMassHandle; engine: int; accel: T): VmError =
  ## Feed-forward throttle m*accel/(mdotMax*v_e) recomputed every substep from the current vehicle
  ## mass (gate S72-5). accel <= 0 switches the mode off (throttle 0).
  let i = w.vmIndex(h)
  if i < 0: return vmBadHandle
  if engine < 0 or engine >= w.variableMassSystem.vehicles[i].engines.len or not vmFinite(accel): return vmBadParam
  w.variableMassSystem.vehicles[i].engines[engine].hoverAccel = max(accel, T(0))
  w.variableMassSystem.vehicles[i].engines[engine].throttle = T(0)
  vmOk

proc setEngineGimbal*[T: SomeFloat](w: var PhysicsWorld[T]; h: VariableMassHandle; engine: int; pitch, yaw: T): VmError =
  ## Gimbal command; the actual angles follow at <= gimbalRateMax and are clamped to +-gimbalMax.
  let i = w.vmIndex(h)
  if i < 0: return vmBadHandle
  if engine < 0 or engine >= w.variableMassSystem.vehicles[i].engines.len or
      not vmFinite(pitch) or not vmFinite(yaw): return vmBadParam
  w.variableMassSystem.vehicles[i].engines[engine].cmdPitch = pitch
  w.variableMassSystem.vehicles[i].engines[engine].cmdYaw = yaw
  vmOk

proc setSloshAngle*[T: SomeFloat](w: var PhysicsWorld[T]; h: VariableMassHandle; tank: int; angle: T;
                                  tiltAxisBody: Vec3[T]): VmError =
  ## Places the slosh bob at angle (rad) from its rest direction, rotated about tiltAxisBody (body
  ## frame), with the rigid-body velocity at that point (initial conditions for tests and demos).
  let i = w.vmIndex(h)
  if i < 0: return vmBadHandle
  if tank < 0 or tank >= w.variableMassSystem.vehicles[i].tanks.len: return vmBadParam
  let idx = w.vmBodyIndex(i)
  if idx < 0: return vmBadHandle
  template t: untyped = w.variableMassSystem.vehicles[i].tanks[tank]
  if t.bobMass <= T(0) or lengthSq(tiltAxisBody) <= T(0): return vmBadParam
  let pose = w.vmBoundaryPose(idx)
  let hinge = vmHingeBody(t)
  let down = -vmUp(t) * t.L1
  let q = quatFromAxisAngle(normalize(tiltAxisBody), angle)
  let pB = hinge + rotate(q, down)
  let pW = pose.pos + rotate(pose.rot, pB)
  t.bobPos = pW
  t.bobVel = w.arena.states[idx].linVel + cross(w.arena.states[idx].angVel, pW - pose.pos)
  vmOk

proc propellantMass*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle; tank: int): T =
  let i = w.vmIndex(h)
  if i < 0 or tank < 0 or tank >= w.variableMassSystem.vehicles[i].tanks.len: return T(0)
  w.variableMassSystem.vehicles[i].tanks[tank].prop

proc vehicleMass*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle): T =
  ## Dry + liquid (including slosh bobs).
  let i = w.vmIndex(h)
  if i < 0: return T(0)
  result = w.variableMassSystem.vehicles[i].bodyMass
  for t in w.variableMassSystem.vehicles[i].tanks: result += t.bobMass

proc comShiftBody*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle): Vec3[T] =
  ## Cumulative CoM shift since attach, in the attach body frame (includes the attach re-centring).
  let i = w.vmIndex(h)
  if i < 0: return zeroVec3[T]()
  w.variableMassSystem.vehicles[i].comShift

proc exhaustLedger*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle): tuple[mass: T; linMom, angMomOrigin: Vec3[T]] =
  ## Mass and momentum carried away by the exhaust (angular part includes the feed-flow term).
  let i = w.vmIndex(h)
  if i < 0: return (T(0), zeroVec3[T](), zeroVec3[T]())
  let v = w.variableMassSystem.vehicles[i]
  (v.ledgerMass, v.ledgerLin, v.ledgerAng + v.feedAng)

proc exhaustLedgerParts*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle): tuple[exhaustAng, feedAng: Vec3[T]] =
  ## The two parts of the angular ledger: exhaust moment (c + r_e) x dP and feed / re-seat moment.
  let i = w.vmIndex(h)
  if i < 0: return (zeroVec3[T](), zeroVec3[T]())
  (w.variableMassSystem.vehicles[i].ledgerAng, w.variableMassSystem.vehicles[i].feedAng)

proc vehicleMomentum*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle): tuple[linMom, angMomOrigin: Vec3[T]] =
  ## Body + slosh bobs, linear and angular about the world origin (body pose at the step boundary).
  let i = w.vmIndex(h)
  if i < 0: return (zeroVec3[T](), zeroVec3[T]())
  let idx = w.vmBodyIndex(i)
  if idx < 0: return (zeroVec3[T](), zeroVec3[T]())
  let veh = w.variableMassSystem.vehicles[i]
  let pose = w.vmBoundaryPose(idx)
  let v = w.arena.states[idx].linVel
  let om = w.arena.states[idx].angVel
  result.linMom = v * veh.bodyMass
  result.angMomOrigin = cross(pose.pos, v * veh.bodyMass) + vmHFromSpin(pose.rot, veh.bodyInertia, om)
  for t in veh.tanks:
    if t.bobMass > T(0):
      result.linMom = result.linMom + t.bobVel * t.bobMass
      result.angMomOrigin = result.angMomOrigin + cross(t.bobPos, t.bobVel * t.bobMass)

proc sloshInfo*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle; tank: int): tuple[active: bool; m1, L1, H1, freqHz, gamma: T; bobRelBody: Vec3[T]] =
  let i = w.vmIndex(h)
  if i < 0 or tank < 0 or tank >= w.variableMassSystem.vehicles[i].tanks.len: return
  let idx = w.vmBodyIndex(i)
  let t = w.variableMassSystem.vehicles[i].tanks[tank]
  result.active = t.sloshActive
  result.m1 = t.m1
  result.L1 = t.L1
  result.H1 = t.H1
  result.freqHz = if t.omega1 > T(0): t.omega1 / T(2 * PI) else: T(0)
  result.gamma = t.gamma
  if idx >= 0 and t.bobMass > T(0):
    let pose = w.vmBoundaryPose(idx)
    result.bobRelBody = rotate(conj(pose.rot), t.bobPos - pose.pos) - vmHingeBody(t)

proc sloshRigidInfo*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle; tank: int): tuple[m0, H0, liquidMass: T; liquidComBody, hingeBody: Vec3[T]] =
  ## Rigid (non-sloshing) part m0 and its offset H0 above the liquid CoM (moment balance, gate S72-8c).
  let i = w.vmIndex(h)
  if i < 0 or tank < 0 or tank >= w.variableMassSystem.vehicles[i].tanks.len: return
  let t = w.variableMassSystem.vehicles[i].tanks[tank]
  (t.prop - t.bobMass, t.H0, t.prop, vmLiquidCom(t.desc, t.center, t.prop), vmHingeBody(t))

proc engineState*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle; engine: int): tuple[pitch, yaw, throttle, lastDm, lastDv: T; nozzleBody, lastDirWorld: Vec3[T]] =
  let i = w.vmIndex(h)
  if i < 0 or engine < 0 or engine >= w.variableMassSystem.vehicles[i].engines.len: return
  let e = w.variableMassSystem.vehicles[i].engines[engine]
  (e.pitch, e.yaw, e.throttle, e.lastDm, e.lastDv, e.nozzle, e.lastDir)

proc variableMassVehicle*[T: SomeFloat](w: PhysicsWorld[T]; h: VariableMassHandle): lent VmVehicle[T] =
  ## Read access to the component state (diagnostics, tests).
  w.variableMassSystem.vehicles[int(int32(h))]

proc hashVariableMassSystem[T: SomeFloat](hs: var StateHasher; s: VariableMassSystem[T]) =
  hs.updateUint64(uint64(s.vehicles.len))
  for v in s.vehicles:
    hs.updateUint64(if v.alive: 1'u64 else: 0'u64)
    hs.update(v.comShift)
    hs.update(v.bodyMass)
    hs.update(v.ledgerLin)
    hs.update(v.ledgerAng)
    hs.update(v.feedAng)
    hs.update(v.ledgerMass)
    hs.update(v.bodyInertia)
    hs.update(v.prevVmeas)
    hs.update(v.prevV1)
    hs.updateUint64(if v.hasPrev: 1'u64 else: 0'u64)
    for t in v.tanks:
      hs.update(t.prop)
      hs.update(t.bobMass)
      hs.update(t.bobPos)
      hs.update(t.bobVel)
    for e in v.engines:
      hs.update(e.pitch)
      hs.update(e.yaw)
      hs.update(e.throttle)
      hs.update(e.hoverAccel)
