## Slice 80 — unresolved CFD-DEM inside PhysicsWorld. Included by world.nim.
## Order per world substep: granular DEM -> coupled drag/pressure exchange -> Eulerian fluid.

proc cfdCheck[T](w: PhysicsWorld[T]; ch: CfdDemHandle): int {.inline.} =
  result = int(ch)
  if result < 0 or result >= w.cfdDemLinks.len:
    raise newException(IndexDefect, "CfdDemHandle: invalid coupling handle")

template cfdState*[T](w: PhysicsWorld[T]; ch: CfdDemHandle): untyped =
  ## Mutable access to a coupling's state.
  w.eulerianFluids[int(w.cfdDemLinks[w.cfdCheck(ch)])].porous[0]

proc prepareCfdDemCells[T](w: var PhysicsWorld[T]; fi: int) =
  template f: untyped = w.eulerianFluids[fi]
  let nB = w.arena.len
  f.resetCellsFromUser()
  if f.cfg.couplesRigidBodies:
    for ib in 0 ..< nB:
      let sim = w.arena.sims[ib]
      if sim.isSensor: continue
      let (bp, br, _) = liveBodyPoseForRod(w, ib)
      let moving = sim.kind == btDynamic or sim.kind == btKinematic
      let linV = if moving: w.arena.states[ib].linVel else: zeroVec3[T]()
      let angV = if moving: w.arena.states[ib].angVel else: zeroVec3[T]()
      case sim.colliderKind
      of ckConvex:
        f.markEulerianSolid(sim.shape, bp, bp, br, linV, angV)
      of ckCompound:
        let cIdx = int(sim.staticColliderIdx)
        if cIdx >= 0 and cIdx < w.compounds.len:
          for ci in 0 ..< w.compounds[cIdx].children.len:
            let ch = w.compounds[cIdx].children[ci]
            let cPos = bp + rotate(br, ch.localXf.translation)
            let cRot = normalize(br * ch.localXf.rotation)
            f.markEulerianSolid(ch.shape, cPos, bp, cRot, linV, angV)
      else: discard


proc coupleGranularFluid*[T](w: var PhysicsWorld[T]; gh: GranularHandle; fh: EulerianHandle;
                             cfg: CfdDemConfig[T] = initCfdDemConfig[T]()): CfdDemHandle =
  ## Two-way couples a granular system to an Eulerian fluid through void fraction.
  ## One coupling per granular system and per fluid. Free-surface and two-way rigid-body
  ## fluids are not supported by this coupling.
  let gi = int(gh)
  let fi = int(fh)
  if gi < 0 or gi >= w.granularSystems.len:
    raise newException(ValueError, "coupleGranularFluid: invalid granular handle")
  if fi < 0 or fi >= w.eulerianFluids.len:
    raise newException(ValueError, "coupleGranularFluid: invalid Eulerian handle")
  block:
    template f: untyped = w.eulerianFluids[fi]
    let err = cfdDemConfigError(cfg, f.cfg.fluidDensity, f.cfg.nu)
    if err.len > 0: raise newException(ValueError, err)
    if f.porous.len > 0:
      raise newException(ValueError, "coupleGranularFluid: fluid already has a CFD-DEM coupling")
    if f.freeSurface.enabled or f.twoWay.len > 0:
      raise newException(ValueError, "coupleGranularFluid: free-surface and two-way rigid fluids are not supported")
    for other in w.eulerianFluids:
      if other.porous.len > 0 and int(other.porous[0].granular) == gi:
        raise newException(ValueError, "coupleGranularFluid: granular system is already coupled")
  w.prepareCfdDemCells(fi)
  var s = initCfdDemState[T, EulerianFluid[T]](w.eulerianFluids[fi], int32(gi), int32(fi), cfg)
  s.depositVoidFraction(w.eulerianFluids[fi], w.granularSystems[gi].pos, w.granularSystems[gi].radius)
  for c in 0 ..< s.eps.len: s.epsPrev[c] = s.eps[c]
  s.stats = CfdDemStats[T]()
  # The initial quiescent fluid carries hydrostatic pressure. Start from that equilibrium
  # so the first exchange already balances gravity and buoyancy.
  template ef: untyped = w.eulerianFluids[fi]
  if ef.cfg.applyGravity:
    if fullyPeriodic[T, EulerianFluid[T]](ef):
      var epsMean = T(0)
      for e in s.eps: epsMean += e
      epsMean /= T(s.eps.len)
      var mass = T(0)
      var volume = T(0)
      for i in 0 ..< w.granularSystems[gi].pos.len:
        let r = w.granularSystems[gi].radius[i]
        volume += T(4) / T(3) * T(PI) * r * r * r
        mass += w.granularSystems[gi].mass[i]
      s.solidDensity = (if volume > T(0): mass / volume else: ef.cfg.fluidDensity)
      s.meanPressureGrad = w.cfg.gravity * (ef.cfg.fluidDensity * epsMean + s.solidDensity * (T(1) - epsMean))
    else:
      s.fillPorousHydrostatic(ef, w.cfg.gravity)
      for c in 0 ..< ef.p.len:
        ef.p[c] += s.hydrostatic[c]
    s.pressureValid = true

  let ng0 = w.granularSystems[gi].pos.len
  s.contactAccel = newSeq[Vec3[T]](ng0)
  s.fluidAccel = newSeq[Vec3[T]](ng0)
  s.grainStart = newSeq[Vec3[T]](ng0)
  s.cycleVel = newSeq[Vec3[T]](ng0)
  w.eulerianFluids[fi].porous.add(move s)
  w.cfdDemLinks.add(int32(fi))
  CfdDemHandle(int32(w.cfdDemLinks.len - 1))

proc voidFraction*[T](w: PhysicsWorld[T]; ch: CfdDemHandle): lent seq[T] =
  ## Cell-centred void fraction of the coupling.
  w.eulerianFluids[int(w.cfdDemLinks[w.cfdCheck(ch)])].porous[0].eps

proc cfdDemStats*[T](w: PhysicsWorld[T]; ch: CfdDemHandle): CfdDemStats[T] =
  w.eulerianFluids[int(w.cfdDemLinks[w.cfdCheck(ch)])].porous[0].stats

func cfdWrap[T](x, origin, size: T): T {.inline.} =
  if not (x == x) or abs(x) == T(Inf): return x
  var r = x - origin
  if r >= T(0) and r < size: return x
  r = r - floor(r / size) * size
  var y = origin + r
  if y >= origin + size: y = origin
  if y < origin: y = origin
  y

proc stepCfdDemSubstep[T](w: var PhysicsWorld[T]; dt: T) =
  for ci in 0 ..< w.cfdDemLinks.len:
    let fi = int(w.cfdDemLinks[ci])
    if not w.eulerianFluids[fi].porous[0].cfg.enabled: continue
    w.prepareCfdDemCells(fi)
    let gi = int(w.eulerianFluids[fi].porous[0].granular)
    var s = move w.eulerianFluids[fi].porous[0]
    template f: untyped = w.eulerianFluids[fi]
    template g: untyped = w.granularSystems[gi]
    let d = f.dims
    if d.periodic[0] or d.periodic[1] or d.periodic[2]:
      let lx = T(d.nx) * f.cfg.h
      let ly = T(d.ny) * f.cfg.h
      let lz = T(d.nz) * f.cfg.h
      for i in 0 ..< g.pos.len:
        if d.periodic[0]: g.pos[i].x = cfdWrap(g.pos[i].x, f.cfg.origin.x, lx)
        if d.periodic[1]: g.pos[i].y = cfdWrap(g.pos[i].y, f.cfg.origin.y, ly)
        if d.periodic[2]: g.pos[i].z = cfdWrap(g.pos[i].z, f.cfg.origin.z, lz)
    s.ledgerActive = dt > T(0) and periodicLedgerPossible[T, EulerianFluid[T]](f)
    if s.ledgerActive:
      s.transportCorrection = zeroVec3[T]()
      s.fluidPressureImpulse = zeroVec3[T]()
      s.mixturePressureImpulse = zeroVec3[T]()
      s.ledgerGrainPressure0 = s.stats.pressureImpulse
      let beforeDeposit = cfdDemFluidMomentum(s, f)
      s.depositVoidFraction(f, g.pos, g.radius)
      s.transportCorrection = s.transportCorrection + (beforeDeposit - cfdDemFluidMomentum(s, f))
    else:
      s.depositVoidFraction(f, g.pos, g.radius)
    s.stats.cgIters = 0
    s.stats.continuityResidual = T(0)
    var grainVol = T(0)
    var grainMass = T(0)
    for i in 0 ..< g.pos.len:
      let r = g.radius[i]
      grainVol += T(4) / T(3) * T(PI) * r * r * r
      grainMass += g.mass[i]
    s.solidDensity = (if grainVol > T(0): grainMass / grainVol else: f.cfg.fluidDensity)
    var cycles = 1
    # Subcycle stiff coupling intervals so drag and pressure act together more accurately.
    if dt > T(0):
      var stiffness = T(0)
      let h = f.cfg.h
      let vol = h * h * h
      for i in 0 ..< g.pos.len:
        let home = containingCell[T, EulerianFluid[T]](f, g.pos[i])
        if f.cellKind[home] != mg.cellFluid: continue
        let e = max(s.eps[home], s.cfg.epsMin)
        let n = max(1'i32, s.counts[home])
        let mf = f.cfg.fluidDensity * e * vol / T(n)
        let uf = sampleFluidVel(s, f, g.pos[i])
        let beta = dragCoefficient(s.cfg.closure, f.cfg.fluidDensity, s.cfg.fluidViscosity,
                                   T(2) * g.radius[i], length(uf - g.vel[i]), e)
        if mf > T(0):
          stiffness = max(stiffness, dt * beta / mf)
      if stiffness == stiffness and stiffness > T(0.5):
        cycles = int(min(T(16), ceil(stiffness / T(0.5))))
    let hs = dt / T(cycles)
    let ng = g.pos.len
    let gravG = if g.cfg.useWorldGravity: w.cfg.gravity else: g.cfg.gravity
    if s.contactAccel.len != ng: s.contactAccel = newSeq[Vec3[T]](ng)
    if s.fluidAccel.len != ng: s.fluidAccel.setLen(ng)
    if s.grainStart.len != ng: s.grainStart.setLen(ng)
    if s.cycleVel.len != ng: s.cycleVel.setLen(ng)
    for i in 0 ..< ng:
      s.grainStart[i] = g.vel[i]
      s.fluidAccel[i] = zeroVec3[T]()
    template exchangePart(interval: T) =
      for i in 0 ..< ng:
        let a = gravG + s.contactAccel[i]
        if a.x != T(0) or a.y != T(0) or a.z != T(0):
          g.vel[i] = g.vel[i] + a * interval
        s.cycleVel[i] = g.vel[i]
      s.exchangeGrains(f, g, interval)
      for i in 0 ..< ng:
        s.fluidAccel[i] = s.fluidAccel[i] + (g.vel[i] - s.cycleVel[i])
    if cycles > 1:
      s.continuityDt = dt
      var energy = T(0)
      var minSlip = T(1)
      var maxSlip = T(0)
      var cg = 0
      for cycle in 0 ..< cycles:
        if cycle > 0:
          s = move f.porous[0]
        s.predictPorousDynamicPressure(f, hs, w.cfg.gravity)
        exchangePart(hs)
        energy += s.stats.exchangeEnergyChange
        if s.stats.maxSlipRatio > T(0):
          minSlip = min(minSlip, s.stats.minSlipRatio)
          maxSlip = max(maxSlip, s.stats.maxSlipRatio)
        cg += s.stats.cgIters
        if cycle < cycles - 1:
          f.porous[0] = move s
          f.stepEulerianSolidsSet(hs, w.cfg.gravity)
          cg += w.eulerianFluids[fi].porous[0].stats.cgIters
        else:
          s.stats.exchangeEnergyChange = energy
          s.stats.minSlipRatio = minSlip
          s.stats.maxSlipRatio = maxSlip
          s.cycleDt = hs
          f.porous[0] = move s
    else:
      s.continuityDt = T(0)
      s.cycleDt = T(0)
      s.predictPorousDynamicPressure(f, dt, w.cfg.gravity)
      exchangePart(dt)
      f.porous[0] = move s

    template cs: untyped = w.eulerianFluids[fi].porous[0]
    template gg: untyped = w.granularSystems[gi]
    for i in 0 ..< ng:
      gg.vel[i] = cs.grainStart[i]
      cs.fluidAccel[i] = (if dt > T(0): cs.fluidAccel[i] / dt else: zeroVec3[T]())
    cs.demPending = dt > T(0)

proc finishCfdDemGrains[T](w: var PhysicsWorld[T]; dt: T) =
  ## Record the mean contact acceleration for the next exchange.
  for ci in 0 ..< w.cfdDemLinks.len:
    let fi = int(w.cfdDemLinks[ci])
    template s: untyped = w.eulerianFluids[fi].porous[0]
    if not s.demPending: continue
    s.demPending = false
    template g: untyped = w.granularSystems[int(s.granular)]
    if s.grainStart.len != g.pos.len or dt <= T(0): continue
    let gravG = if g.cfg.useWorldGravity: w.cfg.gravity else: g.cfg.gravity
    for i in 0 ..< g.pos.len:
      s.contactAccel[i] = (g.vel[i] - s.grainStart[i]) / dt - gravG - s.fluidAccel[i]

proc finishCfdDemMomentum[T](w: var PhysicsWorld[T]) =
  ## In a closed periodic box, restore the momentum lost by nonconservative transport
  ## and balance the pressure impulses of the two phases. Drag is never corrected,
  ## so a nonconservative drag exchange remains visible in the total momentum.
  for ci in 0 ..< w.cfdDemLinks.len:
    let fi = int(w.cfdDemLinks[ci])
    template f: untyped = w.eulerianFluids[fi]
    if not f.hasPorous or not f.porous[0].ledgerActive: continue
    var correction = f.porous[0].transportCorrection
    if f.porous[0].cfg.pressureForce:
      let grainPressure = f.porous[0].stats.pressureImpulse - f.porous[0].ledgerGrainPressure0
      correction = correction + (f.porous[0].mixturePressureImpulse - f.porous[0].fluidPressureImpulse - grainPressure)
    f.porous[0].ledgerActive = false
    var s = move f.porous[0]
    s.addPorousFlux(f, correction)
    f.porous[0] = move s

proc hashCfdDem[T](hw: var StateHasher; w: PhysicsWorld[T]) =
  hw.updateUint64(uint64(w.cfdDemLinks.len))
  for ci in 0 ..< w.cfdDemLinks.len:
    let fi = int(w.cfdDemLinks[ci])
    template s: untyped = w.eulerianFluids[fi].porous[0]
    hw.updateUint64(uint64(s.granular))
    hw.updateUint64(uint64(s.fluid))
    hw.updateUint64(uint64(ord(s.cfg.closure)) or (uint64(ord(s.cfg.pressureForce)) shl 8) or
                    (uint64(ord(s.cfg.enabled)) shl 9) or (uint64(ord(s.pressureValid)) shl 10))
    hw.update(s.cfg.epsMin)
    hw.update(s.cfg.fluidViscosity)
    for c in 0 ..< s.eps.len:
      hw.update(s.eps[c])
      hw.update(s.epsPrev[c])
    hw.update(s.stats.momentumExchanged)
    hw.update(s.stats.fluidMomentumExchanged)
    hw.update(s.stats.pressureImpulse)
    hw.update(s.stats.dragWork)
    for a in s.contactAccel: hw.update(a)
