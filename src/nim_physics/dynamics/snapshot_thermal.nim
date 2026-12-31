## Slice 78 THRM snapshot chunk (thermal bodies), included by snapshot.nim. Temperatures, the
## environment and the cumulative ledger are float64 for every T; materials use T.
proc encodeThermal[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagThrm)
  w.putU32(1'u32)
  w.putFloat(wld.thermal.ambient)
  w.putBool(wld.thermal.environment)
  let l = wld.thermal.ledger
  for v in [l.dissipationHeat, l.externalHeat, l.convectionLoss, l.radiationLoss, l.reservoirHeat,
            l.numericalGain, l.unaccounted, l.noImpulseEnergy, l.lastResidual]:
    w.putFloat(v)
  w.putU32(uint32(l.ineligibleSteps)); w.putU32(uint32(l.lastIterations)); w.putU32(uint32(l.solveFailures))
  w.putBool(l.lastConverged)
  var n = 0
  for s in wld.thermal.slots:
    if s.active and wld.arena.isAlive(s.handle): inc n
  w.putU32(uint32(n))
  for s in wld.thermal.slots:
    if not (s.active and wld.arena.isAlive(s.handle)): continue
    w.wrBodyHandle(s.handle)
    let m = s.material
    for v in [m.heatCapacity, m.conductivity, m.density, m.emissivity, m.convectionCoeff, m.youngsModulus,
              m.poisson, m.flatContactRadius, m.partitionWeight]:
      w.putFloat(v)
    w.putFloat(s.temperature)
    w.putFloat(s.pendingHeat)
  w.endChunk(tok)

proc decodeThermal[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                                limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  st.thermalAmbient = rdF64(sr, d)
  st.thermalEnvironment = rdBool(sr, d)
  var l = ThermalLedger()
  l.dissipationHeat = rdF64(sr, d); l.externalHeat = rdF64(sr, d); l.convectionLoss = rdF64(sr, d)
  l.radiationLoss = rdF64(sr, d); l.reservoirHeat = rdF64(sr, d); l.numericalGain = rdF64(sr, d)
  l.unaccounted = rdF64(sr, d); l.noImpulseEnergy = rdF64(sr, d); l.lastResidual = rdF64(sr, d)
  l.ineligibleSteps = int(rdU32(sr, d)); l.lastIterations = int(rdU32(sr, d)); l.solveFailures = int(rdU32(sr, d))
  l.lastConverged = rdBool(sr, d)
  st.thermalLedger = l
  let n = rdCount(sr, d, limits.maxBodies, 8 + 9 * sizeof(T) + 16)
  if not sr.ok(): return sr.err
  if not (isFiniteBits(st.thermalAmbient) and st.thermalAmbient >= 0.0): return seInconsistentState
  st.thermalSlots.setLen(0)
  for i in 0 ..< n:
    var slot = ThermalSlot[T](active: true)
    slot.handle = rdBodyHandle(sr, d)
    slot.material.heatCapacity = rdScalar[T](sr, d)
    slot.material.conductivity = rdScalar[T](sr, d)
    slot.material.density = rdScalar[T](sr, d)
    slot.material.emissivity = rdScalar[T](sr, d)
    slot.material.convectionCoeff = rdScalar[T](sr, d)
    slot.material.youngsModulus = rdScalar[T](sr, d)
    slot.material.poisson = rdScalar[T](sr, d)
    slot.material.flatContactRadius = rdScalar[T](sr, d)
    slot.material.partitionWeight = rdScalar[T](sr, d)
    slot.temperature = rdF64(sr, d)
    slot.pendingHeat = rdF64(sr, d)
    if not sr.ok(): return sr.err
    let m = slot.material
    if not (m.heatCapacity > T(0) and m.conductivity > T(0) and m.emissivity >= T(0) and m.emissivity <= T(1) and
            m.convectionCoeff >= T(0) and m.youngsModulus > T(0) and m.poisson >= T(0) and m.poisson < T(0.5) and
            m.flatContactRadius > T(0) and m.partitionWeight >= T(0) and m.density >= T(0) and
            slot.temperature > 0.0 and isFiniteBits(slot.temperature) and isFiniteBits(slot.pendingHeat)):
      return seInconsistentState
    for prev in st.thermalSlots:
      if prev.handle.index == slot.handle.index: return seInconsistentState
    st.thermalSlots.add(slot)
  sr.finishSpan()
