## Slice 76 HYDR snapshot chunk (hydroelastic materials), included by snapshot.nim. Patches and soft rows
## are rebuilt from geometry every step, so the materials are the whole hydroelastic state.
proc encodeHydro[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagHydr)
  w.putU32(1'u32)
  var n = 0
  for s in wld.hydro.slots:
    if s.active and wld.arena.isAlive(s.handle): inc n
  w.putU32(uint32(n))
  for s in wld.hydro.slots:
    if not (s.active and wld.arena.isAlive(s.handle)): continue
    w.wrBodyHandle(s.handle)
    w.putFloat(s.material.modulus)
    w.putFloat(s.material.dissipation)
    w.putFloat(s.material.friction)
    w.putBool(s.material.rigid)
    w.putU32(uint32(s.material.resolution))
  w.endChunk(tok)

proc decodeHydro[T: SomeFloat](d: openArray[byte]; s: ChunkSpan; st: var SnapshotStage[T];
                              limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(s)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  let n = rdCount(sr, d, limits.maxBodies, 8 + 3 * sizeof(T) + 1 + 4)
  if not sr.ok(): return sr.err
  st.hydroSlots.setLen(0)
  for i in 0 ..< n:
    var slot = HydroSlot[T](active: true)
    slot.handle = rdBodyHandle(sr, d)
    slot.material.modulus = rdScalar[T](sr, d)
    slot.material.dissipation = rdScalar[T](sr, d)
    slot.material.friction = rdScalar[T](sr, d)
    slot.material.rigid = rdBool(sr, d)
    slot.material.resolution = int(rdU32(sr, d))
    if not sr.ok(): return sr.err
    let m = slot.material
    if not (m.dissipation >= T(0) and m.friction >= T(0)) or (not m.rigid and not (m.modulus > T(0))) or
        m.resolution < 1 or m.resolution > 128 or not isFiniteBits(m.modulus) or
        not isFiniteBits(m.dissipation) or not isFiniteBits(m.friction):
      return seInconsistentState
    for prev in st.hydroSlots:
      if prev.handle.index == slot.handle.index: return seInconsistentState
    st.hydroSlots.add(slot)
  sr.finishSpan()
