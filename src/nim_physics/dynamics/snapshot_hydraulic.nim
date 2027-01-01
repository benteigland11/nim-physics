## Slice 86 HCYL snapshot chunk: hydraulic cylinders and valves.
## The spec freeze called this HYDR, but HYDR was already assigned to hydroelastic
## materials in Slice 76. HCYL keeps existing snapshots and that chunk unambiguous.
## Reuses the generic field codec of snapshot_tracked.nim. Island partitions are
## scratch rebuilt every frame and are not stored.

proc encodeHydraulics[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagHcyl)
  let ptrSystem = unsafeAddr wld.hydraulicSystemView()
  var slots = ptrSystem[].slots
  for r in slots.mitems:
    r.island = -1'i32 # canonical value; the parallel path rebuilds the partition
  w.putU32(1'u32)
  tvPut(w, slots)
  tvPut(w, ptrSystem[].free)
  w.putU32(uint32(ptrSystem[].liveCount))
  w.endChunk(tok)

proc decodeHydraulics[T: SomeFloat](d: openArray[byte]; sp: ChunkSpan; st: var SnapshotStage[T];
                                   limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(sp)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  var sys: HydraulicSystem[T]
  tvGet(sr, d, sys.slots)
  if not sr.ok(): return sr.err
  tvGet(sr, d, sys.free)
  if not sr.ok(): return sr.err
  sys.liveCount = int(rdU32(sr, d))
  if not sr.ok(): return sr.err
  if sys.slots.len == 0: return seInconsistentState
  var live = 0
  for i in 0 ..< sys.slots.len:
    template r: untyped = sys.slots[i]
    if not r.alive: continue
    inc live
    try:
      validateHydraulic(r.def, r.valve, r.supply)
    except HydraulicError:
      return seInconsistentState
    if r.command < T(-1) or r.command > T(1): return seInconsistentState
    # Mounts destroyed since the last frame are removed at the start of the next frame.
    if r.ia < -1 or r.ib < -1: return seInconsistentState
    if int(r.ia) >= st.arenaStates.len and r.ia >= 0: return seInconsistentState
    if int(r.ib) >= st.arenaStates.len and r.ib >= 0: return seInconsistentState
  var seen = newSeq[bool](sys.slots.len)
  for f in sys.free:
    if int(f) >= sys.slots.len or seen[int(f)] or sys.slots[int(f)].alive:
      return seInconsistentState
    seen[int(f)] = true
  if live != sys.liveCount or sys.free.len != sys.slots.len - live:
    return seInconsistentState
  st.hydraulics = move(sys)
  sr.finishSpan()
