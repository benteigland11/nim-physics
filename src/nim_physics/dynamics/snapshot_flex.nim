## Slice 88 FLXB v1 snapshot chunk. Precomputed modes and invariants are rebuilt
## deterministically from each beam definition.

type
  FlexSnapshotSlot[T: SomeFloat] = object
    alive*: bool
    gen*: uint32
    def*: FlexBeamDef[T]
    state*: FlexState[T]

proc encodeFlex[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagFlxb)
  let sys = unsafeAddr wld.flexSystemView()
  w.putU32(1'u32)
  w.putU32(uint32(sys.slots.len))
  for i in 0 ..< sys.slots.len:
    let s = unsafeAddr sys.slots[i]
    tvPut(w, s.alive)
    tvPut(w, s.gen)
    if s.alive:
      tvPut(w, s.body.def)
      tvPut(w, s.body.state)
  w.putU32(uint32(sys.liveCount))
  w.putU32(sys.couplingWarnings)
  w.endChunk(tok)

proc decodeFlex[T: SomeFloat](d: openArray[byte]; sp: ChunkSpan; st: var SnapshotStage[T];
                             limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(sp)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  let n = int(rdCount(sr, d, min(limits.maxSlots, 100_000), 1))
  if not sr.ok(): return sr.err
  if n == 0: return seInconsistentState
  var sys: FlexSystem[T]
  sys.slots = newSeq[FlexSlot[T]](n)
  var live = 0
  for i in 0 ..< n:
    var alive: bool
    tvGet(sr, d, alive)
    tvGet(sr, d, sys.slots[i].gen)
    if not sr.ok(): return sr.err
    if sys.slots[i].gen == 0: return seInconsistentState
    sys.slots[i].alive = alive
    if alive:
      var def: FlexBeamDef[T]
      var state: FlexState[T]
      tvGet(sr, d, def)
      if not sr.ok(): return sr.err
      tvGet(sr, d, state)
      if not sr.ok(): return sr.err
      if def.modes < 1 or def.modes > MaxFlexModes: return seInconsistentState
      let m = def.modes
      if state.q.len != m or state.qd.len != m or state.qdd.len != m or
         state.loads.len != m or state.prevForces.len != 5*m:
        return seInconsistentState
      var found = false
      for b in 0 ..< st.arenaSims.len:
        if packBodyHandle(st.arenaSims[b].handle) == packBodyHandle(def.host):
          found = true
          break
      if not found: return seInconsistentState
      try:
        sys.slots[i].body = initFlexBody(def)
      except ValueError:
        return seInconsistentState
      sys.slots[i].body.state = move(state)
      inc live
  sys.liveCount = int(rdU32(sr, d))
  sys.couplingWarnings = rdU32(sr, d)
  if not sr.ok(): return sr.err
  if sys.liveCount != live: return seInconsistentState
  sys.capture = newSeq[FlexCapture[T]](n)
  st.flex = move(sys)
  sr.finishSpan()
