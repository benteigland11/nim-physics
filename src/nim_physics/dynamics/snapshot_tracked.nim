## Slice 84 TRKV snapshot chunk. Present only when the tracked system is active.

proc tvPut[A](w: var cgCodec.BinWriter; a: A) =
  when A is float32 or A is float64:
    w.putFloat(a)
  elif A is bool:
    w.putBool(a)
  elif A is int8 or A is uint8:
    w.putU8(cast[uint8](a))
  elif A is uint32:
    w.putU32(a)
  elif A is int32:
    w.putI32(a)
  elif A is int or A is int64:
    w.putU64(cast[uint64](int64(a)))
  elif A is seq:
    w.putU32(uint32(a.len))
    for i in 0 ..< a.len: tvPut(w, a[i])
  elif A is array:
    for i in 0 ..< a.len: tvPut(w, a[i])
  elif A is object:
    for name, value in a.fieldPairs:
      # Slice 85 report-only / test-fault fields are not part of the TRKV v1 layout.
      when name != "mzLateral" and name != "plantedLateralScale":
        tvPut(w, value)
  else:
    {.error: "unsupported TRKV snapshot field".}

proc tvGet[A](sr: var SnapReader; d: openArray[byte]; a: var A) =
  when A is float32 or A is float64:
    a = rdScalar[A](sr, d)
    if sr.ok() and not isFiniteBits(a): sr.fail(seInconsistentState)
  elif A is bool:
    a = rdBool(sr, d)
  elif A is int8 or A is uint8:
    let v = rdU8(sr, d)
    a = cast[A](v)
  elif A is uint32:
    a = rdU32(sr, d)
  elif A is int32:
    a = rdI32(sr, d)
  elif A is int or A is int64:
    let v = cast[int64](rdU64(sr, d))
    a = A(v)
  elif A is seq:
    let n = rdCount(sr, d, 100_000, 1)
    if not sr.ok(): return
    a = newSeq[type(a[0])](n)
    for i in 0 ..< n:
      tvGet(sr, d, a[i])
      if not sr.ok(): return
  elif A is array:
    for i in 0 ..< a.len:
      tvGet(sr, d, a[i])
      if not sr.ok(): return
  elif A is object:
    for name, value in a.fieldPairs:
      when name != "mzLateral" and name != "plantedLateralScale":
        tvGet(sr, d, value)
        if not sr.ok(): return
  else:
    {.error: "unsupported TRKV snapshot field".}

proc encodeTracked[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagTrkv)
  w.putU32(1'u32)
  tvPut(w, wld.trackedSystem)
  w.endChunk(tok)

proc decodeTracked[T: SomeFloat](d: openArray[byte]; sp: ChunkSpan; st: var SnapshotStage[T];
                                limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(sp)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  var sys: TrackedSystem[T]
  tvGet(sr, d, sys)
  if not sr.ok(): return sr.err
  if sys.vehicles.len == 0: return seInconsistentState
  for vi in 0 ..< sys.vehicles.len:
    let v = unsafeAddr sys.vehicles[vi]
    if validateTrackedVehicle(v[]) != "": return seInconsistentState
    for side in 0 .. 1:
      let c = unsafeAddr v[].tracks[side]
      let s = unsafeAddr v[].states[side]
      let nw = c[].roadWheels.len
      let n = s[].ring.n
      if n < 1 or n > 10000: return seInconsistentState
      if s[].ring.length != c[].patchLength or s[].ring.width != c[].width or
         s[].ring.pitch <= T(0) or s[].ring.phase < T(0) or s[].ring.phase >= s[].ring.pitch:
        return seInconsistentState
      if s[].ring.jx.len != n or s[].ring.jy.len != n or s[].shoePressure.len != n:
        return seInconsistentState
      if s[].wheelComp.len != nw or s[].wheelCompVel.len != nw or s[].wheelLoad.len != nw or
         s[].wheelContact.len != nw or s[].wheelGround.len != nw or s[].wheelPoint.len != nw or
         s[].wheelNormal.len != nw or s[].reactionF.len != nw or s[].reactionT.len != nw:
        return seInconsistentState
    for x in [v[].controls.brakeLeft, v[].controls.brakeRight]:
      if x < T(0) or x > T(1): return seInconsistentState
  st.tracked = move(sys)
  sr.finishSpan()
