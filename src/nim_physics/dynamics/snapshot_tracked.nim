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
      when name != "mzLateral" and name != "plantedLateralScale" and name != "yawControl" and name != "yawDamperTorque":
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
      when name != "mzLateral" and name != "plantedLateralScale" and name != "yawControl" and name != "yawDamperTorque":
        tvGet(sr, d, value)
        if not sr.ok(): return
  else:
    {.error: "unsupported TRKV snapshot field".}

proc encodeTracked[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagTrkv)
  w.putU32(2'u32)
  tvPut(w, wld.trackedSystem)
  w.putU32(uint32(wld.trackedSystem.vehicles.len))
  for vi in 0 ..< wld.trackedSystem.vehicles.len:
    let c = unsafeAddr wld.trackedSystem.vehicles[vi].yawControl
    tvPut(w, c[].soilResponseCode)
    tvPut(w, trackedYawFlags(c[]))
    tvPut(w, c[].yawDamperZeta)
    tvPut(w, c[].filters[0].lateral)
    tvPut(w, c[].filters[0].longitudinal)
    tvPut(w, c[].filters[1].lateral)
    tvPut(w, c[].ledgerCorrection)
  w.endChunk(tok)

proc decodeTracked[T: SomeFloat](d: openArray[byte]; sp: ChunkSpan; st: var SnapshotStage[T];
                                limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(sp)
  let version = rdU32(sr, d)
  if version != 1'u32 and version != 2'u32:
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

  if version == 1'u32:
    for vi in 0 ..< sys.vehicles.len:
      sys.vehicles[vi].yawControl = TrackedYawControl[T](soilResponseCode: 1'u8,
        yawDamperZeta: T(0.5), yawDampingConfigured: true, hasAdvanced: true)
  else:
    let count = rdU32(sr, d)
    if not sr.ok(): return seInconsistentState
    if int(count) != sys.vehicles.len: return seInconsistentState
    for vi in 0 ..< sys.vehicles.len:
      let c = addr sys.vehicles[vi].yawControl
      c[].soilResponseCode = rdU8(sr, d)
      let flags = rdU8(sr, d)
      c[].yawDampingConfigured = (flags and 1'u8) != 0
      c[].hasAdvanced = (flags and 2'u8) != 0
      tvGet(sr, d, c[].yawDamperZeta)
      tvGet(sr, d, c[].filters[0].lateral)
      tvGet(sr, d, c[].filters[0].longitudinal)
      tvGet(sr, d, c[].filters[1].lateral)
      tvGet(sr, d, c[].ledgerCorrection)
      c[].filters[1].longitudinal = T(0)
      if not sr.ok(): return seInconsistentState
      if c[].soilResponseCode > 1'u8 or (flags and 0xFC'u8) != 0 or
         not c[].yawDampingConfigured or c[].yawDamperZeta < T(0):
        return seInconsistentState
      if c[].soilResponseCode == 1'u8:
        if c[].yawDamperZeta != T(0.5): return seInconsistentState
        for side in 0 .. 1:
          if c[].filters[side].lateral != T(0) or c[].filters[side].longitudinal != T(0):
            return seInconsistentState
        for x in c[].ledgerCorrection:
          if x != 0.0: return seInconsistentState
      else:
        for side in 0 .. 1:
          let ring = unsafeAddr sys.vehicles[vi].states[side].ring
          if ring[].phase != T(0) or ring[].transitions != 0:
            return seInconsistentState
  let fin = sr.finishSpan()
  if fin != seOk: return seInconsistentState
  for vi in 0 ..< sys.vehicles.len:
    for side in 0 .. 1:
      sys.vehicles[vi].states[side].mzLateral = T(0)
      sys.vehicles[vi].states[side].yawDamperTorque = T(0)
    allocateTrackedYawBuffers(sys.vehicles[vi])
  st.tracked = move(sys)
  seOk
