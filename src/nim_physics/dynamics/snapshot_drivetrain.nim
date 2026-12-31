## Slice 82 DRVT snapshot chunk. Present only when at least one vehicle has an enabled drivetrain.
## VEHI is unchanged. Every field is written, including ledger accumulators, shift timers and
## per-wheel scratch, so a round trip reproduces the in-memory drivetrain exactly.

proc dvPut[A](w: var cgCodec.BinWriter; a: A) =
  when A is float32 or A is float64:
    w.putFloat(a)
  elif A is bool:
    w.putBool(a)
  elif A is enum:
    w.putU8(uint8(ord(a)))
  elif A is int32:
    w.putI32(a)
  elif A is int64:
    let bits = cast[uint64](a)
    w.putU32(uint32(bits and 0xFFFF_FFFF'u64))
    w.putU32(uint32(bits shr 32))
  elif A is array:
    for i in 0 ..< a.len: dvPut(w, a[i])
  elif A is object:
    for name, value in a.fieldPairs:
      dvPut(w, value)
  else:
    {.error: "unsupported DRVT snapshot field".}

proc dvGet[A](sr: var SnapReader; d: openArray[byte]; a: var A) =
  when A is float32 or A is float64:
    a = rdScalar[A](sr, d)
    if sr.ok() and not isFiniteBits(a): sr.fail(seInconsistentState)
  elif A is bool:
    a = rdBool(sr, d)
  elif A is enum:
    a = rdEnum[A](sr, d)
  elif A is int32:
    a = rdI32(sr, d)
  elif A is int64:
    let lo = uint64(rdU32(sr, d))
    let hi = uint64(rdU32(sr, d))
    a = cast[int64](lo or (hi shl 32))
  elif A is array:
    for i in 0 ..< a.len:
      dvGet(sr, d, a[i])
      if not sr.ok(): return
  elif A is object:
    for name, value in a.fieldPairs:
      dvGet(sr, d, value)
      if not sr.ok(): return
  else:
    {.error: "unsupported DRVT snapshot field".}

proc encodeDrivetrain[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagDrvt)
  w.putU32(1'u32)
  var n = 0
  for vi in 0 ..< wld.vehicleSystem.vehicles.len:
    if wld.vehicleSystem.vehicles[vi].drivetrain.enabled: inc n
  w.putU32(uint32(n))
  for vi in 0 ..< wld.vehicleSystem.vehicles.len:
    if wld.vehicleSystem.vehicles[vi].drivetrain.enabled:
      w.putU32(uint32(vi))
      dvPut(w, wld.vehicleSystem.vehicles[vi].drivetrain)
  w.endChunk(tok)

proc decodeDrivetrain[T: SomeFloat](d: openArray[byte]; sp: ChunkSpan; st: var SnapshotStage[T];
                                   limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(sp)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  if ssVehicle notin st.subsystems: return seInconsistentState
  let n = rdCount(sr, d, st.vehicle.vehicles.len, 5)
  if not sr.ok(): return sr.err
  if n == 0: return seInconsistentState
  var previous = -1
  for k in 0 ..< n:
    let idx = int(rdU32(sr, d))
    if not sr.ok(): return sr.err
    if idx <= previous or idx >= st.vehicle.vehicles.len: return seInconsistentState
    previous = idx
    var dt: Drivetrain[T]
    dvGet(sr, d, dt)
    if not sr.ok(): return sr.err
    if not dt.enabled: return seInconsistentState
    if validateDrivetrain(st.vehicle.vehicles[idx], dt) != dtOk: return seInconsistentState
    let s = dt.state
    if s.gear < -1 or s.gear > dt.transmission.gearCount or
       s.pendingGear < -1 or s.pendingGear > dt.transmission.gearCount or
       s.clutchU < T(0) or s.clutchU > T(1) or
       s.switchLeft < T(0) or s.releaseLeft < T(0) or s.latencyLeft < T(0) or
       dt.heldViolations < 0:
      return seInconsistentState
    st.vehicle.vehicles[idx].drivetrain = dt
  sr.finishSpan()
