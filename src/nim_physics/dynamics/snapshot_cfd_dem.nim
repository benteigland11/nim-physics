## Slice 80 CFDM snapshot chunk. Present only when a CFD-DEM coupling exists.
## Because stand-alone Eulerian fluids have no separate snapshot chunk, this section also
## stores the Eulerian fluids of the coupled world, followed by each coupling's
## configuration, current void fraction and previous-substep void fraction.

proc cdPut[A](w: var cgCodec.BinWriter; a: A) =
  when A is float32 or A is float64:
    w.putFloat(a)
  elif A is bool:
    w.putBool(a)
  elif A is enum:
    w.putU8(uint8(ord(a)))
  elif A is int or A is int32:
    w.putI32(int32(a))
  elif A is uint8:
    w.putU8(a)
  elif A is array or A is seq:
    for i in 0 ..< a.len: cdPut(w, a[i])
  elif A is object:
    for name, value in a.fieldPairs:
      cdPut(w, value)
  else:
    {.error: "unsupported CFDM snapshot field".}

proc cdGet[A](sr: var SnapReader; d: openArray[byte]; a: var A) =
  when A is float32 or A is float64:
    a = rdScalar[A](sr, d)
    if sr.ok() and not isFiniteBits(a): sr.fail(seInconsistentState)
  elif A is bool:
    a = rdBool(sr, d)
  elif A is enum:
    a = rdEnum[A](sr, d)
  elif A is int or A is int32:
    a = A(rdI32(sr, d))
  elif A is uint8:
    a = rdU8(sr, d)
  elif A is array or A is seq:
    for i in 0 ..< a.len:
      cdGet(sr, d, a[i])
      if not sr.ok(): return
  elif A is object:
    for name, value in a.fieldPairs:
      cdGet(sr, d, value)
      if not sr.ok(): return
  else:
    {.error: "unsupported CFDM snapshot field".}

proc encodeCfdDem[T: SomeFloat](wld: PhysicsWorld[T]; w: var cgCodec.BinWriter) =
  let tok = w.beginChunk(TagCfdm)
  w.putU32(1'u32)
  w.putU32(uint32(wld.eulerianFluids.len))
  for f in wld.eulerianFluids:
    cdPut(w, f.cfg)
    cdPut(w, f.u); cdPut(w, f.v); cdPut(w, f.w); cdPut(w, f.p)
    cdPut(w, f.density); cdPut(w, f.temperature)
    cdPut(w, f.cellKind); cdPut(w, f.solidVel)
    cdPut(w, f.userCellKind); cdPut(w, f.userSolidVel)
    cdPut(w, f.stats)
    cdPut(w, f.time)
  w.putU32(uint32(wld.cfdDemLinks.len))
  for link in wld.cfdDemLinks:
    template s: untyped = wld.eulerianFluids[int(link)].porous[0]
    w.putI32(s.granular)
    w.putI32(s.fluid)
    cdPut(w, s.cfg)
    cdPut(w, s.eps)
    cdPut(w, s.epsPrev)
    cdPut(w, s.stats)
    w.putBool(s.pressureValid)
    cdPut(w, s.solidDensity)
    cdPut(w, s.meanPressureGrad)
    w.putU32(uint32(s.contactAccel.len))
    cdPut(w, s.contactAccel)
  w.endChunk(tok)

proc decodeCfdDem[T: SomeFloat](d: openArray[byte]; sp: ChunkSpan; st: var SnapshotStage[T];
                               limits: SnapshotLimits): SnapshotError =
  var sr: SnapReader
  sr.enterSpan(sp)
  let version = rdU32(sr, d)
  if version != 1'u32:
    if not sr.ok(): return sr.err
    return seUnsupportedVersion
  st.cfdFluids.setLen(0)
  st.cfdLinks.setLen(0)
  let nf = rdCount(sr, d, limits.maxBodies, 1)
  if not sr.ok(): return sr.err
  for fi in 0 ..< nf:
    var cfg: EulerianConfig[T]
    cdGet(sr, d, cfg)
    if not sr.ok(): return sr.err
    if cfg.nx < 1 or cfg.ny < 1 or cfg.nz < 1: return seInconsistentState
    # Bound the allocation by the bytes remaining in this chunk.
    let nx = int64(cfg.nx)
    let ny = int64(cfg.ny)
    let nz = int64(cfg.nz)
    let limit = int64(sr.r.remaining)
    if nx > limit or ny > limit or nz > limit or nx * ny > limit or nx * ny * nz > limit:
      return seLimitExceeded
    var f: EulerianFluid[T]
    try:
      f = initEulerianFluid(cfg)
    except ValueError:
      return seInconsistentState
    cdGet(sr, d, f.u); cdGet(sr, d, f.v); cdGet(sr, d, f.w); cdGet(sr, d, f.p)
    cdGet(sr, d, f.density); cdGet(sr, d, f.temperature)
    cdGet(sr, d, f.cellKind); cdGet(sr, d, f.solidVel)
    cdGet(sr, d, f.userCellKind); cdGet(sr, d, f.userSolidVel)
    cdGet(sr, d, f.stats)
    cdGet(sr, d, f.time)
    if not sr.ok(): return sr.err
    for c in 0 ..< f.cellKind.len:
      if f.cellKind[c] > 2'u8 or f.userCellKind[c] > 2'u8: return seInconsistentState
    st.cfdFluids.add(move f)
  let nc = rdCount(sr, d, nf, 16)
  if not sr.ok(): return sr.err
  if nc == 0: return seInconsistentState
  for ci in 0 ..< nc:
    let gi = rdI32(sr, d)
    let fi = rdI32(sr, d)
    var cfg: CfdDemConfig[T]
    cdGet(sr, d, cfg)
    if not sr.ok(): return sr.err
    if gi < 0 or int(gi) >= st.granularSystems.len or fi < 0 or int(fi) >= nf:
      return seInconsistentState
    template f: untyped = st.cfdFluids[int(fi)]
    if f.porous.len > 0: return seInconsistentState
    for other in st.cfdFluids:
      if other.porous.len > 0 and other.porous[0].granular == gi: return seInconsistentState
    if cfdDemConfigError(cfg, f.cfg.fluidDensity, f.cfg.nu).len > 0: return seInconsistentState
    var s = initCfdDemState[T, EulerianFluid[T]](f, gi, fi, cfg)
    cdGet(sr, d, s.eps)
    cdGet(sr, d, s.epsPrev)
    cdGet(sr, d, s.stats)
    s.pressureValid = rdBool(sr, d)
    cdGet(sr, d, s.solidDensity)
    cdGet(sr, d, s.meanPressureGrad)
    if not sr.ok(): return sr.err
    let nContact = int(rdCount(sr, d, int(sr.r.remaining), 1))
    if not sr.ok(): return sr.err
    if nContact != st.granularSystems[gi].pos.len: return seInconsistentState
    s.contactAccel = newSeq[Vec3[T]](nContact)
    cdGet(sr, d, s.contactAccel)
    if not sr.ok(): return sr.err
    s.fluidAccel = newSeq[Vec3[T]](nContact)
    s.grainStart = newSeq[Vec3[T]](nContact)
    s.cycleVel = newSeq[Vec3[T]](nContact)
    s.exchangeSlip = newSeq[Vec3[T]](nContact)
    s.exchangeSeen = newSeq[bool](nContact)
    for c in 0 ..< s.eps.len:
      if s.eps[c] < cfg.epsMin or s.eps[c] > T(1) or
         s.epsPrev[c] < cfg.epsMin or s.epsPrev[c] > T(1):
        return seInconsistentState
    s.updateFaceEps(f)
    f.porous.add(move s)
    st.cfdLinks.add(fi)
  sr.finishSpan()
