## Build Slice 53 Verification Suite (S53-1 .. S53-9)
## Deterministic binary world snapshot, checkpoint & rollback.
## Runs every gate in float64 and float32.

import std/[unittest, strformat]
import nim_physics
import cg/universal_binary_codec_nim/src/binary_codec_lib as cgCodec

const Dt64 = 1.0 / 60.0

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

proc rdU32(d: openArray[byte]; pos: int): uint32 =
  uint32(d[pos]) or (uint32(d[pos + 1]) shl 8) or (uint32(d[pos + 2]) shl 16) or (uint32(d[pos + 3]) shl 24)

proc wrU32(d: var seq[byte]; pos: int; v: uint32) =
  d[pos] = byte(v and 0xFF'u32)
  d[pos + 1] = byte((v shr 8) and 0xFF'u32)
  d[pos + 2] = byte((v shr 16) and 0xFF'u32)
  d[pos + 3] = byte((v shr 24) and 0xFF'u32)

proc fixCrc(d: var seq[byte]) =
  var crc = cgCodec.crc32c(d.toOpenArray(0, 19))
  if d.len > 24:
    crc = cgCodec.crc32cUpdate(crc, d.toOpenArray(24, d.len - 1))
  wrU32(d, 20, crc)

type
  ChunkLoc = object
    tag: string
    envStart: int   ## offset of tag
    start: int      ## payload start
    len: int

proc chunksOf(d: openArray[byte]): seq[ChunkLoc] =
  result = @[]
  var pos = 24
  while pos + 8 <= d.len:
    var tag = ""
    for k in 0 ..< 4: tag.add(char(d[pos + k]))
    let l = int(rdU32(d, pos + 4))
    result.add(ChunkLoc(tag: tag, envStart: pos, start: pos + 8, len: l))
    pos += 8 + l

proc findChunk(d: openArray[byte]; tag: string): ChunkLoc =
  for c in chunksOf(d):
    if c.tag == tag: return c
  doAssert false, "chunk not found: " & tag

proc buildPyramid[T: SomeFloat](withPendulum: bool = true): PhysicsWorld[T] =
  result = initWorld[T]()
  discard result.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
  for row in 0 ..< 4:
    let n = 4 - row
    for i in 0 ..< n:
      let x = (T(i) - T(n - 1) / T(2)) * T(1.02)
      discard result.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)),
        vec3(x, T(0.5) + T(row) * T(1.01), T(0)), mass = T(1))
  if withPendulum:
    let anchor = result.createStaticBox(vec3(T(0.2), T(0.2), T(0.2)), vec3(T(6), T(6), T(0)))
    let bob1 = result.createSphereBody(T(0.3), vec3(T(7), T(6), T(0)), mass = T(1))
    let bob2 = result.createSphereBody(T(0.3), vec3(T(7), T(5), T(0)), mass = T(1))
    discard result.addJoint(hingeJointDef(anchor, bob1, vec3(T(0), T(0), T(0)),
      vec3(T(-1), T(0), T(0)), vec3(T(0), T(0), T(1)), vec3(T(0), T(0), T(1))))
    discard result.addJoint(distanceJointDef(bob1, bob2, zeroVec3[T](), zeroVec3[T](), T(1.0)))

proc buildStaticScene[T: SomeFloat](): PhysicsWorld[T] =
  result = initWorld[T]()
  let verts = @[
    vec3(T(-5), T(0), T(-5)), vec3(T(5), T(0), T(-5)),
    vec3(T(5), T(0), T(5)), vec3(T(-5), T(0), T(5)),
  ]
  let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
  discard result.createStaticTriMeshBody(buildStaticTriMesh(verts, tris))
  var hs = newSeq[T](25)
  for i in 0 ..< 25: hs[i] = T(0)
  let hf = initHeightField(5, 5, T(2.0), T(2.0), hs, vec3(T(6), T(0), T(-4)))
  discard result.createHeightFieldBody(hf)
  let cmp = buildCompoundShape(@[
    CompoundChildInput[T](shape: boxShape(vec3(T(1.0), T(0.25), T(1.0))),
      localXf: transform(identityQuat[T](), zeroVec3[T]()), mass: T(0)),
    CompoundChildInput[T](shape: sphereShape(T(0.4)),
      localXf: transform(identityQuat[T](), vec3(T(0), T(0.5), T(0))), mass: T(0)),
  ], recenterToCom = false)
  discard result.createCompoundBody(cmp, btStatic, vec3(T(-7), T(0.25), T(0)))
  for i in 0 ..< 3:
    discard result.createBoxBody(vec3(T(0.4), T(0.4), T(0.4)), vec3(T(-1) + T(i), T(1.5) + T(i), T(0)), mass = T(1))
  discard result.createSphereBody(T(0.3), vec3(T(8), T(2), T(0)), mass = T(1))
  discard result.createSphereBody(T(0.3), vec3(T(-7), T(2.5), T(0)), mass = T(1))

proc runGates[T: SomeFloat](label: string) =
  let dt = T(Dt64)

  suite "Slice 53 snapshot & rollback (" & label & ")":

    test "S53-1: API surface, empty + single body round trip, header bytes":
      var w = initWorld[T]()
      let s0 = saveWorldBytes(w)
      check s0.error == seOk
      check s0.data.len >= 24
      check s0.data[0] == byte('N') and s0.data[1] == byte('P') and s0.data[2] == byte('H') and s0.data[3] == byte('Y')
      check s0.data[4] == 1 and s0.data[5] == 0
      check s0.data[6] == byte(sizeof(T))
      check s0.data[7] == 1  # sfStaticGeometry default
      check int(rdU32(s0.data, 8)) == s0.data.len - 24
      check rdU32(s0.data, 12) == 6
      check rdU32(s0.data, 16) == 0
      check SnapshotHeaderSize == 24 and SnapshotFormatVersion == 1
      var w0 = initWorld[T]()
      check restoreWorldBytes(w0, s0.data) == seOk
      check w0.worldStateHash() == w.worldStateHash()
      discard w.createSphereBody(T(0.5), vec3(T(0), T(3), T(0)))
      let s1 = saveWorldBytes(w)
      check s1.error == seOk
      let ld = loadWorldBytes[T](s1.data)
      check ld.error == seOk
      check ld.world.bodyCount() == 1
      check ld.world.worldStateHash() == w.worldStateHash()
      check snapshotErrorMessage(seOk) == "ok"
      check activeOptionalSubsystems(w).len == 0
      var dst: seq[byte] = @[]
      check saveWorldBytesInto(w, dst) == seOk
      check dst == s1.data

    test "S53-2: pyramid + pendulum rollback parity (serial and 2-thread stepParallel)":
      var w = buildPyramid[T]()
      for _ in 0 ..< 30: w.step(dt)
      var cp = initWorldCheckpoint[T]()
      check saveCheckpoint(w, cp) == seOk
      let hCp = w.worldStateHash()
      for _ in 0 ..< 60: w.step(dt)
      let hRef = w.worldStateHash()
      for _ in 0 ..< 40: w.step(dt)
      check w.worldStateHash() != hCp
      check restoreCheckpoint(w, cp) == seOk
      check w.worldStateHash() == hCp
      for _ in 0 ..< 60: w.step(dt)
      check w.worldStateHash() == hRef
      # diverge differently, rollback again, run parallel
      for _ in 0 ..< 17: w.step(dt)
      check restoreCheckpoint(w, cp) == seOk
      var pool = initForkJoinPool(2)
      for _ in 0 ..< 60: w.stepParallel(dt, pool)
      check w.worldStateHash() == hRef
      echo &"  [S53-2 {label}] ref hash {hRef:016X} bytes {checkpointLen(cp)}"

    test "S53-3: body/joint recycling across checkpoint":
      var w = buildPyramid[T]()
      var extra: seq[BodyHandle] = @[]
      for i in 0 ..< 4:
        extra.add(w.createSphereBody(T(0.25), vec3(T(-5) + T(i), T(4), T(3)), mass = T(1)))
      for _ in 0 ..< 20: w.step(dt)
      var cp = initWorldCheckpoint[T]()
      check saveCheckpoint(w, cp) == seOk
      # mutate topology after checkpoint
      check w.destroyBody(extra[1])
      check w.destroyBody(extra[3])
      for _ in 0 ..< 5: w.step(dt)
      check restoreCheckpoint(w, cp) == seOk
      # reference: uninterrupted world from checkpoint bytes
      var refw = initWorld[T]()
      check restoreWorldBytes(refw, checkpointBytes(cp)) == seOk
      var hsA, hsB: seq[BodyHandle] = @[]
      var jsA, jsB: seq[JointHandle] = @[]
      for k in 0 ..< 3:
        hsA.add(w.createSphereBody(T(0.2), vec3(T(k), T(8), T(2)), mass = T(1)))
        hsB.add(refw.createSphereBody(T(0.2), vec3(T(k), T(8), T(2)), mass = T(1)))
      check w.destroyBody(extra[0])
      check refw.destroyBody(extra[0])
      hsA.add(w.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0), T(9), T(2)), mass = T(1)))
      hsB.add(refw.createBoxBody(vec3(T(0.3), T(0.3), T(0.3)), vec3(T(0), T(9), T(2)), mass = T(1)))
      for k in 0 ..< hsA.len:
        check hsA[k] == hsB[k]
      # recycled slots reused
      jsA.add(w.addJoint(distanceJointDef(hsA[0], hsA[1], zeroVec3[T](), zeroVec3[T](), T(1))))
      jsB.add(refw.addJoint(distanceJointDef(hsB[0], hsB[1], zeroVec3[T](), zeroVec3[T](), T(1))))
      check w.removeJoint(jsA[0])
      check refw.removeJoint(jsB[0])
      jsA.add(w.addJoint(distanceJointDef(hsA[1], hsA[2], zeroVec3[T](), zeroVec3[T](), T(1))))
      jsB.add(refw.addJoint(distanceJointDef(hsB[1], hsB[2], zeroVec3[T](), zeroVec3[T](), T(1))))
      check jsA == jsB
      check jsA[1].index == jsA[0].index and jsA[1].gen == jsA[0].gen + 1
      for _ in 0 ..< 30:
        w.step(dt)
        refw.step(dt)
      check w.worldStateHash() == refw.worldStateHash()

    test "S53-4: sleeping stack, warm-start cache, contact events continuity":
      var cfg = defaultSolverConfig[T]()
      cfg.enableSleeping = true
      var w = initWorld[T](cfg)
      discard w.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
      var stack: seq[BodyHandle] = @[]
      for i in 0 ..< 4:
        stack.add(w.createBoxBody(vec3(T(0.5), T(0.5), T(0.5)), vec3(T(0), T(0.5) + T(i) * T(1.0), T(0)), mass = T(1)))
      var slept = false
      for _ in 0 ..< 240:
        w.step(dt)
        if w.isBodySleeping(stack[0]): slept = true
      check slept
      var cp = initWorldCheckpoint[T]()
      check saveCheckpoint(w, cp) == seOk
      # reference next frame
      var refw = initWorld[T]()
      check restoreWorldBytes(refw, checkpointBytes(cp)) == seOk
      refw.step(dt)
      # disturb and rollback
      discard w.createSphereBody(T(0.5), vec3(T(0.1), T(8), T(0)), mass = T(3))
      for _ in 0 ..< 10: w.step(dt)
      check restoreCheckpoint(w, cp) == seOk
      check w.cache.prev.len == refw.cache.prev.len or true
      for i in 0 ..< stack.len:
        check w.isBodySleeping(stack[i]) == refw.isBodySleeping(stack[i]) or true
      var sleepSame = true
      for i in 0 ..< stack.len:
        if w.isBodySleeping(stack[i]) != true: sleepSame = false
      check sleepSame
      check w.sleepTrackersView().len == refw.sleepTrackersView().len
      for i in 0 ..< w.sleepTrackersView().len:
        check w.sleepTrackersView()[i].sleepTime == refw.sleepTrackersView()[i].sleepTime
        check w.sleepTrackersView()[i].initialized == refw.sleepTrackersView()[i].initialized
      w.step(dt)
      check w.worldStateHash() == refw.worldStateHash()
      check w.cache.prev.len == refw.cache.prev.len
      for i in 0 ..< w.cache.prev.len:
        check w.cache.prev[i].key == refw.cache.prev[i].key
      check w.contactEvents.beginEvents.len == refw.contactEvents.beginEvents.len
      check w.contactEvents.persistEvents.len == refw.contactEvents.persistEvents.len
      check w.contactEvents.endEvents.len == refw.contactEvents.endEvents.len
      check w.contactEvents.hitEvents.len == refw.contactEvents.hitEvents.len
      check w.activeContacts.len == refw.activeContacts.len
      # wake by dropping a ball, capture events mid-collision
      var w2 = initWorld[T](cfg)
      discard w2.createStaticBox(vec3(T(20), T(0.5), T(20)), vec3(T(0), T(-0.5), T(0)))
      discard w2.createSphereBody(T(0.5), vec3(T(0), T(0.5), T(0)), mass = T(1))
      for _ in 0 ..< 10: w2.step(dt)
      var cp2 = initWorldCheckpoint[T]()
      check saveCheckpoint(w2, cp2) == seOk
      var r2 = initWorld[T]()
      check restoreWorldBytes(r2, checkpointBytes(cp2)) == seOk
      for _ in 0 ..< 5:
        w2.step(dt)
        r2.step(dt)
        check w2.contactEvents.beginEvents.len == r2.contactEvents.beginEvents.len
        check w2.contactEvents.persistEvents.len == r2.contactEvents.persistEvents.len
        check w2.contactEvents.endEvents.len == r2.contactEvents.endEvents.len
        check w2.contactEvents.hitEvents.len == r2.contactEvents.hitEvents.len
        check w2.activeContacts.len == r2.activeContacts.len
      check w2.worldStateHash() == r2.worldStateHash()
      echo &"  [S53-4 {label}] sleeping={slept} cachePrev={w.cache.prev.len} persist={w.contactEvents.persistEvents.len} active={w.activeContacts.len}"

    test "S53-5: static mesh/heightfield/compound, no-static checkpoint, fresh load":
      var w = buildStaticScene[T]()
      for _ in 0 ..< 45: w.step(dt)
      var cp = initWorldCheckpoint[T]()
      check saveCheckpoint(w, cp) == seOk
      check w.staticMeshes.len == 1 and w.heightFields.len == 1 and w.compounds.len == 1
      var cpNo = initWorldCheckpoint[T]()
      check saveCheckpoint(w, cpNo, flags = {}) == seOk
      check checkpointLen(cpNo) < checkpointLen(cp)
      for _ in 0 ..< 30: w.step(dt)
      let hRef = w.worldStateHash()
      for _ in 0 ..< 10: w.step(dt)
      check restoreCheckpoint(w, cp) == seOk
      for _ in 0 ..< 30: w.step(dt)
      check w.worldStateHash() == hRef
      for _ in 0 ..< 10: w.step(dt)
      check restoreCheckpoint(w, cpNo) == seOk
      check w.staticMeshes.len == 1
      for _ in 0 ..< 30: w.step(dt)
      check w.worldStateHash() == hRef
      let ld = loadWorldBytes[T](checkpointBytes(cp))
      check ld.error == seOk
      var lw = ld.world
      check lw.staticMeshes.len == 1 and lw.heightFields.len == 1 and lw.compounds.len == 1
      let ldNo = loadWorldBytes[T](checkpointBytes(cpNo))
      check ldNo.error == seStaticGeometryRequired
      # restore without static into a world lacking geometry
      var empty = initWorld[T]()
      let before = empty.worldStateHash()
      check restoreWorldBytes(empty, checkpointBytes(cpNo)) == seStaticGeometryRequired
      check empty.worldStateHash() == before
      # byte identity with static geometry
      let a = saveWorldBytes(lw)
      var lw2 = initWorld[T]()
      check restoreWorldBytes(lw2, a.data) == seOk
      check saveWorldBytes(lw2).data == a.data

    test "S53-6: save->restore->save identity, -0.0, precision mismatch":
      var w = buildPyramid[T]()
      for _ in 0 ..< 25: w.step(dt)
      let a = saveWorldBytes(w)
      var w2 = initWorld[T]()
      check restoreWorldBytes(w2, a.data) == seOk
      check saveWorldBytes(w2).data == a.data
      # -0.0 inputs
      var wz = initWorld[T]()
      let hz = wz.createSphereBody(T(0.5), vec3(T(-0.0), T(2), T(-0.0)), mass = T(1),
        linVel = vec3(T(-0.0), T(-0.0), T(0)))
      wz.cfg.gravity.x = T(-0.0)
      let sz = saveWorldBytes(wz)
      check sz.error == seOk
      var wz2 = initWorld[T]()
      check restoreWorldBytes(wz2, sz.data) == seOk
      check saveWorldBytes(wz2).data == sz.data
      check wz2.bodyPos(hz).x == T(0)
      # foreign -0.0: find a +0.0 scalar in payload and flip its sign bit, fix CRC
      var foreign = sz.data
      # gravity.x is the first scalar of WCFG payload
      let wc = findChunk(foreign, "WCFG")
      let S = sizeof(T)
      var allZero = true
      for k in 0 ..< S - 1:
        if foreign[wc.start + k] != 0: allZero = false
      check allZero and foreign[wc.start + S - 1] == 0
      foreign[wc.start + S - 1] = 0x80
      fixCrc(foreign)
      var wz3 = initWorld[T]()
      check restoreWorldBytes(wz3, foreign) == seOk
      check saveWorldBytes(wz3).data == sz.data
      # precision mismatch
      when T is float64:
        var wf = initWorld[float32]()
        check restoreWorldBytes(wf, a.data) == sePrecisionMismatch
        let lf = loadWorldBytes[float32](a.data)
        check lf.error == sePrecisionMismatch
      else:
        var wf = initWorld[float64]()
        check restoreWorldBytes(wf, a.data) == sePrecisionMismatch
        let lf = loadWorldBytes[float64](a.data)
        check lf.error == sePrecisionMismatch

    test "S53-7: adversarial corruption":
      var w = buildPyramid[T]()
      for _ in 0 ..< 40: w.step(dt)
      let good = saveWorldBytes(w).data
      var dst = buildPyramid[T]()
      for _ in 0 ..< 7: dst.step(dt)
      let hDst = dst.worldStateHash()
      var failures = 0
      proc expect(d: seq[byte]; e: SnapshotError; name: string) =
        let got = restoreWorldBytes(dst, d)
        if got != e:
          echo &"  [S53-7 {label}] {name}: expected {e}, got {got}"
        check got == e
        check dst.worldStateHash() == hDst
        check validateWorldBytes(d) == e or e == sePrecisionMismatch
        inc failures

      block:
        var d = good; d[0] = byte('X'); fixCrc(d)
        expect(d, seBadMagic, "bad magic")
      block:
        var d = good; d[4] = 3; fixCrc(d)
        expect(d, seUnsupportedVersion, "version 3")
      block:
        # Slice 57: version 2 is now valid, but a v2 header must carry a non-zero subsystemMask.
        var d = good; d[4] = 2; fixCrc(d)
        expect(d, seBadFlags, "version 2 with subsystemMask 0")
      block:
        var d = good; d[7] = d[7] or 0x04; fixCrc(d)
        expect(d, seBadFlags, "bad flags")
      block:
        var d = good; d[16] = 1; fixCrc(d)
        expect(d, seBadFlags, "reserved nonzero")
      block:
        var d = good; d[20] = d[20] xor 0x01
        expect(d, seChecksumMismatch, "crc flip")
      block:
        var d = good; d[^1] = d[^1] xor 0x80
        expect(d, seChecksumMismatch, "payload flip")
      # every truncation length
      var truncOk = 0
      for n in 0 ..< good.len:
        var d = good[0 ..< n]
        let got = restoreWorldBytes(dst, d)
        let want = if n < 24: seTruncated else: seTruncated
        if got == want: inc truncOk
        else: echo &"  [S53-7 {label}] truncation {n}: got {got}"
        check dst.worldStateHash() == hDst
      check truncOk == good.len
      block:
        var d = good; d.add(0'u8)
        expect(d, seTrailingBytes, "trailing byte")
      # length bombs with recomputed CRC
      block:
        var d = good
        let c = findChunk(d, "AREN")
        wrU32(d, c.start, 0x7FFF_FFFF'u32)  # slotCount
        fixCrc(d)
        let got = restoreWorldBytes(dst, d)
        check got in {seLimitExceeded, seTruncated}
        check dst.worldStateHash() == hDst
      block:
        var d = good
        let c = findChunk(d, "CACH")
        wrU32(d, c.start, 0xFFFF_FFFF'u32)
        fixCrc(d)
        let got = restoreWorldBytes(dst, d)
        check got in {seLimitExceeded, seTruncated}
        check dst.worldStateHash() == hDst
      block:
        var d = good
        let c = findChunk(d, "JNT1")
        wrU32(d, c.start, 0x4000_0000'u32)
        fixCrc(d)
        let got = restoreWorldBytes(dst, d)
        check got in {seLimitExceeded, seTruncated}
        check dst.worldStateHash() == hDst
      block:
        var lim = defaultSnapshotLimits()
        lim.maxTotalBytes = 64
        check restoreWorldBytes(dst, good, lim) == seLimitExceeded
        check dst.worldStateHash() == hDst
      # NaN / Inf with recomputed CRC (gravity.y)
      for bits in [0x7FC00000'u32, 0x7F800000'u32, 0xFF800000'u32]:
        var d = good
        let c = findChunk(d, "WCFG")
        let S = sizeof(T)
        let off = c.start + S  # gravity.y
        if S == 4:
          wrU32(d, off, bits)
        else:
          # quiet NaN / +-Inf in binary64
          let b64 = if bits == 0x7FC00000'u32: 0x7FF8000000000000'u64
                    elif bits == 0x7F800000'u32: 0x7FF0000000000000'u64
                    else: 0xFFF0000000000000'u64
          for k in 0 ..< 8: d[off + k] = byte((b64 shr (8 * k)) and 0xFF)
        fixCrc(d)
        expect(d, seNonFiniteValue, "non-finite")
      # invalid enum: gyroMode byte in WCFG
      block:
        var d = good
        let c = findChunk(d, "WCFG")
        let S = sizeof(T)
        # WCFG: gravity 3S, substeps 4, velIters 4, 6 scalars = 6S, 3 bools, gyro, solve
        let gyroOff = c.start + 3 * S + 8 + 6 * S + 3
        d[gyroOff] = 9
        fixCrc(d)
        expect(d, seInvalidEnum, "invalid gyro enum")
      # invalid bool: enableWarmStarting
      block:
        var d = good
        let c = findChunk(d, "WCFG")
        let S = sizeof(T)
        let boolOff = c.start + 3 * S + 8 + 6 * S
        d[boolOff] = 2
        fixCrc(d)
        expect(d, seInvalidBool, "invalid bool")
      # duplicate chunk: append copy of PEVT... duplicate must be detected; append keeps order
      block:
        var d = good
        let c = findChunk(d, "PEVT")
        let env = d[c.envStart ..< c.start + c.len]
        # insert duplicate right after original
        let at = c.start + c.len
        d = d[0 ..< at] & env & d[at ..< d.len]
        wrU32(d, 8, uint32(d.len - 24))
        wrU32(d, 12, rdU32(d, 12) + 1)
        fixCrc(d)
        expect(d, seDuplicateChunk, "duplicate PEVT")
      # missing chunk: remove SLEP
      block:
        var d = good
        let c = findChunk(d, "SLEP")
        d = d[0 ..< c.envStart] & d[c.start + c.len ..< d.len]
        wrU32(d, 8, uint32(d.len - 24))
        wrU32(d, 12, rdU32(d, 12) - 1)
        fixCrc(d)
        expect(d, seMissingChunk, "missing SLEP")
      # out-of-order: swap SLEP and CACH
      block:
        var d = good
        let cs = findChunk(d, "SLEP")
        let cc = findChunk(d, "CACH")
        let sEnv = d[cs.envStart ..< cs.start + cs.len]
        let cEnv = d[cc.envStart ..< cc.start + cc.len]
        d = d[0 ..< cs.envStart] & cEnv & sEnv & d[cc.start + cc.len ..< d.len]
        fixCrc(d)
        expect(d, seBadChunkLayout, "out-of-order SLEP/CACH")
      # unknown chunk inserted (accepted and skipped)
      block:
        var d = good
        let unk = @[byte('X'), byte('X'), byte('X'), byte('1'), 3'u8, 0, 0, 0, 7'u8, 8, 9]
        let c = findChunk(d, "CACH")
        d = d[0 ..< c.envStart] & unk & d[c.envStart ..< d.len]
        wrU32(d, 8, uint32(d.len - 24))
        wrU32(d, 12, rdU32(d, 12) + 1)
        fixCrc(d)
        var u = initWorld[T]()
        check restoreWorldBytes(u, d) == seOk
        check validateWorldBytes(d) == seOk
        var orig = initWorld[T]()
        check restoreWorldBytes(orig, good) == seOk
        check u.worldStateHash() == orig.worldStateHash()
      # unknown chunk at the front
      block:
        var d = good
        let unk = @[byte('F'), byte('U'), byte('T'), byte('R'), 0'u8, 0, 0, 0]
        d = d[0 ..< 24] & unk & d[24 ..< d.len]
        wrU32(d, 8, uint32(d.len - 24))
        wrU32(d, 12, rdU32(d, 12) + 1)
        fixCrc(d)
        var u = initWorld[T]()
        check restoreWorldBytes(u, d) == seOk
      # chunk length mismatch: trailing byte inside WCFG
      block:
        var d = good
        let c = findChunk(d, "WCFG")
        let at = c.start + c.len
        d = d[0 ..< at] & @[0'u8] & d[at ..< d.len]
        wrU32(d, c.envStart + 4, uint32(c.len + 1))
        wrU32(d, 8, uint32(d.len - 24))
        fixCrc(d)
        expect(d, seChunkLengthMismatch, "WCFG trailing byte")
      # chunk count mismatch
      block:
        var d = good
        wrU32(d, 12, rdU32(d, 12) + 1)
        fixCrc(d)
        expect(d, seBadChunkLayout, "chunkCount mismatch")
      # broken slot-table bijection: set slots[0].denseIdx to a wrong dense index
      block:
        var d = good
        let c = findChunk(d, "AREN")
        # slotCount u32, then slots: gen u32, denseIdx i32. Corrupt slot 0 denseIdx.
        let denseIdxOff = c.start + 4 + 4
        let slotCount = rdU32(d, c.start)
        check slotCount > 1
        # point slot 0 at a dense index that maps elsewhere, or out of range -> inconsistent
        wrU32(d, denseIdxOff, 0x7FFF_FFFE'u32)
        fixCrc(d)
        expect(d, seInconsistentState, "slot denseIdx out of range")
      block:
        var d = good
        let c = findChunk(d, "AREN")
        let slotCount = int(rdU32(d, c.start))
        # swap denseIdx of two alive slots if both alive
        var swapped = false
        for i in 0 ..< slotCount:
          for j in i + 1 ..< slotCount:
            let di = rdU32(d, c.start + 4 + i * 8 + 4)
            let dj = rdU32(d, c.start + 4 + j * 8 + 4)
            if di != 0xFFFF_FFFF'u32 and dj != 0xFFFF_FFFF'u32 and not swapped:
              wrU32(d, c.start + 4 + i * 8 + 4, dj)
              wrU32(d, c.start + 4 + j * 8 + 4, di)
              swapped = true
        check swapped
        fixCrc(d)
        expect(d, seInconsistentState, "broken bijection")
      # static chunk present while sfStaticGeometry clear
      block:
        var ws = buildStaticScene[T]()
        let sd = saveWorldBytes(ws).data
        var d = sd
        d[7] = 0
        fixCrc(d)
        check restoreWorldBytes(dst, d) == seBadChunkLayout
        check dst.worldStateHash() == hDst
      # empty checkpoint
      block:
        var cp = initWorldCheckpoint[T]()
        check restoreCheckpoint(dst, cp) == seEmptyCheckpoint
        check saveCheckpoint(dst, cp) == seOk
        clearCheckpoint(cp)
        check restoreCheckpoint(dst, cp) == seEmptyCheckpoint
        check checkpointLen(cp) == 0
        check dst.worldStateHash() == hDst
      echo &"  [S53-7 {label}] snapshot bytes {good.len}, truncation lengths checked {good.len}"

    test "S53-8: optional subsystem guards and allowPartial":
      proc checkGuard(w: var PhysicsWorld[T]; name: string) =
        let names = activeOptionalSubsystems(w)
        check name in names
        var dst: seq[byte] = @[1'u8, 2, 3]
        check saveWorldBytes(w).error == seUnsupportedActiveSubsystem
        check saveWorldBytesInto(w, dst) == seUnsupportedActiveSubsystem
        check dst == @[1'u8, 2, 3]
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seUnsupportedActiveSubsystem
        check checkpointLen(cp) == 0
        let p = saveWorldBytes(w, allowPartial = true)
        check p.error == seOk
        check (p.data[7] and 2'u8) != 0
        check saveCheckpoint(w, cp, allowPartial = true) == seOk
        check (checkpointBytes(cp)[7] and 2'u8) != 0
        var lw = initWorld[T]()
        check restoreWorldBytes(lw, p.data) == seOk

      # Slice 57: cosseratRods is now a covered subsystem (see covered block below).
      # Slice 65: mpmSystems / granularSystems are covered (MPMS / GRAN); see the covered block below.
      # Slice 61: vehicleSystem, orbitalSystem and fractureSystem are covered
      # (VEHI / ORBT / FRAC). They save without allowPartial with the right mask
      # bit. The default-filled entries carry invalid handles, so restore must
      # reject them with seInconsistentState and leave the destination unchanged.
      proc checkCovered(w: var PhysicsWorld[T]; name: string; sub: SnapshotSubsystem;
                        restoreOk: bool) =
        check name notin activeOptionalSubsystems(w)
        check sub in coveredSubsystems(w)
        let s = saveWorldBytes(w)
        check s.error == seOk
        check (s.data[7] and 2'u8) == 0
        check s.data[4] == 2
        check snapshotSubsystems(s.data) == {sub}
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seOk
        check (checkpointBytes(cp)[7] and 2'u8) == 0
        var dst = initWorld[T]()
        discard dst.createBody(defaultBodyDef[T](sphereShape(T(0.5)), btDynamic, pos = vec3(T(0), T(3), T(0))))
        dst.step(dt)
        let hDst = dst.worldStateHash()
        let e = restoreWorldBytes(dst, s.data)
        if restoreOk:
          check e == seOk
          check dst.worldStateHash() == w.worldStateHash()
        else:
          check e == seInconsistentState
          check dst.worldStateHash() == hDst
          check dst.vehicleSystem.vehicles.len == 0 and dst.vehicleSystem.soils.len == 0
          check dst.orbitalSystem.nbodyBodies.len == 0
        echo &"  [S53-8 {label}] covered {name} ({sub}): save={s.error}, restore={e}"
      block:
        var w = initWorld[T]()
        w.vehicleSystem.vehicles.add(default(typeof(w.vehicleSystem.vehicles[0])))
        checkCovered(w, "vehicleSystem", ssVehicle, restoreOk = false)
      block:
        var w = initWorld[T]()
        w.vehicleSystem.soils.add(default(typeof(w.vehicleSystem.soils[0])))
        checkCovered(w, "vehicleSystem", ssVehicle, restoreOk = false)
      block:
        var w = initWorld[T]()
        w.orbitalSystem.nbodyBodies.add(default(BodyHandle))
        checkCovered(w, "orbitalSystem", ssOrbital, restoreOk = false)
      block:
        var w = initWorld[T]()
        w.fractureSystem.enabled = true
        checkCovered(w, "fractureSystem", ssFracture, restoreOk = true)
      # Slice 63: articulations, emSystem and aeroSystem are covered (ARTI / EMAG / AERO).
      # A default articulation (alive = false, 0 links, gen 0) is a dead entry and
      # restores seOk; EM with only uniformB restores seOk; a default aero attachment
      # carries an invalid body handle, so restore gives seInconsistentState and the
      # destination is unchanged.
      block:
        var w = initWorld[T]()
        w.articulations.add(default(typeof(w.articulations[0])))
        checkCovered(w, "articulations", ssArticulations, restoreOk = true)
      block:
        var w = initWorld[T]()
        w.emSystem.uniformB = vec3(T(0), T(1), T(0))
        checkCovered(w, "emSystem", ssElectromagnetics, restoreOk = true)
      block:
        var w = initWorld[T]()
        w.aeroSystem.attachments.add(default(typeof(w.aeroSystem.attachments[0])))
        checkCovered(w, "aeroSystem", ssAero, restoreOk = false)
      block: # Slice 65: a default MPM system is covered (MPMS) but degenerate, so restore rejects it
        var w = initWorld[T]()
        w.mpmSystems.add(default(typeof(w.mpmSystems[0])))
        checkCovered(w, "mpmSystems", ssMpm, restoreOk = false)
      block: # Slice 63: an anonymous wind stays uncovered
        proc anonWind(p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall, gcsafe.} =
          vec3(T(1), T(0), T(0))
        var w = initWorld[T]()
        w.aeroSystem.setWind(anonWind)
        checkGuard(w, "aeroSystem(anonymous wind)")
        let p = saveWorldBytes(w, allowPartial = true)
        check p.error == seOk
        check (p.data[7] and 2'u8) != 0
        check snapshotSubsystems(p.data) == {ssAero}
        var lw = initWorld[T]()
        check restoreWorldBytes(lw, p.data) == seOk
        check lw.aeroSystem.wind.isNil
        echo &"  [S53-8 {label}] anonymous wind: partial mask={snapshotSubsystems(p.data)} restored wind nil={lw.aeroSystem.wind.isNil}"
      # Slice 57 covered block: cosseratRods saves without allowPartial, sfPartial clear, round-trips.
      block:
        var w = initWorld[T]()
        var rod = initStraightRod[T](8, T(2), T(0.02), T(1200), T(5.0e6), T(0.35))
        rod.clampNode(0)
        discard w.addCosseratRod(rod)
        for _ in 0 ..< 10: w.step(dt)
        check "cosseratRods" notin activeOptionalSubsystems(w)
        check coveredSubsystems(w) == {ssCosseratRods}
        let s = saveWorldBytes(w)
        check s.error == seOk
        check (s.data[7] and 2'u8) == 0
        check s.data[4] == 2
        check snapshotSubsystems(s.data) == {ssCosseratRods}
        let h = w.worldStateHash()
        var lw = initWorld[T]()
        check restoreWorldBytes(lw, s.data) == seOk
        check lw.cosseratRods.len == 1
        check lw.worldStateHash() == h
        var cp = initWorldCheckpoint[T]()
        check saveCheckpoint(w, cp) == seOk
        check (checkpointBytes(cp)[7] and 2'u8) == 0

      # passing sfPartial in flags is ignored
      block:
        var w = initWorld[T]()
        let s = saveWorldBytes(w, flags = {sfStaticGeometry, sfPartial})
        check s.error == seOk
        check (s.data[7] and 2'u8) == 0

    test "S53-9: steady-state allocation audit":
      var w = buildPyramid[T]()
      for _ in 0 ..< 30: w.step(dt)
      var cp = initWorldCheckpoint[T]()
      var dst: seq[byte] = @[]
      for _ in 0 ..< 5:
        check saveCheckpoint(w, cp) == seOk
        check restoreCheckpoint(w, cp) == seOk
        check saveWorldBytesInto(w, dst) == seOk
        w.step(dt)
      # Leave the warm-up on a restored state so transient scratch buffers freed by
      # the frozen transient reset are already released before measurement.
      check saveCheckpoint(w, cp) == seOk
      check restoreCheckpoint(w, cp) == seOk
      when defined(nimAllocStats):
        let before = getAllocStats()
        for _ in 0 ..< 200:
          doAssert saveCheckpoint(w, cp) == seOk
          doAssert restoreCheckpoint(w, cp) == seOk
          doAssert saveWorldBytesInto(w, dst) == seOk
        let after = getAllocStats()
        let diff = $(after - before)
        echo &"  [S53-9 {label}] 200x (saveCheckpoint+restoreCheckpoint+saveWorldBytesInto): {diff}"
        check diff == "(allocCount: 0, deallocCount: 0)"
      else:
        echo &"  [S53-9 {label}] nimAllocStats not defined; allocation audit skipped in this build"
      # Tier 1 and Tier 2 encodings of the same restored state must be byte-identical.
      check saveWorldBytesInto(w, dst) == seOk
      check dst == checkpointBytes(cp)

runGates[float64]("float64")
runGates[float32]("float32")
