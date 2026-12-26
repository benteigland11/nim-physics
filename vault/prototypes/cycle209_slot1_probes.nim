## Cycle 209 (Slot 1) Live Probes for Build Slice 53:
## 1. Rapier #910 BVH fat-AABB edge case (high-speed CCD + speculative contacts + sleep + remove/recycle)
## 2. universal-gen-arena-nim v1.2.0 zero-alloc GenSlotTable snapshot + validation
## 3. universal-binary-codec-nim v1.0.0 CRC-32C (bitwise vs LUT-256 vs Slice-by-4) benchmark + 20,000-case fuzz

import std/[math, monotimes, times, strformat, bitops]
import nim_physics/math/[vec3, mat3, quat, transform, aabb]
import nim_physics/collision/[shapes, broadphase]
import nim_physics/dynamics/[arena, solver, sleeping, contact_cache, joints, world]
import nim_physics/determinism
from cg/universal_gen_arena_nim/src/gen_arena_lib as cgArena import nil

# ============================================================================
# Part A: CRC-32C (Castagnoli, poly 0x82F63B78) — Bitwise, LUT-256, Slice-by-4
# ============================================================================

const Crc32cPoly = 0x82F63B78'u32

func crc32cBitwise(data: openArray[byte]; initCrc: uint32 = 0'u32): uint32 =
  var crc = not initCrc
  for b in data:
    crc = crc xor uint32(b)
    for _ in 0 ..< 8:
      let mask = 0'u32 - (crc and 1'u32)
      crc = (crc shr 1) xor (Crc32cPoly and mask)
  not crc

func buildCrc32cLut256(): array[256, uint32] {.compileTime.} =
  for i in 0 ..< 256:
    var c = uint32(i)
    for _ in 0 ..< 8:
      if (c and 1'u32) != 0'u32:
        c = (c shr 1) xor Crc32cPoly
      else:
        c = c shr 1
    result[i] = c

func buildCrc32cSlice4(): array[4, array[256, uint32]] {.compileTime.} =
  let t0 = buildCrc32cLut256()
  result[0] = t0
  for i in 0 ..< 256:
    var c = t0[i]
    for k in 1 ..< 4:
      c = (c shr 8) xor t0[int(c and 0xFF'u32)]
      result[k][i] = c

const
  Crc32cLut256 = buildCrc32cLut256()
  Crc32cSlice4 = buildCrc32cSlice4()

func crc32cLut256*(data: openArray[byte]; initCrc: uint32 = 0'u32): uint32 =
  var crc = not initCrc
  for b in data:
    crc = (crc shr 8) xor Crc32cLut256[int((crc xor uint32(b)) and 0xFF'u32)]
  not crc

func crc32cSlice4*(data: openArray[byte]; initCrc: uint32 = 0'u32): uint32 =
  var crc = not initCrc
  var i = 0
  let n = data.len
  while i + 4 <= n:
    let w = uint32(data[i]) or
            (uint32(data[i + 1]) shl 8) or
            (uint32(data[i + 2]) shl 16) or
            (uint32(data[i + 3]) shl 24)
    crc = crc xor w
    crc = Crc32cSlice4[3][int(crc and 0xFF'u32)] xor
          Crc32cSlice4[2][int((crc shr 8) and 0xFF'u32)] xor
          Crc32cSlice4[1][int((crc shr 16) and 0xFF'u32)] xor
          Crc32cSlice4[0][int((crc shr 24) and 0xFF'u32)]
    i += 4
  while i < n:
    crc = (crc shr 8) xor Crc32cSlice4[0][int((crc xor uint32(data[i])) and 0xFF'u32)]
    inc i
  not crc

# ============================================================================
# Part B: BinWriter / BinReader + Container Prototype & 20,000-Case Fuzzer
# ============================================================================

type
  BinCodecError* = enum
    bceOk
    bceTruncated
    bceInvalidMagic
    bceUnsupportedVersion
    bceCrcMismatch
    bceLengthLimitExceeded
    bceInvalidTag
    bceTrailingBytes
    bceInvalidValue

  BinWriter* = object
    buf*: seq[byte]

  BinReader* = object
    pos*: int
    err*: BinCodecError

proc reset*(w: var BinWriter) {.inline.} =
  w.buf.setLen(0)

proc putU8*(w: var BinWriter; v: uint8) {.inline.} =
  w.buf.add(v)

proc putU16*(w: var BinWriter; v: uint16) {.inline.} =
  w.buf.add(byte(v and 0xFF'u16))
  w.buf.add(byte((v shr 8) and 0xFF'u16))

proc putU32*(w: var BinWriter; v: uint32) {.inline.} =
  w.buf.add(byte(v and 0xFF'u32))
  w.buf.add(byte((v shr 8) and 0xFF'u32))
  w.buf.add(byte((v shr 16) and 0xFF'u32))
  w.buf.add(byte((v shr 24) and 0xFF'u32))

proc putU64*(w: var BinWriter; v: uint64) {.inline.} =
  for k in 0 ..< 8:
    w.buf.add(byte((v shr (k * 8)) and 0xFF'u64))

proc putF32*(w: var BinWriter; v: float32) {.inline.} =
  let c = if v == 0.0'f32: 0.0'f32 else: v
  w.putU32(cast[uint32](c))

proc putF64*(w: var BinWriter; v: float64) {.inline.} =
  let c = if v == 0.0'f64: 0.0'f64 else: v
  w.putU64(cast[uint64](c))

proc putBytes*(w: var BinWriter; data: openArray[byte]) =
  let oldLen = w.buf.len
  w.buf.setLen(oldLen + data.len)
  for i in 0 ..< data.len:
    w.buf[oldLen + i] = data[i]

proc beginChunk*(w: var BinWriter; tag: uint32): int {.inline.} =
  w.putU32(tag)
  result = w.buf.len
  w.putU32(0'u32)

proc endChunk*(w: var BinWriter; lenPos: int) {.inline.} =
  let payloadLen = uint32(w.buf.len - (lenPos + 4))
  w.buf[lenPos]     = byte(payloadLen and 0xFF'u32)
  w.buf[lenPos + 1] = byte((payloadLen shr 8) and 0xFF'u32)
  w.buf[lenPos + 2] = byte((payloadLen shr 16) and 0xFF'u32)
  w.buf[lenPos + 3] = byte((payloadLen shr 24) and 0xFF'u32)

proc initReader*(): BinReader {.inline.} =
  BinReader(pos: 0, err: bceOk)

proc getU8*(r: var BinReader; buf: openArray[byte]; dst: var uint8): bool {.inline.} =
  if r.err != bceOk: return false
  if r.pos + 1 > buf.len:
    r.err = bceTruncated
    return false
  dst = buf[r.pos]
  inc r.pos
  true

proc getU32*(r: var BinReader; buf: openArray[byte]; dst: var uint32): bool {.inline.} =
  if r.err != bceOk: return false
  if r.pos + 4 > buf.len:
    r.err = bceTruncated
    return false
  dst = uint32(buf[r.pos]) or
        (uint32(buf[r.pos + 1]) shl 8) or
        (uint32(buf[r.pos + 2]) shl 16) or
        (uint32(buf[r.pos + 3]) shl 24)
  r.pos += 4
  true

proc getU64*(r: var BinReader; buf: openArray[byte]; dst: var uint64): bool {.inline.} =
  if r.err != bceOk: return false
  if r.pos + 8 > buf.len:
    r.err = bceTruncated
    return false
  var v = 0'u64
  for k in 0 ..< 8:
    v = v or (uint64(buf[r.pos + k]) shl (k * 8))
  dst = v
  r.pos += 8
  true

proc getF64*(r: var BinReader; buf: openArray[byte]; dst: var float64; rejectNonFinite = false): bool {.inline.} =
  var bits: uint64
  if not r.getU64(buf, bits): return false
  let v = cast[float64](bits)
  if rejectNonFinite and classify(v) in {fcNan, fcInf, fcNegInf}:
    r.err = bceInvalidValue
    return false
  dst = if v == 0.0'f64: 0.0'f64 else: v
  true

proc getF32*(r: var BinReader; buf: openArray[byte]; dst: var float32; rejectNonFinite = false): bool {.inline.} =
  var bits: uint32
  if not r.getU32(buf, bits): return false
  let v = cast[float32](bits)
  if rejectNonFinite and classify(v) in {fcNan, fcInf, fcNegInf}:
    r.err = bceInvalidValue
    return false
  dst = if v == 0.0'f32: 0.0'f32 else: v
  true

proc readLenChecked*(r: var BinReader; buf: openArray[byte]; maxLen: int; dst: var int): bool {.inline.} =
  var raw: uint32
  if not r.getU32(buf, raw): return false
  if raw > uint32(maxLen):
    r.err = bceLengthLimitExceeded
    return false
  dst = int(raw)
  true

const
  TestMagic = 0x5948504E'u32 # "NPHY" LE
  TestVersion = 1'u32
  ChunkTagA = 0x314B4843'u32 # "CHK1"
  ChunkTagB = 0x324B4843'u32 # "CHK2"

proc encodeTestContainer(w: var BinWriter; vals: openArray[float64]) =
  w.reset()
  w.putU32(TestMagic)
  w.putU32(TestVersion)
  let c1 = w.beginChunk(ChunkTagA)
  w.putU32(uint32(vals.len))
  for v in vals:
    w.putF64(v)
  w.endChunk(c1)
  let c2 = w.beginChunk(ChunkTagB)
  w.putU32(0xCAFEBABE'u32)
  w.endChunk(c2)
  let crc = crc32cSlice4(w.buf)
  w.putU32(crc)

proc decodeTestContainer(buf: openArray[byte]; outVals: var seq[float64]; maxCount = 1024): BinCodecError =
  if buf.len < 12: return bceTruncated
  let payloadLen = buf.len - 4
  var r = initReader()
  var crcStored: uint32
  var crcR = BinReader(pos: payloadLen, err: bceOk)
  if not crcR.getU32(buf, crcStored): return crcR.err
  let crcCalc = crc32cSlice4(buf.toOpenArray(0, payloadLen - 1))
  if crcCalc != crcStored: return bceCrcMismatch

  var magic, ver: uint32
  if not r.getU32(buf, magic): return r.err
  if magic != TestMagic: return bceInvalidMagic
  if not r.getU32(buf, ver): return r.err
  if ver != TestVersion: return bceUnsupportedVersion

  outVals.setLen(0)
  while r.pos < payloadLen:
    var tag, clen: uint32
    if not r.getU32(buf, tag): return r.err
    if not r.getU32(buf, clen): return r.err
    if int64(r.pos) + int64(clen) > int64(payloadLen):
      return bceTruncated
    let chunkEnd = r.pos + int(clen)
    if tag == ChunkTagA:
      var n: int
      if not r.readLenChecked(buf, maxCount, n): return r.err
      if r.pos + n * 8 > chunkEnd: return bceTruncated
      outVals.setLen(n)
      for i in 0 ..< n:
        if not r.getF64(buf, outVals[i], rejectNonFinite = true): return r.err
      if r.pos != chunkEnd: return bceTrailingBytes
    else:
      # Forward-compatible skip of unknown chunks
      r.pos = chunkEnd
  if r.pos != payloadLen: return bceTrailingBytes
  bceOk

# ============================================================================
# Part C: GenSlotTable v1.2.0 Snapshot & Structural Validation Prototype
# ============================================================================

type
  SlotEntrySnap* = object
    gen*: uint32
    denseIdx*: int32

  GenSlotTableSnap* = object
    slots*: seq[SlotEntrySnap]
    freeQueue*: seq[uint32]
    freeHead*: int
    denseToSlot*: seq[uint32]

  SlotSnapError* = enum
    sseOk
    sseZeroGen
    sseDenseIdxOutOfRange
    sseDenseToSlotOutOfRange
    sseBijectionBroken
    sseFreeHeadInvalid
    sseFreeSlotOutOfRange
    sseFreeSlotAlive
    sseDuplicateFreeSlot

  # Mirror of GenSlotTable for prototype verification before upgrading widget
  ProtoSlotTable = object
    slots: seq[SlotEntrySnap]
    freeQueue: seq[uint32]
    freeHead: int
    denseToSlot: seq[uint32]

proc protoAlloc(t: var ProtoSlotTable): tuple[h: cgArena.GenHandle, d: int] =
  var slotIdx: uint32
  if t.freeHead < t.freeQueue.len:
    slotIdx = t.freeQueue[t.freeHead]
    inc t.freeHead
    if t.freeHead > 64 and t.freeHead * 2 >= t.freeQueue.len:
      t.freeQueue = t.freeQueue[t.freeHead .. ^1]
      t.freeHead = 0
  else:
    slotIdx = uint32(t.slots.len)
    t.slots.add(SlotEntrySnap(gen: 1'u32, denseIdx: -1'i32))
  let d = t.denseToSlot.len
  t.slots[int(slotIdx)].denseIdx = int32(d)
  t.denseToSlot.add(slotIdx)
  (cgArena.GenHandle(index: slotIdx, gen: t.slots[int(slotIdx)].gen), d)

proc protoFree(t: var ProtoSlotTable; h: cgArena.GenHandle): bool =
  let idx = int(h.index)
  if idx < 0 or idx >= t.slots.len or t.slots[idx].gen != h.gen or t.slots[idx].denseIdx < 0:
    return false
  let d = int(t.slots[idx].denseIdx)
  let last = t.denseToSlot.len - 1
  if d != last:
    let moved = t.denseToSlot[last]
    t.denseToSlot[d] = moved
    t.slots[int(moved)].denseIdx = int32(d)
  t.denseToSlot.setLen(last)
  t.slots[idx].denseIdx = -1'i32
  inc t.slots[idx].gen
  if t.slots[idx].gen == 0'u32: t.slots[idx].gen = 1'u32
  t.freeQueue.add(uint32(idx))
  true

proc copySeqZeroAlloc[T](dst: var seq[T]; src: openArray[T]) {.inline.} =
  dst.setLen(src.len)
  for i in 0 ..< src.len:
    dst[i] = src[i]

proc saveSlotTable(t: ProtoSlotTable; dst: var GenSlotTableSnap) =
  copySeqZeroAlloc(dst.slots, t.slots)
  # Compact active freeQueue tail on save so freeHead == 0 and no dead prefix leaks
  let rem = t.freeQueue.len - t.freeHead
  dst.freeQueue.setLen(rem)
  for i in 0 ..< rem:
    dst.freeQueue[i] = t.freeQueue[t.freeHead + i]
  dst.freeHead = 0
  copySeqZeroAlloc(dst.denseToSlot, t.denseToSlot)

proc validateSlotSnap(s: GenSlotTableSnap; seenScratch: var seq[uint8]): SlotSnapError =
  let nSlots = s.slots.len
  let nDense = s.denseToSlot.len
  if s.freeHead < 0 or s.freeHead > s.freeQueue.len:
    return sseFreeHeadInvalid
  for d in 0 ..< nDense:
    let slotIdx = int(s.denseToSlot[d])
    if slotIdx < 0 or slotIdx >= nSlots: return sseDenseToSlotOutOfRange
  for i in 0 ..< nSlots:
    if s.slots[i].gen == 0'u32: return sseZeroGen
    let d = s.slots[i].denseIdx
    if d < -1'i32 or int(d) >= nDense: return sseDenseIdxOutOfRange
    if d >= 0'i32 and int(s.denseToSlot[int(d)]) != i: return sseBijectionBroken
  for d in 0 ..< nDense:
    let slotIdx = int(s.denseToSlot[d])
    if int(s.slots[slotIdx].denseIdx) != d: return sseBijectionBroken
  seenScratch.setLen(nSlots)
  for i in 0 ..< nSlots: seenScratch[i] = 0'u8
  for k in s.freeHead ..< s.freeQueue.len:
    let slotIdx = int(s.freeQueue[k])
    if slotIdx < 0 or slotIdx >= nSlots: return sseFreeSlotOutOfRange
    if s.slots[slotIdx].denseIdx >= 0'i32: return sseFreeSlotAlive
    if seenScratch[slotIdx] != 0'u8: return sseDuplicateFreeSlot
    seenScratch[slotIdx] = 1'u8
  sseOk

proc restoreSlotTable(t: var ProtoSlotTable; s: GenSlotTableSnap; seenScratch: var seq[uint8]): SlotSnapError =
  let err = validateSlotSnap(s, seenScratch)
  if err != sseOk: return err
  copySeqZeroAlloc(t.slots, s.slots)
  copySeqZeroAlloc(t.freeQueue, s.freeQueue)
  t.freeHead = s.freeHead
  copySeqZeroAlloc(t.denseToSlot, s.denseToSlot)
  sseOk

# ============================================================================
# Part D: Rapier #910 BVH Fat-AABB Probe on Live PhysicsWorld[T]
# ============================================================================

proc runBvhProbe[T: SomeFloat](label: string) =
  var cfg = defaultSolverConfig[T]()
  cfg.gravity = vec3(T(0), T(-9.81), T(0))
  cfg.substeps = 4
  cfg.velocityIterations = 4
  cfg.speculativeMargin = T(0.05)
  cfg.enableSleeping = true

  var w = initWorld[T](cfg, defaultSleepConfig[T]())
  # Floor
  discard w.createBody(BodyDef[T](
    kind: btStatic, pos: vec3(T(0), T(-0.5), T(0)), rot: identityQuat[T](),
    shape: boxShape(vec3(T(20), T(0.5), T(20))), friction: T(0.6), restitution: T(0.1),
  ))
  # Thin vertical wall at x = 2.0 (thickness 0.1m)
  discard w.createBody(BodyDef[T](
    kind: btStatic, pos: vec3(T(2.0), T(1.5), T(0)), rot: identityQuat[T](),
    shape: boxShape(vec3(T(0.05), T(1.5), T(2.0))), friction: T(0.4), restitution: T(0.3),
  ))
  # 3-box stack at x = 1.2
  for i in 0 ..< 3:
    discard w.createBody(BodyDef[T](
      kind: btDynamic, pos: vec3(T(1.2), T(0.5) + T(i) * T(1.01), T(0)),
      rot: identityQuat[T](), mass: T(2.0),
      shape: boxShape(vec3(T(0.45), T(0.45), T(0.45))),
      friction: T(0.6), restitution: T(0.05),
    ))
  # High-speed CCD sphere heading right toward the stack & thin wall
  let hFast = w.createBody(BodyDef[T](
    kind: btDynamic, pos: vec3(T(-6.0), T(1.2), T(0)),
    rot: identityQuat[T](), linVel: vec3(T(30.0), T(0.2), T(0)),
    mass: T(1.0), shape: sphereShape(T(0.15)),
    friction: T(0.3), restitution: T(0.5), ccdEnabled: true,
  ))
  # Medium-speed speculative sphere
  discard w.createBody(BodyDef[T](
    kind: btDynamic, pos: vec3(T(-3.0), T(2.1), T(0.1)),
    rot: identityQuat[T](), linVel: vec3(T(14.0), T(-0.5), T(0)),
    mass: T(1.5), shape: sphereShape(T(0.25)),
    friction: T(0.4), restitution: T(0.4), ccdEnabled: true,
  ))
  discard hFast

  let dt = T(1.0 / 60.0)
  # Advance to frame 12 (mid-flight, right before impact — fat AABBs are asymmetrically stretched!)
  for _ in 0 ..< 12:
    w.step(dt)

  # Deep copy w at frame 12 as exact reference baseline (wRef), plus 2 rollback clones:
  var wRef = w
  var wNaiveUpdate = w
  var wTightRebuild = w

  # Advance reference 38 frames to frame 50
  for _ in 0 ..< 38:
    wRef.step(dt)
  let refHash = worldStateHash(wRef)

  # Strategy 1 (Naive update with zeroVec3 after stepping forward to frame 30 then restoring state)
  for _ in 0 ..< 18:
    wNaiveUpdate.step(dt)
  # Restore arena/cache/joints/pairEventTracker from frame 12, but keep frame-30 BVH and call update(..., zeroVec3)
  wNaiveUpdate.arena = w.arena
  wNaiveUpdate.cache = w.cache
  wNaiveUpdate.joints = w.joints
  wNaiveUpdate.pairEventTracker = w.pairEventTracker
  for i in 0 ..< wNaiveUpdate.arena.len:
    let pid = wNaiveUpdate.arena.metas[i].proxyId
    if pid != NullProxy:
      let ab = wNaiveUpdate.computeBodyAabb(i)
      discard wNaiveUpdate.bvh.update(pid, ab, zeroVec3[T]())
  # Check fatBounds diff vs frame 12!
  var fatDiffsNaive = 0
  for i in 0 ..< w.arena.len:
    let p1 = w.arena.metas[i].proxyId
    let p2 = wNaiveUpdate.arena.metas[i].proxyId
    if p1 != NullProxy and p2 != NullProxy:
      let f1 = w.bvh.fatBounds(p1)
      let f2 = wNaiveUpdate.bvh.fatBounds(p2)
      if f1.min.x != f2.min.x or f1.max.x != f2.max.x or f1.min.y != f2.min.y or f1.max.y != f2.max.y:
        inc fatDiffsNaive
  for _ in 0 ..< 38:
    wNaiveUpdate.step(dt)
  let naiveHash = worldStateHash(wNaiveUpdate)

  # Strategy 2 (Clear & rebuild BVH from tight AABBs)
  wTightRebuild.bvh = initDynamicBvh[T](w.arena.len)
  for i in 0 ..< wTightRebuild.arena.len:
    let ab = wTightRebuild.computeBodyAabb(i)
    wTightRebuild.arena.metas[i].proxyId = wTightRebuild.bvh.insert(int32(i), ab)
  var fatDiffsTight = 0
  for i in 0 ..< w.arena.len:
    let f1 = w.bvh.fatBounds(w.arena.metas[i].proxyId)
    let f2 = wTightRebuild.bvh.fatBounds(wTightRebuild.arena.metas[i].proxyId)
    if f1.min.x != f2.min.x or f1.max.x != f2.max.x or f1.min.y != f2.min.y or f1.max.y != f2.max.y:
      inc fatDiffsTight
  for _ in 0 ..< 38:
    wTightRebuild.step(dt)
  let tightHash = worldStateHash(wTightRebuild)

  # Strategy 3 (Exact BVH state copy — simulates full DynamicBvh3D node/fatBounds snapshot)
  var wExact = w
  for _ in 0 ..< 38:
    wExact.step(dt)
  let exactHash = worldStateHash(wExact)

  echo fmt"[BVH Rapier#910 {label}] ref=0x{refHash:016X}"
  echo fmt"  Strategy1(naive update): fatDiffs={fatDiffsNaive} hash=0x{naiveHash:016X} match={naiveHash == refHash}"
  echo fmt"  Strategy2(tight rebuild): fatDiffs={fatDiffsTight} hash=0x{tightHash:016X} match={tightHash == refHash}"
  echo fmt"  Strategy3(exact bvh):     fatDiffs=0 hash=0x{exactHash:016X} match={exactHash == refHash}"

proc main() =
  # 1. CRC-32C RFC 3720 test vector check
  let tv = @[byte('1'), byte('2'), byte('3'), byte('4'), byte('5'), byte('6'), byte('7'), byte('8'), byte('9')]
  let cBit = crc32cBitwise(tv)
  let cLut = crc32cLut256(tv)
  let cSl4 = crc32cSlice4(tv)
  assert cBit == 0xE3069283'u32, fmt"Bitwise CRC-32C mismatch: 0x{cBit:08X}"
  assert cLut == 0xE3069283'u32, fmt"LUT-256 CRC-32C mismatch: 0x{cLut:08X}"
  assert cSl4 == 0xE3069283'u32, fmt"Slice-4 CRC-32C mismatch: 0x{cSl4:08X}"
  # Incremental check
  let cInc = crc32cSlice4(tv[4 .. ^1], crc32cSlice4(tv[0 .. 3]))
  assert cInc == 0xE3069283'u32
  assert crc32cSlice4(newSeq[byte](0)) == 0'u32
  echo fmt"[CRC-32C] RFC 3720 vector PASS: 0x{cSl4:08X} (bitwise == lut256 == slice4 == incremental)"

  # 2. CRC-32C throughput benchmark (64 KB and 1 MB)
  for sz in [1024, 65536, 1048576]:
    var buf = newSeq[byte](sz)
    for i in 0 ..< sz: buf[i] = byte((i * 131 + 17) and 0xFF)
    let iters = if sz == 1048576: 200 elif sz == 65536: 2000 else: 50000
    var acc = 0'u32
    let t0 = getMonoTime()
    for _ in 0 ..< iters: acc = acc xor crc32cBitwise(buf)
    let dtBit = inNanoseconds(getMonoTime() - t0).float64 * 1e-9
    let t1 = getMonoTime()
    for _ in 0 ..< iters: acc = acc xor crc32cLut256(buf)
    let dtLut = inNanoseconds(getMonoTime() - t1).float64 * 1e-9
    let t2 = getMonoTime()
    for _ in 0 ..< iters: acc = acc xor crc32cSlice4(buf)
    let dtSl4 = inNanoseconds(getMonoTime() - t2).float64 * 1e-9
    let mb = float64(sz) * float64(iters) / (1024.0 * 1024.0)
    echo fmt"[CRC-32C bench {sz:7}B] bitwise={mb/dtBit:7.1f} MB/s | lut256={mb/dtLut:7.1f} MB/s ({dtBit/dtLut:4.1f}x) | slice4={mb/dtSl4:8.1f} MB/s ({dtBit/dtSl4:5.1f}x) acc=0x{acc:08X}"

  # 3. 20,000-case fuzz harness on BinWriter / BinReader container
  var w: BinWriter
  let srcVals = @[-0.0'f64, 0.0'f64, 1.5'f64, -3.25'f64, 1e-12'f64, 1e12'f64]
  encodeTestContainer(w, srcVals)
  var decoded: seq[float64]
  assert decodeTestContainer(w.buf, decoded) == bceOk
  assert decoded.len == srcVals.len
  assert cast[uint64](decoded[0]) == 0'u64 # -0.0 canonicalized to +0.0

  var rng = 0x9E3779B97F4A7C15'u64
  proc nextU64(): uint64 =
    rng = rng xor (rng shl 13)
    rng = rng xor (rng shr 7)
    rng = rng xor (rng shl 17)
    rng

  var rejected = 0
  var accepted = 0
  for trial in 0 ..< 20000:
    var mut = w.buf
    let mode = int(nextU64() mod 6'u64)
    case mode
    of 0: # random truncation
      let cut = int(nextU64() mod uint64(mut.len))
      mut.setLen(cut)
    of 1: # single bit flip
      let bi = int(nextU64() mod uint64(mut.len))
      mut[bi] = mut[bi] xor byte(1'u8 shl (nextU64() and 7'u64))
    of 2: # length bomb with recomputed CRC!
      mut[16] = 0xFF'u8; mut[17] = 0xFF'u8; mut[18] = 0xFF'u8; mut[19] = 0x7F'u8
      let crc = crc32cSlice4(mut.toOpenArray(0, mut.len - 5))
      mut[mut.len - 4] = byte(crc and 0xFF'u32)
      mut[mut.len - 3] = byte((crc shr 8) and 0xFF'u32)
      mut[mut.len - 2] = byte((crc shr 16) and 0xFF'u32)
      mut[mut.len - 1] = byte((crc shr 24) and 0xFF'u32)
    of 3: # inject NaN float with valid CRC!
      for k in 0 ..< 8: mut[20 + k] = 0xFF'u8
      let crc = crc32cSlice4(mut.toOpenArray(0, mut.len - 5))
      mut[mut.len - 4] = byte(crc and 0xFF'u32)
      mut[mut.len - 3] = byte((crc shr 8) and 0xFF'u32)
      mut[mut.len - 2] = byte((crc shr 16) and 0xFF'u32)
      mut[mut.len - 1] = byte((crc shr 24) and 0xFF'u32)
    of 4: # random garbage bytes
      let n = int(nextU64() mod 128'u64)
      mut.setLen(n)
      for i in 0 ..< n: mut[i] = byte(nextU64() and 0xFF'u64)
    else: # bad version / bad magic with valid CRC
      mut[4] = byte(2 + (nextU64() mod 50'u64))
      let crc = crc32cSlice4(mut.toOpenArray(0, mut.len - 5))
      mut[mut.len - 4] = byte(crc and 0xFF'u32)
      mut[mut.len - 3] = byte((crc shr 8) and 0xFF'u32)
      mut[mut.len - 2] = byte((crc shr 16) and 0xFF'u32)
      mut[mut.len - 1] = byte((crc shr 24) and 0xFF'u32)
    let err = decodeTestContainer(mut, decoded)
    if err == bceOk: inc accepted else: inc rejected
  echo fmt"[Fuzz 20,000] rejected={rejected} accepted={accepted} (0 panics, 0 OOMs)"
  assert rejected == 20000 and accepted == 0

  # 4. GenSlotTable snapshot + 8/8 corruption rejection + zero-alloc check
  var t: ProtoSlotTable
  var handles: seq[cgArena.GenHandle]
  for _ in 0 ..< 10: handles.add(t.protoAlloc().h)
  assert t.protoFree(handles[2])
  assert t.protoFree(handles[5])
  assert t.protoFree(handles[7])
  let hRecycled = t.protoAlloc().h
  assert hRecycled.index == 2'u32 and hRecycled.gen == 2'u32

  var snap: GenSlotTableSnap
  var seen: seq[uint8]
  saveSlotTable(t, snap)
  # Mutate after snapshot
  let hPost1 = t.protoAlloc().h
  assert t.protoFree(handles[0])
  let hPost2 = t.protoAlloc().h
  # Restore
  assert restoreSlotTable(t, snap, seen) == sseOk
  # Next alloc MUST produce exact same handle as hPost1!
  let hReplay1 = t.protoAlloc().h
  assert hReplay1 == hPost1, fmt"Replay handle mismatch: {hReplay1} vs {hPost1}"
  discard hPost2

  # 8/8 corruption rejections
  var bad = snap; bad.slots[0].gen = 0'u32
  assert validateSlotSnap(bad, seen) == sseZeroGen
  bad = snap; bad.slots[0].denseIdx = 999'i32
  assert validateSlotSnap(bad, seen) == sseDenseIdxOutOfRange
  bad = snap; bad.denseToSlot[0] = 999'u32
  assert validateSlotSnap(bad, seen) == sseDenseToSlotOutOfRange
  bad = snap; bad.slots[0].denseIdx = 1'i32
  assert validateSlotSnap(bad, seen) == sseBijectionBroken
  bad = snap; bad.freeHead = bad.freeQueue.len + 1
  assert validateSlotSnap(bad, seen) == sseFreeHeadInvalid
  bad = snap; bad.freeQueue.add(999'u32)
  assert validateSlotSnap(bad, seen) == sseFreeSlotOutOfRange
  bad = snap; bad.freeQueue.add(0'u32) # slot 0 is alive
  assert validateSlotSnap(bad, seen) == sseFreeSlotAlive
  bad = snap; bad.freeQueue.add(bad.freeQueue[0]) # duplicate free slot
  assert validateSlotSnap(bad, seen) == sseDuplicateFreeSlot
  when defined(nimAllocStats):
    discard restoreSlotTable(t, snap, seen)
    let st0 = getAllocStats()
    for _ in 0 ..< 1000:
      saveSlotTable(t, snap)
      discard restoreSlotTable(t, snap, seen)
    let st1 = getAllocStats()
    let d = st1 - st0
    echo "[GenSlotTable] 1000x save+restore allocs=", d
    assert $d == "(allocCount: 0, deallocCount: 0)"
  echo "[GenSlotTable] FIFO handle replay PASS + 8/8 malformed snapshot rejections PASS"

  # 5. Rapier #910 BVH probe (f64 and f32)
  runBvhProbe[float64]("f64")
  runBvhProbe[float32]("f32")

main()
