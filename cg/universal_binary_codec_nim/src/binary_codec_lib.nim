## Universal Binary Codec (Nim): little-endian binary writer/reader,
## Slicing-by-4 CRC-32C, and tagged chunk envelopes.
##
## Pure Nim, zero dependencies. Floats are written in IEEE-754 binary32/binary64
## with `-0.0` canonicalized to `+0.0`; readers apply the same canonicalization
## and reject NaN/Inf. Readers are sticky-error: once an error is recorded,
## subsequent reads are no-ops and return zero values.

import std/math

type
  BinCodecError* = enum
    bceOk
    bceTruncated
    bceBadMagic
    bceBadVersion
    bcePrecisionMismatch
    bceBadChecksum
    bceBadFlags
    bceInvalidEnum
    bceInvalidBool
    bceNonFinite
    bceLimitExceeded
    bceTrailingBytes
    bceBadChunk

# ---------------------------------------------------------------------------
# CRC-32C (Castagnoli, reflected polynomial 0x82F63B78), Slicing-by-4
# ---------------------------------------------------------------------------

const Crc32cPoly = 0x82F63B78'u32

func buildCrc32cSlice4(): array[4, array[256, uint32]] {. compileTime .} =
  for i in 0 ..< 256:
    var c = uint32(i)
    for _ in 0 ..< 8:
      if (c and 1'u32) != 0'u32:
        c = (c shr 1) xor Crc32cPoly
      else:
        c = c shr 1
    result[0][i] = c
  for i in 0 ..< 256:
    var c = result[0][i]
    for k in 1 ..< 4:
      c = (c shr 8) xor result[0][int(c and 0xFF'u32)]
      result[k][i] = c

const Crc32cSlice4 = buildCrc32cSlice4()

func crc32cUpdateRaw(state: uint32; data: openArray[byte]): uint32 {.inline.} =
  ## `state` is the internal (pre-final-xor) CRC register.
  var crc = state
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
  crc

func crc32c*(data: openArray[byte]; initCrc: uint32 = 0'u32): uint32 =
  ## CRC-32C of `data`, optionally continuing from a previous `crc32c` result.
  not crc32cUpdateRaw(not initCrc, data)

func crc32cUpdate*(crc: uint32; data: openArray[byte]): uint32 {.inline.} =
  ## Incremental form: `crc` is a finalized CRC (0 to start). Returns a finalized CRC.
  crc32c(data, crc)

func crc32cFinish*(crc: uint32): uint32 {.inline.} =
  ## Finalized CRCs need no extra post-processing; provided for API symmetry.
  crc

# ---------------------------------------------------------------------------
# Writer
# ---------------------------------------------------------------------------

type
  BinWriter* = object
    buf: seq[byte]

func initBinWriter*(cap: int = 0): BinWriter =
  BinWriter(buf: newSeqOfCap[byte](max(0, cap)))

proc reset*(w: var BinWriter) {.inline.} =
  ## Clears content but keeps capacity.
  w.buf.setLen(0)

func len*(w: BinWriter): int {.inline.} = w.buf.len

func data*(w: BinWriter): lent seq[byte] {.inline.} = w.buf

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

proc putI32*(w: var BinWriter; v: int32) {.inline.} =
  w.putU32(cast[uint32](v))

proc putBool*(w: var BinWriter; v: bool) {.inline.} =
  w.buf.add(if v: 1'u8 else: 0'u8)

proc putF32*(w: var BinWriter; v: float32) {.inline.} =
  let c = if v == 0.0'f32: 0.0'f32 else: v
  w.putU32(cast[uint32](c))

proc putF64*(w: var BinWriter; v: float64) {.inline.} =
  let c = if v == 0.0'f64: 0.0'f64 else: v
  w.putU64(cast[uint64](c))

proc putFloat*[T: SomeFloat](w: var BinWriter; v: T) {.inline.} =
  when sizeof(T) == 4:
    w.putF32(float32(v))
  else:
    w.putF64(float64(v))

proc putBytes*(w: var BinWriter; data: openArray[byte]) =
  let oldLen = w.buf.len
  w.buf.setLen(oldLen + data.len)
  for i in 0 ..< data.len:
    w.buf[oldLen + i] = data[i]

proc putTag*(w: var BinWriter; tag: array[4, char]) {.inline.} =
  for k in 0 ..< 4:
    w.buf.add(byte(tag[k]))

proc patchU32*(w: var BinWriter; pos: int; v: uint32) {.inline.} =
  ## Overwrites 4 bytes at `pos` (must be within the written range).
  if pos < 0 or pos + 4 > w.buf.len: return
  w.buf[pos]     = byte(v and 0xFF'u32)
  w.buf[pos + 1] = byte((v shr 8) and 0xFF'u32)
  w.buf[pos + 2] = byte((v shr 16) and 0xFF'u32)
  w.buf[pos + 3] = byte((v shr 24) and 0xFF'u32)

proc beginChunk*(w: var BinWriter; tag: array[4, char]): int {.inline.} =
  ## Writes `tag` and a zero length placeholder; returns a token for `endChunk`.
  w.putTag(tag)
  result = w.buf.len
  w.putU32(0'u32)

proc endChunk*(w: var BinWriter; token: int) {.inline.} =
  ## Backpatches the payload length of the chunk opened by `beginChunk`.
  let payloadLen = w.buf.len - (token + 4)
  if payloadLen < 0: return
  w.patchU32(token, uint32(payloadLen))

# ---------------------------------------------------------------------------
# Reader
# ---------------------------------------------------------------------------

type
  BinReader* = object
    ## Reads from a caller-owned `openArray[byte]` passed to each getter.
    ## `limit` bounds the readable region (used for chunk sub-readers).
    pos*: int
    limit*: int
    err*: BinCodecError
    savedLimits: array[8, int]
    depth: int

func initBinReader*(len: int; start: int = 0): BinReader =
  BinReader(pos: max(0, start), limit: max(0, len), err: bceOk, depth: 0)

func remaining*(r: BinReader): int {.inline.} =
  max(0, r.limit - r.pos)

func fail*(r: var BinReader; e: BinCodecError) {.inline.} =
  if r.err == bceOk and e != bceOk:
    r.err = e

func ok*(r: BinReader): bool {.inline.} = r.err == bceOk

func need(r: var BinReader; n: int): bool {.inline.} =
  if r.err != bceOk: return false
  if n < 0 or r.pos + n > r.limit:
    r.err = bceTruncated
    return false
  true

func getU8*(r: var BinReader; buf: openArray[byte]; dst: var uint8): bool {.inline.} =
  if not r.need(1): return false
  if r.pos >= buf.len:
    r.err = bceTruncated
    return false
  dst = buf[r.pos]
  inc r.pos
  true

func getU16*(r: var BinReader; buf: openArray[byte]; dst: var uint16): bool {.inline.} =
  if not r.need(2): return false
  if r.pos + 2 > buf.len:
    r.err = bceTruncated
    return false
  dst = uint16(buf[r.pos]) or (uint16(buf[r.pos + 1]) shl 8)
  r.pos += 2
  true

func getU32*(r: var BinReader; buf: openArray[byte]; dst: var uint32): bool {.inline.} =
  if not r.need(4): return false
  if r.pos + 4 > buf.len:
    r.err = bceTruncated
    return false
  dst = uint32(buf[r.pos]) or
        (uint32(buf[r.pos + 1]) shl 8) or
        (uint32(buf[r.pos + 2]) shl 16) or
        (uint32(buf[r.pos + 3]) shl 24)
  r.pos += 4
  true

func getU64*(r: var BinReader; buf: openArray[byte]; dst: var uint64): bool {.inline.} =
  if not r.need(8): return false
  if r.pos + 8 > buf.len:
    r.err = bceTruncated
    return false
  var v = 0'u64
  for k in 0 ..< 8:
    v = v or (uint64(buf[r.pos + k]) shl (k * 8))
  dst = v
  r.pos += 8
  true

func getI32*(r: var BinReader; buf: openArray[byte]; dst: var int32): bool {.inline.} =
  var u: uint32
  if not r.getU32(buf, u): return false
  dst = cast[int32](u)
  true

func getBool*(r: var BinReader; buf: openArray[byte]; dst: var bool): bool {.inline.} =
  var b: uint8
  if not r.getU8(buf, b): return false
  if b > 1'u8:
    r.err = bceInvalidBool
    return false
  dst = b == 1'u8
  true

func getF32*(r: var BinReader; buf: openArray[byte]; dst: var float32): bool {.inline.} =
  var bits: uint32
  if not r.getU32(buf, bits): return false
  let v = cast[float32](bits)
  if classify(v) in {fcNan, fcInf, fcNegInf}:
    r.err = bceNonFinite
    return false
  dst = if v == 0.0'f32: 0.0'f32 else: v
  true

func getF64*(r: var BinReader; buf: openArray[byte]; dst: var float64): bool {.inline.} =
  var bits: uint64
  if not r.getU64(buf, bits): return false
  let v = cast[float64](bits)
  if classify(v) in {fcNan, fcInf, fcNegInf}:
    r.err = bceNonFinite
    return false
  dst = if v == 0.0'f64: 0.0'f64 else: v
  true

func getFloat*[T: SomeFloat](r: var BinReader; buf: openArray[byte]; dst: var T): bool {.inline.} =
  when sizeof(T) == 4:
    var v: float32
    if not r.getF32(buf, v): return false
    dst = T(v)
  else:
    var v: float64
    if not r.getF64(buf, v): return false
    dst = T(v)
  true

func getTag*(r: var BinReader; buf: openArray[byte]; dst: var array[4, char]): bool {.inline.} =
  if not r.need(4): return false
  if r.pos + 4 > buf.len:
    r.err = bceTruncated
    return false
  for k in 0 ..< 4:
    dst[k] = char(buf[r.pos + k])
  r.pos += 4
  true

func readCount*(r: var BinReader; buf: openArray[byte]; maxCount: int;
                minRecordBytes: int): int =
  ## Reads a u32 count and checks it against `maxCount` (bceLimitExceeded) and
  ## against the remaining bytes (count * minRecordBytes, bceTruncated) before
  ## the caller allocates. Returns 0 on error.
  var raw: uint32
  if not r.getU32(buf, raw): return 0
  if uint64(raw) > uint64(max(0, maxCount)):
    r.err = bceLimitExceeded
    return 0
  let minBytes = max(0, minRecordBytes)
  if uint64(raw) * uint64(minBytes) > uint64(r.remaining()):
    r.err = bceTruncated
    return 0
  int(raw)

func skip*(r: var BinReader; n: int): bool {.inline.} =
  if not r.need(n): return false
  r.pos += n
  true

func enterChunk*(r: var BinReader; chunkLen: int): bool =
  ## Restricts subsequent reads to the next `chunkLen` bytes.
  if not r.need(chunkLen): return false
  if r.depth >= r.savedLimits.len:
    r.err = bceBadChunk
    return false
  r.savedLimits[r.depth] = r.limit
  inc r.depth
  r.limit = r.pos + chunkLen
  true

func leaveChunk*(r: var BinReader; requireConsumed: bool = true): bool =
  ## Restores the enclosing limit. With `requireConsumed`, unread bytes left in
  ## the chunk record bceBadChunk.
  if r.depth <= 0:
    r.fail(bceBadChunk)
    return false
  var good = true
  if requireConsumed and r.err == bceOk and r.pos != r.limit:
    r.err = bceBadChunk
    good = false
  dec r.depth
  r.limit = r.savedLimits[r.depth]
  if r.pos > r.limit: r.pos = r.limit
  good and r.err == bceOk

# ---------------------------------------------------------------------------
# Tagged chunk helpers
# ---------------------------------------------------------------------------

type
  ChunkHeader* = object
    tag*: array[4, char]
    len*: uint32
    payloadStart*: int

func readChunkHeader*(r: var BinReader; buf: openArray[byte]; dst: var ChunkHeader): bool =
  var tag: array[4, char]
  var l: uint32
  if not r.getTag(buf, tag): return false
  if not r.getU32(buf, l): return false
  if uint64(l) > uint64(r.remaining()):
    r.err = bceTruncated
    return false
  dst = ChunkHeader(tag: tag, len: l, payloadStart: r.pos)
  true

func skipChunk*(r: var BinReader; h: ChunkHeader): bool {.inline.} =
  ## Skips the payload of a chunk whose header was just read.
  if r.pos != h.payloadStart:
    r.fail(bceBadChunk)
    return false
  r.skip(int(h.len))

func tagEquals*(tag: array[4, char]; s: string): bool {.inline.} =
  if s.len != 4: return false
  for k in 0 ..< 4:
    if tag[k] != s[k]: return false
  true
