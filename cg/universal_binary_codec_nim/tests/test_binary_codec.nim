import std/unittest
import binary_codec_lib

proc bytesOf(s: string): seq[byte] =
  result = newSeq[byte](s.len)
  for i in 0 ..< s.len: result[i] = byte(s[i])

suite "CRC-32C":
  test "RFC 3720 vector":
    check crc32c(bytesOf("123456789")) == 0xE3069283'u32
  test "empty":
    check crc32c(bytesOf("")) == 0'u32
  test "incremental equals one-shot":
    var data = newSeq[byte](1003)
    for i in 0 ..< data.len: data[i] = byte((i * 37 + 11) and 0xFF)
    let whole = crc32c(data)
    for split in [0, 1, 3, 4, 5, 20, 499, 1000, 1003]:
      let a = crc32c(data.toOpenArray(0, split - 1))
      let b = crc32cUpdate(a, data.toOpenArray(split, data.len - 1))
      check crc32cFinish(b) == whole

suite "Writer / reader":
  test "little-endian byte order":
    var w = initBinWriter(16)
    w.putU16(0x0201'u16)
    w.putU32(0x08070605'u32)
    w.putU64(0x100F0E0D0C0B0A09'u64)
    w.putI32(-2'i32)
    let d = w.data
    check d.len == 18
    check d[0] == 1 and d[1] == 2
    check d[2] == 5 and d[5] == 8
    check d[6] == 9 and d[13] == 0x10
    check d[14] == 0xFE and d[17] == 0xFF
    var r = initBinReader(d.len)
    var a: uint16
    var b: uint32
    var c: uint64
    var e: int32
    check r.getU16(d, a) and a == 0x0201'u16
    check r.getU32(d, b) and b == 0x08070605'u32
    check r.getU64(d, c) and c == 0x100F0E0D0C0B0A09'u64
    check r.getI32(d, e) and e == -2'i32
    check r.remaining == 0

  test "-0.0 canonicalization on write and read":
    var w = initBinWriter()
    w.putF64(-0.0)
    w.putF32(-0.0'f32)
    w.putFloat(-0.0'f64)
    for b in w.data: check b == 0
    # foreign -0.0 is accepted and canonicalized on read
    let neg: seq[byte] = @[0'u8, 0, 0, 0, 0, 0, 0, 0x80, 0, 0, 0, 0x80]
    var r = initBinReader(neg.len)
    var x: float64
    var y: float32
    check r.getF64(neg, x)
    check r.getF32(neg, y)
    check cast[uint64](x) == 0'u64
    check cast[uint32](y) == 0'u32

  test "NaN/Inf rejection":
    for bits in [0x7FF8000000000000'u64, 0x7FF0000000000000'u64, 0xFFF0000000000000'u64]:
      var d: seq[byte] = @[]
      for k in 0 ..< 8: d.add(byte((bits shr (k * 8)) and 0xFF))
      var r = initBinReader(d.len)
      var x: float64
      check not r.getF64(d, x)
      check r.err == bceNonFinite
    for bits in [0x7FC00000'u32, 0x7F800000'u32, 0xFF800000'u32]:
      var d: seq[byte] = @[]
      for k in 0 ..< 4: d.add(byte((bits shr (k * 8)) and 0xFF))
      var r = initBinReader(d.len)
      var x: float32
      check not r.getF32(d, x)
      check r.err == bceNonFinite

  test "truncation at every prefix length":
    var w = initBinWriter()
    w.putU64(42)
    let d = w.data
    for n in 0 ..< 8:
      var r = initBinReader(n)
      var x: uint64
      check not r.getU64(d, x)
      check r.err == bceTruncated

  test "bool validation":
    let d: seq[byte] = @[0'u8, 1, 2, 255]
    var r = initBinReader(d.len)
    var b: bool
    check r.getBool(d, b) and not b
    check r.getBool(d, b) and b
    check not r.getBool(d, b)
    check r.err == bceInvalidBool
    # sticky
    check not r.getBool(d, b)

  test "count caps":
    var w = initBinWriter()
    w.putU32(5)
    w.putU32(0x7FFFFFFF'u32)
    w.putU32(3)
    let d = w.data
    var r = initBinReader(d.len)
    check r.readCount(d, 10, 1) == 5
    check r.readCount(d, 100, 1) == 0
    check r.err == bceLimitExceeded
    var r2 = initBinReader(d.len)
    discard r2.readCount(d, 10, 1)
    discard r2.readCount(d, high(int), 1)
    check r2.readCount(d, 100, 4) == 0
    check r2.err == bceTruncated

suite "Tagged chunks":
  test "backpatched chunk lengths and unknown-chunk skip":
    var w = initBinWriter()
    let t1 = w.beginChunk(['A', 'A', 'A', '1'])
    w.putU32(7)
    w.endChunk(t1)
    let t2 = w.beginChunk(['Z', 'Z', 'Z', '9'])
    w.putBytes([1'u8, 2, 3])
    w.endChunk(t2)
    let d = w.data
    check d.len == 8 + 4 + 8 + 3
    check d[4] == 4 and d[16] == 3
    var r = initBinReader(d.len)
    var h: ChunkHeader
    check r.readChunkHeader(d, h)
    check tagEquals(h.tag, "AAA1") and h.len == 4
    check r.enterChunk(int(h.len))
    var v: uint32
    check r.getU32(d, v) and v == 7
    check r.leaveChunk()
    check r.readChunkHeader(d, h)
    check tagEquals(h.tag, "ZZZ9")
    check r.skipChunk(h)
    check r.remaining == 0

  test "chunk length beyond buffer is truncated":
    var w = initBinWriter()
    w.putTag(['A', 'A', 'A', '1'])
    w.putU32(100)
    let d = w.data
    var r = initBinReader(d.len)
    var h: ChunkHeader
    check not r.readChunkHeader(d, h)
    check r.err == bceTruncated

  test "leaveChunk detects unconsumed bytes":
    let d: seq[byte] = @[1'u8, 2, 3, 4]
    var r = initBinReader(d.len)
    check r.enterChunk(4)
    var x: uint8
    discard r.getU8(d, x)
    check not r.leaveChunk()
    check r.err == bceBadChunk

  test "CRC mismatch":
    var w = initBinWriter()
    w.putBytes(bytesOf("payload"))
    let crc = crc32c(w.data)
    w.putU32(crc)
    var d = w.data
    check crc32c(d.toOpenArray(0, d.len - 5)) == crc
    d[2] = d[2] xor 1
    check crc32c(d.toOpenArray(0, d.len - 5)) != crc
