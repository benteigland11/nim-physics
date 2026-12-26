## Example: write and read a small tagged container protected by CRC-32C.

import binary_codec_lib

var w = initBinWriter(64)
w.putTag(['D', 'E', 'M', 'O'])
w.putU16(1)
let values = [-0.0'f64, 1.5, 2.25, -3.0]
let t = w.beginChunk(['V', 'A', 'L', 'S'])
w.putU32(uint32(values.len))
for v in values: w.putF64(v)
w.endChunk(t)
let crc = crc32c(w.data)
w.putU32(crc)

let d = w.data
echo "container bytes: ", d.len

# verify CRC over everything but the trailing 4 bytes
let stored = uint32(d[d.len - 4]) or (uint32(d[d.len - 3]) shl 8) or
             (uint32(d[d.len - 2]) shl 16) or (uint32(d[d.len - 1]) shl 24)
doAssert stored == crc32c(d.toOpenArray(0, d.len - 5))

var r = initBinReader(d.len - 4)
var tag: array[4, char]
var ver: uint16
doAssert r.getTag(d, tag) and tagEquals(tag, "DEMO")
doAssert r.getU16(d, ver) and ver == 1
var h: ChunkHeader
doAssert r.readChunkHeader(d, h) and tagEquals(h.tag, "VALS")
doAssert r.enterChunk(int(h.len))
let n = r.readCount(d, 1024, 8)
var outVals: seq[float64] = @[]
for _ in 0 ..< n:
  var v: float64
  doAssert r.getFloat(d, v)
  outVals.add(v)
doAssert r.leaveChunk()
doAssert r.err == bceOk and r.remaining == 0
doAssert outVals.len == 4
echo "values: ", outVals
echo "first value bits are +0.0: ", cast[uint64](outVals[0]) == 0'u64
