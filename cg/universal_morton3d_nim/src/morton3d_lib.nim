## Pure-Nim, zero-dependency 21-bit 3D Morton (Z-order curve) encoding and decoding.
##
## Uses a compile-time 1 KB 8-bit lookup table (`Lut8`) for fast 63-bit bit-interleaving
## and magic-bit compaction for decoding. Supports unsigned 21-bit coordinates, signed
## biased coordinates, and relative-origin cell keys for constant-byte radix pass skipping.

const
  MortonMaxCoord* = 0x1FFFFF'u32   ## 21-bit unsigned coordinate maximum (2,097,151)
  MortonBias* = 1048576'i32        ## Signed bias covering [-1,048,576, +1,048,575]
  MortonMinSigned* = -MortonBias
  MortonMaxSigned* = MortonBias - 1'i32

func buildMortonLut8(): array[256, uint32] =
  for v in 0 ..< 256:
    var outBits = 0'u32
    for b in 0 ..< 8:
      if ((v shr b) and 1) != 0:
        outBits = outBits or (1'u32 shl (3 * b))
    result[v] = outBits

const
  MortonLut8 = buildMortonLut8()

func splitBy3Magic*(v: uint32): uint64 {.inline.} =
  ## Spreads the lower 21 bits of `v` so that consecutive bits are separated by 2 zero bits.
  var x = uint64(v and MortonMaxCoord)
  x = (x or (x shl 32)) and 0x001F00000000FFFF'u64
  x = (x or (x shl 16)) and 0x001F0000FF0000FF'u64
  x = (x or (x shl 8)) and 0x100F00F00F00F00F'u64
  x = (x or (x shl 4)) and 0x10C30C30C30C30C3'u64
  x = (x or (x shl 2)) and 0x1249249249249249'u64
  x

func splitBy3Lut8*(v: uint32): uint64 {.inline.} =
  ## Fast 1 KB LUT8 bit-interleave of the lower 21 bits of `v`.
  let u = v and MortonMaxCoord
  uint64(MortonLut8[u and 0xFF'u32]) or
    (uint64(MortonLut8[(u shr 8) and 0xFF'u32]) shl 24) or
    (uint64(MortonLut8[(u shr 16) and 0x1F'u32]) shl 48)

func compactBy3*(code: uint64): uint32 {.inline.} =
  ## Extracts every 3rd bit (starting at bit 0) from a 63-bit Morton code into a 21-bit uint32.
  var x = code and 0x1249249249249249'u64
  x = (x or (x shr 2)) and 0x10C30C30C30C30C3'u64
  x = (x or (x shr 4)) and 0x100F00F00F00F00F'u64
  x = (x or (x shr 8)) and 0x001F0000FF0000FF'u64
  x = (x or (x shr 16)) and 0x001F00000000FFFF'u64
  x = (x or (x shr 32)) and 0x00000000001FFFFF'u64
  uint32(x)

func encodeMorton3D*(x, y, z: uint32): uint64 {.inline.} =
  ## Encodes three 21-bit unsigned integers into a 63-bit 3D Morton Z-order code
  ## using the 1 KB Lut8 fast path (x at bits 0,3,6..., y at 1,4,7..., z at 2,5,8...).
  splitBy3Lut8(x) or (splitBy3Lut8(y) shl 1) or (splitBy3Lut8(z) shl 2)

func encodeMorton3DMagic*(x, y, z: uint32): uint64 {.inline.} =
  ## Reference magic-bit 21-bit 3D Morton encoder (bit-exact with `encodeMorton3D`).
  splitBy3Magic(x) or (splitBy3Magic(y) shl 1) or (splitBy3Magic(z) shl 2)

func decodeMorton3D*(code: uint64): tuple[x, y, z: uint32] {.inline.} =
  ## Decodes a 63-bit 3D Morton code back into three 21-bit unsigned coordinates.
  (compactBy3(code), compactBy3(code shr 1), compactBy3(code shr 2))

func clampSignedCoord(v: int32): uint32 {.inline.} =
  let c = if v < MortonMinSigned: MortonMinSigned
          elif v > MortonMaxSigned: MortonMaxSigned
          else: v
  uint32(int64(c) + int64(MortonBias))

func encodeMorton3DSigned*(ix, iy, iz: int32): uint64 {.inline.} =
  ## Encodes three signed 3D integer cell coordinates in [-1,048,576, +1,048,575]
  ## (clamped if outside range) into a 63-bit 3D Morton code.
  encodeMorton3D(clampSignedCoord(ix), clampSignedCoord(iy), clampSignedCoord(iz))

func decodeMorton3DSigned*(code: uint64): tuple[x, y, z: int32] {.inline.} =
  ## Decodes a biased signed 63-bit 3D Morton code back into signed int32 coordinates.
  let u = decodeMorton3D(code)
  (int32(u.x) - MortonBias, int32(u.y) - MortonBias, int32(u.z) - MortonBias)

func clampRelCoord(v, minV: int32): uint32 {.inline.} =
  let diff = int64(v) - int64(minV)
  if diff <= 0'i64:
    0'u32
  elif diff >= int64(MortonMaxCoord):
    MortonMaxCoord
  else:
    uint32(diff)

func mortonCellKeyRelative*(ix, iy, iz, minX, minY, minZ: int32): uint64 {.inline.} =
  ## Encodes a 3D cell coordinate relative to `(minX, minY, minZ)` clamped to 21-bit
  ## unsigned range. Shifting to a non-negative relative origin concentrates upper bytes
  ## to zero, enabling constant-byte pass skipping in LSD radix sorts.
  encodeMorton3D(
    clampRelCoord(ix, minX),
    clampRelCoord(iy, minY),
    clampRelCoord(iz, minZ),
  )
