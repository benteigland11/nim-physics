import std/unittest
import morton3d_lib

suite "universal-morton3d-nim":
  test "corner and boundary unsigned round-trip exactness":
    let vals = [0'u32, 1'u32, 2'u32, 7'u32, 255'u32, 256'u32, 65535'u32, 65536'u32,
                0x100000'u32, 0x155555'u32, 0x0AAAAA'u32, MortonMaxCoord]
    for x in vals:
      for y in vals:
        for z in vals:
          let codeLut = encodeMorton3D(x, y, z)
          let codeMag = encodeMorton3DMagic(x, y, z)
          check codeLut == codeMag
          let dec = decodeMorton3D(codeLut)
          check dec.x == x
          check dec.y == y
          check dec.z == z

  test "bit-interleave axis positions":
    check encodeMorton3D(1'u32, 0'u32, 0'u32) == 1'u64
    check encodeMorton3D(0'u32, 1'u32, 0'u32) == 2'u64
    check encodeMorton3D(0'u32, 0'u32, 1'u32) == 4'u64
    check encodeMorton3D(MortonMaxCoord, MortonMaxCoord, MortonMaxCoord) == 0x7FFFFFFFFFFFFFFF'u64

  test "signed biased round-trip and clamping":
    let svals = [MortonMinSigned, -100000'i32, -1'i32, 0'i32, 1'i32, 100000'i32, MortonMaxSigned]
    for x in svals:
      for y in svals:
        for z in svals:
          let code = encodeMorton3DSigned(x, y, z)
          let dec = decodeMorton3DSigned(code)
          check dec.x == x
          check dec.y == y
          check dec.z == z
    # Clamping outside range
    let lo = decodeMorton3DSigned(encodeMorton3DSigned(MortonMinSigned - 500'i32, 0'i32, 0'i32))
    check lo.x == MortonMinSigned
    let hi = decodeMorton3DSigned(encodeMorton3DSigned(MortonMaxSigned + 500'i32, 0'i32, 0'i32))
    check hi.x == MortonMaxSigned

  test "deterministic pseudo-random 10,000 triples LUT vs Magic and decode":
    var state = 0x9E3779B97F4A7C15'u64
    for _ in 0 ..< 10_000:
      state = state * 6364136223846793005'u64 + 1442695040888963407'u64
      let x = uint32((state shr 1) and uint64(MortonMaxCoord))
      state = state * 6364136223846793005'u64 + 1442695040888963407'u64
      let y = uint32((state shr 1) and uint64(MortonMaxCoord))
      state = state * 6364136223846793005'u64 + 1442695040888963407'u64
      let z = uint32((state shr 1) and uint64(MortonMaxCoord))
      let c1 = encodeMorton3D(x, y, z)
      let c2 = encodeMorton3DMagic(x, y, z)
      check c1 == c2
      let dec = decodeMorton3D(c1)
      check dec == (x, y, z)

  test "relative cell key stays compact and monotonic":
    let k0 = mortonCellKeyRelative(-10'i32, -5'i32, 20'i32, -10'i32, -5'i32, 20'i32)
    check k0 == 0'u64
    let k1 = mortonCellKeyRelative(-9'i32, -5'i32, 20'i32, -10'i32, -5'i32, 20'i32)
    check k1 == 1'u64
    let kMax = mortonCellKeyRelative(100'i32, 100'i32, 100'i32, -10'i32, -5'i32, 20'i32)
    # All coordinates <= 110 (< 128 = 2^7), so code fits in 21 bits (< 2^21)
    check kMax < (1'u64 shl 21)
