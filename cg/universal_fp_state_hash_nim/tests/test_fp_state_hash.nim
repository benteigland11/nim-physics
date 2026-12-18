import std/unittest
import ../src/fp_state_hash_lib

suite "FpStateHasher tests":
  test "normalizes -0.0 and +0.0 identically for float32 and float64":
    var a64 = initFpStateHasher()
    var b64 = initFpStateHasher()
    a64.updateFloat(0.0'f64)
    b64.updateFloat(-0.0'f64)
    check a64.finish() == b64.finish()

    var a32 = initFpStateHasher()
    var b32 = initFpStateHasher()
    a32.updateFloat(0.0'f32)
    b32.updateFloat(-0.0'f32)
    check a32.finish() == b32.finish()

  test "distinguishes different sequences and ordering":
    var h1 = initFpStateHasher()
    var h2 = initFpStateHasher()
    h1.updateFloats([1.0'f64, 2.0'f64, 3.0'f64])
    h2.updateFloats([1.0'f64, 3.0'f64, 2.0'f64])
    check h1.finish() != h2.finish()

  test "repeatable across runs with custom seed":
    var h1 = initFpStateHasher(12345'u64)
    var h2 = initFpStateHasher(12345'u64)
    h1.updateFloats([0.25'f32, -1.5'f32, 42.0'f32])
    h2.updateFloats([0.25'f32, -1.5'f32, 42.0'f32])
    check h1.finish() == h2.finish()
