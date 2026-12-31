## Build Slice 76 (Note 304): S76-7 hydroelastic determinism under ARC reproduces the ORC digests checked
## in test_slice76_runtime*.
import std/unittest
import nim_physics
import ./slice76_gates

suite "Slice 76 ARC determinism":
  test "memory manager is ARC":
    const mm = when defined(gcArc): "ARC" elif defined(gcOrc): "ORC" else: "other"
    check mm == "ARC"
  test "S76-7 ARC float64 digest": check gateDeterminism76[float64]() == 8320975990516500487'u64
  test "S76-7 ARC float32 digest": check gateDeterminism76[float32]() == 5524355505716092209'u64
