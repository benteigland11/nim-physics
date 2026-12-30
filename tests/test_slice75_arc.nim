## Build Slice 75 (Note 300): S75-7 default (Slice 73 clamp) is unchanged, and S75-8 resting-mode
## determinism under ARC reproduces the ORC digests checked in test_slice75_runtime*.
import std/unittest
import nim_physics
import ./slice75_gates

suite "Slice 75 legacy default and ARC determinism":
  test "memory manager is ARC":
    const mm = when defined(gcArc): "ARC" elif defined(gcOrc): "ORC" else: "other"
    check mm == "ARC"
  test "S75-7 default config reproduces Slice 73 (float64)": gateLegacy75[float64]()
  test "S75-7 default config reproduces Slice 73 (float32)": gateLegacy75[float32]()
  test "S75-8 ARC float64 digest": check gateDeterminism75[float64]() == 8040094615230088052'u64
  test "S75-8 ARC float32 digest": check gateDeterminism75[float32]() == 16465269679947003065'u64
