## Build Slice 75 (Note 299/300): S75-6 light bodies and S75-8 determinism, float32.
import std/unittest
import nim_physics
import ./slice75_gates

suite "Slice 75 runtime float32":
  test "S75-6 light floating bodies (F2 guard)": gateLight75[float32]()
  test "S75-8 serial == parallel": check gateDeterminism75[float32]() == 16465269679947003065'u64
