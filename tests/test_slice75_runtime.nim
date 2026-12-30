## Build Slice 75 (Note 299/300): S75-6 light bodies and S75-8 determinism, float64.
import std/unittest
import nim_physics
import ./slice75_gates

suite "Slice 75 runtime float64":
  test "S75-6 light floating bodies (F2 guard)": gateLight75[float64]()
  test "S75-8 serial == parallel": check gateDeterminism75[float64]() == 8040094615230088052'u64
