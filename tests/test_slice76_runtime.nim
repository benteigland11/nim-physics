## Build Slice 76 (Notes 303/304): S76-7 hydroelastic determinism serial == par(1) == par(4), float64.
import std/unittest
import nim_physics
import ./slice76_gates

suite "Slice 76 runtime float64":
  test "S76-7 serial == parallel": check gateDeterminism76[float64]() == 17040241326431820534'u64
