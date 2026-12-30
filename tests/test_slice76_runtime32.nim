## Build Slice 76 (Notes 303/304): S76-7 hydroelastic determinism serial == par(1) == par(4), float32.
import std/unittest
import nim_physics
import ./slice76_gates

suite "Slice 76 runtime float32":
  test "S76-7 serial == parallel": check gateDeterminism76[float32]() == 11299681789951204387'u64
