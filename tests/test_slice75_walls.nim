## Build Slice 75 (Note 299/300): S75-3 escape coverage in resting mode, both precisions.
import std/unittest
import nim_physics
import ./slice75_gates

suite "Slice 75 wall sweep":
  test "S75-3 float64": gateWallSweep75[float64]()
  test "S75-3 float32": gateWallSweep75[float32]()
