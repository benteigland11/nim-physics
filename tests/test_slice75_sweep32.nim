## Build Slice 75 (Note 299/300): S75-5 adversarial resting sweep, float32.
import std/unittest
import nim_physics
import ./slice75_gates

suite "Slice 75 adversarial sweep float32":
  test "S75-5 h = 1/16 grid": gateAdversarial75[float32](false)
  test "S75-5 h = 1/32 subset": gateAdversarial75[float32](true)
