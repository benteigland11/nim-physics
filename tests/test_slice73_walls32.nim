## Build Slice 73 contact-backed tank walls (float32).
import std/unittest
import nim_physics
import ./slice73_wall_gates

suite "Slice 73 tank walls float32":
  test "wall bodies lifecycle": gateWalls73[float32]()
  test "S73-2 resting heavy cube": gateResting73[float32]()
  test "S73-4 adversarial wall sweep": gateWallSweep73[float32]()
