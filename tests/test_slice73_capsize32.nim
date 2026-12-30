## Build Slice 73 capsizing (Gilbert 1991) (float32).
import std/unittest
import nim_physics
import ./slice73_wall_gates

suite "Slice 73 capsizing float32":
  test "S73-3 capsizing (Gilbert 1991)": gateCapsize73[float32]([0.15, 0.5, 0.85])
