## Build Slice 76 (Notes 303/304): hydroelastic world gates through step().
import std/unittest
import nim_physics
import ./slice76_gates

suite "Slice 76 world float32":
  test "S76-3 energy and COR": gateEnergy76[float32]()
  test "S76-4 resting box": gateRestingBox76[float32]()
  test "S76-5 Newton III and momentum": gateNewton76[float32]()
  test "S76-6 incline friction": gateFriction76[float32]()
  test "S76-7 snapshot round trip": gateSnapshot76[float32]()
