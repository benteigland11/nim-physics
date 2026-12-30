## Build Slice 76 (Notes 303/304): S76-2 static rest-depth sweep and S76-8 adversarial sweep.
import std/unittest
import nim_physics
import ./slice76_gates

suite "Slice 76 sweeps float32":
  test "S76-2 sphere rest depth": gateRestDepth76[float32](false)
  test "S76-2 box rest depth": gateRestDepth76[float32](true)
  test "S76-8 adversarial": gateAdversarial76[float32]()
