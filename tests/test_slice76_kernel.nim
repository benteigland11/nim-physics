## Build Slice 76 (Notes 303/304): pressure-field kernel gates.
import std/unittest
import nim_physics
import ./slice76_gates

suite "Slice 76 kernel float64":
  test "S76-1 sphere rho rule": gateKernelSphere76[float64]()
  test "S76-1 face-down box": gateKernelBox76[float64]()
  test "S76-1 tilted box": gateKernelTilted76[float64]()
  test "S76-1 sphere pairs": gateKernelPairs76[float64]()
  test "S76-4 kernel tilt sweep": gateKernelTiltSweep76[float64]()
