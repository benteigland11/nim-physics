## Build Slice 75 (Note 299/300): resting-mode tank containment, float64.
import std/unittest
import nim_physics
import ./slice75_gates

suite "Slice 75 resting mode float64":
  test "S75-1 resting heavy cube": gateResting75[float64]()
  test "S75-2 dry resting control": gateDry75[float64]()
  test "S75-4 forced escape recovery": gateForcedEscape75[float64]()
