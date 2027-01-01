## S86-9 regression: first 20 s of the 90 s hydraulic excavator cycle, float64 and float32,
## serial and 4 workers, with a repeated serial run.
import std/unittest
import nim_physics
import ../examples/hydraulic_excavator

suite "Build Slice 86 hydraulic excavator viability (20 s)":
  test "hydraulic excavator float64":
    check hydraulicExcavatorScene[float64](20)
  test "hydraulic excavator float32":
    check hydraulicExcavatorScene[float32](20)
