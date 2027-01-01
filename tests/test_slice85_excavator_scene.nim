## Build Slice 85 viability scene as a regression test: the first 35 s of the 30 t
## excavator work cycle (examples/excavator_cycle.nim: drive, pivot A, pivot B) in float64
## and float32, serial and 4 workers, with the pivot moments checked against the independent
## Wong-Chiang reference. The full 120 s scene runs from examples/.
import std/unittest
import nim_physics
import ../examples/excavator_cycle

suite "Build Slice 85 excavator work-cycle viability (35 s)":
  test "excavator cycle float64":
    check scene[float64](35)
  test "excavator cycle float32":
    check scene[float32](35)
