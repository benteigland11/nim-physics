## Build Slice 84 viability scene as a regression test: the first 25 s of the dozer work site
## (examples/dozer_worksite.nim: accelerate, 180 deg pivot, start of the 20 deg climb) in
## float64 and float32, serial and 4 workers. The full 90 s scene runs from examples/.
## nim_physics is imported here too so generic mixins bind at instantiation.
import std/unittest
import nim_physics
import ../examples/dozer_worksite

suite "Build Slice 84 dozer work-site viability (25 s)":
  test "dozer work site float64":
    check scene[float64](25)
  test "dozer work site float32":
    check scene[float32](25)
