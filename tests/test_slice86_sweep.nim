## S86-6: 108 adversarial hydraulic cases per precision, 5 s each, one integration step per frame.
import std/[math, strformat]
import nim_physics
proc expect(c: bool; msg: string) =
  if not c:
    echo "FAIL: ", msg
    quit(1)
include ./slice86_dynamics
include ./slice86_sweep

proc main() =
  let a = runSweep[float64]("f64 serial")
  let b = runSweep[float32]("f32 serial")
  expect(a.cases == 108 and a.bad == 0, "S86-6 float64")
  expect(b.cases == 108 and b.bad == 0, "S86-6 float32")
  echo "slice86 sweep: 216 cases OK"
main()
