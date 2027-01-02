## Slice 89 viability scene regression: 120 s flexible-array satellite slew.
import std/[unittest, math]
import nim_physics
from ../examples/satellite_array_slew import runSlew, reportSlew

proc sceneTests[T: SomeFloat](label: string) =
  suite "Slice 89 satellite slew " & label:
    test "full 120 s slew and hold":
      let r = runSlew[T]()
      reportSlew(r, label & " regression")
      check r.steps == 7200
      check r.finite
      check not r.growth
      check r.kappa > 0.8
      check r.momentumResidual <= (when T is float64: 1e-12 else: 1e-4)
      check r.energyResidual <= (when T is float64: 1e-5 else: 1e-4)
      check r.tipError <= 0.10
      check r.settleTime > 0.0 and r.settleTime <= 75.0
      check r.finalPointError <= (when T is float64: 1e-6 else: 1e-4)
      check r.allocs == 0

    test "short run: serial, 4 and 8 workers and restore give identical hashes":
      let a = runSlew[T](duration = 20.0)
      let b = runSlew[T](workers = 4, duration = 20.0)
      let c = runSlew[T](workers = 8, restoreAt = 601, duration = 20.0)
      check a.hash == b.hash
      check a.hash == c.hash

    test "Slice 88 lagged coupling diverges in this regime (negative control)":
      let r = runSlew[T](lagged = true, count = false)
      reportSlew(r, label & " lagged control")
      check (not r.finite) or r.growth

sceneTests[float64]("f64")
sceneTests[float32]("f32")
