## Slice 88: wind-turbine viability scene regression.
import std/[unittest, math]
import nim_physics
from ../examples/wind_turbine_spinup import runTurbine, turbineReference, reportTurbine

proc sceneTests[T: SomeFloat]() =
  let label = $T
  suite "Slice 88 wind turbine " & label:
    test "reference amplitude from full finite elements":
      let r = turbineReference()
      check r > 0.0
      check classify(r) notin {fcNan, fcInf, fcNegInf}

    test "short turbine run with parallel stepping and restore":
      let a = runTurbine[T](duration = 1.0)
      let b = runTurbine[T](workers = 4, restoreAt = 31, duration = 1.0)
      check a.hash == b.hash
      check a.allocs == 0
      check b.allocs == 0
      check a.motorInput > 0.0

    test "full 180 s turbine cycle":
      let r = runTurbine[T]()
      reportTurbine(r, label & " regression")
      check r.steps == 10800
      check r.relativeError <= 0.03
      check r.slope < 0.01
      check r.residual < 1e-4
      check r.allocs == 0
      check abs(r.finalSpeed) < 1e-3

sceneTests[float64]()
sceneTests[float32]()
