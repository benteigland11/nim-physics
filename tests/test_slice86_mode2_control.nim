## S86-7(b): recovering pressures from v+ (forbidden mode 2) must fail S86-1 or S86-3.
## S86-4 planted leak: 1% extra inflow into A, omitted from the energy ledger, must be detected.
import std/[math, strformat, strutils]
import nim_physics

var failures: seq[string]
proc expect(c: bool; msg: string) =
  if not c: failures.add msg

include ./slice86_naya
include ./slice86_dynamics

proc check(c: bool; msg: string) =
  if not c:
    echo "FAIL: ", msg
    quit(1)

proc leakRun[T](label: string; fault: uint8): float =
  var r = makeRig[T](2000, 1.2e9, 0.5, substeps = 4, friction = 2e4, fLoad = 150e3)
  r.w.plantHydraulicFault(r.c, fault)
  let l0 = r.w.hydraulicLedger(r.c)
  let dt = T(1) / T(240)
  for i in 0 ..< 5 * 240:
    let t = float(i) / 240.0
    let u = if t < 0.5: 0.0 elif t < 3.0: 0.3 else: 0.15
    discard r.w.setValveCommand(r.c, T(u))
    r.w.applyForce(r.b, vec3(T(-150e3), T(0), T(0)))
    r.w.step(dt)
  let l = r.w.hydraulicLedger(r.c)
  let residual = float(l.pumpWork) - float(l.throttleLoss) - float(l.mechanicalWork) -
    float(l.compression) - float(l.floorLoss) - (float(l.fluidStorage) - float(l0.fluidStorage))
  result = abs(residual) / abs(float(l.pumpWork))
  echo &"[{label}] S86-4 planted leak={fault == 2}: fluid residual={result:.4e} pump={float(l.pumpWork):.1f} J"

proc controls[T](label: string; rf: NayaRef) =
  let normal = leakRun[T](label, 0)
  let leaked = leakRun[T](label, 2)
  let tol = when T is float32: 1e-4 else: 1e-12
  check(normal <= tol, &"{label} normal ledger {normal}")
  check(leaked > 5e-3, &"{label} planted leak not detected: {leaked}")

  failures.setLen(0)
  testNaya[T](label & " planted mode 2", nil, rf, 0.6, 1)
  testFrequency[T](label & " planted mode 2", nil, 1)
  for f in failures: echo "detected: ", f
  var detected = false
  for f in failures:
    if f.contains("S86-1") or f.contains("S86-3"): detected = true
  check(detected, &"{label} planted mode 2 was not detected")
  echo &"[{label}] S86-7(b) planted mode 2 detected by {failures.len} gate assertions"

proc main() =
  let rf = nayaReference()
  controls[float64]("f64", rf)
  controls[float32]("f32", rf)
  echo "slice86 negative controls: detected in f64 and f32"
main()
