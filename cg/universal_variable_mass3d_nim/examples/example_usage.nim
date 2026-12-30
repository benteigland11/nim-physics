## Drains a tank through a gimbaled engine and prints the ledger.
import std/math
import ../src/variable_mass3d_lib

var led: ExhaustLedger[float64]
var prop = 400.0
var pitch = 0.0
let dry = 100.0
let ve = 250.0
let axis = vv(0.0, 1.0, 0.0)
let (a1, a2) = perpendicularBasis(axis)
var v = vv(0.0, 0.0, 0.0)
for k in 0 ..< 50:
  let m0 = dry + prop
  let dm = min(prop, 2.0 * 0.01)
  prop -= dm
  let dv = ve * ln(m0 / (dry + prop))
  pitch = gimbalStep(pitch, 0.05, 0.2, 0.08, 0.01)
  let d = gimbalDirection(axis, a1, a2, pitch, 0.0)
  let J = vScale(d, (dry + prop) * dv)
  discard exhaustLedgerStep(led, dm, v, J, vv(0.0, -1.0, 0.0))
  v = vAdd(v, vScale(d, dv))
let col = tankColumnMassProps(0.4, 1.5, 800.0, prop, 1, 1.0, vv(0.0, 0.5, 0.0))
echo "propellant ", prop, " exhaust mass ", led.mass, " pitch ", pitch
echo "column com y ", col.com[1], " jet damping x ", jetDampingImpulse(0.02, vv(0.0, -1.0, 0.0), vv(0.1, 0.0, 0.0))[0]
