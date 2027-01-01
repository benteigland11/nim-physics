## Example: extend a generic load with a proportional valve and print the cylinder state.
import std/strformat
import ../src/fluid_power_lib

let mass = 1500.0
let areaA = 0.01
let areaB = 0.006
let h = 1.0 / 240.0
var x = 0.2
var v = 0.0
var pA = 3.0e6
var pB = 2.0e6
for i in 0 ..< 480:
  let u = if i < 240: 0.6 else: 0.0
  let valve = valve43Areas(u, 1.0e-4, 0.02, 0.0)
  let f = chamberFlows(pA, pB, valve, 16.0e6, 0.2e6, 0.67, 850.0, 1.0e4)
  let ca = chamberCoeff(0.5, h, 1.2e9, areaA * x + 1.0e-4, f.qA, f.gA, areaA, 1.0)
  let cb = chamberCoeff(0.5, h, 1.2e9, areaB * (1.0 - x) + 1.0e-4, f.qB, f.gB, areaB, -1.0)
  let row = actuatorRow(0.5, h, pA, pB, areaA, areaB, 1.0e4, v, ca, cb)
  let vNew = solveSingleMass(row, h, mass, v, -10.0e3)
  let p = row.pressuresAt(pA, pB, vBar(0.5, vNew, v))
  x += h * vNew
  v = vNew
  pA = max(p.pA, 0.0)
  pB = max(p.pB, 0.0)
  if i mod 60 == 59:
    echo &"t={float(i + 1) * h:.2f} s  x={x:.4f} m  v={v:.4f} m/s  pA={pA / 1e6:.3f} MPa  pB={pB / 1e6:.3f} MPa"
echo &"locked frequency at x=0.5: {lockedFrequency(1.2e9, areaA, areaB, areaA * 0.5 + 1.0e-4, areaB * 0.5 + 1.0e-4, mass):.2f} Hz"
