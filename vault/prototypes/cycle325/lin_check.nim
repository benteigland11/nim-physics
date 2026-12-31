import std/[strformat]
import ../../../src/cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib
var p = defaultPassengerTire[float64]()
p.cRoll = 0
let fz = 1300.0*9.81/4
for drive in [0.0, 1.0, 10.0, 100.0, -1.0]:
  var st = TireTransientState[float64](u: 6.25842865023922001e-05)
  var om = 15.701969748
  let o = stepRelaxationAndWheelSpin(st, om, p, fz, 5.00023689990423392, 0.0, 0.32, 1.2, 0.0, drive, 0.0, 1.0/240.0)
  echo &"drive={drive} om={om:.9f} u={st.u:.6e} fx={o.fx:.3f}"
