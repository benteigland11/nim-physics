import std/[strformat]
import ../../../src/cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib
proc g[T](dr: T) =
  var p = defaultPassengerTire[T]()
  p.cRoll = T(0)
  let fz = T(1300)*T(9.81)/T(4)
  var sts: array[4, TireTransientState[T]]
  sts[0].u = T(6.25842865023922001e-05)
  var om = [T(15.701969748), T(0), T(0), T(0)]
  let v = T(5.00023689990423392)
  let r = T(0.32); let iW = T(1.2); let h = T(1)/T(240)
  var s0 = sts[0]; var o0 = om[0]
  discard stepRelaxationAndWheelSpin(s0, o0, p, fz, v, T(0), r, iW, T(0), T(0), T(0), h)
  var s1 = sts[0]; var o1 = om[0]
  discard stepRelaxationAndWheelSpin(s1, o1, p, fz, v, T(0), r, iW, T(0), dr, T(0), h)
  var s2 = sts[0]; var o2 = om[0]
  let outp = stepRelaxationAndWheelSpin(s2, o2, p, fz, v, T(0), r, iW, T(0), T(0), T(0), h)
  echo &"const0 {o0:.9f} runtime({dr}) {o1:.9f} const0-nodiscard {o2:.9f}"
g[float64](0.0)
