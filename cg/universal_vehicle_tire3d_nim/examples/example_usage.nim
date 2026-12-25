import std/strformat
import vehicle_tire3d_lib

let tire = defaultPassengerTire[float64]()
let combined = evalPacejkaCombined(tire, 4000.0, 0.08, 0.06, 0.0)
echo fmt"Pacejka combined: Fx={combined.fx:.1f} N, Fy={combined.fy:.1f} N, Mz={combined.mz:.2f} N*m"

var st = TireTransientState[float64]()
var omega = 45.0
for _ in 0 ..< 60:
  discard stepRelaxationAndWheelSpin(st, omega, tire, 4000.0, 14.0, 0.5, tire.r0, 1.2, 0.0, 0.0, 2500.0, 1.0 / 60.0)
echo fmt"After 1.0s braking: omega={omega:.3f} rad/s"

let lunar = apolloLunarSoil[float64]()
let tm = evalBekkerWongReece(lunar, 0.409, 0.229, 280.0, 0.20, 0.0)
echo fmt"Lunar soil (280 N, s=0.20): sinkage={tm.sinkage*1000.0:.2f} mm, drawbar={tm.drawbarPull:.2f} N, saturated={tm.saturated}"

let (dL, dR) = evalAckermann(0.20, 2.7, 1.6, 1.0)
let (tL, tR) = evalDifferential(dkTorsen, 1200.0, 25.0, 18.0, 0.0, 3.0)
echo fmt"Ackermann: L={dL:.4f} rad, R={dR:.4f} rad | Torsen split: L={tL:.1f}, R={tR:.1f} N*m"
