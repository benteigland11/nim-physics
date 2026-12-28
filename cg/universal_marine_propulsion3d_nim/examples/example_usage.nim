import std/[strformat, math]
import marine_propulsion3d_lib

let c = fourierCurve(b4_70Coeffs[float64]())
let hull = kvlcc2L7Hull[float64]()
let rud = kvlcc2L7Rudder[float64]()
for n in [2.05, -2.05]:
  let p = evalPropeller(c, 0.0, n, 4.0, 1025.0)
  let ur = rudderSlipstreamUR(0.0, 0.0, n, p.thrust, 4.0, 1025.0, 0.551, 0.914, 1.137, 0.1)
  echo &"bollard n={n:+.2f}: thrust={p.thrust/1000:.1f} kN, rudder inflow={ur:.5f} m/s"
let kt = kvlcc2L7PropellerCurve[float64]()
let u = 1.179
let n = 17.95
let wp = effectiveWake(0.40, 0.0, -0.69, 0.0)
let va = (1.0 - wp) * u
let pr = evalPropeller(kt, va, n, 0.216, 1025.0)
let ur = rudderSlipstreamUR(va, va, n, pr.thrust, 0.216, 1025.0, rud.kappa, rud.etaRatio, rud.eps, rud.blendCosBeta)
let rd = evalRudderMmg(rud, 1025.0, ur, u, 0.0, 0.0, 35.0 * PI / 180.0)
let hf = evalHullMmg(hull, 1025.0, u, 0.0, 0.0)
echo &"model ship: thrust={pr.thrust:.3f} N, uR={ur:.4f} m/s, rudder Y={rd.y:.3f} N, hull X={hf.x:.3f} N"
