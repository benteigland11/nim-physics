import std/[math, strformat]
import ../src/aerodynamics3d_lib

echo "=== ISA 1976 Atmosphere ==="
for alt in [0.0, 5000.0, 11000.0, 15000.0, 20000.0, 25000.0, 32000.0]:
  let isa = evalIsa1976(alt)
  echo fmt"h={alt:7.1f} m: T={isa.temperature:6.2f} K, rho={isa.density:.6f} kg/m^3, a={isa.speedOfSound:.2f} m/s"

echo ""
echo "=== 360-deg Airfoil Polar (AR=8, e=0.9) ==="
let polar = AirfoilPolar[float64](
  clAlpha: 2.0 * PI, alphaZero: 0.0, alphaStall: 15.0 * PI / 180.0,
  cd0: 0.01, cm0: 0.0, aspectRatio: 8.0, oswaldE: 0.9,
)
for deg in [0.0, 5.0, 12.0, 20.0, 45.0, 90.0]:
  let pol = evalAirfoil360(polar, deg * PI / 180.0)
  echo fmt"alpha={deg:5.1f} deg: CL={pol.cl:7.4f}, CD={pol.cd:7.4f}, CM={pol.cm:7.4f}"

echo ""
echo "=== Hover Rotor BEMT ==="
let rotorPolar = AirfoilPolar[float64](
  clAlpha: 2.0 * PI, alphaZero: 0.0, alphaStall: 14.0 * PI / 180.0,
  cd0: 0.012, cm0: 0.0, aspectRatio: 1000.0, oswaldE: 1.0,
)
let rs = RotorSpec[float64](
  numBlades: 2, radius: 0.5, rHub: 0.08, chord: 0.05,
  theta0: 10.0 * PI / 180.0, twist: 0.0, polar: rotorPolar, nRadial: 20, nAzimuth: 72,
)
let hov = solveRotor(rs, 200.0, 0.0, 0.0, evalIsa1976(0.0).density)
echo fmt"T={hov.thrust:.4f} N, Q={hov.torque:.5f} Nm, vi={hov.vi:.4f} m/s, evals={hov.inflowEvals}"
