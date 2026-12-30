## Prints the first slosh mode of a half-full cylinder and steps a pendulum bob.
import std/math
import ../src/slosh_emm_lib

let mode = dodgeCylinderMode[float64](0.5, 0.5)
echo "mass ratio ", mode.massRatio, " length ", mode.length, " hinge ", mode.hingeHeight
echo "frequency Hz ", naturalFrequencyHz[float64](0.5, 0.5, 9.81)
echo "damping ratio (water) ", mikishevDamping[float64](0.5, 0.5, 1e-6, 9.81)
var xb: SVec3[float64] = [mode.length * sin(0.05), -mode.length * cos(0.05), 0.0]
var vb: SVec3[float64] = [0.0, 0.0, 0.0]
for k in 0 ..< 100:
  discard sloshBobStep(xb, vb, 1.0, [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], 0.0, [0.0, -9.81, 0.0], mode.length, 0.0, 1e-3)
echo "bob x after 0.1 s ", xb[0]
