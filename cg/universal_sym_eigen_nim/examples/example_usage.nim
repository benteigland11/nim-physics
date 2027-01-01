## Natural frequencies of two masses connected by springs.
import std/math
import sym_eigen_lib

let stiffness = [3.0, -1.0, -1.0, 3.0]
let mass = [1.0, 0.0, 0.0, 2.0]
let modes = solveGeneralizedEigen[float64](stiffness, mass, 2)
for i in 0 ..< modes.count:
  echo "mode ", i, ": ", sqrt(modes.values[i]), " rad/s; shape = [",
       modes.vectors[i], ", ", modes.vectors[2+i], "]"
