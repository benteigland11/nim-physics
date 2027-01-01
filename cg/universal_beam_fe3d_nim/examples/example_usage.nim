## Print the stiffness and mass seen by the tip of a clamped beam.
import beam_fe3d_lib

let p = initBeamProperties(length = 2.0, young = 7.0e10, shear = 2.7e10,
  area = 0.004, iy = 2.0e-6, iz = 6.0e-6, torsion = 8.0e-6, density = 2700.0)
let beam = assembleBeam(float64, p, 4)
let tip = beam.beamDof(4, 1)
echo "free degrees of freedom: ", beam.n
echo "tip diagonal stiffness: ", beam.k[tip*beam.n+tip], " N/m"
echo "tip diagonal mass: ", beam.m[tip*beam.n+tip], " kg"
