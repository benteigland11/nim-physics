import std/math
import cfd_dem_closures_lib

let d = 0.0005
let umf = ergunUmf(2500.0, 1000.0, 0.001, d, 9.81, 0.45)
let dp = ergunPressureDrop(0.5 * umf, 0.45, d, 1000.0, 0.001, 0.16)
echo "Ergun minimum fluidization velocity: ", umf, " m/s"
echo "Wen-Yu minimum fluidization velocity: ", wenYuUmf(2500.0, 1000.0, 0.001, d, 9.81), " m/s"
echo "Pressure drop at half of Ergun U_mf: ", dp, " Pa"

let vt = schillerNaumannTerminal(2500.0, 1000.0, 0.001, d, 9.81)
let re = particleReynolds(1000.0, 0.001, d, vt)
echo "Terminal velocity: ", vt, " m/s; hindered: ", vt * pow(0.7, richardsonZakiN(re)), " m/s"

let l = initRegularLattice([4, 4, 4])
let s = trilinearWeights(l, [1.2, 1.5, 2.1])
var solid = newSeq[float64](64)
spreadLattice(s, 1.0, solid)
echo "Deposited amount sampled back: ", sampleLattice(s, solid)
