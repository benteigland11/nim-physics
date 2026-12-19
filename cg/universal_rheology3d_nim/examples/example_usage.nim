import std/strformat
import ../src/rheology3d_lib

var bingham = defaultRheology[float64]()
bingham.kind = rkBingham
bingham.viscosity = 12.0
bingham.yieldStress = 150.0
bingham.regM = 200.0

var dp = defaultRheology[float64]()
dp.kind = rkDruckerPrager
dp.viscosity = 5.0
dp.yieldStress = 50.0
dp.frictionMuS = 0.6
dp.frictionMu2 = 0.85

let muB0 = evalEffectiveViscosity(bingham, 0.0, 0.0, 1500.0, 0.05)
let muB5 = evalEffectiveViscosity(bingham, 5.0, 0.0, 1500.0, 0.05)
let muDp = evalEffectiveViscosity(dp, 1.0, 400.0, 1600.0, 0.05)
echo &"Bingham mu_eff(gdot=0)={muB0:.2f} Pa*s, mu_eff(gdot=5)={muB5:.2f} Pa*s"
echo &"Drucker-Prager mu_eff(p=400 Pa, gdot=1)={muDp:.2f} Pa*s"

let a = SymMat3[float64](xx: 4.0, xy: 0.5, xz: 0.2, yy: 3.0, yz: -0.1, zz: 2.5)
let invA = invertSymMat3(a)
let y = mulSymMat3Vec3(a, 1.0, 2.0, 3.0)
let x = mulSymMat3Vec3(invA, y.x, y.y, y.z)
echo &"SymMat3 round-trip: ({x.x:.6f}, {x.y:.6f}, {x.z:.6f})"

let contact = evalMacklinGranularPair(0.0, 0.045, 0.0, 0.01, 0.0, 0.0, 0.05, 1.0, 0.0, 0.5, 0.4)
echo &"Macklin granular contact: hasContact={contact.hasContact} dp=({contact.dpIx:.5f}, {contact.dpIy:.5f}, {contact.dpIz:.5f})"
