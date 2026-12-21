import std/[strformat, math]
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

var buoy = defaultThermalBuoyancy[float64]()
buoy.kind = tbkBoussinesq; buoy.beta = 2e-3; buoy.tRef = 300.0
let aBuoy = evalBoussinesqAccel(buoy, 350.0, 0.0, -9.81, 0.0)
var mar = defaultMarangoni[float64]()
mar.kind = mkConservativeCss; mar.sigmaT = -1e-3; mar.tRef = 300.0
let piSurf = evalMarangoniStressTensor(mar, 0.0, -500.0, 0.0, 310.0, 0.0021)
var sbc = defaultThermalSurfaceBc[float64]()
sbc.enabled = true; sbc.hConv = 50.0; sbc.emissivity = 0.85; sbc.tAmbient = 300.0
let (qSurf, dqNeg) = evalSurfaceHeatFluxJac(sbc, 1000.0)
echo &"Buoyancy a_y={aBuoy.y:.4f} m/s^2, Marangoni Pi_xx={piSurf.xx:.3f} Pa, SurfaceBC q={qSurf:.1f} W/m^2, dQdTNeg={dqNeg:.2f}"

# v1.3.0: Interfacial CSS, Carman-Kozeny Darcy-Forchheimer & multi-physics CFL
var dMush = defaultDarcyPorous[float64]()
dMush.kind = dpkMushyCarmanKozeny
let alphaMush = evalCarmanKozenyAlpha(dMush, 0.0, 6093.0)
let (vx1, _, _) = solveImplicitDarcyForchheimer(1.0, 0.0, 0.0, 0.01, alphaMush, 0.0, 1.0)
var mpCfl = defaultMultiPhysicsCfl[float64]()
mpCfl.enableCapillary = true
let nCap = computeMultiPhysicsCflSubsteps(1.0 / 60.0, 0.01, 0.021, 0.0, 9.81, 0.0, 0.0, 100.0, 0.5, 0.0, 0.45, 0.25, 1, 64, mpCfl)
echo &"Carman-Kozeny arrest |v1|={vx1:.3e} m/s, capillary CFL nSub={nCap}"

# v1.4.0: TL-CSS wetting & heterogeneous Robin/Neumann thermal wall kernels
let wet = initWettingModel[float64](0.0728, 45.0 * PI / 180.0)
let fTl = evalTripleLineYoungForce(1e-6, wet.sigma0, cos(wet.contactAngleRad), 100.0, wet.xiWallTl, 0.0, 0.0, 1.0, -10.0, 0.0, 0.0)
let gEff = evalRobinWallConductance(10.0, 400.0, 50.0, 0.01, 0.5)
let pWall = evalWallImposedFluxPower(1000.0, 0.01)
echo &"TL-CSS Fz={fTl.z:.4e} N, Robin-Cleary G_eff={gEff:.4f} W/K, Imposed flux P={pWall:.2f} W"

# v1.5.0: Dynamic wetting & solid-solid thermal contact conductance
var dwet = initWettingModel[float64](0.0728, 80.0 * PI / 180.0)
dwet.thetaRecRad = 50.0 * PI / 180.0; dwet.thetaAdvRad = 110.0 * PI / 180.0
dwet.hysteresisVelScale = 0.01; dwet.coxVoinovLogRatio = 10.0; dwet.coxVoinovViscosity = 0.001
let cAdv = evalDynamicWettingCosTheta(dwet, dwet.sigma0, dwet.contactAngleRad, dwet.thetaRecRad, dwet.thetaAdvRad, 0.1, 0.001, 2.0)
var cmyDemo = defaultThermalContactModel[float64]()
cmyDemo.kind = tccCmyPlastic; cmyDemo.roughnessRms = 1e-6; cmyDemo.asperitySlope = 0.1
cmyDemo.microhardness = 1e9; cmyDemo.apparentArea = 1e-4
let gCmy = evalSolidContactConductance(cmyDemo, 100.0, 200.0, 50.0)
echo &"Dynamic wetting cos(theta_d)={cAdv:.4f}, CMY G_c(50 N)={gCmy:.4f} W/K"
let boilDemo = waterAtmNukiyamaBoiling[float64](0.25)
let (qBoilDemo, hMajDemo, regDemo) = evalNukiyamaFluxAndMajorant(boilDemo, 420.0)
echo &"v1.10.0 Nukiyama @ 420 K: regime={regDemo}, q={qBoilDemo/1e3:.2f} kW/m^2, h_maj={hMajDemo:.1f} W/(m^2 K)"

let wsggEx = initWsggPreset[float64](wpkSmithRatio2, 0.3)
let deEx = evalDeltaEddington(0.4, 2.5, 0.8)
echo "WSGGM eps(1500K, 0.3)=" & $evalWsggTotalEmissivity(wsggEx, 1500.0, 0.3) & " betaTr=" & $deEx.betaTr
