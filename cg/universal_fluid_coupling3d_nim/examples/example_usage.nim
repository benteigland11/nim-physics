import std/strformat
import fluid_coupling3d_lib

let verts = @[
  fcVec3(0.0, 0.0, 0.0),
  fcVec3(0.1, 0.0, 0.0),
  fcVec3(0.1, 0.1, 0.0),
  fcVec3(0.0, 0.1, 0.0),
]
let tris = @[[0'i32, 1'i32, 2'i32], [0'i32, 2'i32, 3'i32]]
let binding = buildDeformableSurfaceBinding(verts, tris, 0.105, 1000.0, dskTriCentroid, 0.0)
var samplePos: seq[FcVec3[float64]]
updateDeformableSamplePositions(binding, verts, samplePos)
echo fmt"Built {binding.triVerts.len} barycentric Akinci samples; Psi[0]={binding.restPsi[0]:.4f} kg"

let piDemo = FcSymMat3[float64](xx: -5.0, yy: 0.0, zz: -5.0)
let (jF, jS) = evalCoupledMarangoniPairImpulse(piDemo, fcVec3(100.0, 0.0, 0.0), 0.125, 1000.0, 0.125, 0.005)
echo fmt"CSS Marangoni pair impulse |jF+jS|={length(jF + jS):.3e} N*s"

let (pF, pS, pAng) = evalPorousRigidDarcyImpulse(fcVec3(1.0, 0.0, 0.0), fcVec3(0.0, 0.0, 0.0), fcVec3(0.05, 0.0, 0.0), 0.125, 2.0, 50.0, 0.01, 1e4, 5.0, 1'i32)
echo fmt"Two-way porous rigid drag |pF+pS|={length(pF + pS):.3e} N*s, |angImp|={length(pAng):.3e} N*m*s"

# v1.6.0: Coupled TL-CSS wall reaction & porous SoftBody / Articulation drag
let (tlS, tlAng) = evalCoupledTripleLineWallReaction(fcVec3(0.0, 0.0, 0.25), fcVec3(0.01, 0.02, 0.03), fcVec3(-0.02, 0.0, 0.0), 1e-6, 100.0, 1e-4, 0.01)
let (psF, _) = evalPorousSoftDarcyImpulse(fcVec3(2.0, -0.5, 0.3), [zeroFcVec3[float64](), zeroFcVec3[float64](), zeroFcVec3[float64]()], [0.5, 0.3, 0.2], [0.0, 10.0, 10.0], [4'i32, 4'i32, 4'i32], 0.05, 0.01, 5000.0, 50.0, true)
let (paF, paS) = evalPorousArtLinkDarcyImpulse(fcVec3(1.5, -0.4, 0.2), zeroFcVec3[float64](), 0.5, 25.0, 0.01, 2000.0, 20.0, 16'i32)
echo fmt"v1.6.0 TL reaction |tlS|={length(tlS):.3e}, |tlAng|={length(tlAng):.3e}, Soft |psF|={length(psF):.3e}, Art |paF+paS|={length(paF + paS):.3e}"

# v1.7.0: Pair-aggregated solid-solid contact conduction & implicit thermal step
var sNodes = @[
  FcSolidThermalNode[float64](temperature: 400.0, heatCapacity: 500.0, conductivity: 200.0, heatSourceW: 10.0),
  FcSolidThermalNode[float64](temperature: 300.0, heatCapacity: 800.0, conductivity: 100.0, heatSourceW: 0.0),
]
let cmyM = FcThermalContactModel[float64](kind: fcTccCmyPlastic, roughnessRms: 1e-6, asperitySlope: 0.1, microhardness: 1e9, apparentArea: 1e-4)
var sEdges: seq[FcSolidThermalEdge[float64]]
aggregateSolidThermalEdges(@[(0'i32, 1'i32, 20.0), (1'i32, 0'i32, 20.0)], sNodes, cmyM, sEdges)
stepImplicitSolidThermalNetwork(sNodes, sEdges, 0.5)
echo fmt"v1.7.0 solid contact: edges={sEdges.len}, G={sEdges[0].conductance:.4f} W/K, T=({sNodes[0].temperature:.3f}, {sNodes[1].temperature:.3f}) K"
let fcBoil = waterAtmFcNukiyamaWallBoiling[float64](0.25)
let (fcQ, fcG, fcR) = evalFcNukiyamaWallFluxAndMajorant(fcBoil, 430.0, 1e-4)
echo fmt"v1.12.0 wall boiling @ 430 K: regime={fcR}, Q={fcQ:.2f} W, G_maj={fcG:.4f} W/K"

var mbHits = 0
let (mbG, mbF) = evalFcMultiBandRadEdgeMajorant([0.5, 0.3, 0.2, 0.1, 0.0],
  [0.4, 0.3, 0.2, 0.1, 0.0], [0.4, 0.3, 0.2, 0.1, 0.0], [0.4, 0.3, 0.2, 0.1, 0.0], [0.0, 0.0, 0.0, 0.0, 0.0],
  4, 1500.0, 1200.0, 5.670374419e-8, mbHits)
echo "Multi-band PCG gEff=" & $mbG & " flux=" & $mbF
