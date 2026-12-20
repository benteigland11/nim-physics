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
