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
