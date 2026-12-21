import std/strformat
import ../src/view_factor3d_lib

let rotId = vfIdentityQuat[float64]()
let rotFlip = vfQuatFromAxisAngle(vfVec3(1.0, 0.0, 0.0), 3.141592653589793)
var patches = @[
  initQuadPatch[float64](0.5, 0.5, 0.9, VfTransform[float64](translation: vfVec3(0.0, 0.0, 0.0), rotation: rotId)),
  initQuadPatch[float64](0.5, 0.5, 0.9, VfTransform[float64](translation: vfVec3(0.0, 0.0, 1.0), rotation: rotFlip)),
]
var enc = initDynamicViewFactorEnclosure(patches, closedEnclosure = false, raysPerPatch = 1024, sampler = qskRobertsR4)
discard enc.refreshEnclosure()
let fMat = enc.viewFactorMatrix()
echo &"Parallel 1x1 plates at sep=1m: F12={fMat[1]:.5f}, W12={enc.wMat[1]:.5f}"

let reflDir = reflectSpecularDir(vfVec3(0.0, 0.0, -1.0), vfVec3(0.0, 0.0, 1.0))
echo "Specular reflected z=" & $reflDir.z
