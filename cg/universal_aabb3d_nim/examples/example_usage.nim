## Example usage of Aabb3D.

import aabb3d_lib

let boxA = aabbFromPoints([vec3(0.0, 0.0, 0.0), vec3(2.0, 1.0, 3.0)])
let boxB = expand(boxA, 0.25)
doAssert contains(boxB, boxA)
doAssert overlaps(boxA, boxB)

let idRot = Mat3[float64](cols: [
  vec3(1.0, 0.0, 0.0),
  vec3(0.0, 1.0, 0.0),
  vec3(0.0, 0.0, 1.0),
])
let shifted = transformed(boxA, idRot, vec3(5.0, -2.0, 1.0))
doAssert abs(surfaceArea(shifted) - surfaceArea(boxA)) < 1e-12
