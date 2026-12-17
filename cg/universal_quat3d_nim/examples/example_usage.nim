## Example usage of Quat3D.

import std/math
import quat3d_lib

let q = quatFromAxisAngle(vec3(0.0, 0.0, 1.0), PI / 2.0)
let rotated = rotate(q, vec3(1.0, 0.0, 0.0))
doAssert abs(rotated.x) < 1e-12
doAssert abs(rotated.y - 1.0) < 1e-12

let qNext = integrateWorldOmega(q, vec3(0.0, 0.0, 1.0), 0.1)
let m = toMat3(qNext)
let qRoundTrip = toQuat(m)
doAssert abs(abs(dot(qNext, qRoundTrip)) - 1.0) < 1e-12

let mid = slerp(identityQuat[float64](), q, 0.5)
doAssert abs(norm(mid) - 1.0) < 1e-12
