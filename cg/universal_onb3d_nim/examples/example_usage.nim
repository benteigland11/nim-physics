import std/strformat
import ../src/onb3d_lib

let n = onbVec3(0.0'f64, 0.0'f64, -1.0'f64)
let (t1, t2) = duffOnb(n)
let rep = reprojectTangent(n, onbVec3(0.0'f64, 1.0'f64, 0.0'f64), 2.0'f64, -1.0'f64)
echo &"n={n}, t1={t1}, t2={t2}, reprojected={rep}"
