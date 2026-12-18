import std/strformat
import ../src/rigid_rotation_lib

let iBody = vec3(1.0, 2.0, 3.0)
var q = identityQuat[float64]()
var w = vec3(0.01, 3.0, 0.01)
var flips = 0
var prevSign = 1.0
for _ in 0 ..< 6000:
  stepRigidRotation(q, w, iBody, vec3(0.0, 0.0, 0.0), 1.0 / 60.0, gmSplitting)
  let wB = rotate(conj(q), w)
  if wB.y * prevSign < 0.0:
    inc flips
    prevSign = -prevSign
echo &"Dzhanibekov intermediate-axis flips in 100 s: {flips}"
