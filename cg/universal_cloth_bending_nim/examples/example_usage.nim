import std/strformat
import ../src/cloth_bending_lib

let flatVerts = @[
  vec3(-0.5, 0.0, 0.0),
  vec3(0.5, 0.0, 0.0),
  vec3(0.0, 0.6, 0.0),
  vec3(0.0, -0.6, 0.0),
]
let hinge = initBendHinge(flatVerts, 0, 1, 2, 3, compliance = 1e-2)
var pos = @[flatVerts[0], flatVerts[1], vec3(0.0, 0.5, 0.4), vec3(0.0, -0.5, 0.4)]
let invM = @[1.0, 1.0, 1.0, 1.0]
for _ in 0 ..< 20:
  solveDihedralBend(pos, invM, hinge, 1.0 / 600.0)
let res = signedDihedralAngleAndGrad(pos[0], pos[1], pos[2], pos[3])
echo "Relaxed dihedral angle (rad): ", res.theta
