import std/strformat
import ../src/snh_xpbd_lib

let mesh = buildKuhnBoxTetMesh[float64](2, 2, 2, vec3(1.0, 1.0, 1.0))
let (mu, lam, gamma) = lameParams(1e5, 0.35)
var elems: seq[TetElement[float64]] = @[]
for t in mesh.tets:
  elems.add initTetElement(mesh.verts, t, mu, lam)

var pos = mesh.verts
var invM = newSeq[float64](pos.len)
for i in 0 ..< invM.len: invM[i] = 1.0
for _ in 0 ..< 10:
  for el in elems:
    solveSnhCoupled(pos, invM, el, gamma, 1.0 / 600.0)
echo "Simulated ", elems.len, " Coupled 2x2 SNH tetrahedra cleanly."
