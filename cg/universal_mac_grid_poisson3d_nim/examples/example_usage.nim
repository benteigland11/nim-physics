## Example: project a random velocity field in a closed box and report divergence before/after.
import std/[random, strformat]
import ../src/mac_grid_poisson3d_lib

let g = GridDims(nx: 16, ny: 16, nz: 16, periodic: [true, true, true])
let h = 1.0 / 16.0
let mask = newSeq[uint8](g.cellCount)
var r = initRand(42)
var u = newSeq[float](g.uCount)
var v = newSeq[float](g.vCount)
var w = newSeq[float](g.wCount)
for x in u.mitems: x = r.rand(2.0) - 1.0
for x in v.mitems: x = r.rand(2.0) - 1.0
for x in w.mitems: x = r.rand(2.0) - 1.0
for k in 0 ..< 16:
  for j in 0 ..< 16:
    u[g.uIndex(16, j, k)] = u[g.uIndex(0, j, k)]
    v[g.vIndex(j, 16, k)] = v[g.vIndex(j, 0, k)]
    w[g.wIndex(j, k, 16)] = w[g.wIndex(j, k, 0)]
let before = maxAbsDivergence(g, mask, h, u, v, w) * h
var p = newSeq[float](g.cellCount)
var rhs = newSeq[float](g.cellCount)
var s = initCgScratch[float](g)
let res = projectMac(g, mask, h, 0.01, u, v, w, p, rhs, 1e-12, 2000, s)
let after = maxAbsDivergence(g, mask, h, u, v, w) * h
echo &"max |div|*h before: {before:.3e}  after: {after:.3e}  (CG iterations: {res.iterations})"

var cachedResult = newSeq[float](g.cellCount)
applyPoissonCached(g, mask, p, cachedResult, s)
var directResult = newSeq[float](g.cellCount)
applyPoisson(g, mask, p, directResult)
doAssert cachedResult == directResult
echo "cached Poisson operator matches the direct operator"

echo "periodic neighbor of cell 0: ", cellNeighborAt(g, 0, 0, 0, 0, 0, -1)
doAssert cellNeighborAt(g, 0, 0, 0, 0, 0, -1) == 15
doAssert faceNeighborAt(g, 0, [0, 0, 0], 1, 1) == g.uIndex(0, 1, 0)
