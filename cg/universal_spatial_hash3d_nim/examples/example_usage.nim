import std/strformat
import ../src/spatial_hash3d_lib

var pts: seq[Point3[float64]] = @[]
for z in 0 .. 3:
  for y in 0 .. 3:
    for x in 0 .. 3:
      pts.add point3(float64(x) * 0.5, float64(y) * 0.5, float64(z) * 0.5)

var grid = initSpatialHash3D[float64](0.6, pts.len)
grid.rebuild(pts, 0.6)
var pairs: seq[SpatialHashPair] = @[]
grid.queryPairs(pts, 0.55, pairs)
echo "Found ", pairs.len, " neighbor pairs among ", pts.len, " points."

# Subsequent steps reuse the same grid and output storage.
for step in 1 .. 3:
  for i in 0 ..< pts.len:
    if i mod 2 == 0:
      pts[i].y += 0.1
  grid.rebuild(pts, 0.6)
  grid.queryPairs(pts, 0.55, pairs)
  echo &"Step {step}: {pairs.len} neighbor pairs"
