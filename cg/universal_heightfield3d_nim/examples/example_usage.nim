import std/math
import heightfield3d_lib

var heights = newSeq[float64](25)
for iz in 0 ..< 5:
  for ix in 0 ..< 5:
    heights[iz * 5 + ix] = 0.2 * sin(float64(ix)) * cos(float64(iz))
let hf = initHeightField(5, 5, 1.0, 1.0, heights, vec3(-2.0, 0.0, -2.0))
let hit = raycastHeightField(hf, vec3(0.3, 3.0, 0.7), vec3(0.0, -6.0, 0.0))
echo "HeightField ray hit=", hit.hit, " y=", hit.point.y, " tri=", hit.triIdx
