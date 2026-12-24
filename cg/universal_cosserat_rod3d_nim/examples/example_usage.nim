import std/strformat
import ../src/cosserat_rod3d_lib

proc main() =
  var rod = initStraightRodCore[float64](
    nElems = 8,
    length = 1.0,
    radius = 0.01,
    density = 1000.0,
    youngsE = 5e6,
    poissonNu = 0.3,
    damping = 2.0,
  )
  setNodeFixed(rod, 0, fixPos = true, fixRot = true)
  rod.planes.add(RodPlane[float64](normal: rodVec3(0.0, 1.0, 0.0), offset: -0.5, friction: 0.4))
  let h = 1.0 / 240.0
  let g = rodVec3(0.0, -9.81, 0.0)
  for _ in 0 ..< 120:
    stepRodCoreSubstep(rod, h, g)
  echo fmt"Tip position after 0.5s: ({rod.pos[^1].x:.4f}, {rod.pos[^1].y:.4f}, {rod.pos[^1].z:.4f})"

main()
