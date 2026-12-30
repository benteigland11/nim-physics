## Example usage of Mooring Cable3D.
##
## Demonstrates elastic catenary initialisation and tension-only XPBD stepping
## for a submerged mooring line in a steady ocean current.

import std/[math, strformat]
import mooring_cable3d_lib

proc runExample() =
  var lt = defaultMoorLineType[float64]()
  lt.diameter = 0.1
  lt.massPerLen = 500.0 / 9.81
  lt.ea = 1.0e8
  lt.cdNormal = 1.6
  lt.cdAxial = 0.05
  lt.caNormal = 1.0
  lt.caAxial = 0.0

  var env = defaultMoorEnv[float64]()
  env.waterY = 0.0
  env.rho = 1025.0
  env.g = 9.81
  env.seabedY = -50.0
  env.seabedEnabled = true
  env.current = moorVec3(0.5, 0.0, 0.0)

  let anchor = moorVec3(0.0, -49.95, 0.0)
  let fairlead = moorVec3(120.0, -5.0, 0.0)
  var line = initMoorLine(lt, 24, 150.0, anchor, fairlead, env)
  line.velDamping = 0.01

  let h = 1.0 / 240.0
  let grav = moorVec3(0.0, -9.81, 0.0)
  for step in 0 ..< 240:
    let t = float64(step) * h
    predictMoorNodes(line, env, nil, t, h, grav)
    for _ in 0 ..< line.iterations:
      solveMoorSweepEnv(line, env, h, 0, line.nSegments)
      solveMoorSweepEnv(line, env, h, 1, line.nSegments)
      for k in 0 .. line.nSegments:
        solveMoorSeabed(line, env, k)
      discard solveMoorEndEnv(line, env, false, h)
      discard solveMoorEndEnv(line, env, true, h)
    updateMoorVelocities(line, h)

  let tTop = segmentTension(line, line.nSegments - 1, h)
  let midPos = nodeWorldPos(line, line.nSegments div 2)
  echo &"Mooring Cable3D example: top tension = {tTop:.1f} N, mid y = {midPos.y:.2f} m"
  doAssert tTop > 0.0 and classify(tTop) notin {fcNan, fcInf, fcNegInf}
  doAssert line.compressiveCount == 0

runExample()

# Recompute cable tangents after moving a node.
block:
  var lt = defaultMoorLineType[float64]()
  lt.diameter = 0.1
  lt.massPerLen = 5.0
  lt.ea = 1.0e5
  let env = defaultMoorEnv[float64]()
  var line = initMoorLine(lt, 3, 3.0, moorVec3(0.0, 0.0, 0.0), moorVec3(3.0, 0.0, 0.0), env)
  updateMoorTangents(line)
  doAssert line.tangent[1] == moorVec3(1.0, 0.0, 0.0)
