## Runnable Example: 3D Drucker-Prager Granular Column Collapse & Rigid-Body Coupling
##
## Demonstrates an end-to-end PhysicsWorld[float64] simulation where a 3D Drucker-Prager
## granular sand column collapses onto a sloped HeightField terrain and pushes a dynamic
## rigid box down-slope via two-way MLS-MPM <-> rigid-body Gauss-Seidel coupling.

import std/[math, strformat]
import nim_physics

proc main() =
  var wCfg = defaultSolverConfig[float64]()
  wCfg.gravity = vec3(0.0, -9.81, 0.0)
  wCfg.substeps = 2
  var w = initWorld[float64](wCfg)

  # Sloped HeightField terrain descending in +X
  let hfNx = 16'i32
  let hfNz = 16'i32
  var heights = newSeq[float64](int(hfNx * hfNz))
  for iz in 0 ..< int(hfNz):
    for ix in 0 ..< int(hfNx):
      let x = float64(ix) * 0.1
      heights[iz * int(hfNx) + ix] = max(0.08, 0.36 - 0.18 * x)
  let hf = initHeightField[float64](hfNx, hfNz, 0.1, 0.1, heights, vec3(0.0, 0.0, 0.0))
  discard w.createHeightFieldBody(hf, friction = 0.45, restitution = 0.0)

  # Dynamic rigid box sitting down-slope in the path of the granular flow
  let boxPos0 = vec3(0.72, 0.32, 0.50)
  let boxH = w.createBoxBody(
    vec3(0.06, 0.06, 0.10), boxPos0,
    mass = 0.4, friction = 0.35, restitution = 0.05
  )

  # 3D MLS-MPM Drucker-Prager granular column
  var mpm = initMlsMpmSystem[float64](
    nx = 24'i32, ny = 20'i32, nz = 20'i32,
    h = 0.05,
    origin = vec3(0.0, 0.0, 0.0),
    gravity = vec3(0.0, -9.81, 0.0),
    cflFactor = 0.4,
    maxSubsteps = 8'i32,
    wallFriction = 0.5,
    boundaryPad = 2'i32,
    couplingSweeps = 2'i32,
  )
  let sandMat = mpm.addMpmMaterial(mpmSand[float64](5e4, 0.3, 28.0))
  let nParticles = mpm.addMpmCylinder(
    baseCenter = vec3(0.38, 0.32, 0.50),
    radius = 0.09,
    height = 0.22,
    vel = zeroVec3[float64](),
    density = 1600.0,
    spacing = 0.025,
    matIdx = sandMat,
  )
  let sysIdx = w.addMlsMpmSystem(mpm)

  proc meanSandX(sys: MlsMpmSystem[float64]): float64 =
    var sx = 0.0
    for p in sys.core.particles:
      sx += p.pos.x
    sx / float64(sys.core.particles.len)

  let meanX0 = meanSandX(w.mpmSystems[sysIdx])
  var maxKe = 0.0
  let dt = 1.0 / 120.0
  for _ in 0 ..< 80:
    w.step(dt)
    let ke = w.mpmSystems[sysIdx].mpmKineticEnergy()
    if ke > maxKe: maxKe = ke

  let meanX1 = meanSandX(w.mpmSystems[sysIdx])
  let boxPos1 = w.bodyPos(boxH)
  let boxDisp = length(boxPos1 - boxPos0)
  let finalKe = w.mpmSystems[sysIdx].mpmKineticEnergy()

  echo &"=== MLS-MPM 3D Granular Collapse & Rigid Coupling ==="
  echo &"  particles: {nParticles}"
  echo &"  sand meanX: {meanX0:.4f} m -> {meanX1:.4f} m (runout dx={meanX1 - meanX0:.4f} m)"
  echo &"  rigid box:  ({boxPos0.x:.4f}, {boxPos0.y:.4f}) -> ({boxPos1.x:.4f}, {boxPos1.y:.4f}), |disp|={boxDisp:.4f} m"
  echo &"  MPM KE:     peak={maxKe:.4f} J, final={finalKe:.4f} J"

  doAssert meanX1 > meanX0 + 0.05, "Expected granular flow down-slope"
  doAssert boxDisp > 0.01, "Expected dynamic rigid box displacement"
  doAssert finalKe >= 0.0 and finalKe < 1e4, "Expected bounded particle kinetic energy"

main()
