import std/strformat
import mls_mpm3d_lib

proc main() =
  var cfg = defaultMpmConfig[float64](nx = 20, ny = 20, nz = 20, h = 0.05)
  var core = initMpmCore(cfg)
  let sandMat = core.addMaterial(mpmSand[float64](5e4, 0.3, 30.0))
  let count = core.addParticleCylinder(
    baseCenter = mpmVec3(0.50, 0.12, 0.50),
    radius = 0.08,
    height = 0.20,
    vel = zeroMpmVec3[float64](),
    density = 1600.0,
    spacing = 0.025,
    matIdx = sandMat,
  )
  let ke0 = totalMpmKineticEnergy(core)
  for _ in 0 ..< 30:
    core.stepMpmCore(1e-3)
  let ke1 = totalMpmKineticEnergy(core)
  let (linMom, _) = totalMpmMomentum(core)
  echo &"MLS-MPM3D example: particles={count}, ke0={ke0:.4f} J, ke1={ke1:.4f} J, |P|={length(linMom):.4f}"

main()
