## Example: 3D Marine Hydrodynamics in a Directional JONSWAP Sea
## Demonstrates a floating barge carrying a rigid deck cargo crate, a 2-pontoon catamaran,
## and an analytic spherical buoy with 6x6 added mass and Prony Cummins radiation.

import std/[strformat, strutils, math]
import nim_physics

proc main() =
  var cfg = defaultSolverConfig[float64]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[float64](cfg = cfg, initialBodyCap = 16)
  w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 40.0)
  addDirectionalJonswapSpectrum(
    w.marineSystem.env, hs = 1.2, tp = 7.0, gamma = 3.3,
    nFreq = 16, nDir = 4, meanDirRad = 0.2, spreadS = 2.0
  )

  # 1. Floating barge + rigid deck crate
  let bargeShape = boxShape(vec3(3.0, 0.6, 1.5))
  var bDef = defaultBodyDef[float64](bargeShape, btDynamic, pos = vec3(0.0, 0.1, 0.0), mass = 9000.0)
  bDef.friction = 0.75
  bDef.linDamping = 0.05
  bDef.angDamping = 0.08
  let barge = w.createBody(bDef)
  let mBarge = w.marineSystem.attachMarineBody(
    barge, hullPartFromShape(bargeShape),
    addedMass = diagonalAddedMass[float64](1800.0, 6500.0, 3200.0, 4200.0, 6000.0, 11000.0),
    hasAddedMass = true,
    useKirchhoffCoriolis = true,
    useFroudeKrylov = true,
    useLongWaveDiffraction = true,
    morison = MorisonParams[float64](cdLin: 0.2, cdQuad: 0.8, cdAng: 0.5, areaRef: 6.0, lengthRef: 3.0)
  )
  discard w.marineSystem.addPronyTerm(mBarge, 1, PronyTerm[float64](alpha: 0.9, beta: 1.6, c: 1400.0, s: 300.0))

  let crateShape = boxShape(vec3(0.45, 0.35, 0.45))
  var cDef = defaultBodyDef[float64](crateShape, btDynamic, pos = vec3(0.2, 1.06, -0.1), mass = 160.0)
  cDef.friction = 0.8
  let crate = w.createBody(cDef)

  # 2. Compound 2-pontoon catamaran
  let pontoon = boxShape(vec3(2.5, 0.4, 0.4))
  let cat = w.createBody(defaultBodyDef[float64](boxShape(vec3(2.5, 0.4, 1.8)), btDynamic, pos = vec3(9.0, 0.0, 0.0), mass = 3200.0))
  discard w.marineSystem.attachMarineBody(
    cat,
    [
      hullPartFromShape(pontoon, localPos = vec3(0.0, 0.0, -1.4)),
      hullPartFromShape(pontoon, localPos = vec3(0.0, 0.0,  1.4))
    ],
    addedMass = diagonalAddedMass[float64](600.0, 2400.0, 1500.0, 3200.0, 2800.0, 4200.0),
    hasAddedMass = true,
    useFroudeKrylov = true,
    morison = MorisonParams[float64](cdLin: 0.15, cdQuad: 0.6, cdAng: 0.4, areaRef: 4.0, lengthRef: 2.5)
  )

  # 3. Analytic spherical buoy
  let buoyShape = sphereShape(0.6)
  let buoy = w.createBody(defaultBodyDef[float64](buoyShape, btDynamic, pos = vec3(-7.0, 0.0, 2.0), mass = 450.0))
  discard w.marineSystem.attachMarineBody(
    buoy, hullPartFromShape(buoyShape),
    addedMass = sphereAddedMass[float64](1025.0, 0.6),
    hasAddedMass = true,
    useFroudeKrylov = false,
    useLongWaveDiffraction = true,
    morison = MorisonParams[float64](cdLin: 0.1, cdQuad: 0.5, cdAng: 0.2, areaRef: 1.13, lengthRef: 1.2)
  )

  let dt = 1.0 / 60.0
  for step in 0 ..< 180:
    w.step(dt)
    if step in [0, 59, 119, 179]:
      let pb = w.bodyPos(barge)
      let pc = w.bodyPos(crate)
      let pcat = w.bodyPos(cat)
      let pbuoy = w.bodyPos(buoy)
      echo &"t={(step + 1).float * dt:4.2f}s | barge.y={pb.y:+.3f}m crate.y={pc.y:+.3f}m | cat.y={pcat.y:+.3f}m | buoy.y={pbuoy.y:+.3f}m"

  echo &"Final state hash = 0x{toHex(worldStateHash(w), 16)}"

main()
