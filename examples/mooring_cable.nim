## Example: 3D Spread-Moored Buoy in a Directional JONSWAP Sea with Steady Current
## Demonstrates 4 catenary mooring lines with seabed touchdown, Morison drag,
## anisotropic added mass, and two-way coupling to a floating marine buoy.

import std/[strformat, strutils, math]
import nim_physics

proc main() =
  var cfg = defaultSolverConfig[float64]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[float64](cfg = cfg, initialBodyCap = 16)
  w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 30.0)
  addDirectionalJonswapSpectrum(
    w.marineSystem.env, hs = 1.0, tp = 6.5, gamma = 3.3,
    nFreq = 12, nDir = 4, meanDirRad = 0.2, spreadS = 2.0
  )

  # Floating buoy (4m x 1.6m x 4m, mass 8000 kg)
  let buoyShape = boxShape(vec3(2.0, 0.8, 2.0))
  var bDef = defaultBodyDef[float64](buoyShape, btDynamic, pos = vec3(0.0, 0.0, 0.0), mass = 8000.0)
  bDef.linDamping = 0.05
  bDef.angDamping = 0.08
  let buoy = w.createBody(bDef)
  discard w.marineSystem.attachMarineBody(
    buoy, hullPartFromShape(buoyShape),
    addedMass = diagonalAddedMass[float64](2000.0, 6000.0, 2000.0, 3500.0, 3500.0, 3500.0),
    hasAddedMass = true,
    useFroudeKrylov = true,
    morison = MorisonParams[float64](cdLin: 0.2, cdQuad: 0.8, cdAng: 0.4, areaRef: 4.0, lengthRef: 4.0)
  )

  # 4-line symmetric spread mooring with seabed touchdown and 0.6 m/s steady current
  w.setMooringEnvironment(waterY = 0.0, rho = 1025.0, depth = 30.0, seabedEnabled = true, useMarineEnv = true)
  w.setMooringCurrent(vec3(0.6, 0.0, 0.15))

  var lt = defaultMoorLineType[float64]()
  lt.diameter = 0.08
  lt.massPerLen = 35.0
  lt.ea = 4.0e7
  lt.dampingBA = -0.05
  lt.cdNormal = 1.6
  lt.cdAxial = 0.05
  lt.caNormal = 1.0
  lt.caAxial = 0.0
  lt.seabedMuAxial = 0.2
  lt.seabedMuTransverse = 0.5

  let dirs = [
    vec3( 1.0, 0.0,  0.0),
    vec3(-1.0, 0.0,  0.0),
    vec3( 0.0, 0.0,  1.0),
    vec3( 0.0, 0.0, -1.0)
  ]
  var lines: array[4, int32]
  for i, d in dirs:
    lines[i] = w.addMooringLine(
      lt, 24, 65.0,
      moorFixed(vec3(d.x * 52.0, -29.96, d.z * 52.0)),
      moorBody(buoy, vec3(d.x * 1.6, -0.5, d.z * 1.6))
    )

  let dt = 1.0 / 60.0
  for step in 0 ..< 180:
    w.step(dt)
    if step in [0, 59, 119, 179]:
      let pb = w.bodyPos(buoy)
      let t0 = w.mooringFairleadTension(lines[0])
      let t1 = w.mooringFairleadTension(lines[1])
      let t2 = w.mooringFairleadTension(lines[2])
      let t3 = w.mooringFairleadTension(lines[3])
      echo &"t={(step + 1).float * dt:4.2f}s | buoy=({pb.x:+.3f},{pb.y:+.3f},{pb.z:+.3f})m | T=[{t0:.0f}, {t1:.0f}, {t2:.0f}, {t3:.0f}] N"

  echo &"Final state hash = 0x{toHex(worldStateHash(w), 16)}"

main()
