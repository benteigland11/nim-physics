## Runnable Demo: 3D Orbital Mechanics, Lambert Transfer & 3-Body Figure-8 Choreography
##
## Showcases:
##   1. Earth J2 LEO rigid satellite with gravity-gradient attitude libration inside PhysicsWorld[float64]
##   2. Izzo (2015) 3D Lambert LEO -> GEO inclined transfer targeting & Kepler verification
##   3. Chenciner-Montgomery 3-body Figure-8 choreography coupled in PhysicsWorld[float64]

import std/[math, strformat]
import nim_physics

proc demoLeoGravityGradient() =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = zeroVec3[float64]()
  cfg.substeps = 2
  var sc = defaultSleepConfig[float64]()
  sc.timeBeforeSleep = 1e9
  var w = initWorld[float64](cfg, sc)

  let mu = 398600.4418
  let rEq = 6378.137
  let rOrb = rEq + 600.0
  let nMean = sqrt(mu / (rOrb * rOrb * rOrb))

  w.orbitalSystem.addCentralBody(
    mu = mu,
    rEq = rEq,
    j2 = 1.08262668e-3,
    j3 = -2.53265648e-6,
    j4 = -1.61962159e-6,
    omegaVec = vec3(0.0, 0.0, 7.2921159e-5),
    atmoRefRadius = rEq,
    atmoRho0 = 1.225e-11,
    atmoScaleHeight = 60.0
  )

  var bdef = defaultBodyDef[float64](
    boxShape(vec3(0.004, 0.0015, 0.0005)), btDynamic,
    pos = vec3(rOrb, 0.0, 0.0),
    rot = quatFromAxisAngle(vec3(0.0, 0.0, 1.0), 0.04),
    mass = 500.0
  )
  bdef.linVel = vec3(0.0, nMean * rOrb, 0.0)
  bdef.angVel = vec3(0.0, 0.0, nMean)
  bdef.linDamping = 0.0
  bdef.angDamping = 0.0
  let sat = w.createBody(bdef)
  w.orbitalSystem.addSpacecraft(sat, enableGravityGradient = true, dragAreaCd = 1.5e-6)

  for _ in 0 ..< 600:
    w.step(1.0)

  let pos = w.bodyPos(sat)
  let vel = w.bodyLinVel(sat)
  let el = cartesianToElements(toOrb(pos), toOrb(vel), mu)
  echo fmt"[LEO J2 + GG] t=600s r={length(pos):.3f} km a={el.a:.3f} km e={el.e:.6f} hash={worldStateHash(w)}"

proc demoLambertTransfer() =
  let mu = 398600.4418
  let r1 = orbVec3(7000.0, 0.0, 0.0)
  let r2 = orbVec3(0.0, 42164.0, 3500.0)
  let tof = 18900.0
  let sol = solveLambertIzzo(r1, r2, tof, mu, prograde = true)
  let checkProp = keplerPropagate(r1, sol.v1, mu, tof)
  let vCirc1 = orbVec3(0.0, sqrt(mu / orbNorm(r1)), 0.0)
  let dvDep = orbNorm(sol.v1 - vCirc1)
  let missKm = orbNorm(checkProp.r - r2)
  echo fmt"[Lambert LEO->GEO] valid={sol.valid} iters={sol.iters} dv_dep={dvDep:.4f} km/s miss={missKm:.3e} km"

proc demoFigure8World() =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = zeroVec3[float64]()
  cfg.substeps = 2
  var sc = defaultSleepConfig[float64]()
  sc.timeBeforeSleep = 1e9
  var w = initWorld[float64](cfg, sc)
  w.orbitalSystem.nbodyG = 1.0
  w.orbitalSystem.nbodyMode = onbDirect

  let initP = [
    vec3(0.97000436, -0.24308753, 0.0),
    vec3(-0.97000436, 0.24308753, 0.0),
    vec3(0.0, 0.0, 0.0)
  ]
  let initV = [
    vec3(0.4662036850, 0.4323657300, 0.0),
    vec3(0.4662036850, 0.4323657300, 0.0),
    vec3(-0.93240737, -0.86473146, 0.0)
  ]
  var bodies: array[3, BodyHandle]
  for i in 0 ..< 3:
    var bdef = defaultBodyDef[float64](
      sphereShape(0.05), btDynamic,
      pos = initP[i], rot = identityQuat[float64](), mass = 1.0
    )
    bdef.linVel = initV[i]
    bdef.linDamping = 0.0
    bdef.angDamping = 0.0
    bodies[i] = w.createBody(bdef)
    w.orbitalSystem.addNBodyMember(bodies[i])

  let steps = 1265
  let dt = 6.32591398 / float64(steps)
  for _ in 0 ..< steps:
    w.step(dt)
  let returnErr = length(w.bodyPos(bodies[0]) - initP[0])
  echo fmt"[Figure-8 World] 1 period returnErr={returnErr:.4e} hash={worldStateHash(w)}"

when isMainModule:
  demoLeoGravityGradient()
  demoLambertTransfer()
  demoFigure8World()
