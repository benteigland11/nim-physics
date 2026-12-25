## Runnable Example: 3D Flight Dynamics (Glider Phugoid + Quadrotor IGE + Magnus Curveball)
##
## Run with: nim c -r -d:release --path:src examples/flight_dynamics.nim

import std/[math, strformat]
import nim_physics

echo "=== 1. 6-DoF Glider Phugoid ==="
block:
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.80665, 0.0)
  cfg.substeps = 4
  var w = initWorld[float64](cfg)
  let polar = AirfoilPolar[float64](
    clAlpha: 2.0 * PI, alphaZero: 0.0, alphaStall: 15.0 * PI / 180.0,
    cd0: 0.0, cm0: 0.0, aspectRatio: 8.0, oswaldE: 0.9,
  )
  let clA3D = finiteWingLiftSlope(2.0 * PI, 8.0, 0.9)
  let alphaTrim = arcsin(0.6 / clA3D)
  let vTrim = sqrt(2.0 * 10.0 * 9.80665 / (1.225 * 3.0 * 0.375 * 0.6))
  let glider = w.createBoxBody(vec3(0.6, 0.06, 1.5), vec3(0.0, 500.0, 0.0), mass = 10.0)
  discard w.aeroSystem.addLiftingSurface(
    glider, span = 3.0, chord = 0.375, polar = polar, nStrips = 24,
    tailArm = 0.9, tailArea = 0.25, tailIncidence = -7.0 * PI / 180.0, tailSlope = 3.5,
    groundEffect = false,
  )
  discard w.setBodyRot(glider, quatFromAxisAngle(vec3(0.0, 0.0, 1.0), alphaTrim))
  discard w.setBodyLinVel(glider, vec3(vTrim * 1.03, 0.0, 0.0))
  for _ in 0 ..< 600:
    w.step(1.0 / 60.0)
  let p = w.bodyPos(glider)
  let v = w.bodyLinVel(glider)
  echo fmt"After 10 s: pos=({p.x:.1f}, {p.y:.1f}, {p.z:.1f}) m, speed={length(v):.2f} m/s"

echo "=== 2. Quadrotor In-Ground-Effect Liftoff ==="
block:
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.80665, 0.0)
  cfg.substeps = 4
  var w = initWorld[float64](cfg)
  w.aeroSystem.groundY = 0.0
  let rPolar = AirfoilPolar[float64](
    clAlpha: 2.0 * PI, alphaZero: 0.0, alphaStall: 14.0 * PI / 180.0,
    cd0: 0.012, cm0: 0.0, aspectRatio: 1000.0, oswaldE: 1.0,
  )
  let rs = RotorSpec[float64](
    numBlades: 2, radius: 0.5, rHub: 0.08, chord: 0.05,
    theta0: 10.0 * PI / 180.0, twist: 0.0, polar: rPolar, nRadial: 12, nAzimuth: 36,
  )
  let hov = solveRotor(rs, 200.0, 0.0, 0.0, 1.225)
  let mass = 4.0 * hov.thrust / 9.80665
  let quad = w.createBoxBody(vec3(0.3, 0.08, 0.3), vec3(0.0, 0.35, 0.0), mass = mass)
  let arm = 0.35
  discard w.aeroSystem.addRotor(quad, rs,  200.0, hubOffset = vec3( arm, 0.0,  arm), groundEffect = true)
  discard w.aeroSystem.addRotor(quad, rs, -200.0, hubOffset = vec3(-arm, 0.0,  arm), groundEffect = true)
  discard w.aeroSystem.addRotor(quad, rs,  200.0, hubOffset = vec3(-arm, 0.0, -arm), groundEffect = true)
  discard w.aeroSystem.addRotor(quad, rs, -200.0, hubOffset = vec3( arm, 0.0, -arm), groundEffect = true)
  for _ in 0 ..< 120:
    w.step(1.0 / 60.0)
  echo fmt"After 2 s IGE liftoff: y={w.bodyPos(quad).y:.3f} m, vy={w.bodyLinVel(quad).y:.3f} m/s"

echo "=== 3. Magnus Curveball ==="
block:
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.80665, 0.0)
  cfg.substeps = 4
  var w = initWorld[float64](cfg)
  let ball = w.createSphereBody(0.0366, vec3(0.0, 1.8, 0.0), mass = 0.145)
  discard w.setBodyLinVel(ball, vec3(38.0, 0.0, 0.0))
  discard w.setBodyAngVel(ball, vec3(0.0, 220.0, 0.0))
  discard w.aeroSystem.addSphere(ball, radius = 0.0366, magnus = true)
  for _ in 0 ..< 30:
    w.step(1.0 / 60.0)
  let p = w.bodyPos(ball)
  echo fmt"After 0.5 s pitch: x={p.x:.2f} m, y={p.y:.2f} m, lateral break z={p.z:.3f} m"
