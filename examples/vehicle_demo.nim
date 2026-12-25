## Build Slice 50 Demo: 3D Passenger Car & Apollo Lunar Rover on Deformable HeightField.
##
## Demonstrates:
##   1. 4-wheel passenger car with Pacejka MF5.2/6.1 combined-slip tires, Ackermann steering,
##      anti-roll bars, LSD differential, acceleration -> cornering -> locked braking.
##   2. 4-wheel Apollo LRV climbing a 10-degree lunar HeightField under g = 1.62 m/s^2
##      with Bekker-Wong-Reece deformable regolith terramechanics.

import std/[math, strformat]
import nim_physics

block passengerCarDemo:
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0)
  cfg.substeps = 2
  var w = initWorld[float64](cfg)
  discard w.createBody(defaultBodyDef[float64](
    boxShape(vec3(500.0, 1.0, 500.0)), btStatic, pos = vec3(0.0, -1.0, 0.0)
  ))

  let vi = w.makeFourWheelVehicle(
    vec3(0.0, 0.89, 0.0), mass = 1500.0, kSusp = 28000.0, cSusp = 3500.0, arbK = 15000.0,
    tireF = sportTire[float64](), tireR = sportTire[float64](),
  )
  let ch = w.vehicleSystem.vehicles[int(vi)].chassis
  var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
  let dt = 1.0 / 60.0

  # Phase 1: Accelerate for 2.0 s
  ctrl.throttle = 0.75
  ctrl.steerAngle = 0.0
  w.setVehicleControls(vi, ctrl)
  for _ in 0 ..< 120:
    w.step(dt)
  let vAccel = length(w.arena.states[int(w.arena.denseIndex(ch))].linVel)

  # Phase 2: Corner left for 1.5 s
  ctrl.throttle = 0.35
  ctrl.steerAngle = 0.12
  w.setVehicleControls(vi, ctrl)
  for _ in 0 ..< 90:
    w.step(dt)
  let yawRate = w.arena.states[int(w.arena.denseIndex(ch))].angVel.y

  # Phase 3: Full brake to rest for 3.0 s
  ctrl.throttle = 0.0
  ctrl.steerAngle = 0.0
  ctrl.brake = 1.0
  ctrl.maxBrakeTorque = 10000.0
  w.setVehicleControls(vi, ctrl)
  for _ in 0 ..< 180:
    w.step(dt)
  let vFinal = length(w.arena.states[int(w.arena.denseIndex(ch))].linVel)
  let pFinal = w.arena.sims[int(w.arena.denseIndex(ch))].pos
  echo fmt"[Passenger Car] vAccel={vAccel:.2f} m/s | cornerYawRate={yawRate:.3f} rad/s | vFinal={vFinal:.4f} m/s | pos=({pFinal.x:.2f}, {pFinal.y:.2f}, {pFinal.z:.2f})"

block lunarRoverDemo:
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -1.62, 0.0)
  cfg.substeps = 1
  var w = initWorld[float64](cfg)

  let nx = 41
  let nz = 21
  let cell = 1.0
  let slopeRad = 10.0 * PI / 180.0
  var heights = newSeq[float64](nx * nz)
  for iz in 0 ..< nz:
    for ix in 0 ..< nx:
      heights[iz * nx + ix] = (float64(ix) * cell - 10.0) * tan(slopeRad)
  let hf = initHeightField[float64](nx, nz, cell, cell, heights, origin = vec3(-10.0, 0.0, -10.0))
  let hTerrain = w.createHeightFieldBody(hf)
  w.registerBodySoil(hTerrain, apolloLunarSoil[float64]())

  let qSlope = quatFromAxisAngle(vec3(0.0, 0.0, 1.0), slopeRad)
  let nSlope = rotate(qSlope, vec3(0.0, 1.0, 0.0))
  let vi = w.makeFourWheelVehicle(
    nSlope * 0.85, mass = 690.0, kSusp = 4000.0, cSusp = 600.0,
    wheelInertia = 0.8, wheelbase = 2.30, trackWidth = 1.80,
    wheelRadius = 0.406, wheelWidth = 0.23, restLength = 0.45,
    minLength = 0.08, hardpointY = -0.15,
    chassisHalfExtents = vec3(1.4, 0.3, 0.9), awd = true,
  )
  let ch = w.vehicleSystem.vehicles[int(vi)].chassis
  discard w.setBodyRot(ch, qSlope)
  var ctrl = w.vehicleSystem.vehicles[int(vi)].controls
  ctrl.throttle = 0.65
  ctrl.maxDriveTorque = 320.0
  ctrl.maxBrakeTorque = 400.0
  w.setVehicleControls(vi, ctrl)

  for _ in 0 ..< 480:
    w.step(1.0 / 120.0)
  let pEnd = w.arena.sims[int(w.arena.denseIndex(ch))].pos
  let vEnd = w.arena.states[int(w.arena.denseIndex(ch))].linVel
  var avgSink = 0.0
  for i in 0 ..< 4:
    avgSink += w.vehicleSystem.vehicles[int(vi)].states[i].sinkage * 0.25
  echo fmt"[Apollo LRV 10-deg] pos=({pEnd.x:.2f}, {pEnd.y:.2f}) m | vx={vEnd.x:.2f} m/s | avgSinkage={avgSink*1000.0:.2f} mm"
