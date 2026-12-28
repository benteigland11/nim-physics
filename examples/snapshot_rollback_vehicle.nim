## Build Slice 61 example: NPHY v2 rollback for a car on soil approaching a brittle wall.
## Saves a checkpoint before impact, runs forward through the crash, rolls back,
## replays the same number of steps, and checks bit-exact worldStateHash parity.

import std/strformat
import nim_physics

proc buildScene(): PhysicsWorld[float64] =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0)
  cfg.substeps = 2
  cfg.enableSleeping = false
  result = initWorld[float64](cfg = cfg, initialBodyCap = 64)
  let ground = result.createBody(defaultBodyDef[float64](boxShape(vec3(60.0, 1.0, 20.0)), btStatic, pos = vec3(0.0, -1.0, 0.0)))
  result.registerBodySoil(ground, drySandSoil[float64]())
  let vi = result.makeFourWheelVehicle(vec3(-6.0, 0.89, 0.0), mass = 1500.0, arbK = 12000.0, awd = true)
  var c = result.vehicleSystem.vehicles[int(vi)].controls
  c.throttle = 1.0
  c.maxDriveTorque = 6000.0
  result.setVehicleControls(vi, c)
  discard result.setBodyLinVel(result.vehicleSystem.vehicles[int(vi)].chassis, vec3(12.0, 0.0, 0.0))
  let wall = result.createBody(BodyDef[float64](kind: btDynamic, pos: vec3(4.0, 1.0, 0.0), rot: identityQuat[float64](),
    mass: 400.0, shape: boxShape(vec3(0.2, 1.0, 1.5)), friction: 0.6, restitution: 0.1))
  var d = defaultBrittleBodyDesc[float64](impulseThreshold = 40.0, fragmentCount = 12, density = 2400.0)
  d.maxGeneration = 2
  d.blastSpeed = 1.0
  doAssert result.registerBrittleBody(wall, d)

proc fragments(w: PhysicsWorld[float64]): int =
  for b in w.fractureSystem.bodies:
    if b.generation > 0: inc result

proc main() =
  const dt = 1.0 / 60.0
  var w = buildScene()
  var cp = initWorldCheckpoint[float64]()

  # Drive for 1 s, then save before the car reaches the wall.
  for _ in 0 ..< 20: w.step(dt)
  doAssert w.fractureSystem.totalEvents == 0
  doAssert saveCheckpoint(w, cp) == seOk, "saveCheckpoint failed"
  let bytes = checkpointBytes(cp)
  let hashAtSave = w.worldStateHash()
  echo "=== NPHY v2 Vehicle + Brittle Wall Snapshot & Rollback ==="
  echo &"Checkpoint at t=0.33 s (before impact): bytes={bytes.len}, version={bytes[4]}, subsystems={snapshotSubsystems(bytes)}, hash=0x{hashAtSave:016X}"

  # Run 1: 4 s forward, through the crash.
  for _ in 0 ..< 240: w.step(dt)
  let hash1 = w.worldStateHash()
  let frag1 = fragments(w)
  let events1 = w.fractureSystem.totalEvents
  let car1 = w.bodyPos(w.vehicleSystem.vehicles[0].chassis)

  # Roll back to t=0.33 s and replay the same 4 s.
  doAssert restoreCheckpoint(w, cp) == seOk, "restoreCheckpoint failed"
  let hashRestored = w.worldStateHash()
  for _ in 0 ..< 240: w.step(dt)
  let hash2 = w.worldStateHash()
  let frag2 = fragments(w)
  let events2 = w.fractureSystem.totalEvents
  let car2 = w.bodyPos(w.vehicleSystem.vehicles[0].chassis)

  echo &"Run 1  @ t=5.0 s: hash=0x{hash1:016X}, fracture events={events1}, fragments={frag1}, car x={car1.x:.4f} m"
  echo &"Replay @ t=5.0 s: hash=0x{hash2:016X}, fracture events={events2}, fragments={frag2}, car x={car2.x:.4f} m"
  echo &"Restored hash equals saved hash: {hashRestored == hashAtSave}"
  doAssert events1 > 0, "the wall did not fracture; the demo needs an impact"
  doAssert hashRestored == hashAtSave, "immediate post-restore hash mismatch"
  doAssert hash1 == hash2 and frag1 == frag2 and events1 == events2, "replay mismatch"
  echo &"Bit-exact rollback parity verified: hash1 == hash2, fragment count {frag1}."

main()
