## Build Slice 63 example: NPHY v2 rollback for a ragdoll-like floating articulation
## chain falling onto stacked boxes, with magnetic dipoles and a rotor in a
## registered gust wind. Saves a checkpoint, runs forward, rolls back, replays,
## and checks bit-exact worldStateHash parity. Also shows that a target world
## without the registered wind rejects the stream with seWindNotRegistered.

import std/[strformat, math]
import nim_physics

func boxI(m, hx, hy, hz: float64): Mat3[float64] =
  let c = m / 3.0
  diagonalInertia(c * (hy*hy + hz*hz), c * (hx*hx + hz*hz), c * (hx*hx + hy*hy))

proc gust(p: Vec3[float64]; t: float64; ctx: pointer): Vec3[float64] {.nimcall, gcsafe.} =
  vec3(3.0 + 2.0 * sin(0.7 * t + 0.1 * p.x), 0.0, 0.5 * cos(t))

proc buildScene(registerWindInScene = true): PhysicsWorld[float64] =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0)
  cfg.substeps = 4
  cfg.enableSleeping = false
  result = initWorld[float64](cfg)
  discard result.createStaticBox(vec3(30.0, 0.5, 30.0), vec3(0.0, -0.5, 0.0), friction = 0.5)
  for i in 0 ..< 3:
    discard result.createBody(defaultBodyDef(boxShape(vec3(0.3, 0.3, 0.3)), btDynamic,
      vec3(0.2 * float64(i), 0.3 + 0.61 * float64(i), 0.0), mass = 2.0))
  # ragdoll-like floating chain: fixed root, alternating spherical / revolute joints
  var rag = initArticulation[float64](floatingBase = true, basePos = vec3(0.1, 3.2, 0.05))
  var root = defaultArtLinkDef[float64](-1'i32, ajFixed, 4.0, boxI(4.0, 0.2, 0.2, 0.2))
  root.hasCollider = true
  root.shape = boxShape(vec3(0.2, 0.2, 0.2))
  var prev = rag.addLink(root)
  for i in 1 ..< 7:
    let kind = if i mod 2 == 1: ajSpherical else: ajRevolute
    var d = defaultArtLinkDef[float64](prev, kind, 1.5, boxI(1.5, 0.08, 0.2, 0.08),
      xTree = SpatialTransform[float64](E: identity3[float64](), r: vec3(0.0, -0.45, 0.0)),
      axis = vec3(1.0, 0.0, 0.0), com = vec3(0.0, -0.2, 0.0))
    d.damping = 0.3
    d.hasCollider = true
    d.shape = boxShape(vec3(0.08, 0.2, 0.08))
    prev = rag.addLink(d)
  discard result.addArticulation(rag)
  # magnetic dipoles
  let dA = result.createBody(defaultBodyDef(sphereShape(0.3), btDynamic, vec3(-6.0, 4.0, 3.0), mass = 1.0))
  let dB = result.createBody(defaultBodyDef(sphereShape(0.3), btDynamic, vec3(-5.0, 4.2, 3.0), mass = 1.0))
  discard result.addEmDipole(dA, vec3(0.0, 2.0, 0.0))
  discard result.addEmDipole(dB, vec3(0.3, -2.0, 0.0))
  result.emSystem.uniformB = vec3(0.0, 0.0, 0.2)
  # rotor in a registered wind
  let rp = AirfoilPolar[float64](clAlpha: 2.0 * PI, alphaZero: 0.0, alphaStall: 14.0 * PI / 180.0,
    cd0: 0.012, cm0: 0.0, aspectRatio: 1000.0, oswaldE: 1.0)
  let rs = RotorSpec[float64](numBlades: 2, radius: 0.5, rHub: 0.08, chord: 0.05,
    theta0: 10.0 * PI / 180.0, twist: 0.0, polar: rp, nRadial: 8, nAzimuth: 16)
  let hb = result.createBody(defaultBodyDef(boxShape(vec3(0.2, 0.1, 0.2)), btDynamic, vec3(8.0, 20.0, 3.0), mass = 1.5))
  discard result.aeroSystem.addRotor(hb, rs, omega = 150.0)
  if registerWindInScene:
    discard result.registerWind("gust", gust)
    result.setWindByName("gust")

proc main() =
  const dt = 1.0 / 60.0
  var w = buildScene()
  var cp = initWorldCheckpoint[float64]()
  for _ in 0 ..< 60: w.step(dt)
  doAssert saveCheckpoint(w, cp) == seOk, "saveCheckpoint failed"
  let bytes = checkpointBytes(cp)
  let hashAtSave = w.worldStateHash()
  echo "=== NPHY v2 Ragdoll + Dipoles + Rotor Snapshot & Rollback ==="
  echo &"Checkpoint at t=1.0 s: bytes={bytes.len}, version={bytes[4]}, subsystems={snapshotSubsystems(bytes)}, hash=0x{hashAtSave:016X}"

  for _ in 0 ..< 180: w.step(dt)
  let hash1 = w.worldStateHash()
  let ragY1 = w.articulations[0].basePos.y

  doAssert restoreCheckpoint(w, cp) == seOk, "restoreCheckpoint failed"
  let hashRestored = w.worldStateHash()
  for _ in 0 ..< 180: w.step(dt)
  let hash2 = w.worldStateHash()
  let ragY2 = w.articulations[0].basePos.y

  echo &"Run 1  @ t=4.0 s: hash=0x{hash1:016X}, ragdoll base y={ragY1:.4f} m"
  echo &"Replay @ t=4.0 s: hash=0x{hash2:016X}, ragdoll base y={ragY2:.4f} m"
  echo &"Restored hash equals saved hash: {hashRestored == hashAtSave}"
  doAssert hashRestored == hashAtSave, "immediate post-restore hash mismatch"
  doAssert hash1 == hash2, "replay mismatch"
  echo "Bit-exact rollback parity verified: hash1 == hash2."

  # Cross-world restore: the target must know the wind name.
  let s = saveWorldBytes(w)
  doAssert s.error == seOk
  var noWind = buildScene(registerWindInScene = false)
  let e1 = restoreWorldBytes(noWind, s.data)
  var withWind = buildScene()
  let e2 = restoreWorldBytes(withWind, s.data)
  echo &"Restore into a world without 'gust' registered: {e1}; with 'gust' registered: {e2}, hash equal: {withWind.worldStateHash() == w.worldStateHash()}"
  doAssert e1 == seWindNotRegistered
  doAssert e2 == seOk and withWind.worldStateHash() == w.worldStateHash()

main()
