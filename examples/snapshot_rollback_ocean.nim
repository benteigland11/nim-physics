## Slice 57 Example — Ocean Snapshot & Rollback (NPHY v2: ROD1 / MARN / MOOR)
##
## Builds a coupled marine + mooring + Cosserat-rod ocean scene (JONSWAP waves,
## 8,000 kg buoy with heave Prony radiation and added mass, 4 catenary mooring
## lines with seabed contact and 0.6 m/s current, a Cosserat rod welded to the
## buoy deck, and a clamped rod):
##   1. Runs 2.0 s (120 steps @ 60 Hz) to develop wave/mooring/rod motion.
##   2. Captures an NPHY v2 checkpoint (ROD1 + MARN + MOOR) and records its byte
##      size and subsystem mask.
##   3. Steps forward 1.0 s (60 steps), recording buoy position, fairlead tensions
##      and canonical worldStateHash().
##   4. Rewinds to the checkpoint and re-simulates 1.0 s.
##   5. Verifies bit-exact hash equality, buoy position, and fairlead tensions.

import std/[math, strformat]
import nim_physics

proc buildOceanScene(): tuple[w: PhysicsWorld[float64], buoy: BodyHandle] =
  var cfg = defaultSolverConfig[float64]()
  cfg.substeps = 4
  cfg.enableSleeping = false
  var w = initWorld[float64](cfg = cfg, initialBodyCap = 16)

  w.marineSystem = initMarineSystem[float64](waterY = 0.0, rho = 1025.0, g = 9.81, depth = 30.0)
  addDirectionalJonswapSpectrum(
    w.marineSystem.env, hs = 1.0, tp = 6.5, gamma = 3.3,
    nFreq = 12, nDir = 4, meanDirRad = 0.2, spreadS = 2.0)

  let buoyShape = boxShape(vec3(2.0, 0.8, 2.0))
  var bDef = defaultBodyDef[float64](buoyShape, btDynamic, pos = vec3(0.0, 0.0, 0.0), mass = 8000.0)
  bDef.linDamping = 0.05
  bDef.angDamping = 0.08
  let buoy = w.createBody(bDef)

  let mIdx = w.marineSystem.attachMarineBody(
    buoy, hullPartFromShape(buoyShape),
    addedMass = diagonalAddedMass[float64](2000.0, 6000.0, 2000.0, 3500.0, 3500.0, 3500.0),
    hasAddedMass = true, useFroudeKrylov = true,
    morison = MorisonParams[float64](cdLin: 0.2, cdQuad: 0.8, cdAng: 0.4, areaRef: 4.0, lengthRef: 4.0))
  discard w.marineSystem.addPronyTerm(mIdx, 1, PronyTerm[float64](alpha: 0.9, beta: 1.6, c: 1400.0, s: 300.0))

  w.setMooringEnvironment(waterY = 0.0, rho = 1025.0, depth = 30.0, seabedEnabled = true, useMarineEnv = true)
  w.setMooringCurrent(vec3(0.6, 0.0, 0.15))
  var lt = defaultMoorLineType[float64]()
  lt.diameter = 0.08; lt.massPerLen = 35.0; lt.ea = 4.0e7; lt.dampingBA = -0.05
  lt.cdNormal = 1.6; lt.cdAxial = 0.05; lt.caNormal = 1.0; lt.caAxial = 0.0
  lt.seabedMuAxial = 0.2; lt.seabedMuTransverse = 0.5
  for d in [vec3(1.0, 0.0, 0.0), vec3(-1.0, 0.0, 0.0), vec3(0.0, 0.0, 1.0), vec3(0.0, 0.0, -1.0)]:
    discard w.addMooringLine(
      lt, 24, 65.0,
      moorFixed(vec3(d.x * 52.0, -29.96, d.z * 52.0)),
      moorBody(buoy, vec3(d.x * 1.6, -0.5, d.z * 1.6)))

  var wr = initStraightRod[float64](
    16, 1.0, 0.02, 1200.0, 5.0e6, 0.35,
    dir = vec3(0.3, 1.0, 0.1), origin = vec3(0.0, 0.8, 0.0), iterations = 16, damping = 1.0)
  wr.attachWeld(0'i32, buoy, vec3(0.0, 0.8, 0.0))
  discard w.addCosseratRod(wr)

  var rod = initStraightRod[float64](16, 1.0, 0.02, 1200.0, 5.0e6, 0.35, iterations = 24, damping = 1.5)
  rod.clampNode(0)
  discard w.addCosseratRod(rod)

  (w, buoy)

proc fairleadTensions(w: PhysicsWorld[float64]): array[4, float64] =
  for i in 0 ..< 4:
    let t = w.mooringSystem.lines[i].endB.tension
    result[i] = sqrt(t.x * t.x + t.y * t.y + t.z * t.z)

proc main() =
  const dt = 1.0 / 60.0
  var (w, buoy) = buildOceanScene()

  # 1. Run 2.0 s (120 steps)
  for _ in 0 ..< 120: w.step(dt)

  # 2. Capture NPHY v2 checkpoint
  var cp = initWorldCheckpoint[float64]()
  let errSave = saveCheckpoint(w, cp)
  doAssert errSave == seOk, "saveCheckpoint failed: " & $errSave
  let snapBytes = checkpointBytes(cp)
  let mask = snapshotSubsystems(snapBytes)
  let hashAt2s = w.worldStateHash()

  echo "=== NPHY v2 Ocean Snapshot & Rollback ==="
  echo &"Checkpoint at t=2.0s: bytes={snapBytes.len}, version={snapBytes[4]}, subsystems={mask}, hash=0x{hashAt2s:016X}"

  # 3. Run forward 1.0 s (60 steps)
  for _ in 0 ..< 60: w.step(dt)
  let posRun1 = w.bodyPos(buoy)
  let tensRun1 = fairleadTensions(w)
  let hashRun1 = w.worldStateHash()

  # 4. Rewind to t=2.0 s and re-simulate 1.0 s
  let errLoad = restoreCheckpoint(w, cp)
  doAssert errLoad == seOk, "restoreCheckpoint failed: " & $errLoad
  doAssert w.worldStateHash() == hashAt2s, "Immediate post-restore hash mismatch"
  for _ in 0 ..< 60: w.step(dt)
  let posRun2 = w.bodyPos(buoy)
  let tensRun2 = fairleadTensions(w)
  let hashRun2 = w.worldStateHash()

  echo &"Run 1 @ t=3.0s: buoy=({posRun1.x:.6f}, {posRun1.y:.6f}, {posRun1.z:.6f}) m, hash=0x{hashRun1:016X}"
  echo &"  fairlead tensions (N): [{tensRun1[0]:.2f}, {tensRun1[1]:.2f}, {tensRun1[2]:.2f}, {tensRun1[3]:.2f}]"
  echo &"Run 2 @ t=3.0s: buoy=({posRun2.x:.6f}, {posRun2.y:.6f}, {posRun2.z:.6f}) m, hash=0x{hashRun2:016X}"
  echo &"  fairlead tensions (N): [{tensRun2[0]:.2f}, {tensRun2[1]:.2f}, {tensRun2[2]:.2f}, {tensRun2[3]:.2f}]"
  doAssert hashRun1 == hashRun2, "Re-simulated hash mismatch!"
  doAssert posRun1 == posRun2, "Buoy position mismatch!"
  doAssert tensRun1 == tensRun2, "Fairlead tension mismatch!"
  echo "Bit-exact rollback parity verified: hash1 == hash2, buoy pos & fairlead tensions identical."

main()
