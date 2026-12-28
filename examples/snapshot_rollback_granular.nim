## Slice 65 Example — MPM + Granular Snapshot & Rollback (NPHY v2: MPMS / GRAN)
##
## Builds a mixed scene: static floor, two dynamic boxes, an MLS-MPM sand
## cylinder sliding into a box, and a 12x12x4 polydisperse glass-bead DEM bed
## (Hertz-Mindlin) touching the second box (two-way rigid coupling):
##   1. Runs 25 steps, then captures a checkpoint without allowPartial
##      (MPMS + GRAN chunks; sfPartial must be clear).
##   2. Steps 60 more, recording the canonical worldStateHash().
##   3. Rewinds in place, re-simulates 60 steps and checks bit-exact parity.
##   4. Prints median encode / decode times over repeated saves and restores.

import std/[algorithm, monotimes, strformat, times]
import nim_physics

proc buildScene(): PhysicsWorld[float64] =
  var cfg = defaultSolverConfig[float64]()
  cfg.gravity = vec3(0.0, -9.81, 0.0); cfg.substeps = 2
  result = initWorld[float64](cfg)
  discard result.createStaticBox(vec3(0.6, 0.05, 0.6), vec3(0.6, -0.05, 0.6))
  discard result.createBoxBody(vec3(0.06, 0.06, 0.06), vec3(0.5, 0.07, 0.5), mass = 0.4)
  discard result.createBoxBody(vec3(0.03, 0.03, 0.03), vec3(0.9, 0.04, 0.9), mass = 0.05)
  var mpm = initMlsMpmSystem[float64](nx = 24'i32, ny = 16'i32, nz = 24'i32, h = 0.05,
    origin = vec3(0.0, 0.0, 0.0), gravity = vec3(0.0, -9.81, 0.0), maxSubsteps = 8'i32)
  let sand = mpm.addMpmMaterial(mpmSand[float64](5e4, 0.3, 28.0))
  discard mpm.addMpmCylinder(baseCenter = vec3(0.38, 0.12, 0.5), radius = 0.08, height = 0.2,
    vel = vec3(0.6, 0.0, 0.0), density = 1600.0, spacing = 0.025, matIdx = sand)
  discard result.addMlsMpmSystem(mpm)
  var gc = initGranularConfig[float64](); gc.stiffnessScale = 1e-4
  var g = initGranularSystem[float64](gc)
  let glass = g.addGranularMaterial(initGranularMaterial(7e10, 0.22, 2500.0, 0.6, 0.4, 0.05))
  for i in 0 ..< 12:
    for j in 0 ..< 12:
      for l in 0 ..< 4:
        let r = if (i + j + l) mod 3 == 0: 0.01 / 1.5 else: 0.01
        discard g.addGrain(vec3(0.8 + 0.025 * float64(i), 0.05 + 0.025 * float64(l), 0.8 + 0.025 * float64(j)),
          r, glass, vel = vec3(0.2 * float64(((i + j + l) mod 3) - 1), 0.0, 0.0))
  discard g.addGranularPlane(vec3(0.0, 0.0, 0.0), vec3(0.0, 1.0, 0.0))
  discard result.addGranularSystem(g)

proc median(xs: var seq[float64]): float64 =
  xs.sort()
  xs[xs.len div 2]

proc main() =
  const dt = 1.0 / 60.0
  var w = buildScene()
  for _ in 0 ..< 25: w.step(dt)

  var cp = initWorldCheckpoint[float64]()
  let errSave = saveCheckpoint(w, cp)
  doAssert errSave == seOk, "saveCheckpoint failed: " & $errSave
  let bytes = checkpointBytes(cp)
  doAssert (bytes[7] and 2'u8) == 0, "sfPartial must be clear (MPM + DEM are covered)"
  let hSnap = w.worldStateHash()
  echo "=== NPHY v2 MPM + Granular Snapshot & Rollback ==="
  echo &"Checkpoint at step 25: bytes={bytes.len}, version={bytes[4]}, subsystems={snapshotSubsystems(bytes)}, hash=0x{hSnap:016X}"

  for _ in 0 ..< 60: w.step(dt)
  let h1 = w.worldStateHash()

  let errLoad = restoreCheckpoint(w, cp)
  doAssert errLoad == seOk, "restoreCheckpoint failed: " & $errLoad
  doAssert w.worldStateHash() == hSnap, "immediate post-restore hash mismatch"
  for _ in 0 ..< 60: w.step(dt)
  let h2 = w.worldStateHash()
  echo &"Run 1 @ step 85: hash=0x{h1:016X}"
  echo &"Run 2 @ step 85: hash=0x{h2:016X}"
  doAssert h1 == h2, "re-simulated hash mismatch"
  echo "Bit-exact in-place rollback verified."

  var enc, dec: seq[float64]
  var scratch = initWorldCheckpoint[float64]()
  for _ in 0 ..< 15:
    let t0 = getMonoTime()
    doAssert saveCheckpoint(w, scratch) == seOk
    let t1 = getMonoTime()
    doAssert restoreCheckpoint(w, scratch) == seOk
    let t2 = getMonoTime()
    enc.add float64(inNanoseconds(t1 - t0)) / 1000.0
    dec.add float64(inNanoseconds(t2 - t1)) / 1000.0
  echo &"encode median {median(enc):.1f} us, decode median {median(dec):.1f} us (15 reps, bytes={checkpointBytes(scratch).len})"

main()
