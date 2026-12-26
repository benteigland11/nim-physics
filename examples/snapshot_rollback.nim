## Build Slice 53 example: checkpoint, divergence, rollback, and portable byte round-trip.

import std/strformat
import nim_physics

proc buildScene(): PhysicsWorld[float64] =
  result = initWorld[float64]()
  discard result.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))
  for row in 0 ..< 4:
    let n = 4 - row
    for i in 0 ..< n:
      let x = (float64(i) - float64(n - 1) / 2.0) * 1.02
      discard result.createBoxBody(vec3(0.5, 0.5, 0.5), vec3(x, 0.5 + float64(row) * 1.01, 0.0))
  let anchor = result.createStaticBox(vec3(0.2, 0.2, 0.2), vec3(6.0, 6.0, 0.0))
  let bob = result.createSphereBody(0.3, vec3(7.0, 6.0, 0.0))
  discard result.addJoint(hingeJointDef(anchor, bob, vec3(0.0, 0.0, 0.0),
    vec3(-1.0, 0.0, 0.0), vec3(0.0, 0.0, 1.0), vec3(0.0, 0.0, 1.0)))

let dt = 1.0 / 60.0
var w = buildScene()
for _ in 0 ..< 30: w.step(dt)

# Tier 1: checkpoint
var cp = initWorldCheckpoint[float64]()
doAssert saveCheckpoint(w, cp) == seOk
let hCheckpoint = w.worldStateHash()
echo &"checkpoint saved: {checkpointLen(cp)} bytes, hash {hCheckpoint:016X}"

# Reference continuation
for _ in 0 ..< 60: w.step(dt)
let hReference = w.worldStateHash()

# Diverge: drop an extra ball, then roll back
discard w.createSphereBody(0.5, vec3(0.2, 9.0, 0.1), mass = 3.0)
for _ in 0 ..< 20: w.step(dt)
echo &"diverged hash:  {w.worldStateHash():016X}"
doAssert restoreCheckpoint(w, cp) == seOk
echo &"rolled back:    hash {w.worldStateHash():016X} (matches checkpoint: {w.worldStateHash() == hCheckpoint})"
for _ in 0 ..< 60: w.step(dt)
let hReplayed = w.worldStateHash()
echo &"replayed 60 frames: {hReplayed:016X} (matches reference: {hReplayed == hReference})"
doAssert hReplayed == hReference

# Tier 2: portable bytes
let saved = saveWorldBytes(w)
doAssert saved.error == seOk
echo &"portable stream: {saved.data.len} bytes, magic {char(saved.data[0])}{char(saved.data[1])}{char(saved.data[2])}{char(saved.data[3])}, scalarBytes {saved.data[6]}"
let loaded = loadWorldBytes[float64](saved.data)
doAssert loaded.error == seOk
var w2 = loaded.world
let again = saveWorldBytes(w2)
doAssert again.error == seOk and again.data == saved.data
echo "save -> load -> save byte identity: true"

# Corruption is rejected without touching the destination
var corrupt = saved.data
corrupt[corrupt.len div 2] = corrupt[corrupt.len div 2] xor 0xFF
let hBefore = w2.worldStateHash()
let err = restoreWorldBytes(w2, corrupt)
echo &"corrupted stream rejected: {err} ({snapshotErrorMessage(err)}); world unchanged: {w2.worldStateHash() == hBefore}"
doAssert err == seChecksumMismatch
