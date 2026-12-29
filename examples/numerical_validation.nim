## Slice 67: numerical validation, diagnostics and recovery.
import std/math
import nim_physics

var w = initWorld[float64]()
discard w.createStaticBox(vec3(10.0, 0.5, 10.0), vec3(0.0, -0.5, 0.0))
let boxH = w.createBoxBody(vec3(0.5, 0.5, 0.5), vec3(0.0, 2.0, 0.0), mass = 1.0)
let i = int(w.arena.denseIndex(boxH))
let dt = 1.0 / 60.0
for _ in 0 ..< 10: w.step(dt)

var checkpoint = initWorldCheckpoint[float64]()
doAssert w.saveCheckpoint(checkpoint) == seOk
echo "Checkpoint saved at ", w.bodyPos(boxH)

var caught = false
try:
  w.applyForce(boxH, vec3(NaN, 0.0, 0.0))
except NumericalError as e:
  caught = true
  echo "Rejected force: ", e.msg
doAssert caught

let savedVel = w.arena.states[i].linVel
w.arena.states[i].linVel.y = NaN
let rejected = w.tryStep(dt)
echo "Rejected step: ", describe(rejected)
doAssert rejected.phase == npPreStep and rejected.fault == nfNonFinite
doAssert not w.isNumericallyFaulted()

w.arena.states[i].linVel = savedVel
let repaired = w.tryStep(dt)
echo "After repair: ", describe(repaired), ", position ", w.bodyPos(boxH)
doAssert repaired.isOk

let largest = 1.7976931348623157e308
w.arena.sims[i].pos.x = largest
w.arena.states[i].linVel.x = largest
let overflow = w.tryStep(1.0)
echo "Overflow: ", describe(overflow), ", latched: ", w.isNumericallyFaulted()
doAssert overflow.phase == npPostStep and w.isNumericallyFaulted()

doAssert w.restoreCheckpoint(checkpoint) == seOk
doAssert not w.isNumericallyFaulted()
for _ in 0 ..< 30: w.step(dt)
let finalPos = w.bodyPos(boxH)
doAssert allFinite3(finalPos.x, finalPos.y, finalPos.z)
echo "Restored and continued. Final position: ", finalPos
