## Route a cable over a cylinder and activate a muscle.
import std/[math, strformat]
import tendon3d_lib

let input = WrapInput[float64](
  a: [-0.5, -2.0, 0.0], b: [0.5, -2.0, 0.2],
  axis: [0.0, 0.0, 1.0], radius: 0.5, cylinder: true,
  hasSide: true, side: [0.0, 1.0, 0.0])
let path = wrappedSegment(input)
doAssert path.status == psOk and path.wrapped

let activation = advanceActivation(0.0, 1.0, 0.01, 0.04, 0.01)
let muscle = linearizeMuscle(path.length, 0.0, 20.0, activation, path.length, 0.0, 0.45, 2.0, 1.4)
let impulse = muscleImpulse(muscle, 0.0, 1.0, 0.0, 1.0 / 60.0)
doAssert abs(path.length - (4.0 + 0.5 * PI)) < 0.01
doAssert impulse > 0.0
echo &"Cable length: {path.length:.4f} m"
echo &"Muscle activation: {activation:.4f}; impulse: {impulse:.4f} N s"
