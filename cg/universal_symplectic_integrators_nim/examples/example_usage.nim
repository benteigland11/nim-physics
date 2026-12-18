import std/[math, strformat]
import ../src/symplectic_integrators_lib

let accel: AccelProc[float64] = proc (p: Vec3[float64]): Vec3[float64] =
  let r2 = lengthSq(p)
  p * (-1.0 / (r2 * sqrt(r2)))

var state = State3D[float64](
  pos: vec3(0.5, 0.0, 0.0),
  vel: vec3(0.0, sqrt(3.0), 0.0),
)
let e0 = 0.5 * lengthSq(state.vel) - 1.0 / length(state.pos)
for _ in 0 ..< 1000:
  stepYoshida4(state, accel, 0.01)
let e1 = 0.5 * lengthSq(state.vel) - 1.0 / length(state.pos)
echo &"Yoshida4 Kepler energy drift after 1000 steps: {abs(e1 - e0):.3e}"
