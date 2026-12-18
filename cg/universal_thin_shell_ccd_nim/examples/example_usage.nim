import std/strformat
import thin_shell_ccd_lib

proc main() =
  let a = vec3(-1.0'f64, 0.0'f64, -1.0'f64)
  let b = vec3(1.0'f64, 0.0'f64, -1.0'f64)
  let c = vec3(0.0'f64, 0.0'f64, 1.0'f64)
  let v0 = vec3(0.0'f64, 1.0'f64, 0.0'f64)
  let v1 = vec3(0.0'f64, -1.0'f64, 0.0'f64)
  let vfHit = accdVertexFace(v0, a, b, c, v1, a, b, c, 0.001'f64)
  echo fmt"VF hit={vfHit.hit} toi={vfHit.toi:.6f} iters={vfHit.iters} normal=({vfHit.normal.x:.2f}, {vfHit.normal.y:.2f}, {vfHit.normal.z:.2f})"

  let ea0 = vec3(-1.0'f64, 0.5'f64, 0.0'f64)
  let eb0 = vec3(1.0'f64, 0.5'f64, 0.0'f64)
  let ea1 = vec3(-1.0'f64, -0.5'f64, 0.0'f64)
  let eb1 = vec3(1.0'f64, -0.5'f64, 0.0'f64)
  let ec0 = vec3(0.0'f64, 0.0'f64, -1.0'f64)
  let ed0 = vec3(0.0'f64, 0.0'f64, 1.0'f64)
  let eeHit = accdEdgeEdge(ea0, eb0, ec0, ed0, ea1, eb1, ec0, ed0, 0.001'f64)
  echo fmt"EE hit={eeHit.hit} toi={eeHit.toi:.6f} iters={eeHit.iters} s={eeHit.s:.3f} t={eeHit.t:.3f}"

main()
