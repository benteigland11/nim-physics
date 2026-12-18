import std/strformat
import simd4_lib

proc main() =
  let a = vec3x4(
    set4(1.0'f32, 2.0'f32, 3.0'f32, 4.0'f32),
    set4(0.5'f32, -1.0'f32, 2.5'f32, 0.0'f32),
    set4(-2.0'f32, 1.5'f32, 0.0'f32, 3.0'f32),
  )
  let b = vec3x4(
    set4(0.0'f32, 1.0'f32, 0.0'f32, -1.0'f32),
    set4(1.0'f32, 0.0'f32, 1.0'f32, 2.0'f32),
    set4(0.0'f32, 0.0'f32, -1.0'f32, 1.0'f32),
  )
  let dots = unpack4(dot4(a, b))
  let cr = cross4(a, b)
  let cx = unpack4(cr.x)
  let cy = unpack4(cr.y)
  let cz = unpack4(cr.z)
  for i in 0 .. 3:
    echo fmt"lane {i}: dot={dots[i]:.3f} cross=({cx[i]:.3f}, {cy[i]:.3f}, {cz[i]:.3f})"

main()
