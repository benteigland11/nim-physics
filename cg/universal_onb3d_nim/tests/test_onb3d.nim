import std/[unittest, math]
import ../src/onb3d_lib

proc runOnbSuite[T: SomeFloat]() =
  let normals = [
    onbVec3(T(1), T(0), T(0)),
    onbVec3(T(0), T(1), T(0)),
    onbVec3(T(0), T(0), T(1)),
    onbVec3(T(0), T(0), T(-1)),
    onbVec3(T(1) / sqrt(T(3)), T(-1) / sqrt(T(3)), T(1) / sqrt(T(3))),
    onbVec3(T(-0.6), T(0.8), T(0)),
  ]
  let tol = when sizeof(T) == 4: T(1e-5) else: T(1e-13)
  for n in normals:
    let (t1, t2) = duffOnb(n)
    check abs(dot(t1, t1) - T(1)) < tol
    check abs(dot(t2, t2) - T(1)) < tol
    check abs(dot(n, t1)) < tol
    check abs(dot(n, t2)) < tol
    check abs(dot(t1, t2)) < tol
    let c = cross(t1, t2)
    check abs(dot(c, n) - T(1)) < tol

  # Same-normal re-projection is an exact identity
  let n = onbVec3(T(0), T(0), T(-1))
  let (r1, r2) = reprojectTangent(n, n, T(3.25), T(-1.75))
  check abs(r1 - T(3.25)) < tol
  check abs(r2 - T(-1.75)) < tol

suite "DuffOnb3D":
  test "orthonormality, right-handedness, and reprojection (float32)":
    runOnbSuite[float32]()
  test "orthonormality, right-handedness, and reprojection (float64)":
    runOnbSuite[float64]()
