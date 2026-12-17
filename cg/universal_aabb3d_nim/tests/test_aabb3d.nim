import std/[fenv, math, unittest]
import aabb3d_lib

template runAabbTests(T: typedesc) =
  let u = epsilon(T)

  test "aabbFromPoints and containment (" & $T & ")":
    let pts = [
      vec3(T(-1), T(2), T(0)),
      vec3(T(3), T(-4), T(5)),
      vec3(T(0), T(1), T(-2)),
    ]
    let box = aabbFromPoints(pts)
    check box.min == vec3(T(-1), T(-4), T(-2))
    check box.max == vec3(T(3), T(2), T(5))
    for p in pts:
      check contains(box, p)
    let emptyBox = aabbFromPoints(newSeq[Vec3[T]]())
    check emptyBox.min == vec3(T(0), T(0), T(0))

  test "merge, expand, overlap, surfaceArea (" & $T & ")":
    let a = aabb(vec3(T(0), T(0), T(0)), vec3(T(1), T(1), T(1)))
    let b = aabb(vec3(T(1), T(0), T(0)), vec3(T(2), T(1), T(1)))
    let c = aabb(vec3(T(3), T(0), T(0)), vec3(T(4), T(1), T(1)))
    check overlaps(a, b)
    check overlaps(b, a)
    check not overlaps(a, c)
    let m = merge(a, b)
    check m == merge(b, a)
    check contains(m, a) and contains(m, b)
    check abs(surfaceArea(a) - T(6)) <= T(4) * u
    let expanded = expand(a, T(0.5))
    check expanded.min == vec3(T(-0.5), T(-0.5), T(-0.5))
    check expanded.max == vec3(T(1.5), T(1.5), T(1.5))

  test "transformed AABB by 90-degree rotation (" & $T & ")":
    let box = aabb(vec3(T(0), T(0), T(0)), vec3(T(2), T(1), T(3)))
    let rotZ90 = Mat3[T](cols: [
      vec3(T(0), T(1), T(0)),
      vec3(T(-1), T(0), T(0)),
      vec3(T(0), T(0), T(1)),
    ])
    let tr = transformed(box, rotZ90, vec3(T(10), T(0), T(0)))
    check abs(tr.min.x - T(9)) <= T(8) * u
    check abs(tr.max.x - T(10)) <= T(8) * u
    check abs(tr.min.y - T(0)) <= T(8) * u
    check abs(tr.max.y - T(2)) <= T(8) * u

suite "Aabb3D widget tests":
  runAabbTests(float32)
  runAabbTests(float64)
