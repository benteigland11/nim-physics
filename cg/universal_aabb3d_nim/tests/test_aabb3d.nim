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

type
  ExternalVec3[T: SomeFloat] = object
    x, y, z: T

suite "Aabb3D external Vec3 generic aabbFromPoints":
  test "custom external Vec3 float64 and float32":
    let pts64 = [
      ExternalVec3[float64](x: -2.5, y: 4.0, z: 1.0),
      ExternalVec3[float64](x: 3.0, y: -1.5, z: 7.25),
      ExternalVec3[float64](x: 0.5, y: 2.0, z: -3.0),
    ]
    let b64 = aabbFromPoints(pts64)
    let b64Explicit = aabbFromPoints[ExternalVec3[float64]](pts64)
    check b64 == b64Explicit
    check b64.min == vec3(-2.5, -1.5, -3.0)
    check b64.max == vec3(3.0, 4.0, 7.25)

    let pts32 = [
      ExternalVec3[float32](x: -1.0'f32, y: 2.0'f32, z: 0.5'f32),
      ExternalVec3[float32](x: 4.0'f32, y: -3.0'f32, z: 2.5'f32),
    ]
    let b32 = aabbFromPoints(pts32)
    check b32.min == vec3(-1.0'f32, -3.0'f32, 0.5'f32)
    check b32.max == vec3(4.0'f32, 2.0'f32, 2.5'f32)

    let emptyExt = aabbFromPoints(newSeq[ExternalVec3[float64]]())
    check emptyExt.min == vec3(0.0, 0.0, 0.0)
    check emptyExt.max == vec3(0.0, 0.0, 0.0)
