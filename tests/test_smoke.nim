import std/[math, unittest]
import nim_physics

template runVec3Suite(T: typedesc, eps: untyped) =
  let a = vec3[T](T(1.5), T(-2.0), T(4.0))
  let b = vec3[T](T(-3.0), T(0.5), T(2.5))

  test "addition, subtraction, and negation (" & $T & ")":
    let sum = a + b
    check approxEq(sum, vec3[T](T(-1.5), T(-1.5), T(6.5)), eps)
    check approxEq((a + b) - b, a, eps)
    check approxEq(a + (-a), zeroVec3[T](), eps)

  test "scalar multiplication and division (" & $T & ")":
    let s = T(2.5)
    check approxEq(a * s, s * a, eps)
    check approxEq((a * s) / s, a, eps)

  test "dot product commutativity and lengthSq identity (" & $T & ")":
    check abs(dot(a, b) - dot(b, a)) <= eps
    check abs(dot(a, a) - lengthSq(a)) <= eps
    check abs(length(vec3[T](T(3.0), T(4.0), T(12.0))) - T(13.0)) <= eps

  test "cross product anticommutativity and orthogonality (" & $T & ")":
    let c = cross(a, b)
    check approxEq(c, -cross(b, a), eps)
    check abs(dot(c, a)) <= eps * T(10)
    check abs(dot(c, b)) <= eps * T(10)
    # Right-handed basis check: x × y = z
    let ex = vec3[T](T(1), T(0), T(0))
    let ey = vec3[T](T(0), T(1), T(0))
    let ez = vec3[T](T(0), T(0), T(1))
    check approxEq(cross(ex, ey), ez, eps)

  test "normalize produces unit length and handles zero safely (" & $T & ")":
    let n = normalize(a)
    check abs(length(n) - T(1)) <= eps
    check approxEq(normalize(zeroVec3[T]()), zeroVec3[T](), eps)

  test "triangle inequality invariant (" & $T & ")":
    check length(a + b) <= length(a) + length(b) + eps

suite "Vec3 smoke tests and invariants":
  runVec3Suite(float32, 1e-5'f32)
  runVec3Suite(float64, 1e-12'f64)
