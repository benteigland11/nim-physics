import std/[fenv, math, unittest]
import quat3d_lib

template runQuatTests(T: typedesc) =
  let u = epsilon(T)

  test "identity, norm, and conjugate (" & $T & ")":
    let id = identityQuat[T]()
    check abs(norm(id) - T(1)) <= T(2) * u
    let q = normalize(quat(T(1), T(-2), T(3), T(4)))
    check abs(norm(q) - T(1)) <= T(2) * u
    let prod = q * conj(q)
    check abs(prod.x) <= T(4) * u
    check abs(prod.y) <= T(4) * u
    check abs(prod.z) <= T(4) * u
    check abs(prod.w - T(1)) <= T(4) * u

  test "axis-angle rotation and double cover (" & $T & ")":
    let q = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(PI / 2.0))
    let r = rotate(q, vec3(T(1), T(0), T(0)))
    check abs(r.x) <= T(8) * u
    check abs(r.y - T(1)) <= T(8) * u
    check abs(r.z) <= T(8) * u
    let rNeg = rotate(-q, vec3(T(1), T(0), T(0)))
    check abs(rNeg.x - r.x) <= T(8) * u
    check abs(rNeg.y - r.y) <= T(8) * u
    check abs(rNeg.z - r.z) <= T(8) * u

  test "Shepperd toMat3/toQuat round trip including 180-degree rotations (" & $T & ")":
    for axis in [vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1)), vec3(T(1), T(-2), T(3))]:
      let q = quatFromAxisAngle(axis, T(PI))
      let q2 = toQuat(toMat3(q))
      check abs(abs(dot(q, q2)) - T(1)) <= T(16) * u

  test "exponential map and small-angle continuity (" & $T & ")":
    let smallAxis = vec3(T(1e-5), T(-2e-5), T(3e-5))
    let qSmall = quatFromRotationVector(smallAxis)
    check abs(norm(qSmall) - T(1)) <= T(4) * u
    let qAxis = quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(1.2))
    let qExp = quatFromRotationVector(vec3(T(0), T(1.2), T(0)))
    check abs(abs(dot(qAxis, qExp)) - T(1)) <= T(8) * u

  test "slerp and nlerp endpoints and shortest path (" & $T & ")":
    let a = identityQuat[T]()
    let b = quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(PI / 2.0))
    let sMid = slerp(a, -b, T(0.5))
    let nMid = nlerp(a, -b, T(0.5))
    check dot(a, sMid) >= T(0)
    check dot(a, nMid) >= T(0)
    check abs(norm(sMid) - T(1)) <= T(4) * u
    check abs(norm(nMid) - T(1)) <= T(4) * u

  test "zero and extreme normalization edge cases (" & $T & ")":
    let z = normalize(quat(T(0), T(0), T(0), T(0)))
    check z == identityQuat[T]()
    let invZ = inverse(quat(T(0), T(0), T(0), T(0)))
    check invZ == identityQuat[T]()

suite "Quat3D widget tests":
  runQuatTests(float32)
  runQuatTests(float64)
