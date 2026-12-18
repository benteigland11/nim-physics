import std/unittest
import ../src/rigid_rotation_lib

suite "Rigid Rotation tests":
  test "Lie-Poisson splitting conserves |L| and world L (float64 & float32)":
    proc runTest[T: SomeFloat](tol: T) =
      let iBody = vec3(T(1), T(2), T(3))
      var q = identityQuat[T]()
      var wW = vec3(T(0.01), T(3.0), T(0.01))
      let l0 = vec3(iBody.x * wW.x, iBody.y * wW.y, iBody.z * wW.z)
      for _ in 0 ..< 1000:
        stepRigidRotation(q, wW, iBody, vec3(T(0), T(0), T(0)), T(1.0 / 60.0), gmSplitting)
      let wB = rotate(conj(q), wW)
      let lW = rotate(q, vec3(iBody.x * wB.x, iBody.y * wB.y, iBody.z * wB.z))
      check length(lW - l0) / length(l0) < tol

    runTest[float64](1e-12)
    runTest[float32](1e-3'f32)

  test "Implicit Euler gyroscopic update is |L|-non-increasing":
    let iBody = vec3(1.0, 2.0, 3.0)
    var w = vec3(0.01, 3.0, 0.01)
    var prevL = length(vec3(iBody.x * w.x, iBody.y * w.y, iBody.z * w.z))
    for _ in 0 ..< 1000:
      w = gyroImplicitEulerBody(w, iBody, 1.0 / 60.0)
      let curL = length(vec3(iBody.x * w.x, iBody.y * w.y, iBody.z * w.z))
      check curL <= prevL + 1e-12
      prevL = curL
