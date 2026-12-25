import std/math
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

suite "RigidRotation v1.1.0 scaled normalize & singular solve3x3 guard":
  test "extreme-scale and non-finite quaternion normalization":
    let qTiny64 = normalize(quat(1e-200, 0.0, 0.0, 1e-200))
    check abs(qTiny64.x - sqrt(0.5)) < 1e-12
    check abs(qTiny64.w - sqrt(0.5)) < 1e-12

    let qHuge64 = normalize(quat(1e200, 0.0, 0.0, 1e200))
    check abs(qHuge64.x - sqrt(0.5)) < 1e-12
    check abs(qHuge64.w - sqrt(0.5)) < 1e-12

    let qTiny32 = normalize(quat(1e-25'f32, 0.0'f32, 0.0'f32, 1e-25'f32))
    check abs(qTiny32.x - sqrt(0.5'f32)) < 1e-6'f32
    check abs(qTiny32.w - sqrt(0.5'f32)) < 1e-6'f32

    let qHuge32 = normalize(quat(1e25'f32, 0.0'f32, 0.0'f32, 1e25'f32))
    check abs(qHuge32.x - sqrt(0.5'f32)) < 1e-6'f32
    check abs(qHuge32.w - sqrt(0.5'f32)) < 1e-6'f32

    check normalize(quat(0.0, 0.0, 0.0, 0.0)) == identityQuat[float64]()
    check normalize(quat(NaN, 0.0, 0.0, 1.0)) == identityQuat[float64]()
    check normalize(quat(Inf, 0.0, 0.0, 1.0)) == identityQuat[float64]()
    check normalize(quat(NegInf, 0.0, 0.0, 1.0)) == identityQuat[float64]()

  test "singular and non-finite inertia guarded in gyroImplicitEulerBody":
    let w0 = vec3(1.0, 2.0, 3.0)
    let wZero = gyroImplicitEulerBody(w0, vec3(0.0, 0.0, 0.0), 0.01, 2)
    check wZero == w0

    let wTiny = gyroImplicitEulerBody(w0, vec3(1e-15, 1e-15, 1e-15), 0.01, 2)
    check classify(wTiny.x) notin {fcNan, fcInf, fcNegInf}
    check classify(wTiny.y) notin {fcNan, fcInf, fcNegInf}
    check classify(wTiny.z) notin {fcNan, fcInf, fcNegInf}

    let wNan = gyroImplicitEulerBody(w0, vec3(NaN, 1.0, 1.0), 0.01, 2)
    check wNan == w0
