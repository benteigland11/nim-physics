import std/[unittest, math]
import electromagnetics3d_lib

proc runSuite[T: SomeFloat]() =
  let tol = when T is float64: T(1e-12) else: T(1e-5)

  test "AGM ellipticKE reference values":
    let (k0, e0) = ellipticKE(T(0))
    check abs(k0 - T(PI) * T(0.5)) < tol
    check abs(e0 - T(PI) * T(0.5)) < tol
    let (k5, e5) = ellipticKE(T(0.5))
    check abs(k5 - T(1.8540746773013719)) < tol
    check abs(e5 - T(1.3506438810476755)) < tol

  test "circular loop Maxwell div=0, curl=0 & near-axis Taylor blend":
    let a = T(0.25)
    let z = T(0.18)
    let rhos = [T(0), T(1e-6), T(1e-4), T(1e-2), T(0.5), T(1.5), T(4.0)]
    for rf in rhos:
      let (B, J) = biotSavartCircularLoopAndJacobian(
        emVec3(rf * a, T(0), z), zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), a, T(50)
      )
      let bn = max(emLen(B), T(1e-30))
      let divB = abs(J.c0.x + J.c1.y + J.c2.z) * a / bn
      let curlB = emLen(emVec3(J.c1.z - J.c2.y, J.c2.x - J.c0.z, J.c0.y - J.c1.x)) * a / bn
      check divB < (when T is float64: T(1e-13) else: T(1e-5))
      check curlB < (when T is float64: T(1e-13) else: T(1e-5))

  test "Helmholtz, Maxwell gradient, and solenoid coil builders":
    let R = T(0.5)
    let I = T(10)
    let hPair = helmholtzPair(zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), R, I)
    var bH = zeroEmVec3[T]()
    var jH = zeroEmMat3[T]()
    for lp in hPair:
      let (b, j) = biotSavartCircularLoopAndJacobian(zeroEmVec3[T](), lp.center, lp.axis, lp.radius, lp.current)
      bH = bH + b
      jH = jH + j
    let bExpected = pow(T(0.8), T(1.5)) * T(EmMu0) * I / R
    check abs(bH.z - bExpected) / bExpected < tol
    check abs(jH.c2.z) * R / bExpected < tol

    let mPair = maxwellGradientPair(zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), R, I)
    var bM = zeroEmVec3[T]()
    var jM = zeroEmMat3[T]()
    for lp in mPair:
      let (b, j) = biotSavartCircularLoopAndJacobian(zeroEmVec3[T](), lp.center, lp.axis, lp.radius, lp.current)
      bM = bM + b
      jM = jM + j
    let gradExpected = (T(48) * sqrt(T(3)) / (T(49) * sqrt(T(7)))) * T(EmMu0) * I / (R * R)
    check emLen(bM) < tol * bExpected
    check abs(jM.c2.z - gradExpected) / gradExpected < tol

    let sol = solenoidLoops(zeroEmVec3[T](), emVec3(T(0), T(0), T(1)), T(0.1), T(2.0), T(5), 200)
    var bSol = zeroEmVec3[T]()
    for lp in sol:
      let (b, _) = biotSavartCircularLoopAndJacobian(zeroEmVec3[T](), lp.center, lp.axis, lp.radius, lp.current)
      bSol = bSol + b
    let bSolRef = T(EmMu0) * T(200) * T(5) / sqrt(T(4) + T(0.04))
    check abs(bSol.z - bSolRef) / bSolRef < T(1e-4)

  test "Hanson-Hirshman segment square loop analytical center field":
    let L = T(1)
    let h = T(0.5) * L
    let I = T(10)
    let pts = [
      emVec3(-h, -h, T(0)), emVec3(h, -h, T(0)),
      emVec3(h, h, T(0)), emVec3(-h, h, T(0))
    ]
    var bTot = zeroEmVec3[T]()
    var jTot = zeroEmMat3[T]()
    for k in 0 ..< 4:
      let (b, j) = biotSavartSegmentAndJacobian(zeroEmVec3[T](), pts[k], pts[(k + 1) mod 4], I)
      bTot = bTot + b
      jTot = jTot + j
    let bRef = T(2) * sqrt(T(2)) * T(EmMu0) * I / (T(PI) * L)
    check abs(bTot.z - bRef) / bRef < tol
    check abs(jTot.c0.x + jTot.c1.y + jTot.c2.z) < tol

  test "Dipole-dipole Newton-III linear & angular momentum conservation":
    let rA = emVec3(T(-0.15), T(0.08), T(0.04))
    let rB = emVec3(T(0.22), T(-0.11), T(0.19))
    let mA = emVec3(T(1.2), T(-0.5), T(0.9))
    let mB = emVec3(T(-0.7), T(2.1), T(0.4))
    let res = dipolePairInteract(rA, mA, rB, mB, T(0.02))
    check emLen(res.forceOnA + res.forceOnB) < tol
    let netTorque = res.torqueOnA + res.torqueOnB + emCross(rA, res.forceOnA) + emCross(rB, res.forceOnB)
    check emLen(netTorque) / max(emLen(res.torqueOnA), T(1e-12)) < (when T is float64: T(1e-13) else: T(1e-5))
    let (_, jFromB) = dipoleFieldAndJacobian(rA, rB, mB, T(0.02))
    let fKelvin = emMat3TransposeMul(jFromB, mA)
    check emLen(fKelvin - res.forceOnA) / max(emLen(res.forceOnA), T(1e-12)) < (when T is float64: T(1e-13) else: T(1e-5))

  test "Reitz-Saslow thin sheet passivity & drag-to-lift ratio":
    let v0 = T(13.72)
    let nHat = emVec3(T(0), T(1), T(0))
    let m = emVec3(T(0.8), T(2.2), T(-0.4))
    for rv in [T(0.1), T(1), T(10), T(100)]:
      let v = emVec3(rv * v0, T(0), T(0))
      let res = eddyThinSheetClosedForm(m, T(0.03), v, nHat, v0, T(0.005))
      check emDot(res.force, v) <= T(0)
      check res.force.y > T(0)
      let ratio = -res.force.x / res.force.y
      check abs(ratio - (T(1) / rv)) / max(T(1), T(1) / rv) < (when T is float64: T(1e-12) else: T(1e-5))

  test "Conducting sphere exponential-Euler spin-down":
    let B = emVec3(T(0), T(0), T(1))
    let omega0 = emVec3(T(10), T(0), T(4))
    let omega1 = eddySphereExpEuler(omega0, B, T(5.8e7), T(0.02), T(1e-4), T(0.5))
    check abs(omega1.z - T(4)) < tol
    check omega1.x >= T(0) and omega1.x < omega0.x

  test "Boris & Higuera-Cary energy conservation":
    var xB = zeroEmVec3[T]()
    var vB = emVec3(T(1e5), T(2e4), T(-3e4))
    let v0Sq = emLenSq(vB)
    for _ in 0 ..< 1000:
      stepBoris(xB, vB, T(1.75882001076e11), zeroEmVec3[T](), emVec3(T(0), T(0), T(0.01)), T(1e-11))
    check abs(emLenSq(vB) - v0Sq) / v0Sq < (when T is float64: T(1e-12) else: T(1e-4))

    var xH = zeroEmVec3[T]()
    let c = T(EmSpeedOfLight)
    let g0 = T(5)
    var uH = emVec3(sqrt(g0 * g0 - T(1)) * c, T(0), T(0))
    var gEnd = g0
    for _ in 0 ..< 500:
      gEnd = stepHigueraCary(xH, uH, T(1.75882001076e11), zeroEmVec3[T](), emVec3(T(0), T(0), T(0.1)), T(1e-11), c)
    check abs(gEnd - g0) / g0 < (when T is float64: T(1e-12) else: T(1e-4))

suite "universal-electromagnetics3d-nim [float64]":
  runSuite[float64]()

suite "universal-electromagnetics3d-nim [float32]":
  runSuite[float32]()
