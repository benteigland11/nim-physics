import std/[unittest, math]
import ../src/variable_mass3d_lib

proc composite[T](ms: openArray[T]; cs: openArray[VVec3[T]]): tuple[m: T, c: VVec3[T]] =
  var m = T(0)
  var c = vv(T(0), T(0), T(0))
  for i in 0 ..< ms.len:
    m += ms[i]
    c = vAdd(c, vScale(cs[i], ms[i]))
  (m, vScale(c, T(1) / m))

suite "Variable mass 3D kernels":
  test "column mass properties":
    let p = tankColumnMassProps[float64](0.5, 2.0, 1000.0, 1000.0 * PI * 0.25 * 1.0, 1, 1.0, vv(0.0, 0.0, 0.0))
    check abs(p.liquidHeight - 1.0) < 1e-12
    check abs(p.com[1] - (-0.5)) < 1e-12
    check abs(p.inertia[1] - p.mass * 0.125) < 1e-9
    check abs(p.inertia[0] - p.mass * (0.75 + 1.0) / 12.0) < 1e-9
    let q = tankColumnMassProps[float64](0.5, 2.0, 1000.0, 785.0, 2, -1.0, vv(1.0, 0.0, 0.0), 300.0, 0.1)
    check q.mass == 300.0
    check q.com[2] > 0.0
    check q.com[0] == 1.0

  test "composite CoM shift equals slice removal":
    let dryM = 50.0
    let dryC = vv(0.0, 0.3, 0.0)
    let c = vv(0.0, 1.0, 0.0)
    let p0 = 600.0
    let p1 = 580.0
    let a = tankColumnMassProps[float64](0.4, 2.0, 800.0, p0, 1, 1.0, c)
    let b = tankColumnMassProps[float64](0.4, 2.0, 800.0, p1, 1, 1.0, c)
    let s = liquidSliceCenter[float64](0.4, 2.0, 800.0, p0, p1, 1, 1.0, c)
    let before = composite([dryM, a.mass], [dryC, a.com])
    let after = composite([dryM, b.mass], [dryC, b.com])
    # M1 c1 = M0 c0 - dm * s
    for k in 0 .. 2:
      check abs(after.m * after.c[k] - (before.m * before.c[k] - (p0 - p1) * s[k])) < 1e-9

  test "jet damping closed form":
    let j = jetDampingImpulse[float64](0.2, vv(0.0, 0.0, -2.0), vv(0.3, 0.0, 0.0))
    check abs(j[0] - (-0.2 * 4.0 * 0.3)) < 1e-15
    check abs(j[1]) < 1e-15 and abs(j[2]) < 1e-15
    let t = thrustAngularImpulse[float64](vv(0.1, 0.0, -1.0), vv(0.0, 0.0, 5.0))
    check abs(t[1] - (-0.5)) < 1e-15

  test "ledger closes for a finite burn":
    let m0 = 100.0
    let dm = 2.0
    let ve = 300.0
    let dv = ve * ln(m0 / (m0 - dm))
    let wEff = effectiveExhaustVelocity(m0 - dm, dv, dm)
    var led: ExhaustLedger[float64]
    let v0 = vv(1.0, 2.0, 3.0)
    let d = vv(0.0, 0.0, 1.0)
    let J = vScale(d, (m0 - dm) * dv)
    let p = exhaustLedgerStep(led, dm, v0, J, vv(0.0, 0.0, -1.0))
    let v1 = vAdd(v0, vScale(d, dv))
    for k in 0 .. 2:
      check abs(m0 * v0[k] - ((m0 - dm) * v1[k] + led.linMom[k])) < 1e-10
      check abs(p[k] - dm * (v0[k] - wEff * d[k])) < 1e-9
    check wEff < ve and wEff > 0.98 * ve

  test "gimbal rate and angle limits":
    var a = 0.0
    for k in 0 ..< 10:
      a = gimbalStep(a, 1.0, 0.5, 0.1, 0.01)
      check abs(a - min(0.005 * float64(k + 1), 0.1)) < 1e-15
    for k in 0 ..< 100:
      a = gimbalStep(a, 1.0, 0.5, 0.1, 0.01)
    check a == 0.1
    check gimbalStep(0.05, 1.0, 0.0, 0.1, 0.01) == 0.05

  test "gimbal direction and basis":
    let axis = vv(0.0, 1.0, 0.0)
    let (a1, a2) = perpendicularBasis(axis)
    check abs(vDot(a1, axis)) < 1e-15 and abs(vDot(a2, axis)) < 1e-15 and abs(vDot(a1, a2)) < 1e-15
    let d = gimbalDirection(axis, a1, a2, 0.1, 0.0)
    check abs(vDot(d, axis) - cos(0.1)) < 1e-14
    check abs(sqrt(vDot(d, d)) - 1.0) < 1e-14

  test "float32 instantiation":
    let p = tankColumnMassProps[float32](0.5'f32, 2'f32, 1000'f32, 500'f32, 0, -1'f32, vv(0'f32, 0'f32, 0'f32))
    check p.com[0] > 0'f32
    check gimbalStep(0'f32, 1'f32, 1'f32, 0.2'f32, 0.1'f32) == 0.1'f32
