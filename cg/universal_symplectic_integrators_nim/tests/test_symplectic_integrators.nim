import std/[unittest, math]
import ../src/symplectic_integrators_lib

suite "Symplectic Integrators tests":
  test "harmonic oscillator convergence orders (float64)":
    let accel: AccelProc[float64] = proc (p: Vec3[float64]): Vec3[float64] = p * -1.0
    let exactX = cos(10.0)

    proc errFor(stepFn: proc(s: var State3D[float64]; a: AccelProc[float64]; dt: float64); dt: float64): float64 =
      var s = State3D[float64](pos: vec3(1.0, 0.0, 0.0), vel: vec3(0.0, 0.0, 0.0))
      for _ in 0 ..< int(round(10.0 / dt)):
        stepFn(s, accel, dt)
      abs(s.pos.x - exactX)

    let rSE = errFor(stepSymplecticEuler[float64], 0.05) / errFor(stepSymplecticEuler[float64], 0.025)
    let rV  = errFor(stepVerlet[float64], 0.05)          / errFor(stepVerlet[float64], 0.025)
    let rY4 = errFor(stepYoshida4[float64], 0.05)        / errFor(stepYoshida4[float64], 0.025)
    let rRK = errFor(stepRK4[float64], 0.05)             / errFor(stepRK4[float64], 0.025)

    check rSE > 1.7 and rSE < 2.3
    check rV  > 3.4 and rV  < 4.6
    check rY4 > 13.6 and rY4 < 18.4
    check rRK > 13.6 and rRK < 18.4

  test "Verlet time reversibility (float64 and float32)":
    proc testRev[T: SomeFloat](nSteps: int; tol: T) =
      let accel: AccelProc[T] = proc (p: Vec3[T]): Vec3[T] =
        let r2 = lengthSq(p)
        p * (T(-1) / (r2 * sqrt(r2)))
      let s0 = State3D[T](pos: vec3(T(0.5), T(0), T(0)), vel: vec3(T(0), sqrt(T(3)), T(0)))
      var s = s0
      for _ in 0 ..< nSteps: stepVerlet(s, accel, T(0.01))
      s.vel = s.vel * T(-1)
      for _ in 0 ..< nSteps: stepVerlet(s, accel, T(0.01))
      s.vel = s.vel * T(-1)
      check length(s.pos - s0.pos) < tol
      check length(s.vel - s0.vel) < tol

    testRev[float64](500, 1e-11)
    testRev[float32](100, 1e-4'f32)
