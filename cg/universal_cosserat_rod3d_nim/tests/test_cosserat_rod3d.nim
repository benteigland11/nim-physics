import std/[unittest, math]
import ../src/cosserat_rod3d_lib

suite "universal-cosserat-rod3d-nim":
  test "SO(3) exp/log and rightJacobian * rightJacobianInv == I across angles (f64 & f32)":
    template runLieCheck[T: SomeFloat](tol: T) =
      for ang in [T(1e-7), T(0.7), T(2.5), T(3.13)]:
        let axis = normalize(rodVec3(T(1), T(-2), T(3)))
        let th = axis * ang
        let q = expMapQuat(th)
        let thBack = logMapQuat(q)
        check length(thBack - th) < tol
        let prod = rightJacobian(th) * rightJacobianInv(th)
        let id = identityRodMat3[T]()
        check length(prod.c0 - id.c0) < tol
        check length(prod.c1 - id.c1) < tol
        check length(prod.c2 - id.c2) < tol
    runLieCheck[float64](1e-10)
    runLieCheck[float32](1e-4)

  test "closestSegmentSegment and closestSegmentBoxLocal exactness":
    let (s, t, c1, c2) = closestSegmentSegment(
      rodVec3(0.0, 0.0, 0.0), rodVec3(1.0, 0.0, 0.0),
      rodVec3(0.5, 1.0, -1.0), rodVec3(0.5, 1.0, 1.0),
    )
    check abs(s - 0.5) < 1e-12
    check abs(t - 0.5) < 1e-12
    check abs(length(c1 - c2) - 1.0) < 1e-12

    let (sb, segPt, boxPt) = closestSegmentBoxLocal(
      rodVec3(-2.0, 1.5, 0.0), rodVec3(2.0, 1.5, 0.0),
      rodVec3(0.5, 0.5, 0.5),
    )
    check abs(length(segPt - boxPt) - 1.0) < 1e-12
    check sb >= 0.0 and sb <= 1.0

  test "straight cantilever deflection and helical/ring constructors":
    let L = 1.0; let r = 0.01; let E = 1e7; let nu = 0.3; let rho = 1000.0
    let iCirc = 0.25 * PI * pow(r, 4.0)
    let area = PI * r * r
    let gMod = E / (2.0 * (1.0 + nu))
    let kShear = 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu)
    let tipForce = -(0.02 * 3.0 * E * iCirc) / (L * L * L)
    let omega1 = 3.516 * sqrt(E * iCirc / (rho * area * pow(L, 4.0)))
    let simTime = 12.0 / omega1
    let nSteps = 600
    let h = simTime / float64(nSteps * 4)
    var rod = initStraightRodCore[float64](
      16, L, r, rho, E, nu, iterations = 24, damping = 1.6 * omega1
    )
    setNodeFixed(rod, 0, true, true)
    rod.extForce[16] = rodVec3(0.0, tipForce, 0.0)
    for _ in 0 ..< nSteps * 4:
      stepRodCoreSubstep(rod, h, zeroRodVec3[float64]())
    let expected = tipForce * (L * L * L / (3.0 * E * iCirc) + L / (kShear * gMod * area))
    let errRel = abs(rod.pos[16].y - expected) / abs(expected)
    check errRel < 0.01

    let helix = initHelicalRodCore[float64](16, 0.1, 0.05, 2.0, 0.005, 1000.0, 1e6, 0.3)
    check helix.nNodes == 17 and helix.nElems == 16
    let ring = initCircularRingRodCore[float64](16, 0.25, 0.006, 1000.0, 2e6, 0.0, twistTurns = 1.0)
    check ring.closed and ring.nNodes == 16 and ring.nElems == 16
