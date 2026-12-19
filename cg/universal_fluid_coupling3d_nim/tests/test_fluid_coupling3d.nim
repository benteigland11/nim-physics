import std/[unittest, math]
import fluid_coupling3d_lib

suite "universal-fluid-coupling3d-nim":
  test "tetrahedral exterior face extraction":
    # Single tetrahedron has 4 exterior faces
    let oneTet = @[[0'i32, 1'i32, 2'i32, 3'i32]]
    check extractTetBoundaryTris(oneTet).len == 4
    # Two tetrahedra sharing face (0,1,2) have 6 exterior faces
    let twoTets = @[[0'i32, 1'i32, 2'i32, 3'i32], [0'i32, 2'i32, 1'i32, 4'i32]]
    check extractTetBoundaryTris(twoTets).len == 6

  test "barycentric Akinci binding, inset, and exact momentum conservation (f32 & f64)":
    proc runCheck[T: SomeFloat]() =
      let verts = @[
        fcVec3(T(0), T(0), T(0)),
        fcVec3(T(0.1), T(0), T(0)),
        fcVec3(T(0.1), T(0.1), T(0)),
        fcVec3(T(0), T(0.1), T(0)),
      ]
      let tris = @[[0'i32, 1'i32, 2'i32], [0'i32, 2'i32, 3'i32]]
      let bnd = buildDeformableSurfaceBinding(verts, tris, T(0.105), T(1000.0), dskTriCentroid, T(0))
      check bnd.triVerts.len == 2
      check bnd.restPsi.len == 2
      for psi in bnd.restPsi:
        check psi > T(0)

      var samplePos: seq[FcVec3[T]]
      updateDeformableSamplePositions(bnd, verts, samplePos)
      check samplePos.len == 2

      let invMass = @[T(2), T(2), T(2), T(2)]
      # Shared vertices 0 and 2 between tri 0 and tri 1
      let sVal = computeSharedVertexInvMass(
        bnd, invMass,
        @[0'i32, 1'i32],
        @[fcVec3(T(1), T(0), T(0)), fcVec3(T(1), T(0), T(0))],
      )
      check sVal > T(0)

      var pos = verts
      let imp = fcVec3(T(0.3), T(-0.2), T(0.5))
      applyCanonicalBarycentricReactions(
        bnd, invMass,
        @[FcContactReaction[T](sampleIdx: 0'i32, impulse: imp)],
        pos,
      )
      # Total mass-weighted displacement must equal imp exactly
      var totalP = zeroFcVec3[T]()
      for i in 0 ..< pos.len:
        let m = T(1) / invMass[i]
        totalP = totalP + (pos[i] - verts[i]) * m
      let tol = when T is float64: T(1e-14) else: T(1e-6)
      check length(totalP - imp) < tol


      # Akinci (2013) cohesion C(r) & adhesion A(r) + Monaghan-Cleary central boundary viscosity
      let hK = T(0.1)
      check evalCohesionC(T(0), hK) == T(0)
      check evalCohesionC(hK, hK) == T(0)
      check evalCohesionC(T(0.75) * hK, hK) > T(0)
      check evalAdhesionA(T(0.4) * hK, hK) == T(0)
      check evalAdhesionA(hK, hK) == T(0)
      check evalAdhesionA(T(0.75) * hK, hK) > T(0)
      let xib = fcVec3(T(0.04), T(0.02), T(0.0))
      let vib = fcVec3(T(1.5), T(-0.3), T(0.0))
      let r = length(xib)
      let gradW = xib * (T(-5000.0) / r)
      let jV = computeBoundaryViscosityImpulse(
        xib, vib, gradW, hK, T(0.008), T(50.0), T(0.125), T(0.15), T(1000.0), T(1000.0), T(8.5), 4
      )
      # Strictly dissipative (jV . vib <= 0) and collinear with xib (xib x jV == 0)
      check dot(jV, vib) <= T(0)
      check length(cross(xib, jV)) < tol

    runCheck[float32]()
    runCheck[float64]()

  test "v1.4.0 dynamic-boundary grad1 masking & equal-and-opposite CSS Marangoni reaction":
    proc runV14[T: SomeFloat]() =
      let sp = T(0.05)
      let h = T(2.1) * sp
      let rho0 = T(1000.0)
      let m = rho0 * sp * sp * sp
      let fPos = fcVec3(T(0), T(0), T(0))
      var dbPos = @[fcVec3(T(0), -sp, T(0)), fcVec3(T(0), -T(2) * sp, T(0))]
      var dbPsi = @[m, m]
      let gMask = evalDynamicBoundaryGrad1Mask(fPos, dbPos, dbPsi, rho0, h)
      check gMask.y < T(0)
      let piI = FcSymMat3[T](xx: T(-5.0), yy: T(0), zz: T(-5.0))
      let (impF, impS) = evalCoupledMarangoniPairImpulse(piI, fcVec3(T(100.0), T(0), T(0)), m, rho0, m, T(0.005))
      let sumImp = impF + impS
      let tol = when T is float64: T(1e-15) else: T(1e-7)
      check length(impF) > T(0)
      check length(sumImp) <= tol
    runV14[float32]()
    runV14[float64]()
