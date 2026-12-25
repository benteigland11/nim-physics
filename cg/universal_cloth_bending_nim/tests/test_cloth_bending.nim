import std/[unittest, math]
import ../src/cloth_bending_lib

proc runBendSuite[T: SomeFloat]() =
  test "Signed-atan2 dihedral gradient FD accuracy across flat & folded angles":
    let eps = when T is float64: T(1e-7) else: T(1e-3)
    var maxErr = T(0)
    for ang in [0.0, 1e-5, 0.5, 1.5, -0.7]:
      let p0 = vec3(T(0.1), T(-0.2), T(0.3))
      let p1 = vec3(T(1.3), T(0.1), T(-0.1))
      let e = (p1 - p0) * (T(1) / length(p1 - p0))
      let leftRaw = cross(vec3(T(0), T(0), T(1)), e)
      let left = leftRaw * (T(1) / length(leftRaw))
      let nRef = cross(e, left)
      let p2 = p0 + e * T(0.35) + left * T(0.8)
      let p3 = p0 + e * T(0.75) - left * T(0.9 * cos(ang)) + nRef * T(0.9 * sin(ang))
      let dg = signedDihedralAngleAndGrad(p0, p1, p2, p3)
      check dg.valid
      check length(dg.g0 + dg.g1 + dg.g2 + dg.g3) < (when T is float64: 1e-12 else: 1e-5'f32)
      let pts = [p0, p1, p2, p3]
      let gs = [dg.g0, dg.g1, dg.g2, dg.g3]
      for vi in 0 .. 3:
        for ax in 0 .. 2:
          var pp = pts; var pm = pts
          if ax == 0: pp[vi].x += eps; pm[vi].x -= eps
          elif ax == 1: pp[vi].y += eps; pm[vi].y -= eps
          else: pp[vi].z += eps; pm[vi].z -= eps
          let fd = (signedDihedralAngleAndGrad(pp[0], pp[1], pp[2], pp[3]).theta -
                    signedDihedralAngleAndGrad(pm[0], pm[1], pm[2], pm[3]).theta) / (T(2) * eps)
          let an = if ax == 0: gs[vi].x elif ax == 1: gs[vi].y else: gs[vi].z
          let rel = abs(an - fd) / max(T(1), abs(fd))
          if rel > maxErr: maxErr = rel
    when T is float64:
      check maxErr < 1e-7
    else:
      check maxErr < 1e-3'f32

  test "Dihedral & isometric bending relax folded quad symmetrically":
    let flatVerts = @[
      vec3(T(-0.5), T(0), T(0)),
      vec3(T(0.5), T(0), T(0)),
      vec3(T(0), T(0.6), T(0)),
      vec3(T(0), T(-0.6), T(0)),
    ]
    let hinge = initBendHinge(flatVerts, 0, 1, 2, 3, compliance = T(1e-4))
    check hinge.isoValid
    var posD = @[flatVerts[0], flatVerts[1], vec3(T(0), T(0.5), T(0.4)), vec3(T(0), T(-0.5), T(0.4))]
    var posI = posD
    let invM = @[T(1), T(1), T(1), T(1)]
    for _ in 0 ..< 50:
      solveDihedralBend(posD, invM, hinge, T(1.0 / 60.0))
      solveIsometricBend(posI, invM, hinge, T(1.0 / 60.0))
    check abs(posD[2].z - posD[3].z) < T(1e-6)
    check abs(posI[2].z - posI[3].z) < T(1e-6)
    check abs(signedDihedralAngleAndGrad(posD[0], posD[1], posD[2], posD[3]).theta) < T(0.05)

suite "Cloth Bending float32":
  runBendSuite[float32]()

suite "Cloth Bending float64":
  runBendSuite[float64]()

type
  ExtBendVec3[T: SomeFloat] = object
    x, y, z: T

suite "ClothBending v1.1.0 generic pos: var openArray[V]":
  test "solveDihedralBend and solveIsometricBend with external Vec3 are bit-exact":
    proc runExt[T: SomeFloat]() =
      let restVerts = @[
        vec3(T(0), T(0), T(0)),
        vec3(T(1), T(0), T(0)),
        vec3(T(0.5), T(1), T(0)),
        vec3(T(0.5), T(-1), T(0)),
      ]
      let h = initBendHinge(restVerts, 0'i32, 1'i32, 2'i32, 3'i32, T(1e-3))
      let invMass = @[T(1), T(1), T(1), T(1)]

      var dRef = @[
        vec3(T(0), T(0), T(0)),
        vec3(T(1), T(0), T(0)),
        vec3(T(0.5), T(0.8), T(0.6)),
        vec3(T(0.5), T(-0.9), T(0.4)),
      ]
      var dExt = @[
        ExtBendVec3[T](x: T(0), y: T(0), z: T(0)),
        ExtBendVec3[T](x: T(1), y: T(0), z: T(0)),
        ExtBendVec3[T](x: T(0.5), y: T(0.8), z: T(0.6)),
        ExtBendVec3[T](x: T(0.5), y: T(-0.9), z: T(0.4)),
      ]
      solveDihedralBend(dRef, invMass, h, T(0.01))
      solveDihedralBend(dExt, invMass, h, T(0.01))
      for i in 0 ..< 4:
        check dExt[i].x == dRef[i].x
        check dExt[i].y == dRef[i].y
        check dExt[i].z == dRef[i].z

      var iRef = @[
        vec3(T(0), T(0), T(0)),
        vec3(T(1), T(0), T(0)),
        vec3(T(0.5), T(0.8), T(0.6)),
        vec3(T(0.5), T(-0.9), T(0.4)),
      ]
      var iExt = @[
        ExtBendVec3[T](x: T(0), y: T(0), z: T(0)),
        ExtBendVec3[T](x: T(1), y: T(0), z: T(0)),
        ExtBendVec3[T](x: T(0.5), y: T(0.8), z: T(0.6)),
        ExtBendVec3[T](x: T(0.5), y: T(-0.9), z: T(0.4)),
      ]
      solveIsometricBend(iRef, invMass, h, T(0.01))
      solveIsometricBend(iExt, invMass, h, T(0.01))
      for i in 0 ..< 4:
        check iExt[i].x == iRef[i].x
        check iExt[i].y == iRef[i].y
        check iExt[i].z == iRef[i].z

    runExt[float64]()
    runExt[float32]()
