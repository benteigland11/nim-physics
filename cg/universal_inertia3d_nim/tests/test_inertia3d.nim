import std/[math, unittest]
import inertia3d_lib

suite "Inertia3D (float32 & float64)":
  test "symEigen3x3 reconstruction, orthogonality & det=+1":
    let r = toMat3(quatFromAxisAngle(vec3(0.3, -0.7, 0.6), 1.1))
    let a = r * diagonalInertia(12.5, 4.2, 0.8) * transpose(r)
    let eig = symEigen3x3(a)
    let recon = eig.eigenvectors * diagonalInertia(eig.eigenvalues.x, eig.eigenvalues.y, eig.eigenvalues.z) * transpose(eig.eigenvectors)
    let diff = Mat3[float64](cols: [recon.cols[0] - a.cols[0], recon.cols[1] - a.cols[1], recon.cols[2] - a.cols[2]])
    check frobeniusNorm(diff) / frobeniusNorm(a) < 1e-13
    check determinant(eig.eigenvectors) > 0.999999999999
    check eig.sweeps <= 8

  test "capsuleInertia matches analytical volume-weighted formula and sphere limit":
    let ci = capsuleInertia(3.0, 0.0, 0.5)
    let si = sphereInertia(3.0, 0.5)
    check abs(ci.x - si) < 1e-14
    check abs(ci.y - si) < 1e-14
    let ci2 = capsuleInertia(5.0'f32, 0.75'f32, 0.25'f32)
    check ci2.x > ci2.y and abs(ci2.x - ci2.z) < 1e-6'f32

  test "polyhedralMassProperties exact on offset box":
    let off = vec3(5.0, -3.0, 2.0)
    let hx = 1.0; let hy = 2.0; let hz = 0.5
    let verts = [
      off + vec3(-hx, -hy, -hz), off + vec3( hx, -hy, -hz),
      off + vec3( hx,  hy, -hz), off + vec3(-hx,  hy, -hz),
      off + vec3(-hx, -hy,  hz), off + vec3( hx, -hy,  hz),
      off + vec3( hx,  hy,  hz), off + vec3(-hx,  hy,  hz),
    ]
    let tris = [
      [0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32],
      [4'i32, 5'i32, 6'i32], [4'i32, 6'i32, 7'i32],
      [0'i32, 1'i32, 5'i32], [0'i32, 5'i32, 4'i32],
      [2'i32, 3'i32, 7'i32], [2'i32, 7'i32, 6'i32],
      [0'i32, 4'i32, 7'i32], [0'i32, 7'i32, 3'i32],
      [1'i32, 2'i32, 6'i32], [1'i32, 6'i32, 5'i32],
    ]
    let mp = polyhedralMassProperties(verts, tris, 2.0)
    let expectedMass = 2.0 * (2.0 * hx * 2.0 * hy * 2.0 * hz)
    let expectedI = boxInertia(expectedMass, vec3(hx, hy, hz))
    check abs(mp.mass - expectedMass) < 1e-12
    check length(mp.com - off) < 1e-12
    check abs(mp.inertiaAtCom.cols[0].x - expectedI.x) < 1e-12
    check abs(mp.inertiaAtCom.cols[1].y - expectedI.y) < 1e-12
    check abs(mp.inertiaAtCom.cols[2].z - expectedI.z) < 1e-12

  test "combineMassProperties 8-octant cube equals single cube":
    var parts: seq[tuple[props: MassProperties[float64], localXf: Transform3D[float64]]] = @[]
    let subI = boxInertia(1.0, vec3(0.5, 0.5, 0.5))
    let subProps = MassProperties[float64](
      mass: 1.0, com: zeroVec3[float64](),
      inertiaAtCom: diagonalInertia(subI.x, subI.y, subI.z),
      principalInertia: subI, principalRot: identityQuat[float64](),
    )
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          parts.add((subProps, transform3d(identityQuat[float64](), vec3(float64(sx) * 0.5, float64(sy) * 0.5, float64(sz) * 0.5))))
    let comb = combineMassProperties(parts)
    let refI = boxInertia(8.0, vec3(1.0, 1.0, 1.0))
    check abs(comb.mass - 8.0) < 1e-13
    check length(comb.com) < 1e-13
    check abs(comb.principalInertia.x - refI.x) < 1e-12
    check abs(comb.principalInertia.z - refI.z) < 1e-12

type
  ExtVert3[T: SomeFloat] = object
    x, y, z: T

suite "Inertia3D v1.1.0 additions":
  test "inertiaWorldInv is exact inverse of inertiaWorld":
    let iBody = diagonalInertia(2.0, 5.0, 8.0)
    let iBodyInv = diagonalInertia(0.5, 0.2, 0.125)
    let q = Quat[float64](x: 0.3, y: -0.4, z: 0.5, w: 0.70710678)
    let n = sqrt(q.x*q.x + q.y*q.y + q.z*q.z + q.w*q.w)
    let qn = Quat[float64](x: q.x/n, y: q.y/n, z: q.z/n, w: q.w/n)
    let r = toMat3(qn)
    let iw = inertiaWorld(iBody, r)
    let iwi = inertiaWorldInv(iBodyInv, r)
    let prod = iw * iwi
    check abs(prod.cols[0].x - 1.0) < 1e-12
    check abs(prod.cols[1].y - 1.0) < 1e-12
    check abs(prod.cols[2].z - 1.0) < 1e-12
    check abs(prod.cols[0].y) < 1e-12
    check abs(prod.cols[0].z) < 1e-12
    check abs(prod.cols[1].x) < 1e-12
    check abs(prod.cols[1].z) < 1e-12
    check abs(prod.cols[2].x) < 1e-12
    check abs(prod.cols[2].y) < 1e-12

  test "polyhedralMassProperties accepts custom external Vec3":
    let verts = [
      ExtVert3[float64](x: 0.0, y: 0.0, z: 0.0),
      ExtVert3[float64](x: 2.0, y: 0.0, z: 0.0),
      ExtVert3[float64](x: 2.0, y: 2.0, z: 0.0),
      ExtVert3[float64](x: 0.0, y: 2.0, z: 0.0),
      ExtVert3[float64](x: 0.0, y: 0.0, z: 2.0),
      ExtVert3[float64](x: 2.0, y: 0.0, z: 2.0),
      ExtVert3[float64](x: 2.0, y: 2.0, z: 2.0),
      ExtVert3[float64](x: 0.0, y: 2.0, z: 2.0),
    ]
    let tris = [
      [0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32],
      [4'i32, 5'i32, 6'i32], [4'i32, 6'i32, 7'i32],
      [0'i32, 1'i32, 5'i32], [0'i32, 5'i32, 4'i32],
      [2'i32, 3'i32, 7'i32], [2'i32, 7'i32, 6'i32],
      [0'i32, 4'i32, 7'i32], [0'i32, 7'i32, 3'i32],
      [1'i32, 2'i32, 6'i32], [1'i32, 6'i32, 5'i32],
    ]
    let mp = polyhedralMassProperties(verts, tris, 3.0)
    check abs(mp.mass - 24.0) < 1e-10
    check abs(mp.com.x - 1.0) < 1e-10
    check abs(mp.com.y - 1.0) < 1e-10
    check abs(mp.com.z - 1.0) < 1e-10
    let mpDefault = polyhedralMassProperties(verts, tris)
    check abs(mpDefault.mass - 8.0) < 1e-10
