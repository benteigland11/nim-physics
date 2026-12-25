## Standalone Generic 3D Mass Properties & Inertia Tensor Library (`T: SomeFloat`).
##
## Features:
## - Golub & Van Loan (§8.5.2) cyclic Jacobi 3x3 symmetric eigensolver (`symEigen3x3`, `det(V) = +1`)
## - Exact primitive principal moments: `boxInertia`, `sphereInertia`, volume-weighted `capsuleInertia`
## - Kallay (2006) exact signed-tetrahedron `polyhedralMassProperties` for closed triangle meshes
## - Steiner parallel-axis `combineMassProperties` with automatic principal-axis diagonalization

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Mat3*[T: SomeFloat] = object
    cols*: array[3, Vec3[T]]

  Quat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  Transform3D*[T: SomeFloat] = object
    rotation*: Quat[T]
    translation*: Vec3[T]

  SymEigen3*[T: SomeFloat] = object
    eigenvalues*: Vec3[T]   ## Principal values sorted descending (x >= y >= z)
    eigenvectors*: Mat3[T]  ## Right-handed orthonormal columns (det = +1)
    sweeps*: int            ## Cyclic Jacobi sweeps taken

  MassProperties*[T: SomeFloat] = object
    mass*: T
    com*: Vec3[T]              ## Center of mass in authoring frame
    inertiaAtCom*: Mat3[T]     ## Symmetric 3x3 inertia tensor about com
    principalInertia*: Vec3[T] ## Diagonal principal moments about com
    principalRot*: Quat[T]     ## Rotation from principal-axis frame to authoring frame

func epsVal[T: SomeFloat](): T {.inline.} =
  when sizeof(T) == 4: 1.1920929e-7'f32
  else: 2.220446049250313e-16'f64

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  Vec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `-`*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  vec3(-v.x, -v.y, -v.z)

func `*`*[T: SomeFloat](v: Vec3[T]; s: T): Vec3[T] {.inline.} =
  vec3(v.x * s, v.y * s, v.z * s)

func dot*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)

func lengthSq*[T: SomeFloat](v: Vec3[T]): T {.inline.} =
  dot(v, v)

func length*[T: SomeFloat](v: Vec3[T]): T {.inline.} =
  sqrt(lengthSq(v))

func normalizeSafe*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  let sq = lengthSq(v)
  if sq <= T(0): return zeroVec3[T]()
  v * (T(1) / sqrt(sq))

func zeroMat3*[T: SomeFloat](): Mat3[T] {.inline.} =
  let z = zeroVec3[T]()
  Mat3[T](cols: [z, z, z])

func identity3*[T: SomeFloat](): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    vec3(T(1), T(0), T(0)),
    vec3(T(0), T(1), T(0)),
    vec3(T(0), T(0), T(1)),
  ])

func `*`*[T: SomeFloat](m: Mat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  m.cols[0] * v.x + m.cols[1] * v.y + m.cols[2] * v.z

func `*`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [a * b.cols[0], a * b.cols[1], a * b.cols[2]])

func transpose*[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    vec3(m.cols[0].x, m.cols[1].x, m.cols[2].x),
    vec3(m.cols[0].y, m.cols[1].y, m.cols[2].y),
    vec3(m.cols[0].z, m.cols[1].z, m.cols[2].z),
  ])

func determinant*[T: SomeFloat](m: Mat3[T]): T {.inline.} =
  dot(m.cols[0], cross(m.cols[1], m.cols[2]))

func frobeniusNorm*[T: SomeFloat](m: Mat3[T]): T {.inline.} =
  sqrt(lengthSq(m.cols[0]) + lengthSq(m.cols[1]) + lengthSq(m.cols[2]))

func identityQuat*[T: SomeFloat](): Quat[T] {.inline.} =
  Quat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func normalizeQuat*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  let nSq = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if nSq <= T(0): return identityQuat[T]()
  let inv = T(1) / sqrt(nSq)
  Quat[T](x: q.x * inv, y: q.y * inv, z: q.z * inv, w: q.w * inv)

func quatFromAxisAngle*[T: SomeFloat](axis: Vec3[T]; angle: T): Quat[T] {.inline.} =
  let n = normalizeSafe(axis)
  if lengthSq(n) <= T(0): return identityQuat[T]()
  let half = angle * T(0.5)
  let s = sin(half)
  Quat[T](x: n.x * s, y: n.y * s, z: n.z * s, w: cos(half))

func rotateVec*[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let qv = vec3(q.x, q.y, q.z)
  let t = cross(qv, v) * T(2)
  v + t * q.w + cross(qv, t)

func toMat3*[T: SomeFloat](q: Quat[T]): Mat3[T] {.inline.} =
  let xx = q.x * q.x
  let yy = q.y * q.y
  let zz = q.z * q.z
  let xy = q.x * q.y
  let xz = q.x * q.z
  let yz = q.y * q.z
  let wx = q.w * q.x
  let wy = q.w * q.y
  let wz = q.w * q.z
  Mat3[T](cols: [
    vec3(T(1) - T(2) * (yy + zz), T(2) * (xy + wz), T(2) * (xz - wy)),
    vec3(T(2) * (xy - wz), T(1) - T(2) * (xx + zz), T(2) * (yz + wx)),
    vec3(T(2) * (xz + wy), T(2) * (yz - wx), T(1) - T(2) * (xx + yy)),
  ])

func toQuat*[T: SomeFloat](m: Mat3[T]): Quat[T] {.inline.} =
  ## Shepperd (1978) branch-stable rotation matrix to unit quaternion conversion.
  let m00 = m.cols[0].x; let m10 = m.cols[0].y; let m20 = m.cols[0].z
  let m01 = m.cols[1].x; let m11 = m.cols[1].y; let m21 = m.cols[1].z
  let m02 = m.cols[2].x; let m12 = m.cols[2].y; let m22 = m.cols[2].z
  let tr = m00 + m11 + m22
  var q: Quat[T]
  if tr > T(0):
    let s = sqrt(tr + T(1)) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: (m21 - m12) * invS, y: (m02 - m20) * invS, z: (m10 - m01) * invS, w: T(0.25) * s)
  elif m00 > m11 and m00 > m22:
    let s = sqrt(T(1) + m00 - m11 - m22) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: T(0.25) * s, y: (m01 + m10) * invS, z: (m02 + m20) * invS, w: (m21 - m12) * invS)
  elif m11 > m22:
    let s = sqrt(T(1) + m11 - m00 - m22) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: (m01 + m10) * invS, y: T(0.25) * s, z: (m12 + m21) * invS, w: (m02 - m20) * invS)
  else:
    let s = sqrt(T(1) + m22 - m00 - m11) * T(2)
    let invS = T(1) / s
    q = Quat[T](x: (m02 + m20) * invS, y: (m12 + m21) * invS, z: T(0.25) * s, w: (m10 - m01) * invS)
  normalizeQuat(q)

func transform3d*[T: SomeFloat](rot: Quat[T]; pos: Vec3[T]): Transform3D[T] {.inline.} =
  Transform3D[T](rotation: rot, translation: pos)

func transformPoint*[T: SomeFloat](xf: Transform3D[T]; p: Vec3[T]): Vec3[T] {.inline.} =
  rotateVec(xf.rotation, p) + xf.translation

func diagonalInertia*[T: SomeFloat](ixx, iyy, izz: T): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    vec3(ixx, T(0), T(0)),
    vec3(T(0), iyy, T(0)),
    vec3(T(0), T(0), izz),
  ])

func inertiaWorld*[T: SomeFloat](iBody, r: Mat3[T]): Mat3[T] {.inline, gcsafe.} =
  r * iBody * transpose(r)

func inertiaWorldInv*[T: SomeFloat](iBodyInv: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline, gcsafe.} =
  r * iBodyInv * transpose(r)

func boxInertia*[T: SomeFloat](mass: T; halfExtents: Vec3[T]): Vec3[T] {.inline.} =
  ## Principal moments of inertia for a solid axis-aligned box: `(m/3)*(hy^2 + hz^2)`, etc.
  let k = mass / T(3)
  let hx2 = halfExtents.x * halfExtents.x
  let hy2 = halfExtents.y * halfExtents.y
  let hz2 = halfExtents.z * halfExtents.z
  vec3(k * (hy2 + hz2), k * (hx2 + hz2), k * (hx2 + hy2))

func sphereInertia*[T: SomeFloat](mass, radius: T): T {.inline.} =
  ## Moment of inertia of a solid sphere about any diameter: `(2/5) * m * r^2`.
  (T(2) / T(5)) * mass * radius * radius

func capsuleInertia*[T: SomeFloat](mass, halfHeight, radius: T): Vec3[T] {.inline.} =
  ## Exact solid Y-axis capsule (cylinder length 2*halfHeight + two hemispheres radius r).
  let r = max(radius, T(1e-6))
  let hh = max(halfHeight, T(0))
  let h = T(2) * hh
  let r2 = r * r
  let vc = T(PI) * r2 * h
  let vs = (T(4) / T(3)) * T(PI) * r2 * r
  let vTot = vc + vs
  if vTot <= T(0) or mass <= T(0):
    return zeroVec3[T]()
  let mc = mass * (vc / vTot)
  let ms = mass - mc
  let iy = T(0.5) * mc * r2 + T(0.4) * ms * r2
  let ixz = mc * (h * h / T(12) + T(0.25) * r2) +
            ms * (T(0.4) * r2 + hh * hh + T(0.75) * hh * r)
  vec3(ixz, iy, ixz)

func symEigen3x3*[T: SomeFloat](a: Mat3[T]; maxSweeps: int = 16): SymEigen3[T] =
  ## Golub & Van Loan §8.5.2 cyclic Jacobi eigensolver for a 3x3 symmetric matrix.
  ## Returns eigenvalues sorted descending and right-handed eigenvectors (`det(V) = +1`).
  var d00 = a.cols[0].x
  var d11 = a.cols[1].y
  var d22 = a.cols[2].z
  var d01 = T(0.5) * (a.cols[1].x + a.cols[0].y)
  var d02 = T(0.5) * (a.cols[2].x + a.cols[0].z)
  var d12 = T(0.5) * (a.cols[2].y + a.cols[1].z)

  var v0 = vec3(T(1), T(0), T(0))
  var v1 = vec3(T(0), T(1), T(0))
  var v2 = vec3(T(0), T(0), T(1))

  when sizeof(T) == 4:
    const tol = 1e-7'f32
  else:
    const tol = 1e-15'f64

  let scaleFloor = tol * max(T(1), max(abs(d00), max(abs(d11), abs(d22))))
  var sweepsTaken = 0

  template jacobiStep(app, aqq, apq, apr, aqr: var T; vp, vq: var Vec3[T]; rotated: var bool) =
    let thresh = max(tol * sqrt(abs(app * aqq)), scaleFloor * tol)
    if abs(apq) > thresh:
      rotated = true
      let tau = (aqq - app) / (T(2) * apq)
      let t =
        if tau >= T(0):
          T(1) / (tau + sqrt(T(1) + tau * tau))
        else:
          T(-1) / (-tau + sqrt(T(1) + tau * tau))
      let c = T(1) / sqrt(T(1) + t * t)
      let s = t * c
      app = app - t * apq
      aqq = aqq + t * apq
      apq = T(0)
      let oldApr = apr
      let oldAqr = aqr
      apr = c * oldApr - s * oldAqr
      aqr = s * oldApr + c * oldAqr
      let oldVp = vp
      let oldVq = vq
      vp = oldVp * c - oldVq * s
      vq = oldVp * s + oldVq * c

  for sw in 1 .. maxSweeps:
    var rotated = false
    jacobiStep(d00, d11, d01, d02, d12, v0, v1, rotated)
    jacobiStep(d00, d22, d02, d01, d12, v0, v2, rotated)
    jacobiStep(d11, d22, d12, d01, d02, v1, v2, rotated)
    sweepsTaken = sw
    if not rotated:
      break

  var e0 = d00; var e1 = d11; var e2 = d22
  if e0 < e1:
    swap(e0, e1); swap(v0, v1)
  if e0 < e2:
    swap(e0, e2); swap(v0, v2)
  if e1 < e2:
    swap(e1, e2); swap(v1, v2)

  v0 = normalizeSafe(v0)
  v1 = normalizeSafe(v1 - v0 * dot(v0, v1))
  v2 = normalizeSafe(cross(v0, v1))
  if dot(v0, cross(v1, v2)) < T(0):
    v2 = -v2

  SymEigen3[T](
    eigenvalues: vec3(e0, e1, e2),
    eigenvectors: Mat3[T](cols: [v0, v1, v2]),
    sweeps: sweepsTaken,
  )

func polyhedralMassProperties*[V](
  verts: openArray[V];
  tris: openArray[array[3, int32]];
  density: SomeFloat = 1.0;
): MassProperties[typeof(default(V).x)] {.gcsafe.} =
  type T = typeof(default(V).x)
  let dens = T(density)
  ## Kallay (2006) exact signed-tetrahedron mass, COM, and inertia tensor about COM.
  if verts.len == 0 or tris.len == 0 or dens <= T(0):
    return MassProperties[T](
      mass: T(0), com: zeroVec3[T](), inertiaAtCom: zeroMat3[T](),
      principalInertia: zeroVec3[T](), principalRot: identityQuat[T](),
    )

  var refPt = zeroVec3[T]()
  for i in 0 ..< verts.len:
    let vi = verts[i]
    refPt = refPt + vec3(T(vi.x), T(vi.y), T(vi.z))
  refPt = refPt * (T(1) / T(verts.len))

  var vol6Sum = T(0)
  var comSum = zeroVec3[T]()
  var mxx = T(0); var myy = T(0); var mzz = T(0)
  var mxy = T(0); var mxz = T(0); var myz = T(0)

  for ti in 0 ..< tris.len:
    let tri = tris[ti]
    let v0 = verts[int(tri[0])]
    let v1 = verts[int(tri[1])]
    let v2 = verts[int(tri[2])]
    let a = vec3(T(v0.x), T(v0.y), T(v0.z)) - refPt
    let b = vec3(T(v1.x), T(v1.y), T(v1.z)) - refPt
    let c = vec3(T(v2.x), T(v2.y), T(v2.z)) - refPt
    let v6 = dot(a, cross(b, c))
    vol6Sum += v6
    comSum = comSum + (a + b + c) * v6

    mxx += v6 * (a.x * a.x + b.x * b.x + c.x * c.x + a.x * b.x + b.x * c.x + c.x * a.x)
    myy += v6 * (a.y * a.y + b.y * b.y + c.y * c.y + a.y * b.y + b.y * c.y + c.y * a.y)
    mzz += v6 * (a.z * a.z + b.z * b.z + c.z * c.z + a.z * b.z + b.z * c.z + c.z * a.z)
    mxy += v6 * (T(2) * (a.x * a.y + b.x * b.y + c.x * c.y) + a.x * b.y + b.x * a.y + b.x * c.y + c.x * b.y + c.x * a.y + a.x * c.y)
    mxz += v6 * (T(2) * (a.x * a.z + b.x * b.z + c.x * c.z) + a.x * b.z + b.x * a.z + b.x * c.z + c.x * b.z + c.x * a.z + a.x * c.z)
    myz += v6 * (T(2) * (a.y * a.z + b.y * b.z + c.y * c.z) + a.y * b.z + b.y * a.z + b.y * c.z + c.y * b.z + c.y * a.z + a.y * c.z)

  if abs(vol6Sum) <= epsVal[T]() * epsVal[T]():
    return MassProperties[T](
      mass: T(0), com: refPt, inertiaAtCom: zeroMat3[T](),
      principalInertia: zeroVec3[T](), principalRot: identityQuat[T](),
    )

  let signFlip = if vol6Sum < T(0): T(-1) else: T(1)
  let vol = (vol6Sum * signFlip) / T(6)
  let comRel = comSum * (T(1) / (T(4) * vol6Sum))
  let com = refPt + comRel
  let mass = dens * vol

  let cxx = dens * ((mxx * signFlip) / T(60) - vol * comRel.x * comRel.x)
  let cyy = dens * ((myy * signFlip) / T(60) - vol * comRel.y * comRel.y)
  let czz = dens * ((mzz * signFlip) / T(60) - vol * comRel.z * comRel.z)
  let cxy = dens * ((mxy * signFlip) / T(120) - vol * comRel.x * comRel.y)
  let cxz = dens * ((mxz * signFlip) / T(120) - vol * comRel.x * comRel.z)
  let cyz = dens * ((myz * signFlip) / T(120) - vol * comRel.y * comRel.z)

  let iMat = Mat3[T](cols: [
    vec3(max(T(0), cyy + czz), -cxy, -cxz),
    vec3(-cxy, max(T(0), cxx + czz), -cyz),
    vec3(-cxz, -cyz, max(T(0), cxx + cyy)),
  ])
  let eig = symEigen3x3(iMat)
  MassProperties[T](
    mass: mass,
    com: com,
    inertiaAtCom: iMat,
    principalInertia: vec3(max(T(0), eig.eigenvalues.x), max(T(0), eig.eigenvalues.y), max(T(0), eig.eigenvalues.z)),
    principalRot: toQuat(eig.eigenvectors),
  )

func combineMassProperties*[T: SomeFloat](
  parts: openArray[tuple[props: MassProperties[T], localXf: Transform3D[T]]];
): MassProperties[T] =
  ## Steiner parallel-axis composition of N rigid parts with principal-axis diagonalization.
  var totalMass = T(0)
  var weightedCom = zeroVec3[T]()
  for i in 0 ..< parts.len:
    let m = parts[i].props.mass
    if m > T(0):
      let partCom = transformPoint(parts[i].localXf, parts[i].props.com)
      totalMass += m
      weightedCom = weightedCom + partCom * m

  if totalMass <= T(0):
    return MassProperties[T](
      mass: T(0), com: zeroVec3[T](), inertiaAtCom: zeroMat3[T](),
      principalInertia: zeroVec3[T](), principalRot: identityQuat[T](),
    )

  let com = weightedCom * (T(1) / totalMass)
  var i00 = T(0); var i11 = T(0); var i22 = T(0)
  var i01 = T(0); var i02 = T(0); var i12 = T(0)

  for i in 0 ..< parts.len:
    let m = parts[i].props.mass
    if m <= T(0): continue
    let r = toMat3(parts[i].localXf.rotation)
    let iRot = inertiaWorld(parts[i].props.inertiaAtCom, r)
    let partCom = transformPoint(parts[i].localXf, parts[i].props.com)
    let d = partCom - com
    let d2 = lengthSq(d)
    i00 += iRot.cols[0].x + m * (d2 - d.x * d.x)
    i11 += iRot.cols[1].y + m * (d2 - d.y * d.y)
    i22 += iRot.cols[2].z + m * (d2 - d.z * d.z)
    i01 += iRot.cols[1].x - m * d.x * d.y
    i02 += iRot.cols[2].x - m * d.x * d.z
    i12 += iRot.cols[2].y - m * d.y * d.z

  let iMat = Mat3[T](cols: [
    vec3(i00, i01, i02),
    vec3(i01, i11, i12),
    vec3(i02, i12, i22),
  ])
  let eig = symEigen3x3(iMat)
  MassProperties[T](
    mass: totalMass,
    com: com,
    inertiaAtCom: iMat,
    principalInertia: vec3(max(T(0), eig.eigenvalues.x), max(T(0), eig.eigenvalues.y), max(T(0), eig.eigenvalues.z)),
    principalRot: toQuat(eig.eigenvectors),
  )
