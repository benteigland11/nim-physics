## Rigid-body inertia tensor utilities, Golub-Van Loan 3x3 cyclic Jacobi eigensolver,
## Kallay (2006) exact polyhedral mass properties, and Steiner parallel-axis composition
## parameterized over `T: SomeFloat`.
##
## References:
## - Golub, G. H., & Van Loan, C. F. (2013). *Matrix Computations* (4th ed.), §8.5.2.
## - Kallay, M. (2006). "Computing the Moment of Inertia of a Solid Defined by a Triangle Mesh."
##   *Journal of Graphics Tools*, 11(2), 51–57.

import std/math
import ./scalar
import ./vec3
import ./mat3
import ./quat
import ./transform

type
  SymEigen3*[T: SomeFloat] = object
    eigenvalues*: Vec3[T]   ## Principal values (sorted descending: x >= y >= z)
    eigenvectors*: Mat3[T]  ## Columns are right-handed orthonormal eigenvectors (det = +1)
    sweeps*: int            ## Cyclic Jacobi sweeps taken (<= 5 typical)

  MassProperties*[T: SomeFloat] = object
    mass*: T
    com*: Vec3[T]              ## Center of mass in input/authoring frame
    inertiaAtCom*: Mat3[T]     ## Symmetric 3x3 inertia tensor about com in authoring frame
    principalInertia*: Vec3[T] ## Diagonal principal moments about com
    principalRot*: Quat[T]     ## Rotation from principal-axis frame to authoring frame

func inertiaWorld*[T: SomeFloat](iBody: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline, gcsafe.} =
  ## Transforms a body-frame inertia tensor to world coordinates: `R * I_body * R^T`.
  r * iBody * transpose(r)

func inertiaWorldInv*[T: SomeFloat](iBodyInv: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline, gcsafe.} =
  ## Transforms a body-frame inverse inertia tensor to world coordinates: `R * I_body^-1 * R^T`.
  r * iBodyInv * transpose(r)

func diagonalInertia*[T: SomeFloat](ixx, iyy, izz: T): Mat3[T] {.inline, gcsafe.} =
  Mat3[T](cols: [
    vec3(ixx, T(0), T(0)),
    vec3(T(0), iyy, T(0)),
    vec3(T(0), T(0), izz),
  ])

func boxInertia*[T: SomeFloat](mass: T; halfExtents: Vec3[T]): Vec3[T] {.inline, gcsafe.} =
  ## Principal moments of inertia for a solid axis-aligned box with given half-extents:
  ## `Ixx = (m/3) * (hy^2 + hz^2)`, etc.
  let k = mass / T(3)
  let hx2 = halfExtents.x * halfExtents.x
  let hy2 = halfExtents.y * halfExtents.y
  let hz2 = halfExtents.z * halfExtents.z
  vec3(k * (hy2 + hz2), k * (hx2 + hz2), k * (hx2 + hy2))

func sphereInertia*[T: SomeFloat](mass, radius: T): T {.inline, gcsafe.} =
  ## Moment of inertia of a solid sphere about any diameter: `(2/5) * m * r^2`.
  (T(2) / T(5)) * mass * radius * radius

func capsuleInertia*[T: SomeFloat](mass, halfHeight, radius: T): Vec3[T] {.inline, gcsafe.} =
  ## Exact solid Y-axis capsule (cylinder of length 2*halfHeight + two hemispheres of radius r),
  ## volume-weighted: `V_c = pi*r^2*h`, `V_s = (4/3)*pi*r^3`, `m_c = m*V_c/(V_c+V_s)`, `m_s = m - m_c`.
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

func symEigen3x3*[T: SomeFloat](a: Mat3[T]; maxSweeps: int = 16): SymEigen3[T] {.gcsafe.} =
  ## Golub & Van Loan §8.5.2 cyclic Jacobi eigensolver for a 3x3 symmetric matrix.
  ## Symmetrizes the input `(A + A^T) / 2`, sorts eigenvalues descending, and always
  ## returns a proper right-handed orthogonal eigenvector matrix (`det(V) = +1`).
  var d00 = a.cols[0].x
  var d11 = a.cols[1].y
  var d22 = a.cols[2].z
  var d01 = T(0.5) * (a.cols[1].x + a.cols[0].y)
  var d02 = T(0.5) * (a.cols[2].x + a.cols[0].z)
  var d12 = T(0.5) * (a.cols[2].y + a.cols[1].z)

  # Columns of V (initially identity)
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
      let newApp = app - t * apq
      let newAqq = aqq + t * apq
      app = newApp
      aqq = newAqq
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

  # Sort eigenvalues descending (e0 >= e1 >= e2) keeping columns paired
  var e0 = d00
  var e1 = d11
  var e2 = d22
  if e0 < e1:
    swap(e0, e1)
    swap(v0, v1)
  if e0 < e2:
    swap(e0, e2)
    swap(v0, v2)
  if e1 < e2:
    swap(e1, e2)
    swap(v1, v2)

  # Re-orthonormalize & enforce right-handedness (det = +1)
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

func polyhedralMassProperties*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  tris: openArray[array[3, int32]];
  density: T = T(1);
): MassProperties[T] {.gcsafe.} =
  ## Kallay (2006) exact signed-tetrahedron mass, COM, and inertia tensor about COM
  ## for a closed, outward-oriented triangle mesh, plus principal-axis diagonalization.
  if verts.len == 0 or tris.len == 0 or density <= T(0):
    return MassProperties[T](
      mass: T(0),
      com: zeroVec3[T](),
      inertiaAtCom: zeroMat3[T](),
      principalInertia: zeroVec3[T](),
      principalRot: identityQuat[T](),
    )

  # Shift origin to vertex mean for numerical precision far from world origin
  var refPt = zeroVec3[T]()
  for i in 0 ..< verts.len:
    refPt = refPt + verts[i]
  refPt = refPt * (T(1) / T(verts.len))

  var vol6Sum = T(0)
  var comSum = zeroVec3[T]()
  var mxx = T(0)
  var myy = T(0)
  var mzz = T(0)
  var mxy = T(0)
  var mxz = T(0)
  var myz = T(0)

  for ti in 0 ..< tris.len:
    let tri = tris[ti]
    let a = verts[int(tri[0])] - refPt
    let b = verts[int(tri[1])] - refPt
    let c = verts[int(tri[2])] - refPt
    let v6 = dot(a, cross(b, c))
    vol6Sum += v6
    comSum = comSum + (a + b + c) * v6

    mxx += v6 * (a.x * a.x + b.x * b.x + c.x * c.x + a.x * b.x + b.x * c.x + c.x * a.x)
    myy += v6 * (a.y * a.y + b.y * b.y + c.y * c.y + a.y * b.y + b.y * c.y + c.y * a.y)
    mzz += v6 * (a.z * a.z + b.z * b.z + c.z * c.z + a.z * b.z + b.z * c.z + c.z * a.z)

    mxy += v6 * (
      T(2) * (a.x * a.y + b.x * b.y + c.x * c.y) +
      a.x * b.y + b.x * a.y +
      b.x * c.y + c.x * b.y +
      c.x * a.y + a.x * c.y
    )
    mxz += v6 * (
      T(2) * (a.x * a.z + b.x * b.z + c.x * c.z) +
      a.x * b.z + b.x * a.z +
      b.x * c.z + c.x * b.z +
      c.x * a.z + a.x * c.z
    )
    myz += v6 * (
      T(2) * (a.y * a.z + b.y * b.z + c.y * c.z) +
      a.y * b.z + b.y * a.z +
      b.y * c.z + c.y * b.z +
      c.y * a.z + a.y * c.z
    )

  if abs(vol6Sum) <= eps[T]() * eps[T]():
    return MassProperties[T](
      mass: T(0),
      com: refPt,
      inertiaAtCom: zeroMat3[T](),
      principalInertia: zeroVec3[T](),
      principalRot: identityQuat[T](),
    )

  # Handle inverted winding gracefully by taking positive volume
  let signFlip = if vol6Sum < T(0): T(-1) else: T(1)
  let vol = (vol6Sum * signFlip) / T(6)
  let comRel = comSum * (T(1) / (T(4) * vol6Sum))
  let com = refPt + comRel
  let mass = density * vol

  # Second moments about COM: M_com = density * (M_ref - vol * comRel * comRel^T)
  let cxx = density * ((mxx * signFlip) / T(60) - vol * comRel.x * comRel.x)
  let cyy = density * ((myy * signFlip) / T(60) - vol * comRel.y * comRel.y)
  let czz = density * ((mzz * signFlip) / T(60) - vol * comRel.z * comRel.z)
  let cxy = density * ((mxy * signFlip) / T(120) - vol * comRel.x * comRel.y)
  let cxz = density * ((mxz * signFlip) / T(120) - vol * comRel.x * comRel.z)
  let cyz = density * ((myz * signFlip) / T(120) - vol * comRel.y * comRel.z)

  let ixx = max(T(0), cyy + czz)
  let iyy = max(T(0), cxx + czz)
  let izz = max(T(0), cxx + cyy)
  let ixy = -cxy
  let ixz = -cxz
  let iyz = -cyz

  let iMat = Mat3[T](cols: [
    vec3(ixx, ixy, ixz),
    vec3(ixy, iyy, iyz),
    vec3(ixz, iyz, izz),
  ])
  let eig = symEigen3x3(iMat)
  let pIn = vec3(
    max(T(0), eig.eigenvalues.x),
    max(T(0), eig.eigenvalues.y),
    max(T(0), eig.eigenvalues.z),
  )
  MassProperties[T](
    mass: mass,
    com: com,
    inertiaAtCom: iMat,
    principalInertia: pIn,
    principalRot: toQuat(eig.eigenvectors),
  )

func combineMassProperties*[T: SomeFloat](
  parts: openArray[tuple[props: MassProperties[T], localXf: Transform[T]]];
): MassProperties[T] {.gcsafe.} =
  ## Parallel-axis (Steiner) composition of N parts into total mass, COM,
  ## authoring-frame `inertiaAtCom`, and diagonalized `(principalInertia, principalRot)`.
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
      mass: T(0),
      com: zeroVec3[T](),
      inertiaAtCom: zeroMat3[T](),
      principalInertia: zeroVec3[T](),
      principalRot: identityQuat[T](),
    )

  let com = weightedCom * (T(1) / totalMass)
  var i00 = T(0)
  var i11 = T(0)
  var i22 = T(0)
  var i01 = T(0)
  var i02 = T(0)
  var i12 = T(0)

  for i in 0 ..< parts.len:
    let m = parts[i].props.mass
    if m <= T(0):
      continue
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
  let pIn = vec3(
    max(T(0), eig.eigenvalues.x),
    max(T(0), eig.eigenvalues.y),
    max(T(0), eig.eigenvalues.z),
  )
  MassProperties[T](
    mass: totalMass,
    com: com,
    inertiaAtCom: iMat,
    principalInertia: pIn,
    principalRot: toQuat(eig.eigenvectors),
  )
