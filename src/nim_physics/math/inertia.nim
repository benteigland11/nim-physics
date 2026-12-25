## Rigid-body inertia tensor utilities, Golub-Van Loan 3x3 cyclic Jacobi eigensolver,
## Kallay (2006) exact polyhedral mass properties, and Steiner parallel-axis composition
## parameterized over `T: SomeFloat`.
##
## Thin zero-duplication wrapper over Cartograph widget
## `cg/universal_inertia3d_nim` v1.1.0 (Build Slice 47 Wave 2).
##
## References:
## - Golub, G. H., & Van Loan, C. F. (2013). *Matrix Computations* (4th ed.), §8.5.2.
## - Kallay, M. (2006). "Computing the Moment of Inertia of a Solid Defined by a Triangle Mesh."
##   *Journal of Graphics Tools*, 11(2), 51–57.

import ./vec3
import ./mat3
import ./quat
import ./transform
from cg/universal_inertia3d_nim/src/inertia3d_lib as cgInertia import nil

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

func toCgV[T: SomeFloat](v: Vec3[T]): cgInertia.Vec3[T] {.inline.} =
  cgInertia.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgInertia.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toCgM[T: SomeFloat](m: Mat3[T]): cgInertia.Mat3[T] {.inline.} =
  cgInertia.Mat3[T](cols: [toCgV(m.cols[0]), toCgV(m.cols[1]), toCgV(m.cols[2])])

func fromCgM[T: SomeFloat](m: cgInertia.Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [fromCgV(m.cols[0]), fromCgV(m.cols[1]), fromCgV(m.cols[2])])

func toCgQ[T: SomeFloat](q: Quat[T]): cgInertia.Quat[T] {.inline.} =
  cgInertia.Quat[T](x: q.x, y: q.y, z: q.z, w: q.w)

func fromCgQ[T: SomeFloat](q: cgInertia.Quat[T]): Quat[T] {.inline.} =
  quat(q.x, q.y, q.z, q.w)

func toCgMp[T: SomeFloat](p: MassProperties[T]): cgInertia.MassProperties[T] {.inline.} =
  cgInertia.MassProperties[T](
    mass: p.mass,
    com: toCgV(p.com),
    inertiaAtCom: toCgM(p.inertiaAtCom),
    principalInertia: toCgV(p.principalInertia),
    principalRot: toCgQ(p.principalRot),
  )

func fromCgMp[T: SomeFloat](p: cgInertia.MassProperties[T]): MassProperties[T] {.inline.} =
  MassProperties[T](
    mass: p.mass,
    com: fromCgV(p.com),
    inertiaAtCom: fromCgM(p.inertiaAtCom),
    principalInertia: fromCgV(p.principalInertia),
    principalRot: fromCgQ(p.principalRot),
  )

func inertiaWorld*[T: SomeFloat](iBody: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline, gcsafe.} =
  ## Transforms a body-frame inertia tensor to world coordinates: `R * I_body * R^T`.
  fromCgM(cgInertia.inertiaWorld(toCgM(iBody), toCgM(r)))

func inertiaWorldInv*[T: SomeFloat](iBodyInv: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline, gcsafe.} =
  ## Transforms a body-frame inverse inertia tensor to world coordinates: `R * I_body^-1 * R^T`.
  fromCgM(cgInertia.inertiaWorldInv(toCgM(iBodyInv), toCgM(r)))

func diagonalInertia*[T: SomeFloat](ixx, iyy, izz: T): Mat3[T] {.inline, gcsafe.} =
  fromCgM(cgInertia.diagonalInertia(ixx, iyy, izz))

func boxInertia*[T: SomeFloat](mass: T; halfExtents: Vec3[T]): Vec3[T] {.inline, gcsafe.} =
  ## Principal moments of inertia for a solid axis-aligned box with given half-extents:
  ## `Ixx = (m/3) * (hy^2 + hz^2)`, etc.
  fromCgV(cgInertia.boxInertia(mass, toCgV(halfExtents)))

func sphereInertia*[T: SomeFloat](mass, radius: T): T {.inline, gcsafe.} =
  ## Moment of inertia of a solid sphere about any diameter: `(2/5) * m * r^2`.
  cgInertia.sphereInertia(mass, radius)

func capsuleInertia*[T: SomeFloat](mass, halfHeight, radius: T): Vec3[T] {.inline, gcsafe.} =
  ## Exact solid Y-axis capsule (cylinder of length 2*halfHeight + two hemispheres of radius r),
  ## volume-weighted: `V_c = pi*r^2*h`, `V_s = (4/3)*pi*r^3`, `m_c = m*V_c/(V_c+V_s)`, `m_s = m - m_c`.
  fromCgV(cgInertia.capsuleInertia(mass, halfHeight, radius))

func symEigen3x3*[T: SomeFloat](a: Mat3[T]; maxSweeps: int = 16): SymEigen3[T] {.gcsafe.} =
  ## Golub & Van Loan §8.5.2 cyclic Jacobi eigensolver for a 3x3 symmetric matrix.
  ## Symmetrizes the input `(A + A^T) / 2`, sorts eigenvalues descending, and always
  ## returns a proper right-handed orthogonal eigenvector matrix (`det(V) = +1`).
  let e = cgInertia.symEigen3x3(toCgM(a), maxSweeps)
  SymEigen3[T](
    eigenvalues: fromCgV(e.eigenvalues),
    eigenvectors: fromCgM(e.eigenvectors),
    sweeps: e.sweeps,
  )

func polyhedralMassProperties*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  tris: openArray[array[3, int32]];
  density: T = T(1);
): MassProperties[T] {.gcsafe.} =
  ## Kallay (2006) exact signed-tetrahedron mass, COM, and inertia tensor about COM
  ## for a closed, outward-oriented triangle mesh, plus principal-axis diagonalization.
  fromCgMp(cgInertia.polyhedralMassProperties(verts, tris, density))

func combineMassProperties*[T: SomeFloat](
  parts: openArray[tuple[props: MassProperties[T], localXf: Transform[T]]];
): MassProperties[T] {.gcsafe.} =
  ## Parallel-axis (Steiner) composition of N parts into total mass, COM,
  ## authoring-frame `inertiaAtCom`, and diagonalized `(principalInertia, principalRot)`.
  var cgParts = newSeq[tuple[props: cgInertia.MassProperties[T], localXf: cgInertia.Transform3D[T]]](parts.len)
  for i in 0 ..< parts.len:
    cgParts[i] = (
      props: toCgMp(parts[i].props),
      localXf: cgInertia.Transform3D[T](
        rotation: toCgQ(parts[i].localXf.rotation),
        translation: toCgV(parts[i].localXf.translation),
      ),
    )
  fromCgMp(cgInertia.combineMassProperties(cgParts))
