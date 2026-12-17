## Rigid-body inertia tensor utilities parameterized over `T: SomeFloat`.

import ./vec3
import ./mat3

func inertiaWorld*[T: SomeFloat](iBody: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline.} =
  ## Transforms a body-frame inertia tensor to world coordinates: `R * I_body * R^T`.
  r * iBody * transpose(r)

func inertiaWorldInv*[T: SomeFloat](iBodyInv: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline.} =
  ## Transforms a body-frame inverse inertia tensor to world coordinates: `R * I_body^-1 * R^T`.
  r * iBodyInv * transpose(r)

func diagonalInertia*[T: SomeFloat](ixx, iyy, izz: T): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    vec3(ixx, T(0), T(0)),
    vec3(T(0), iyy, T(0)),
    vec3(T(0), T(0), izz),
  ])

func boxInertia*[T: SomeFloat](mass: T; halfExtents: Vec3[T]): Vec3[T] {.inline.} =
  ## Principal moments of inertia for a solid axis-aligned box with given half-extents:
  ## `Ixx = (m/3) * (hy^2 + hz^2)`, etc.
  let k = mass / T(3)
  let hx2 = halfExtents.x * halfExtents.x
  let hy2 = halfExtents.y * halfExtents.y
  let hz2 = halfExtents.z * halfExtents.z
  vec3(k * (hy2 + hz2), k * (hx2 + hz2), k * (hx2 + hy2))

func sphereInertia*[T: SomeFloat](mass, radius: T): T {.inline.} =
  ## Moment of inertia of a solid sphere about any diameter: `(2/5) * m * r^2`.
  (T(2) / T(5)) * mass * radius * radius
