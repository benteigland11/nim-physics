## Generic 3x3 matrix math (column-vector convention) parameterized over `T: SomeFloat`.
##
## `Mat3[T]` stores three columns `cols: array[3, Vec3[T]]` so `cols[0]` is
## the image of the x-axis and `m * v` is `c0 * v.x + c1 * v.y + c2 * v.z`.

import std/math
import ./scalar
import ./vec3

type
  Mat3*[T: SomeFloat] = object
    cols*: array[3, Vec3[T]]

func mat3FromColumns*[T: SomeFloat](c0, c1, c2: Vec3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [c0, c1, c2])

func zeroMat3*[T: SomeFloat](): Mat3[T] {.inline.} =
  let z = zeroVec3[T]()
  Mat3[T](cols: [z, z, z])

func identity3*[T: SomeFloat](): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    vec3(T(1), T(0), T(0)),
    vec3(T(0), T(1), T(0)),
    vec3(T(0), T(0), T(1)),
  ])

func col*[T: SomeFloat](m: Mat3[T]; j: int): Vec3[T] {.inline.} =
  m.cols[j]

func `*`*[T: SomeFloat](m: Mat3[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  m.cols[0] * v.x + m.cols[1] * v.y + m.cols[2] * v.z

func `*`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    a * b.cols[0],
    a * b.cols[1],
    a * b.cols[2],
  ])

func transpose*[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    vec3(m.cols[0].x, m.cols[1].x, m.cols[2].x),
    vec3(m.cols[0].y, m.cols[1].y, m.cols[2].y),
    vec3(m.cols[0].z, m.cols[1].z, m.cols[2].z),
  ])

func determinant*[T: SomeFloat](m: Mat3[T]): T {.inline.} =
  dot(m.cols[0], cross(m.cols[1], m.cols[2]))

func inverse*[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  ## General 3x3 matrix inverse via adjugate / determinant.
  ## Returns the zero matrix if `|det| <= epsilon(T)^2` (singular).
  let c0 = cross(m.cols[1], m.cols[2])
  let c1 = cross(m.cols[2], m.cols[0])
  let c2 = cross(m.cols[0], m.cols[1])
  let det = dot(m.cols[0], c0)
  let tol = eps[T]() * eps[T]()
  if abs(det) <= tol or not isFinite(det):
    return zeroMat3[T]()
  let invDet = T(1) / det
  transpose(mat3FromColumns(c0 * invDet, c1 * invDet, c2 * invDet))

func trace*[T: SomeFloat](m: Mat3[T]): T {.inline.} =
  m.cols[0].x + m.cols[1].y + m.cols[2].z

func rotationX*[T: SomeFloat](angle: T): Mat3[T] {.inline.} =
  ## Right-handed rotation about the X axis (positive = CCW).
  let c = cos(angle)
  let s = sin(angle)
  Mat3[T](cols: [
    vec3(T(1), T(0), T(0)),
    vec3(T(0), c, s),
    vec3(T(0), -s, c),
  ])

func rotationY*[T: SomeFloat](angle: T): Mat3[T] {.inline.} =
  ## Right-handed rotation about the Y axis (positive = CCW).
  let c = cos(angle)
  let s = sin(angle)
  Mat3[T](cols: [
    vec3(c, T(0), -s),
    vec3(T(0), T(1), T(0)),
    vec3(s, T(0), c),
  ])

func rotationZ*[T: SomeFloat](angle: T): Mat3[T] {.inline.} =
  ## Right-handed rotation about the Z axis (positive = CCW).
  let c = cos(angle)
  let s = sin(angle)
  Mat3[T](cols: [
    vec3(c, s, T(0)),
    vec3(-s, c, T(0)),
    vec3(T(0), T(0), T(1)),
  ])

func orthonormalize*[T: SomeFloat](m: Mat3[T]): Mat3[T] {.inline.} =
  ## Repairs numerical drift from SO(3) via Gram-Schmidt on columns 0 and 1,
  ## then sets column 2 = c0 x c1 so det = +1.
  let c0 = normalizeSafe(m.cols[0])
  let c1Raw = m.cols[1] - c0 * dot(c0, m.cols[1])
  let c1 = normalizeSafe(c1Raw)
  let c2 = normalizeSafe(cross(c0, c1))
  Mat3[T](cols: [c0, c1, c2])

func maxAbsDiff*[T: SomeFloat](a, b: Mat3[T]): T {.inline.} =
  max(
    maxAbsDiff(a.cols[0], b.cols[0]),
    max(maxAbsDiff(a.cols[1], b.cols[1]), maxAbsDiff(a.cols[2], b.cols[2])),
  )

func frobeniusNorm*[T: SomeFloat](m: Mat3[T]): T {.inline.} =
  sqrt(lengthSq(m.cols[0]) + lengthSq(m.cols[1]) + lengthSq(m.cols[2]))

func `+`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    a.cols[0] + b.cols[0],
    a.cols[1] + b.cols[1],
    a.cols[2] + b.cols[2],
  ])

func `-`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    a.cols[0] - b.cols[0],
    a.cols[1] - b.cols[1],
    a.cols[2] - b.cols[2],
  ])

func `*`*[T: SomeFloat](m: Mat3[T]; s: T): Mat3[T] {.inline.} =
  Mat3[T](cols: [
    m.cols[0] * s,
    m.cols[1] * s,
    m.cols[2] * s,
  ])

func skew*[T: SomeFloat](v: Vec3[T]): Mat3[T] {.inline.} =
  ## Skew-symmetric cross-product matrix [v]_x such that skew(v) * u == cross(v, u).
  Mat3[T](cols: [
    vec3(T(0), v.z, -v.y),
    vec3(-v.z, T(0), v.x),
    vec3(v.y, -v.x, T(0)),
  ])

func outer*[T: SomeFloat](a, b: Vec3[T]): Mat3[T] {.inline.} =
  ## Outer product a * b^T (column j is a * b[j]).
  Mat3[T](cols: [
    a * b.x,
    a * b.y,
    a * b.z,
  ])
