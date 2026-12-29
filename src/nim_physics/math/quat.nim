## Generic 3D Hamilton quaternion math stored as `(x, y, z, w)`
## parameterized over `T: SomeFloat`.
##
## Thin zero-duplication wrapper over Cartograph widget
## `cg/universal_quat3d_nim` v1.0.0 (Build Slice 47 Wave 2). `isFinite(q)` stays in `src/`.

import std/math
import ./scalar
import ./vec3
import ./mat3
from cg/universal_quat3d_nim/src/quat3d_lib as cgQuat import nil

type
  Quat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

func toCgQ[T: SomeFloat](q: Quat[T]): cgQuat.Quat[T] {.inline.} =
  cgQuat.Quat[T](x: q.x, y: q.y, z: q.z, w: q.w)

func fromCgQ[T: SomeFloat](q: cgQuat.Quat[T]): Quat[T] {.inline.} =
  Quat[T](x: q.x, y: q.y, z: q.z, w: q.w)

func toCgV[T: SomeFloat](v: Vec3[T]): cgQuat.Vec3[T] {.inline.} =
  cgQuat.Vec3[T](x: v.x, y: v.y, z: v.z)

func fromCgV[T: SomeFloat](v: cgQuat.Vec3[T]): Vec3[T] {.inline.} =
  vec3(v.x, v.y, v.z)

func toCgM[T: SomeFloat](m: Mat3[T]): cgQuat.Mat3[T] {.inline.} =
  cgQuat.Mat3[T](cols: [toCgV(m.cols[0]), toCgV(m.cols[1]), toCgV(m.cols[2])])

func fromCgM[T: SomeFloat](m: cgQuat.Mat3[T]): Mat3[T] {.inline.} =
  Mat3[T](cols: [fromCgV(m.cols[0]), fromCgV(m.cols[1]), fromCgV(m.cols[2])])

func quat*[T: SomeFloat](x, y, z, w: T): Quat[T] {.inline.} =
  Quat[T](x: x, y: y, z: z, w: w)

func identityQuat*[T: SomeFloat](): Quat[T] {.inline.} =
  fromCgQ(cgQuat.identityQuat[T]())

func `-`*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  fromCgQ(cgQuat.`-`(toCgQ(q)))

func `*`*[T: SomeFloat](a, b: Quat[T]): Quat[T] {.inline.} =
  ## Hamilton product. `(a * b)` applies rotation `b` then `a`.
  fromCgQ(cgQuat.`*`(toCgQ(a), toCgQ(b)))

func conj*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  fromCgQ(cgQuat.conj(toCgQ(q)))

func dot*[T: SomeFloat](a, b: Quat[T]): T {.inline.} =
  cgQuat.dot(toCgQ(a), toCgQ(b))

func normSq*[T: SomeFloat](q: Quat[T]): T {.inline.} =
  cgQuat.normSq(toCgQ(q))

func norm*[T: SomeFloat](q: Quat[T]): T {.inline.} =
  cgQuat.norm(toCgQ(q))

func isFinite*[T: SomeFloat](q: Quat[T]): bool {.inline.} =
  scalar.isFinite(q.x) and scalar.isFinite(q.y) and scalar.isFinite(q.z) and scalar.isFinite(q.w)

func normalize*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  ## Scaled normalization avoiding overflow/underflow; returns identity if zero or non-finite.
  fromCgQ(cgQuat.normalize(toCgQ(q)))

func inverse*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  ## Multiplicative inverse `conj(q) / normSq(q)`. Returns identity if zero.
  fromCgQ(cgQuat.inverse(toCgQ(q)))

func rotate*[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  ## Rotates vector `v` by unit quaternion `q` (equivalent to `q * (v,0) * conj(q)`).
  fromCgV(cgQuat.rotate(toCgQ(q), toCgV(v)))

func quatFromAxisAngle*[T: SomeFloat](axis: Vec3[T]; angle: T): Quat[T] {.inline.} =
  fromCgQ(cgQuat.quatFromAxisAngle(toCgV(axis), angle))

func quatFromRotationVector*[T: SomeFloat](r: Vec3[T]): Quat[T] {.inline.} =
  ## Exponential map from rotation vector `r = omega * dt` to unit quaternion.
  ## Uses a 2-term Taylor series for small `|r|^2 < sqrt(epsilon(T))` to avoid
  ## 0/0 cancellation while staying continuous to machine precision.
  fromCgQ(cgQuat.quatFromRotationVector(toCgV(r)))

func integrateWorldOmega*[T: SomeFloat](q: Quat[T]; omegaWorld: Vec3[T]; dt: T; renormalize: bool = true): Quat[T] {.inline.} =
  ## Exact exponential-map orientation step for constant world-frame angular velocity.
  fromCgQ(cgQuat.integrateWorldOmega(toCgQ(q), toCgV(omegaWorld), dt, renormalize))

func toMat3*[T: SomeFloat](q: Quat[T]): Mat3[T] {.inline.} =
  ## Converts unit quaternion `q` to a right-handed 3x3 rotation matrix.
  fromCgM(cgQuat.toMat3(toCgQ(q)))

func toQuat*[T: SomeFloat](m: Mat3[T]): Quat[T] {.inline.} =
  ## Converts a proper rotation matrix to a unit quaternion using Shepperd's (1978)
  ## branch-stable selection to avoid division near zero at 180-degree rotations.
  fromCgQ(cgQuat.toQuat(toCgM(m)))

func nlerp*[T: SomeFloat](a, b: Quat[T]; t: T): Quat[T] {.inline.} =
  ## Shortest-path normalized linear interpolation between unit quaternions.
  fromCgQ(cgQuat.nlerp(toCgQ(a), toCgQ(b), t))

func slerp*[T: SomeFloat](a, b: Quat[T]; t: T): Quat[T] {.inline.} =
  ## Shortest-path spherical linear interpolation between unit quaternions.
  fromCgQ(cgQuat.slerp(toCgQ(a), toCgQ(b), t))
