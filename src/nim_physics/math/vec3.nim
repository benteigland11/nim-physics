## Generic 3D vector math parameterized over `T: SomeFloat`.

import std/math
import ./scalar

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  Vec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: -v.x, y: -v.y, z: -v.z)

func `*`*[T: SomeFloat](v: Vec3[T]; s: T): Vec3[T] {.inline.} =
  Vec3[T](x: v.x * s, y: v.y * s, z: v.z * s)

func `*`*[T: SomeFloat](s: T; v: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: s * v.x, y: s * v.y, z: s * v.z)

func `/`*[T: SomeFloat](v: Vec3[T]; s: T): Vec3[T] {.inline.} =
  let inv = T(1) / s
  Vec3[T](x: v.x * inv, y: v.y * inv, z: v.z * inv)

func dot*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func lengthSq*[T: SomeFloat](v: Vec3[T]): T {.inline.} =
  dot(v, v)

func length*[T: SomeFloat](v: Vec3[T]): T {.inline.} =
  sqrt(lengthSq(v))

func isFinite*[T: SomeFloat](v: Vec3[T]): bool {.inline.} =
  scalar.isFinite(v.x) and scalar.isFinite(v.y) and scalar.isFinite(v.z)

func tryNormalize*[T: SomeFloat](v: Vec3[T]; fallback: Vec3[T] = zeroVec3[T]()): tuple[v: Vec3[T], ok: bool] {.inline.} =
  ## Scaled normalization that avoids overflow/underflow at extreme magnitudes.
  ## Returns `(fallback, false)` when `v` is zero or non-finite.
  if not isFinite(v):
    return (fallback, false)
  let maxAbs = max(abs(v.x), max(abs(v.y), abs(v.z)))
  if maxAbs == T(0):
    return (fallback, false)
  let invMax = T(1) / maxAbs
  let sx = v.x * invMax
  let sy = v.y * invMax
  let sz = v.z * invMax
  let invLen = T(1) / sqrt(sx * sx + sy * sy + sz * sz)
  (Vec3[T](x: sx * invLen, y: sy * invLen, z: sz * invLen), true)

func normalizeSafe*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  ## Scaled normalization; returns zero vector for zero or non-finite input.
  tryNormalize(v).v

func normalize*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  ## Normalizes `v` using overflow/underflow-safe scaling; returns zero for zero input.
  normalizeSafe(v)

func maxAbsDiff*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  max(abs(a.x - b.x), max(abs(a.y - b.y), abs(a.z - b.z)))

func approxEq*[T: SomeFloat](a, b: Vec3[T]; eps: T): bool {.inline.} =
  abs(a.x - b.x) <= eps and abs(a.y - b.y) <= eps and abs(a.z - b.z) <= eps

func approxEqRel*[T: SomeFloat](a, b: Vec3[T]; relEps: T; absEps: T = T(0)): bool {.inline.} =
  let scale = max(T(1), max(length(a), length(b)))
  maxAbsDiff(a, b) <= max(absEps, relEps * scale)
