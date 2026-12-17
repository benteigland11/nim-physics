## Generic 3D vector math parameterized over `T: SomeFloat`.

import std/math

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

func normalize*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  let len = length(v)
  if len == T(0):
    return zeroVec3[T]()
  v / len

func approxEq*[T: SomeFloat](a, b: Vec3[T]; eps: T): bool {.inline.} =
  abs(a.x - b.x) <= eps and abs(a.y - b.y) <= eps and abs(a.z - b.z) <= eps
