## Portable 4-wide AoSoA SIMD primitives parameterized over `T: SomeFloat`.
##
## Provides `Float4[T]`, `Mask4[T]`, `Vec3x4[T]`, and `Mat3x4[T]` with
## branchless lane selection (`select4`), safe masked arithmetic, and 3D
## vector/matrix kernels suitable for auto-vectorization and bitwise-identical
## reference evaluation across `float32` and `float64`.

import std/math

type
  Float4*[T: SomeFloat] = object
    lanes*: array[4, T]

  Mask4*[T: SomeFloat] = object
    lanes*: array[4, bool]

  Vec3x4*[T: SomeFloat] = object
    x*, y*, z*: Float4[T]

  Mat3x4*[T: SomeFloat] = object
    c0*, c1*, c2*: Vec3x4[T]

func splat4*[T: SomeFloat](v: T): Float4[T] {.inline.} =
  Float4[T](lanes: [v, v, v, v])

func set4*[T: SomeFloat](v0, v1, v2, v3: T): Float4[T] {.inline.} =
  Float4[T](lanes: [v0, v1, v2, v3])

func pack4*[T: SomeFloat](arr: array[4, T]): Float4[T] {.inline.} =
  Float4[T](lanes: arr)

func unpack4*[T: SomeFloat](v: Float4[T]): array[4, T] {.inline.} =
  v.lanes

func `+`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    a.lanes[0] + b.lanes[0],
    a.lanes[1] + b.lanes[1],
    a.lanes[2] + b.lanes[2],
    a.lanes[3] + b.lanes[3],
  ])

func `-`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    a.lanes[0] - b.lanes[0],
    a.lanes[1] - b.lanes[1],
    a.lanes[2] - b.lanes[2],
    a.lanes[3] - b.lanes[3],
  ])

func `*`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    a.lanes[0] * b.lanes[0],
    a.lanes[1] * b.lanes[1],
    a.lanes[2] * b.lanes[2],
    a.lanes[3] * b.lanes[3],
  ])

func `/`*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    a.lanes[0] / b.lanes[0],
    a.lanes[1] / b.lanes[1],
    a.lanes[2] / b.lanes[2],
    a.lanes[3] / b.lanes[3],
  ])

func neg4*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [-a.lanes[0], -a.lanes[1], -a.lanes[2], -a.lanes[3]])

func `-`*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  neg4(a)

func sqrt4*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    sqrt(a.lanes[0]),
    sqrt(a.lanes[1]),
    sqrt(a.lanes[2]),
    sqrt(a.lanes[3]),
  ])

func abs4*[T: SomeFloat](a: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    abs(a.lanes[0]),
    abs(a.lanes[1]),
    abs(a.lanes[2]),
    abs(a.lanes[3]),
  ])

func min4*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    min(a.lanes[0], b.lanes[0]),
    min(a.lanes[1], b.lanes[1]),
    min(a.lanes[2], b.lanes[2]),
    min(a.lanes[3], b.lanes[3]),
  ])

func max4*[T: SomeFloat](a, b: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    max(a.lanes[0], b.lanes[0]),
    max(a.lanes[1], b.lanes[1]),
    max(a.lanes[2], b.lanes[2]),
    max(a.lanes[3], b.lanes[3]),
  ])

func clamp4*[T: SomeFloat](v, lo, hi: Float4[T]): Float4[T] {.inline.} =
  min4(max4(v, lo), hi)

func cmpGt4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  Mask4[T](lanes: [
    a.lanes[0] > b.lanes[0],
    a.lanes[1] > b.lanes[1],
    a.lanes[2] > b.lanes[2],
    a.lanes[3] > b.lanes[3],
  ])

func cmpGe4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  Mask4[T](lanes: [
    a.lanes[0] >= b.lanes[0],
    a.lanes[1] >= b.lanes[1],
    a.lanes[2] >= b.lanes[2],
    a.lanes[3] >= b.lanes[3],
  ])

func cmpLt4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  Mask4[T](lanes: [
    a.lanes[0] < b.lanes[0],
    a.lanes[1] < b.lanes[1],
    a.lanes[2] < b.lanes[2],
    a.lanes[3] < b.lanes[3],
  ])

func cmpLe4*[T: SomeFloat](a, b: Float4[T]): Mask4[T] {.inline.} =
  Mask4[T](lanes: [
    a.lanes[0] <= b.lanes[0],
    a.lanes[1] <= b.lanes[1],
    a.lanes[2] <= b.lanes[2],
    a.lanes[3] <= b.lanes[3],
  ])

func and4*[T: SomeFloat](a, b: Mask4[T]): Mask4[T] {.inline.} =
  Mask4[T](lanes: [
    a.lanes[0] and b.lanes[0],
    a.lanes[1] and b.lanes[1],
    a.lanes[2] and b.lanes[2],
    a.lanes[3] and b.lanes[3],
  ])

func or4*[T: SomeFloat](a, b: Mask4[T]): Mask4[T] {.inline.} =
  Mask4[T](lanes: [
    a.lanes[0] or b.lanes[0],
    a.lanes[1] or b.lanes[1],
    a.lanes[2] or b.lanes[2],
    a.lanes[3] or b.lanes[3],
  ])

func not4*[T: SomeFloat](a: Mask4[T]): Mask4[T] {.inline.} =
  Mask4[T](lanes: [
    not a.lanes[0],
    not a.lanes[1],
    not a.lanes[2],
    not a.lanes[3],
  ])

func select4*[T: SomeFloat](mask: Mask4[T]; trueVal, falseVal: Float4[T]): Float4[T] {.inline.} =
  Float4[T](lanes: [
    (if mask.lanes[0]: trueVal.lanes[0] else: falseVal.lanes[0]),
    (if mask.lanes[1]: trueVal.lanes[1] else: falseVal.lanes[1]),
    (if mask.lanes[2]: trueVal.lanes[2] else: falseVal.lanes[2]),
    (if mask.lanes[3]: trueVal.lanes[3] else: falseVal.lanes[3]),
  ])

func maskZero4*[T: SomeFloat](mask: Mask4[T]; val: Float4[T]): Float4[T] {.inline.} =
  select4(mask, val, splat4(T(0)))

func vec3x4*[T: SomeFloat](x, y, z: Float4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: x, y: y, z: z)

func zeroVec3x4*[T: SomeFloat](): Vec3x4[T] {.inline.} =
  let z = splat4(T(0))
  Vec3x4[T](x: z, y: z, z: z)

func `+`*[T: SomeFloat](a, b: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](a: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: neg4(a.x), y: neg4(a.y), z: neg4(a.z))

func `*`*[T: SomeFloat](a: Vec3x4[T]; s: Float4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](x: a.x * s, y: a.y * s, z: a.z * s)

func dot4*[T: SomeFloat](a, b: Vec3x4[T]): Float4[T] {.inline.} =
  (a.x * b.x) + (a.y * b.y) + (a.z * b.z)

func lengthSq4*[T: SomeFloat](a: Vec3x4[T]): Float4[T] {.inline.} =
  dot4(a, a)

func cross4*[T: SomeFloat](a, b: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](
    x: a.y * b.z - a.z * b.y,
    y: a.z * b.x - a.x * b.z,
    z: a.x * b.y - a.y * b.x,
  )

func mulMatVec4*[T: SomeFloat](m: Mat3x4[T]; v: Vec3x4[T]): Vec3x4[T] {.inline.} =
  Vec3x4[T](
    x: m.c0.x * v.x + m.c1.x * v.y + m.c2.x * v.z,
    y: m.c0.y * v.x + m.c1.y * v.y + m.c2.y * v.z,
    z: m.c0.z * v.x + m.c1.z * v.y + m.c2.z * v.z,
  )

func mulMatMat4*[T: SomeFloat](a, b: Mat3x4[T]): Mat3x4[T] {.inline.} =
  Mat3x4[T](
    c0: mulMatVec4(a, b.c0),
    c1: mulMatVec4(a, b.c1),
    c2: mulMatVec4(a, b.c2),
  )
