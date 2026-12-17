## Axis-aligned bounding boxes (AABB) in 3D parameterized over `T: SomeFloat`.

import ./vec3
import ./quat
import ./transform

type
  Aabb*[T: SomeFloat] = object
    min*, max*: Vec3[T]

func aabb*[T: SomeFloat](mn, mx: Vec3[T]): Aabb[T] {.inline.} =
  Aabb[T](min: mn, max: mx)

func aabbFromPoints*[T: SomeFloat](pts: openArray[Vec3[T]]): Aabb[T] {.inline.} =
  if pts.len == 0:
    return Aabb[T](min: zeroVec3[T](), max: zeroVec3[T]())
  var mn = pts[0]
  var mx = pts[0]
  for i in 1 ..< pts.len:
    let p = pts[i]
    if p.x < mn.x: mn.x = p.x
    if p.y < mn.y: mn.y = p.y
    if p.z < mn.z: mn.z = p.z
    if p.x > mx.x: mx.x = p.x
    if p.y > mx.y: mx.y = p.y
    if p.z > mx.z: mx.z = p.z
  Aabb[T](min: mn, max: mx)

func merge*[T: SomeFloat](a, b: Aabb[T]): Aabb[T] {.inline.} =
  Aabb[T](
    min: vec3(min(a.min.x, b.min.x), min(a.min.y, b.min.y), min(a.min.z, b.min.z)),
    max: vec3(max(a.max.x, b.max.x), max(a.max.y, b.max.y), max(a.max.z, b.max.z)),
  )

func expand*[T: SomeFloat](a: Aabb[T]; margin: T): Aabb[T] {.inline.} =
  let m = vec3(margin, margin, margin)
  Aabb[T](min: a.min - m, max: a.max + m)

func overlaps*[T: SomeFloat](a, b: Aabb[T]): bool {.inline.} =
  ## Closed-interval overlap test (touching faces count as overlapping).
  a.min.x <= b.max.x and a.max.x >= b.min.x and
  a.min.y <= b.max.y and a.max.y >= b.min.y and
  a.min.z <= b.max.z and a.max.z >= b.min.z

func contains*[T: SomeFloat](a: Aabb[T]; p: Vec3[T]): bool {.inline.} =
  p.x >= a.min.x and p.x <= a.max.x and
  p.y >= a.min.y and p.y <= a.max.y and
  p.z >= a.min.z and p.z <= a.max.z

func contains*[T: SomeFloat](a, b: Aabb[T]): bool {.inline.} =
  b.min.x >= a.min.x and b.max.x <= a.max.x and
  b.min.y >= a.min.y and b.max.y <= a.max.y and
  b.min.z >= a.min.z and b.max.z <= a.max.z

func center*[T: SomeFloat](a: Aabb[T]): Vec3[T] {.inline.} =
  (a.min + a.max) * T(0.5)

func extent*[T: SomeFloat](a: Aabb[T]): Vec3[T] {.inline.} =
  ## Half-extents along each axis.
  (a.max - a.min) * T(0.5)

func surfaceArea*[T: SomeFloat](a: Aabb[T]): T {.inline.} =
  let d = a.max - a.min
  T(2) * (d.x * d.y + d.y * d.z + d.z * d.x)

func transformed*[T: SomeFloat](a: Aabb[T]; t: Transform[T]): Aabb[T] {.inline.} =
  ## Exact tight AABB of `a` after rigid transform `t`, using the
  ## absolute-rotation method: `c' = R c + t`, `e' = |R| e`.
  let r = toMat3(t.rotation)
  let c = center(a)
  let e = extent(a)
  let cWorld = r * c + t.translation
  let ex = abs(r.cols[0].x) * e.x + abs(r.cols[1].x) * e.y + abs(r.cols[2].x) * e.z
  let ey = abs(r.cols[0].y) * e.x + abs(r.cols[1].y) * e.y + abs(r.cols[2].y) * e.z
  let ez = abs(r.cols[0].z) * e.x + abs(r.cols[1].z) * e.y + abs(r.cols[2].z) * e.z
  let eWorld = vec3(ex, ey, ez)
  Aabb[T](min: cWorld - eWorld, max: cWorld + eWorld)
