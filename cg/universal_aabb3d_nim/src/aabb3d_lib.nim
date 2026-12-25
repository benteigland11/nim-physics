## Generic 3D axis-aligned bounding box (AABB) library parameterized over `T: SomeFloat`.
##
## Provides tight bounds from point sets, merge, margin expansion, closed-interval
## overlap and containment queries, surface area (for BVH SAH heuristics), and
## exact transformed AABBs via the absolute-rotation method.

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Mat3*[T: SomeFloat] = object
    cols*: array[3, Vec3[T]]

  Aabb*[T: SomeFloat] = object
    min*, max*: Vec3[T]

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func aabb*[T: SomeFloat](mn, mx: Vec3[T]): Aabb[T] {.inline.} =
  Aabb[T](min: mn, max: mx)

func aabbFromPoints*[V](pts: openArray[V]): Aabb[typeof(default(V).x)] {.inline.} =
  type T = typeof(default(V).x)
  if pts.len == 0:
    let z = Vec3[T](x: T(0), y: T(0), z: T(0))
    return Aabb[T](min: z, max: z)
  let p0 = pts[0]
  var mn = Vec3[T](x: T(p0.x), y: T(p0.y), z: T(p0.z))
  var mx = mn
  for i in 1 ..< pts.len:
    let p = pts[i]
    let px = T(p.x)
    let py = T(p.y)
    let pz = T(p.z)
    if px < mn.x: mn.x = px
    if py < mn.y: mn.y = py
    if pz < mn.z: mn.z = pz
    if px > mx.x: mx.x = px
    if py > mx.y: mx.y = py
    if pz > mx.z: mx.z = pz
  Aabb[T](min: mn, max: mx)


func merge*[T: SomeFloat](a, b: Aabb[T]): Aabb[T] {.inline.} =
  Aabb[T](
    min: Vec3[T](x: min(a.min.x, b.min.x), y: min(a.min.y, b.min.y), z: min(a.min.z, b.min.z)),
    max: Vec3[T](x: max(a.max.x, b.max.x), y: max(a.max.y, b.max.y), z: max(a.max.z, b.max.z)),
  )

func expand*[T: SomeFloat](a: Aabb[T]; margin: T): Aabb[T] {.inline.} =
  Aabb[T](
    min: Vec3[T](x: a.min.x - margin, y: a.min.y - margin, z: a.min.z - margin),
    max: Vec3[T](x: a.max.x + margin, y: a.max.y + margin, z: a.max.z + margin),
  )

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
  Vec3[T](
    x: (a.min.x + a.max.x) * T(0.5),
    y: (a.min.y + a.max.y) * T(0.5),
    z: (a.min.z + a.max.z) * T(0.5),
  )

func extent*[T: SomeFloat](a: Aabb[T]): Vec3[T] {.inline.} =
  Vec3[T](
    x: (a.max.x - a.min.x) * T(0.5),
    y: (a.max.y - a.min.y) * T(0.5),
    z: (a.max.z - a.min.z) * T(0.5),
  )

func surfaceArea*[T: SomeFloat](a: Aabb[T]): T {.inline.} =
  let dx = a.max.x - a.min.x
  let dy = a.max.y - a.min.y
  let dz = a.max.z - a.min.z
  T(2) * (dx * dy + dy * dz + dz * dx)

func transformed*[T: SomeFloat](a: Aabb[T]; rot: Mat3[T]; translation: Vec3[T]): Aabb[T] {.inline.} =
  ## Tight transformed AABB using the absolute-rotation method:
  ## `c' = R c + t`, `e' = |R| e`.
  let c = center(a)
  let e = extent(a)
  let cx = rot.cols[0].x * c.x + rot.cols[1].x * c.y + rot.cols[2].x * c.z + translation.x
  let cy = rot.cols[0].y * c.x + rot.cols[1].y * c.y + rot.cols[2].y * c.z + translation.y
  let cz = rot.cols[0].z * c.x + rot.cols[1].z * c.y + rot.cols[2].z * c.z + translation.z
  let ex = abs(rot.cols[0].x) * e.x + abs(rot.cols[1].x) * e.y + abs(rot.cols[2].x) * e.z
  let ey = abs(rot.cols[0].y) * e.x + abs(rot.cols[1].y) * e.y + abs(rot.cols[2].y) * e.z
  let ez = abs(rot.cols[0].z) * e.x + abs(rot.cols[1].z) * e.y + abs(rot.cols[2].z) * e.z
  Aabb[T](
    min: Vec3[T](x: cx - ex, y: cy - ey, z: cz - ez),
    max: Vec3[T](x: cx + ex, y: cy + ey, z: cz + ez),
  )
