## Convex collision shapes, support functions, and tight world-space AABBs
## parameterized over `T: SomeFloat`.

import std/math
import ../math/[vec3, quat, transform, aabb]

type
  ShapeKind* = enum
    skSphere
    skBox
    skCapsule
    skConvexHull

  ConvexShape*[T: SomeFloat] = object
    convexRadius*: T
    case kind*: ShapeKind
    of skSphere:
      radius*: T
    of skBox:
      halfExtents*: Vec3[T]
    of skCapsule:
      halfHeight*: T
      capsuleRadius*: T
    of skConvexHull:
      vertices*: seq[Vec3[T]]

func sphereShape*[T: SomeFloat](radius: T): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skSphere, radius: radius, convexRadius: radius)

func boxShape*[T: SomeFloat](halfExtents: Vec3[T]; convexRadius: T = T(0)): ConvexShape[T] {.inline.} =
  let maxR = min(halfExtents.x, min(halfExtents.y, halfExtents.z))
  let r = clamp(convexRadius, T(0), max(T(0), maxR))
  ConvexShape[T](kind: skBox, halfExtents: halfExtents, convexRadius: r)

func capsuleShape*[T: SomeFloat](halfHeight, radius: T): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skCapsule, halfHeight: halfHeight, capsuleRadius: radius, convexRadius: radius)

func convexHullShape*[T: SomeFloat](vertices: openArray[Vec3[T]]; convexRadius: T = T(0)): ConvexShape[T] =
  ConvexShape[T](kind: skConvexHull, vertices: @vertices, convexRadius: max(T(0), convexRadius))

func supportLocal*[T: SomeFloat](shape: ConvexShape[T]; dir: Vec3[T]): Vec3[T] =
  ## Furthest point on the outer shape surface in local direction `dir`.
  case shape.kind
  of skSphere:
    let (n, ok) = tryNormalize(dir)
    if ok: n * shape.radius else: vec3(shape.radius, T(0), T(0))
  of skBox:
    vec3(
      if dir.x >= T(0): shape.halfExtents.x else: -shape.halfExtents.x,
      if dir.y >= T(0): shape.halfExtents.y else: -shape.halfExtents.y,
      if dir.z >= T(0): shape.halfExtents.z else: -shape.halfExtents.z,
    )
  of skCapsule:
    let endY = if dir.y >= T(0): shape.halfHeight else: -shape.halfHeight
    let (n, ok) = tryNormalize(dir)
    let spherePart = if ok: n * shape.capsuleRadius else: vec3(T(0), shape.capsuleRadius, T(0))
    vec3(spherePart.x, endY + spherePart.y, spherePart.z)
  of skConvexHull:
    if shape.vertices.len == 0:
      return zeroVec3[T]()
    var best = shape.vertices[0]
    var bestDot = dot(best, dir)
    for i in 1 ..< shape.vertices.len:
      let d = dot(shape.vertices[i], dir)
      if d > bestDot:
        bestDot = d
        best = shape.vertices[i]
    if shape.convexRadius > T(0):
      let (n, ok) = tryNormalize(dir)
      if ok:
        best = best + n * shape.convexRadius
    best

func supportCoreLocal*[T: SomeFloat](shape: ConvexShape[T]; dir: Vec3[T]): Vec3[T] =
  ## Furthest point on the shrunk inner core shape (before expanding by `convexRadius`).
  ## Used by the Jolt two-stage convex-margin GJK fast-path.
  case shape.kind
  of skSphere:
    zeroVec3[T]()
  of skBox:
    let r = shape.convexRadius
    let hx = max(T(0), shape.halfExtents.x - r)
    let hy = max(T(0), shape.halfExtents.y - r)
    let hz = max(T(0), shape.halfExtents.z - r)
    vec3(
      if dir.x >= T(0): hx else: -hx,
      if dir.y >= T(0): hy else: -hy,
      if dir.z >= T(0): hz else: -hz,
    )
  of skCapsule:
    vec3(T(0), if dir.y >= T(0): shape.halfHeight else: -shape.halfHeight, T(0))
  of skConvexHull:
    if shape.vertices.len == 0:
      return zeroVec3[T]()
    var best = shape.vertices[0]
    var bestDot = dot(best, dir)
    for i in 1 ..< shape.vertices.len:
      let d = dot(shape.vertices[i], dir)
      if d > bestDot:
        bestDot = d
        best = shape.vertices[i]
    best

func supportWorld*[T: SomeFloat](
  shape: ConvexShape[T];
  xf: Transform[T];
  dir: Vec3[T];
  origin: Vec3[T] = zeroVec3[T]();
): Vec3[T] {.inline.} =
  ## Furthest point on the outer shape in world direction `dir`, shifted by `-origin`
  ## before translation addition to preserve float32 precision far from the world origin.
  let localDir = rotate(inverse(xf.rotation), dir)
  let localPt = supportLocal(shape, localDir)
  rotate(xf.rotation, localPt) + (xf.translation - origin)

func supportCoreWorld*[T: SomeFloat](
  shape: ConvexShape[T];
  xf: Transform[T];
  dir: Vec3[T];
  origin: Vec3[T] = zeroVec3[T]();
): Vec3[T] {.inline.} =
  ## Furthest point on the shrunk core shape in world direction `dir`, shifted by `-origin`.
  let localDir = rotate(inverse(xf.rotation), dir)
  let localPt = supportCoreLocal(shape, localDir)
  rotate(xf.rotation, localPt) + (xf.translation - origin)

func computeAabb*[T: SomeFloat](shape: ConvexShape[T]; xf: Transform[T]): Aabb[T] =
  ## Exact tight world-space AABB for `shape` under rigid transform `xf`.
  case shape.kind
  of skSphere:
    let r = vec3(shape.radius, shape.radius, shape.radius)
    aabb(xf.translation - r, xf.translation + r)
  of skBox:
    transformed(aabb(-shape.halfExtents, shape.halfExtents), xf)
  of skCapsule:
    let axis = rotate(xf.rotation, vec3(T(0), shape.halfHeight, T(0)))
    let p0 = xf.translation - axis
    let p1 = xf.translation + axis
    let r = vec3(shape.capsuleRadius, shape.capsuleRadius, shape.capsuleRadius)
    aabb(
      vec3(min(p0.x, p1.x), min(p0.y, p1.y), min(p0.z, p1.z)) - r,
      vec3(max(p0.x, p1.x), max(p0.y, p1.y), max(p0.z, p1.z)) + r,
    )
  of skConvexHull:
    if shape.vertices.len == 0:
      return aabb(xf.translation, xf.translation)
    var mn = transformPoint(xf, shape.vertices[0])
    var mx = mn
    for i in 1 ..< shape.vertices.len:
      let p = transformPoint(xf, shape.vertices[i])
      if p.x < mn.x: mn.x = p.x
      if p.y < mn.y: mn.y = p.y
      if p.z < mn.z: mn.z = p.z
      if p.x > mx.x: mx.x = p.x
      if p.y > mx.y: mx.y = p.y
      if p.z > mx.z: mx.z = p.z
    if shape.convexRadius > T(0):
      expand(aabb(mn, mx), shape.convexRadius)
    else:
      aabb(mn, mx)
