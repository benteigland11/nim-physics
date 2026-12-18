## Convex collision shapes, support functions, tight world-space AABBs,
## and exact primitive mass properties parameterized over `T: SomeFloat`.

import std/math
import ../math/[vec3, mat3, quat, transform, aabb, inertia]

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
      hullTris*: seq[array[3, int32]]

func sphereShape*[T: SomeFloat](radius: T): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skSphere, radius: radius, convexRadius: radius)

func boxShape*[T: SomeFloat](halfExtents: Vec3[T]; convexRadius: T = T(0)): ConvexShape[T] {.inline.} =
  let maxR = min(halfExtents.x, min(halfExtents.y, halfExtents.z))
  let r = clamp(convexRadius, T(0), max(T(0), maxR))
  ConvexShape[T](kind: skBox, halfExtents: halfExtents, convexRadius: r)

func capsuleShape*[T: SomeFloat](halfHeight, radius: T): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skCapsule, halfHeight: halfHeight, capsuleRadius: radius, convexRadius: radius)

func convexHullShape*[T: SomeFloat](vertices: openArray[Vec3[T]]; convexRadius: T = T(0)): ConvexShape[T] =
  ConvexShape[T](kind: skConvexHull, vertices: @vertices, hullTris: @[], convexRadius: max(T(0), convexRadius))

func convexHullShape*[T: SomeFloat](
  vertices: openArray[Vec3[T]];
  tris: openArray[array[3, int32]];
  convexRadius: T = T(0);
): ConvexShape[T] =
  ConvexShape[T](kind: skConvexHull, vertices: @vertices, hullTris: @tris, convexRadius: max(T(0), convexRadius))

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

func primitiveMassProperties*[T: SomeFloat](
  shape: ConvexShape[T];
  mass: T;
): MassProperties[T] {.gcsafe.} =
  ## Exact mass properties for `skSphere`, `skBox`, `skCapsule` (volume-weighted),
  ## and `skConvexHull` (exact Kallay when `hullTris.len > 0`, else tight AABB inertia).
  if mass <= T(0):
    return MassProperties[T](
      mass: T(0),
      com: zeroVec3[T](),
      inertiaAtCom: zeroMat3[T](),
      principalInertia: zeroVec3[T](),
      principalRot: identityQuat[T](),
    )
  case shape.kind
  of skSphere:
    let iv = sphereInertia(mass, max(shape.radius, T(1e-4)))
    let pIn = vec3(iv, iv, iv)
    MassProperties[T](
      mass: mass,
      com: zeroVec3[T](),
      inertiaAtCom: diagonalInertia(iv, iv, iv),
      principalInertia: pIn,
      principalRot: identityQuat[T](),
    )
  of skBox:
    let he = vec3(
      max(shape.halfExtents.x, T(1e-4)),
      max(shape.halfExtents.y, T(1e-4)),
      max(shape.halfExtents.z, T(1e-4)),
    )
    let pIn = boxInertia(mass, he)
    MassProperties[T](
      mass: mass,
      com: zeroVec3[T](),
      inertiaAtCom: diagonalInertia(pIn.x, pIn.y, pIn.z),
      principalInertia: pIn,
      principalRot: identityQuat[T](),
    )
  of skCapsule:
    let pIn = capsuleInertia(mass, shape.halfHeight, max(shape.capsuleRadius, T(1e-4)))
    MassProperties[T](
      mass: mass,
      com: zeroVec3[T](),
      inertiaAtCom: diagonalInertia(pIn.x, pIn.y, pIn.z),
      principalInertia: pIn,
      principalRot: identityQuat[T](),
    )
  of skConvexHull:
    if shape.vertices.len > 0 and shape.hullTris.len > 0:
      let raw = polyhedralMassProperties(shape.vertices, shape.hullTris, T(1))
      if raw.mass > T(0):
        let scale = mass / raw.mass
        let iScaled = Mat3[T](cols: [
          raw.inertiaAtCom.cols[0] * scale,
          raw.inertiaAtCom.cols[1] * scale,
          raw.inertiaAtCom.cols[2] * scale,
        ])
        return MassProperties[T](
          mass: mass,
          com: raw.com,
          inertiaAtCom: iScaled,
          principalInertia: raw.principalInertia * scale,
          principalRot: raw.principalRot,
        )
    # Fallback: tight AABB inertia about vertex AABB center
    if shape.vertices.len == 0:
      let iv = sphereInertia(mass, T(0.5))
      return MassProperties[T](
        mass: mass,
        com: zeroVec3[T](),
        inertiaAtCom: diagonalInertia(iv, iv, iv),
        principalInertia: vec3(iv, iv, iv),
        principalRot: identityQuat[T](),
      )
    let ab = aabbFromPoints(shape.vertices)
    let c = center(ab)
    let heRaw = extent(ab) + vec3(shape.convexRadius, shape.convexRadius, shape.convexRadius)
    let he = vec3(max(heRaw.x, T(1e-4)), max(heRaw.y, T(1e-4)), max(heRaw.z, T(1e-4)))
    let pIn = boxInertia(mass, he)
    MassProperties[T](
      mass: mass,
      com: c,
      inertiaAtCom: diagonalInertia(pIn.x, pIn.y, pIn.z),
      principalInertia: pIn,
      principalRot: identityQuat[T](),
    )
