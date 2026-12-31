## Self-contained generic 3D Rotational Swept Continuous Collision Detection (Q-APCA).
##
## Supports both `float32` and `float64` via `T: SomeFloat`, with zero heap
## allocations in the GJK and conservative advancement hot paths.

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Quat*[T: SomeFloat] = object
    x*, y*, z*, w*: T

  Transform*[T: SomeFloat] = object
    rotation*: Quat[T]
    translation*: Vec3[T]

  Aabb*[T: SomeFloat] = object
    min*, max*: Vec3[T]

  ShapeKind* = enum
    skSphere
    skBox
    skCapsule
    skConvexHull

  ConvexShape*[T: SomeFloat] = object
    case kind*: ShapeKind
    of skSphere:
      radius*: T
    of skBox:
      halfExtents*: Vec3[T]
    of skCapsule:
      capsuleRadius*: T
      halfHeight*: T
    of skConvexHull:
      vertices*: seq[Vec3[T]]
      convexRadius*: T

  TriShape*[T: SomeFloat] = object
    verts*: array[3, Vec3[T]]
    convexRadius*: T

  GjkSimplexVertex*[T: SomeFloat] = object
    p*: Vec3[T]
    pA*, pB*: Vec3[T]

  GjkResult*[T: SomeFloat] = object
    intersecting*: bool
    distance*: T
    pointA*, pointB*: Vec3[T]
    normal*: Vec3[T] ## Unit normal pointing A -> B when separated
    simplex*: array[4, GjkSimplexVertex[T]]
    simplexCount*: int
    iterations*: int

  RigidMotion*[T: SomeFloat] = object
    pos0*: Vec3[T]
    rot0*: Quat[T]
    disp*: Vec3[T]
    dTheta*: Vec3[T]
    localXf*: Transform[T]

  ToiStatus* = enum
    tsSeparated
    tsHit
    tsOverlapping
    tsMaxIter

  ToiResult*[T: SomeFloat] = object
    status*: ToiStatus
    toi*: T
    normal*: Vec3[T] ## Unit normal pointing A -> B at TOI
    pointA*, pointB*: Vec3[T]
    iterations*: int

func isFiniteVal[T: SomeFloat](x: T): bool {.inline.} =
  classify(x) notin {fcNan, fcInf, fcNegInf}

func eps*[T: SomeFloat](): T {.inline.} =
  when sizeof(T) == 4: T(1.1920928955078125e-7)
  else: T(2.220446049250313e-16)

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  Vec3[T](x: T(0), y: T(0), z: T(0))

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x + b.x, a.y + b.y, a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.x - b.x, a.y - b.y, a.z - b.z)

func `-`*[T: SomeFloat](a: Vec3[T]): Vec3[T] {.inline.} =
  vec3(-a.x, -a.y, -a.z)

func `*`*[T: SomeFloat](a: Vec3[T]; s: T): Vec3[T] {.inline.} =
  vec3(a.x * s, a.y * s, a.z * s)

func dot*[T: SomeFloat](a, b: Vec3[T]): T {.inline.} =
  a.x * b.x + a.y * b.y + a.z * b.z

func cross*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x)

func lengthSq*[T: SomeFloat](a: Vec3[T]): T {.inline.} =
  dot(a, a)

func length*[T: SomeFloat](a: Vec3[T]): T {.inline.} =
  sqrt(lengthSq(a))

func tryNormalize*[T: SomeFloat](a: Vec3[T]): tuple[v: Vec3[T], ok: bool] {.inline.} =
  ## v1.2.0: max-abs scaled normalization (parity with src vec3.tryNormalize).
  if not (isFiniteVal(a.x) and isFiniteVal(a.y) and isFiniteVal(a.z)):
    return (zeroVec3[T](), false)
  let maxAbs = max(abs(a.x), max(abs(a.y), abs(a.z)))
  if maxAbs == T(0):
    return (zeroVec3[T](), false)
  let invMax = T(1) / maxAbs
  let sx = a.x * invMax
  let sy = a.y * invMax
  let sz = a.z * invMax
  let invLen = T(1) / sqrt(sx * sx + sy * sy + sz * sz)
  (vec3(sx * invLen, sy * invLen, sz * invLen), true)

func identityQuat*[T: SomeFloat](): Quat[T] {.inline.} =
  Quat[T](x: T(0), y: T(0), z: T(0), w: T(1))

func conj*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  Quat[T](x: -q.x, y: -q.y, z: -q.z, w: q.w)

func normalize*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  ## v1.2.0: max-abs scaled normalization (parity with universal_quat3d_nim / src quat).
  ## Returns identity if zero or non-finite.
  if not (isFiniteVal(q.x) and isFiniteVal(q.y) and isFiniteVal(q.z) and isFiniteVal(q.w)):
    return identityQuat[T]()
  let maxAbs = max(max(abs(q.x), abs(q.y)), max(abs(q.z), abs(q.w)))
  if maxAbs == T(0):
    return identityQuat[T]()
  let invMax = T(1) / maxAbs
  let sx = q.x * invMax
  let sy = q.y * invMax
  let sz = q.z * invMax
  let sw = q.w * invMax
  let invLen = T(1) / sqrt(sx * sx + sy * sy + sz * sz + sw * sw)
  Quat[T](x: sx * invLen, y: sy * invLen, z: sz * invLen, w: sw * invLen)

func inverse*[T: SomeFloat](q: Quat[T]): Quat[T] {.inline.} =
  ## v1.2.0: multiplicative inverse conj(q) / normSq(q) (parity with quat3d / src quat).
  let nSq = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w
  if nSq == T(0) or not isFiniteVal(nSq):
    return identityQuat[T]()
  let invN = T(1) / nSq
  Quat[T](x: -q.x * invN, y: -q.y * invN, z: -q.z * invN, w: q.w * invN)

func `*`*[T: SomeFloat](a, b: Quat[T]): Quat[T] {.inline.} =
  Quat[T](
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  )

func rotate*[T: SomeFloat](q: Quat[T]; v: Vec3[T]): Vec3[T] {.inline.} =
  let qv = vec3(q.x, q.y, q.z)
  let t = cross(qv, v) * T(2)
  v + t * q.w + cross(qv, t)

func quatFromRotationVector*[T: SomeFloat](rv: Vec3[T]): Quat[T] {.inline.} =
  ## v1.2.0: 2-term Taylor series for |rv|^2 < sqrt(eps(T)) (parity with quat3d / src quat).
  let thetaSq = rv.x * rv.x + rv.y * rv.y + rv.z * rv.z
  let thresh = sqrt(eps[T]())
  if thetaSq < thresh:
    let s = T(0.5) - thetaSq / T(48)
    let c = T(1) - thetaSq / T(8)
    return normalize(Quat[T](x: rv.x * s, y: rv.y * s, z: rv.z * s, w: c))
  let theta = sqrt(thetaSq)
  let half = theta * T(0.5)
  let s = sin(half) / theta
  Quat[T](x: rv.x * s, y: rv.y * s, z: rv.z * s, w: cos(half))

func transform*[T: SomeFloat](rot: Quat[T]; trans: Vec3[T]): Transform[T] {.inline.} =
  Transform[T](rotation: rot, translation: trans)

func identityTransform*[T: SomeFloat](): Transform[T] {.inline.} =
  Transform[T](rotation: identityQuat[T](), translation: zeroVec3[T]())

func `*`*[T: SomeFloat](a, b: Transform[T]): Transform[T] {.inline.} =
  Transform[T](
    rotation: normalize(a.rotation * b.rotation),
    translation: a.translation + rotate(a.rotation, b.translation),
  )

func transformPoint*[T: SomeFloat](xf: Transform[T]; p: Vec3[T]): Vec3[T] {.inline.} =
  rotate(xf.rotation, p) + xf.translation

func aabb*[T: SomeFloat](mn, mx: Vec3[T]): Aabb[T] {.inline.} =
  Aabb[T](min: mn, max: mx)

func merge*[T: SomeFloat](a, b: Aabb[T]): Aabb[T] {.inline.} =
  Aabb[T](
    min: vec3(min(a.min.x, b.min.x), min(a.min.y, b.min.y), min(a.min.z, b.min.z)),
    max: vec3(max(a.max.x, b.max.x), max(a.max.y, b.max.y), max(a.max.z, b.max.z)),
  )

func sphereShape*[T: SomeFloat](radius: T): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skSphere, radius: radius)

func boxShape*[T: SomeFloat](halfExtents: Vec3[T]): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skBox, halfExtents: halfExtents)

func capsuleShape*[T: SomeFloat](radius, halfHeight: T): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skCapsule, capsuleRadius: radius, halfHeight: halfHeight)

func convexHullShape*[T: SomeFloat](verts: seq[Vec3[T]]; convexRadius: T = T(0)): ConvexShape[T] {.inline.} =
  ConvexShape[T](kind: skConvexHull, vertices: verts, convexRadius: convexRadius)

func triShape*[T: SomeFloat](v0, v1, v2: Vec3[T]; convexRadius: T = T(0)): TriShape[T] {.inline.} =
  TriShape[T](verts: [v0, v1, v2], convexRadius: convexRadius)

func supportLocal*[T: SomeFloat](s: ConvexShape[T]; dir: Vec3[T]): Vec3[T] {.inline.} =
  case s.kind
  of skSphere:
    let (n, ok) = tryNormalize(dir)
    if ok: n * s.radius else: vec3(s.radius, T(0), T(0))
  of skBox:
    vec3(
      if dir.x >= T(0): s.halfExtents.x else: -s.halfExtents.x,
      if dir.y >= T(0): s.halfExtents.y else: -s.halfExtents.y,
      if dir.z >= T(0): s.halfExtents.z else: -s.halfExtents.z,
    )
  of skCapsule:
    let (n, ok) = tryNormalize(dir)
    let cap = if ok: n * s.capsuleRadius else: zeroVec3[T]()
    let y = if dir.y >= T(0): s.halfHeight else: -s.halfHeight
    vec3(cap.x, cap.y + y, cap.z)
  of skConvexHull:
    if s.vertices.len == 0: return zeroVec3[T]()
    var best = s.vertices[0]
    var bestD = dot(best, dir)
    for i in 1 ..< s.vertices.len:
      let d = dot(s.vertices[i], dir)
      if d > bestD:
        bestD = d
        best = s.vertices[i]
    if s.convexRadius > T(0):
      let (n, ok) = tryNormalize(dir)
      if ok: best = best + n * s.convexRadius
    best

func supportWorld*[T: SomeFloat](
  s: ConvexShape[T]; xf: Transform[T]; dir: Vec3[T]; origin: Vec3[T] = zeroVec3[T]();
): Vec3[T] {.inline.} =
  let localDir = rotate(inverse(xf.rotation), dir)
  rotate(xf.rotation, supportLocal(s, localDir)) + (xf.translation - origin)

func supportLocal*[T: SomeFloat](tri: TriShape[T]; dir: Vec3[T]): Vec3[T] {.inline.} =
  var best = tri.verts[0]
  var bestD = dot(best, dir)
  let d1 = dot(tri.verts[1], dir)
  if d1 > bestD:
    bestD = d1; best = tri.verts[1]
  let d2 = dot(tri.verts[2], dir)
  if d2 > bestD:
    best = tri.verts[2]
  if tri.convexRadius > T(0):
    let (n, ok) = tryNormalize(dir)
    if ok: best = best + n * tri.convexRadius
  best

func supportWorld*[T: SomeFloat](
  tri: TriShape[T]; xf: Transform[T]; dir: Vec3[T]; origin: Vec3[T] = zeroVec3[T]();
): Vec3[T] {.inline.} =
  let localDir = rotate(inverse(xf.rotation), dir)
  rotate(xf.rotation, supportLocal(tri, localDir)) + (xf.translation - origin)

func computeAabb*[T: SomeFloat](s: ConvexShape[T]; xf: Transform[T]): Aabb[T] {.inline.} =
  let px = supportWorld(s, xf, vec3(T(1), T(0), T(0))).x
  let nx = supportWorld(s, xf, vec3(T(-1), T(0), T(0))).x
  let py = supportWorld(s, xf, vec3(T(0), T(1), T(0))).y
  let ny = supportWorld(s, xf, vec3(T(0), T(-1), T(0))).y
  let pz = supportWorld(s, xf, vec3(T(0), T(0), T(1))).z
  let nz = supportWorld(s, xf, vec3(T(0), T(0), T(-1))).z
  aabb(vec3(nx, ny, nz), vec3(px, py, pz))

func innerRadius*[T: SomeFloat](s: ConvexShape[T]): T {.inline.} =
  case s.kind
  of skSphere: s.radius
  of skBox: min(s.halfExtents.x, min(s.halfExtents.y, s.halfExtents.z))
  of skCapsule: s.capsuleRadius
  of skConvexHull:
    if s.vertices.len == 0: return s.convexRadius
    var bMin = s.vertices[0]
    var bMax = s.vertices[0]
    for i in 1 ..< s.vertices.len:
      let v = s.vertices[i]
      bMin = vec3(min(bMin.x, v.x), min(bMin.y, v.y), min(bMin.z, v.z))
      bMax = vec3(max(bMax.x, v.x), max(bMax.y, v.y), max(bMax.z, v.z))
    let ext = bMax - bMin
    max(s.convexRadius, min(ext.x, min(ext.y, ext.z)) * T(0.25))

func evalTransform*[T: SomeFloat](m: RigidMotion[T]; t: T): Transform[T] {.inline.} =
  let p = m.pos0 + m.disp * t
  let dq = quatFromRotationVector(m.dTheta * t)
  transform(normalize(dq * m.rot0), p) * m.localXf

func computeAxisRadius*[T: SomeFloat](
  s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T];
): T =
  let u = rotate(conj(rot0), omegaDirWorld)
  let c = localXf.translation
  case s.kind
  of skSphere: length(cross(c, u)) + s.radius
  of skCapsule:
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfHeight, T(0)))
    max(length(cross(c + ay, u)), length(cross(c - ay, u))) + s.capsuleRadius
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var bestSq = T(0)
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          bestSq = max(bestSq, lengthSq(cross(c + ax * T(sx) + ay * T(sy) + az * T(sz), u)))
    sqrt(bestSq)
  of skConvexHull:
    var bestSq = T(0)
    for v in s.vertices:
      bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
    sqrt(bestSq) + s.convexRadius

func coreAxisRadius*[T: SomeFloat](
  s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T];
): T =
  ## Maximum perpendicular distance of the shape's core (rounding shell removed)
  ## from the rotation axis. The rounding shell is rotation-invariant, so only
  ## the core can move the surface toward another shape under rotation; used for
  ## the conservative rotational approach bound in toiQApca.
  let full = computeAxisRadius(s, localXf, rot0, omegaDirWorld)
  case s.kind
  of skSphere: max(T(0), full - s.radius)
  of skCapsule: max(T(0), full - s.capsuleRadius)
  of skBox: full
  of skConvexHull: max(T(0), full - s.convexRadius)

func computeAxisRadius*[T: SomeFloat](
  tri: TriShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T];
): T {.inline.} =
  let u = rotate(conj(rot0), omegaDirWorld)
  var bestSq = T(0)
  for v in tri.verts:
    bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
  sqrt(bestSq) + tri.convexRadius

func coreAxisRadius*[T: SomeFloat](
  tri: TriShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T];
): T {.inline.} =
  max(T(0), computeAxisRadius(tri, localXf, rot0, omegaDirWorld) - tri.convexRadius)

func computeAxisBounds*[T: SomeFloat](
  s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T];
): tuple[zMin, zMax, rAxis: T] =
  let u = rotate(conj(rot0), omegaDirWorld)
  let c = localXf.translation
  case s.kind
  of skSphere:
    let z = dot(c, u)
    (z - s.radius, z + s.radius, length(cross(c, u)) + s.radius)
  of skCapsule:
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfHeight, T(0)))
    let p0 = c - ay
    let p1 = c + ay
    let z0 = dot(p0, u)
    let z1 = dot(p1, u)
    (min(z0, z1) - s.capsuleRadius, max(z0, z1) + s.capsuleRadius,
     max(length(cross(p0, u)), length(cross(p1, u))) + s.capsuleRadius)
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var zMin = T(Inf); var zMax = -T(Inf); var rSq = T(0)
    for sx in [-1, 1]:
      for sy in [-1, 1]:
        for sz in [-1, 1]:
          let p = c + ax * T(sx) + ay * T(sy) + az * T(sz)
          let z = dot(p, u)
          if z < zMin: zMin = z
          if z > zMax: zMax = z
          rSq = max(rSq, lengthSq(cross(p, u)))
    (zMin, zMax, sqrt(rSq))
  of skConvexHull:
    if s.vertices.len == 0:
      let z = dot(c, u)
      return (z - s.convexRadius, z + s.convexRadius, length(cross(c, u)) + s.convexRadius)
    var zMin = T(Inf); var zMax = -T(Inf); var rSq = T(0)
    for v in s.vertices:
      let p = transformPoint(localXf, v)
      let z = dot(p, u)
      if z < zMin: zMin = z
      if z > zMax: zMax = z
      rSq = max(rSq, lengthSq(cross(p, u)))
    (zMin - s.convexRadius, zMax + s.convexRadius, sqrt(rSq) + s.convexRadius)

func minV3[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(min(a.x, b.x), min(a.y, b.y), min(a.z, b.z))

func maxV3[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(max(a.x, b.x), max(a.y, b.y), max(a.z, b.z))

func sweptRotationalAabb*[T: SomeFloat](s: ConvexShape[T]; m: RigidMotion[T]): Aabb[T] =
  let a0 = computeAabb(s, evalTransform(m, T(0)))
  let a1 = computeAabb(s, evalTransform(m, T(1)))
  let theta = length(m.dTheta)
  if theta <= eps[T]():
    return merge(a0, a1)
  let uW = m.dTheta * (T(1) / theta)
  let ab = computeAxisBounds(s, m.localXf, m.rot0, uW)
  let perpX = sqrt(max(T(0), T(1) - uW.x * uW.x))
  let perpY = sqrt(max(T(0), T(1) - uW.y * uW.y))
  let perpZ = sqrt(max(T(0), T(1) - uW.z * uW.z))
  let slop = max(T(1), ab.rAxis) * eps[T]() * T(16)
  let rad = vec3(ab.rAxis * perpX + slop, ab.rAxis * perpY + slop, ab.rAxis * perpZ + slop)
  let p0Min = m.pos0 + minV3(uW * ab.zMin, uW * ab.zMax) - rad
  let p0Max = m.pos0 + maxV3(uW * ab.zMin, uW * ab.zMax) + rad
  let cyl = merge(aabb(p0Min, p0Max), aabb(p0Min + m.disp, p0Max + m.disp))
  if theta < T(PI):
    let sag = ab.rAxis * (T(1) - cos(theta * T(0.5)))
    let pad = vec3(sag * perpX + slop, sag * perpY + slop, sag * perpZ + slop)
    let merged = merge(a0, a1)
    aabb(
      vec3(max(merged.min.x - pad.x, cyl.min.x), max(merged.min.y - pad.y, cyl.min.y), max(merged.min.z - pad.z, cyl.min.z)),
      vec3(min(merged.max.x + pad.x, cyl.max.x), min(merged.max.y + pad.y, cyl.max.y), min(merged.max.z + pad.z, cyl.max.z)),
    )
  else:
    cyl

func closestOnSegmentDirect[T: SomeFloat](
  a, b: GjkSimplexVertex[T];
): tuple[v: Vec3[T], verts: array[4, GjkSimplexVertex[T]], weights: array[4, T], count: int] {.inline.} =
  let ab = b.p - a.p
  let abSq = dot(ab, ab)
  if abSq <= eps[T]() * eps[T]():
    result.v = a.p; result.verts[0] = a; result.weights[0] = T(1); result.count = 1
    return
  let t = dot(-a.p, ab) / abSq
  if t <= T(0):
    result.v = a.p; result.verts[0] = a; result.weights[0] = T(1); result.count = 1
  elif t >= T(1):
    result.v = b.p; result.verts[0] = b; result.weights[0] = T(1); result.count = 1
  else:
    result.v = a.p + ab * t
    result.verts[0] = a; result.verts[1] = b
    result.weights[0] = T(1) - t; result.weights[1] = t
    result.count = 2

func closestOnTriangleDirect[T: SomeFloat](
  a, b, c: GjkSimplexVertex[T];
): tuple[v: Vec3[T], verts: array[4, GjkSimplexVertex[T]], weights: array[4, T], count: int] {.inline.} =
  let ab = b.p - a.p
  let ac = c.p - a.p
  let ap = -a.p
  let d1 = dot(ab, ap)
  let d2 = dot(ac, ap)
  if d1 <= T(0) and d2 <= T(0):
    result.v = a.p; result.verts[0] = a; result.weights[0] = T(1); result.count = 1
    return
  let bp = -b.p
  let d3 = dot(ab, bp)
  let d4 = dot(ac, bp)
  if d3 >= T(0) and d4 <= d3:
    result.v = b.p; result.verts[0] = b; result.weights[0] = T(1); result.count = 1
    return
  let vc = d1 * d4 - d3 * d2
  if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
    let v = d1 / (d1 - d3)
    result.v = a.p + ab * v
    result.verts[0] = a; result.verts[1] = b
    result.weights[0] = T(1) - v; result.weights[1] = v
    result.count = 2
    return
  let cp = -c.p
  let d5 = dot(ab, cp)
  let d6 = dot(ac, cp)
  if d6 >= T(0) and d5 <= d6:
    result.v = c.p; result.verts[0] = c; result.weights[0] = T(1); result.count = 1
    return
  let vb = d5 * d2 - d1 * d6
  if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
    let w = d2 / (d2 - d6)
    result.v = a.p + ac * w
    result.verts[0] = a; result.verts[1] = c
    result.weights[0] = T(1) - w; result.weights[1] = w
    result.count = 2
    return
  let va = d3 * d6 - d5 * d4
  if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
    let w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
    result.v = b.p + (c.p - b.p) * w
    result.verts[0] = b; result.verts[1] = c
    result.weights[0] = T(1) - w; result.weights[1] = w
    result.count = 2
    return
  let denomSum = va + vb + vc
  if abs(denomSum) <= eps[T]() * eps[T]():
    let e0 = closestOnSegmentDirect(a, b)
    let e1 = closestOnSegmentDirect(b, c)
    let e2 = closestOnSegmentDirect(c, a)
    let d0 = lengthSq(e0.v)
    let d1s = lengthSq(e1.v)
    let d2s = lengthSq(e2.v)
    if d0 <= d1s and d0 <= d2s: return e0
    elif d1s <= d2s: return e1
    else: return e2
  let denom = T(1) / denomSum
  let v = vb * denom
  let w = vc * denom
  let u = T(1) - v - w
  result.v = a.p * u + b.p * v + c.p * w
  result.verts[0] = a; result.verts[1] = b; result.verts[2] = c
  result.weights[0] = u; result.weights[1] = v; result.weights[2] = w
  result.count = 3

func pointOutsidePlaneDirect[T: SomeFloat](a, b, c, opp: Vec3[T]): int {.inline.} =
  let n = cross(b - a, c - a)
  let nLenSq = dot(n, n)
  let signO = dot(-a, n)
  let signD = dot(opp - a, n)
  let scale = max(T(1), max(lengthSq(opp - a), lengthSq(-a)))
  let coplanarTolSq = nLenSq * scale * (eps[T]() * eps[T]() * T(16))
  if signD * signD <= coplanarTolSq: return 0
  if signO * signD < T(0): 1 else: -1

func closestOnTetrahedronDirect[T: SomeFloat](
  a, b, c, d: GjkSimplexVertex[T];
): tuple[v: Vec3[T], verts: array[4, GjkSimplexVertex[T]], weights: array[4, T], count: int, containsOrigin: bool] =
  let s0 = pointOutsidePlaneDirect(a.p, b.p, c.p, d.p)
  let s1 = pointOutsidePlaneDirect(a.p, c.p, d.p, b.p)
  let s2 = pointOutsidePlaneDirect(a.p, d.p, b.p, c.p)
  let s3 = pointOutsidePlaneDirect(b.p, d.p, c.p, a.p)
  if s0 < 0 and s1 < 0 and s2 < 0 and s3 < 0:
    result.v = zeroVec3[T]()
    result.verts = [a, b, c, d]
    result.weights = [T(0.25), T(0.25), T(0.25), T(0.25)]
    result.count = 4
    result.containsOrigin = true
    return
  var bestDistSq = T(Inf)
  var found = false
  template testFace(x, y, z: GjkSimplexVertex[T]; side: int) =
    if side >= 0:
      let q = closestOnTriangleDirect(x, y, z)
      let dSq = lengthSq(q.v)
      if not found or dSq < bestDistSq:
        found = true; bestDistSq = dSq
        result.v = q.v; result.verts = q.verts; result.weights = q.weights; result.count = q.count
  testFace(a, b, c, s0)
  testFace(a, c, d, s1)
  testFace(a, d, b, s2)
  testFace(b, d, c, s3)
  result.containsOrigin = false

func gjkClosestDirect*[T: SomeFloat; SA, SB](
  sA: SA; xfA: Transform[T];
  sB: SB; xfB: Transform[T];
  initialDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] {.gcsafe.} =
  let origin = xfA.translation
  let rTol = if relTol > T(0): relTol else: (when sizeof(T) == 4: T(1e-4) else: T(1e-7))
  let aTol = if absTol > T(0): absTol else: (when sizeof(T) == 4: T(1e-5) else: T(1e-8))
  let aTolSq = aTol * aTol

  var dir = initialDir
  if lengthSq(dir) <= eps[T]() * eps[T]():
    dir = xfA.translation - xfB.translation
  if lengthSq(dir) <= eps[T]() * eps[T]():
    dir = vec3(T(1), T(0), T(0))

  template qMink(d: Vec3[T]): GjkSimplexVertex[T] =
    let pA = supportWorld(sA, xfA, d, origin)
    let pB = supportWorld(sB, xfB, -d, origin)
    GjkSimplexVertex[T](p: pA - pB, pA: pA, pB: pB)

  var simplex: array[4, GjkSimplexVertex[T]]
  var weights: array[4, T]
  simplex[0] = qMink(dir)
  weights[0] = T(1)
  var count = 1
  var v = simplex[0].p
  var bestDistSq = lengthSq(v)

  for iter in 1 .. maxIter:
    result.iterations = iter
    if bestDistSq <= aTolSq:
      result.intersecting = true
      result.distance = T(0)
      result.simplex = simplex
      result.simplexCount = count
      var pA = zeroVec3[T](); var pB = zeroVec3[T]()
      for i in 0 ..< count:
        pA = pA + simplex[i].pA * weights[i]
        pB = pB + simplex[i].pB * weights[i]
      result.pointA = pA + origin; result.pointB = pB + origin
      return

    let w = qMink(-v)
    if bestDistSq - dot(v, w.p) <= rTol * rTol * bestDistSq + aTolSq:
      break

    var dup = false
    for i in 0 ..< count:
      if lengthSq(simplex[i].p - w.p) <= aTolSq:
        dup = true; break
    if dup: break

    simplex[count] = w
    inc count

    var nextV: Vec3[T]
    var nextVerts: array[4, GjkSimplexVertex[T]]
    var nextWeights: array[4, T]
    var nextCount: int
    var containsOrig = false

    case count
    of 2:
      let r = closestOnSegmentDirect(simplex[0], simplex[1])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 3:
      let r = closestOnTriangleDirect(simplex[0], simplex[1], simplex[2])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 4:
      let r = closestOnTetrahedronDirect(simplex[0], simplex[1], simplex[2], simplex[3])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
      containsOrig = r.containsOrigin
    else:
      nextV = simplex[0].p; nextVerts[0] = simplex[0]; nextWeights[0] = T(1); nextCount = 1

    if containsOrig:
      result.intersecting = true
      result.distance = T(0)
      result.simplex = nextVerts
      result.simplexCount = nextCount
      var pA = zeroVec3[T](); var pB = zeroVec3[T]()
      for i in 0 ..< nextCount:
        pA = pA + nextVerts[i].pA * nextWeights[i]
        pB = pB + nextVerts[i].pB * nextWeights[i]
      result.pointA = pA + origin; result.pointB = pB + origin
      return

    let nextDistSq = lengthSq(nextV)
    if nextDistSq >= bestDistSq and iter > 1:
      break
    v = nextV; bestDistSq = nextDistSq
    simplex = nextVerts; weights = nextWeights; count = nextCount

  var pA = zeroVec3[T](); var pB = zeroVec3[T]()
  for i in 0 ..< count:
    pA = pA + simplex[i].pA * weights[i]
    pB = pB + simplex[i].pB * weights[i]
  let dist = sqrt(bestDistSq)
  result.intersecting = dist <= aTol
  result.distance = if result.intersecting: T(0) else: dist
  result.pointA = pA + origin; result.pointB = pB + origin
  result.normal = if dist > eps[T](): (-v) * (T(1) / dist) else: vec3(T(0), T(1), T(0))
  result.simplex = simplex; result.simplexCount = count

func toiQApca*[T: SomeFloat; SA, SB](
  sA: SA; mA: RigidMotion[T];
  sB: SB; mB: RigidMotion[T];
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  maxIter: int = 64;
): ToiResult[T] {.gcsafe.} =
  let relDisp = mA.disp - mB.disp
  let wLenA = length(mA.dTheta)
  let wLenB = length(mB.dTheta)
  let uA = if wLenA > eps[T](): mA.dTheta * (T(1) / wLenA) else: zeroVec3[T]()
  let uB = if wLenB > eps[T](): mB.dTheta * (T(1) / wLenB) else: zeroVec3[T]()
  let rBoundA = if wLenA > eps[T](): coreAxisRadius(sA, mA.localXf, mA.rot0, uA) else: T(0)
  let rBoundB = if wLenB > eps[T](): coreAxisRadius(sB, mB.localXf, mB.rot0, uB) else: T(0)

  var t = T(0)
  var warmDir = zeroVec3[T]()

  for iter in 1 .. maxIter:
    result.iterations = iter
    let xfA = evalTransform(mA, t)
    let xfB = evalTransform(mB, t)
    let gjk = gjkClosestDirect(sA, xfA, sB, xfB, warmDir)

    if gjk.intersecting or gjk.distance <= targetDist:
      if iter == 1:
        if gjk.intersecting:
          result.status = tsOverlapping
          result.toi = T(0)
          result.normal = gjk.normal
          result.pointA = gjk.pointA
          result.pointB = gjk.pointB
          return
        # Within targetDist at t = 0: only treat as a hit if approaching.
        let n0 = gjk.normal
        var vApca0 = dot(relDisp, n0)
        if wLenA > eps[T]():
          vApca0 += rBoundA * length(cross(n0, mA.dTheta))
        if wLenB > eps[T]():
          vApca0 += rBoundB * length(cross(mB.dTheta, n0))
        if vApca0 <= T(0):
          result.status = tsSeparated
          result.toi = tMax
          return
      result.status = tsHit
      result.toi = t
      result.normal = gjk.normal
      result.pointA = gjk.pointA
      result.pointB = gjk.pointB
      return

    let n = gjk.normal
    warmDir = -n
    let gap = max(T(0), gjk.distance - targetDist * T(0.5))
    let vLin = dot(relDisp, n)

    var vApca = vLin
    var v0 = vLin
    var aMax = T(0)

    if wLenA > eps[T]():
      let dA = cross(n, mA.dTheta)
      let dALen = length(dA)
      vApca += rBoundA * dALen
      let pA = mA.pos0 + mA.disp * t
      v0 += dot(supportWorld(sA, xfA, dA, pA), dA)
      aMax += wLenA * rBoundA * dALen

    if wLenB > eps[T]():
      let dB = cross(mB.dTheta, n)
      let dBLen = length(dB)
      vApca += rBoundB * dBLen
      let pB = mB.pos0 + mB.disp * t
      v0 += dot(supportWorld(sB, xfB, dB, pB), dB)
      aMax += wLenB * rBoundB * dBLen

    if vApca <= T(0):
      result.status = tsSeparated
      result.toi = tMax
      return

    let dtApca = gap / vApca
    var dtQuad = T(0)
    if aMax <= eps[T]():
      if v0 <= T(0):
        result.status = tsSeparated
        result.toi = tMax
        return
      dtQuad = gap / v0
    else:
      let disc = v0 * v0 + T(2) * aMax * gap
      if disc <= T(0):
        result.status = tsSeparated
        result.toi = tMax
        return
      dtQuad = if v0 >= T(0): (T(2) * gap) / (v0 + sqrt(disc)) else: (-v0 + sqrt(disc)) / aMax

    let dt = max(dtApca, dtQuad)
    if dt <= T(0):
      result.status = tsHit
      result.toi = t
      result.normal = n
      result.pointA = gjk.pointA
      result.pointB = gjk.pointB
      return

    let tNext = t + dt
    if tNext > tMax:
      result.status = tsSeparated
      result.toi = tMax
      return
    t = tNext

  result.status = tsMaxIter
  result.toi = t

# ---------------------------------------------------------------------------
# v1.2.0 zero-copy duck-typed bridge for foreign (structurally identical) types.
#
# Foreign types (e.g. engine ConvexShape[T], Transform[T], RigidMotion[T],
# Aabb[T], Vec3[T], Quat[T]) are accepted directly. Value types are
# converted field-by-field (no allocation); shapes are passed by reference and
# never converted, so seq hull vertices are never copied.
#
# Shape/AABB semantics that differ between the widget and the engine
# (supportWorld, computeAxisRadius, computeAabb) are resolved through
# mixin at the instantiation site, so the caller's own overloads are used.
# ---------------------------------------------------------------------------

template bridgeVec(v: untyped): untyped =
  vec3(v.x, v.y, v.z)

template bridgeMotion(m: untyped): untyped =
  RigidMotion[T](
    pos0: vec3(m.pos0.x, m.pos0.y, m.pos0.z),
    rot0: Quat[T](x: m.rot0.x, y: m.rot0.y, z: m.rot0.z, w: m.rot0.w),
    disp: vec3(m.disp.x, m.disp.y, m.disp.z),
    dTheta: vec3(m.dTheta.x, m.dTheta.y, m.dTheta.z),
    localXf: Transform[T](
      rotation: Quat[T](x: m.localXf.rotation.x, y: m.localXf.rotation.y, z: m.localXf.rotation.z, w: m.localXf.rotation.w),
      translation: vec3(m.localXf.translation.x, m.localXf.translation.y, m.localXf.translation.z)))

func bridgeEvalTransform*[T: SomeFloat; M](m: M; t: T): Transform[T] {.inline.} =
  ## evalTransform on any motion object with fields pos0/rot0/disp/dTheta/localXf.
  evalTransform(bridgeMotion(m), t)

func bridgeGjkClosestDirect*[T: SomeFloat; SA, SB, X](
  sA: SA; xfA: X;
  sB: SB; xfB: X;
  initialDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] {.inline.} =
  ## GJK on foreign shapes/transforms. Calls supportWorld(shape, xf, dir, origin)
  ## found at the instantiation site (mixin), passing the caller's own transform.
  mixin supportWorld
  type V = typeof(xfA.translation)
  let origin = xfA.translation
  let rTol = if relTol > T(0): relTol else: (when sizeof(T) == 4: T(1e-4) else: T(1e-7))
  let aTol = if absTol > T(0): absTol else: (when sizeof(T) == 4: T(1e-5) else: T(1e-8))
  let aTolSq = aTol * aTol

  var dir = initialDir
  if lengthSq(dir) <= eps[T]() * eps[T]():
    dir = bridgeVec(xfA.translation) - bridgeVec(xfB.translation)
  if lengthSq(dir) <= eps[T]() * eps[T]():
    dir = vec3(T(1), T(0), T(0))

  template qMink(d: Vec3[T]): GjkSimplexVertex[T] =
    let dd = d
    let pAs = supportWorld(sA, xfA, V(x: dd.x, y: dd.y, z: dd.z), origin)
    let nd = -dd
    let pBs = supportWorld(sB, xfB, V(x: nd.x, y: nd.y, z: nd.z), origin)
    let pA = bridgeVec(pAs)
    let pB = bridgeVec(pBs)
    GjkSimplexVertex[T](p: pA - pB, pA: pA, pB: pB)

  var simplex: array[4, GjkSimplexVertex[T]]
  var weights: array[4, T]
  simplex[0] = qMink(dir)
  weights[0] = T(1)
  var count = 1
  var v = simplex[0].p
  var bestDistSq = lengthSq(v)

  for iter in 1 .. maxIter:
    result.iterations = iter
    if bestDistSq <= aTolSq:
      result.intersecting = true
      result.distance = T(0)
      result.simplex = simplex
      result.simplexCount = count
      var pA = zeroVec3[T](); var pB = zeroVec3[T]()
      for i in 0 ..< count:
        pA = pA + simplex[i].pA * weights[i]
        pB = pB + simplex[i].pB * weights[i]
      result.pointA = pA + bridgeVec(origin); result.pointB = pB + bridgeVec(origin)
      return

    let w = qMink(-v)
    if bestDistSq - dot(v, w.p) <= rTol * rTol * bestDistSq + aTolSq:
      break

    var dup = false
    for i in 0 ..< count:
      if lengthSq(simplex[i].p - w.p) <= aTolSq:
        dup = true; break
    if dup: break

    simplex[count] = w
    inc count

    var nextV: Vec3[T]
    var nextVerts: array[4, GjkSimplexVertex[T]]
    var nextWeights: array[4, T]
    var nextCount: int
    var containsOrig = false

    case count
    of 2:
      let r = closestOnSegmentDirect(simplex[0], simplex[1])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 3:
      let r = closestOnTriangleDirect(simplex[0], simplex[1], simplex[2])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
    of 4:
      let r = closestOnTetrahedronDirect(simplex[0], simplex[1], simplex[2], simplex[3])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
      containsOrig = r.containsOrigin
    else:
      nextV = simplex[0].p; nextVerts[0] = simplex[0]; nextWeights[0] = T(1); nextCount = 1

    if containsOrig:
      result.intersecting = true
      result.distance = T(0)
      result.simplex = nextVerts
      result.simplexCount = nextCount
      var pA = zeroVec3[T](); var pB = zeroVec3[T]()
      for i in 0 ..< nextCount:
        pA = pA + nextVerts[i].pA * nextWeights[i]
        pB = pB + nextVerts[i].pB * nextWeights[i]
      result.pointA = pA + bridgeVec(origin); result.pointB = pB + bridgeVec(origin)
      return

    let nextDistSq = lengthSq(nextV)
    if nextDistSq >= bestDistSq and iter > 1:
      break
    v = nextV; bestDistSq = nextDistSq
    simplex = nextVerts; weights = nextWeights; count = nextCount

  var pA = zeroVec3[T](); var pB = zeroVec3[T]()
  for i in 0 ..< count:
    pA = pA + simplex[i].pA * weights[i]
    pB = pB + simplex[i].pB * weights[i]
  let dist = sqrt(bestDistSq)
  result.intersecting = dist <= aTol
  result.distance = if result.intersecting: T(0) else: dist
  result.pointA = pA + bridgeVec(origin); result.pointB = pB + bridgeVec(origin)
  result.normal = if dist > eps[T](): (-v) * (T(1) / dist) else: vec3(T(0), T(1), T(0))
  result.simplex = simplex; result.simplexCount = count

proc bridgeToiQApca*[T: SomeFloat; SA, SB, M](
  sA: SA; mA: M;
  sB: SB; mB: M;
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  maxIter: int = 64;
): ToiResult[T] {.inline.} =
  ## Q-APCA TOI on foreign shapes and motions (zero-copy). Uses mixin
  ## supportWorld and computeAxisRadius.
  mixin supportWorld, computeAxisRadius, coreAxisRadius
  type
    X = typeof(mA.localXf)
    Q = typeof(mA.rot0)
    V = typeof(mA.pos0)
  template toX(xf: Transform[T]): X =
    X(rotation: Q(x: xf.rotation.x, y: xf.rotation.y, z: xf.rotation.z, w: xf.rotation.w),
      translation: V(x: xf.translation.x, y: xf.translation.y, z: xf.translation.z))
  let wmA = bridgeMotion(mA)
  let wmB = bridgeMotion(mB)
  let relDisp = wmA.disp - wmB.disp
  let wLenA = length(wmA.dTheta)
  let wLenB = length(wmB.dTheta)
  let uA = if wLenA > eps[T](): wmA.dTheta * (T(1) / wLenA) else: zeroVec3[T]()
  let uB = if wLenB > eps[T](): wmB.dTheta * (T(1) / wLenB) else: zeroVec3[T]()
  let rBoundA = if wLenA > eps[T](): coreAxisRadius(sA, mA.localXf, mA.rot0, V(x: uA.x, y: uA.y, z: uA.z)) else: T(0)
  let rBoundB = if wLenB > eps[T](): coreAxisRadius(sB, mB.localXf, mB.rot0, V(x: uB.x, y: uB.y, z: uB.z)) else: T(0)

  var t = T(0)
  var warmDir = zeroVec3[T]()

  for iter in 1 .. maxIter:
    result.iterations = iter
    let xfA = evalTransform(wmA, t)
    let xfB = evalTransform(wmB, t)
    let gjk = bridgeGjkClosestDirect[T, SA, SB, X](sA, toX(xfA), sB, toX(xfB), warmDir)

    if gjk.intersecting or gjk.distance <= targetDist:
      if iter == 1:
        if gjk.intersecting:
          result.status = tsOverlapping
          result.toi = T(0)
          result.normal = gjk.normal
          result.pointA = gjk.pointA
          result.pointB = gjk.pointB
          return
        let n0 = gjk.normal
        var vApca0 = dot(relDisp, n0)
        if wLenA > eps[T]():
          vApca0 += rBoundA * length(cross(n0, wmA.dTheta))
        if wLenB > eps[T]():
          vApca0 += rBoundB * length(cross(wmB.dTheta, n0))
        if vApca0 <= T(0):
          result.status = tsSeparated
          result.toi = tMax
          return
      result.status = tsHit
      result.toi = t
      result.normal = gjk.normal
      result.pointA = gjk.pointA
      result.pointB = gjk.pointB
      return

    let n = gjk.normal
    warmDir = -n
    let gap = max(T(0), gjk.distance - targetDist * T(0.5))
    let vLin = dot(relDisp, n)

    var vApca = vLin
    var v0 = vLin
    var aMax = T(0)

    if wLenA > eps[T]():
      let dA = cross(n, wmA.dTheta)
      let dALen = length(dA)
      vApca += rBoundA * dALen
      let pA = wmA.pos0 + wmA.disp * t
      let sxfA = toX(xfA)
      let supA = bridgeVec(supportWorld(sA, sxfA, V(x: dA.x, y: dA.y, z: dA.z), V(x: pA.x, y: pA.y, z: pA.z)))
      v0 += dot(supA, dA)
      aMax += wLenA * rBoundA * dALen

    if wLenB > eps[T]():
      let dB = cross(wmB.dTheta, n)
      let dBLen = length(dB)
      vApca += rBoundB * dBLen
      let pB = wmB.pos0 + wmB.disp * t
      let sxfB = toX(xfB)
      let supB = bridgeVec(supportWorld(sB, sxfB, V(x: dB.x, y: dB.y, z: dB.z), V(x: pB.x, y: pB.y, z: pB.z)))
      v0 += dot(supB, dB)
      aMax += wLenB * rBoundB * dBLen

    if vApca <= T(0):
      result.status = tsSeparated
      result.toi = tMax
      return

    let dtApca = gap / vApca
    var dtQuad = T(0)
    if aMax <= eps[T]():
      if v0 <= T(0):
        result.status = tsSeparated
        result.toi = tMax
        return
      dtQuad = gap / v0
    else:
      let disc = v0 * v0 + T(2) * aMax * gap
      if disc <= T(0):
        result.status = tsSeparated
        result.toi = tMax
        return
      dtQuad = if v0 >= T(0): (T(2) * gap) / (v0 + sqrt(disc)) else: (-v0 + sqrt(disc)) / aMax

    let dt = max(dtApca, dtQuad)
    if dt <= T(0):
      result.status = tsHit
      result.toi = t
      result.normal = n
      result.pointA = gjk.pointA
      result.pointB = gjk.pointB
      return

    let tNext = t + dt
    if tNext > tMax:
      result.status = tsSeparated
      result.toi = tMax
      return
    t = tNext

  result.status = tsMaxIter
  result.toi = t

func bridgeSweptRotationalAabb*[T: SomeFloat; S, M](s: S; m: M): Aabb[T] {.inline.} =
  ## Swept rotational AABB on foreign shapes/motions. Uses mixin computeAabb
  ## and computeAxisBounds from the instantiation site.
  mixin computeAabb, computeAxisBounds
  type
    X = typeof(m.localXf)
    Q = typeof(m.rot0)
    V = typeof(m.pos0)
  template toX(xf: Transform[T]): X =
    X(rotation: Q(x: xf.rotation.x, y: xf.rotation.y, z: xf.rotation.z, w: xf.rotation.w),
      translation: V(x: xf.translation.x, y: xf.translation.y, z: xf.translation.z))
  let wm = bridgeMotion(m)
  let a0s = computeAabb(s, toX(evalTransform(wm, T(0))))
  let a1s = computeAabb(s, toX(evalTransform(wm, T(1))))
  let a0 = Aabb[T](min: bridgeVec(a0s.min), max: bridgeVec(a0s.max))
  let a1 = Aabb[T](min: bridgeVec(a1s.min), max: bridgeVec(a1s.max))
  let theta = length(wm.dTheta)
  if theta <= eps[T]():
    return merge(a0, a1)
  let uW = wm.dTheta * (T(1) / theta)
  let abb = computeAxisBounds(s, m.localXf, m.rot0, V(x: uW.x, y: uW.y, z: uW.z))
  let ab = (zMin: abb.zMin, zMax: abb.zMax, rAxis: abb.rAxis)
  let perpX = sqrt(max(T(0), T(1) - uW.x * uW.x))
  let perpY = sqrt(max(T(0), T(1) - uW.y * uW.y))
  let perpZ = sqrt(max(T(0), T(1) - uW.z * uW.z))
  let slop = max(T(1), ab.rAxis) * eps[T]() * T(16)
  let rad = vec3(ab.rAxis * perpX + slop, ab.rAxis * perpY + slop, ab.rAxis * perpZ + slop)
  let p0Min = wm.pos0 + minV3(uW * ab.zMin, uW * ab.zMax) - rad
  let p0Max = wm.pos0 + maxV3(uW * ab.zMin, uW * ab.zMax) + rad
  let cyl = merge(aabb(p0Min, p0Max), aabb(p0Min + wm.disp, p0Max + wm.disp))
  if theta < T(PI):
    let sag = ab.rAxis * (T(1) - cos(theta * T(0.5)))
    let pad = vec3(sag * perpX + slop, sag * perpY + slop, sag * perpZ + slop)
    let merged = merge(a0, a1)
    aabb(
      vec3(max(merged.min.x - pad.x, cyl.min.x), max(merged.min.y - pad.y, cyl.min.y), max(merged.min.z - pad.z, cyl.min.z)),
      vec3(min(merged.max.x + pad.x, cyl.max.x), min(merged.max.y + pad.y, cyl.max.y), min(merged.max.z + pad.z, cyl.max.z)),
    )
  else:
    cyl
