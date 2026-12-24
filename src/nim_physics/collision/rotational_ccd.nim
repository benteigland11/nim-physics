## Layer 2 — Rotational Swept Continuous Collision Detection (Q-APCA).
##
## Generic `T: SomeFloat` (`float32` and `float64`) zero-allocation 3D rotational
## swept CCD:
## - Stack-only `TriShape[T]` with inline `supportLocal` / `supportWorld`.
## - Zero-allocation generic `gjkClosestDirect[T, SA, SB]` with scale-aware
##   coplanar-tetrahedron degeneracy handling (no closure heap allocations).
## - Exact axial radius `computeAxisRadius` & bounds `computeAxisBounds`.
## - Tight conservative `sweptRotationalAabb` (cylinder ∩ chord-sagitta).
## - Quadratic Axial-Projection Conservative Advancement (`toiQApca`) that
##   is unconditionally conservative for arbitrary `|dTheta|` and eliminates
##   grazing near-miss Zeno stalls.

import std/math
import ../math/[scalar, vec3, quat, transform, aabb]
import ./[shapes, gjk_epa]

type
  TriShape*[T: SomeFloat] = object
    verts*: array[3, Vec3[T]]
    convexRadius*: T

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

func triShape*[T: SomeFloat](
  v0, v1, v2: Vec3[T];
  convexRadius: T = T(0);
): TriShape[T] {.inline.} =
  TriShape[T](verts: [v0, v1, v2], convexRadius: convexRadius)

func supportLocal*[T: SomeFloat](tri: TriShape[T]; dir: Vec3[T]): Vec3[T] {.inline.} =
  var best = tri.verts[0]
  var bestD = dot(best, dir)
  let d1 = dot(tri.verts[1], dir)
  if d1 > bestD:
    bestD = d1
    best = tri.verts[1]
  let d2 = dot(tri.verts[2], dir)
  if d2 > bestD:
    best = tri.verts[2]
  if tri.convexRadius > T(0):
    let (n, ok) = tryNormalize(dir)
    if ok:
      best = best + n * tri.convexRadius
  best

func supportWorld*[T: SomeFloat](
  tri: TriShape[T];
  xf: Transform[T];
  dir: Vec3[T];
  origin: Vec3[T] = zeroVec3[T]();
): Vec3[T] {.inline.} =
  let localDir = rotate(inverse(xf.rotation), dir)
  let localPt = supportLocal(tri, localDir)
  rotate(xf.rotation, localPt) + (xf.translation - origin)

func innerRadius*[T: SomeFloat](s: ConvexShape[T]): T {.inline.} =
  ## Conservative inscribed-sphere radius lower bound for CCD trigger threshold.
  case s.kind
  of skSphere:
    s.radius
  of skBox:
    min(s.halfExtents.x, min(s.halfExtents.y, s.halfExtents.z))
  of skCapsule:
    s.capsuleRadius
  of skConvexHull:
    if s.vertices.len == 0:
      return s.convexRadius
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
  let q = normalize(dq * m.rot0)
  transform(q, p) * m.localXf

func computeAxisRadius*[T: SomeFloat](
  s: ConvexShape[T];
  localXf: Transform[T];
  rot0: Quat[T];
  omegaDirWorld: Vec3[T];
): T =
  ## Exact maximum perpendicular distance from the rotation axis through the
  ## body COM for shape `s` placed at `localXf`.
  let u = rotate(conj(rot0), omegaDirWorld)
  let c = localXf.translation
  case s.kind
  of skSphere:
    length(cross(c, u)) + s.radius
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
          let p = c + ax * T(sx) + ay * T(sy) + az * T(sz)
          bestSq = max(bestSq, lengthSq(cross(p, u)))
    sqrt(bestSq)
  of skConvexHull:
    var bestSq = T(0)
    for v in s.vertices:
      bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
    sqrt(bestSq) + s.convexRadius

func computeAxisRadius*[T: SomeFloat](
  tri: TriShape[T];
  localXf: Transform[T];
  rot0: Quat[T];
  omegaDirWorld: Vec3[T];
): T {.inline.} =
  let u = rotate(conj(rot0), omegaDirWorld)
  var bestSq = T(0)
  for v in tri.verts:
    bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
  sqrt(bestSq) + tri.convexRadius

func computeAxisBounds*[T: SomeFloat](
  s: ConvexShape[T];
  localXf: Transform[T];
  rot0: Quat[T];
  omegaDirWorld: Vec3[T];
): tuple[zMin, zMax, rAxis: T] =
  ## Exact axial extent [zMin, zMax] and perpendicular radius rAxis around the
  ## rotation axis `omegaDirWorld` through the body COM.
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
    (
      min(z0, z1) - s.capsuleRadius,
      max(z0, z1) + s.capsuleRadius,
      max(length(cross(p0, u)), length(cross(p1, u))) + s.capsuleRadius,
    )
  of skBox:
    let ax = rotate(localXf.rotation, vec3(s.halfExtents.x, T(0), T(0)))
    let ay = rotate(localXf.rotation, vec3(T(0), s.halfExtents.y, T(0)))
    let az = rotate(localXf.rotation, vec3(T(0), T(0), s.halfExtents.z))
    var zMin = T(Inf)
    var zMax = -T(Inf)
    var rSq = T(0)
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
    var zMin = T(Inf)
    var zMax = -T(Inf)
    var rSq = T(0)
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
  ## Conservative swept AABB for a shape undergoing combined translation `m.disp`
  ## and rotation `m.dTheta` over t in [0, 1].
  ## Uses the exact intersection of the swept-cylinder bound and the chord+sagitta
  ## endpoint bound when |dTheta| < PI, and the swept-cylinder bound for |dTheta| >= PI.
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
      vec3(
        max(merged.min.x - pad.x, cyl.min.x),
        max(merged.min.y - pad.y, cyl.min.y),
        max(merged.min.z - pad.z, cyl.min.z),
      ),
      vec3(
        min(merged.max.x + pad.x, cyl.max.x),
        min(merged.max.y + pad.y, cyl.max.y),
        min(merged.max.z + pad.z, cyl.max.z),
      ),
    )
  else:
    cyl

# --- Zero-allocation direct generic GJK ---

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
  ## Scale-aware signed-volume test (prevents coplanar-tetrahedron false positives).
  let n = cross(b - a, c - a)
  let nLenSq = dot(n, n)
  let signO = dot(-a, n)
  let signD = dot(opp - a, n)
  let scale = max(T(1), max(lengthSq(opp - a), lengthSq(-a)))
  let coplanarTolSq = nLenSq * scale * (eps[T]() * eps[T]() * T(16))
  if signD * signD <= coplanarTolSq:
    return 0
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
        found = true
        bestDistSq = dSq
        result.v = q.v
        result.verts = q.verts
        result.weights = q.weights
        result.count = q.count

  testFace(a, b, c, s0)
  testFace(a, c, d, s1)
  testFace(a, d, b, s2)
  testFace(b, d, c, s3)
  result.containsOrigin = false

proc gjkClosestDirect*[T: SomeFloat; SA, SB](
  sA: SA; xfA: Transform[T];
  sB: SB; xfB: Transform[T];
  initialDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T] {.gcsafe.} =
  ## Zero-allocation generic 3D GJK closest-points query.
  ## Normal points from A to B when separated.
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
      var pA = zeroVec3[T]()
      var pB = zeroVec3[T]()
      for i in 0 ..< count:
        pA = pA + simplex[i].pA * weights[i]
        pB = pB + simplex[i].pB * weights[i]
      result.pointA = pA + origin
      result.pointB = pB + origin
      return

    let searchDir = -v
    let w = qMink(searchDir)
    let vw = dot(v, w.p)
    if bestDistSq - vw <= rTol * rTol * bestDistSq + aTolSq:
      break

    var dup = false
    for i in 0 ..< count:
      if lengthSq(simplex[i].p - w.p) <= aTolSq:
        dup = true
        break
    if dup:
      break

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
      var pA = zeroVec3[T]()
      var pB = zeroVec3[T]()
      for i in 0 ..< nextCount:
        pA = pA + nextVerts[i].pA * nextWeights[i]
        pB = pB + nextVerts[i].pB * nextWeights[i]
      result.pointA = pA + origin
      result.pointB = pB + origin
      return

    let nextDistSq = lengthSq(nextV)
    if nextDistSq >= bestDistSq and iter > 1:
      break
    v = nextV
    bestDistSq = nextDistSq
    simplex = nextVerts
    weights = nextWeights
    count = nextCount

  var pA = zeroVec3[T]()
  var pB = zeroVec3[T]()
  for i in 0 ..< count:
    pA = pA + simplex[i].pA * weights[i]
    pB = pB + simplex[i].pB * weights[i]
  let dist = sqrt(bestDistSq)
  result.intersecting = dist <= aTol
  result.distance = if result.intersecting: T(0) else: dist
  result.pointA = pA + origin
  result.pointB = pB + origin
  if dist > eps[T]():
    result.normal = (-v) * (T(1) / dist)
  else:
    result.normal = vec3(T(0), T(1), T(0))
  result.simplex = simplex
  result.simplexCount = count

proc toiQApca*[T: SomeFloat; SA, SB](
  sA: SA; mA: RigidMotion[T];
  sB: SB; mB: RigidMotion[T];
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  maxIter: int = 64;
): ToiResult[T] {.gcsafe.} =
  ## Quadratic Axial-Projection Conservative Advancement (Q-APCA).
  ## Computes conservative time of impact t in [0, tMax] for two rigid bodies
  ## undergoing simultaneous translation and rotation.
  let relDisp = mA.disp - mB.disp
  let wLenA = length(mA.dTheta)
  let wLenB = length(mB.dTheta)
  let uA = if wLenA > eps[T](): mA.dTheta * (T(1) / wLenA) else: zeroVec3[T]()
  let uB = if wLenB > eps[T](): mB.dTheta * (T(1) / wLenB) else: zeroVec3[T]()
  let rBoundA = if wLenA > eps[T](): computeAxisRadius(sA, mA.localXf, mA.rot0, uA) else: T(0)
  let rBoundB = if wLenB > eps[T](): computeAxisRadius(sB, mB.localXf, mB.rot0, uB) else: T(0)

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

    let n = gjk.normal # Unit normal A -> B
    warmDir = -n
    let sep = gjk.distance
    let gap = max(T(0), sep - targetDist * T(0.5))
    let vLin = dot(relDisp, n)

    var vApca = vLin
    var v0 = vLin
    var aMax = T(0)

    if wLenA > eps[T]():
      let dA = cross(n, mA.dTheta)
      let dALen = length(dA)
      vApca += rBoundA * dALen
      let pA = mA.pos0 + mA.disp * t
      let supA = supportWorld(sA, xfA, dA, pA)
      v0 += dot(supA, dA)
      aMax += wLenA * rBoundA * dALen

    if wLenB > eps[T]():
      let dB = cross(mB.dTheta, n)
      let dBLen = length(dB)
      vApca += rBoundB * dBLen
      let pB = mB.pos0 + mB.disp * t
      let supB = supportWorld(sB, xfB, dB, pB)
      v0 += dot(supB, dB)
      aMax += wLenB * rBoundB * dBLen

    # Global APCA bound: if vApca <= 0, shapes can never approach along n for any t >= t0.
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
      if v0 >= T(0):
        dtQuad = (T(2) * gap) / (v0 + sqrt(disc))
      else:
        dtQuad = (-v0 + sqrt(disc)) / aMax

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
