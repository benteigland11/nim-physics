## Prototype 3 (Cycle 49, Slot 1):
## World-Level Rotational CCD Pipeline, Compound/TriMesh/HeightField Sweeps,
## Bilateral TOI Ordering, Post-TOI Impulse Conservation & Zero-Alloc Proof.

import std/[math, algorithm, monotimes, times, strformat]
import ../../src/nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]
import ../../src/nim_physics/collision/[shapes, static_bvh, heightfield, compound, gjk_epa]

# --- 1. Stack-only TriShape[T] & generic supportWorld (0 heap allocs) ---

type
  TriShape*[T: SomeFloat] = object
    verts*: array[3, Vec3[T]]
    convexRadius*: T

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
    if ok: best = best + n * tri.convexRadius
  best

func supportWorld*[T: SomeFloat](
  tri: TriShape[T]; xf: Transform[T]; dir: Vec3[T]; origin: Vec3[T] = zeroVec3[T]()
): Vec3[T] {.inline.} =
  let localDir = rotate(inverse(xf.rotation), dir)
  let localPt = supportLocal(tri, localDir)
  rotate(xf.rotation, localPt) + (xf.translation - origin)

# --- 2. Zero-allocation generic GJK closest-points with scale-aware tet fix ---

func closestOnSegmentDirect[T: SomeFloat](
  a, b: GjkSimplexVertex[T]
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
  a, b, c: GjkSimplexVertex[T]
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
  let denom = T(1) / (va + vb + vc)
  let v = vb * denom
  let w = vc * denom
  let u = T(1) - v - w
  result.v = a.p * u + b.p * v + c.p * w
  result.verts[0] = a; result.verts[1] = b; result.verts[2] = c
  result.weights[0] = u; result.weights[1] = v; result.weights[2] = w
  result.count = 3

func pointOutsidePlaneFixed[T: SomeFloat](p, a, b, c, d: Vec3[T]): int {.inline.} =
  ## Scale-aware signed-volume test (fixes Cycle 48 coplanar-tet bug!).
  ## Returns +1 if strictly outside, -1 if strictly inside, 0 if coplanar/degenerate.
  let n = cross(b - a, c - a)
  let nLenSq = dot(n, n)
  let signP = dot(p - a, n)
  let signD = dot(d - a, n)
  let scale = max(T(1), max(lengthSq(d - a), lengthSq(p - a)))
  let coplanarTolSq = nLenSq * scale * (eps[T]() * eps[T]() * T(16))
  if signD * signD <= coplanarTolSq:
    return 0 # degenerate/coplanar tetrahedron!
  if signP * signD < T(0): 1 else: -1

func closestOnTetrahedronFixed[T: SomeFloat](
  a, b, c, d: GjkSimplexVertex[T]
): tuple[v: Vec3[T], verts: array[4, GjkSimplexVertex[T]], weights: array[4, T], count: int, containsOrigin: bool] =
  let zero = zeroVec3[T]()
  let s0 = pointOutsidePlaneFixed(zero, a.p, b.p, c.p, d.p)
  let s1 = pointOutsidePlaneFixed(zero, a.p, c.p, d.p, b.p)
  let s2 = pointOutsidePlaneFixed(zero, a.p, d.p, b.p, c.p)
  let s3 = pointOutsidePlaneFixed(zero, b.p, d.p, c.p, a.p)

  # Only claim origin is strictly inside if ALL 4 faces are non-degenerate AND origin is inside all 4!
  if s0 < 0 and s1 < 0 and s2 < 0 and s3 < 0:
    result.v = zero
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
): GjkResult[T] =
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
      let r = closestOnTetrahedronFixed(simplex[0], simplex[1], simplex[2], simplex[3])
      nextV = r.v; nextVerts = r.verts; nextWeights = r.weights; nextCount = r.count
      containsOrig = r.containsOrigin
    else:
      nextV = simplex[0].p; nextVerts[0] = simplex[0]; nextWeights[0] = T(1); nextCount = 1

    if containsOrig:
      result.intersecting = true
      result.distance = T(0)
      result.simplex = nextVerts
      result.simplexCount = nextCount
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
    # Normal points A -> B (v = pA - pB, so -v / dist points from pA to pB!)
    result.normal = (-v) * (T(1) / dist)
  else:
    result.normal = vec3(T(0), T(1), T(0))
  result.simplex = simplex
  result.simplexCount = count

# --- 3. RigidMotion, Swept Rotational AABB & Generic Q-APCA ---

type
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
    normal*: Vec3[T] ## Unit normal pointing A -> B
    pointA*, pointB*: Vec3[T]
    iterations*: int

func evalTransform*[T: SomeFloat](m: RigidMotion[T]; t: T): Transform[T] {.inline.} =
  let p = m.pos0 + m.disp * t
  let dq = quatFromRotationVector(m.dTheta * t)
  let q = normalize(dq * m.rot0)
  transform(q, p) * m.localXf

func computeAxisRadius*[T: SomeFloat](
  s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T]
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

func computeAxisRadius*[T: SomeFloat](
  tri: TriShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T]
): T {.inline.} =
  let u = rotate(conj(rot0), omegaDirWorld)
  var bestSq = T(0)
  for v in tri.verts:
    bestSq = max(bestSq, lengthSq(cross(transformPoint(localXf, v), u)))
  sqrt(bestSq) + tri.convexRadius

func computeAxisBounds*[T: SomeFloat](
  s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T]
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
    var zMin = T(Inf); var zMax = -T(Inf); var rSq = T(0)
    for v in s.vertices:
      let p = transformPoint(localXf, v)
      let z = dot(p, u)
      if z < zMin: zMin = z
      if z > zMax: zMax = z
      rSq = max(rSq, lengthSq(cross(p, u)))
    (zMin - s.convexRadius, zMax + s.convexRadius, sqrt(rSq) + s.convexRadius)

func minV3[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = vec3(min(a.x, b.x), min(a.y, b.y), min(a.z, b.z))
func maxV3[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} = vec3(max(a.x, b.x), max(a.y, b.y), max(a.z, b.z))

func sweptRotationalAabb*[T: SomeFloat](s: ConvexShape[T]; m: RigidMotion[T]): Aabb[T] =
  let a0 = computeAabb(s, evalTransform(m, T(0)))
  let a1 = computeAabb(s, evalTransform(m, T(1)))
  let theta = length(m.dTheta)
  if theta <= eps[T]():
    return merge(a0, a1)
  let uW = m.dTheta * (T(1) / theta)
  let ab = computeAxisBounds(s, m.localXf, m.rot0, uW)
  if theta < T(PI):
    # Chord + sagitta bound
    let sag = ab.rAxis * (T(1) - cos(theta * T(0.5)))
    let merged = merge(a0, a1)
    let pad = vec3(sag, sag, sag)
    # Also compute full cylinder bound and intersect for maximum tightness
    let radX = ab.rAxis * sqrt(max(T(0), T(1) - uW.x * uW.x))
    let radY = ab.rAxis * sqrt(max(T(0), T(1) - uW.y * uW.y))
    let radZ = ab.rAxis * sqrt(max(T(0), T(1) - uW.z * uW.z))
    let p0Min = m.pos0 + minV3(uW * ab.zMin, uW * ab.zMax) - vec3(radX, radY, radZ)
    let p0Max = m.pos0 + maxV3(uW * ab.zMin, uW * ab.zMax) + vec3(radX, radY, radZ)
    let cyl0 = aabb(p0Min, p0Max)
    let cyl1 = aabb(p0Min + m.disp, p0Max + m.disp)
    let cyl = merge(cyl0, cyl1)
    aabb(
      vec3(max(merged.min.x - pad.x, cyl.min.x), max(merged.min.y - pad.y, cyl.min.y), max(merged.min.z - pad.z, cyl.min.z)),
      vec3(min(merged.max.x + pad.x, cyl.max.x), min(merged.max.y + pad.y, cyl.max.y), min(merged.max.z + pad.z, cyl.max.z)),
    )
  else:
    let radX = ab.rAxis * sqrt(max(T(0), T(1) - uW.x * uW.x))
    let radY = ab.rAxis * sqrt(max(T(0), T(1) - uW.y * uW.y))
    let radZ = ab.rAxis * sqrt(max(T(0), T(1) - uW.z * uW.z))
    let p0Min = m.pos0 + minV3(uW * ab.zMin, uW * ab.zMax) - vec3(radX, radY, radZ)
    let p0Max = m.pos0 + maxV3(uW * ab.zMin, uW * ab.zMax) + vec3(radX, radY, radZ)
    merge(aabb(p0Min, p0Max), aabb(p0Min + m.disp, p0Max + m.disp))

proc toiQApca*[T: SomeFloat; SA, SB](
  sA: SA; mA: RigidMotion[T];
  sB: SB; mB: RigidMotion[T];
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  maxIter: int = 128;
): ToiResult[T] =
  let relDisp = mA.disp - mB.disp
  let wLenA = length(mA.dTheta)
  let wLenB = length(mB.dTheta)
  let rBoundA = if wLenA > eps[T](): computeAxisRadius(sA, mA.localXf, mA.rot0, mA.dTheta * (T(1) / wLenA)) else: T(0)
  let rBoundB = if wLenB > eps[T](): computeAxisRadius(sB, mB.localXf, mB.rot0, mB.dTheta * (T(1) / wLenB)) else: T(0)
  let uA = if wLenA > eps[T](): mA.dTheta * (T(1) / wLenA) else: zeroVec3[T]()
  let uB = if wLenB > eps[T](): mB.dTheta * (T(1) / wLenB) else: zeroVec3[T]()

  var t = T(0)
  var warmDir = zeroVec3[T]()

  for iter in 1 .. maxIter:
    result.iterations = iter
    let xfA = evalTransform(mA, t)
    let xfB = evalTransform(mB, t)
    let gjk = gjkClosestDirect(sA, xfA, sB, xfB, warmDir)

    if gjk.intersecting or gjk.distance <= targetDist:
      if iter == 1 and gjk.intersecting:
        result.status = tsOverlapping
        result.toi = T(0)
        result.normal = gjk.normal
        result.pointA = gjk.pointA
        result.pointB = gjk.pointB
        return
      result.status = tsHit
      result.toi = t
      result.normal = gjk.normal
      result.pointA = gjk.pointA
      result.pointB = gjk.pointB
      return

    let n = gjk.normal # unit vector A -> B
    warmDir = -n
    let sep = gjk.distance
    let vLin = dot(relDisp, n)

    var v0 = vLin
    var aMax = T(0)
    if wLenA > eps[T]():
      let dA = cross(n, mA.dTheta)
      let pA = mA.pos0 + mA.disp * t
      let supA = supportWorld(sA, xfA, dA, pA)
      v0 += dot(supA, dA)
      let sinA = length(cross(uA, n))
      aMax += wLenA * wLenA * rBoundA * sinA
    if wLenB > eps[T]():
      let dB = cross(mB.dTheta, n)
      let pB = mB.pos0 + mB.disp * t
      let supB = supportWorld(sB, xfB, dB, pB)
      v0 += dot(supB, dB)
      let sinB = length(cross(uB, n))
      aMax += wLenB * wLenB * rBoundB * sinB

    var dt: T
    if aMax <= eps[T]():
      if v0 <= T(0):
        result.status = tsSeparated
        result.toi = tMax
        return
      dt = (sep - targetDist * T(0.5)) / v0
    else:
      let gap = max(T(0), sep - targetDist * T(0.5))
      let disc = v0 * v0 + T(2) * aMax * gap
      if disc <= T(0):
        result.status = tsSeparated
        result.toi = tMax
        return
      if v0 >= T(0):
        dt = (T(2) * gap) / (v0 + sqrt(disc))
      else:
        dt = (-v0 + sqrt(disc)) / aMax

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

# --- 4. Post-TOI Bilateral Impact Impulse ---

type
  MiniBody[T: SomeFloat] = object
    isDynamic: bool
    pos: Vec3[T]
    rot: Quat[T]
    linVel: Vec3[T]
    angVel: Vec3[T]
    deltaPos: Vec3[T]
    deltaRotVec: Vec3[T]
    invMass: T
    invInertiaBody: Vec3[T]
    restitution: T
    friction: T
    shape: ConvexShape[T]
    ccdEnabled: bool

func worldInvInertiaAt[T: SomeFloat](b: MiniBody[T]; q: Quat[T]): Mat3[T] {.inline.} =
  if not b.isDynamic: return zeroMat3[T]()
  let r = toMat3(q)
  let d = b.invInertiaBody
  let c0 = col(r, 0) * d.x
  let c1 = col(r, 1) * d.y
  let c2 = col(r, 2) * d.z
  let rd = mat3FromColumns(c0, c1, c2)
  rd * transpose(r)

proc applyToiImpactImpulse[T: SomeFloat](
  bA, bB: var MiniBody[T];
  toi: T;
  normalAB: Vec3[T];
  pointA, pointB: Vec3[T];
  restitutionThreshold: T = T(1.0);
  applyFriction: bool = true;
) =
  let p = (pointA + pointB) * T(0.5)
  let posA = bA.pos + bA.deltaPos * toi
  let posB = bB.pos + bB.deltaPos * toi
  let qA = normalize(quatFromRotationVector(bA.deltaRotVec * toi) * bA.rot)
  let qB = normalize(quatFromRotationVector(bB.deltaRotVec * toi) * bB.rot)
  let rA = p - posA
  let rB = p - posB
  let invIA = worldInvInertiaAt(bA, qA)
  let invIB = worldInvInertiaAt(bB, qB)

  let vA = bA.linVel + cross(bA.angVel, rA)
  let vB = bB.linVel + cross(bB.angVel, rB)
  let vRel = vB - vA
  let vn = dot(vRel, normalAB)
  if vn >= T(0): return

  let rnA = cross(rA, normalAB)
  let rnB = cross(rB, normalAB)
  let kN = bA.invMass + bB.invMass +
           dot(normalAB, cross(invIA * rnA, rA)) +
           dot(normalAB, cross(invIB * rnB, rB))
  if kN <= eps[T](): return

  let e = if -vn > restitutionThreshold: max(bA.restitution, bB.restitution) else: T(0)
  let jn = -(T(1) + e) * vn / kN
  let impN = normalAB * jn

  if bA.isDynamic:
    bA.linVel = bA.linVel - impN * bA.invMass
    bA.angVel = bA.angVel - invIA * cross(rA, impN)
  if bB.isDynamic:
    bB.linVel = bB.linVel + impN * bB.invMass
    bB.angVel = bB.angVel + invIB * cross(rB, impN)

  if applyFriction:
    let mu = sqrt(max(T(0), bA.friction * bB.friction))
    if mu > T(0):
      let vA2 = bA.linVel + cross(bA.angVel, rA)
      let vB2 = bB.linVel + cross(bB.angVel, rB)
      let vRel2 = vB2 - vA2
      let vTan = vRel2 - normalAB * dot(vRel2, normalAB)
      let (tDir, ok) = tryNormalize(vTan)
      if ok:
        let vt = dot(vRel2, tDir)
        let rtA = cross(rA, tDir)
        let rtB = cross(rB, tDir)
        let kT = bA.invMass + bB.invMass +
                 dot(tDir, cross(invIA * rtA, rA)) +
                 dot(tDir, cross(invIB * rtB, rB))
        if kT > eps[T]():
          let jt = clamp(-vt / kT, -mu * jn, mu * jn)
          let impT = tDir * jt
          if bA.isDynamic:
            bA.linVel = bA.linVel - impT * bA.invMass
            bA.angVel = bA.angVel - invIA * cross(rA, impT)
          if bB.isDynamic:
            bB.linVel = bB.linVel + impT * bB.invMass
            bB.angVel = bB.angVel + invIB * cross(rB, impT)

proc totalLinMom[T: SomeFloat](b: MiniBody[T]): Vec3[T] =
  if not b.isDynamic: zeroVec3[T]() else: b.linVel * (T(1) / b.invMass)

proc totalAngMom[T: SomeFloat](b: MiniBody[T]; toi: T): Vec3[T] =
  if not b.isDynamic: return zeroVec3[T]()
  let pos = b.pos + b.deltaPos * toi
  let q = normalize(quatFromRotationVector(b.deltaRotVec * toi) * b.rot)
  let r = toMat3(q)
  let ib = vec3(T(1) / b.invInertiaBody.x, T(1) / b.invInertiaBody.y, T(1) / b.invInertiaBody.z)
  let wBody = rotate(conj(q), b.angVel)
  let lSpin = rotate(q, vec3(ib.x * wBody.x, ib.y * wBody.y, ib.z * wBody.z))
  cross(pos, b.linVel * (T(1) / b.invMass)) + lSpin

proc kineticEnergy[T: SomeFloat](b: MiniBody[T]; toi: T): T =
  if not b.isDynamic: return T(0)
  let q = normalize(quatFromRotationVector(b.deltaRotVec * toi) * b.rot)
  let wBody = rotate(conj(q), b.angVel)
  let ib = vec3(T(1) / b.invInertiaBody.x, T(1) / b.invInertiaBody.y, T(1) / b.invInertiaBody.z)
  T(0.5) * (T(1) / b.invMass) * lengthSq(b.linVel) +
    T(0.5) * (ib.x * wBody.x * wBody.x + ib.y * wBody.y * wBody.y + ib.z * wBody.z * wBody.z)

# --- 5. Run All 6 Scenarios ---

proc runSuite[T: SomeFloat](label: string) =
  echo "============================================================"
  echo &"=== {label} (sizeof={sizeof(T)}) ==="
  let dt = T(1.0 / 60.0)
  let boxS = boxShape(vec3(T(0.5), T(0.1), T(0.1)))
  let invI = vec3(T(12.0 / (0.04 + 0.04)), T(12.0 / (1.0 + 0.04)), T(12.0 / (1.0 + 0.04)))

  # Scenario A: Head-on dynamic-dynamic tumbling boxes + impulse conservation
  for rest in [T(1.0), T(0.5), T(0.0)]:
    var bA = MiniBody[T](
      isDynamic: true, pos: vec3(T(-0.9), T(0.02), T(0)), rot: identityQuat[T](),
      linVel: vec3(T(50), T(0), T(0)), angVel: vec3(T(0), T(20), T(15)),
      deltaPos: vec3(T(50), T(0), T(0)) * dt, deltaRotVec: vec3(T(0), T(20), T(15)) * dt,
      invMass: T(1.0), invInertiaBody: invI, restitution: rest, friction: T(0.0), shape: boxS, ccdEnabled: true
    )
    var bB = MiniBody[T](
      isDynamic: true, pos: vec3(T(0.9), T(-0.02), T(0.01)), rot: quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(0.4)),
      linVel: vec3(T(-50), T(0), T(0)), angVel: vec3(T(10), T(-25), T(5)),
      deltaPos: vec3(T(-50), T(0), T(0)) * dt, deltaRotVec: vec3(T(10), T(-25), T(5)) * dt,
      invMass: T(0.5), invInertiaBody: invI * T(0.5), restitution: rest, friction: T(0.0), shape: boxS, ccdEnabled: true
    )
    let mA = RigidMotion[T](pos0: bA.pos, rot0: bA.rot, disp: bA.deltaPos, dTheta: bA.deltaRotVec, localXf: identityTransform[T]())
    let mB = RigidMotion[T](pos0: bB.pos, rot0: bB.rot, disp: bB.deltaPos, dTheta: bB.deltaRotVec, localXf: identityTransform[T]())
    let res = toiQApca(bA.shape, mA, bB.shape, mB)
    doAssert res.status == tsHit
    let pBefore = totalLinMom(bA) + totalLinMom(bB)
    let lBefore = totalAngMom(bA, res.toi) + totalAngMom(bB, res.toi)
    let keBefore = kineticEnergy(bA, res.toi) + kineticEnergy(bB, res.toi)
    applyToiImpactImpulse(bA, bB, res.toi, res.normal, res.pointA, res.pointB, T(1.0), false)
    let pAfter = totalLinMom(bA) + totalLinMom(bB)
    let lAfter = totalAngMom(bA, res.toi) + totalAngMom(bB, res.toi)
    let keAfter = kineticEnergy(bA, res.toi) + kineticEnergy(bB, res.toi)
    # Verify post-clamp separation at exact toi
    let postGjk = gjkClosestDirect(bA.shape, evalTransform(mA, res.toi), bB.shape, evalTransform(mB, res.toi))
    echo &"[A e={rest:.1f}] toi={res.toi:.6f} iters={res.iterations} postInter={postGjk.intersecting} postDist={postGjk.distance:.2e} |dP|={length(pAfter-pBefore):.2e} |dL|={length(lAfter-lBefore):.2e} dKE={keAfter-keBefore:.4e}"

  # Scenario B: 3-body chain (A stops B at t~0.25; C would miss unclamped B, hits clamped B!)
  block:
    let unitBox = boxShape(vec3(T(0.25), T(0.25), T(0.25)))
    # A static wall at x=0; B moves from x=0.5 to x=-1.5 (hits wall at t=0.125, stops at x=0.25)
    # C moves from (x=0.25, y=1.5) down to (x=0.25, y=-0.5) — misses unclamped B (which is at x=-0.75 at t=0.625),
    # but HITS clamped B stopped at x=0.25!
    let mWall = RigidMotion[T](pos0: vec3(T(-0.25), T(0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    let mB = RigidMotion[T](pos0: vec3(T(0.5), T(0), T(0)), rot0: identityQuat[T](), disp: vec3(T(-2.0), T(0), T(0)), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    let mC = RigidMotion[T](pos0: vec3(T(0.25), T(1.5), T(0)), rot0: identityQuat[T](), disp: vec3(T(0), T(-2.0), T(0)), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    let rBW = toiQApca(unitBox, mB, unitBox, mWall)
    let rCB_pass1 = toiQApca(unitBox, mC, unitBox, mB)
    # Clamp B to rBW.toi, then re-sweep C against clamped B!
    let mB_clamped = RigidMotion[T](pos0: mB.pos0, rot0: mB.rot0, disp: mB.disp * rBW.toi, dTheta: mB.dTheta * rBW.toi, localXf: identityTransform[T]())
    # Note: after t = rBW.toi, B is stationary at pos0 + disp*rBW.toi!
    let mB_stopped = RigidMotion[T](pos0: mB.pos0 + mB.disp * rBW.toi, rot0: mB.rot0, disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    let rCB_pass2 = toiQApca(unitBox, mC, unitBox, mB_stopped)
    echo &"[B 3-body chain] B-vs-Wall={rBW.status}@{rBW.toi:.4f} | Pass1 C-vs-unclamped-B={rCB_pass1.status} | Pass2 C-vs-stopped-B={rCB_pass2.status}@{rCB_pass2.toi:.4f}"

  # Scenario C: Spinning rod hitting internal edge of flat tessellated TriMesh + fixupInternalEdgeNormal
  block:
    let verts = @[
      vec3(T(-5), T(0), T(-5)), vec3(T(5), T(0), T(-5)),
      vec3(T(5), T(0), T(5)), vec3(T(-5), T(0), T(5)),
    ]
    let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]] # CCW upward (+Y)
    let mesh = buildStaticTriMesh(verts, tris)
    let rod = boxShape(vec3(T(0.8), T(0.05), T(0.05)))
    let mRod = RigidMotion[T](
      pos0: vec3(T(0), T(0.4), T(0)), rot0: identityQuat[T](),
      disp: vec3(T(0.3), T(-0.2), T(0.3)), dTheta: vec3(T(0), T(0), T(-1.4)),
      localXf: identityTransform[T]()
    )
    let swAabb = sweptRotationalAabb(rod, mRod)
    var candTris: array[64, int32]
    let nCands = queryAabbInto(mesh, swAabb, candTris)
    var bestToi = T(1)
    var bestNormal = zeroVec3[T]()
    var bestFixed = zeroVec3[T]()
    var hitTri = -1
    let mStatic = RigidMotion[T](pos0: zeroVec3[T](), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    for ci in 0 ..< nCands:
      let tid = candTris[ci]
      let tri = mesh.indices[tid]
      let ts = TriShape[T](verts: [mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]]], convexRadius: T(0))
      let r = toiQApca(rod, mRod, ts, mStatic, tMax = bestToi)
      if r.status == tsHit and r.toi < bestToi:
        bestToi = r.toi
        # r.normal points rod -> tri (downward); tri normal points +Y
        let triN = mesh.faceNormals[tid]
        let rawUp = -r.normal
        # Determine Voronoi region of pointB on triangle for active-edge fixup
        let fixedUp = fixupInternalEdgeNormal(triN, mesh.activeEdges[tid], rawUp, 1) # test edge 0 (internal diagonal)
        bestNormal = rawUp
        bestFixed = fixedUp
        hitTri = int(tid)
    echo &"[C TriMesh] cands={nCands} hitTri={hitTri} toi={bestToi:.5f} rawUp=({bestNormal.x:.4f},{bestNormal.y:.4f},{bestNormal.z:.4f}) fixedUp=({bestFixed.x:.4f},{bestFixed.y:.4f},{bestFixed.z:.4f})"

  # Helper: classify Voronoi region of point p on triangle (a, b, c) for Jolt ActiveEdges fixup
  func classifyTriRegion[T: SomeFloat](p, a, b, c: Vec3[T]; edgeTol: T = T(1e-3)): int =
    let ab = b - a
    let ac = c - a
    let ap = p - a
    let d00 = dot(ab, ab)
    let d01 = dot(ab, ac)
    let d11 = dot(ac, ac)
    let d20 = dot(ap, ab)
    let d21 = dot(ap, ac)
    let denom = d00 * d11 - d01 * d01
    if abs(denom) <= eps[T]() * eps[T](): return 0
    let invD = T(1) / denom
    let v = (d11 * d20 - d01 * d21) * invD
    let w = (d00 * d21 - d01 * d20) * invD
    let u = T(1) - v - w
    let onU0 = u <= edgeTol
    let onV0 = v <= edgeTol
    let onW0 = w <= edgeTol
    if onV0 and onW0: return 4 # v0
    if onU0 and onW0: return 5 # v1
    if onU0 and onV0: return 6 # v2
    if onW0: return 1          # edge01
    if onU0: return 2          # edge12
    if onV0: return 3          # edge20
    0                          # interior face

  # Scenario D: Resting-contact box sliding fast across flat TriMesh (both tri 1 overlapping & tri 0 seam!)
  block:
    let verts = @[
      vec3(T(-10), T(0), T(-10)), vec3(T(10), T(0), T(-10)),
      vec3(T(10), T(0), T(10)), vec3(T(-10), T(0), T(10)),
    ]
    let tris = @[[0'i32, 2'i32, 1'i32], [0'i32, 3'i32, 2'i32]]
    let mesh = buildStaticTriMesh(verts, tris)
    let slider = boxShape(vec3(T(0.25), T(0.25), T(0.25)))
    # Touching/overlapping floor by 1mm at y=0.249
    let mSlide = RigidMotion[T](
      pos0: vec3(T(-1.0), T(0.249), T(0)), rot0: identityQuat[T](),
      disp: vec3(T(2.0), T(0), T(0)), dTheta: zeroVec3[T](),
      localXf: identityTransform[T]()
    )
    let mStatic = RigidMotion[T](pos0: zeroVec3[T](), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    var ghostRejected = 0
    var validHits = 0
    for tid in 0 ..< mesh.indices.len:
      let tri = mesh.indices[tid]
      let ts = TriShape[T](verts: [mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]]], convexRadius: T(0))
      let r = toiQApca(slider, mSlide, ts, mStatic)
      if r.status == tsHit:
        let reg = classifyTriRegion(r.pointB, ts.verts[0], ts.verts[1], ts.verts[2])
        let fixedUp = fixupInternalEdgeNormal(mesh.faceNormals[tid], mesh.activeEdges[tid], -r.normal, reg)
        let fixedAB = -fixedUp
        let vn = dot(zeroVec3[T]() - mSlide.disp, fixedAB)
        if vn >= -T(1e-4):
          inc ghostRejected
        else:
          inc validHits
    echo &"[D Resting slide across seam] validHits={validHits} ghostRejected={ghostRejected} (0 validHits -> slides freely across internal seam!)"

  # Scenario E: Spinning Compound T-bar vs static box & HeightField
  block:
    let c0 = compoundChildInput(boxShape(vec3(T(0.05), T(0.5), T(0.05))), identityTransform[T](), T(1))
    let c1 = compoundChildInput(boxShape(vec3(T(0.6), T(0.05), T(0.05))), transform(identityQuat[T](), vec3(T(0), T(0.5), T(0))), T(1))
    let built = buildCompoundShape([c0, c1])
    let cmp = built.compound
    let mCmp = RigidMotion[T](
      pos0: vec3(T(0), T(1.0), T(0)), rot0: identityQuat[T](),
      disp: vec3(T(0), T(-0.2), T(0)), dTheta: vec3(T(0), T(0), T(2.0)),
      localXf: identityTransform[T]()
    )
    # Static wall at x=-0.55
    let wall = boxShape(vec3(T(0.05), T(1.0), T(0.5)))
    let mWall = RigidMotion[T](pos0: vec3(T(-0.65), T(1.0), T(0)), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    var bestToi = T(1)
    var hitChild = -1
    for ci in 0 ..< cmp.children.len:
      var mChild = mCmp
      mChild.localXf = cmp.children[ci].localXf
      let r = toiQApca(cmp.children[ci].shape, mChild, wall, mWall, tMax = bestToi)
      if r.status == tsHit and r.toi < bestToi:
        bestToi = r.toi
        hitChild = ci
    echo &"[E Compound T-bar vs Wall] hitChild={hitChild} toi={bestToi:.5f}"

    # HeightField sweep
    var heights = newSeq[T](9 * 9)
    for z in 0 ..< 9:
      for x in 0 ..< 9:
        heights[z * 9 + x] = T(0.2) * sin(T(x) * T(0.5))
    let hf = initHeightField(9'i32, 9'i32, T(1.0), T(1.0), heights, vec3(T(-4), T(0), T(-4)))
    let mCmpHf = RigidMotion[T](
      pos0: vec3(T(0), T(0.85), T(0)), rot0: identityQuat[T](),
      disp: vec3(T(0), T(-0.5), T(0)), dTheta: vec3(T(1.5), T(0), T(1.0)),
      localXf: identityTransform[T]()
    )
    let mStatic = RigidMotion[T](pos0: zeroVec3[T](), rot0: identityQuat[T](), disp: zeroVec3[T](), dTheta: zeroVec3[T](), localXf: identityTransform[T]())
    var hfBest = T(1)
    var hfTests = 0
    for ci in 0 ..< cmp.children.len:
      var mChild = mCmpHf
      mChild.localXf = cmp.children[ci].localXf
      let sw = sweptRotationalAabb(cmp.children[ci].shape, mChild)
      let cr = queryAabbCells(hf, sw)
      if cr.valid:
        for cz in cr.minCz .. cr.maxCz:
          for cx in cr.minCx .. cr.maxCx:
            for uIdx in 0 .. 1:
              let tri = cellTriangles(hf, cx, cz, uIdx == 1)
              let ts = TriShape[T](verts: tri, convexRadius: T(0))
              inc hfTests
              let r = toiQApca(cmp.children[ci].shape, mChild, ts, mStatic, tMax = hfBest)
              if r.status == tsHit and r.toi < hfBest:
                hfBest = r.toi
    echo &"[E Compound T-bar vs HeightField] hfTests={hfTests} bestToi={hfBest:.5f}"

  # Scenario F: Zero-allocation & throughput benchmark (500 bilateral queries)
  block:
    let mA = RigidMotion[T](pos0: vec3(T(-0.9), T(0.02), T(0)), rot0: identityQuat[T](), disp: vec3(T(0.85), T(0), T(0)), dTheta: vec3(T(0), T(0.4), T(0.3)), localXf: identityTransform[T]())
    let mB = RigidMotion[T](pos0: vec3(T(0.9), T(-0.02), T(0.01)), rot0: identityQuat[T](), disp: vec3(T(-0.85), T(0), T(0)), dTheta: vec3(T(0.2), T(-0.5), T(0.1)), localXf: identityTransform[T]())
    # Warmup
    discard toiQApca(boxS, mA, boxS, mB)
    let memBefore = getOccupiedMem()
    let t0 = getMonoTime()
    var sumToi = T(0)
    for k in 0 ..< 500:
      let r = toiQApca(boxS, mA, boxS, mB)
      sumToi += r.toi
    let t1 = getMonoTime()
    let memAfter = getOccupiedMem()
    let usPerQuery = float64(inNanoseconds(t1 - t0)) / 500_000.0
    echo &"[F Zero-Alloc & Speed] 500 bilateral Q-APCA: {usPerQuery:.2f} us/query | memDelta={memAfter - memBefore} B | sumToi={sumToi:.2f}"

runSuite[float32]("float32")
runSuite[float64]("float64")
