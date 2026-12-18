## Self-contained generic 3D Sutherland-Hodgman polygon face clipping and
## 4-point maximal-area contact manifold reduction parameterized over `T: SomeFloat`.

import std/math

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  ClipVertex3D*[T: SomeFloat] = object
    point*: Vec3[T]
    featureId*: uint64

  ReducedContact3D*[T: SomeFloat] = object
    pointRef*: Vec3[T]
    pointInc*: Vec3[T]
    penetration*: T
    featureId*: uint64

  ContactManifold3D*[T: SomeFloat] = object
    normal*: Vec3[T]
    points*: array[4, ReducedContact3D[T]]
    count*: int

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func `+`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x + b.x, y: a.y + b.y, z: a.z + b.z)

func `-`*[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: a.x - b.x, y: a.y - b.y, z: a.z - b.z)

func `-`*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  Vec3[T](x: -v.x, y: -v.y, z: -v.z)

func `*`*[T: SomeFloat](v: Vec3[T]; s: T): Vec3[T] {.inline.} =
  Vec3[T](x: v.x * s, y: v.y * s, z: v.z * s)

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

func normalizeSafe*[T: SomeFloat](v: Vec3[T]): Vec3[T] {.inline.} =
  let sq = lengthSq(v)
  if sq <= T(0): return vec3(T(0), T(0), T(0))
  let inv = T(1) / sqrt(sq)
  v * inv

func packFeatureId*(refFace, incFace, inEdge, outEdge: uint8): uint64 {.inline.} =
  uint64(refFace) or
  (uint64(incFace) shl 8) or
  (uint64(inEdge) shl 16) or
  (uint64(outEdge) shl 24)

func setInEdge(fid: uint64; edgeId: uint8): uint64 {.inline.} =
  (fid and not (0xff'u64 shl 16)) or (uint64(edgeId) shl 16)

func setOutEdge(fid: uint64; edgeId: uint8): uint64 {.inline.} =
  (fid and not (0xff'u64 shl 24)) or (uint64(edgeId) shl 24)

func clipPolygonAgainstPlane*[T: SomeFloat](
  poly: openArray[ClipVertex3D[T]];
  planeNormal: Vec3[T];
  planeOffset: T;
  clipEdgeId: uint8;
): seq[ClipVertex3D[T]] =
  result = @[]
  if poly.len == 0:
    return
  var prev = poly[^1]
  var prevDist = dot(planeNormal, prev.point) - planeOffset
  for i in 0 ..< poly.len:
    let cur = poly[i]
    let curDist = dot(planeNormal, cur.point) - planeOffset
    let prevIn = prevDist <= T(0)
    let curIn = curDist <= T(0)
    if prevIn and curIn:
      result.add(cur)
    elif prevIn and not curIn:
      let denom = prevDist - curDist
      let alpha = if abs(denom) > T(0): clamp(prevDist / denom, T(0), T(1)) else: T(0)
      let p = prev.point + (cur.point - prev.point) * alpha
      result.add(ClipVertex3D[T](point: p, featureId: setOutEdge(prev.featureId, clipEdgeId)))
    elif not prevIn and curIn:
      let denom = prevDist - curDist
      let alpha = if abs(denom) > T(0): clamp(prevDist / denom, T(0), T(1)) else: T(0)
      let p = prev.point + (cur.point - prev.point) * alpha
      result.add(ClipVertex3D[T](point: p, featureId: setInEdge(cur.featureId, clipEdgeId)))
      result.add(cur)
    prev = cur
    prevDist = curDist

func reduceManifoldTo4*[T: SomeFloat](
  pts: openArray[Vec3[T]];
  depths: openArray[T];
  normal: Vec3[T];
): seq[int] =
  let n = pts.len
  if n <= 4:
    result = newSeq[int](n)
    for i in 0 ..< n: result[i] = i
    return

  var i0 = 0
  var bestDepth = depths[0]
  for i in 1 ..< n:
    if depths[i] > bestDepth:
      bestDepth = depths[i]
      i0 = i

  var i1 = if i0 == 0: 1 else: 0
  var bestDistSq = T(-1)
  for i in 0 ..< n:
    if i == i0: continue
    let d = pts[i] - pts[i0]
    let dTan = d - normal * dot(d, normal)
    let sq = lengthSq(dTan)
    if sq > bestDistSq:
      bestDistSq = sq
      i1 = i

  var i2 = -1
  var bestSignedArea = T(0)
  var bestAbsArea = T(-1)
  let e01 = pts[i1] - pts[i0]
  for i in 0 ..< n:
    if i == i0 or i == i1: continue
    let area = dot(cross(e01, pts[i] - pts[i0]), normal)
    let a = abs(area)
    if a > bestAbsArea:
      bestAbsArea = a
      bestSignedArea = area
      i2 = i

  if i2 < 0: return @[i0, i1]

  var aIdx = i0
  var bIdx = i1
  var cIdx = i2
  if bestSignedArea < T(0): swap(bIdx, cIdx)

  var i3 = -1
  var bestExtra = T(-1)
  let pa = pts[aIdx]
  let pb = pts[bIdx]
  let pc = pts[cIdx]
  for i in 0 ..< n:
    if i == aIdx or i == bIdx or i == cIdx: continue
    let p = pts[i]
    let areaAB = -dot(cross(pb - pa, p - pa), normal)
    let areaBC = -dot(cross(pc - pb, p - pb), normal)
    let areaCA = -dot(cross(pa - pc, p - pc), normal)
    let extra = max(areaAB, max(areaBC, areaCA))
    if extra > bestExtra:
      bestExtra = extra
      i3 = i

  if i3 < 0: return @[i0, i1, i2]
  @[i0, i1, i2, i3]

func clipFacesToManifold3D*[T: SomeFloat](
  refVerts: openArray[Vec3[T]];
  incVerts: openArray[Vec3[T]];
  refNormal: Vec3[T];
  refFaceId, incFaceId: uint8;
  maxDist: T = T(0);
): ContactManifold3D[T] =
  result = ContactManifold3D[T](normal: refNormal, count: 0)
  if refVerts.len < 3 or incVerts.len == 0:
    return

  var poly = newSeq[ClipVertex3D[T]](incVerts.len)
  for i in 0 ..< incVerts.len:
    poly[i] = ClipVertex3D[T](
      point: incVerts[i],
      featureId: packFeatureId(refFaceId, incFaceId, uint8(i), uint8(i)),
    )

  for i in 0 ..< refVerts.len:
    let v0 = refVerts[i]
    let v1 = refVerts[(i + 1) mod refVerts.len]
    let sideNormal = normalizeSafe(cross(v1 - v0, refNormal))
    if lengthSq(sideNormal) == T(0): continue
    poly = clipPolygonAgainstPlane(poly, sideNormal, dot(sideNormal, v0), uint8(i))
    if poly.len == 0: return

  let refOrigin = refVerts[0]
  var keptPts: seq[Vec3[T]] = @[]
  var keptDepths: seq[T] = @[]
  var keptFids: seq[uint64] = @[]
  for cv in poly:
    let dist = dot(cv.point - refOrigin, refNormal)
    if dist <= maxDist:
      keptPts.add(cv.point)
      keptDepths.add(-dist)
      keptFids.add(cv.featureId)

  if keptPts.len == 0: return

  let chosen = reduceManifoldTo4(keptPts, keptDepths, refNormal)
  result.count = min(4, chosen.len)
  for k in 0 ..< result.count:
    let idx = chosen[k]
    let incPt = keptPts[idx]
    let depth = keptDepths[idx]
    result.points[k] = ReducedContact3D[T](
      pointRef: incPt + refNormal * depth,
      pointInc: incPt,
      penetration: depth,
      featureId: keptFids[idx],
    )
