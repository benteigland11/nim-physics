## 3D Contact Manifolds, Sutherland-Hodgman face clipping, and 4-point
## maximal-area manifold reduction parameterized over `T: SomeFloat`.

import ../math/[vec3, transform]

type
  ContactPoint*[T: SomeFloat] = object
    worldA*, worldB*: Vec3[T]
    localA*, localB*: Vec3[T]
    penetration*: T
    featureId*: uint64
    normalImpulse*, tangentImpulse1*, tangentImpulse2*: T

  ContactManifold*[T: SomeFloat] = object
    normal*: Vec3[T] ## Unit vector pointing from A to B
    points*: array[4, ContactPoint[T]]
    count*: int

  ClipVertex*[T: SomeFloat] = object
    point*: Vec3[T]
    featureId*: uint64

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
  poly: openArray[ClipVertex[T]];
  planeNormal: Vec3[T];
  planeOffset: T;
  clipEdgeId: uint8;
): seq[ClipVertex[T]] =
  ## Sutherland-Hodgman polygon clip retaining the half-space
  ## `dot(planeNormal, p) <= planeOffset`.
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
      result.add(ClipVertex[T](point: p, featureId: setOutEdge(prev.featureId, clipEdgeId)))
    elif not prevIn and curIn:
      let denom = prevDist - curDist
      let alpha = if abs(denom) > T(0): clamp(prevDist / denom, T(0), T(1)) else: T(0)
      let p = prev.point + (cur.point - prev.point) * alpha
      result.add(ClipVertex[T](point: p, featureId: setInEdge(cur.featureId, clipEdgeId)))
      result.add(cur)

    prev = cur
    prevDist = curDist

func reduceManifoldTo4*[T: SomeFloat](
  pts: openArray[Vec3[T]];
  depths: openArray[T];
  normal: Vec3[T];
): seq[int] =
  ## Reduces a candidate contact set to at most 4 indices:
  ## 1. Deepest point `i0`
  ## 2. Farthest tangential point `i1` from `i0`
  ## 3. Point `i2` maximizing triangle area `(i0, i1, i2)`
  ## 4. Point `i3` maximizing convex quad area with `(i0, i1, i2)`
  let n = pts.len
  if n <= 4:
    result = newSeq[int](n)
    for i in 0 ..< n:
      result[i] = i
    return

  # 1. Deepest point
  var i0 = 0
  var bestDepth = depths[0]
  for i in 1 ..< n:
    if depths[i] > bestDepth:
      bestDepth = depths[i]
      i0 = i

  # 2. Farthest tangential point from i0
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

  # 3. Maximize triangle area (i0, i1, i2) projected onto contact plane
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

  if i2 < 0:
    return @[i0, i1]

  # Order (a, b, c) so signed area with normal is positive (CCW around normal).
  var aIdx = i0
  var bIdx = i1
  var cIdx = i2
  if bestSignedArea < T(0):
    swap(bIdx, cIdx)

  # 4. Pick i3 maximizing extra area outside one of the three triangle edges.
  var i3 = -1
  var bestExtra = T(-1)
  let pa = pts[aIdx]
  let pb = pts[bIdx]
  let pc = pts[cIdx]
  for i in 0 ..< n:
    if i == aIdx or i == bIdx or i == cIdx: continue
    let p = pts[i]
    # Negative signed area of (edge_start, edge_end, p) means p lies outside that CCW edge.
    let areaAB = -dot(cross(pb - pa, p - pa), normal)
    let areaBC = -dot(cross(pc - pb, p - pb), normal)
    let areaCA = -dot(cross(pa - pc, p - pc), normal)
    let extra = max(areaAB, max(areaBC, areaCA))
    if extra > bestExtra:
      bestExtra = extra
      i3 = i

  if i3 < 0:
    return @[i0, i1, i2]
  @[i0, i1, i2, i3]

func clipFacesToManifold*[T: SomeFloat](
  refVerts: openArray[Vec3[T]];
  incVerts: openArray[Vec3[T]];
  refNormal: Vec3[T];
  xfA, xfB: Transform[T];
  refFaceId, incFaceId: uint8;
  maxDist: T = T(0);
  flipNormal: bool = false;
): ContactManifold[T] =
  ## Clips incident polygon `incVerts` against the side planes of CCW reference
  ## polygon `refVerts` (whose outward face normal is `refNormal`), keeps points
  ## with signed height `<= maxDist`, and reduces to <= 4 contact points.
  ## If `flipNormal` is false, `refVerts` belongs to A and `manifold.normal = refNormal`.
  ## If `flipNormal` is true, `refVerts` belongs to B and `manifold.normal = -refNormal`.
  result = ContactManifold[T](
    normal: if flipNormal: -refNormal else: refNormal,
    count: 0,
  )
  if refVerts.len < 3 or incVerts.len == 0:
    return

  var poly = newSeq[ClipVertex[T]](incVerts.len)
  for i in 0 ..< incVerts.len:
    poly[i] = ClipVertex[T](
      point: incVerts[i],
      featureId: packFeatureId(refFaceId, incFaceId, uint8(i), uint8(i)),
    )

  for i in 0 ..< refVerts.len:
    let v0 = refVerts[i]
    let v1 = refVerts[(i + 1) mod refVerts.len]
    let sideNormal = normalizeSafe(cross(v1 - v0, refNormal))
    if lengthSq(sideNormal) == T(0):
      continue
    let offset = dot(sideNormal, v0)
    poly = clipPolygonAgainstPlane(poly, sideNormal, offset, uint8(i))
    if poly.len == 0:
      return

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

  if keptPts.len == 0:
    return

  let chosen = reduceManifoldTo4(keptPts, keptDepths, result.normal)
  let invA = inverse(xfA)
  let invB = inverse(xfB)

  result.count = min(4, chosen.len)
  for k in 0 ..< result.count:
    let idx = chosen[k]
    let incPt = keptPts[idx]
    let depth = keptDepths[idx]
    # Project incident point back onto reference plane along refNormal.
    let refPt = incPt + refNormal * depth
    let (wA, wB) =
      if not flipNormal:
        (refPt, incPt)
      else:
        (incPt, refPt)
    result.points[k] = ContactPoint[T](
      worldA: wA,
      worldB: wB,
      localA: transformPoint(invA, wA),
      localB: transformPoint(invB, wB),
      penetration: depth,
      featureId: keptFids[idx],
    )
