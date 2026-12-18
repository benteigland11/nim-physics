## Self-contained generic 3D Sutherland-Hodgman polygon face clipping,
## 4-point maximal-area contact manifold reduction, and normal-cone
## multi-manifold clustering parameterized over `T: SomeFloat`.
##
## v1.1.0 adds zero-allocation `*Into` procedures (`clipPolygonAgainstPlaneInto`,
## `reduceManifoldTo4Into`, `clusterContactsByNormalInto`) for real-time
## multi-triangle terrain & mesh narrowphase.

import std/math

const
  MaxClipVerts3D* = 32
  MaxNormalClusters3D* = 4
  MaxClusterRawContacts3D* = 128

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

  RawClusterContact3D*[T: SomeFloat] = object
    pointRef*: Vec3[T]
    pointInc*: Vec3[T]
    normal*: Vec3[T]
    penetration*: T
    featureId*: uint64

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

func clipPolygonAgainstPlaneInto*[T: SomeFloat](
  poly: openArray[ClipVertex3D[T]];
  planeNormal: Vec3[T];
  planeOffset: T;
  clipEdgeId: uint8;
  dst: var openArray[ClipVertex3D[T]];
): int {.gcsafe.} =
  ## Zero-allocation Sutherland-Hodgman polygon clip retaining the half-space
  ## `dot(planeNormal, p) <= planeOffset`. Returns number of output vertices.
  if poly.len == 0 or dst.len == 0:
    return 0
  var count = 0
  var prev = poly[^1]
  var prevDist = dot(planeNormal, prev.point) - planeOffset
  for i in 0 ..< poly.len:
    let cur = poly[i]
    let curDist = dot(planeNormal, cur.point) - planeOffset
    let prevIn = prevDist <= T(0)
    let curIn = curDist <= T(0)
    if prevIn and curIn:
      if count < dst.len:
        dst[count] = cur
        inc count
    elif prevIn and not curIn:
      let denom = prevDist - curDist
      let alpha = if abs(denom) > T(0): clamp(prevDist / denom, T(0), T(1)) else: T(0)
      let p = prev.point + (cur.point - prev.point) * alpha
      if count < dst.len:
        dst[count] = ClipVertex3D[T](point: p, featureId: setOutEdge(prev.featureId, clipEdgeId))
        inc count
    elif not prevIn and curIn:
      let denom = prevDist - curDist
      let alpha = if abs(denom) > T(0): clamp(prevDist / denom, T(0), T(1)) else: T(0)
      let p = prev.point + (cur.point - prev.point) * alpha
      if count < dst.len:
        dst[count] = ClipVertex3D[T](point: p, featureId: setInEdge(cur.featureId, clipEdgeId))
        inc count
      if count < dst.len:
        dst[count] = cur
        inc count
    prev = cur
    prevDist = curDist
  count

func clipPolygonAgainstPlane*[T: SomeFloat](
  poly: openArray[ClipVertex3D[T]];
  planeNormal: Vec3[T];
  planeOffset: T;
  clipEdgeId: uint8;
): seq[ClipVertex3D[T]] =
  var buf: array[MaxClipVerts3D, ClipVertex3D[T]]
  let n = clipPolygonAgainstPlaneInto(poly, planeNormal, planeOffset, clipEdgeId, buf)
  result = newSeq[ClipVertex3D[T]](n)
  for i in 0 ..< n:
    result[i] = buf[i]

func reduceManifoldTo4Into*[T: SomeFloat](
  pts: openArray[Vec3[T]];
  depths: openArray[T];
  normal: Vec3[T];
  chosen: var array[4, int];
): int {.gcsafe.} =
  ## Zero-allocation reduction of a candidate contact set to at most 4 indices:
  ## 1. Deepest point `i0`
  ## 2. Farthest tangential point `i1` from `i0`
  ## 3. Point `i2` maximizing triangle area `(i0, i1, i2)`
  ## 4. Point `i3` maximizing convex quad area with `(i0, i1, i2)`
  let n = pts.len
  if n == 0:
    return 0
  if n <= 4:
    for i in 0 ..< n:
      chosen[i] = i
    return n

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

  if i2 < 0:
    chosen[0] = i0
    chosen[1] = i1
    return 2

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

  if i3 < 0:
    chosen[0] = i0
    chosen[1] = i1
    chosen[2] = i2
    return 3

  chosen[0] = i0
  chosen[1] = i1
  chosen[2] = i2
  chosen[3] = i3
  4

func reduceManifoldTo4*[T: SomeFloat](
  pts: openArray[Vec3[T]];
  depths: openArray[T];
  normal: Vec3[T];
): seq[int] =
  var chosen: array[4, int]
  let k = reduceManifoldTo4Into(pts, depths, normal, chosen)
  result = newSeq[int](k)
  for i in 0 ..< k:
    result[i] = chosen[i]

func lexLessVec3[T: SomeFloat](a, b: Vec3[T]): bool {.inline.} =
  if a.x != b.x: return a.x < b.x
  if a.y != b.y: return a.y < b.y
  a.z < b.z

func clusterContactsByNormalInto*[T: SomeFloat](
  raw: openArray[RawClusterContact3D[T]];
  outManifolds: var openArray[ContactManifold3D[T]];
  cosThreshold: T = T(0.9659258262890683); ## cos(15 deg)
): int {.gcsafe.} =
  ## Zero-allocation normal-cone clustering of raw contacts into at most
  ## `min(MaxNormalClusters3D, outManifolds.len)` 4-point manifolds.
  ##
  ## Clusters are seeded greedily by deepest unassigned contact, assigned when
  ## `dot(c.normal, seedNormal) >= cosThreshold`, reduced to <= 4 points via
  ## `reduceManifoldTo4Into`, and sorted lexicographically by
  ## `(normal.x, normal.y, normal.z)` for deterministic cluster ordering.
  let nRaw = min(raw.len, MaxClusterRawContacts3D)
  let maxClusters = min(MaxNormalClusters3D, outManifolds.len)
  if nRaw == 0 or maxClusters <= 0:
    return 0

  var assigned: array[MaxClusterRawContacts3D, int8]
  for i in 0 ..< nRaw:
    assigned[i] = -1'i8

  var clusterCount = 0
  var clusterPts: array[MaxClusterRawContacts3D, Vec3[T]]
  var clusterDepths: array[MaxClusterRawContacts3D, T]
  var clusterIndices: array[MaxClusterRawContacts3D, int]
  var chosen: array[4, int]

  while clusterCount < maxClusters:
    # Find deepest unassigned contact as cluster seed
    var seedIdx = -1
    var bestDepth = T(-1e30)
    for i in 0 ..< nRaw:
      if assigned[i] < 0'i8:
        if seedIdx < 0 or raw[i].penetration > bestDepth:
          bestDepth = raw[i].penetration
          seedIdx = i
    if seedIdx < 0:
      break

    let seedNormal = raw[seedIdx].normal
    var memberCount = 0
    var sumNormal = vec3(T(0), T(0), T(0))

    for i in 0 ..< nRaw:
      if assigned[i] < 0'i8 and dot(raw[i].normal, seedNormal) >= cosThreshold:
        assigned[i] = int8(clusterCount)
        clusterIndices[memberCount] = i
        clusterPts[memberCount] = raw[i].pointInc
        clusterDepths[memberCount] = raw[i].penetration
        sumNormal = sumNormal + raw[i].normal
        inc memberCount

    if memberCount == 0:
      break

    let avgNormal = normalizeSafe(sumNormal)
    let mNormal = if lengthSq(avgNormal) > T(0): avgNormal else: seedNormal
    let nChosen = reduceManifoldTo4Into(
      clusterPts.toOpenArray(0, memberCount - 1),
      clusterDepths.toOpenArray(0, memberCount - 1),
      mNormal,
      chosen,
    )

    var m = ContactManifold3D[T](normal: mNormal, count: nChosen)
    for k in 0 ..< nChosen:
      let rIdx = clusterIndices[chosen[k]]
      let c = raw[rIdx]
      m.points[k] = ReducedContact3D[T](
        pointRef: c.pointRef,
        pointInc: c.pointInc,
        penetration: c.penetration,
        featureId: c.featureId,
      )
    outManifolds[clusterCount] = m
    inc clusterCount

  # Insertion-sort output manifolds lexicographically by (normal.x, normal.y, normal.z)
  for i in 1 ..< clusterCount:
    let key = outManifolds[i]
    var j = i - 1
    while j >= 0 and lexLessVec3(key.normal, outManifolds[j].normal):
      outManifolds[j + 1] = outManifolds[j]
      dec j
    outManifolds[j + 1] = key

  clusterCount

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

  var bufA: array[MaxClipVerts3D, ClipVertex3D[T]]
  var bufB: array[MaxClipVerts3D, ClipVertex3D[T]]
  var nPoly = min(incVerts.len, MaxClipVerts3D)
  for i in 0 ..< nPoly:
    bufA[i] = ClipVertex3D[T](
      point: incVerts[i],
      featureId: packFeatureId(refFaceId, incFaceId, uint8(i), uint8(i)),
    )

  for i in 0 ..< refVerts.len:
    let v0 = refVerts[i]
    let v1 = refVerts[(i + 1) mod refVerts.len]
    let sideNormal = normalizeSafe(cross(v1 - v0, refNormal))
    if lengthSq(sideNormal) == T(0): continue
    let nOut = clipPolygonAgainstPlaneInto(
      bufA.toOpenArray(0, nPoly - 1),
      sideNormal,
      dot(sideNormal, v0),
      uint8(i),
      bufB,
    )
    if nOut == 0: return
    for k in 0 ..< nOut:
      bufA[k] = bufB[k]
    nPoly = nOut

  let refOrigin = refVerts[0]
  var keptPts: array[MaxClipVerts3D, Vec3[T]]
  var keptDepths: array[MaxClipVerts3D, T]
  var keptFids: array[MaxClipVerts3D, uint64]
  var nKept = 0
  for i in 0 ..< nPoly:
    let cv = bufA[i]
    let dist = dot(cv.point - refOrigin, refNormal)
    if dist <= maxDist and nKept < MaxClipVerts3D:
      keptPts[nKept] = cv.point
      keptDepths[nKept] = -dist
      keptFids[nKept] = cv.featureId
      inc nKept

  if nKept == 0: return

  var chosen: array[4, int]
  let nChosen = reduceManifoldTo4Into(
    keptPts.toOpenArray(0, nKept - 1),
    keptDepths.toOpenArray(0, nKept - 1),
    refNormal,
    chosen,
  )
  result.count = min(4, nChosen)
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
