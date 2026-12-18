## Self-contained generic 3D flat binned-SAH Static Triangle Mesh BVH,
## Woop (2013) watertight ray-triangle intersection, and Jolt-style
## ActiveEdges internal-edge normal voiding parameterized over `T: SomeFloat`.

import std/[algorithm, math]

const
  StaticBvhLeafCapacity* = 4
  StaticBvhBins* = 12
  StaticBvhMaxStack* = 64
  ActiveEdge01* = 1'u8
  ActiveEdge12* = 2'u8
  ActiveEdge20* = 4'u8
  ActiveEdgeAll* = 7'u8

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Aabb3D*[T: SomeFloat] = object
    min*, max*: Vec3[T]

  StaticBvhNode*[T: SomeFloat] = object
    ## Packed flat node: 32 bytes for float32, 56 bytes for float64.
    bmin*: Vec3[T]
    bmax*: Vec3[T]
    leftOrFirst*: int32
    count*: int32

  TriRayHit*[T: SomeFloat] = object
    hit*: bool
    triIdx*: int32
    fraction*: T
    u*, v*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  StaticTriMesh*[T: SomeFloat] = object
    verts*: seq[Vec3[T]]
    indices*: seq[array[3, int32]]
    faceNormals*: seq[Vec3[T]]
    activeEdges*: seq[uint8]
    triOrder*: seq[int32]
    nodes*: seq[StaticBvhNode[T]]
    bounds*: Aabb3D[T]

  EdgeRecord = object
    vLo: int32
    vHi: int32
    triIdx: int32
    localEdge: uint8

  SahBin[T: SomeFloat] = object
    bmin: Vec3[T]
    bmax: Vec3[T]
    count: int32

func vec3*[T: SomeFloat](x, y, z: T): Vec3[T] {.inline.} =
  Vec3[T](x: x, y: y, z: z)

func zeroVec3*[T: SomeFloat](): Vec3[T] {.inline.} =
  Vec3[T](x: T(0), y: T(0), z: T(0))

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

func aabb3d*[T: SomeFloat](mn, mx: Vec3[T]): Aabb3D[T] {.inline.} =
  Aabb3D[T](min: mn, max: mx)

func overlaps*[T: SomeFloat](a, b: Aabb3D[T]): bool {.inline.} =
  a.min.x <= b.max.x and a.max.x >= b.min.x and
  a.min.y <= b.max.y and a.max.y >= b.min.y and
  a.min.z <= b.max.z and a.max.z >= b.min.z

func axisComp[T: SomeFloat](v: Vec3[T]; axis: int): T {.inline.} =
  case axis
  of 0: v.x
  of 1: v.y
  else: v.z

func minVec3[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(min(a.x, b.x), min(a.y, b.y), min(a.z, b.z))

func maxVec3[T: SomeFloat](a, b: Vec3[T]): Vec3[T] {.inline.} =
  vec3(max(a.x, b.x), max(a.y, b.y), max(a.z, b.z))

func boxHalfArea[T: SomeFloat](bmin, bmax: Vec3[T]): T {.inline.} =
  let d = bmax - bmin
  d.x * d.y + d.y * d.z + d.z * d.x

func emptyMin[T: SomeFloat](): Vec3[T] {.inline.} =
  let hi = T(1e30)
  vec3(hi, hi, hi)

func emptyMax[T: SomeFloat](): Vec3[T] {.inline.} =
  let lo = T(-1e30)
  vec3(lo, lo, lo)

func isEdgeActiveAgainstNeighbor*[T: SomeFloat](
  nA, nB, edgeDir: Vec3[T];
  cosActiveThreshold: T = T(0.9961946980917455);
): bool {.inline, gcsafe.} =
  let cosAngle = dot(nA, nB)
  if cosAngle >= cosActiveThreshold:
    return false
  let outA = cross(edgeDir, nA)
  dot(nB, outA) > T(0)

func computeActiveEdges[T: SomeFloat](
  verts: openArray[Vec3[T]];
  indices: openArray[array[3, int32]];
  faceNormals: openArray[Vec3[T]];
  cosActiveThreshold: T;
): seq[uint8] =
  let nTris = indices.len
  result = newSeq[uint8](nTris)
  for i in 0 ..< nTris:
    result[i] = ActiveEdgeAll
  if nTris == 0:
    return

  var edges = newSeqOfCap[EdgeRecord](nTris * 3)
  for t in 0 ..< nTris:
    let tri = indices[t]
    for e in 0 ..< 3:
      let a = tri[e]
      let b = tri[(e + 1) mod 3]
      edges.add(EdgeRecord(
        vLo: min(a, b),
        vHi: max(a, b),
        triIdx: int32(t),
        localEdge: uint8(e),
      ))

  edges.sort(func(a, b: EdgeRecord): int =
    if a.vLo != b.vLo: return cmp(a.vLo, b.vLo)
    if a.vHi != b.vHi: return cmp(a.vHi, b.vHi)
    cmp(a.triIdx, b.triIdx)
  )

  var i = 0
  while i < edges.len:
    var j = i + 1
    while j < edges.len and edges[j].vLo == edges[i].vLo and edges[j].vHi == edges[i].vHi:
      inc j
    if j - i == 2:
      let rA = edges[i]
      let rB = edges[i + 1]
      if rA.triIdx != rB.triIdx:
        let tA = int(rA.triIdx)
        let tB = int(rB.triIdx)
        let nA = faceNormals[tA]
        let nB = faceNormals[tB]
        let triA = indices[tA]
        let triB = indices[tB]
        let eA = verts[triA[(int(rA.localEdge) + 1) mod 3]] - verts[triA[int(rA.localEdge)]]
        let eB = verts[triB[(int(rB.localEdge) + 1) mod 3]] - verts[triB[int(rB.localEdge)]]
        if not isEdgeActiveAgainstNeighbor(nA, nB, eA, cosActiveThreshold):
          result[tA] = result[tA] and not (1'u8 shl rA.localEdge)
        if not isEdgeActiveAgainstNeighbor(nB, nA, eB, cosActiveThreshold):
          result[tB] = result[tB] and not (1'u8 shl rB.localEdge)
    i = j

func buildNodeRecursive[T: SomeFloat](
  nodes: var seq[StaticBvhNode[T]];
  triOrder: var seq[int32];
  triMins: openArray[Vec3[T]];
  triMaxs: openArray[Vec3[T]];
  triCents: openArray[Vec3[T]];
  nodeIdx, start, count: int;
) =
  var bmin = emptyMin[T]()
  var bmax = emptyMax[T]()
  var cmin = emptyMin[T]()
  var cmax = emptyMax[T]()
  for i in start ..< start + count:
    let tid = int(triOrder[i])
    bmin = minVec3(bmin, triMins[tid])
    bmax = maxVec3(bmax, triMaxs[tid])
    cmin = minVec3(cmin, triCents[tid])
    cmax = maxVec3(cmax, triCents[tid])

  nodes[nodeIdx].bmin = bmin
  nodes[nodeIdx].bmax = bmax

  if count <= StaticBvhLeafCapacity:
    nodes[nodeIdx].leftOrFirst = int32(start)
    nodes[nodeIdx].count = int32(count)
    return

  var bestAxis = -1
  var bestSplitBin = -1
  var bestCost = T(1e30)
  var bins: array[StaticBvhBins, SahBin[T]]
  var leftArea: array[StaticBvhBins - 1, T]
  var leftCnt: array[StaticBvhBins - 1, int32]
  var rightArea: array[StaticBvhBins - 1, T]
  var rightCnt: array[StaticBvhBins - 1, int32]

  for axis in 0 ..< 3:
    let cLo = axisComp(cmin, axis)
    let cHi = axisComp(cmax, axis)
    let extent = cHi - cLo
    if extent <= T(1e-7): continue
    for b in 0 ..< StaticBvhBins:
      bins[b].bmin = emptyMin[T]()
      bins[b].bmax = emptyMax[T]()
      bins[b].count = 0'i32
    let scale = T(StaticBvhBins) / extent
    for i in start ..< start + count:
      let tid = int(triOrder[i])
      var bIdx = int((axisComp(triCents[tid], axis) - cLo) * scale)
      if bIdx < 0: bIdx = 0
      elif bIdx >= StaticBvhBins: bIdx = StaticBvhBins - 1
      bins[bIdx].bmin = minVec3(bins[bIdx].bmin, triMins[tid])
      bins[bIdx].bmax = maxVec3(bins[bIdx].bmax, triMaxs[tid])
      inc bins[bIdx].count

    var curMin = emptyMin[T]()
    var curMax = emptyMax[T]()
    var curCnt = 0'i32
    for b in 0 ..< StaticBvhBins - 1:
      if bins[b].count > 0:
        curMin = minVec3(curMin, bins[b].bmin)
        curMax = maxVec3(curMax, bins[b].bmax)
        curCnt += bins[b].count
      leftCnt[b] = curCnt
      leftArea[b] = if curCnt > 0: boxHalfArea(curMin, curMax) else: T(0)

    curMin = emptyMin[T]()
    curMax = emptyMax[T]()
    curCnt = 0'i32
    for b in countdown(StaticBvhBins - 1, 1):
      if bins[b].count > 0:
        curMin = minVec3(curMin, bins[b].bmin)
        curMax = maxVec3(curMax, bins[b].bmax)
        curCnt += bins[b].count
      rightCnt[b - 1] = curCnt
      rightArea[b - 1] = if curCnt > 0: boxHalfArea(curMin, curMax) else: T(0)

    for s in 0 ..< StaticBvhBins - 1:
      if leftCnt[s] > 0 and rightCnt[s] > 0:
        let cost = leftArea[s] * T(leftCnt[s]) + rightArea[s] * T(rightCnt[s])
        if cost < bestCost:
          bestCost = cost
          bestAxis = axis
          bestSplitBin = s

  var mid = start
  if bestAxis >= 0:
    let cLo = axisComp(cmin, bestAxis)
    let cHi = axisComp(cmax, bestAxis)
    let scale = T(StaticBvhBins) / (cHi - cLo)
    var i = start
    var j = start + count - 1
    while i <= j:
      let tid = int(triOrder[i])
      var bIdx = int((axisComp(triCents[tid], bestAxis) - cLo) * scale)
      if bIdx < 0: bIdx = 0
      elif bIdx >= StaticBvhBins: bIdx = StaticBvhBins - 1
      if bIdx <= bestSplitBin: inc i
      else:
        swap(triOrder[i], triOrder[j])
        dec j
    mid = i

  if mid <= start or mid >= start + count:
    mid = start + (count shr 1)

  let leftCount = mid - start
  let rightCount = count - leftCount
  let leftIdx = nodes.len
  nodes.add(StaticBvhNode[T]())
  nodes.add(StaticBvhNode[T]())
  nodes[nodeIdx].leftOrFirst = int32(leftIdx)
  nodes[nodeIdx].count = 0'i32

  buildNodeRecursive(nodes, triOrder, triMins, triMaxs, triCents, leftIdx, start, leftCount)
  buildNodeRecursive(nodes, triOrder, triMins, triMaxs, triCents, leftIdx + 1, mid, rightCount)

func buildStaticTriMesh*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  indices: openArray[array[3, int32]];
  cosActiveThreshold: T = T(0.9961946980917455);
): StaticTriMesh[T] =
  let nVerts = verts.len
  let nTris = indices.len
  result.verts = newSeq[Vec3[T]](nVerts)
  for i in 0 ..< nVerts: result.verts[i] = verts[i]
  result.indices = newSeq[array[3, int32]](nTris)
  for i in 0 ..< nTris: result.indices[i] = indices[i]
  result.faceNormals = newSeq[Vec3[T]](nTris)
  result.triOrder = newSeq[int32](nTris)
  if nTris == 0:
    result.bounds = aabb3d(zeroVec3[T](), zeroVec3[T]())
    return

  var triMins = newSeq[Vec3[T]](nTris)
  var triMaxs = newSeq[Vec3[T]](nTris)
  var triCents = newSeq[Vec3[T]](nTris)
  for t in 0 ..< nTris:
    let tri = indices[t]
    let v0 = verts[tri[0]]
    let v1 = verts[tri[1]]
    let v2 = verts[tri[2]]
    let n = cross(v1 - v0, v2 - v0)
    let lenSq = lengthSq(n)
    result.faceNormals[t] = if lenSq > T(0): n * (T(1) / sqrt(lenSq)) else: vec3(T(0), T(1), T(0))
    triMins[t] = minVec3(v0, minVec3(v1, v2))
    triMaxs[t] = maxVec3(v0, maxVec3(v1, v2))
    triCents[t] = (v0 + v1 + v2) * T(1.0 / 3.0)
    result.triOrder[t] = int32(t)

  result.activeEdges = computeActiveEdges(verts, indices, result.faceNormals, cosActiveThreshold)
  result.nodes = newSeqOfCap[StaticBvhNode[T]](max(1, nTris * 2))
  result.nodes.add(StaticBvhNode[T]())
  buildNodeRecursive(result.nodes, result.triOrder, triMins, triMaxs, triCents, 0, 0, nTris)
  result.bounds = aabb3d(result.nodes[0].bmin, result.nodes[0].bmax)

func woopRayTriangle*[T: SomeFloat](
  origin, dir, v0, v1, v2: Vec3[T];
  maxFraction: T;
): tuple[hit: bool, fraction, u, v: T] {.inline, gcsafe.} =
  let adx = abs(dir.x)
  let ady = abs(dir.y)
  let adz = abs(dir.z)
  var kz = 0
  if ady > adx and ady >= adz: kz = 1
  elif adz > adx and adz > ady: kz = 2
  let dz = axisComp(dir, kz)
  if dz == T(0): return (false, maxFraction, T(0), T(0))

  var kx = kz + 1
  if kx == 3: kx = 0
  var ky = kx + 1
  if ky == 3: ky = 0
  if dz < T(0): swap(kx, ky)

  let invDz = T(1) / dz
  let sx = -axisComp(dir, kx) * invDz
  let sy = -axisComp(dir, ky) * invDz
  let sz = invDz

  let a = v0 - origin
  let b = v1 - origin
  let c = v2 - origin

  let ax = axisComp(a, kx) + sx * axisComp(a, kz)
  let ay = axisComp(a, ky) + sy * axisComp(a, kz)
  let bx = axisComp(b, kx) + sx * axisComp(b, kz)
  let by = axisComp(b, ky) + sy * axisComp(b, kz)
  let cx = axisComp(c, kx) + sx * axisComp(c, kz)
  let cy = axisComp(c, ky) + sy * axisComp(c, kz)

  var U = cx * by - cy * bx
  var V = ax * cy - ay * cx
  var W = bx * ay - by * ax

  when T is float32:
    if U == 0.0'f32 or V == 0.0'f32 or W == 0.0'f32:
      U = float32(float64(cx) * float64(by) - float64(cy) * float64(bx))
      V = float32(float64(ax) * float64(cy) - float64(ay) * float64(cx))
      W = float32(float64(bx) * float64(ay) - float64(by) * float64(ax))

  if (U < T(0) or V < T(0) or W < T(0)) and (U > T(0) or V > T(0) or W > T(0)):
    return (false, maxFraction, T(0), T(0))
  let det = U + V + W
  if det == T(0): return (false, maxFraction, T(0), T(0))

  let tScaled = U * (sz * axisComp(a, kz)) + V * (sz * axisComp(b, kz)) + W * (sz * axisComp(c, kz))
  if det > T(0):
    if tScaled < T(0) or tScaled > maxFraction * det: return (false, maxFraction, T(0), T(0))
  else:
    if tScaled > T(0) or tScaled < maxFraction * det: return (false, maxFraction, T(0), T(0))

  let invDet = T(1) / det
  (true, tScaled * invDet, V * invDet, W * invDet)

func rayAabbHit[T: SomeFloat](
  origin, invDir, bmin, bmax: Vec3[T];
  maxFrac: T;
): tuple[hit: bool, tNear: T] {.inline, gcsafe.} =
  let tx1 = (bmin.x - origin.x) * invDir.x
  let tx2 = (bmax.x - origin.x) * invDir.x
  var tmin = min(tx1, tx2)
  var tmax = max(tx1, tx2)
  let ty1 = (bmin.y - origin.y) * invDir.y
  let ty2 = (bmax.y - origin.y) * invDir.y
  tmin = max(tmin, min(ty1, ty2))
  tmax = min(tmax, max(ty1, ty2))
  let tz1 = (bmin.z - origin.z) * invDir.z
  let tz2 = (bmax.z - origin.z) * invDir.z
  tmin = max(tmin, min(tz1, tz2))
  tmax = min(tmax, max(tz1, tz2))
  if tmax >= max(T(0), tmin) and tmin <= maxFrac: (true, max(T(0), tmin))
  else: (false, maxFrac)

func queryAabbInto*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  localQuery: Aabb3D[T];
  outTris: var openArray[int32];
): int {.gcsafe.} =
  if mesh.nodes.len == 0 or outTris.len == 0: return 0
  if not overlaps(aabb3d(mesh.nodes[0].bmin, mesh.nodes[0].bmax), localQuery): return 0
  var stack: array[StaticBvhMaxStack, int32]
  var sp = 1
  stack[0] = 0'i32
  var outCount = 0
  while sp > 0:
    dec sp
    let node = mesh.nodes[stack[sp]]
    if node.count > 0'i32:
      let first = int(node.leftOrFirst)
      for i in first ..< first + int(node.count):
        let tid = mesh.triOrder[i]
        let tri = mesh.indices[tid]
        let v0 = mesh.verts[tri[0]]
        let v1 = mesh.verts[tri[1]]
        let v2 = mesh.verts[tri[2]]
        if overlaps(aabb3d(minVec3(v0, minVec3(v1, v2)), maxVec3(v0, maxVec3(v1, v2))), localQuery):
          if outCount < outTris.len:
            outTris[outCount] = tid
            inc outCount
    else:
      let leftIdx = node.leftOrFirst
      let rightIdx = leftIdx + 1'i32
      if overlaps(aabb3d(mesh.nodes[rightIdx].bmin, mesh.nodes[rightIdx].bmax), localQuery) and sp < StaticBvhMaxStack:
        stack[sp] = rightIdx; inc sp
      if overlaps(aabb3d(mesh.nodes[leftIdx].bmin, mesh.nodes[leftIdx].bmax), localQuery) and sp < StaticBvhMaxStack:
        stack[sp] = leftIdx; inc sp
  outCount

func raycastTriMesh*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  localOrigin, localDir: Vec3[T];
  maxFraction: T = T(1);
): TriRayHit[T] {.gcsafe.} =
  result = TriRayHit[T](hit: false, triIdx: -1'i32, fraction: maxFraction)
  if mesh.nodes.len == 0: return
  let invDir = vec3(
    if localDir.x != T(0): T(1) / localDir.x else: T(1e30),
    if localDir.y != T(0): T(1) / localDir.y else: T(1e30),
    if localDir.z != T(0): T(1) / localDir.z else: T(1e30),
  )
  let rootHit = rayAabbHit(localOrigin, invDir, mesh.nodes[0].bmin, mesh.nodes[0].bmax, maxFraction)
  if not rootHit.hit: return

  var stackNode: array[StaticBvhMaxStack, int32]
  var stackT: array[StaticBvhMaxStack, T]
  var sp = 1
  stackNode[0] = 0'i32
  stackT[0] = rootHit.tNear
  var bestFrac = maxFraction

  while sp > 0:
    dec sp
    if stackT[sp] > bestFrac: continue
    let node = mesh.nodes[stackNode[sp]]
    if node.count > 0'i32:
      let first = int(node.leftOrFirst)
      for i in first ..< first + int(node.count):
        let tid = mesh.triOrder[i]
        let tri = mesh.indices[tid]
        let h = woopRayTriangle(localOrigin, localDir, mesh.verts[tri[0]], mesh.verts[tri[1]], mesh.verts[tri[2]], bestFrac)
        if h.hit and (not result.hit or h.fraction < bestFrac or (h.fraction == bestFrac and tid < result.triIdx)):
          bestFrac = h.fraction
          var n = mesh.faceNormals[tid]
          if dot(n, localDir) > T(0): n = -n
          result = TriRayHit[T](
            hit: true, triIdx: tid, fraction: h.fraction, u: h.u, v: h.v,
            point: localOrigin + localDir * h.fraction, normal: n,
          )
    else:
      let leftIdx = node.leftOrFirst
      let rightIdx = leftIdx + 1'i32
      let lh = rayAabbHit(localOrigin, invDir, mesh.nodes[leftIdx].bmin, mesh.nodes[leftIdx].bmax, bestFrac)
      let rh = rayAabbHit(localOrigin, invDir, mesh.nodes[rightIdx].bmin, mesh.nodes[rightIdx].bmax, bestFrac)
      if lh.hit and rh.hit:
        if lh.tNear <= rh.tNear:
          if sp < StaticBvhMaxStack: stackNode[sp] = rightIdx; stackT[sp] = rh.tNear; inc sp
          if sp < StaticBvhMaxStack: stackNode[sp] = leftIdx; stackT[sp] = lh.tNear; inc sp
        else:
          if sp < StaticBvhMaxStack: stackNode[sp] = leftIdx; stackT[sp] = lh.tNear; inc sp
          if sp < StaticBvhMaxStack: stackNode[sp] = rightIdx; stackT[sp] = rh.tNear; inc sp
      elif lh.hit and sp < StaticBvhMaxStack:
        stackNode[sp] = leftIdx; stackT[sp] = lh.tNear; inc sp
      elif rh.hit and sp < StaticBvhMaxStack:
        stackNode[sp] = rightIdx; stackT[sp] = rh.tNear; inc sp

func fixupInternalEdgeNormal*[T: SomeFloat](
  triNormal: Vec3[T];
  activeMask: uint8;
  contactNormal: Vec3[T];
  voronoiRegion: int;
): Vec3[T] {.inline, gcsafe.} =
  case voronoiRegion
  of 0: contactNormal
  of 1: (if (activeMask and ActiveEdge01) == 0'u8: triNormal else: contactNormal)
  of 2: (if (activeMask and ActiveEdge12) == 0'u8: triNormal else: contactNormal)
  of 3: (if (activeMask and ActiveEdge20) == 0'u8: triNormal else: contactNormal)
  of 4: (if (activeMask and (ActiveEdge01 or ActiveEdge20)) == 0'u8: triNormal else: contactNormal)
  of 5: (if (activeMask and (ActiveEdge01 or ActiveEdge12)) == 0'u8: triNormal else: contactNormal)
  of 6: (if (activeMask and (ActiveEdge12 or ActiveEdge20)) == 0'u8: triNormal else: contactNormal)
  else: contactNormal
