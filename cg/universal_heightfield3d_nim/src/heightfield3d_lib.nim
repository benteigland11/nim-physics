## Self-contained generic 3D HeightField collider with O(1) AABB cell-range query,
## Amanatides-Woo (1987) 2D DDA + Woop (2013) watertight raycast, and O(1)
## analytical active-edge classification parameterized over `T: SomeFloat`.

import std/math

const
  HfActiveEdge01* = 1'u8
  HfActiveEdge12* = 2'u8
  HfActiveEdge20* = 4'u8
  HfActiveEdgeAll* = 7'u8

type
  Vec3*[T: SomeFloat] = object
    x*, y*, z*: T

  Aabb3D*[T: SomeFloat] = object
    min*, max*: Vec3[T]

  HfRayHit*[T: SomeFloat] = object
    hit*: bool
    triIdx*: int32
    fraction*: T
    u*, v*: T
    point*: Vec3[T]
    normal*: Vec3[T]

  HeightField*[T: SomeFloat] = object
    nx*, nz*: int32
    cellSizeX*, cellSizeZ*: T
    invCellSizeX*, invCellSizeZ*: T
    origin*: Vec3[T]
    heights*: seq[T]
    minH*, maxH*: T
    bounds*: Aabb3D[T]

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

func woopRayTri[T: SomeFloat](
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

func isEdgeActive[T: SomeFloat](nA, nB, edgeDir: Vec3[T]; cosActiveThreshold: T): bool {.inline.} =
  if dot(nA, nB) >= cosActiveThreshold: return false
  dot(nB, cross(edgeDir, nA)) > T(0)

func initHeightField*[T: SomeFloat](
  nx, nz: int;
  cellSizeX, cellSizeZ: T;
  heights: openArray[T];
  origin: Vec3[T] = zeroVec3[T]();
): HeightField[T] =
  doAssert nx >= 2 and nz >= 2
  doAssert heights.len == nx * nz
  doAssert cellSizeX > T(0) and cellSizeZ > T(0)
  result.nx = int32(nx)
  result.nz = int32(nz)
  result.cellSizeX = cellSizeX
  result.cellSizeZ = cellSizeZ
  result.invCellSizeX = T(1) / cellSizeX
  result.invCellSizeZ = T(1) / cellSizeZ
  result.origin = origin
  result.heights = newSeq[T](heights.len)
  var mn = heights[0]
  var mx = heights[0]
  for i in 0 ..< heights.len:
    let h = heights[i]
    result.heights[i] = h
    if h < mn: mn = h
    if h > mx: mx = h
  result.minH = mn
  result.maxH = mx
  result.bounds = aabb3d(
    vec3(origin.x, origin.y + mn, origin.z),
    vec3(origin.x + T(nx - 1) * cellSizeX, origin.y + mx, origin.z + T(nz - 1) * cellSizeZ),
  )

func vertexAt*[T: SomeFloat](hf: HeightField[T]; ix, iz: int32): Vec3[T] {.inline, gcsafe.} =
  vec3(
    hf.origin.x + T(ix) * hf.cellSizeX,
    hf.origin.y + hf.heights[int(iz) * int(hf.nx) + int(ix)],
    hf.origin.z + T(iz) * hf.cellSizeZ,
  )

func cellTriangles*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
): array[3, Vec3[T]] {.inline, gcsafe.} =
  let p00 = vertexAt(hf, cx, cz)
  let p11 = vertexAt(hf, cx + 1'i32, cz + 1'i32)
  if not upper:
    [p00, vertexAt(hf, cx, cz + 1'i32), p11]
  else:
    [p00, p11, vertexAt(hf, cx + 1'i32, cz)]

func cellTriNormal*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
): Vec3[T] {.inline, gcsafe.} =
  let tri = cellTriangles(hf, cx, cz, upper)
  let n = cross(tri[1] - tri[0], tri[2] - tri[0])
  let sq = lengthSq(n)
  if sq > T(0): n * (T(1) / sqrt(sq)) else: vec3(T(0), T(1), T(0))

func activeEdgeMaskAt*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
  cosActiveThreshold: T = T(0.9961946980917455);
): uint8 {.inline, gcsafe.} =
  let tri = cellTriangles(hf, cx, cz, upper)
  let nA = cellTriNormal(hf, cx, cz, upper)
  var mask = HfActiveEdgeAll
  let maxCx = hf.nx - 2'i32
  let maxCz = hf.nz - 2'i32
  if not upper:
    if cx > 0'i32 and not isEdgeActive(nA, cellTriNormal(hf, cx - 1'i32, cz, true), tri[1] - tri[0], cosActiveThreshold):
      mask = mask and not HfActiveEdge01
    if cz < maxCz and not isEdgeActive(nA, cellTriNormal(hf, cx, cz + 1'i32, true), tri[2] - tri[1], cosActiveThreshold):
      mask = mask and not HfActiveEdge12
    if not isEdgeActive(nA, cellTriNormal(hf, cx, cz, true), tri[0] - tri[2], cosActiveThreshold):
      mask = mask and not HfActiveEdge20
  else:
    if not isEdgeActive(nA, cellTriNormal(hf, cx, cz, false), tri[1] - tri[0], cosActiveThreshold):
      mask = mask and not HfActiveEdge01
    if cx < maxCx and not isEdgeActive(nA, cellTriNormal(hf, cx + 1'i32, cz, false), tri[2] - tri[1], cosActiveThreshold):
      mask = mask and not HfActiveEdge12
    if cz > 0'i32 and not isEdgeActive(nA, cellTriNormal(hf, cx, cz - 1'i32, false), tri[0] - tri[2], cosActiveThreshold):
      mask = mask and not HfActiveEdge20
  mask

func queryAabbCells*[T: SomeFloat](
  hf: HeightField[T];
  localQuery: Aabb3D[T];
): tuple[minCx, maxCx, minCz, maxCz: int32, valid: bool] {.inline, gcsafe.} =
  if not overlaps(hf.bounds, localQuery):
    return (0'i32, -1'i32, 0'i32, -1'i32, false)
  let maxCxLim = hf.nx - 2'i32
  let maxCzLim = hf.nz - 2'i32
  let fx0 = (localQuery.min.x - hf.origin.x) * hf.invCellSizeX
  let fx1 = (localQuery.max.x - hf.origin.x) * hf.invCellSizeX
  let fz0 = (localQuery.min.z - hf.origin.z) * hf.invCellSizeZ
  let fz1 = (localQuery.max.z - hf.origin.z) * hf.invCellSizeZ
  var minCx = int32(floor(fx0))
  var maxCx = int32(floor(fx1))
  var minCz = int32(floor(fz0))
  var maxCz = int32(floor(fz1))
  if fx0 == floor(fx0) and minCx > 0'i32: dec minCx
  if fz0 == floor(fz0) and minCz > 0'i32: dec minCz
  if minCx < 0'i32: minCx = 0'i32
  if maxCx > maxCxLim: maxCx = maxCxLim
  if minCz < 0'i32: minCz = 0'i32
  if maxCz > maxCzLim: maxCz = maxCzLim
  if minCx > maxCx or minCz > maxCz:
    return (0'i32, -1'i32, 0'i32, -1'i32, false)
  (minCx, maxCx, minCz, maxCz, true)

func testCellRay[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  localOrigin, localDir: Vec3[T];
  bestFrac: var T;
  bestHit: var HfRayHit[T];
) {.inline, gcsafe.} =
  let cellsX = hf.nx - 1'i32
  for uIdx in 0 .. 1:
    let upper = uIdx == 1
    let tri = cellTriangles(hf, cx, cz, upper)
    let h = woopRayTri(localOrigin, localDir, tri[0], tri[1], tri[2], bestFrac)
    let tid = (cz * cellsX + cx) * 2'i32 + int32(uIdx)
    if h.hit and (not bestHit.hit or h.fraction < bestFrac or (h.fraction == bestFrac and tid < bestHit.triIdx)):
      bestFrac = h.fraction
      var n = cellTriNormal(hf, cx, cz, upper)
      if dot(n, localDir) > T(0): n = -n
      bestHit = HfRayHit[T](
        hit: true, triIdx: tid, fraction: h.fraction, u: h.u, v: h.v,
        point: localOrigin + localDir * h.fraction, normal: n,
      )

func raycastHeightField*[T: SomeFloat](
  hf: HeightField[T];
  localOrigin, localDir: Vec3[T];
  maxFraction: T = T(1);
): HfRayHit[T] {.gcsafe.} =
  result = HfRayHit[T](hit: false, triIdx: -1'i32, fraction: maxFraction)
  var tEnter = T(0)
  var tExit = maxFraction
  template clipAxis(o, d, mn, mx: T) =
    if d == T(0):
      if o < mn or o > mx: return
    else:
      let invD = T(1) / d
      var t0 = (mn - o) * invD
      var t1 = (mx - o) * invD
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
      if tEnter > tExit: return

  clipAxis(localOrigin.x, localDir.x, hf.bounds.min.x, hf.bounds.max.x)
  clipAxis(localOrigin.y, localDir.y, hf.bounds.min.y, hf.bounds.max.y)
  clipAxis(localOrigin.z, localDir.z, hf.bounds.min.z, hf.bounds.max.z)

  let maxCx = hf.nx - 2'i32
  let maxCz = hf.nz - 2'i32
  let pStart = localOrigin + localDir * tEnter
  let gx = (pStart.x - hf.origin.x) * hf.invCellSizeX
  let gz = (pStart.z - hf.origin.z) * hf.invCellSizeZ
  var cx = clamp(int32(floor(gx)), 0'i32, maxCx)
  var cz = clamp(int32(floor(gz)), 0'i32, maxCz)
  var bestFrac = maxFraction

  if localDir.x == T(0) and localDir.z == T(0):
    testCellRay(hf, cx, cz, localOrigin, localDir, bestFrac, result)
    if gx == floor(gx) and cx > 0'i32: testCellRay(hf, cx - 1'i32, cz, localOrigin, localDir, bestFrac, result)
    if gz == floor(gz) and cz > 0'i32: testCellRay(hf, cx, cz - 1'i32, localOrigin, localDir, bestFrac, result)
    if gx == floor(gx) and gz == floor(gz) and cx > 0'i32 and cz > 0'i32:
      testCellRay(hf, cx - 1'i32, cz - 1'i32, localOrigin, localDir, bestFrac, result)
    return

  let stepX = if localDir.x > T(0): 1'i32 elif localDir.x < T(0): -1'i32 else: 0'i32
  let stepZ = if localDir.z > T(0): 1'i32 elif localDir.z < T(0): -1'i32 else: 0'i32
  let tDeltaX = if stepX != 0'i32: abs(hf.cellSizeX / localDir.x) else: T(1e30)
  let tDeltaZ = if stepZ != 0'i32: abs(hf.cellSizeZ / localDir.z) else: T(1e30)

  var tMaxX =
    if stepX > 0'i32: (hf.origin.x + T(cx + 1'i32) * hf.cellSizeX - localOrigin.x) / localDir.x
    elif stepX < 0'i32: (hf.origin.x + T(cx) * hf.cellSizeX - localOrigin.x) / localDir.x
    else: T(1e30)
  var tMaxZ =
    if stepZ > 0'i32: (hf.origin.z + T(cz + 1'i32) * hf.cellSizeZ - localOrigin.z) / localDir.z
    elif stepZ < 0'i32: (hf.origin.z + T(cz) * hf.cellSizeZ - localOrigin.z) / localDir.z
    else: T(1e30)

  let onSeamX = stepX == 0'i32 and gx == floor(gx) and cx > 0'i32
  let onSeamZ = stepZ == 0'i32 and gz == floor(gz) and cz > 0'i32

  for _ in 0 ..< int(hf.nx + hf.nz) * 2 + 4:
    testCellRay(hf, cx, cz, localOrigin, localDir, bestFrac, result)
    if onSeamX: testCellRay(hf, cx - 1'i32, cz, localOrigin, localDir, bestFrac, result)
    if onSeamZ: testCellRay(hf, cx, cz - 1'i32, localOrigin, localDir, bestFrac, result)
    let tNext = min(tMaxX, tMaxZ)
    if tNext > bestFrac or tNext > tExit: break
    if tMaxX < tMaxZ:
      cx += stepX; tMaxX += tDeltaX
      if cx < 0'i32 or cx > maxCx: break
    elif tMaxZ < tMaxX:
      cz += stepZ; tMaxZ += tDeltaZ
      if cz < 0'i32 or cz > maxCz: break
    else:
      let nCx = cx + stepX; let nCz = cz + stepZ
      if nCx >= 0'i32 and nCx <= maxCx: testCellRay(hf, nCx, cz, localOrigin, localDir, bestFrac, result)
      if nCz >= 0'i32 and nCz <= maxCz: testCellRay(hf, cx, nCz, localOrigin, localDir, bestFrac, result)
      cx = nCx; cz = nCz; tMaxX += tDeltaX; tMaxZ += tDeltaZ
      if cx < 0'i32 or cx > maxCx or cz < 0'i32 or cz > maxCz: break
