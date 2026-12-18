## Generic 3D HeightField Terrain Collider with O(1) AABB cell-range query,
## Amanatides-Woo (1987) 2D DDA + Woop (2013) watertight raycast, and O(1)
## analytical active-edge classification parameterized over `T: SomeFloat`.

import std/math
import ../math/[vec3, aabb]
import ./static_bvh

type
  HeightField*[T: SomeFloat] = object
    nx*, nz*: int32          ## grid vertex counts (>= 2)
    cellSizeX*, cellSizeZ*: T
    invCellSizeX*, invCellSizeZ*: T
    origin*: Vec3[T]
    heights*: seq[T]         ## row-major: heights[iz * nx + ix]
    minH*, maxH*: T
    bounds*: Aabb[T]

proc initHeightField*[T: SomeFloat](
  nx, nz: int;
  cellSizeX, cellSizeZ: T;
  heights: openArray[T];
  origin: Vec3[T] = zeroVec3[T]();
): HeightField[T] =
  doAssert nx >= 2 and nz >= 2, "HeightField requires nx >= 2 and nz >= 2"
  doAssert heights.len == nx * nz, "HeightField heights length must equal nx * nz"
  doAssert cellSizeX > T(0) and cellSizeZ > T(0), "HeightField cell sizes must be positive"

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
  result.bounds = aabb(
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
  ## Returns the 3 CCW upward-facing vertices of cell (cx, cz).
  ## Diagonal splits p00 -> p11:
  ## - upper = false: (p00, p01, p11)
  ## - upper = true:  (p00, p11, p10)
  let p00 = vertexAt(hf, cx, cz)
  let p11 = vertexAt(hf, cx + 1'i32, cz + 1'i32)
  if not upper:
    let p01 = vertexAt(hf, cx, cz + 1'i32)
    [p00, p01, p11]
  else:
    let p10 = vertexAt(hf, cx + 1'i32, cz)
    [p00, p11, p10]

func cellTriNormal*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
): Vec3[T] {.inline, gcsafe.} =
  let tri = cellTriangles(hf, cx, cz, upper)
  let n = cross(tri[1] - tri[0], tri[2] - tri[0])
  let lenSq = lengthSq(n)
  if lenSq > T(0): n * (T(1) / sqrt(lenSq)) else: vec3(T(0), T(1), T(0))

func activeEdgeMaskAt*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
  cosActiveThreshold: T = T(0.9961946980917455);
): uint8 {.inline, gcsafe.} =
  ## O(1) analytical active-edge bitmask matching StaticTriMesh.activeEdges
  ## with zero per-triangle storage.
  let tri = cellTriangles(hf, cx, cz, upper)
  let nA = cellTriNormal(hf, cx, cz, upper)
  var mask = ActiveEdgeAll

  let maxCx = hf.nx - 2'i32
  let maxCz = hf.nz - 2'i32

  if not upper:
    # v0=p00, v1=p01, v2=p11
    # edge01: p00 -> p01 (west neighbor: cx-1, cz, upper=true)
    if cx > 0'i32:
      let nB = cellTriNormal(hf, cx - 1'i32, cz, true)
      if not isEdgeActiveAgainstNeighbor(nA, nB, tri[1] - tri[0], cosActiveThreshold):
        mask = mask and not ActiveEdge01
    # edge12: p01 -> p11 (south/+z neighbor: cx, cz+1, upper=true)
    if cz < maxCz:
      let nB = cellTriNormal(hf, cx, cz + 1'i32, true)
      if not isEdgeActiveAgainstNeighbor(nA, nB, tri[2] - tri[1], cosActiveThreshold):
        mask = mask and not ActiveEdge12
    # edge20: p11 -> p00 (internal diagonal: cx, cz, upper=true)
    let nDiag = cellTriNormal(hf, cx, cz, true)
    if not isEdgeActiveAgainstNeighbor(nA, nDiag, tri[0] - tri[2], cosActiveThreshold):
      mask = mask and not ActiveEdge20
  else:
    # v0=p00, v1=p11, v2=p10
    # edge01: p00 -> p11 (internal diagonal: cx, cz, upper=false)
    let nDiag = cellTriNormal(hf, cx, cz, false)
    if not isEdgeActiveAgainstNeighbor(nA, nDiag, tri[1] - tri[0], cosActiveThreshold):
      mask = mask and not ActiveEdge01
    # edge12: p11 -> p10 (east/+x neighbor: cx+1, cz, upper=false)
    if cx < maxCx:
      let nB = cellTriNormal(hf, cx + 1'i32, cz, false)
      if not isEdgeActiveAgainstNeighbor(nA, nB, tri[2] - tri[1], cosActiveThreshold):
        mask = mask and not ActiveEdge12
    # edge20: p10 -> p00 (north/-z neighbor: cx, cz-1, upper=false)
    if cz > 0'i32:
      let nB = cellTriNormal(hf, cx, cz - 1'i32, false)
      if not isEdgeActiveAgainstNeighbor(nA, nB, tri[0] - tri[2], cosActiveThreshold):
        mask = mask and not ActiveEdge20

  mask

func queryAabbCells*[T: SomeFloat](
  hf: HeightField[T];
  localQuery: Aabb[T];
): tuple[minCx, maxCx, minCz, maxCz: int32, valid: bool] {.inline, gcsafe.} =
  ## O(1) cell-range query for `localQuery` in heightfield local space.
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

  # Closed-interval overlap: if query.min lands right on a cell edge, also include
  # the cell to the left/north whose max edge touches query.min.
  if fx0 == floor(fx0) and minCx > 0'i32:
    dec minCx
  if fz0 == floor(fz0) and minCz > 0'i32:
    dec minCz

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
  bestHit: var TriRayHit[T];
) {.inline, gcsafe.} =
  let cellsX = hf.nx - 1'i32
  for uIdx in 0 .. 1:
    let upper = uIdx == 1
    let tri = cellTriangles(hf, cx, cz, upper)
    let h = woopRayTriangle(localOrigin, localDir, tri[0], tri[1], tri[2], bestFrac)
    let tid = (cz * cellsX + cx) * 2'i32 + int32(uIdx)
    if h.hit and (not bestHit.hit or h.fraction < bestFrac or (h.fraction == bestFrac and tid < bestHit.triIdx)):
      bestFrac = h.fraction
      var n = cellTriNormal(hf, cx, cz, upper)
      if dot(n, localDir) > T(0):
        n = -n
      bestHit = TriRayHit[T](
        hit: true,
        triIdx: tid,
        fraction: h.fraction,
        u: h.u,
        v: h.v,
        point: localOrigin + localDir * h.fraction,
        normal: n,
      )

func raycastHeightField*[T: SomeFloat](
  hf: HeightField[T];
  localOrigin, localDir: Vec3[T];
  maxFraction: T = T(1);
): TriRayHit[T] {.gcsafe.} =
  ## Zero-allocation Amanatides-Woo (1987) 2D grid DDA raycast with
  ## Woop (2013) watertight ray-triangle tests per visited cell.
  result = TriRayHit[T](hit: false, triIdx: -1'i32, fraction: maxFraction)

  # Clip ray against heightfield AABB
  var tEnter = T(0)
  var tExit = maxFraction

  template clipAxis(o, d, mn, mx: T) =
    if d == T(0):
      if o < mn or o > mx:
        return
    else:
      let invD = T(1) / d
      var t0 = (mn - o) * invD
      var t1 = (mx - o) * invD
      if t0 > t1: swap(t0, t1)
      if t0 > tEnter: tEnter = t0
      if t1 < tExit: tExit = t1
      if tEnter > tExit:
        return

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

  # Purely vertical ray (or zero XZ motion): test starting cell (and touching neighbor if on grid seam)
  if localDir.x == T(0) and localDir.z == T(0):
    testCellRay(hf, cx, cz, localOrigin, localDir, bestFrac, result)
    if gx == floor(gx) and cx > 0'i32:
      testCellRay(hf, cx - 1'i32, cz, localOrigin, localDir, bestFrac, result)
    if gz == floor(gz) and cz > 0'i32:
      testCellRay(hf, cx, cz - 1'i32, localOrigin, localDir, bestFrac, result)
    if gx == floor(gx) and gz == floor(gz) and cx > 0'i32 and cz > 0'i32:
      testCellRay(hf, cx - 1'i32, cz - 1'i32, localOrigin, localDir, bestFrac, result)
    return

  let stepX = if localDir.x > T(0): 1'i32 elif localDir.x < T(0): -1'i32 else: 0'i32
  let stepZ = if localDir.z > T(0): 1'i32 elif localDir.z < T(0): -1'i32 else: 0'i32

  let tDeltaX = if stepX != 0'i32: abs(hf.cellSizeX / localDir.x) else: T(1e30)
  let tDeltaZ = if stepZ != 0'i32: abs(hf.cellSizeZ / localDir.z) else: T(1e30)

  var tMaxX: T
  if stepX > 0'i32:
    let nextX = hf.origin.x + T(cx + 1'i32) * hf.cellSizeX
    tMaxX = (nextX - localOrigin.x) / localDir.x
  elif stepX < 0'i32:
    let nextX = hf.origin.x + T(cx) * hf.cellSizeX
    tMaxX = (nextX - localOrigin.x) / localDir.x
  else:
    tMaxX = T(1e30)

  var tMaxZ: T
  if stepZ > 0'i32:
    let nextZ = hf.origin.z + T(cz + 1'i32) * hf.cellSizeZ
    tMaxZ = (nextZ - localOrigin.z) / localDir.z
  elif stepZ < 0'i32:
    let nextZ = hf.origin.z + T(cz) * hf.cellSizeZ
    tMaxZ = (nextZ - localOrigin.z) / localDir.z
  else:
    tMaxZ = T(1e30)

  # If ray enters right on a grid line with stepX==0 or stepZ==0, also test the adjacent cell
  let onSeamX = stepX == 0'i32 and gx == floor(gx) and cx > 0'i32
  let onSeamZ = stepZ == 0'i32 and gz == floor(gz) and cz > 0'i32

  let maxSteps = int(hf.nx + hf.nz) * 2 + 4
  for _ in 0 ..< maxSteps:
    testCellRay(hf, cx, cz, localOrigin, localDir, bestFrac, result)
    if onSeamX:
      testCellRay(hf, cx - 1'i32, cz, localOrigin, localDir, bestFrac, result)
    if onSeamZ:
      testCellRay(hf, cx, cz - 1'i32, localOrigin, localDir, bestFrac, result)

    let tNext = min(tMaxX, tMaxZ)
    if tNext > bestFrac or tNext > tExit:
      break

    if tMaxX < tMaxZ:
      cx += stepX
      tMaxX += tDeltaX
      if cx < 0'i32 or cx > maxCx:
        break
    elif tMaxZ < tMaxX:
      cz += stepZ
      tMaxZ += tDeltaZ
      if cz < 0'i32 or cz > maxCz:
        break
    else:
      # Exact corner crossing: test side neighbors before advancing diagonally
      let nextCx = cx + stepX
      let nextCz = cz + stepZ
      if nextCx >= 0'i32 and nextCx <= maxCx:
        testCellRay(hf, nextCx, cz, localOrigin, localDir, bestFrac, result)
      if nextCz >= 0'i32 and nextCz <= maxCz:
        testCellRay(hf, cx, nextCz, localOrigin, localDir, bestFrac, result)
      cx = nextCx
      cz = nextCz
      tMaxX += tDeltaX
      tMaxZ += tDeltaZ
      if cx < 0'i32 or cx > maxCx or cz < 0'i32 or cz > maxCz:
        break

proc toStaticTriMesh*[T: SomeFloat](
  hf: HeightField[T];
  cosActiveThreshold: T = T(0.9961946980917455);
): StaticTriMesh[T] =
  ## Converts a HeightField into an equivalent StaticTriMesh with identical
  ## vertex positions, triangulation, and triangle indexing.
  let nVerts = int(hf.nx) * int(hf.nz)
  var verts = newSeq[Vec3[T]](nVerts)
  for iz in 0'i32 ..< hf.nz:
    for ix in 0'i32 ..< hf.nx:
      verts[int(iz) * int(hf.nx) + int(ix)] = vertexAt(hf, ix, iz)

  let cellsX = int(hf.nx) - 1
  let cellsZ = int(hf.nz) - 1
  var indices = newSeqOfCap[array[3, int32]](cellsX * cellsZ * 2)
  for cz in 0 ..< cellsZ:
    for cx in 0 ..< cellsX:
      let i00 = int32(cz * int(hf.nx) + cx)
      let i10 = i00 + 1'i32
      let i01 = i00 + hf.nx
      let i11 = i01 + 1'i32
      indices.add([i00, i01, i11]) # upper = false
      indices.add([i00, i11, i10]) # upper = true

  buildStaticTriMesh(verts, indices, cosActiveThreshold)
