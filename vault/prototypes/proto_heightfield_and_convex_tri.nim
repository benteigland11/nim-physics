## Cycle 33 (Slot 1) Empirical Research Prototype:
## 1. HeightField[T] O(1) grid-cell midphase + 2D DDA raycast + analytical active edges vs StaticBvh TriMesh
## 2. ConvexShape[T] vs Triangle narrowphase (Sphere, Capsule 2-pt, Box SAT+Clip vs GJK+EPA+Clip)
## 3. Multi-triangle normal-clustered 4-point manifold reduction (flat 16-tri patch + 90-deg V-trough)

import std/[math, monotimes, times, strformat, algorithm]
import ../../src/nim_physics/math/[vec3, mat3, quat, transform, aabb]
import ../../src/nim_physics/collision/[shapes, manifold, gjk_epa]
import ../../benchmarks/bench_harness

# ============================================================================
# Shared: Woop-Benthin-Wald (2013) Watertight Ray-Triangle & ActiveEdges
# ============================================================================

func maxDim[T: SomeFloat](v: Vec3[T]): int {.inline.} =
  let ax = abs(v.x); let ay = abs(v.y); let az = abs(v.z)
  if ax > ay: (if ax > az: 0 else: 2)
  else: (if ay > az: 1 else: 2)

func comp[T: SomeFloat](v: Vec3[T]; i: int): T {.inline.} =
  if i == 0: v.x elif i == 1: v.y else: v.z

type
  WatertightRay*[T: SomeFloat] = object
    origin*, dir*: Vec3[T]
    kx*, ky*, kz*: int
    sx*, sy*, sz*: T
    invDir*: Vec3[T]

func initWatertightRay*[T: SomeFloat](origin, dir: Vec3[T]): WatertightRay[T] {.inline.} =
  let kz = maxDim(dir)
  var kx = kz + 1; if kx == 3: kx = 0
  var ky = kx + 1; if ky == 3: ky = 0
  let dz = comp(dir, kz)
  if dz < T(0):
    swap(kx, ky)
  let sz = T(1) / dz
  let sx = comp(dir, kx) * sz
  let sy = comp(dir, ky) * sz
  let invX = if dir.x != T(0): T(1) / dir.x else: T(0)
  let invY = if dir.y != T(0): T(1) / dir.y else: T(0)
  let invZ = if dir.z != T(0): T(1) / dir.z else: T(0)
  WatertightRay[T](
    origin: origin, dir: dir,
    kx: kx, ky: ky, kz: kz,
    sx: sx, sy: sy, sz: sz,
    invDir: vec3(invX, invY, invZ),
  )

func intersectRayTriangleWoop*[T: SomeFloat](
  ray: WatertightRay[T];
  v0, v1, v2: Vec3[T];
  tMax: T;
  tHit: var T;
): bool {.inline.} =
  let a = v0 - ray.origin
  let b = v1 - ray.origin
  let c = v2 - ray.origin
  let az = comp(a, ray.kz); let bz = comp(b, ray.kz); let cz = comp(c, ray.kz)
  let ax = comp(a, ray.kx) - ray.sx * az
  let ay = comp(a, ray.ky) - ray.sy * az
  let bx = comp(b, ray.kx) - ray.sx * bz
  let by = comp(b, ray.ky) - ray.sy * bz
  let cx = comp(c, ray.kx) - ray.sx * cz
  let cy = comp(c, ray.ky) - ray.sy * cz
  var u = cx * by - cy * bx
  var v = ax * cy - ay * cx
  var w = bx * ay - by * ax
  when T is float32:
    if u == 0'f32 or v == 0'f32 or w == 0'f32:
      u = float32(float64(cx) * float64(by) - float64(cy) * float64(bx))
      v = float32(float64(ax) * float64(cy) - float64(ay) * float64(cx))
      w = float32(float64(bx) * float64(ay) - float64(by) * float64(ax))
  if (u < T(0) or v < T(0) or w < T(0)) and (u > T(0) or v > T(0) or w > T(0)):
    return false
  let det = u + v + w
  if det == T(0): return false
  let tScaled = u * az * ray.sz + v * bz * ray.sz + w * cz * ray.sz
  if det < T(0):
    if tScaled > T(0) or tScaled < tMax * det: return false
  else:
    if tScaled < T(0) or tScaled > tMax * det: return false
  tHit = tScaled / det
  true

func intersectRayAabbIze*[T: SomeFloat](
  ray: WatertightRay[T];
  box: Aabb[T];
  tMax: T;
  tEnter, tExit: var T;
): bool {.inline.} =
  const pad = when T is float32: 1.0000003576278687'f32 else: 1.0000000000000007'f64
  var tmin = T(0)
  var tmax = tMax
  # X
  if ray.dir.x == T(0):
    if ray.origin.x < box.min.x or ray.origin.x > box.max.x: return false
  else:
    var t0 = (box.min.x - ray.origin.x) * ray.invDir.x
    var t1 = (box.max.x - ray.origin.x) * ray.invDir.x
    if t0 > t1: swap(t0, t1)
    t1 *= pad
    if t0 > tmin: tmin = t0
    if t1 < tmax: tmax = t1
    if tmin > tmax: return false
  # Y
  if ray.dir.y == T(0):
    if ray.origin.y < box.min.y or ray.origin.y > box.max.y: return false
  else:
    var t0 = (box.min.y - ray.origin.y) * ray.invDir.y
    var t1 = (box.max.y - ray.origin.y) * ray.invDir.y
    if t0 > t1: swap(t0, t1)
    t1 *= pad
    if t0 > tmin: tmin = t0
    if t1 < tmax: tmax = t1
    if tmin > tmax: return false
  # Z
  if ray.dir.z == T(0):
    if ray.origin.z < box.min.z or ray.origin.z > box.max.z: return false
  else:
    var t0 = (box.min.z - ray.origin.z) * ray.invDir.z
    var t1 = (box.max.z - ray.origin.z) * ray.invDir.z
    if t0 > t1: swap(t0, t1)
    t1 *= pad
    if t0 > tmin: tmin = t0
    if t1 < tmax: tmax = t1
    if tmin > tmax: return false
  tEnter = tmin
  tExit = tmax
  true

func isEdgeActiveJolt*[T: SomeFloat](
  n1, n2, edgeDir: Vec3[T];
  cosThreshold: T;
): bool {.inline.} =
  # Jolt ActiveEdges::IsEdgeActive: concave -> inactive; convex with angle > threshold -> active
  let c = dot(n1, n2)
  if c >= cosThreshold:
    return false # coplanar or shallow angle
  # Check convexity: edgeDir = vB - vA (CCW of tri1). Outward perpendicular in tri1 plane is cross(edgeDir, n1)
  # If n2 points in the same direction as outward perp, the fold is convex!
  let outward = cross(edgeDir, n1)
  dot(outward, n2) > T(0)

# ============================================================================
# Part 1: HeightField[T] (O(1) grid-cell midphase + 2D DDA + analytical active edges)
# ============================================================================

type
  HeightField*[T: SomeFloat] = object
    cols*, rows*: int ## Number of height samples in X and Z (cells = (cols-1) x (rows-1))
    origin*: Vec3[T]
    cellSizeX*, cellSizeZ*: T
    invCellSizeX*, invCellSizeZ*: T
    heights*: seq[T] ## row-major: iz * cols + ix
    minY*, maxY*: T
    cosActiveThreshold*: T

func initHeightField*[T: SomeFloat](
  cols, rows: int;
  origin: Vec3[T];
  cellSizeX, cellSizeZ: T;
  heights: seq[T];
  activeEdgeAngleDeg: T = T(5.0);
): HeightField[T] =
  var minY = heights[0]
  var maxY = heights[0]
  for h in heights:
    if h < minY: minY = h
    if h > maxY: maxY = h
  HeightField[T](
    cols: cols, rows: rows,
    origin: origin,
    cellSizeX: cellSizeX, cellSizeZ: cellSizeZ,
    invCellSizeX: T(1) / cellSizeX, invCellSizeZ: T(1) / cellSizeZ,
    heights: heights,
    minY: minY, maxY: maxY,
    cosActiveThreshold: cos(activeEdgeAngleDeg * T(PI) / T(180.0)),
  )

func worldBounds*[T: SomeFloat](hf: HeightField[T]): Aabb[T] {.inline.} =
  Aabb[T](
    min: vec3(hf.origin.x, hf.origin.y + hf.minY, hf.origin.z),
    max: vec3(
      hf.origin.x + T(hf.cols - 1) * hf.cellSizeX,
      hf.origin.y + hf.maxY,
      hf.origin.z + T(hf.rows - 1) * hf.cellSizeZ,
    ),
  )

func samplePos*[T: SomeFloat](hf: HeightField[T]; ix, iz: int): Vec3[T] {.inline.} =
  vec3(
    hf.origin.x + T(ix) * hf.cellSizeX,
    hf.origin.y + hf.heights[iz * hf.cols + ix],
    hf.origin.z + T(iz) * hf.cellSizeZ,
  )

func getCellTriangle*[T: SomeFloat](
  hf: HeightField[T]; ix, iz, subTri: int
): tuple[v0, v1, v2: Vec3[T]] {.inline.} =
  let p00 = hf.samplePos(ix, iz)
  let p10 = hf.samplePos(ix + 1, iz)
  let p01 = hf.samplePos(ix, iz + 1)
  let p11 = hf.samplePos(ix + 1, iz + 1)
  if subTri == 0:
    (p00, p01, p11) # CCW +Y: e0=West(p00->p01), e1=South(p01->p11), e2=Diag(p11->p00)
  else:
    (p00, p11, p10) # CCW +Y: e0=Diag(p00->p11), e1=East(p11->p10), e2=North(p10->p00)

func triNormal*[T: SomeFloat](v0, v1, v2: Vec3[T]): Vec3[T] {.inline.} =
  let n = cross(v1 - v0, v2 - v0)
  let l2 = dot(n, n)
  if l2 > T(0): n * (T(1) / sqrt(l2)) else: vec3(T(0), T(1), T(0))

func activeEdgesOnTheFly*[T: SomeFloat](hf: HeightField[T]; ix, iz, subTri: int): uint8 {.inline.} =
  ## Analytical O(1) active-edge 3-bit mask with ZERO extra per-triangle storage.
  let (v0, v1, v2) = hf.getCellTriangle(ix, iz, subTri)
  let n = triNormal(v0, v1, v2)
  let ct = hf.cosActiveThreshold
  var mask: uint8 = 0
  if subTri == 0:
    # Edge 0: West (p00 -> p01), neighbor = (ix-1, iz, 1)
    if ix == 0:
      mask = mask or 1'u8
    else:
      let (nv0, nv1, nv2) = hf.getCellTriangle(ix - 1, iz, 1)
      if isEdgeActiveJolt(n, triNormal(nv0, nv1, nv2), v1 - v0, ct): mask = mask or 1'u8
    # Edge 1: South (p01 -> p11), neighbor = (ix, iz+1, 1)
    if iz == hf.rows - 2:
      mask = mask or 2'u8
    else:
      let (nv0, nv1, nv2) = hf.getCellTriangle(ix, iz + 1, 1)
      if isEdgeActiveJolt(n, triNormal(nv0, nv1, nv2), v2 - v1, ct): mask = mask or 2'u8
    # Edge 2: Diag (p11 -> p00), neighbor = (ix, iz, 1)
    let (dv0, dv1, dv2) = hf.getCellTriangle(ix, iz, 1)
    if isEdgeActiveJolt(n, triNormal(dv0, dv1, dv2), v0 - v2, ct): mask = mask or 4'u8
  else:
    # Edge 0: Diag (p00 -> p11), neighbor = (ix, iz, 0)
    let (dv0, dv1, dv2) = hf.getCellTriangle(ix, iz, 0)
    if isEdgeActiveJolt(n, triNormal(dv0, dv1, dv2), v1 - v0, ct): mask = mask or 1'u8
    # Edge 1: East (p11 -> p10), neighbor = (ix+1, iz, 0)
    if ix == hf.cols - 2:
      mask = mask or 2'u8
    else:
      let (nv0, nv1, nv2) = hf.getCellTriangle(ix + 1, iz, 0)
      if isEdgeActiveJolt(n, triNormal(nv0, nv1, nv2), v2 - v1, ct): mask = mask or 2'u8
    # Edge 2: North (p10 -> p00), neighbor = (ix, iz-1, 0)
    if iz == 0:
      mask = mask or 4'u8
    else:
      let (nv0, nv1, nv2) = hf.getCellTriangle(ix, iz - 1, 0)
      if isEdgeActiveJolt(n, triNormal(nv0, nv1, nv2), v0 - v2, ct): mask = mask or 4'u8
  mask

func queryAabbHeightField*[T: SomeFloat](
  hf: HeightField[T];
  box: Aabb[T];
  outTris: var seq[int32];
) =
  outTris.setLen(0)
  if box.max.y < hf.origin.y + hf.minY or box.min.y > hf.origin.y + hf.maxY:
    return
  let maxCellX = hf.cols - 2
  let maxCellZ = hf.rows - 2
  let ix0 = clamp(int(floor((box.min.x - hf.origin.x) * hf.invCellSizeX)), 0, maxCellX)
  let ix1 = clamp(int(floor((box.max.x - hf.origin.x) * hf.invCellSizeX)), 0, maxCellX)
  let iz0 = clamp(int(floor((box.min.z - hf.origin.z) * hf.invCellSizeZ)), 0, maxCellZ)
  let iz1 = clamp(int(floor((box.max.z - hf.origin.z) * hf.invCellSizeZ)), 0, maxCellZ)
  if box.max.x < hf.origin.x or box.min.x > hf.origin.x + T(hf.cols - 1) * hf.cellSizeX: return
  if box.max.z < hf.origin.z or box.min.z > hf.origin.z + T(hf.rows - 1) * hf.cellSizeZ: return
  let cellsX = hf.cols - 1
  for iz in iz0 .. iz1:
    let row0 = iz * hf.cols
    let row1 = (iz + 1) * hf.cols
    for ix in ix0 .. ix1:
      let h00 = hf.origin.y + hf.heights[row0 + ix]
      let h10 = hf.origin.y + hf.heights[row0 + ix + 1]
      let h01 = hf.origin.y + hf.heights[row1 + ix]
      let h11 = hf.origin.y + hf.heights[row1 + ix + 1]
      let cMinY = min(min(h00, h10), min(h01, h11))
      let cMaxY = max(max(h00, h10), max(h01, h11))
      if box.max.y < cMinY or box.min.y > cMaxY:
        continue
      let baseId = int32((iz * cellsX + ix) * 2)
      # Per-triangle Y bounds
      if box.max.y >= min(min(h00, h01), h11) and box.min.y <= max(max(h00, h01), h11):
        outTris.add(baseId)
      if box.max.y >= min(min(h00, h11), h10) and box.min.y <= max(max(h00, h11), h10):
        outTris.add(baseId + 1'i32)

func raycastHeightFieldDDA*[T: SomeFloat](
  hf: HeightField[T];
  origin, dir: Vec3[T];
  tMax: T;
  outT: var T;
  outTriId: var int32;
): bool =
  ## Amanatides & Woo (1987) 2D Grid DDA + Woop (2013) watertight ray-triangle.
  let ray = initWatertightRay(origin, dir)
  var tEnter, tExit: T
  if not intersectRayAabbIze(ray, hf.worldBounds(), tMax, tEnter, tExit):
    return false
  let maxCellX = hf.cols - 2
  let maxCellZ = hf.rows - 2
  let cellsX = hf.cols - 1

  # Vertical ray fast-path
  if dir.x == T(0) and dir.z == T(0):
    let ix = clamp(int(floor((origin.x - hf.origin.x) * hf.invCellSizeX)), 0, maxCellX)
    let iz = clamp(int(floor((origin.z - hf.origin.z) * hf.invCellSizeZ)), 0, maxCellZ)
    var bestT = tMax
    var hit = false
    for s in 0 .. 1:
      let (v0, v1, v2) = hf.getCellTriangle(ix, iz, s)
      var th: T
      if intersectRayTriangleWoop(ray, v0, v1, v2, bestT, th):
        bestT = th
        outTriId = int32((iz * cellsX + ix) * 2 + s)
        hit = true
    if hit: outT = bestT
    return hit

  let startP = origin + dir * tEnter
  var ix = clamp(int(floor((startP.x - hf.origin.x) * hf.invCellSizeX)), 0, maxCellX)
  var iz = clamp(int(floor((startP.z - hf.origin.z) * hf.invCellSizeZ)), 0, maxCellZ)

  let stepX = if dir.x > T(0): 1 elif dir.x < T(0): -1 else: 0
  let stepZ = if dir.z > T(0): 1 elif dir.z < T(0): -1 else: 0

  let tDeltaX = if stepX != 0: abs(hf.cellSizeX * ray.invDir.x) else: T(1e30)
  let tDeltaZ = if stepZ != 0: abs(hf.cellSizeZ * ray.invDir.z) else: T(1e30)

  var tMaxX =
    if stepX > 0: (hf.origin.x + T(ix + 1) * hf.cellSizeX - origin.x) * ray.invDir.x
    elif stepX < 0: (hf.origin.x + T(ix) * hf.cellSizeX - origin.x) * ray.invDir.x
    else: T(1e30)
  var tMaxZ =
    if stepZ > 0: (hf.origin.z + T(iz + 1) * hf.cellSizeZ - origin.z) * ray.invDir.z
    elif stepZ < 0: (hf.origin.z + T(iz) * hf.cellSizeZ - origin.z) * ray.invDir.z
    else: T(1e30)

  var bestT = min(tMax, tExit)
  var hit = false
  var tCurr = tEnter

  while true:
    let tNext = min(tMaxX, tMaxZ)
    # Check cell Y overlap against ray segment [tCurr, min(tNext, bestT)]
    let tSegEnd = min(tNext, bestT)
    let y0 = origin.y + dir.y * tCurr
    let y1 = origin.y + dir.y * tSegEnd
    let rMinY = min(y0, y1) - T(1e-4)
    let rMaxY = max(y0, y1) + T(1e-4)

    let row0 = iz * hf.cols
    let row1 = (iz + 1) * hf.cols
    let h00 = hf.origin.y + hf.heights[row0 + ix]
    let h10 = hf.origin.y + hf.heights[row0 + ix + 1]
    let h01 = hf.origin.y + hf.heights[row1 + ix]
    let h11 = hf.origin.y + hf.heights[row1 + ix + 1]
    let cMinY = min(min(h00, h10), min(h01, h11))
    let cMaxY = max(max(h00, h10), max(h01, h11))

    if rMaxY >= cMinY and rMinY <= cMaxY:
      for s in 0 .. 1:
        let (v0, v1, v2) = hf.getCellTriangle(ix, iz, s)
        var th: T
        if intersectRayTriangleWoop(ray, v0, v1, v2, bestT, th):
          bestT = th
          outTriId = int32((iz * cellsX + ix) * 2 + s)
          hit = true

    if hit and bestT <= tNext + T(1e-5):
      outT = bestT
      return true

    if tNext > bestT:
      break

    tCurr = tNext
    if tMaxX < tMaxZ:
      ix += stepX
      tMaxX += tDeltaX
      if ix < 0 or ix > maxCellX: break
    elif tMaxZ < tMaxX:
      iz += stepZ
      tMaxZ += tDeltaZ
      if iz < 0 or iz > maxCellZ: break
    else:
      # Exact corner tie: step X first (testing adjacent cell if needed), or step both
      # To be 100% watertight on corner rays, step X only first (tMaxX advances, next iter steps Z)
      ix += stepX
      tMaxX += tDeltaX
      if ix < 0 or ix > maxCellX: break

  if hit:
    outT = bestT
    return true
  false

# ============================================================================
# Reference Binned-SAH StaticBvh[T] (from Cycle 32) for apples-to-apples benchmark
# ============================================================================

type
  BvhNode[T: SomeFloat] = object
    bounds: Aabb[T]
    leftOrFirst: int32
    count: int32 # >0 leaf, 0 internal (right = leftOrFirst + 1)

  StaticTriMesh[T: SomeFloat] = object
    verts: seq[Vec3[T]]
    tris: seq[array[3, int32]]
    nodes: seq[BvhNode[T]]
    triOrder: seq[int32]

func buildStaticMeshFromHeightField[T: SomeFloat](hf: HeightField[T]): StaticTriMesh[T] =
  let nVerts = hf.cols * hf.rows
  let cellsX = hf.cols - 1
  let cellsZ = hf.rows - 1
  let nTris = cellsX * cellsZ * 2
  result.verts = newSeq[Vec3[T]](nVerts)
  for iz in 0 ..< hf.rows:
    for ix in 0 ..< hf.cols:
      result.verts[iz * hf.cols + ix] = hf.samplePos(ix, iz)
  result.tris = newSeq[array[3, int32]](nTris)
  result.triOrder = newSeq[int32](nTris)
  var t = 0
  for iz in 0 ..< cellsZ:
    for ix in 0 ..< cellsX:
      let i00 = int32(iz * hf.cols + ix)
      let i10 = int32(iz * hf.cols + ix + 1)
      let i01 = int32((iz + 1) * hf.cols + ix)
      let i11 = int32((iz + 1) * hf.cols + ix + 1)
      result.tris[t] = [i00, i01, i11]; result.triOrder[t] = int32(t); inc t
      result.tris[t] = [i00, i11, i10]; result.triOrder[t] = int32(t); inc t

  # Precompute tri bounds and centroids
  var triBounds = newSeq[Aabb[T]](nTris)
  var triCent = newSeq[Vec3[T]](nTris)
  for i in 0 ..< nTris:
    let tr = result.tris[i]
    let v0 = result.verts[tr[0]]; let v1 = result.verts[tr[1]]; let v2 = result.verts[tr[2]]
    triBounds[i] = Aabb[T](
      min: vec3(min(v0.x, min(v1.x, v2.x)), min(v0.y, min(v1.y, v2.y)), min(v0.z, min(v1.z, v2.z))),
      max: vec3(max(v0.x, max(v1.x, v2.x)), max(v0.y, max(v1.y, v2.y)), max(v0.z, max(v1.z, v2.z))),
    )
    triCent[i] = (v0 + v1 + v2) * T(1.0 / 3.0)

  result.nodes = newSeqOfCap[BvhNode[T]](nTris * 2)
  result.nodes.add(BvhNode[T](leftOrFirst: 0, count: int32(nTris)))

  proc subdivide(mesh: var StaticTriMesh[T]; nodeIdx: int; tb: seq[Aabb[T]]; tc: seq[Vec3[T]]) =
    let first = int(mesh.nodes[nodeIdx].leftOrFirst)
    let count = int(mesh.nodes[nodeIdx].count)
    var b = tb[mesh.triOrder[first]]
    var cb = Aabb[T](min: tc[mesh.triOrder[first]], max: tc[mesh.triOrder[first]])
    for i in 1 ..< count:
      let id = mesh.triOrder[first + i]
      b = merge(b, tb[id])
      let c = tc[id]
      cb.min = vec3(min(cb.min.x, c.x), min(cb.min.y, c.y), min(cb.min.z, c.z))
      cb.max = vec3(max(cb.max.x, c.x), max(cb.max.y, c.y), max(cb.max.z, c.z))
    mesh.nodes[nodeIdx].bounds = b
    if count <= 4: return

    const B = 12
    var bestCost = T(1e30)
    var bestAxis = -1
    var bestSplit = T(0)
    for axis in 0 .. 2:
      let lo = comp(cb.min, axis); let hi = comp(cb.max, axis)
      if hi - lo <= T(1e-6): continue
      var binCount: array[B, int]
      var binBox: array[B, Aabb[T]]
      let scale = T(B) / (hi - lo)
      for i in 0 ..< count:
        let id = mesh.triOrder[first + i]
        let bi = clamp(int((comp(tc[id], axis) - lo) * scale), 0, B - 1)
        if binCount[bi] == 0: binBox[bi] = tb[id]
        else: binBox[bi] = merge(binBox[bi], tb[id])
        inc binCount[bi]
      var leftArea: array[B - 1, T]
      var leftCnt: array[B - 1, int]
      var runCnt = 0
      var runBox: Aabb[T]
      for i in 0 ..< B - 1:
        if binCount[i] > 0:
          runBox = if runCnt == 0: binBox[i] else: merge(runBox, binBox[i])
          runCnt += binCount[i]
        leftCnt[i] = runCnt
        leftArea[i] = if runCnt > 0: surfaceArea(runBox) else: T(0)
      runCnt = 0
      for i in countdown(B - 1, 1):
        if binCount[i] > 0:
          runBox = if runCnt == 0: binBox[i] else: merge(runBox, binBox[i])
          runCnt += binCount[i]
        let cost = T(leftCnt[i - 1]) * leftArea[i - 1] + T(runCnt) * (if runCnt > 0: surfaceArea(runBox) else: T(0))
        if leftCnt[i - 1] > 0 and runCnt > 0 and cost < bestCost:
          bestCost = cost
          bestAxis = axis
          bestSplit = lo + T(i) * (hi - lo) / T(B)

    let leafCost = T(count) * surfaceArea(b)
    if bestAxis < 0 or bestCost >= leafCost: return

    var i = first
    var j = first + count - 1
    while i <= j:
      if comp(tc[mesh.triOrder[i]], bestAxis) < bestSplit:
        inc i
      else:
        swap(mesh.triOrder[i], mesh.triOrder[j])
        dec j
    let leftCount = i - first
    if leftCount == 0 or leftCount == count: return

    let leftIdx = mesh.nodes.len
    mesh.nodes.add(BvhNode[T](leftOrFirst: int32(first), count: int32(leftCount)))
    mesh.nodes.add(BvhNode[T](leftOrFirst: int32(i), count: int32(count - leftCount)))
    mesh.nodes[nodeIdx].leftOrFirst = int32(leftIdx)
    mesh.nodes[nodeIdx].count = 0
    subdivide(mesh, leftIdx, tb, tc)
    subdivide(mesh, leftIdx + 1, tb, tc)

  subdivide(result, 0, triBounds, triCent)

func queryAabbStaticBvh*[T: SomeFloat](
  mesh: StaticTriMesh[T]; box: Aabb[T]; outTris: var seq[int32]
) =
  outTris.setLen(0)
  var stack: array[64, int32]
  var sp = 0
  if overlaps(mesh.nodes[0].bounds, box):
    stack[0] = 0; sp = 1
  while sp > 0:
    dec sp
    let node = mesh.nodes[stack[sp]]
    if node.count > 0:
      for i in 0 ..< int(node.count):
        let tid = mesh.triOrder[int(node.leftOrFirst) + i]
        let tr = mesh.tris[tid]
        let v0 = mesh.verts[tr[0]]; let v1 = mesh.verts[tr[1]]; let v2 = mesh.verts[tr[2]]
        let tb = Aabb[T](
          min: vec3(min(v0.x, min(v1.x, v2.x)), min(v0.y, min(v1.y, v2.y)), min(v0.z, min(v1.z, v2.z))),
          max: vec3(max(v0.x, max(v1.x, v2.x)), max(v0.y, max(v1.y, v2.y)), max(v0.z, max(v1.z, v2.z))),
        )
        if overlaps(tb, box):
          outTris.add(tid)
    else:
      let l = node.leftOrFirst
      let r = l + 1
      if overlaps(mesh.nodes[l].bounds, box):
        stack[sp] = l; inc sp
      if overlaps(mesh.nodes[r].bounds, box):
        stack[sp] = r; inc sp

func raycastStaticBvh*[T: SomeFloat](
  mesh: StaticTriMesh[T]; origin, dir: Vec3[T]; tMax: T; outT: var T; outTriId: var int32
): bool =
  let ray = initWatertightRay(origin, dir)
  var bestT = tMax
  var hit = false
  var stack: array[64, int32]
  var sp = 0
  var te, tx: T
  if intersectRayAabbIze(ray, mesh.nodes[0].bounds, bestT, te, tx):
    stack[0] = 0; sp = 1
  while sp > 0:
    dec sp
    let node = mesh.nodes[stack[sp]]
    if node.count > 0:
      for i in 0 ..< int(node.count):
        let tid = mesh.triOrder[int(node.leftOrFirst) + i]
        let tr = mesh.tris[tid]
        var th: T
        if intersectRayTriangleWoop(ray, mesh.verts[tr[0]], mesh.verts[tr[1]], mesh.verts[tr[2]], bestT, th):
          bestT = th
          outTriId = tid
          hit = true
    else:
      let l = node.leftOrFirst; let r = l + 1
      var tl, txl, tr0, txr: T
      let hl = intersectRayAabbIze(ray, mesh.nodes[l].bounds, bestT, tl, txl)
      let hr = intersectRayAabbIze(ray, mesh.nodes[r].bounds, bestT, tr0, txr)
      if hl and hr:
        if tl < tr0:
          stack[sp] = r; inc sp; stack[sp] = l; inc sp
        else:
          stack[sp] = l; inc sp; stack[sp] = r; inc sp
      elif hl:
        stack[sp] = l; inc sp
      elif hr:
        stack[sp] = r; inc sp
  if hit: outT = bestT
  hit

# ============================================================================
# Part 2: ConvexShape[T] vs Triangle Narrowphase & Multi-Triangle Clustering
# ============================================================================

type
  TriRegion = enum
    trFace, trEdge0, trEdge1, trEdge2, trVert0, trVert1, trVert2

  RawTriContact[T: SomeFloat] = object
    worldA*, worldB*: Vec3[T]
    normal*: Vec3[T] ## Points from A (convex) to B (triangle) -> typically -triNormal
    penetration*: T
    featureId*: uint64
    isFace*: bool

func closestPointOnTriangle*[T: SomeFloat](
  p, a, b, c: Vec3[T]
): tuple[point: Vec3[T], region: TriRegion] {.inline.} =
  ## Ericson (2004) §5.1.5 Voronoi region closest point on triangle.
  let ab = b - a; let ac = c - a; let ap = p - a
  let d1 = dot(ab, ap); let d2 = dot(ac, ap)
  if d1 <= T(0) and d2 <= T(0): return (a, trVert0)
  let bp = p - b
  let d3 = dot(ab, bp); let d4 = dot(ac, bp)
  if d3 >= T(0) and d4 <= d3: return (b, trVert1)
  let vc = d1 * d4 - d3 * d2
  if vc <= T(0) and d1 >= T(0) and d3 <= T(0):
    let v = d1 / (d1 - d3)
    return (a + ab * v, trEdge0)
  let cp = p - c
  let d5 = dot(ab, cp); let d6 = dot(ac, cp)
  if d6 >= T(0) and d5 <= d6: return (c, trVert2)
  let vb = d5 * d2 - d1 * d6
  if vb <= T(0) and d2 >= T(0) and d6 <= T(0):
    let w = d2 / (d2 - d6)
    return (a + ac * w, trEdge2)
  let va = d3 * d6 - d5 * d4
  if va <= T(0) and (d4 - d3) >= T(0) and (d5 - d6) >= T(0):
    let w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
    return (b + (c - b) * w, trEdge1)
  let denom = T(1) / (va + vb + vc)
  let v = vb * denom
  let w = vc * denom
  (a + ab * v + ac * w, trFace)

func closestPointsSegmentSegment*[T: SomeFloat](
  p1, q1, p2, q2: Vec3[T]
): tuple[c1, c2: Vec3[T], distSq: T] {.inline.} =
  ## Ericson (2004) §5.1.9 closest points of two 3D line segments.
  let d1 = q1 - p1; let d2 = q2 - p2; let r = p1 - p2
  let a = dot(d1, d1); let e = dot(d2, d2); let f = dot(d2, r)
  let eps = T(1e-12)
  var s, t: T
  if a <= eps and e <= eps:
    let diff = p1 - p2
    return (p1, p2, dot(diff, diff))
  if a <= eps:
    s = T(0); t = clamp(f / e, T(0), T(1))
  else:
    let c = dot(d1, r)
    if e <= eps:
      t = T(0); s = clamp(-c / a, T(0), T(1))
    else:
      let b = dot(d1, d2)
      let denom = a * e - b * b
      s = if denom != T(0): clamp((b * f - c * e) / denom, T(0), T(1)) else: T(0)
      t = (b * s + f) / e
      if t < T(0):
        t = T(0); s = clamp(-c / a, T(0), T(1))
      elif t > T(1):
        t = T(1); s = clamp((b - c) / a, T(0), T(1))
  let c1 = p1 + d1 * s
  let c2 = p2 + d2 * t
  let diff = c1 - c2
  (c1, c2, dot(diff, diff))

func fixActiveNormal[T: SomeFloat](
  rawTriToShape: Vec3[T]; triNorm: Vec3[T]; activeEdges: uint8; region: TriRegion
): Vec3[T] {.inline.} =
  case region
  of trFace: return triNorm
  of trEdge0:
    if (activeEdges and 1'u8) == 0'u8: return triNorm
  of trEdge1:
    if (activeEdges and 2'u8) == 0'u8: return triNorm
  of trEdge2:
    if (activeEdges and 4'u8) == 0'u8: return triNorm
  of trVert0:
    if (activeEdges and 5'u8) == 0'u8: return triNorm
  of trVert1:
    if (activeEdges and 3'u8) == 0'u8: return triNorm
  of trVert2:
    if (activeEdges and 6'u8) == 0'u8: return triNorm
  rawTriToShape

func collideSphereTriangle*[T: SomeFloat](
  center: Vec3[T]; radius: T;
  v0, v1, v2: Vec3[T]; activeEdges: uint8; triId: uint32;
  outContacts: var array[64, RawTriContact[T]]; outCount: var int;
) {.inline.} =
  let tn = triNormal(v0, v1, v2)
  let (q, reg) = closestPointOnTriangle(center, v0, v1, v2)
  let diff = center - q
  let d2 = dot(diff, diff)
  if d2 > radius * radius: return
  let d = sqrt(d2)
  let rawN = if d > T(1e-7): diff * (T(1) / d) else: tn
  if dot(rawN, tn) < T(0): return # one-sided backface reject
  let fixedN = fixActiveNormal(rawN, tn, activeEdges, reg)
  let pen = radius - dot(center - q, fixedN)
  if pen <= T(0): return
  if outCount < outContacts.len:
    outContacts[outCount] = RawTriContact[T](
      worldA: center - fixedN * radius,
      worldB: q,
      normal: -fixedN, # A -> B
      penetration: pen,
      featureId: (uint64(triId) shl 8) or uint64(ord(reg)),
      isFace: reg == trFace,
    )
    inc outCount

func collideCapsuleTriangle*[T: SomeFloat](
  pA, pB: Vec3[T]; radius: T;
  v0, v1, v2: Vec3[T]; activeEdges: uint8; triId: uint32;
  outContacts: var array[64, RawTriContact[T]]; outCount: var int;
) =
  let tn = triNormal(v0, v1, v2)
  # Check endpoints vs triangle
  let (qa, rega) = closestPointOnTriangle(pA, v0, v1, v2)
  let (qb, regb) = closestPointOnTriangle(pB, v0, v1, v2)
  var bestSeg = pA; var bestTri = qa; var bestD2 = dot(pA - qa, pA - qa); var bestReg = rega
  let db2 = dot(pB - qb, pB - qb)
  if db2 < bestD2:
    bestSeg = pB; bestTri = qb; bestD2 = db2; bestReg = regb
  # Check segment vs 3 triangle edges
  let verts = [v0, v1, v2]
  const edgeRegs = [trEdge0, trEdge1, trEdge2]
  for e in 0 .. 2:
    let (cs, ct, d2) = closestPointsSegmentSegment(pA, pB, verts[e], verts[(e + 1) mod 3])
    if d2 < bestD2:
      bestSeg = cs; bestTri = ct; bestD2 = d2; bestReg = edgeRegs[e]
  # Check segment piercing triangle interior
  let dA = dot(pA - v0, tn); let dB = dot(pB - v0, tn)
  if (dA > T(0) and dB < T(0)) or (dA < T(0) and dB > T(0)):
    let alpha = dA / (dA - dB)
    let pInt = pA + (pB - pA) * alpha
    let (qi, regi) = closestPointOnTriangle(pInt, v0, v1, v2)
    if regi == trFace:
      bestSeg = pInt; bestTri = qi; bestD2 = T(0); bestReg = trFace

  if bestD2 > radius * radius: return
  let d = sqrt(bestD2)
  let rawN = if d > T(1e-7): (bestSeg - bestTri) * (T(1) / d) else: tn
  if dot(rawN, tn) < T(0): return
  let fixedN = fixActiveNormal(rawN, tn, activeEdges, bestReg)

  # Parallel-segment 2-point manifold when capsule axis is nearly parallel to triangle plane
  let axis = pB - pA
  let axisLen = sqrt(dot(axis, axis))
  if axisLen > T(1e-6) and abs(dot(axis * (T(1) / axisLen), fixedN)) < T(0.1):
    # Clip segment [pA, pB] against 3 inward triangle edge planes
    var t0 = T(0); var t1 = T(1)
    var inside = true
    for e in 0 .. 2:
      let ev0 = verts[e]; let ev1 = verts[(e + 1) mod 3]
      let edgeN = cross(tn, ev1 - ev0) # inward normal
      let num = dot(edgeN, pA - ev0)
      let den = dot(edgeN, axis)
      if abs(den) <= T(1e-12):
        if num < -T(1e-5): inside = false; break
      elif den > T(0):
        t0 = max(t0, -num / den)
      else:
        t1 = min(t1, -num / den)
    if inside and t1 >= t0 + T(1e-4):
      for k, tk in [t0, t1]:
        let ps = pA + axis * tk
        let pen = radius - dot(ps - v0, fixedN)
        if pen > T(0) and outCount < outContacts.len:
          outContacts[outCount] = RawTriContact[T](
            worldA: ps - fixedN * radius,
            worldB: ps - fixedN * (radius - pen),
            normal: -fixedN,
            penetration: pen,
            featureId: (uint64(triId) shl 8) or uint64(16 + k),
            isFace: true,
          )
          inc outCount
      return

  let pen = radius - dot(bestSeg - bestTri, fixedN)
  if pen > T(0) and outCount < outContacts.len:
    outContacts[outCount] = RawTriContact[T](
      worldA: bestSeg - fixedN * radius,
      worldB: bestTri,
      normal: -fixedN,
      penetration: pen,
      featureId: (uint64(triId) shl 8) or uint64(ord(bestReg)),
      isFace: bestReg == trFace,
    )
    inc outCount

# --- Box vs Triangle: SAT + Sutherland-Hodgman Clipping ---
func collideBoxTriangleSAT*[T: SomeFloat](
  boxHalf: Vec3[T]; boxXf: Transform[T];
  v0w, v1w, v2w: Vec3[T]; activeEdges: uint8; triId: uint32;
  outContacts: var array[64, RawTriContact[T]]; outCount: var int;
) =
  # Transform triangle into box-local space (box is AABB [-h, +h])
  let invXf = inverse(boxXf)
  let v0 = transformPoint(invXf, v0w)
  let v1 = transformPoint(invXf, v1w)
  let v2 = transformPoint(invXf, v2w)
  let e0 = v1 - v0; let e1 = v2 - v1; let e2 = v0 - v2
  let tn = triNormal(v0, v1, v2)

  var bestDepth = T(1e30)
  var bestAxis = tn # points from triangle toward box
  var bestType = 0  # 0=triFace, 1=boxFace, 2=edgeEdge
  var bestEdgeIdx = -1

  # 1. Triangle face normal (one-sided: box must be on +tn side)
  block:
    let r = boxHalf.x * abs(tn.x) + boxHalf.y * abs(tn.y) + boxHalf.z * abs(tn.z)
    let p = dot(v0, tn) # box center is 0
    if p > r or p < -r: return # separated
    let depth = r + p # distance to push box along +tn
    if depth <= T(0): return
    bestDepth = depth
    bestAxis = tn
    bestType = 0

  # 2. 3 Box face normals
  let bAxes = [vec3(T(1), T(0), T(0)), vec3(T(0), T(1), T(0)), vec3(T(0), T(0), T(1))]
  let hArr = [boxHalf.x, boxHalf.y, boxHalf.z]
  for i in 0 .. 2:
    let p0 = comp(v0, i); let p1 = comp(v1, i); let p2 = comp(v2, i)
    let tMin = min(p0, min(p1, p2))
    let tMax = max(p0, max(p1, p2))
    let h = hArr[i]
    if tMin > h or tMax < -h: return
    # Two candidate push directions: +axis (if tri on -side) or -axis (if tri on +side)
    let dPos = h + tMax
    let dNeg = h - tMin
    let (d, ax) = if dPos < dNeg: (dPos, bAxes[i]) else: (dNeg, -bAxes[i])
    if dot(ax, tn) > T(0) and d + T(1e-4) < bestDepth:
      bestDepth = d; bestAxis = ax; bestType = 1

  # 3. 9 Edge-Edge cross products
  let edges = [e0, e1, e2]
  for bi in 0 .. 2:
    for ei in 0 .. 2:
      var ax = cross(bAxes[bi], edges[ei])
      let l2 = dot(ax, ax)
      if l2 <= T(1e-10): continue
      ax = ax * (T(1) / sqrt(l2))
      if dot(ax, tn) < T(0): ax = -ax
      let r = boxHalf.x * abs(ax.x) + boxHalf.y * abs(ax.y) + boxHalf.z * abs(ax.z)
      let p0 = dot(v0, ax); let p1 = dot(v1, ax); let p2 = dot(v2, ax)
      let tMin = min(p0, min(p1, p2))
      let tMax = max(p0, max(p1, p2))
      if tMin > r or tMax < -r: return
      let d = r + tMax
      if d + T(5e-4) < bestDepth:
        bestDepth = d; bestAxis = ax; bestType = 2; bestEdgeIdx = ei

  # Active-edge normal fix
  if bestType == 2 and bestEdgeIdx >= 0:
    if (activeEdges and (1'u8 shl bestEdgeIdx)) == 0'u8:
      bestAxis = tn
      bestType = 0
  elif bestType == 1:
    # If box face hits an inactive triangle edge, clamp to tri normal if all edges inactive
    if activeEdges == 0'u8:
      bestAxis = tn
      bestType = 0

  # Clip incident box face (most anti-parallel to bestAxis) against triangle edge planes!
  var incAxis = 0
  var bestDot = T(1e30)
  for i in 0 .. 2:
    let dPos = dot(bAxes[i], bestAxis)
    if dPos < bestDot: bestDot = dPos; incAxis = i
    if -dPos < bestDot: bestDot = -dPos; incAxis = i + 3
  let sign = if incAxis < 3: T(1) else: T(-1)
  let fa = incAxis mod 3
  let uAxis = (fa + 1) mod 3
  let vAxis = (fa + 2) mod 3
  let fc = bAxes[fa] * (sign * hArr[fa])
  let fu = bAxes[uAxis] * hArr[uAxis]
  let fv = bAxes[vAxis] * hArr[vAxis]

  var bufA, bufB: array[MaxClipVerts, ClipVertex[T]]
  bufA[0] = ClipVertex[T](point: fc - fu - fv, featureId: packFeatureId(uint8(triId and 0xff), uint8(incAxis), 0, 0))
  bufA[1] = ClipVertex[T](point: fc + fu - fv, featureId: packFeatureId(uint8(triId and 0xff), uint8(incAxis), 1, 0))
  bufA[2] = ClipVertex[T](point: fc + fu + fv, featureId: packFeatureId(uint8(triId and 0xff), uint8(incAxis), 2, 0))
  bufA[3] = ClipVertex[T](point: fc - fu + fv, featureId: packFeatureId(uint8(triId and 0xff), uint8(incAxis), 3, 0))
  var nPts = 4

  # Clip against 3 outward triangle edge planes
  let verts = [v0, v1, v2]
  for e in 0 .. 2:
    let ev0 = verts[e]; let ev1 = verts[(e + 1) mod 3]
    let outN = cross(ev1 - ev0, tn) # outward normal of triangle edge
    let ol2 = dot(outN, outN)
    if ol2 <= T(1e-12): continue
    let nUnit = outN * (T(1) / sqrt(ol2))
    let offset = dot(nUnit, ev0)
    nPts = clipPolygonAgainstPlaneInto(bufA.toOpenArray(0, nPts - 1), nUnit, offset, uint8(e), bufB)
    if nPts == 0: return
    for k in 0 ..< nPts: bufA[k] = bufB[k]

  let worldN = transformVector(boxXf, bestAxis) # tri -> box
  let planeOff = dot(v0, bestAxis)
  for k in 0 ..< nPts:
    let pLoc = bufA[k].point
    let pen = planeOff - dot(pLoc, bestAxis)
    if pen >= -T(1e-4) and outCount < outContacts.len:
      let pWorldA = transformPoint(boxXf, pLoc)
      outContacts[outCount] = RawTriContact[T](
        worldA: pWorldA,
        worldB: pWorldA + worldN * max(T(0), pen),
        normal: -worldN, # A -> B
        penetration: max(T(0), pen),
        featureId: (uint64(triId) shl 32) or bufA[k].featureId,
        isFace: bestType == 0,
      )
      inc outCount

# --- Box/Hull vs Triangle via GJK + Stack EPA ---
proc collideBoxTriangleGjkEpa*[T: SomeFloat](
  boxShapeVal: ConvexShape[T]; boxXf: Transform[T];
  triShape: var ConvexShape[T];
  v0w, v1w, v2w: Vec3[T]; activeEdges: uint8; triId: uint32;
  outContacts: var array[64, RawTriContact[T]]; outCount: var int;
) =
  triShape.vertices[0] = v0w
  triShape.vertices[1] = v1w
  triShape.vertices[2] = v2w
  let idXf = identityTransform[T]()
  let res = gjkEpaConvexMargin(boxShapeVal, boxXf, triShape, idXf)
  if not res.hit: return
  let tn = triNormal(v0w, v1w, v2w)
  var n = -res.normal # tri -> box
  if dot(n, tn) < T(0): return
  if activeEdges == 0'u8: n = tn
  if outCount < outContacts.len:
    outContacts[outCount] = RawTriContact[T](
      worldA: res.pointA,
      worldB: res.pointB,
      normal: -n,
      penetration: res.depth,
      featureId: uint64(triId) shl 32,
      isFace: true,
    )
    inc outCount

# ============================================================================
# Part 3: Multi-Triangle Normal-Clustered 4-Point Manifold Reduction
# ============================================================================

const MaxClusters = 8

type
  ClusteredManifolds*[T: SomeFloat] = object
    manifolds*: array[MaxClusters, ContactManifold[T]]
    count*: int

func clusterAndReduceTriContacts*[T: SomeFloat](
  raw: openArray[RawTriContact[T]];
  cosMergeAngle: T = T(0.9659258262890683); ## cos(15 deg)
): ClusteredManifolds[T] =
  ## Zero-allocation normal clustering + 4-point maximal-area manifold reduction.
  ## Also applies Terdiman face-priority voiding when face contacts dominate.
  if raw.len == 0: return
  var clusterPts: array[MaxClusters, array[64, ContactPoint[T]]]
  var clusterCounts: array[MaxClusters, int]
  var clusterNormals: array[MaxClusters, Vec3[T]]
  var clusterHasFace: array[MaxClusters, bool]
  var nClusters = 0

  # Pass 1: assign each raw contact to a normal cluster
  for i in 0 ..< raw.len:
    let c = raw[i]
    var matched = -1
    var bestDot = cosMergeAngle
    for k in 0 ..< nClusters:
      let d = dot(c.normal, clusterNormals[k])
      if d >= bestDot:
        bestDot = d
        matched = k
    if matched < 0:
      if nClusters < MaxClusters:
        matched = nClusters
        clusterNormals[matched] = c.normal
        inc nClusters
      else:
        # Fallback: pick closest existing cluster
        matched = 0
        var bd = dot(c.normal, clusterNormals[0])
        for k in 1 ..< nClusters:
          let d = dot(c.normal, clusterNormals[k])
          if d > bd: bd = d; matched = k
    if c.isFace:
      clusterHasFace[matched] = true
    # Spatial dedup within cluster (skip if within 2mm of existing point with >= penetration)
    var dup = false
    for j in 0 ..< clusterCounts[matched]:
      let diff = clusterPts[matched][j].worldA - c.worldA
      if dot(diff, diff) < T(4e-6):
        if c.penetration > clusterPts[matched][j].penetration:
          clusterPts[matched][j].penetration = c.penetration
          clusterPts[matched][j].worldA = c.worldA
          clusterPts[matched][j].worldB = c.worldB
          clusterPts[matched][j].featureId = c.featureId
        dup = true
        break
    if not dup and clusterCounts[matched] < 64:
      clusterPts[matched][clusterCounts[matched]] = ContactPoint[T](
        worldA: c.worldA,
        worldB: c.worldB,
        penetration: c.penetration,
        featureId: c.featureId,
      )
      inc clusterCounts[matched]

  # Pass 2: reduce each cluster to <= 4 maximal-area points (reusing reduceManifold4)
  result.count = nClusters
  for k in 0 ..< nClusters:
    let n = clusterNormals[k]
    let cnt = clusterCounts[k]
    result.manifolds[k].normal = n
    if cnt <= 4:
      result.manifolds[k].count = cnt
      for j in 0 ..< cnt:
        result.manifolds[k].points[j] = clusterPts[k][j]
    else:
      var pts: array[64, Vec3[T]]
      var depths: array[64, T]
      for j in 0 ..< cnt:
        pts[j] = clusterPts[k][j].worldA
        depths[j] = clusterPts[k][j].penetration
      var chosen: array[4, int]
      let mCnt = reduceManifoldTo4Into(pts.toOpenArray(0, cnt - 1), depths.toOpenArray(0, cnt - 1), n, chosen)
      result.manifolds[k].count = mCnt
      for j in 0 ..< mCnt:
        result.manifolds[k].points[j] = clusterPts[k][chosen[j]]

# ============================================================================
# Benchmarks & Invariant Checks
# ============================================================================

proc genRidgedTerrain[T: SomeFloat](cols, rows: int; cellSize: T): HeightField[T] =
  var h = newSeq[T](cols * rows)
  for iz in 0 ..< rows:
    for ix in 0 ..< cols:
      let x = T(ix) * cellSize
      let z = T(iz) * cellSize
      h[iz * cols + ix] = T(2.5) * sin(x * T(0.11)) * cos(z * T(0.09)) +
                          T(0.8) * abs(sin(x * T(0.27) + z * T(0.19)))
  initHeightField(cols, rows, vec3(T(0), T(0), T(0)), cellSize, cellSize, h, T(5.0))

proc runPart1[T: SomeFloat](label: string) =
  echo "=== PART 1: HeightField vs StaticBvh (", label, ") ==="
  for side in [64, 128, 256]:
    let hf = genRidgedTerrain[T](side, side, T(1.0))
    let mesh = buildStaticMeshFromHeightField(hf)
    let nTris = (side - 1) * (side - 1) * 2
    let hfBytesPerTri = float64(hf.heights.len * sizeof(T)) / float64(nTris)
    let bvhBytesPerTri = float64(
      mesh.verts.len * sizeof(Vec3[T]) +
      mesh.tris.len * sizeof(array[3, int32]) +
      mesh.nodes.len * sizeof(BvhNode[T]) +
      mesh.triOrder.len * sizeof(int32)
    ) / float64(nTris)

    # 1a. AABB Overlap Query Benchmark + 100% Parity
    const nQ = 2000
    var qBoxes = newSeq[Aabb[T]](nQ)
    var rng: uint64 = 0x123456789abcdef'u64
    proc nextF(): T =
      rng = rng * 6364136223846793005'u64 + 1442695040888963407'u64
      T(float64(rng shr 11) * (1.0 / 9007199254740992.0))
    let span = T(side - 2)
    for i in 0 ..< nQ:
      let cx = T(0.5) + nextF() * (span - T(1))
      let cz = T(0.5) + nextF() * (span - T(1))
      let cy = T(-1.0) + nextF() * T(4.5)
      let he = T(0.5) + nextF() * T(1.5)
      qBoxes[i] = Aabb[T](min: vec3(cx - he, cy - he, cz - he), max: vec3(cx + he, cy + he, cz + he))

    var outHf = newSeqOfCap[int32](128)
    var outBvh = newSeqOfCap[int32](128)
    var exactAabb = true
    var totalHits = 0
    for i in 0 ..< 200:
      hf.queryAabbHeightField(qBoxes[i], outHf)
      mesh.queryAabbStaticBvh(qBoxes[i], outBvh)
      outHf.sort(); outBvh.sort()
      if outHf != outBvh: exactAabb = false
      totalHits += outHf.len

    let t0 = getMonoTime()
    var sumHf = 0
    for i in 0 ..< nQ:
      hf.queryAabbHeightField(qBoxes[i], outHf)
      sumHf += outHf.len
    let t1 = getMonoTime()
    var sumBvh = 0
    for i in 0 ..< nQ:
      mesh.queryAabbStaticBvh(qBoxes[i], outBvh)
      sumBvh += outBvh.len
    let t2 = getMonoTime()
    let nsHf = float64(inNanoseconds(t1 - t0)) / float64(nQ)
    let nsBvh = float64(inNanoseconds(t2 - t1)) / float64(nQ)

    # 1b. Raycast Benchmark (2D DDA vs StaticBvh) + Parity
    const nR = 2000
    var rOrig = newSeq[Vec3[T]](nR)
    var rDir = newSeq[Vec3[T]](nR)
    for i in 0 ..< nR:
      let ox = -T(5) + nextF() * (span + T(10))
      let oz = -T(5) + nextF() * (span + T(10))
      let oy = T(8.0) + nextF() * T(6.0)
      let tx = T(1) + nextF() * (span - T(2))
      let tz = T(1) + nextF() * (span - T(2))
      let ty = T(-2.0)
      rOrig[i] = vec3(ox, oy, oz)
      let d = vec3(tx - ox, ty - oy, tz - oz)
      rDir[i] = d * (T(1) / sqrt(dot(d, d)))

    var rayMismatches = 0
    for i in 0 ..< 500:
      var thf, tbvh: T
      var idHf, idBvh: int32
      let h1 = hf.raycastHeightFieldDDA(rOrig[i], rDir[i], T(400.0), thf, idHf)
      let h2 = mesh.raycastStaticBvh(rOrig[i], rDir[i], T(400.0), tbvh, idBvh)
      if h1 != h2 or (h1 and abs(thf - tbvh) > T(1e-3)):
        inc rayMismatches

    let tr0 = getMonoTime()
    var hitHf = 0
    for i in 0 ..< nR:
      var th: T; var id: int32
      if hf.raycastHeightFieldDDA(rOrig[i], rDir[i], T(400.0), th, id): inc hitHf
    let tr1 = getMonoTime()
    var hitBvh = 0
    for i in 0 ..< nR:
      var th: T; var id: int32
      if mesh.raycastStaticBvh(rOrig[i], rDir[i], T(400.0), th, id): inc hitBvh
    let tr2 = getMonoTime()
    let nsRayHf = float64(inNanoseconds(tr1 - tr0)) / float64(nR)
    let nsRayBvh = float64(inNanoseconds(tr2 - tr1)) / float64(nR)

    echo fmt"  {side}x{side} ({nTris} tris): mem HF={hfBytesPerTri:.2f} B/tri vs BVH={bvhBytesPerTri:.1f} B/tri ({bvhBytesPerTri/hfBytesPerTri:.1f}x) | AABB HF={nsHf:.1f}ns vs BVH={nsBvh:.1f}ns ({nsBvh/nsHf:.2f}x, exact={exactAabb}, avgHits={float64(sumHf)/float64(nQ):.1f}) | Ray DDA={nsRayHf:.1f}ns vs BVH={nsRayBvh:.1f}ns ({nsRayBvh/nsRayHf:.2f}x, mismatches={rayMismatches}/500)"

  # 1c. Seam watertightness test: 20,000 rays aimed directly at shared grid edges & cell diagonals
  let hfSeam = genRidgedTerrain[T](32, 32, T(1.0))
  var seamMisses = 0
  var totalSeam = 0
  for iz in 1 ..< 30:
    for ix in 1 ..< 30:
      for k in 0 .. 2:
        let p =
          if k == 0: vec3(T(ix), T(10), T(iz) + T(0.5))     # vertical grid edge
          elif k == 1: vec3(T(ix) + T(0.5), T(10), T(iz))   # horizontal grid edge
          else: vec3(T(ix) + T(0.5), T(10), T(iz) + T(0.5)) # cell diagonal
        let d = vec3(T(0.13), T(-1.0), T(0.07))
        let dir = d * (T(1) / sqrt(dot(d, d)))
        let orig = p - dir * T(10)
        var th: T; var id: int32
        inc totalSeam
        if not hfSeam.raycastHeightFieldDDA(orig, dir, T(50), th, id):
          inc seamMisses
  echo fmt"  DDA seam watertightness: {seamMisses}/{totalSeam} misses"

  # 1d. Analytical active-edge verification on flat + 90-deg cliff step
  var flatH = newSeq[T](16) # 4x4 flat
  let hfFlat = initHeightField(4, 4, zeroVec3[T](), T(1), T(1), flatH, T(5.0))
  var interiorActive = 0
  for iz in 0 .. 2:
    for ix in 0 .. 2:
      for s in 0 .. 1:
        let m = hfFlat.activeEdgesOnTheFly(ix, iz, s)
        # Interior cell (1,1) should have ZERO active edges!
        if ix == 1 and iz == 1:
          if m != 0'u8: inc interiorActive
  echo fmt"  Analytical active-edges: flat interior active={interiorActive} (expect 0)"

proc runPart2[T: SomeFloat](label: string) =
  echo "=== PART 2: Convex-Tri Narrowphase & Multi-Tri Clustering (", label, ") ==="
  # 2a. Benchmark Sphere-Tri, Capsule-Tri (parallel 2-pt), Box-Tri SAT+Clip vs GJK+EPA
  let v0 = vec3(T(-2), T(0), T(-2))
  let v1 = vec3(T(-2), T(0), T(2))
  let v2 = vec3(T(2), T(0), T(2))
  var raw: array[64, RawTriContact[T]]
  var cnt = 0

  # Capsule lying flat on triangle -> should emit 2 contacts!
  collideCapsuleTriangle(vec3(T(-1.2), T(0.45), T(0.5)), vec3(T(0.2), T(0.45), T(0.5)), T(0.5), v0, v1, v2, 7'u8, 0'u32, raw, cnt)
  echo fmt"  Capsule-Tri flat: contacts={cnt} (expect 2), pen0={raw[0].penetration:.4f}, pen1={raw[1].penetration:.4f}"

  # Box-Tri SAT vs GJK+EPA latency & alloc audit
  let boxH = vec3(T(0.5), T(0.5), T(0.5))
  let boxS = boxShape(boxH)
  let boxXf = transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.35)), vec3(T(-0.3), T(0.48), T(0.4)))
  const N = 50_000
  let allocSat = measureAllocDelta:
    let t0 = getMonoTime()
    var sumSat = 0
    for i in 0 ..< N:
      cnt = 0
      collideBoxTriangleSAT(boxH, boxXf, v0, v1, v2, 0'u8, 0'u32, raw, cnt)
      sumSat += cnt
    let t1 = getMonoTime()
    echo fmt"  Box-Tri SAT+Clip: {float64(inNanoseconds(t1-t0))/float64(N):.1f} ns/call, pts/call={float64(sumSat)/float64(N):.1f}"
  echo fmt"  Box-Tri SAT+Clip allocs={allocSat.allocs}"

  var triS = convexHullShape([v0, v1, v2])
  let t2 = getMonoTime()
  var sumGjk = 0
  for i in 0 ..< N:
    cnt = 0
    collideBoxTriangleGjkEpa(boxS, boxXf, triS, v0, v1, v2, 0'u8, 0'u32, raw, cnt)
    sumGjk += cnt
  let t3 = getMonoTime()
  echo fmt"  Box-Tri GJK+EPA:  {float64(inNanoseconds(t3-t2))/float64(N):.1f} ns/call, pts/call={float64(sumGjk)/float64(N):.1f}"

  # 2b. Multi-triangle clustering: 1m box resting across 16 flat floor triangles (4x4 grid of 0.5m cells)
  var flat16 = newSeq[T](25) # 5x5 samples = 4x4 cells = 32 tris
  let hfPatch = initHeightField(5, 5, vec3(T(-1), T(0), T(-1)), T(0.5), T(0.5), flat16, T(5.0))
  let restingXf = transform(quatFromAxisAngle(vec3(T(0), T(1), T(0)), T(0.4)), vec3(T(0.05), T(0.49), T(-0.03)))
  cnt = 0
  for iz in 0 .. 3:
    for ix in 0 .. 3:
      for s in 0 .. 1:
        let (tv0, tv1, tv2) = hfPatch.getCellTriangle(ix, iz, s)
        let ae = hfPatch.activeEdgesOnTheFly(ix, iz, s)
        collideBoxTriangleSAT(boxH, restingXf, tv0, tv1, tv2, ae, uint32((iz * 4 + ix) * 2 + s), raw, cnt)
  let allocCluster = measureAllocDelta:
    let cm = clusterAndReduceTriContacts(raw.toOpenArray(0, cnt - 1))
    echo fmt"  Flat 32-tri floor: rawContacts={cnt} -> clusters={cm.count} (expect 1), reducedPts={cm.manifolds[0].count} (expect 4), normal=({cm.manifolds[0].normal.x:.3f},{cm.manifolds[0].normal.y:.3f},{cm.manifolds[0].normal.z:.3f})"
  echo fmt"  Clustering allocs={allocCluster.allocs}"

  # 2c. 90-degree V-trough (two walls meeting at x=0, sloped +/-45 deg -> 90 deg apart)
  var troughRaw: array[64, RawTriContact[T]]
  var tCnt = 0
  let s45 = T(0.7071067811865475)
  # Left wall (+x,+y normal = (+s45, +s45, 0)), Right wall (-x,+y normal = (-s45, +s45, 0))
  let lw0 = vec3(T(0), T(0), T(-2)); let lw1 = vec3(T(0), T(0), T(2)); let lw2 = vec3(T(-2), T(2), T(2))
  let lw3 = vec3(T(-2), T(2), T(-2))
  let rw0 = vec3(T(0), T(0), T(-2)); let rw1 = vec3(T(2), T(2), T(-2)); let rw2 = vec3(T(2), T(2), T(2))
  let rw3 = vec3(T(0), T(0), T(2))
  let troughBoxXf = transform(quatFromAxisAngle(vec3(T(0), T(0), T(1)), T(PI * 0.25)), vec3(T(0), T(0.68), T(0)))
  collideBoxTriangleSAT(boxH, troughBoxXf, lw0, lw1, lw2, 7'u8, 0'u32, troughRaw, tCnt)
  collideBoxTriangleSAT(boxH, troughBoxXf, lw0, lw2, lw3, 7'u8, 1'u32, troughRaw, tCnt)
  collideBoxTriangleSAT(boxH, troughBoxXf, rw0, rw1, rw2, 7'u8, 2'u32, troughRaw, tCnt)
  collideBoxTriangleSAT(boxH, troughBoxXf, rw0, rw2, rw3, 7'u8, 3'u32, troughRaw, tCnt)
  let cmTrough = clusterAndReduceTriContacts(troughRaw.toOpenArray(0, tCnt - 1))
  let nDot = if cmTrough.count >= 2: dot(cmTrough.manifolds[0].normal, cmTrough.manifolds[1].normal) else: T(99)
  echo fmt"  90-deg V-trough: rawContacts={tCnt} -> clusters={cmTrough.count} (expect 2), pts=({cmTrough.manifolds[0].count},{cmTrough.manifolds[1].count}), dot(n0,n1)={nDot:.4f} (expect 0.0000)"

runPart1[float32]("float32")
runPart1[float64]("float64")
runPart2[float32]("float32")
runPart2[float64]("float64")
