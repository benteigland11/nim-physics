## Deterministic zero-Table 3D spatial hash grid parameterized over `T: SomeFloat`.
##
## Uses flat exclusive prefix-sum buckets and timestamp deduplication so
## rebuild and radius-pair queries perform zero hash-table heap allocations.

import std/[math, algorithm]

type
  Point3*[T: SomeFloat] = object
    x*, y*, z*: T

  SpatialHashPair* = object
    a*, b*: int32

  SpatialHash3D*[T: SomeFloat] = object
    cellSize*: T
    invCellSize*: T
    tableSize*: int
    cellStarts: seq[int32]
    entries: seq[int32]
    cellIdx: seq[int32]
    seenStamp: seq[int32]
    curStamp: int32

func point3*[T: SomeFloat](x, y, z: T): Point3[T] {.inline.} =
  Point3[T](x: x, y: y, z: z)

func distSq*[T: SomeFloat](a, b: Point3[T]): T {.inline.} =
  let dx = b.x - a.x
  let dy = b.y - a.y
  let dz = b.z - a.z
  dx * dx + dy * dy + dz * dz

func `==`*(x, y: SpatialHashPair): bool {.inline.} =
  x.a == y.a and x.b == y.b

func `<`*(x, y: SpatialHashPair): bool {.inline.} =
  if x.a != y.a: x.a < y.a else: x.b < y.b

func hashCell(ix, iy, iz, tableSize: int): int {.inline.} =
  let h = (ix * 92837111) xor (iy * 689287499) xor (iz * 283923481)
  let m = h mod tableSize
  if m < 0: m + tableSize else: m

func initSpatialHash3D*[T: SomeFloat](
  cellSize: T;
  expectedPoints: int = 256;
): SpatialHash3D[T] =
  doAssert cellSize > T(0), "cellSize must be > 0"
  let tSize = max(64, expectedPoints * 2)
  SpatialHash3D[T](
    cellSize: cellSize,
    invCellSize: T(1) / cellSize,
    tableSize: tSize,
    cellStarts: newSeq[int32](tSize + 1),
    entries: newSeq[int32](expectedPoints),
    cellIdx: newSeq[int32](expectedPoints),
    seenStamp: newSeq[int32](expectedPoints),
    curStamp: 0'i32,
  )

func rebuild*[T: SomeFloat; V](
  grid: var SpatialHash3D[T];
  points: openArray[V];
  cellSize: T = T(0);
) =
  if cellSize > T(0):
    grid.cellSize = cellSize
    grid.invCellSize = T(1) / cellSize
  let n = points.len
  let neededTable = max(64, n * 2)
  if grid.tableSize < neededTable:
    grid.tableSize = neededTable
  if grid.cellStarts.len != grid.tableSize + 1:
    grid.cellStarts.setLen(grid.tableSize + 1)
  for i in 0 .. grid.tableSize:
    grid.cellStarts[i] = 0'i32

  if grid.entries.len != n:
    grid.entries.setLen(n)
  if grid.cellIdx.len != n:
    grid.cellIdx.setLen(n)
  if grid.seenStamp.len < n:
    let oldLen = grid.seenStamp.len
    grid.seenStamp.setLen(n)
    for i in oldLen ..< n:
      grid.seenStamp[i] = 0'i32

  let invC = grid.invCellSize
  let tSize = grid.tableSize
  for i in 0 ..< n:
    let ix = int(floor(T(points[i].x) * invC))
    let iy = int(floor(T(points[i].y) * invC))
    let iz = int(floor(T(points[i].z) * invC))
    let h = hashCell(ix, iy, iz, tSize)
    grid.cellIdx[i] = int32(h)
    inc grid.cellStarts[h]

  var sum = 0'i32
  for i in 0 ..< tSize:
    let c = grid.cellStarts[i]
    grid.cellStarts[i] = sum
    sum += c
  grid.cellStarts[tSize] = sum

  for i in 0 ..< n:
    let h = int(grid.cellIdx[i])
    let pos = int(grid.cellStarts[h])
    grid.entries[pos] = int32(i)
    inc grid.cellStarts[h]

  for i in countdown(tSize, 1):
    grid.cellStarts[i] = grid.cellStarts[i - 1]
  grid.cellStarts[0] = 0'i32

func queryPairs*[T: SomeFloat; V](
  grid: var SpatialHash3D[T];
  points: openArray[V];
  queryRadius: T;
  outPairs: var seq[SpatialHashPair];
) =
  outPairs.setLen(0)
  let n = points.len
  if n < 2 or queryRadius <= T(0):
    return
  if grid.entries.len != n or grid.cellSize < queryRadius:
    grid.rebuild(points, max(grid.cellSize, queryRadius))

  let rSq = queryRadius * queryRadius
  let invC = grid.invCellSize
  let tSize = grid.tableSize
  let span = max(1, int(ceil(queryRadius * invC)))

  for i in 0 ..< n:
    inc grid.curStamp
    if grid.curStamp == high(int32):
      for k in 0 ..< grid.seenStamp.len:
        grid.seenStamp[k] = 0'i32
      grid.curStamp = 1'i32
    let stamp = grid.curStamp

    let pi = points[i]
    let pix = T(pi.x)
    let piy = T(pi.y)
    let piz = T(pi.z)
    let ix0 = int(floor(pix * invC))
    let iy0 = int(floor(piy * invC))
    let iz0 = int(floor(piz * invC))

    for dz in -span .. span:
      for dy in -span .. span:
        for dx in -span .. span:
          let h = hashCell(ix0 + dx, iy0 + dy, iz0 + dz, tSize)
          let sIdx = int(grid.cellStarts[h])
          let eIdx = int(grid.cellStarts[h + 1])
          for k in sIdx ..< eIdx:
            let j = int(grid.entries[k])
            if j <= i:
              continue
            if grid.seenStamp[j] == stamp:
              continue
            grid.seenStamp[j] = stamp
            let pj = points[j]
            let dx = T(pj.x) - pix
            let dy = T(pj.y) - piy
            let dz = T(pj.z) - piz
            if dx * dx + dy * dy + dz * dz <= rSq:
              outPairs.add SpatialHashPair(a: int32(i), b: int32(j))

  outPairs.sort()
