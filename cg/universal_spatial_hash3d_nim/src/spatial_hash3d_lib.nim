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
    sortScratch: seq[SpatialHashPair]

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
  # Wrapping multiplication equals signed multiplication whenever the latter did not overflow.
  let hx = cast[uint](ix) * 92837111'u
  let hy = cast[uint](iy) * 689287499'u
  let hz = cast[uint](iz) * 283923481'u
  let h = cast[int](hx xor hy xor hz)
  let m = h mod tableSize
  if m < 0: m + tableSize else: m

func cellCoord[T: SomeFloat](c: T): int {.inline.} =
  let f = floor(c)
  # 2^62 is exactly representable in both precisions; 2^63 is not a valid int64.
  when sizeof(int) == 8:
    if f >= T(-9223372036854775808.0) and f < T(9223372036854775808.0):
      return int(f)
  else:
    if f >= T(-2147483648.0) and f < T(2147483648.0):
      return int(f)
  if f != f: return 0
  if f < T(0): return low(int) div 2
  high(int) div 2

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
    let ix = cellCoord(T(points[i].x) * invC)
    let iy = cellCoord(T(points[i].y) * invC)
    let iz = cellCoord(T(points[i].z) * invC)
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

func bruteQuery[T: SomeFloat; V](points: openArray[V]; rSq: T; outPairs: var seq[SpatialHashPair]) =
  for i in 0 ..< points.len:
    for j in i + 1 ..< points.len:
      let dx = T(points[j].x) - T(points[i].x)
      let dy = T(points[j].y) - T(points[i].y)
      let dz = T(points[j].z) - T(points[i].z)
      if dx * dx + dy * dy + dz * dz <= rSq:
        outPairs.add SpatialHashPair(a: int32(i), b: int32(j))

func sortPairsReusable(a: var seq[SpatialHashPair]; scratch: var seq[SpatialHashPair]) =
  ## Stable bottom-up merge sort with reusable scratch storage.
  let n = a.len
  if n < 2: return
  var isSorted = true
  for i in 1 ..< n:
    if a[i] < a[i - 1]:
      isSorted = false
      break
  if isSorted: return
  if scratch.len < n: scratch.setLen(n)
  var width = 1
  while width < n:
    var lo = 0
    while lo < n:
      let mid = min(lo + width, n)
      let hi = min(mid + width, n)
      if mid < hi and a[mid] < a[mid - 1]:
        var i = lo
        var j = mid
        var k = lo
        while i < mid and j < hi:
          if a[j] < a[i]:
            scratch[k] = a[j]
            inc j
          else:
            scratch[k] = a[i]
            inc i
          inc k
        while i < mid:
          scratch[k] = a[i]
          inc i
          inc k
        while j < hi:
          scratch[k] = a[j]
          inc j
          inc k
        for q in lo ..< hi:
          a[q] = scratch[q]
      lo = hi
    width *= 2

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
  let spanF = ceil(queryRadius * invC)
  if not (spanF >= T(0) and spanF < T(1000)):
    # Degenerate query: linear fallback preserves pairs for finite distances.
    bruteQuery(points, rSq, outPairs)
    return
  let span = max(1, int(spanF))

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
    let ix0 = cellCoord(pix * invC)
    let iy0 = cellCoord(piy * invC)
    let iz0 = cellCoord(piz * invC)

    for dz in -span .. span:
      for dy in -span .. span:
        for dx in -span .. span:
          let h = hashCell(cast[int](cast[uint](ix0) + cast[uint](dx)),
                           cast[int](cast[uint](iy0) + cast[uint](dy)),
                           cast[int](cast[uint](iz0) + cast[uint](dz)), tSize)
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

  sortPairsReusable(outPairs, grid.sortScratch)
