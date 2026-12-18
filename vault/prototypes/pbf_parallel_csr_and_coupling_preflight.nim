## Cycle 54 (Slot 2) Pre-Flight Verification Prototype:
## Thread-safe 2-pass parallel CSR spatial-hash neighbor build with stack-27 bucket dedup
## (power-of-two bitmask, zero seenStamp, zero steady-state heap allocs).

import std/[math, monotimes, times, strformat, strutils]
import ../../cg/universal_fork_join_pool_nim/src/fork_join_pool_lib
import ../../cg/universal_fp_state_hash_nim/src/fp_state_hash_lib

type
  V3[T: SomeFloat] = object
    x, y, z: T

func v3[T: SomeFloat](x, y, z: T): V3[T] {.inline.} = V3[T](x: x, y: y, z: z)
func vsub[T: SomeFloat](a, b: V3[T]): V3[T] {.inline.} = v3(a.x - b.x, a.y - b.y, a.z - b.z)
func lenSq[T: SomeFloat](a: V3[T]): T {.inline.} = a.x * a.x + a.y * a.y + a.z * a.z

func nextPow2(x: int): int {.inline.} =
  var p = 64
  while p < x: p = p shl 1
  p

func hashCellPow2(ix, iy, iz: int32; mask: uint32): int {.inline.} =
  let h = (uint32(ix) * 73856093'u32) xor (uint32(iy) * 19349663'u32) xor (uint32(iz) * 83492791'u32)
  int(h and mask)

type
  FluidHashGrid[T: SomeFloat] = object
    invH: T
    tableSize: int
    mask: uint32
    cellStarts: seq[int32]
    entries: seq[int32]
    cellIdx: seq[int32]

proc initFluidHashGrid[T: SomeFloat](h: T; maxPts: int): FluidHashGrid[T] =
  let tSize = nextPow2(max(512, maxPts * 2))
  FluidHashGrid[T](
    invH: T(1) / h,
    tableSize: tSize,
    mask: uint32(tSize - 1),
    cellStarts: newSeq[int32](tSize + 1),
    entries: newSeq[int32](maxPts),
    cellIdx: newSeq[int32](maxPts),
  )

proc rebuildGrid[T: SomeFloat](g: var FluidHashGrid[T]; pts: openArray[V3[T]]) =
  let n = pts.len
  if g.entries.len < n:
    g.entries.setLen(n)
    g.cellIdx.setLen(n)
  let tSize = g.tableSize
  let mask = g.mask
  let invH = g.invH
  for i in 0 .. tSize: g.cellStarts[i] = 0'i32
  for i in 0 ..< n:
    let hc = hashCellPow2(int32(floor(pts[i].x * invH)), int32(floor(pts[i].y * invH)), int32(floor(pts[i].z * invH)), mask)
    g.cellIdx[i] = int32(hc)
    inc g.cellStarts[hc]
  var sum = 0'i32
  for i in 0 ..< tSize:
    let c = g.cellStarts[i]
    g.cellStarts[i] = sum
    sum += c
  g.cellStarts[tSize] = sum
  for i in 0 ..< n:
    let hc = int(g.cellIdx[i])
    let p = int(g.cellStarts[hc])
    g.entries[p] = int32(i)
    inc g.cellStarts[hc]
  for i in countdown(tSize, 1): g.cellStarts[i] = g.cellStarts[i - 1]
  g.cellStarts[0] = 0'i32

type
  CsrQueryCtx[T: SomeFloat] = object
    nQuery: int
    h2, invH: T
    mask: uint32
    excludeSelf: bool
    qPts, sPts: ptr UncheckedArray[V3[T]]
    cellStarts, entries: ptr UncheckedArray[int32]
    counts, offsets, indices: ptr UncheckedArray[int32]

proc csrCountWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CsrQueryCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let p = c.qPts[i]
    let cx = int32(floor(p.x * c.invH))
    let cy = int32(floor(p.y * c.invH))
    let cz = int32(floor(p.z * c.invH))
    var buckets: array[27, int32]
    var nb = 0
    var cnt = 0'i32
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, c.mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup: continue
          buckets[nb] = hc
          inc nb
          for k in int(c.cellStarts[hc]) ..< int(c.cellStarts[hc + 1]):
            let j = c.entries[k]
            if c.excludeSelf and int(j) == i: continue
            if lenSq(vsub(p, c.sPts[j])) < c.h2:
              inc cnt
    c.counts[i] = cnt

proc csrFillWorker[T: SomeFloat](startIdx, endIdx: int; rawCtx: pointer) {.nimcall, gcsafe.} =
  let c = cast[ptr CsrQueryCtx[T]](rawCtx)
  for i in startIdx ..< endIdx:
    let p = c.qPts[i]
    let cx = int32(floor(p.x * c.invH))
    let cy = int32(floor(p.y * c.invH))
    let cz = int32(floor(p.z * c.invH))
    var buckets: array[27, int32]
    var nb = 0
    var dst = int(c.offsets[i])
    for dz in -1'i32 .. 1'i32:
      for dy in -1'i32 .. 1'i32:
        for dx in -1'i32 .. 1'i32:
          let hc = int32(hashCellPow2(cx + dx, cy + dy, cz + dz, c.mask))
          var dup = false
          for u in 0 ..< nb:
            if buckets[u] == hc:
              dup = true
              break
          if dup: continue
          buckets[nb] = hc
          inc nb
          for k in int(c.cellStarts[hc]) ..< int(c.cellStarts[hc + 1]):
            let j = c.entries[k]
            if c.excludeSelf and int(j) == i: continue
            if lenSq(vsub(p, c.sPts[j])) < c.h2:
              c.indices[dst] = j
              inc dst

proc queryNeighborsParallel[T: SomeFloat](
  g: FluidHashGrid[T];
  qPts, sPts: openArray[V3[T]];
  h: T;
  excludeSelf: bool;
  counts, offsets, indices: var seq[int32];
  pool: var ForkJoinPool;
) =
  let nq = qPts.len
  if counts.len < nq: counts.setLen(nq)
  if offsets.len != nq + 1: offsets.setLen(nq + 1)
  if nq == 0 or sPts.len == 0:
    for i in 0 .. nq: offsets[i] = 0'i32
    indices.setLen(0)
    return
  var ctx = CsrQueryCtx[T](
    nQuery: nq, h2: h * h, invH: g.invH, mask: g.mask, excludeSelf: excludeSelf,
    qPts: cast[ptr UncheckedArray[V3[T]]](unsafeAddr qPts[0]),
    sPts: cast[ptr UncheckedArray[V3[T]]](unsafeAddr sPts[0]),
    cellStarts: cast[ptr UncheckedArray[int32]](unsafeAddr g.cellStarts[0]),
    entries: cast[ptr UncheckedArray[int32]](unsafeAddr g.entries[0]),
    counts: cast[ptr UncheckedArray[int32]](addr counts[0]),
    offsets: cast[ptr UncheckedArray[int32]](addr offsets[0]),
    indices: nil,
  )
  pool.parallelFor(nq, 64, csrCountWorker[T], addr ctx)
  var total = 0'i32
  for i in 0 ..< nq:
    offsets[i] = total
    total += counts[i]
  offsets[nq] = total
  if indices.len < int(total): indices.setLen(int(total))
  if total > 0:
    ctx.indices = cast[ptr UncheckedArray[int32]](addr indices[0])
    pool.parallelFor(nq, 64, csrFillWorker[T], addr ctx)

proc runBench(nt: int): (float64, uint64, int) =
  let sp = 0.05; let h = 2.1 * sp
  var pos: seq[V3[float64]]
  for iy in 0 ..< 12:
    for iz in 0 ..< 12:
      for ix in 0 ..< 12:
        pos.add(v3((float64(ix) + 0.5) * sp, (float64(iy) + 0.5) * sp, (float64(iz) + 0.5) * sp))
  let nf = pos.len
  var g = initFluidHashGrid[float64](h, nf)
  var counts = newSeq[int32](nf)
  var off = newSeq[int32](nf + 1)
  var idx = newSeqOfCap[int32](nf * 64)
  var pool = initForkJoinPool(nt)
  defer: pool.shutdown()

  for _ in 0 ..< 5:
    g.rebuildGrid(pos)
    g.queryNeighborsParallel(pos, pos, h, true, counts, off, idx, pool)

  let t0 = getMonoTime()
  for _ in 0 ..< 40:
    g.rebuildGrid(pos)
    g.queryNeighborsParallel(pos, pos, h, true, counts, off, idx, pool)
  let t1 = getMonoTime()
  let ms = float64(inNanoseconds(t1 - t0)) * 1e-6 / 40.0

  var hasher = initFpStateHasher()
  for i in 0 .. nf: hasher.updateUint64(uint64(off[i]))
  for k in 0 ..< int(off[nf]): hasher.updateUint64(uint64(idx[k]))
  (ms, hasher.finish(), int(off[nf]))

echo "=== Cycle 54 Pre-Flight: 2-Pass Parallel CSR Neighbor Search (1728 particles) ==="
var refH = 0'u64
var baseMs = 0.0
for nt in [1, 2, 4, 8]:
  let (ms, h, totEdges) = runBench(nt)
  if nt == 1: refH = h; baseMs = ms
  let matchStr = if h == refH: "EXACT MATCH" else: "MISMATCH"
  echo fmt"  T={nt} | {ms:.3f} ms/build | speedup={baseMs/ms:.2f}x | edges={totEdges} | hash=0x{toHex(h, 16)} | {matchStr}"
