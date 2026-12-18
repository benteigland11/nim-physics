## CSR arbitrary-arity hypergraph vertex-disjoint colorer.
##
## Colors hyperedges so no two hyperedges sharing a non-negative (dynamic) vertex
## receive the same color. Negative vertex IDs (< 0) denote static/pinned vertices
## that do not introduce write conflicts. Supports arbitrary color counts (> 64)
## via growable multi-word uint64 bitsets and deterministic tie-breaking.

import std/[algorithm, bitops]

type
  HypergraphOrder* = enum
    coNatural
    coLargestFirst
    coDsatur

  HypergraphColorResult* = object
    colorOf*: seq[int32]
    buckets*: seq[seq[int32]]
    numColors*: int
    maxBucketSize*: int

func buildCsrFromFixedArity*[K: static[int]](
  edges: openArray[array[K, int32]];
): tuple[offsets, vertices: seq[int32]] =
  ## Converts fixed-arity hyperedges (e.g. 2-edges, 3-triangles, 4-tets/hinges)
  ## into CSR (offsets, vertices) arrays.
  let m = edges.len
  result.offsets = newSeq[int32](m + 1)
  result.vertices = newSeq[int32](m * K)
  for e in 0 ..< m:
    result.offsets[e] = int32(e * K)
    for j in 0 ..< K:
      result.vertices[e * K + j] = edges[e][j]
  result.offsets[m] = int32(m * K)

func findLowestFreeColor(
  vertexMasks: seq[seq[uint64]];
  verts: openArray[int32];
  vStart, vEnd, numVertices: int;
): int =
  ## Scans multi-word uint64 bitsets across all dynamic vertices of a hyperedge
  ## to find the smallest unused color index.
  var maxWords = 0
  for p in vStart ..< vEnd:
    let v = int(verts[p])
    if v >= 0 and v < numVertices:
      if vertexMasks[v].len > maxWords:
        maxWords = vertexMasks[v].len

  for w in 0 ..< maxWords:
    var used = 0'u64
    for p in vStart ..< vEnd:
      let v = int(verts[p])
      if v >= 0 and v < numVertices and w < vertexMasks[v].len:
        used = used or vertexMasks[v][w]
    let free = not used
    if free != 0'u64:
      return w * 64 + countTrailingZeroBits(free)

  maxWords * 64

func markColor(
  vertexMasks: var seq[seq[uint64]];
  verts: openArray[int32];
  vStart, vEnd, numVertices, color: int;
) =
  let w = color shr 6
  let bit = 1'u64 shl (color and 63)
  for p in vStart ..< vEnd:
    let v = int(verts[p])
    if v >= 0 and v < numVertices:
      if vertexMasks[v].len <= w:
        vertexMasks[v].setLen(w + 1)
      vertexMasks[v][w] = vertexMasks[v][w] or bit

func computeHyperedgeDegrees(
  numVertices: int;
  offsets: openArray[int32];
  vertices: openArray[int32];
): seq[int32] =
  let m = max(0, offsets.len - 1)
  result = newSeq[int32](m)
  if m == 0 or numVertices <= 0:
    return
  var vDeg = newSeq[int32](numVertices)
  for e in 0 ..< m:
    let a = int(offsets[e])
    let b = int(offsets[e + 1])
    for p in a ..< b:
      let v = int(vertices[p])
      if v >= 0 and v < numVertices:
        inc vDeg[v]
  for e in 0 ..< m:
    let a = int(offsets[e])
    let b = int(offsets[e + 1])
    var sum = 0'i32
    for p in a ..< b:
      let v = int(vertices[p])
      if v >= 0 and v < numVertices:
        sum += vDeg[v] - 1'i32
    result[e] = sum

func colorHypergraph*(
  numVertices: int;
  offsets: openArray[int32];
  vertices: openArray[int32];
  order: HypergraphOrder = coLargestFirst;
): HypergraphColorResult =
  ## Greedily colors CSR hyperedges so no two hyperedges sharing a non-negative
  ## vertex share a color. Deterministic with canonical tie-breaking by hyperedge index.
  let m = max(0, offsets.len - 1)
  result.colorOf = newSeq[int32](m)
  if m == 0:
    return

  let nVerts = max(0, numVertices)
  var vertexMasks = newSeq[seq[uint64]](nVerts)
  var maxColorUsed = -1

  if order == coDsatur:
    var vInc = newSeq[seq[int32]](nVerts)
    for e in 0 ..< m:
      let a = int(offsets[e])
      let b = int(offsets[e + 1])
      for p in a ..< b:
        let v = int(vertices[p])
        if v >= 0 and v < nVerts:
          vInc[v].add(int32(e))

    let degrees = computeHyperedgeDegrees(nVerts, offsets, vertices)
    var colored = newSeq[bool](m)
    var satCount = newSeq[int32](m)
    var edgeColorMask = newSeq[seq[uint64]](m)

    for step in 0 ..< m:
      var bestE = -1
      var bestSat = -1'i32
      var bestDeg = -1'i32
      for e in 0 ..< m:
        if not colored[e]:
          if satCount[e] > bestSat or
             (satCount[e] == bestSat and degrees[e] > bestDeg):
            bestE = e
            bestSat = satCount[e]
            bestDeg = degrees[e]
      if bestE < 0:
        break

      let a = int(offsets[bestE])
      let b = int(offsets[bestE + 1])
      let c = findLowestFreeColor(vertexMasks, vertices, a, b, nVerts)
      markColor(vertexMasks, vertices, a, b, nVerts, c)
      result.colorOf[bestE] = int32(c)
      colored[bestE] = true
      if c > maxColorUsed:
        maxColorUsed = c

      let w = c shr 6
      let bit = 1'u64 shl (c and 63)
      for p in a ..< b:
        let v = int(vertices[p])
        if v >= 0 and v < nVerts:
          for nb32 in vInc[v]:
            let nb = int(nb32)
            if not colored[nb]:
              if edgeColorMask[nb].len <= w:
                edgeColorMask[nb].setLen(w + 1)
              if (edgeColorMask[nb][w] and bit) == 0'u64:
                edgeColorMask[nb][w] = edgeColorMask[nb][w] or bit
                inc satCount[nb]
  else:
    var perm = newSeq[int32](m)
    for e in 0 ..< m:
      perm[e] = int32(e)
    if order == coLargestFirst:
      let degrees = computeHyperedgeDegrees(nVerts, offsets, vertices)
      sort(perm, proc(a, b: int32): int =
        let da = degrees[int(a)]
        let db = degrees[int(b)]
        if da != db:
          return cmp(db, da)
        cmp(a, b)
      )

    for idx in 0 ..< m:
      let e = int(perm[idx])
      let a = int(offsets[e])
      let b = int(offsets[e + 1])
      let c = findLowestFreeColor(vertexMasks, vertices, a, b, nVerts)
      markColor(vertexMasks, vertices, a, b, nVerts, c)
      result.colorOf[e] = int32(c)
      if c > maxColorUsed:
        maxColorUsed = c

  result.numColors = maxColorUsed + 1
  result.buckets = newSeq[seq[int32]](result.numColors)
  for e in 0 ..< m:
    let c = int(result.colorOf[e])
    result.buckets[c].add(int32(e))

  var maxBucket = 0
  for b in result.buckets:
    if b.len > maxBucket:
      maxBucket = b.len
  result.maxBucketSize = maxBucket

func verifyHypergraphColoring*(
  numVertices: int;
  offsets: openArray[int32];
  vertices: openArray[int32];
  coloring: HypergraphColorResult;
): int =
  ## Verifies that no two hyperedges in the same color bucket share any
  ## non-negative vertex. Returns the number of conflicts (must be 0).
  let m = max(0, offsets.len - 1)
  if coloring.colorOf.len != m:
    return -1
  let nVerts = max(0, numVertices)
  var seenInColor = newSeq[int32](nVerts)
  for i in 0 ..< nVerts:
    seenInColor[i] = -1'i32

  var conflicts = 0
  for c in 0 ..< coloring.buckets.len:
    let tag = int32(c)
    for e32 in coloring.buckets[c]:
      let e = int(e32)
      let a = int(offsets[e])
      let b = int(offsets[e + 1])
      for p in a ..< b:
        let v = int(vertices[p])
        if v >= 0 and v < nVerts:
          if seenInColor[v] == tag:
            inc conflicts
          else:
            seenInColor[v] = tag
  conflicts
