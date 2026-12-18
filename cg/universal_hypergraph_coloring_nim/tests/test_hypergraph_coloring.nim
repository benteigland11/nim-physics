import std/unittest
import ../src/hypergraph_coloring_lib

suite "universal-hypergraph-coloring-nim":
  test "4-vertex hyperedges with all 3 orderings have 0 conflicts":
    let quads = [
      [0'i32, 1, 3, 4],
      [1'i32, 2, 4, 5],
      [3'i32, 4, 6, 7],
      [4'i32, 5, 7, 8],
    ]
    let csr = buildCsrFromFixedArity(quads)
    for ord in [coNatural, coLargestFirst, coDsatur]:
      let col = colorHypergraph(9, csr.offsets, csr.vertices, ord)
      check col.numColors == 4
      check verifyHypergraphColoring(9, csr.offsets, csr.vertices, col) == 0

  test "static vertex masking (< 0) allows same color":
    let edges = [
      [-1'i32, 0'i32, 1'i32, 2'i32],
      [-1'i32, 3'i32, 4'i32, 5'i32],
      [-2'i32, 6'i32, 7'i32, 8'i32],
    ]
    let csr = buildCsrFromFixedArity(edges)
    for ord in [coNatural, coLargestFirst, coDsatur]:
      let col = colorHypergraph(9, csr.offsets, csr.vertices, ord)
      check col.numColors == 1
      check col.maxBucketSize == 3
      check verifyHypergraphColoring(9, csr.offsets, csr.vertices, col) == 0

  test "high-degree star exceeding 64 colors (multi-word bitset)":
    const StarCount = 96
    var edges = newSeq[array[2, int32]](StarCount)
    for i in 0 ..< StarCount:
      edges[i] = [0'i32, int32(i + 1)]
    let csr = buildCsrFromFixedArity(edges)
    for ord in [coNatural, coLargestFirst, coDsatur]:
      let col = colorHypergraph(StarCount + 1, csr.offsets, csr.vertices, ord)
      check col.numColors == StarCount
      check verifyHypergraphColoring(StarCount + 1, csr.offsets, csr.vertices, col) == 0

  test "deterministic output across repeated calls":
    let edges = [
      [0'i32, 1, 2, 3],
      [2'i32, 3, 4, 5],
      [4'i32, 5, 6, 7],
      [0'i32, 3, 6, 8],
    ]
    let csr = buildCsrFromFixedArity(edges)
    let c1 = colorHypergraph(9, csr.offsets, csr.vertices, coDsatur)
    let c2 = colorHypergraph(9, csr.offsets, csr.vertices, coDsatur)
    check c1.colorOf == c2.colorOf
    check c1.buckets == c2.buckets
