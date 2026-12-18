import std/strformat
import ../src/hypergraph_coloring_lib

proc main() =
  let hyperedges = [
    [0'i32, 1, 2, 3],
    [1'i32, 2, 4, 5],
    [2'i32, 3, 5, 6],
    [4'i32, 5, 7, 8],
    [6'i32, 7, 8, 9],
  ]
  let csr = buildCsrFromFixedArity(hyperedges)
  let coloring = colorHypergraph(10, csr.offsets, csr.vertices, coLargestFirst)
  let conflicts = verifyHypergraphColoring(10, csr.offsets, csr.vertices, coloring)
  echo "Colors: ", coloring.numColors, " Max bucket: ", coloring.maxBucketSize, " Conflicts: ", conflicts
  for c, bucket in coloring.buckets:
    echo "  color ", c, ": ", bucket

main()
