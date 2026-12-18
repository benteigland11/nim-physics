import std/unittest
import ../src/graph_coloring_lib

suite "GraphColoring":
  test "zero conflict per color, partition completeness, and priority range":
    var edges: seq[tuple[a, b: int32]] = @[]
    for i in 0'i32 ..< 29'i32:
      edges.add((i, i + 1))
    for i in 0'i32 ..< 15'i32:
      edges.add((i, i + 15))
    for i in 0'i32 ..< 10'i32:
      edges.add((i, -1'i32))

    let res = colorEdges(30, edges, numColors = 16, priorityColorStart = 12)
    var total = 0
    for b in res.buckets: total += b.len
    check total == edges.len

    for c in 0 ..< res.overflowColor:
      var seen = newSeq[bool](30)
      for ei in res.buckets[c]:
        let (a, b) = edges[ei]
        if a >= 0:
          check not seen[a]
          seen[a] = true
        if b >= 0:
          check not seen[b]
          seen[b] = true

    var inPrio = 0
    for ei, e in edges:
      if e.b < 0 and res.colorOf[ei] >= 12 and res.colorOf[ei] < 15:
        inc inPrio
    check inPrio == 10
