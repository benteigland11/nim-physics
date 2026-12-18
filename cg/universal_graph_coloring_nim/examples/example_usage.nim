import std/strformat
import ../src/graph_coloring_lib

let edges = @[(0'i32, 1'i32), (1'i32, 2'i32), (2'i32, 0'i32), (0'i32, -1'i32)]
let res = colorEdges(3, edges, numColors = 8, priorityColorStart = 5)
echo &"Colors assigned: {res.colorOf} (overflow={res.overflowCount})"
