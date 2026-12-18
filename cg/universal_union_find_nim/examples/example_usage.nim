import std/strformat
import ../src/union_find_lib

let res = connectedComponents(6, @[(0'i32, 2'i32), (3'i32, 5'i32), (2'i32, 4'i32)])
echo &"Components: {res.componentCount}"
for cid, m in res.members:
  echo &"  component {cid}: {m}"
