import std/strformat
import ../src/gen_arena_lib

var arena = initGenArena[string](8)
let hA = arena.insert("item-a")
let hB = arena.insert("item-b")
discard arena.remove(hA)
let hC = arena.insert("item-c")
echo &"hA alive: {arena.isAlive(hA)}, hB: {arena.get(hB)}, hC: {arena.get(hC)} (slot {hC.index}, gen {hC.gen})"
