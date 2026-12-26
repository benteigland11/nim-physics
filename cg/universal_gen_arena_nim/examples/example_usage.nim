import std/strformat
import ../src/gen_arena_lib

var arena = initGenArena[string](8)
let hA = arena.insert("item-a")
let hB = arena.insert("item-b")
discard arena.remove(hA)
let hC = arena.insert("item-c")
echo &"hA alive: {arena.isAlive(hA)}, hB: {arena.get(hB)}, hC: {arena.get(hC)} (slot {hC.index}, gen {hC.gen})"

# v1.2.0: snapshot and restore a slot table
var table = initGenSlotTable(4)
var handles: seq[GenHandle] = @[]
for _ in 0 ..< 4: handles.add(table.allocSlot().handle)
discard table.freeSlot(handles[1])
var snap: GenSlotTableSnapshot
saveSnapshot(table, snap)
let expected = table.allocSlot().handle
discard table.allocSlot()
var seen: seq[uint8] = @[]
echo "restore: ", restoreSnapshot(table, snap, seen)
echo "replayed handle matches: ", table.allocSlot().handle == expected
