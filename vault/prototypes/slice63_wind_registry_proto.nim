## Slice 63 Slot 1 wind-registry prototype (Cycle 249). Ephemeral:
## nim c -r -d:release --hints:off vault/prototypes/slice63_wind_registry_proto.nim
type
  V3 = object
    x, y, z: float64
  WindFn = proc (p: V3; t: float64; ctx: pointer): V3 {.nimcall, gcsafe.}
  WindEntry = object
    id: uint32
    name: string
    fn: WindFn
  WindRegistry = object
    entries: seq[WindEntry]
  RegError = enum reOk, reCollision, reNotFound

func fnv1a32(s: string): uint32 =
  result = 2166136261'u32
  for c in s:
    result = (result xor uint32(ord(c))) * 16777619'u32

proc register(r: var WindRegistry; name: string; fn: WindFn): (RegError, uint32) =
  let id = fnv1a32(name)
  if id == 0'u32: return (reCollision, 0'u32)          # 0 is reserved for "anonymous"
  for e in r.entries.mitems:
    if e.id == id:
      if e.name != name: return (reCollision, id)
      e.fn = fn
      return (reOk, id)
  r.entries.add(WindEntry(id: id, name: name, fn: fn))
  (reOk, id)

func lookup(r: WindRegistry; id: uint32): WindFn =
  for e in r.entries:
    if e.id == id: return e.fn
  nil

proc gustA(p: V3; t: float64; ctx: pointer): V3 {.nimcall, gcsafe.} = V3(x: 3.0 + t, y: 0, z: 0)
proc gustB(p: V3; t: float64; ctx: pointer): V3 {.nimcall, gcsafe.} = V3(x: -1.0, y: 0, z: t)

var r: WindRegistry
let (e1, idA) = r.register("gust.a", gustA)
let (e2, idB) = r.register("gust.b", gustB)
let (e3, idA2) = r.register("gust.a", gustB)
doAssert e1 == reOk and e2 == reOk and e3 == reOk and idA == idA2 and r.entries.len == 2
doAssert r.lookup(idA) == gustB                        # replace semantics
doAssert r.lookup(fnv1a32("missing")).isNil
# Known FNV-1a 32-bit collision pair (costarring/liquid) proves the collision path.
let (eC1, _) = r.register("costarring", gustA)
let (eC2, _) = r.register("liquid", gustB)
echo "fnv(costarring)=", fnv1a32("costarring"), " fnv(liquid)=", fnv1a32("liquid")
echo "collision detected: ", eC1 == reOk and eC2 == reCollision
# A second registry (fresh process / target world) resolves by name, not by address.
var r2: WindRegistry
discard r2.register("gust.b", gustB)
echo "cross-registry lookup gust.b ok: ", r2.lookup(idB) == gustB, "; gust.a missing -> seWindNotRegistered: ", r2.lookup(idA).isNil
echo "fnv1a32(\"\")=", fnv1a32(""), " (offset basis, never 0)"
