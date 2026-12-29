## Cycle 265: reflective inventory of public floating-point fields in valid control scenes.
## Diagnostic only; the proposed per-step validator is cycle265_validate.nim.
import std/[math, strutils, tables, os]
import nim_physics
import cycle265_fixtures
export cycle265_fixtures

type
  FieldStat* = object
    count*, bad*, huge*: int
    minV*, maxV*, maxAbs*: float64
    badExample*: string
    examples*: string

  Inventory* = object
    fields*: OrderedTable[string, FieldStat]
    skipped*: CountTable[string]
    raw*: bool

proc recFloat[F](inv: var Inventory; x: F; path: string) =
  let v = float64(x)
  let bad = classify(x) in {fcNan, fcInf, fcNegInf}
  if path notin inv.fields:
    inv.fields[path] = FieldStat(minV: v, maxV: v, examples: $v)
  template s: untyped = inv.fields[path]
  inc s.count
  if bad:
    inc s.bad
    if s.badExample.len == 0: s.badExample = $v
  else:
    if not (s.minV == s.minV) or abs(s.minV) == Inf:
      if s.count == s.bad + 1:
        s.minV = v
        s.maxV = v
    else:
      s.minV = min(s.minV, v)
      s.maxV = max(s.maxV, v)
    s.maxAbs = max(s.maxAbs, abs(v))
    if abs(v) > 1e10: inc s.huge

proc walk*[X](inv: var Inventory; x: X; path: string) =
  when X is float64 or X is float32:
    inv.recFloat(x, path)
  elif X is (SomeOrdinal or string or pointer or proc):
    discard
  elif X is distinct:
    discard
  elif X is seq:
    for i in 0 ..< x.len:
      inv.walk(x[i], path & "[]")
  elif X is array:
    for i in x.low .. x.high:
      inv.walk(x[i], path & "[]")
  elif X is object or X is tuple:
    for k, v in fieldPairs(x):
      inv.walk(v, path & "." & k)
  elif X is ref:
    if x != nil:
      inv.skipped.inc("ref:" & path)
  else:
    discard

const topFields* = ["cfg", "sleepCfg", "arena", "bvh", "cache", "staticMeshes", "heightFields",
  "compounds", "joints", "articulations", "cosseratRods", "mpmSystems", "granularSystems",
  "eulerianFluids", "emSystem", "aeroSystem", "vehicleSystem", "orbitalSystem", "marineSystem",
  "mooringSystem", "propulsionSystem", "fractureSystem"]

proc inventory*[T](inv: var Inventory; w: PhysicsWorld[T]) =
  for k, v in fieldPairs(w):
    if k in topFields or k in ["lastContactEvents", "lastActiveContacts", "scratch"]:
      inv.walk(v, k)

proc newInventory*(): Inventory =
  Inventory(fields: initOrderedTable[string, FieldStat](), skipped: initCountTable[string]())

const sceneNames* = ["empty", "rigid", "joint", "art", "gran", "mpm", "euler", "rod", "ocean", "em",
  "aero", "vehicle", "orbital", "combined", "fracture", "mesh", "heightfield", "compound"]

when isMainModule:
  let prec = when defined(f32): "f32" else: "f64"
  let which = if paramCount() > 0: paramStr(1) else: "all"
  for name in sceneNames:
    if which != "all" and which != name: continue
    var w = if name == "empty": initWorld[R]() else: scene[R](name)
    for phase in 0 .. 1:
      if phase == 1:
        for _ in 0 ..< 20: w.step(R(1) / R(60))
      var inv = newInventory()
      inv.inventory(w)
      for k, s in inv.fields:
        echo prec, "|", name, "|", phase, "|", k, "|", s.count, "|", s.bad, "|", s.minV, "|", s.maxV, "|", s.badExample
      for k, n in inv.skipped:
        echo prec, "|", name, "|", phase, "|SKIP:", k
      flushFile(stdout)
