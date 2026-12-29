## Example: 3D free-surface liquid with two-way floating and sinking bodies (Build Slice 70).
## A closed 24 x 16 x 24 tank (h = 1/24 m) contains two boxes (density ratios 0.5 and 2)
## and a floating sphere (0.25). Pass --dam to start from a dam-break column instead.
## Run: nim c -r -d:release examples/eulerian_free_surface_tank.nim [--dam]
import std/[math, os, strformat]
import nim_physics

let dam = paramCount() > 0 and paramStr(1) == "--dam"
if paramCount() > 0 and not dam:
  quit("usage: eulerian_free_surface_tank [--dam]", 2)

const h = 1.0 / 24.0
var wc = defaultSolverConfig[float64]()
wc.gravity = vec3(0.0, 0.0, -9.81)
wc.substeps = 1
var sleep = defaultSleepConfig[float64]()
sleep.timeBeforeSleep = 1e9
var w = initWorld[float64](wc, sleep)

var cfg = defaultEulerianConfig[float64](24, 16, 24, h)
cfg.fluidDensity = 1000.0
let fluid = w.addEulerianFluid(initEulerianFluid[float64](cfg))
w.setEulerianFreeSurface(fluid, defaultFreeSurfaceConfig[float64]())

var bodies: seq[(string, BodyHandle)]
proc addBox(name: string; x, ratio: float64; bottom: float64) =
  let side = 0.16
  let b = w.createBody(defaultBodyDef[float64](boxShape(vec3(side/2, side/2, side/2)), btDynamic,
    pos = vec3(x, 1.0/3.0, bottom + side/2), mass = 1000.0 * ratio * side*side*side))
  w.setEulerianTwoWay(fluid, b)
  bodies.add((name, b))

if dam:
  addBox("box 0.5", 0.70, 0.5, 0.12)
  addBox("box 2.0", 0.88, 2.0, 0.04)
  let r = 0.07
  let sphere = w.createBody(defaultBodyDef[float64](sphereShape(r), btDynamic,
    pos = vec3(0.60, 0.12, 0.19), mass = 250.0 * 4.0/3.0*PI*r*r*r))
  w.setEulerianTwoWay(fluid, sphere)
  bodies.add(("sphere 0.25", sphere))
  w.fillEulerianLiquid(fluid, vec3(0.0, 0.0, 0.0), vec3(0.40, 2.0/3.0, 0.80))
  w.fillEulerianLiquid(fluid, vec3(0.40, 0.0, 0.0), vec3(1.0, 2.0/3.0, 0.16))
else:
  addBox("box 0.5", 0.20, 0.5, 0.42)
  addBox("box 2.0", 0.50, 2.0, 0.20)
  let r = 0.08
  let sphere = w.createBody(defaultBodyDef[float64](sphereShape(r), btDynamic,
    pos = vec3(0.80, 1.0/3.0, 0.54), mass = 250.0 * 4.0/3.0*PI*r*r*r))
  w.setEulerianTwoWay(fluid, sphere)
  bodies.add(("sphere 0.25", sphere))
  w.fillEulerianLiquid(fluid, vec3(0.0, 0.0, 0.0), vec3(1.0, 2.0/3.0, 0.50))

proc finite(x: float64): bool = classify(x) notin {fcNan, fcInf, fcNegInf}

let initial = w.eulerian(fluid).eulerianFreeSurfaceStats()
let expected = initial.initialVolume + initial.addedVolume
echo(if dam: "Free-surface tank: dam break" else: "Free-surface tank: flat pool")
for step in 0 .. 120:
  if step > 0: w.step(1.0 / 60.0)
  let st = w.eulerian(fluid).eulerianFreeSurfaceStats()
  var ok = finite(st.totalVolume) and finite(st.liquidVolume) and finite(st.ledgerVolume)
  for c in w.eulerian(fluid).freeSurface.c:
    if not finite(c) or c < -1e-12 or c > 1.0 + 1e-12: ok = false
  for i in 0 ..< w.eulerian(fluid).cellKind.len:
    if w.eulerian(fluid).cellKind[i] == uint8(eckSolid) and w.eulerian(fluid).freeSurface.c[i] != 0:
      ok = false
  if abs(st.totalVolume - expected) > 1e-12 * max(expected, h*h*h): ok = false
  for (_, b) in bodies:
    let p = w.arena.getSim(b).pos
    let v = w.arena.getState(b).linVel
    for x in [p.x, p.y, p.z, v.x, v.y, v.z]:
      if not finite(x): ok = false
  if not ok:
    quit(&"non-finite state or volume conservation failure at step {step}", 1)
  if step mod 10 == 0:
    var line = &"t={float64(step)/60.0:5.3f}s volume={st.totalVolume:.8f} ledger={st.ledgerVolume:+.3e}"
    for (name, b) in bodies:
      line.add &"  {name} z={w.arena.getSim(b).pos.z:.4f}"
    line.add &"  retries={st.pressureRetries}"
    echo line
