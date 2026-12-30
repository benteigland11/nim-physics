## Example: resting, floating and capsizing cubes in a free-surface tank (Build Slice 75).
## Resting mode (containToleranceCells = 0.5) lets the tank's wall contacts hold bodies and only clamps genuine
## escapes, so a heavy cube rests on the floor without chattering. Pass --legacy for the Slice 73 exact clamp.
## Run: nim c -r -d:release examples/floating_cubes.nim [--legacy]
import std/[math, os, strformat]
import nim_physics

let legacy = paramCount() > 0 and paramStr(1) == "--legacy"
if paramCount() > 0 and not legacy:
  quit("usage: floating_cubes [--legacy]", 2)

const h = 1.0 / 16.0
var wc = defaultSolverConfig[float64]()
wc.gravity = vec3(0.0, 0.0, -9.81)
wc.substeps = 1
var sleep = defaultSleepConfig[float64]()
sleep.timeBeforeSleep = 1e9
var w = initWorld[float64](wc, sleep)

var cfg = defaultEulerianConfig[float64](24, 12, 12, h)
cfg.fluidDensity = 1000.0
let fluid = w.addEulerianFluid(initEulerianFluid[float64](cfg))
var fs = defaultFreeSurfaceConfig[float64]()
if not legacy: fs.containToleranceCells = 0.5
w.setEulerianFreeSurface(fluid, fs)

const side = 0.25
var cubes: seq[(string, BodyHandle)]
proc addCube(name: string; x, z, ratio, tiltDeg: float64) =
  let a = tiltDeg * PI / 180.0
  let b = w.createBody(defaultBodyDef[float64](boxShape(vec3(side/2, side/2, side/2)), btDynamic,
    pos = vec3(x, 0.375, z), rot = quat(sin(a/2), 0.0, 0.0, cos(a/2)), mass = 1000.0 * ratio * side*side*side))
  w.setEulerianTwoWay(fluid, b)
  cubes.add((name, b))

addCube("resting  rho=2.0 ", 0.25, side/2, 2.0, 0.0)
addCube("floating rho=0.85", 0.75, 0.45 + side/2 - 0.85*side, 0.85, 2.0)
addCube("capsize  rho=0.5 ", 1.25, 0.45 + side/2 - 0.5*side, 0.5, 2.0)
w.fillEulerianLiquid(fluid, vec3(0.0, 0.0, 0.0), vec3(1.5, 0.75, 0.45))

echo &"floating_cubes: mode={(if legacy: \"legacy exact clamp\" else: \"resting (escape-only clamp)\")}"
var clampHits = 0
var maxW: array[3, float64]
for step in 1 .. 180:
  w.step(1.0 / 60.0)
  clampHits += w.eulerianFluids[int(fluid)].freeSurface.stats.wallContacts
  if step > 120:
    for i, (_, b) in cubes:
      maxW[i] = max(maxW[i], length(w.arena.getState(b).angVel))
  if step mod 60 == 0:
    for (name, b) in cubes:
      let up = rotate(w.arena.getSim(b).rot, vec3(0.0, 0.0, 1.0))
      let p = w.arena.getSim(b).pos
      echo &"t={float(step)/60.0:.1f}s {name} z={p.z:.4f} upZ={up.z:+.5f} |w|={length(w.arena.getState(b).angVel):.4f}"
for i, (name, _) in cubes:
  echo &"{name} max |w| over the last second = {maxW[i]:.4f} rad/s"
echo &"clamp hits = {clampHits}"
let restUp = rotate(w.arena.getSim(cubes[0][1]).rot, vec3(0.0, 0.0, 1.0)).z
doAssert restUp > 0.999, "resting cube tipped"
echo "floating_cubes completed successfully."
