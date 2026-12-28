## Example: granular hopper (Build Slice 64).
##
## 180 Hertz-Mindlin glass-like beads (softened stiffness) drain through a V-shaped funnel made of
## two tilted static boxes, fall onto a floor inside a 30 cm bin and knock into a dynamic crate.
## Run: nim c -r -d:release examples/granular_hopper.nim

import std/[math, strformat]
import nim_physics

var cfg = defaultSolverConfig[float64]()
cfg.gravity = vec3(0.0, -9.81, 0.0)
cfg.substeps = 2
var w = initWorld[float64](cfg)
discard w.createStaticBox(vec3(0.4, 0.05, 0.4), vec3(0.0, -0.05, 0.0))
# funnel walls: tilted 35 degrees, leaving a 5 cm outlet (~4 grain diameters) at x = 0
let tilt = 35.0 * PI / 180.0
discard w.createStaticBox(vec3(0.06, 0.004, 0.06), vec3(-0.025 - 0.06 * cos(tilt), 0.15, 0.0), quatFromAxisAngle(vec3(0.0, 0.0, 1.0), -tilt))
discard w.createStaticBox(vec3(0.06, 0.004, 0.06), vec3(0.025 + 0.06 * cos(tilt), 0.15, 0.0), quatFromAxisAngle(vec3(0.0, 0.0, 1.0), tilt))
let crate = w.createBoxBody(vec3(0.02, 0.02, 0.02), vec3(0.05, 0.02, 0.0), mass = 0.05)

var g = initGranularSystem[float64]()
let glass = g.addGranularMaterial(initGranularMaterial(1e6, 0.25, 2500.0, 0.5, 0.4, 0.05))
var n = 0
for i in 0 ..< 6:
  for j in 0 ..< 5:
    for k in 0 ..< 6:
      let p = vec3(-0.04 + 0.0135 * i.float, 0.2 + 0.0135 * k.float, -0.027 + 0.0135 * j.float)
      discard g.addGrain(p, 0.006 - 0.0004 * float((i + j + k) mod 3), glass)
      inc n
# a collecting bin: four infinite DEM-only walls (grains only; the rigid crate is not affected)
discard g.addGranularPlane(vec3(-0.15, 0.0, 0.0), vec3(1.0, 0.0, 0.0))
discard g.addGranularPlane(vec3(0.15, 0.0, 0.0), vec3(-1.0, 0.0, 0.0))
discard g.addGranularPlane(vec3(0.0, 0.0, -0.15), vec3(0.0, 0.0, 1.0))
discard g.addGranularPlane(vec3(0.0, 0.0, 0.15), vec3(0.0, 0.0, -1.0))
let hg = w.addGranularSystem(g)
echo &"{n} grains, DEM step {w.granular(hg).granularTimestep():.3e} s"

let dt = 1.0 / 120.0
for frame in 1 .. 180:
  w.step(dt)
  if frame mod 30 == 0:
    var below = 0
    for i in 0 ..< w.granular(hg).grainCount:
      if w.granular(hg).grainPosition(i).y < 0.1: inc below
    let s = w.granular(hg).granularStats
    echo &"t={frame.float * dt:.2f} s: {below}/{n} grains through the funnel, contacts {s.contacts + s.wallContacts}, KE {w.granular(hg).granularKineticEnergy():.4e} J, crate x={w.bodyPos(crate).x:.4f} m"

var minY = 1e9
for i in 0 ..< w.granular(hg).grainCount:
  minY = min(minY, w.granular(hg).grainPosition(i).y)
echo &"lowest grain centre y = {minY:.4f} m (floor at 0)"
doAssert minY > 0.0, "a grain fell through the floor"
