## Example: two-way rigid <-> Eulerian MAC-grid buoyancy tank (Build Slice 68).
##
## Three spheres (rho_s / rho_f = 0.5, 1, 4) in a closed 24^3 water tank (h = 1/24 m). Each sphere is
## registered with setEulerianTwoWay, so the coupled pressure solve pushes back on it (added mass,
## explicit hydrostatic buoyancy). The heavy sphere sinks onto a static floor slab, the neutral one
## (analytic-volume mass) still rises (z 0.50 -> 0.74 m over 1.5 s here) because buoyancy uses the rasterized
## voxel volume: 136 cells vs 113.1 analytic (+20 %) for this node-centred r = 3h sphere (OQ-S68-12).
## The light one rises to the lid.
## Prints heights, fluid wrench and ms/step.
## Run: nim c -r -d:release examples/eulerian_buoyancy_tank.nim

import std/[math, monotimes, strformat, times]
import nim_physics

const n = 24
let h = 1.0 / float64(n)
var wc = defaultSolverConfig[float64]()
wc.gravity = vec3(0.0, 0.0, -9.81)
wc.substeps = 1
var w = initWorld[float64](wc)

var cfg = defaultEulerianConfig[float64](n, n, n, h)
cfg.fluidDensity = 1000.0
let fluid = w.addEulerianFluid(initEulerianFluid[float64](cfg))

# static floor and lid slabs: grid walls are not rigid colliders, so without a lid the light sphere
# would drift out through the top wall (OQ-S68-11)
discard w.createBody(defaultBodyDef[float64](boxShape(vec3(0.6, 0.6, h)), btStatic, pos = vec3(0.5, 0.5, h)))
discard w.createBody(defaultBodyDef[float64](boxShape(vec3(0.6, 0.6, h)), btStatic, pos = vec3(0.5, 0.5, 1.0 - h)))

let r = 3.0 * h
let vol = 4.0 / 3.0 * PI * r * r * r
var spheres: seq[(string, BodyHandle)]
for (name, ratio, x) in [("light 0.5", 0.5, 0.2), ("neutral 1", 1.0, 0.5), ("heavy 4", 4.0, 0.8)]:
  let b = w.createBody(defaultBodyDef[float64](sphereShape(r), btDynamic, pos = vec3(x, 0.5, 0.5),
                                               mass = ratio * cfg.fluidDensity * vol))
  w.setEulerianTwoWay(fluid, b)
  spheres.add((name, b))

let dt = 1.0 / 60.0
var total = 0.0
for s in 1 .. 90:
  let t0 = getMonoTime()
  w.step(dt)
  total += float64(inNanoseconds(getMonoTime() - t0)) * 1e-6
  if s mod 15 == 0:
    var line = &"t={float64(s) * dt:5.2f}s"
    for (name, b) in spheres:
      let z = w.arena.getSim(b).pos.z
      let fz = w.eulerianFluidWrench(fluid, b).force.z
      line.add &"  {name}: z={z:.3f} Fz={fz:+.3f}"
    echo line
echo &"mean {total / 90.0:.1f} ms/step"
