## Example: buoyant smoke plume around a moving kinematic box (Build Slice 66).
##
## A hot smoke blob rises in a closed 24 x 48 x 24 MAC-grid box (h = 1/24 m) under Boussinesq
## buoyancy with vorticity confinement, while a kinematic box sweeps across its path. Rigid bodies
## are one-way kinematic solids for the Eulerian grid (the fluid does not push back yet).
## Prints kinetic energy, smoke mass, max |div|*h after projection and ms/step.
## Run: nim c -r -d:release examples/smoke_plume.nim

import std/[monotimes, strformat, times]
import nim_physics

var wc = defaultSolverConfig[float64]()
wc.gravity = vec3(0.0, -9.81, 0.0)
wc.substeps = 1
var w = initWorld[float64](wc)

var bd = defaultBodyDef[float64](boxShape(vec3(0.08, 0.08, 0.08)), btKinematic, vec3(0.2, 1.2, 0.5))
bd.linVel = vec3(0.3, 0.0, 0.0)
let box = w.createBody(bd)

var cfg = defaultEulerianConfig[float64](24, 48, 24, 1.0 / 24.0)
cfg.buoyAlpha = 0.1        # smoke weight
cfg.buoyBeta = 2.0         # thermal lift
cfg.vorticityEps = 0.3     # Fedkiw 2001 confinement
cfg.nu = 1e-4
var f = initEulerianFluid(cfg)
f.addSmokeSphere(vec3(0.5, 0.35, 0.5), 0.18, 1.0, 1.0)
let fluid = w.addEulerianFluid(f)

let dt = 1.0 / 30.0
let mass0 = w.eulerian(fluid).smokeMass()
var totalMs = 0.0
for s in 0 ..< 60:
  # world step() does not integrate kinematic bodies; drive the box's pose to match its velocity
  discard w.setBodyPos(box, vec3(0.2 + 0.3 * float(s) * dt, 1.2, 0.5))
  let t0 = getMonoTime()
  w.step(dt)
  let ms = float(inNanoseconds(getMonoTime() - t0)) * 1e-6
  totalMs += ms
  if (s + 1) mod 10 == 0:
    let g = w.eulerian(fluid)
    echo &"step {s + 1:3}: KE {g.kineticEnergy():.4e}  smoke mass {g.smokeMass():.4f} (start {mass0:.4f})  centroid y {g.smokeCentroid().y:.3f} m  max|div|h {g.stats.maxDivergenceH:.1e}  {ms:.1f} ms/step"
echo &"mean {totalMs / 60.0:.1f} ms/step over 60 steps"
