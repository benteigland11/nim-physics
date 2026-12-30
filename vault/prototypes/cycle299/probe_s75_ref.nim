import std/[strformat]
import nim_physics
import ../../../tests/slice70_free_surface_gates
import ../../../tests/slice75_gates
var m: Metrics70
var s = make70[float64](16, 16, 16, 1.0/16)
let b = s.sphere70(v[float64](0.5, 0.5, 0.5), 0.1, 0.5)
s.w.arena.getState(b).linVel = v[float64](-1, 0, 0)
var wc = defaultSolverConfig[float64]()
wc.gravity = v[float64](0, 0, -9.81)
wc.substeps = 1
var sc = defaultSleepConfig[float64]()
sc.timeBeforeSleep = 1e9
var w = initWorld[float64](wc, sc)
var made = false
var bd = defaultBodyDef[float64](sphereShape[float64](0.1), btDynamic, v[float64](0.5, 0.5, 0.5))
bd.mass = 1000 * 0.5 * 4.0 / 3.0 * 3.141592653589793 * 0.001
let pb = w.createBody(bd)
w.arena.getState(pb).linVel = v[float64](-1, 0, 0)
for step in 1 .. 40:
  s.step70(m)
  if not made:
    for wb in s.w.eulerianWallBodies(s.fh):
      let sim = s.w.arena.getSim(wb)
      discard w.createStaticBox(sim.shape.halfExtents, sim.pos, friction = 0.5)
    made = true
  w.step(1.0/60.0)
  let p = s.pos70(b)
  let q = w.arena.getSim(pb).pos
  let vf = s.w.arena.getState(b).linVel
  let vp = w.arena.getState(pb).linVel
  if step <= 3 or (step >= 14 and step <= 26):
    echo &"step={step} fs x={p.x:.6f} z={p.z:.6f} vz={vf.z:.5f} | plain x={q.x:.6f} z={q.z:.6f} vz={vp.z:.5f}"
