## Cycle 297 probe (OQ-S75-1d): inside a free-surface world, which hook injects rotation? Variants: registered or unregistered for two-way coupling, dry or wet.
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc run[T](depth: float64; register: bool) =
  var m: Metrics70
  var s = make70[T](20, 12, 24, 1.0/32)
  let b = s.box70(v[T](0.3125, 0.1875, 0.125), v[T](0.25, 0.25, 0.25), 2.0, btDynamic, register)
  if depth > 0: s.pool70(depth)
  var maxW, maxKick, maxPre, maxSkew = 0.0
  var firstStep = 0
  for step in 1 .. 60:
    let w0 = s.w.arena.getState(b).angVel
    s.step70(m)
    let av = s.w.arena.getState(b).angVel
    var kick = 0.0
    var pre = float64(length(av))
    if register:
      let f = s.w.eulerianFluids[int(s.fh)]
      let pv = f.preVel[0]
      pre = sqrt(float64(pv[3]*pv[3] + pv[4]*pv[4] + pv[5]*pv[5]))
      kick = sqrt(float64((av.x-pv[3])*(av.x-pv[3]) + (av.y-pv[4])*(av.y-pv[4]) + (av.z-pv[5])*(av.z-pv[5])))
    if firstStep == 0 and length(av) > T(1e-6):
      firstStep = step
      echo &"  first nonzero |w| at step {step}: w_start={length(w0):.3e} pre-fluid={pre:.3e} kick={kick:.3e} w=({av.x:.3e},{av.y:.3e},{av.z:.3e})"
    maxW = max(maxW, float64(length(av))); maxKick = max(maxKick, kick); maxPre = max(maxPre, pre)
  echo &"T={$T} depth={depth} register={register} max|w|={maxW:.4f} max pre-fluid={maxPre:.4f} max kick={maxKick:.4f}"

for T in [0]:
  run[float64](0.0, true)
  run[float64](0.0, false)
  run[float64](0.53, false)
  run[float64](0.53, true)
