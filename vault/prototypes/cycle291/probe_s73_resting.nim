import std/[math, strformat]
import nim_physics
include "../../../tests/slice70_free_surface_gates.nim"
proc probe[T](ratio: float64) =
  let h=1.0/32
  var m: Metrics70
  var s=make70[T](20,12,24,h)
  let z=(if ratio<1: 0.53+0.125-ratio*0.25 else: 0.30)
  let b=s.cube70(v[T](0.3125,0.1875,z),0.25,ratio)
  s.pool70(0.53)
  for step in 1..120:
    let d=int(s.w.arena.denseIndex(b))
    let bb=s.boxBounds70(b,v[T](0.25,0.25,0.25))
    let up=rotate(s.w.arena.getSim(b).rot,v[T](0,0,1))
    let av=s.w.arena.states[d].angVel
    if step >= 100 and step mod 3 == 0:
      echo &"r={ratio} step={step} ext=({float64(bb.hi[0]-bb.lo[0]):.4f},{float64(bb.hi[1]-bb.lo[1]):.4f},{float64(bb.hi[2]-bb.lo[2]):.4f}) upZ={float64(up.z):.4f} w=({float64(av.x):.4f},{float64(av.y):.4f},{float64(av.z):.4f}) v=({float64(s.w.arena.states[d].linVel.x):.4f},{float64(s.w.arena.states[d].linVel.y):.4f},{float64(s.w.arena.states[d].linVel.z):.4f}) lo=({float64(bb.lo[0]):.4f},{float64(bb.lo[1]):.4f},{float64(bb.lo[2]):.5f}) wallContacts={s.fl.freeSurface.stats.wallContacts}"
    try:
      s.step70(m)
    except NumericalError as e:
      echo &"r={ratio} FAIL step={step} field={$e.diagnostic.field}"
      break
probe[float64](2.0)
