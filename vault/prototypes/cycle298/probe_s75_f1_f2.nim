## Cycle 298 prototype probe: F1 (escape-only clamp, tau = 0.5h) plus an emulated F2 angular predictor with relaxation r.
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc resting[T](wide: bool; relax: float64): tuple[w, fd, up: float64] =
  var m: Metrics70
  let h = 1.0/32
  var s = (if wide: make70[T](32, 32, 24, h) else: make70[T](20, 12, 24, h))
  let cx = (if wide: 0.5 else: 0.3125)
  let cy = (if wide: 0.5 else: 0.1875)
  let b = s.cube70(v[T](cx, cy, 0.30), 0.25, 2.0)
  s.pool70(0.53)
  let hs = s.w.eulerianTwoWayBodies(s.fh)
  var touch = 0
  result.up = 1.0
  var qprev = s.w.arena.getSim(b).rot
  var kprev = v[T](0, 0, 0)
  for step in 1 .. 120:
    s.w.arena.getState(b).angVel = s.w.arena.getState(b).angVel + kprev
    s.step70(m)
    let pv = s.w.eulerianFluids[int(s.fh)].preVel[0]
    let av0 = s.w.arena.getState(b).angVel
    let kick = vec3(av0.x - pv[3], av0.y - pv[4], av0.z - pv[5])
    s.w.arena.getState(b).angVel = av0 - kprev
    kprev = kick * T(relax)
    let q = s.w.arena.getSim(b).rot
    let dq = abs(float64(q.x*qprev.x + q.y*qprev.y + q.z*qprev.z + q.w*qprev.w))
    qprev = q
    let bb = s.boxBounds70(b, v[T](0.25, 0.25, 0.25))
    if touch == 0 and bb.lo[2] <= 1e-3: touch = step
    if touch > 0 and step >= touch + 30:
      result.w = max(result.w, float64(length(s.w.arena.getState(b).angVel)))
      result.fd = max(result.fd, 2.0 * arccos(min(1.0, dq)) / dt70)
      result.up = min(result.up, float64(rotate(q, v[T](0, 0, 1)).z))
  doAssert hs[0] == b

fsProbeTauCells = 0.5
for relax in [1.0, 0.5]:
  for wide in [false, true]:
    let a = resting[float64](wide, relax)
    let c = resting[float32](wide, relax)
    echo &"F1+F2 relax={relax} wide={wide} f64 |w|={a.w:.5f} FD={a.fd:.5f} upZ={a.up:.7f} | f32 |w|={c.w:.5f} FD={c.fd:.5f} upZ={c.up:.7f}"
