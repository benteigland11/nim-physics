## Cycle 298 prototype probe: escape-only fsContain (patched src copy at /tmp/c298/src; the repo src is unchanged).
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc resting[T](wide: bool): tuple[w, fd, up: float64] =
  var m: Metrics70
  let h = 1.0/32
  var s = (if wide: make70[T](32, 32, 24, h) else: make70[T](20, 12, 24, h))
  let cx = (if wide: 0.5 else: 0.3125)
  let cy = (if wide: 0.5 else: 0.1875)
  let b = s.cube70(v[T](cx, cy, 0.30), 0.25, 2.0)
  s.pool70(0.53)
  var touch = 0
  result.up = 1.0
  var qprev = s.w.arena.getSim(b).rot
  for step in 1 .. 120:
    s.step70(m)
    let q = s.w.arena.getSim(b).rot
    let dq = abs(float64(q.x*qprev.x + q.y*qprev.y + q.z*qprev.z + q.w*qprev.w))
    qprev = q
    let bb = s.boxBounds70(b, v[T](0.25, 0.25, 0.25))
    if touch == 0 and bb.lo[2] <= 1e-3: touch = step
    if touch > 0 and step >= touch + 30:
      result.w = max(result.w, float64(length(s.w.arena.getState(b).angVel)))
      result.fd = max(result.fd, 2.0 * arccos(min(1.0, dq)) / dt70)
      result.up = min(result.up, float64(rotate(q, v[T](0, 0, 1)).z))

proc sweep[T](): tuple[escapes, hits, cases: int; pen, maxOut: float64] =
  fsProbeHits = 0
  for shape in 0 .. 1:
    for speed in [1.0, 5.0, 20.0]:
      for ratio in [0.5, 4.0]:
        for wall in 0 .. 5:
          var m: Metrics70
          let h = 1.0/16
          var s = make70[T](16, 16, 16, h)
          let c = v[T](0.5, 0.5, 0.5)
          let b = (if shape == 0: s.cube70(c, 0.2, ratio) else: s.sphere70(c, 0.1, ratio))
          var vel = [0.0, 0.0, 0.0]
          vel[wall div 2] = (if wall mod 2 == 0: -speed else: speed)
          s.w.arena.getState(b).linVel = v[T](vel[0], vel[1], vel[2])
          let half = (if shape == 0: 0.1*sqrt(3.0) else: 0.1)
          var esc = false
          for step in 1 .. 40:
            s.step70(m)
            let p = s.pos70(b)
            for a in 0 .. 2:
              let x = float64([p.x, p.y, p.z][a])
              if not (x >= -1e-9 and x <= 1.0 + 1e-9): esc = true
              result.maxOut = max(result.maxOut, max(-x, x - 1.0))
              if shape == 1:
                result.pen = max(result.pen, max(0.0, max(half - x, x + half - 1.0)))
          if esc: inc result.escapes
          inc result.cases
  result.hits = fsProbeHits

for tau in [-1.0, 0.5, 1.0]:
  fsProbeTauCells = tau
  for wide in [false, true]:
    let a = resting[float64](wide)
    let c = resting[float32](wide)
    echo &"tau={tau} wide={wide} f64 |w|={a.w:.5f} FD={a.fd:.5f} upZ={a.up:.7f} | f32 |w|={c.w:.5f} FD={c.fd:.5f} upZ={c.up:.7f}"
  let sw = sweep[float64]()
  echo &"tau={tau} S73-4 f64 cases={sw.cases} escapes={sw.escapes} clampHits={sw.hits} max sphere pen={sw.pen:.3e} m max COM outside={sw.maxOut:.3e}"
