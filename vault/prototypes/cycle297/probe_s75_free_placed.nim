## Cycle 297 probe (OQ-S75-1b): a free cube placed at rest on the floor, with no drop. Does it chatter without sloshing?
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc run[T](wide: bool; z0: float64; depth = 0.53) =
  var m: Metrics70
  let h = 1.0/32
  var s = (if wide: make70[T](32, 32, 24, h) else: make70[T](20, 12, 24, h))
  let cx = (if wide: 0.5 else: 0.3125)
  let cy = (if wide: 0.5 else: 0.1875)
  let b = s.cube70(v[T](cx, cy, z0), 0.25, 2.0)
  if depth > 0: s.pool70(depth)
  var maxW, maxFd, minUp = 0.0
  minUp = 1.0
  var firstBig = 0
  var qprev = s.w.arena.getSim(b).rot
  for step in 1 .. 120:
    s.step70(m)
    let q = s.w.arena.getSim(b).rot
    let dq = abs(float64(q.x*qprev.x + q.y*qprev.y + q.z*qprev.z + q.w*qprev.w))
    let fd = 2.0 * arccos(min(1.0, dq)) / dt70
    qprev = q
    let wv = float64(length(s.w.arena.getState(b).angVel))
    if firstBig == 0 and wv > 1e-2: firstBig = step
    if step >= 31:
      maxW = max(maxW, wv); maxFd = max(maxFd, fd)
      minUp = min(minUp, float64(rotate(q, v[T](0, 0, 1)).z))
  echo &"T={$T} wide={wide} depth={depth} z0={z0} first|w|>1e-2 step={firstBig} steps31-120 max|w|={maxW:.4f} maxFD={maxFd:.4f} minUpZ={minUp:.7f}"

for wide in [false, true]:
  run[float64](wide, 0.125, 0.0)
  run[float32](wide, 0.125, 0.0)
  run[float64](wide, 0.125, 0.06)
