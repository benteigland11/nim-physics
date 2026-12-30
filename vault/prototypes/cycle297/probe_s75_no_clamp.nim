## Cycle 297 probe (OQ-S75-1e): the S73-2 resting cube with the fsContain AABB clamp off (containBodies = false)
## and the same six tank walls created by hand as static boxes. Do the walls alone fix the chatter?
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc mk[T](nx, ny, nz: int; h: float64; clamp: bool): Scene70[T] =
  var wc = defaultSolverConfig[T]()
  wc.gravity = v[T](0, 0, -9.81)
  wc.substeps = 1
  var sc = defaultSleepConfig[T]()
  sc.timeBeforeSleep = T(1e9)
  result.w = initWorld[T](wc, sc)
  var ec = defaultEulerianConfig[T](nx, ny, nz, T(h))
  ec.fluidDensity = T(1000)
  result.fh = result.w.addEulerianFluid(initEulerianFluid[T](ec))
  var fc = defaultFreeSurfaceConfig[T]()
  if not clamp:
    fc.containBodies = false
    let ext = [float64(nx)*h, float64(ny)*h, float64(nz)*h]
    let big = max(ext[0], max(ext[1], ext[2]))
    let t = max(2*h, 0.5*big)
    for a in 0 .. 2:
      for side in 0 .. 1:
        var he, c: array[3, float64]
        for q in 0 .. 2:
          if q == a:
            he[q] = t
            c[q] = (if side == 0: -t else: ext[q] + t)
          else:
            he[q] = 0.5*ext[q] + 2*t
            c[q] = 0.5*ext[q]
        discard result.w.createStaticBox(v[T](he[0], he[1], he[2]), v[T](c[0], c[1], c[2]), friction = T(0.5))
  result.w.setEulerianFreeSurface(result.fh, fc)

proc run[T](wide, clamp: bool; depth = 0.53) =
  var m: Metrics70
  let h = 1.0/32
  var s = (if wide: mk[T](32, 32, 24, h, clamp) else: mk[T](20, 12, 24, h, clamp))
  let cx = (if wide: 0.5 else: 0.3125)
  let cy = (if wide: 0.5 else: 0.1875)
  let b = s.cube70(v[T](cx, cy, 0.30), 0.25, 2.0)
  if depth > 0: s.pool70(depth)
  var touch = 0
  var maxW, maxFd, minUp = 0.0
  minUp = 1.0
  var qprev = s.w.arena.getSim(b).rot
  for step in 1 .. 120:
    s.step70(m)
    let q = s.w.arena.getSim(b).rot
    let dq = abs(float64(q.x*qprev.x + q.y*qprev.y + q.z*qprev.z + q.w*qprev.w))
    qprev = q
    let bb = s.boxBounds70(b, v[T](0.25, 0.25, 0.25))
    if touch == 0 and bb.lo[2] <= 1e-3: touch = step
    if touch > 0 and step >= touch + 30:
      maxW = max(maxW, float64(length(s.w.arena.getState(b).angVel)))
      maxFd = max(maxFd, 2.0 * arccos(min(1.0, dq)) / dt70)
      minUp = min(minUp, float64(rotate(q, v[T](0, 0, 1)).z))
  echo &"T={$T} wide={wide} clamp={clamp} depth={depth} touch={touch} max|w| after settle={maxW:.5f} maxFD={maxFd:.5f} minUpZ={minUp:.7f}"

for wide in [false, true]:
  run[float64](wide, false)
  run[float32](wide, false)
run[float64](false, false, 0.0)
