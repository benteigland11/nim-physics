## Cycle 297 probe H-D (OQ-S75-1): fluid wrench on a held, grid-aligned cube resting on the floor.
## Each step the cube's pose is restored and its velocity zeroed, so the post-fluid velocity change is the fluid kick alone.
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc run[T](wide, drop: bool) =
  var m: Metrics70
  let h = 1.0/32
  var s = (if wide: make70[T](32, 32, 24, h) else: make70[T](20, 12, 24, h))
  let cx = (if wide: 0.5 else: 0.3125)
  let cy = (if wide: 0.5 else: 0.1875)
  let z0 = (if drop: 0.30 else: 0.125)
  let b = s.cube70(v[T](cx, cy, z0), 0.25, 2.0)
  s.pool70(0.53)
  let hs = s.w.eulerianTwoWayBodies(s.fh)
  var bi = -1
  for k in 0 ..< hs.len:
    if hs[k] == b: bi = k
  var maxK, sumK, maxKz, maxTq, maxCorr = 0.0
  var n = 0
  var p0 = s.w.arena.getSim(b).pos
  let q0 = s.w.arena.getSim(b).rot
  var touch = 0
  for step in 1 .. 120:
    if touch > 0 or not drop:
      s.w.arena.getSim(b).rot = q0
      s.w.arena.getState(b).angVel = v[T](0, 0, 0)
      s.w.arena.getState(b).linVel = v[T](0, 0, 0)
      if touch > 0: s.w.arena.getSim(b).pos = p0
    s.step70(m)
    let bb = s.boxBounds70(b, v[T](0.25, 0.25, 0.25))
    if touch == 0 and bb.lo[2] <= 1e-3:
      touch = step
      p0 = s.w.arena.getSim(b).pos
    if (not drop and step >= 31) or (drop and touch > 0 and step >= touch + 30):
      let f = s.w.eulerianFluids[int(s.fh)]
      let pv = f.preVel[bi]
      let av = s.w.arena.getState(b).angVel
      let k = sqrt(float64((av.x-pv[3])*(av.x-pv[3]) + (av.y-pv[4])*(av.y-pv[4]) + (av.z-pv[5])*(av.z-pv[5])))
      maxK = max(maxK, k); sumK += k; inc n
      maxKz = max(maxKz, abs(float64(av.z - pv[5])))
      let wr = s.w.eulerianFluidWrench(s.fh, b)
      maxTq = max(maxTq, float64(length(wr.torque)))
      let cr = s.w.eulerianFluidCorrectionWrench(s.fh, b)
      maxCorr = max(maxCorr, float64(length(cr.torque)))
  echo &"T={$T} wide={wide} drop={drop} touch={touch} n={n} kick max={maxK:.4f} mean={sumK/float64(max(n,1)):.4f} max|kick_z|={maxKz:.4f} rad/s; max|fluid torque|={maxTq:.4f} N m; max|correction torque|={maxCorr:.4f} N m"

for wide in [false, true]:
  for drop in [true, false]:
    run[float64](wide, drop)
run[float32](false, false)
