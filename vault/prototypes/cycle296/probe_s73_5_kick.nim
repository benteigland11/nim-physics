## Cycle 296 probe (OQ-S73-5): split each resting-cube step's angular velocity into rigid-solve vs fluid-hook parts.
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc run[T]() =
  for wide in [false, true]:
    var m: Metrics70
    let h = 1.0/32
    var s = (if wide: make70[T](32, 32, 24, h) else: make70[T](20, 12, 24, h))
    let cx = (if wide: 0.5 else: 0.3125)
    let cy = (if wide: 0.5 else: 0.1875)
    let b = s.cube70(v[T](cx, cy, 0.30), 0.25, 2.0)
    s.pool70(0.53)
    var touch = 0
    var maxPre, maxPost, sumKick, maxKick = 0.0
    var n = 0
    for step in 1 .. 120:
      let w0 = float64(length(s.w.arena.getState(b).angVel))
      s.step70(m)
      let bb = s.boxBounds70(b, v[T](0.25, 0.25, 0.25))
      if touch == 0 and bb.lo[2] <= 1e-3: touch = step
      if touch > 0 and step >= touch + 30:
        let f = s.w.eulerianFluids[int(s.fh)]
        let hs = s.w.eulerianTwoWayBodies(s.fh)
        var bi = -1
        for k in 0 ..< hs.len:
          if hs[k] == b: bi = k
        doAssert bi >= 0
        let pv = f.preVel[bi]
        let pre = sqrt(float64(pv[3]*pv[3] + pv[4]*pv[4] + pv[5]*pv[5]))
        let av = s.w.arena.getState(b).angVel
        let post = float64(length(av))
        let kick = sqrt(float64((av.x-pv[3])*(av.x-pv[3]) + (av.y-pv[4])*(av.y-pv[4]) + (av.z-pv[5])*(av.z-pv[5])))
        maxPre = max(maxPre, pre); maxPost = max(maxPost, post); maxKick = max(maxKick, kick)
        sumKick += kick; inc n
        if step == touch + 30 or step == 120:
          echo &"  step={step} |w| start={w0:.4f} pre-fluid(last substep)={pre:.4f} post={post:.4f} kick={kick:.4f}"
    echo &"T={$T} wide={wide} touch={touch} max|w| pre-fluid={maxPre:.4f} post={maxPost:.4f} max kick={maxKick:.4f} mean kick={sumKick/float64(max(n,1)):.4f}"

run[float64]()
run[float32]()
