## Cycle 296 probe H-C (OQ-S73-5): emulate a 6-DOF fluid predictor. Before each step, add the previous
## step's measured fluid angular kick so the contact solve sees it; after the step subtract it again
## (the same pattern fsPredict already uses for linear buoyancy). substeps = 1 in the Slice 70 fixture.
import std/[math, strformat]
import nim_physics
import slice70_free_surface_gates

proc run[T](predict: bool; relax: float64) =
  for wide in [false, true]:
    var m: Metrics70
    let h = 1.0/32
    var s = (if wide: make70[T](32, 32, 24, h) else: make70[T](20, 12, 24, h))
    let cx = (if wide: 0.5 else: 0.3125)
    let cy = (if wide: 0.5 else: 0.1875)
    let b = s.cube70(v[T](cx, cy, 0.30), 0.25, 2.0)
    s.pool70(0.53)
    var touch = 0
    var maxPost, minUp, maxXY, maxZ = 0.0
    minUp = 1.0
    var kprev = v[T](0, 0, 0)
    var maxFd = 0.0
    var qprev = s.w.arena.getSim(b).rot
    for step in 1 .. 120:
      if predict: s.w.arena.getState(b).angVel = s.w.arena.getState(b).angVel + kprev
      s.step70(m)
      let f = s.w.eulerianFluids[int(s.fh)]
      let hs = s.w.eulerianTwoWayBodies(s.fh)
      var bi = -1
      for k in 0 ..< hs.len:
        if hs[k] == b: bi = k
      let pv = f.preVel[bi]
      let av0 = s.w.arena.getState(b).angVel
      let kick = vec3(av0.x - pv[3], av0.y - pv[4], av0.z - pv[5])
      if predict:
        s.w.arena.getState(b).angVel = av0 - kprev
        kprev = kick * T(relax)   # predictor for the next step
      let qcur = s.w.arena.getSim(b).rot
      defer: qprev = qcur
      let bb = s.boxBounds70(b, v[T](0.25, 0.25, 0.25))
      if touch == 0 and bb.lo[2] <= 1e-3: touch = step
      if touch > 0 and step >= touch + 30:
        let aw = s.w.arena.getState(b).angVel
        maxPost = max(maxPost, float64(length(aw)))
        maxXY = max(maxXY, sqrt(float64(aw.x*aw.x + aw.y*aw.y)))
        maxZ = max(maxZ, abs(float64(aw.z)))
        let q = s.w.arena.getSim(b).rot
        let dotq = abs(float64(q.x*qprev.x + q.y*qprev.y + q.z*qprev.z + q.w*qprev.w))
        maxFd = max(maxFd, 2.0 * arccos(min(1.0, dotq)) / dt70)
        let up = rotate(s.w.arena.getSim(b).rot, v[T](0, 0, 1))
        minUp = min(minUp, float64(up.z))
    echo &"T={$T} predict={predict} relax={relax} wide={wide} touch={touch} max|w| after settle={maxPost:.4f} minUpZ={minUp:.7f} max|w_xy|={maxXY:.4f} max|w_z|={maxZ:.4f} max finite-diff rotation rate={maxFd:.4f} rad/s"

run[float64](false, 1.0)
run[float64](true, 1.0)
run[float32](false, 1.0)
run[float32](true, 1.0)
