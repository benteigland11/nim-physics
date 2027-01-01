## Slice 89 probe 4 (cycle 354): consistent-start Newmark ("restart") + condensed host, 3D engine copy.
import std/[math, strformat, monotimes, times]
import ../../tests/slice88_common
import ../../tests/slice88_pair

proc run(ratio, spec, spinRate: float64; condensed, restart: bool; secs = 20.0; axis = [0.0, 0.0, 1.0]): tuple[e, l, ms: float64] =
  fxCondensed = condensed
  flexRestart = restart
  var p = makePair[float64](ratio, v88[float64](axis[0]*spinRate, axis[1]*spinRate, axis[2]*spinRate), spec)
  proc mom(p: Pair[float64]): Vec3[float64] =
    result = p.totalMomentum().ang
    if fxCondensed and fxPredT.len > 0:
      for b in p.beams:
        let i = int(b.index)
        if p.w.flexBodyView(b).state.pending:
          result = result - vec3(fxPredT[i][0], fxPredT[i][1], fxPredT[i][2])
  let e0 = p.totalEnergy()
  let l0 = mom(p)
  result.e = 1.0
  let t0 = getMonoTime()
  for s in 0 ..< int(secs*60.0):
    p.w.step(1.0/60.0)
    let e = p.totalEnergy()
    if not (e == e) or e > 1e30: result.e = Inf; return
    result.e = max(result.e, e/e0)
    result.l = max(result.l, length(mom(p) - l0)/max(length(l0), 1e-9))
  result.ms = float64(inMicroseconds(getMonoTime()-t0))/1000.0/(secs*60.0)

when isMainModule:
  for spec in [10.0, 150.0]:
    for spin in [0.0, 0.5, 2.0]:
      for ratio in [0.1, 1.0, 10.0, 100.0]:
        let r = run(ratio, spec, spin, false, true)
        let c = run(ratio, spec, spin, true, true)
        echo &"I/m {spec:5.0f} spin {spin:.1f} ratio {ratio:6.1f}: restart-lagged E/E0 {r.e:.6g} | restart+condensed E/E0 {c.e:.7f} dL {c.l:.2e} ({c.ms:.3f} ms/step)"
  let o = run(10.0, 10.0, 2.0, true, true, 20.0, [0.3/sqrt(2.09), 1.0/sqrt(2.09), 1.0/sqrt(2.09)])
  echo &"oblique spin 2 compact ratio 10 restart+condensed: E/E0 {o.e:.7f} dL {o.l:.2e}"
  let o2 = run(1.0, 10.0, 2.0, true, true, 60.0)
  echo &"compact ratio 1 spin 2, 60 s restart+condensed: E/E0 {o2.e:.7f} dL {o2.l:.2e}"
