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
  let ax = [0.3/sqrt(2.09), 1.0/sqrt(2.09), 1.0/sqrt(2.09)]
  for spec in [150.0, 10.0]:
    for ratio in [0.01, 0.1, 1.0, 10.0]:
      for (c, r, lab) in [(false, false, "slice88"), (true, true, "restart+cond")]:
        let o = run(ratio, spec, 2.0, c, r, 20.0, ax)
        echo &"oblique I/m {spec:.0f} ratio {ratio:.2f} {lab}: E/E0 {o.e:.6g} dL {o.l:.2e}"
  # ratio 1e-4: host nearly rigid-heavy, beams only
  let z = run(0.0001, 10.0, 2.0, true, true, 20.0, ax)
  echo &"oblique compact ratio 1e-4 restart+cond: E/E0 {z.e:.6g}"
