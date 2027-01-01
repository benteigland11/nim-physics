## Slice 89 probe 3 (cycle 353): diagnose the residual instability of fix A.
import std/[math, strformat]
import ../../tests/slice88_common
import ../../tests/slice88_pair

proc run(ratio, spec, spinRate: float64; condensed: bool; secs = 20.0): tuple[e, l, res: float64] =
  fxCondensed = condensed
  var p = makePair[float64](ratio, v88[float64](0,0,spinRate), spec)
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
  for s in 0 ..< int(secs*60.0):
    p.w.step(1.0/60.0)
    let e = p.totalEnergy()
    if not (e == e) or e > 1e30: result.e = Inf; return
    result.e = max(result.e, e/e0)
    result.l = max(result.l, length(mom(p) - l0)/max(length(l0), 1e-9))
    if condensed:
      for b in p.beams:
        let i = int(b.index)
        let st = p.w.flexBodyView(b).state
        let pr = vec3(fxPredT[i][0], fxPredT[i][1], fxPredT[i][2])
        if length(st.pendingTorque) > 1e-12:
          result.res = max(result.res, length(st.pendingTorque - pr)/length(st.pendingTorque))

when isMainModule:
  for spin in [0.0, 0.5, 2.0]:
    for ratio in [1.0, 10.0, 100.0]:
      let a = run(ratio, 10.0, spin, false)
      let b = run(ratio, 10.0, spin, true)
      echo &"compact spin {spin:.1f} ratio {ratio:6.1f}: lagged E/E0 {a.e:.6g} dL {a.l:.2e} | condensed E/E0 {b.e:.6g} dL {b.l:.2e} max |residual|/|J| {b.res:.3e}"
