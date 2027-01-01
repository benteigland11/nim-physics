## Slice 89 research probe 2 (cycle 353): fix A (condensed host update) vs lagged baseline.
## Compile against a patched copy of src (/tmp/np89src, patch in vault/prototypes/slice89_condensed_patch.nim).
import std/[math, strformat, times, monotimes]
import ../../tests/slice88_common
import ../../tests/slice88_pair

proc sweepE[T: SomeFloat](ratio, seconds, spec: float64; spin = v88[T](0,0,2)): tuple[e, l: float64, ms: float64] =
  var p = makePair[T](ratio, spin, spec)
  let e0 = p.totalEnergy()
  let l0 = p.totalMomentum().ang
  result.e = 1.0
  let t0 = getMonoTime()
  for i in 0 ..< int(seconds*60.0):
    p.w.step(T(1)/T(60))
    let e = p.totalEnergy()
    if not (e == e) or e > 1e30: result.e = Inf; return
    result.e = max(result.e, e/e0)
    let l = p.totalMomentum().ang
    result.l = max(result.l, length(l - l0)/max(length(l0), 1e-30))
  result.ms = float64(inMicroseconds(getMonoTime()-t0))/1000.0/(seconds*60.0)

when isMainModule:
  for spec in [150.0, 10.0]:
    for ratio in [0.1, 1.0, 3.0, 5.0, 10.0, 30.0, 100.0]:
      let secs = 20.0
      fxCondensed = false
      let a = sweepE[float64](ratio, secs, spec)
      fxCondensed = true
      let b = sweepE[float64](ratio, secs, spec)
      echo &"I/m {spec:5.0f} ratio {ratio:6.2f} {secs:.0f}s: lagged E/E0 {a.e:.6f} dL {a.l:.2e} | condensed E/E0 {b.e:.6f} dL {b.l:.2e} ({a.ms:.3f} vs {b.ms:.3f} ms/step)"
  # oblique spin, compact host, ratio 10
  fxCondensed = true
  let c = sweepE[float64](10.0, 20.0, 10.0, v88[float64](0.3, 1.0, 1.0))
  echo &"oblique spin compact ratio 10 condensed: E/E0 {c.e:.6f} dL {c.l:.2e}"
  fxCondensed = false
  let c2 = sweepE[float64](10.0, 20.0, 10.0, v88[float64](0.3, 1.0, 1.0))
  echo &"oblique spin compact ratio 10 lagged: E/E0 {c2.e:.6f} dL {c2.l:.2e}"
