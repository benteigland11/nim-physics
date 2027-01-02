## Slice 89: condensed flex-host coupling with consistent-start Newmark (Notes 361–363).
## Sweeps through the real step() API in float32 and float64.
import std/[unittest, math, strformat]
import ./slice88_common
import ./slice88_pair
import ../cg/universal_bench_stats_nim/src/bench_stats_lib

type Run = object
  maxRatio, drift: float64
  finite: bool
  warnings: uint32

proc pairRun[T: SomeFloat](ratio, spec, spin: float64; seconds: float64; axis = [0.0, 0.0, 1.0];
                          fd = false; lagged = false): Run =
  var p = makePair[T](ratio, v88[T](axis[0]*spin, axis[1]*spin, axis[2]*spin), spec)
  p.w.setFlexVerificationCoupling(lagged = lagged, fdSensitivity = fd)
  let e0 = totalEnergy(p)
  let l0 = totalMomentum(p).ang
  result.finite = true
  result.maxRatio = 1.0
  for i in 0 ..< int(round(seconds*60.0)):
    p.w.step(T(1.0/60.0))
    let e = totalEnergy(p)
    if classify(e) in {fcNan, fcInf, fcNegInf} or e > 1e30:
      result.finite = false
      break
    result.maxRatio = max(result.maxRatio, e/e0)
    if spin > 0.0:
      result.drift = max(result.drift, length(totalMomentum(p).ang - l0)/length(l0))
    if result.maxRatio > 10.0: break
  result.warnings = p.w.flexCouplingWarning()

proc couplingTests[T: SomeFloat](label: string) =
  suite "Slice 89 condensed coupling " & label:
    test "G1 axis-aligned sweep: host inertia x spin x mass ratio, 20 s":
      for spec in [10.0, 150.0]:
        for spin in [0.0, 0.5, 2.0]:
          for ratio in [0.01, 0.1, 1.0, 10.0, 100.0]:
            let r = pairRun[T](ratio, spec, spin, 20.0)
            echo &"S89 sweep {label}: I/m {spec:.0f} spin {spin:.1f} ratio {ratio:.2f}: max E/E0 {r.maxRatio:.7f}; dL {r.drift:.3e}; warnings {r.warnings}"
            check r.finite
            let limit = if ratio <= 10.0: 1.005 else: 1.06
            let excess = when T is float64: limit - 1.0 else: 2.0*(limit - 1.0)
            check r.maxRatio <= 1.0 + excess
            if spin > 0.0:
              check r.drift <= (when T is float64: 1e-12 else: 1e-4)
            check r.warnings == 0

    test "G2 compact host, ratio 1, 60 s":
      let r = pairRun[T](1.0, 10.0, 2.0, 60.0)
      echo &"S89 compact 60 s {label}: max E/E0 {r.maxRatio:.7f}; dL {r.drift:.3e}"
      check r.finite
      check r.maxRatio <= (when T is float64: 1.001 else: 1.002)

    test "G3 oblique spin with an axial component":
      let ax = [0.3/sqrt(2.09), 1.0/sqrt(2.09), 1.0/sqrt(2.09)]
      for (spec, ratio) in [(150.0, 0.1), (150.0, 1.0), (10.0, 0.1), (10.0, 1.0)]:
        let r = pairRun[T](ratio, spec, 2.0, 20.0, ax)
        echo &"S89 oblique {label}: I/m {spec:.0f} ratio {ratio:.2f}: max E/E0 {r.maxRatio:.6f}; dL {r.drift:.3e}; warnings {r.warnings}"
        check r.finite
        check r.maxRatio <= (when T is float64: 1.03 else: 1.06)
      # Known limit (OQ-S89-4): compact host at ratio 10 with axial spin must at least be flagged.
      let lim = pairRun[T](10.0, 10.0, 2.0, 20.0, ax)
      echo &"S89 oblique limit {label}: I/m 10 ratio 10: max E/E0 {lim.maxRatio:.6g}; finite {lim.finite}; warnings {lim.warnings}"
      check lim.warnings > 0

    test "analytic sensitivity reproduces the finite-difference coupling":
      let a = pairRun[T](1.0, 10.0, 2.0, 20.0)
      let f = pairRun[T](1.0, 10.0, 2.0, 20.0, fd = true)
      echo &"S89 analytic vs FD {label}: max E/E0 {a.maxRatio:.8f} vs {f.maxRatio:.8f}"
      check abs(a.maxRatio - f.maxRatio) <= 1e-4

    test "coupling number matches the modal participation analysis":
      var p = makePair[T](1.0, v88[T](0, 0, 2), 10.0)
      p.w.step(T(1.0/60.0))
      let k = float64(p.w.flexCouplingNumber(p.host))
      echo &"S89 kappa {label}: compact ratio 1: {k:.5f} (Note 361 probe: 0.76569 with c = 1)"
      check abs(k - 0.7657) < 2e-3
      var q = makePair[T](1.0, v88[T](0, 0, 2), 150.0)
      q.w.step(T(1.0/60.0))
      check abs(float64(q.w.flexCouplingNumber(q.host)) - 0.4007) < 2e-3

    test "lagged Slice 88 coupling is a valid negative control":
      let r = pairRun[T](1.0, 10.0, 2.0, 20.0, lagged = true)
      echo &"S89 lagged control {label}: compact ratio 1: max E/E0 {r.maxRatio:.6g}; finite {r.finite}"
      check (not r.finite) or r.maxRatio > 1.01

    test "determinism across workers and restore; zero allocations":
      proc runOnce(workers, restoreAt: int): tuple[hash: uint64, allocs: int] =
        var p = makePair[T](3.0, v88[T](0, 0, 2), 10.0)
        var pool: ForkJoinPool
        if workers > 0: pool = initForkJoinPool(workers)
        for i in 0 ..< 240:
          if i == restoreAt:
            let saved = p.w.saveWorldBytes()
            doAssert saved.error == seOk
            var fresh = makePair[T](3.0, v88[T](0, 0, 2), 10.0)
            doAssert fresh.w.restoreWorldBytes(saved.data) == seOk
            p = move(fresh)
          if i >= 30:
            let delta = countAllocs:
              (if workers > 0: p.w.stepParallel(T(1.0/60.0), pool) else: p.w.step(T(1.0/60.0)))
            result.allocs += int(delta.allocs)
          else:
            if workers > 0: p.w.stepParallel(T(1.0/60.0), pool) else: p.w.step(T(1.0/60.0))
        result.hash = p.w.worldStateHash()
        if workers > 0: pool.shutdown()
      let a = runOnce(0, -1)
      let b = runOnce(4, -1)
      let c = runOnce(8, 121)
      echo &"S89 determinism {label}: hashes {a.hash} {b.hash} {c.hash}; allocs {a.allocs} {b.allocs}"
      check a.hash == b.hash
      check a.hash == c.hash
      check a.allocs == 0
      check b.allocs == 0

couplingTests[float64]("f64")
couplingTests[float32]("f32")
