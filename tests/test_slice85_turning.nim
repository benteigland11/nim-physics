## Build Slice 85: honest tracked-turning metrics against an independent
## Wong-Chiang / bristle quasi-static reference (Notes 339-341). S85-1..5, S85-7.
## Vehicle runs use the real PhysicsWorld.step / stepParallel API, float64 and float32.
import std/[unittest, math, strformat]
import nim_physics
import ./slice85_common

var failures85 = 0
proc gate(ok: bool; msg: string) =
  if not ok:
    inc failures85
    echo "  FAILED check: " & msg
  check(ok)

func fin(x: float): bool {.inline.} = x == x and abs(x) != Inf

let g11 = RefGeom(mass: 11000, L: 2.67, gauge: 2.2, width: 0.38, mu: 0.8, cohesion: 0, K: 0.025)

suite "Build Slice 85 reference solver":
  test "S85-1 reference self-checks (Note 340 values)":
    let c = refSteadyTurn(rlCoulomb, g11, -0.6, 0.6)
    let wc = refSteadyTurn(rlWongChiang, g11, -0.6, 0.6)
    let br = refSteadyTurn(rlBristle, g11, -0.6, 0.6)
    echo &"S85-1: coulomb ratio={c.ratio:.5f} slip={c.slip[1]:.5f} | WC ratio={wc.ratio:.5f} slip={wc.slip[1]:.5f} | bristle ratio={br.ratio:.5f} slip={br.slip[1]:.5f} yaw={br.yaw:.5f} iters={c.iterations}/{wc.iterations}/{br.iterations}"
    gate(c.ok and wc.ok and br.ok, "S85-1 Newton converged")
    gate(abs(c.ratio - 0.8910) <= 5e-4, "S85-1 Coulomb free-pivot ratio 0.8910")
    gate(abs(wc.ratio - 0.8766) <= 5e-4, "S85-1 Wong-Chiang ratio 0.8766")
    gate(abs(br.ratio - 0.8710) <= 5e-4, "S85-1 bristle ratio 0.8710")
    gate(abs(br.v) < 1e-9 and abs(br.vy) < 1e-9, "S85-1 symmetric pivot has no translation")
    # Radius trend of the reference itself: turning resistance falls as the radius grows.
    let half = refSteadyTurn(rlBristle, g11, -0.3, 0.6)
    let one = refSteadyTurn(rlBristle, g11, 0.0, 0.6)
    echo &"S85-1: bristle ratio pivot={br.ratio:.4f} half-counter={half.ratio:.4f} one-track={one.ratio:.4f} (ok={half.ok}/{one.ok})"
    gate(half.ok and one.ok and br.ratio > half.ratio and half.ratio > one.ratio, "S85-1 reference radius trend")

template turningTests(T: typedesc) {.dirty.} =
  let tn = $T
  test "S85-2/3 engine vs external reference, yaw closure " & $T:
    var worstWc, worstBr, worstTq, worstSlip, worstClose = 0.0
    for mu in [0.5, 0.8]:
      for K in [0.005, 0.025]:
        for belt in [0.3, 1.2]:
          var g = g11
          g.mu = mu
          g.K = K
          let e = runEngineCase[T](g, -belt, belt)
          let wc = refSteadyTurn(rlWongChiang, g, -belt, belt)
          let br = refSteadyTurn(rlBristle, g, -belt, belt)
          let dWc = abs(e.ratio - wc.ratio) / wc.ratio
          let dBr = abs(e.ratio - br.ratio)
          var dTq, dSl = 0.0
          for s in 0 .. 1:
            let refTq = abs(br.fx[s]) * e.sprocketRadius
            dTq = max(dTq, abs(abs(e.torque[s]) - refTq) / refTq)
            dSl = max(dSl, abs(abs(e.slip[s]) - abs(br.slip[s])))
          let close = abs(e.netMz) / abs(e.couple)
          echo &"S85-2 {tn} mu={mu} K={K} belt=±{belt}: engine={e.ratio:.5f} WC={wc.ratio:.5f} bristle={br.ratio:.5f} dWC={dWc:.3e} dBr={dBr:.3e} torque={e.torque[1]:.1f} dTq={dTq:.3e} slip={e.slip[1]:.5f}/{br.slip[1]:.5f} closure={close:.3e} cv={e.yawCv:.2e}"
          gate(e.finite and wc.ok and br.ok, "S85-2 finite and references converged")
          worstWc = max(worstWc, dWc); worstBr = max(worstBr, dBr)
          worstTq = max(worstTq, dTq); worstSlip = max(worstSlip, dSl)
          worstClose = max(worstClose, close)
    echo &"S85-2 {tn} worst: dWC={worstWc:.3e} dBr={worstBr:.3e} dTq={worstTq:.3e} dSlip={worstSlip:.3e} closure={worstClose:.3e}"
    gate(worstWc <= 0.02, "S85-2 engine within 2 % of Wong-Chiang")
    gate(worstBr <= 3e-3, "S85-2 engine within 3e-3 of the bristle reference")
    gate(worstTq <= 0.01, "S85-2 sprocket torque within 1 %")
    gate(worstSlip <= 2e-3, "S85-2 slip within 2e-3")
    gate(worstClose <= 1e-3, "S85-3 firm yaw-moment closure")
    # Soft soil: the compaction resistance carries the remaining yaw moment.
    let loam = runEngineCase[T](g11, -0.6, 0.6, firm = false)
    let closeLoam = abs(loam.netMz + loam.compactionYaw) / abs(loam.couple)
    echo &"S85-3 {tn} loam: net mz={loam.netMz:.2f} compaction yaw={loam.compactionYaw:.2f} couple={loam.couple:.1f} closure={closeLoam:.3e} (without compaction {abs(loam.netMz)/abs(loam.couple):.3e}) ratio={loam.ratio:.4f}"
    gate(loam.finite and closeLoam <= 1e-3, "S85-3 loam yaw closure including compaction")

  test "S85-4 documented bristle vs Wong-Chiang gap at K 0.1 " & $T:
    var g = g11
    g.K = 0.1
    let e = runEngineCase[T](g, -0.6, 0.6)
    let legacy = runEngineCase[T](g, -0.6, 0.6, legacy = true)
    let wc = refSteadyTurn(rlWongChiang, g, -0.6, 0.6)
    let br = refSteadyTurn(rlBristle, g, -0.6, 0.6)
    let gap = (wc.ratio - e.ratio) / wc.ratio
    let legacyGap = (wc.ratio - legacy.ratio) / wc.ratio
    echo &"S85-4 {tn}: engine={e.ratio:.5f} WC={wc.ratio:.5f} bristle={br.ratio:.5f} gap={gap:.4f}; legacy={legacy.ratio:.5f} legacy gap={legacyGap:.4f}"
    gate(legacy.finite and legacyGap >= 0.05 and legacyGap <= 0.10, "S85-4 legacy K 0.1 gap pinned to 5-10 %")
    gate(e.finite and fin(gap), "S85-4 default gap is finite")
    gate(abs(e.ratio - br.ratio) <= 3e-3, "S85-4 engine still matches the bristle reference")

  test "S85-5 planted errors are caught " & $T:
    let br = refSteadyTurn(rlBristle, g11, -0.6, 0.6)
    let wc = refSteadyTurn(rlWongChiang, g11, -0.6, 0.6)
    let bad = runEngineCase[T](g11, -0.6, 0.6, plantedLateral = 0.05)
    let refTq = abs(br.fx[1]) * bad.sprocketRadius
    let dTq = abs(abs(bad.torque[1]) - refTq) / refTq
    let caughtA = abs(bad.ratio - br.ratio) > 3e-3 or dTq > 0.01
    echo &"S85-5a {tn}: planted +5 % lateral stress ratio={bad.ratio:.5f} vs {br.ratio:.5f} dTq={dTq:.3e} caught={caughtA}"
    gate(caughtA, "S85-5a planted lateral-stress scale detected")
    let good = runEngineCase[T](g11, -0.6, 0.6)
    let netRatio = abs(good.netMz) / (g11.mu * g11.mass * G85 * g11.L / 4)
    let caughtB = abs(netRatio - wc.ratio) / wc.ratio > 0.02
    echo &"S85-5b {tn}: Slice-84 metric (net mz) ratio={netRatio:.5f} vs WC {wc.ratio:.5f} caught={caughtB}"
    gate(caughtB, "S85-5b net-mz metric rejected")

  test "S85-7 determinism serial vs 4 workers " & $T:
    let a = runEngineCase[T](g11, -0.6, 0.6, seconds = 12.0, avgFrom = 6.0)
    let b = runEngineCase[T](g11, -0.6, 0.6, seconds = 12.0, avgFrom = 6.0, workers = 4)
    let c = runEngineCase[T](g11, -0.6, 0.6, seconds = 12.0, avgFrom = 6.0)
    echo &"S85-7 {tn}: serial={a.hash:016x} 4w={b.hash:016x} rerun={c.hash:016x} mzLateral={a.lateralMoment:.6f}/{b.lateralMoment:.6f}"
    gate(a.hash == b.hash and a.hash == c.hash, "S85-7 world hash serial = 4 workers = rerun")
    gate(a.lateralMoment == b.lateralMoment, "S85-7 mzLateral bit-identical")

suite "Build Slice 85 tracked turning float64":
  turningTests(float64)

suite "Build Slice 85 tracked turning float32":
  turningTests(float32)

echo &"Slice 85 turning failed checks: {failures85}"
if failures85 > 0: quit(1)
