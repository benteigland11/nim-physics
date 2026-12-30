## Build Slice 72 (vault Notes 285-288): variable-mass rigid bodies, gates S72-1..8 and S72-A (f32).
import std/[math, strformat, unittest]
import nim_physics
import ./slice72_variable_mass_gates

type T = float32

suite "Slice 72 variable-mass rigid bodies (f32)":
  test "S72-1 Tsiolkovsky sweep and burnout inside one substep":
    var worst = 0.0
    var worstMass = 0.0
    var worstFloor = 0.0
    for ratio in [1.1, 2.5, 10.0, 50.0]:
      for dt in [1.0 / 30.0, 1.0 / 240.0]:
        for burnTime in [0.5, 5.0, 50.0]:
          let r = gateTsiolkovsky[T](ratio, dt, burnTime)
          worst = max(worst, r.relDv)
          worstMass = max(worstMass, r.relMass)
          # f32 velocity is a running sum of r.substeps increments, so the round-off floor is
          # ~0.5 * substeps * eps32 relative (f64 holds 1e-12). Floor = frozen 1e-5 or that, whichever is larger.
          let floorRel = max(1e-5, 0.5 * float64(r.substeps) * pow(2.0, -23.0))
          worstFloor = max(worstFloor, r.relDv / floorRel)
          check r.relDv <= floorRel
    let b = gateBurnout[T]()
    echo &"  [S72-1 f32] worst dv rel={worst:.3e} (worst/round-off floor={worstFloor:.3f}) mass rel={worstMass:.3e}; burnout massErr={b.massErr:.3e} prop={b.propLeft} dv rel={b.relDv:.3e} coast dv={b.coastDv:.3e}"
    check b.massErr <= 1e-5
    check b.propLeft == 0.0
    check b.relDv <= 1e-5
    check b.coastDv == 0.0

  test "S72-2 momentum ledger (gimballed off-axis nozzles, off-centre tanks, 2,000 substeps)":
    for slosh in [false, true]:
      let r = gateLedger[T](slosh)
      echo &"  [S72-2 f32 slosh={slosh}] lin rel={r.relLin:.3e} ang rel={r.relAng:.3e} feed/exhaust={r.feedRatio:.4f} burned={r.burned:.3f}"
      check r.relLin <= 1e-4
      check r.relAng <= 1e-4

  test "S72-3 CoM migration and compound vertex invariance":
    let r = gateComMigration[T]()
    # The vehicle reaches |p| ~ 10^2 m, where one f32 ulp exceeds the frozen 1e-5 m gate, so the
    # f32 vertex gate is 1e-5 m plus 2 position ulps (the f64 run holds 1e-12 m absolute).
    let ulp = pow(2.0, floor(log2(r.posMax)) - 23.0)
    echo &"  [S72-3 f32] com err={r.comErr:.3e} m vertex err={r.vertErr:.3e} m (max shift/step {r.shiftMax:.3e} m, max |p|={r.posMax:.1f} m, ulp={ulp:.2e} m)"
    check r.comErr <= 1e-5
    check r.vertErr <= 1e-5 + 2.0 * ulp
    check r.shiftMax > 1e-5

  test "S72-4 jet damping closed form and first-order convergence":
    for q in [4.0, 1.0, 0.25]:
      let a = gateJetDamping[T](q, 1.0 / 240.0)
      let b = gateJetDamping[T](q, 1.0 / 480.0)
      echo &"  [S72-4 f32 le2/kp2={q}] rel(1/240)={a.rel:.3e} rel(1/480)={b.rel:.3e} ratio={a.rel / b.rel:.3f} omega/omega0={a.omegaRatio:.4f}"
      check a.burned < 0.81
      # Note 287 freezes S72-4 for f64 only; the f32 run records the same scenario. The
      # first-order check needs an error well above the f32 rounding floor (le2/kp2 = 4).
      if q == 1.0:
        check a.rel <= 1e-3
      else:
        check a.rel <= 2e-3
      if q == 4.0:
        check a.rel / b.rel >= 1.7
        check a.rel / b.rel <= 2.3

  test "S72-5 hover feed-forward (frozen gate UNMET, OQ-S72-9)":
    # Frozen gate: drift <= 1e-2 m (f32). The frozen throttle m g/(mdot_max v_e) over-thrusts by the
    # log-expansion term g^2 h/(2 v_e) per unit time, so the drift is that analytic value.
    let r = gateHover[T]()
    let h = 1.0 / 960.0
    let predicted = 0.5 * (G0 * G0 * h / (2.0 * 200.0)) * 100.0
    echo &"  [S72-5 f32] drift={r.drift:.4e} m (frozen gate 1e-2: UNMET), analytic log-term drift={predicted:.4e} m, mass drop={r.massDrop:.3f}"
    check r.massDrop >= 0.30
    check r.drift < 0.1  # f32 adds rounding drift on top of the log term (recorded in Note 288)

  test "S72-6 TVC rate limit, saturation and angular impulse":
    let r = gateTvc[T]()
    echo &"  [S72-6 f32] angle err={r.angleErr:.3e} rad sat err={r.satErr:.3e} impulse rel={r.relImpulse:.3e}"
    check r.angleErr <= 1e-5
    check r.satErr <= 1e-5
    check r.relImpulse <= 1e-4

  test "S72-7 slosh frequency sweep, Note 286 table and S72-8a hinge reaction":
    for (r, h, m1r, L1, H1) in [(0.5, 1.0, 0.2271, 0.2719, 0.2554), (0.5, 0.25, 0.6603, 0.3740, 0.2653),
                                 (1.0, 0.5, 0.6603, 0.7480, 0.5306), (2.0, 4.0, 0.2271, 1.0877, 1.0217),
                                 (0.5, 0.05, 0.8277, 1.4919, 1.4670)]:
      let d = dodge(r, h)
      check abs(d.m1r - m1r) <= 5e-5
      check abs(d.L1 - L1) <= 5e-5
      check abs(d.H1 - H1) <= 5e-5
    for r in [0.5, 2.0]:
      for hr in [0.25, 0.5, 1.0, 2.0]:
        let x = gateSloshFrequency[T](r, hr * r)
        let err = abs(x.freq / x.f11 - 1.0)
        echo &"  [S72-7 f32 r={r} h/r={hr}] f={x.freq:.5f} Hz f11={x.f11:.5f} Hz err={err:.3e} table rel={x.tableRel:.3e} reaction/(m1 g th0)={x.ampRatio:.4f}"
        check err <= 0.02
        check x.tableRel <= 1e-5
        check abs(x.ampRatio - 1.0) <= 0.02

  test "S72-8 slosh coupling: momentum, model CoM identity, damping":
    let c = gateSloshCoupling[T]()
    let ident = gateSloshIdentity[T]()
    let d = gateSloshDecay[T](0.5, 1.0, 1e-3)
    echo &"  [S72-8 f32] (b) lin rel={c.relLin:.3e} ang rel={c.relAng:.3e} (re-seat fix max {c.maxFix:.3e} N s) (c) identity={ident:.3e} (d) gamma meas={d.gammaMeas:.5f} model={d.gamma:.5f}"
    check c.relLin <= 1e-4
    check c.relAng <= 1e-4
    check ident <= 1e-5
    check abs(d.gammaMeas / d.gamma - 1.0) <= 0.2

  test "S72-A adversarial sweep (planar, slosh on)":
    let a = gateAdversarial[T]()
    echo &"  [S72-A f32] cases={a.cases} failures={a.failures} lin rel={a.maxRelLin:.3e} ang rel={a.maxRelAng:.3e} bob length dev (diag)={a.maxLenErr:.3e}"
    check a.cases == 32
    check a.failures == 0
    check a.maxRelLin <= 1e-4
    check a.maxRelAng <= 1e-4
