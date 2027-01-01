# 336 — Slice 84 Probes: Shear Damping, Pressure Distribution and Pivot-Turn Moment (Cycle 333, Slot 1, Even Creative Track)

**Date:** 2026-12-31 (~19:55 EST). Continues Note 335 (tracked vehicles, Lagrangian track-shoe shear memory).
Prototypes: `vault/prototypes/cycle333_track_probes.nim` (OQ-S84-3, -4 and first damping pass) and `cycle333_track_probes_damping.nim` (final damping probe). All numbers below were printed by these runs in f64 and f32; the two precisions agree to ≤ 5e−4 relative in every row.

## 1. OQ-S84-1 — how to damp the shoe shear spring
Setup: symmetric 11 t two-track vehicle, sandy loam (c 1720 Pa, φ 29°, K 0.025 m), L 2.67 m, b 0.38 m, 40 shoes, sprocket r 0.3 m, belt inertia 60 kg m², compaction-resistance stand-in 6 % of load (tanh-regularised). Drive 8 s at 2.5 kN·m, hold belt speed 8 s (steady slip, averaged over the last 4 s), then cut torque and coast 6 s. Ring frequency √(k₀/m_eff) ≈ 60 rad/s (≈ 9.5 Hz). "steadyErr" = (F_JH(mean slip) − required traction) / required traction; "flips" = slip-velocity sign changes in the coast after 0.2 s.

| Scheme | steadyErr (h = 1/60 … 1/480) | coast flips | verdict |
|---|---|---|---|
| explicit, no damping | +2.0e−3 … +3.5e−3 | 39–42 | accurate but rings |
| explicit Kelvin–Voigt on slip rate, ζ 0.3 | −8.5e−2 | 2–4 | **biased** |
| explicit Kelvin–Voigt, ζ 1.0 | −2.36e−1 | 1–25 | **biased** |
| linearised backward Euler on shear force | −9.7e−2 (1/60) → −1.2e−2 (1/480) | 5–21 | O(h) bias, damping fades as h → 0 |
| **high-pass damper** F_d = c_d (u − u_f), u_f low-pass of slip, τ_f = 0.5 s, ζ 0.3 | **≤ 2.1e−4** | 2–4 | accurate and damped |
| high-pass damper, ζ 1.0 | ≤ 2.7e−4 | 0 for h ≤ 1/120; 25 at h = 1/60 | explicit limit hit at 2ζωh ≈ 2 |

Findings:
1. Kelvin–Voigt damping on slip velocity is wrong for tracks: steady driving needs nonzero slip, so any damping on raw slip adds a steady force and falsifies the traction curve.
2. The linearised implicit step adds k_T h u to the force at steady slip, an O(h) traction bias, and its numerical damping vanishes at small h.
3. **Decision for the spec:** high-pass (slip-deviation) damper with τ_f = 0.5 s, default ζ = 0.5, and the explicit stability guard ζ_eff = min(ζ, 0.5 / (ω h)) with ω = √(k_T / m_eff) computed per step (keeps 2ζωh ≤ 1). Its work must appear in the ledger as a dissipation term (OQ-S84-2). Because it only damps deviation from a 0.5 s running slip, steady drawbar curves stay on Janosi–Hanamoto.

## 2. OQ-S84-3 — pressure distribution along the patch
Steady traction with pressure peaked under 5 road wheels (squared-cosine bumps of relative height "peak", normalised to the same total load), 80 shoes, v_b 5 m/s:

| peak | F/F_JH at s = 0.02 | s = 0.10 | s = 0.40 |
|---|---|---|---|
| 0 (uniform) | 0.99995 | 0.99996 | 0.99996 |
| 1 | 0.99803 | 1.00134 | 1.00408 |
| 3 | 0.99650 | 1.00245 | 1.00737 |

Bekker sinkage (sandy loam k_c 5270, k_φ 1.515e6, n 0.7) at mean pressure 53.2 kPa: 8.26 mm; at 2× mean 22.22 mm; at 3× 39.66 mm.
Findings: traction is insensitive to road-wheel peaking (< 0.75 %), but sinkage and hence compaction resistance are very sensitive (4.8× at 3× peak). **Decision:** use a trapezoidal (linear) pressure per track from its normal load and pitch moment, which captures fore/aft load transfer on slopes and under drawbar (it matters for turning moment and tipping); road-wheel peaking stays optional (OQ-S84-3 kept open at P2 for compaction).

## 3. OQ-S84-4 — turning moment
Two tracks at ±B/2 (B 2.2 m), W 108 kN, firm ground μ 0.5, line load uniform, yaw rate 0.5 rad/s imposed kinematically (no sideslip):

| Case | K = 0.002 | K = 0.025 | K = 0.100 | reference |
|---|---|---|---|---|
| braked tracks spun in place (2D slip) | 0.99998 | 0.99998 | 0.99998 | saturated Coulomb ∫ μ p |r| dA = 71,780 N·m |
| counter-rotating belts, v_b = ΩB/2 (pure lateral slip) | 0.604 | 0.590 | 0.538 | μWL/4 = 36,045 N·m |

Findings:
1. The braked-spin case reproduces the exact saturated Coulomb moment to 2e−5 in f32 and f64. Good closed-form gate.
2. In a true pivot the moment is only 54–60 % of Steeds' μWL/4, even for very small K. Reason (from the shear path): a shoe's lateral shear displacement j_y = ∫Ωx dt keeps the sign it gained in the front half while it unwinds in the rear half, so the rear half does not reverse its stress as the Coulomb picture assumes. This is the Wong–Chiang (2001) effect: shear-displacement theory predicts lower turning resistance than fixed-coefficient models. With no sideslip allowed, this run also leaves a net lateral force that a free vehicle would balance by shifting its turning pole; that pole shift is not modelled here (hypothesis to verify in the build scene).
3. **Gate change:** drop "pivot moment vs μWL/4 within 3 %". Use instead (a) braked spin vs the Coulomb integral (≤ 1e−3), and (b) a free-vehicle pivot in the real `step()` API: check that the measured sustained yaw rate is steady, the turning pole shifts to balance lateral force (net lateral force → 0), and the sprocket torques are consistent with the model's own quasi-static moment integral within 3 %. Record the μWL/4 ratio as information only.

## 4. Cartograph
No change from Note 335: there is no track widget (62 universal widgets searched). The damper and trapezoidal pressure go into the planned `universal-track-terramechanics-nim`; soils from `universal-vehicle-tire3d-nim` 1.1.1; engine/gearbox from `universal-drivetrain-nim` 1.0.2.

## 5. Next (cycle 334, Slot 2): freeze the spec
API (TrackSystem in dynamics/, widget kernels), high-pass damper with stability guard, trapezoidal pressure, revised S84-4, energy ledger terms (shear storage, damper and slip dissipation, compaction), snapshot section, dozer work-site viability scene, bench_allocs selector, and build order with WIP-branch fallback.
