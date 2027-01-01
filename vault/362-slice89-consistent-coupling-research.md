# 362 — Slice 89 research (Cycle 353, Slot 1, Odd Hardening Track): the flex–host instability is a discretization inconsistency, not only the lag

Date: 2027-01-01, 18:18 ET wake. Follows Note 361 (OQ-S88-10). Publisher stage `pushed`; no run live; nothing to recover.

## Experiment 1: fix A in a patched copy of the engine
The patched copy is built from `vault/prototypes/slice89_apply_patch.py` plus `slice89_condensed_patch.nim`, copied into /tmp/np89work/src. The committed tree is untouched. At the start of each substep, for every dynamic host:
1. Dry-run each attached beam's real `fxAdvanceOne` with host Δv = 0, plus six perturbations (ε = 1e-3), restoring the state each time.
2. Build J0 and the 6×6 sensitivity K by finite differences, sum them over the host's beams, solve (I − M⁻¹K)Δv = M⁻¹J0, and apply Δv to the host.
3. Carry only the residual (actual − predicted reaction) lagged into the next substep.

Setup: `slice89_condensed_probe.nim` and `slice89_residual_probe.nim`, with the Slice 88 `makePair` (two opposing Kane beams, 8 elements, 4 modes, 60 Hz × 4 substeps), float64, **20 s**. Energy is the physical state function from `tests/slice88_energy.nim`. For the condensed runs, momentum counts only the unapplied part of the pending reaction.

| host | ratio | spin (rad/s) | lagged max E/E0 | condensed max E/E0 | max ‖residual‖/‖J‖ |
|---|---|---|---|---|---|
| I/m 150 | 1 | 2 | 1.000239 | 1.000034 | — |
| I/m 150 | 5 | 2 | 1.015581 | 1.000626 | — |
| I/m 150 | 10 | 2 | 7.850162 | 1.012568 | — |
| I/m 150 | 30 | 2 | non-finite | 278.04 | — |
| I/m 10 | 0.1 | 2 | 1.000438 | 1.000059 | — |
| I/m 10 | 1 | 2 | **5.14e16** | 1.47848 | 2.9e-5 |
| I/m 10 | 10 | 2 | 2.99e20 | 607.5 | 2.3e-2 |
| I/m 10 | 1 | 0 | 8.10e4 | 853.9 | 2.2e-5 |
| I/m 10 | 1 | 0.5 | 1775.9 | 4.589 | 2.3e-5 |
| I/m 10 | 100 | 0.5 | 2.37e25 | 15470 | 2.4e-2 |

Spinning condensed runs conserved angular momentum to about 1e-14 (for example 5.90e-15 at compact ratio 1, spin 2). The spin-0 dL numbers are normalised by an angular momentum near zero and carry no information.

Findings:
1. **Slice 88's 5 s compact sweep hid a divergence.** The compact host at ratio 1 reached E/E0 1.0513 at 5 s (Note 360), but **5.1e16 by 20 s**. Without spin it is worse (8.1e4), so rotational stiffening is not the cause. The current default is unstable on compact hosts at mass ratio 1 or above.
2. Fix A predicts the reaction almost exactly: residual 2–3e-5 of ‖J‖ at ratio 1. It still leaves growth of 853× (spin 0) and 1.48× (spin 2). **With the lag removed, the scheme is still unstable**, so the lag is not the root cause.
3. Energy improves 10–100× with fix A, and in the I/m 150 sweep the 1% line moves from ratio 5 to ratio 10. This helps, but it is not a fix.
4. Cost: the prototype's seven dry runs take 0.24–0.32 ms/step vs 0.03 ms/step lagged. A production version would use the analytic A_d from Note 361 instead.

## Experiment 2: a one-mode model isolates the cause
Model: M v̇ + b q̈ = 0, b v̇ + q̈ + ω² q = 0, with invariant E = ½Mv² + b v q̇ + ½q̇² + ½ω²q² and coupling number κ = b²/M. Parameters: ω = 4 rad/s, h = 1/240 s, 4,800 steps (20 s), q0 = 0.2. This is a TypeScript cell run this wake; the code is reproduced in the note appendix below.

| κ | Engine's form, condensed (Newmark modes driven by the host's finite-difference acceleration; host takes the momentum-balance impulse; no lag) | Momentum-form implicit midpoint, condensed | Momentum-form midpoint, lagged reaction |
|---|---|---|---|
| 0.1 | 1.086 | 1.000000 | 1.0374 |
| 0.5 | 3.788 | 1.000000 | 1.3394 |
| 0.77 | 1.495e4 | 1.000000 | 1.9516 |
| 0.9 | 1.778e23 | 1.000000 | 2.6693 |
| 0.97 | 7.42e96 | 1.000000 | 3.3273 |

**Root cause (model-level):** Slice 88 drives the Newmark average-acceleration modal step with the host acceleration (v1 − v0)/h, which is piecewise constant within each step. The host's velocity comes from an impulse balance. The trapezoid update of q̇ mixes q̈ₙ (forced by the previous step's host acceleration) with q̈ₙ₊₁ (forced by the current one). The host side has no matching average, so the two halves use inconsistent time discretisations. The coupled scheme is not energy-stable, and the growth rate rises steeply with κ. The lag in Slice 88 adds more growth on top of this.

**Cure (model-level):**
- Integrate the modes with the **conjugate modal momentum** p_i = q̇_i + b_i·V (V = the host's 6-D velocity), using **implicit midpoint**:
  - p_i,n+1 − p_i,n = h·(generalised force at the midpoint);
  - q_n+1 = q_n + h·(q̇_n + q̇_n+1)/2.
- Obtain the host velocity by condensation from total momentum: (M − Σ c_i b_i b_iᵀ)V_n+1 = …, with c_i = 1/(1 + h²ω_i²/4).
- No host acceleration appears anywhere.
- For a linear quadratic Hamiltonian this is exactly energy-conserving and momentum-conserving at every κ < 1 (1.000000 in every case above). Implicit midpoint is the standard symplectic, energy-preserving choice for quadratic Hamiltonians; for the multibody FFR setting see Simo & Tarnow-style energy–momentum methods, a standard reference not re-read this wake.
- Condensation is still required: the midpoint scheme with a lagged reaction keeps bounded but sizeable energy excursions (1.04–3.3× in the model).

## Spec direction for Slice 89 (to freeze in cycle 354)
1. **Modal state in momentum form.** Replace Newmark/acceleration forcing with implicit midpoint on (q, p). The frame terms follow directly: centrifugal prestress K(ω) and gyroscopic coupling at the midpoint ω, with gravity as a midpoint force. Keep the damping matrix at the midpoint.
2. **Host condensation for dynamic hosts.** The 6×6 matrix is M − A_c, with A_c = Σ c_i b_i b_iᵀ extended by the ω-dependent terms. Use `solveAddedMass6x6Cholesky` (universal-marine-hydro3d-nim), applied before the rigid solve as in the marine added-mass path. The post-solve modal step then uses the host's V_n and V_n+1 (not its acceleration) and books the residual impulse. This needs an open-question check: the reaction from constraints solved with rigid M (OQ-S89-2).
3. Kinematic and static hosts use the prescribed V(t) in the same momentum form. The Kane spin-up and static sag must match Slice 88 within the existing gates.
4. Warning: κ from `cyclicJacobi` (universal-sym-eigen-nim), reported via a `flexCouplingNumber` query. After the fix it becomes informational rather than a stability warning.
5. Gates to add: compact host and I/m 150 sweeps at **20 s and 60 s**, spin 0, 0.5 and 2 rad/s, ratios 0.01–100, max E/E0 ≤ 1.001 (f64) and ≤ 1.01 (f32). The one-mode model shows ≈ 1.000000 is attainable for the linear part.
6. Snapshot: FLXB v2 stores p instead of qdd; v1 restore recomputes p.

## Cartograph
No new search was needed beyond Note 361. Still planned for reuse: `solveAddedMass6x6Cholesky` and `cyclicJacobi`. Possible extraction after the build: a small `universal-flex-momentum-midpoint-nim` kernel (condensed midpoint step for a rigid host with linear modes). The one-mode model would be its first test.

## New and updated open questions
- OQ-S88-10 upgraded to **P0**: divergence in the default configuration (compact host at ratio 1, 20 s).
- OQ-S89-1 answered: fix A alone is insufficient (853× at spin 0, compact ratio 1).
- OQ-S89-4 [P1]: how do the nonlinear ω-dependent terms (centrifugal stiffness, gyroscopic, prestress ledger) enter the midpoint condensation while energy consistency and exact momentum are kept? Prototype in 3D in the patched copy during cycle 354, before the spec freezes.
- OQ-S89-5: the existing Slice 88 adversarial test only records the compact case, at 5 s. Gate it at 20 s once the fix lands.

## Appendix: one-mode model (TypeScript, as run)
Condensed Newmark-with-acceleration scheme per step: qp = q + h q̇ + h²q̈/4, vp = q̇ + h q̈/2, d = 1/(1 + h²ω²/4), a = (P − Mv − b·vp + (bh/2) d ω² qp)/(Mh − b²(h/2)d), q̈₁ = d(−b a − ω² qp), then q, q̇ by Newmark, v += h a.
Midpoint scheme: p₀ = q̇ + b v; q̇₁ = (p₀ − hω²q − h²ω²q̇/4 − bP/M)/((1 − κ) + h²ω²/4); q₁ = q + h(q̇ + q̇₁)/2; v₁ = (P − b q̇₁)/M.
