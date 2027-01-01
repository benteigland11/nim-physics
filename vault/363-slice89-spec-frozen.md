# 363 — Slice 89 spec frozen (Cycle 354, Slot 2, Odd Hardening Track): consistent-start Newmark + condensed host coupling

Date: 2027-01-01, 18:43 ET wake. Follows Notes 361–362 (OQ-S88-10, P0). Publisher stage `pushed`; nothing to recover.

## Key result this wake: a minimal fix exists in Newmark form
The one-mode model (TypeScript; ω = 4 rad/s, h = 1/240 s, 20 s) shows that the implicit-midpoint cure from Note 362 is equivalent to a small change to the existing Newmark step. At the start of every step, re-evaluate q̈ₙ from the **current** step's frame loads instead of carrying the previous step's value. This "restart" makes the trapezoid see a constant host acceleration across the step. Together with condensation, the change in modal momentum is then exactly −hω²q_mid, the same as implicit midpoint.

| κ | restart + condensed | restart + lagged | old start + condensed |
|---|---|---|---|
| 0.1 | 1.0000000 | 1.180 | 1.086 |
| 0.5 | 1.0000000 | 14.31 | 3.786 |
| 0.77 | 1.0000000 | 1.428e8 | 1.487e4 |
| 0.9 | 1.0000000 | 3.1e37 | 1.6e23 |
| 0.97 | 1.0000000 | 5.4e95 | non-finite |

Both parts are needed: restart alone, with the lagged reaction, is worse than the current scheme.

## 3D confirmation in a patched copy of the engine
`vault/prototypes/slice89_apply_restart_patch.py` applies the Note 362 condensation patch plus the restart (global `flexRestart` in flex_body.nim). Probes: `slice89_restart_probe.nim` and `slice89_oblique_probe.nim`. Setup: Slice 88 `makePair` (two opposing Kane beams, 8 elements, 4 modes, 60 Hz × 4 substeps), float64, 20 s. Values are max E/E0. dL is angular-momentum drift relative to L0; it is meaningful only for spinning cases.

| host | spin (rad/s, z) | ratio 0.1 | ratio 1 | ratio 10 | ratio 100 |
|---|---|---|---|---|---|
| I/m 10, restart + condensed | 0 | 1.0000054 | 1.0001875 | 1.0025693 | 1.0403282 |
| I/m 10, restart + condensed | 0.5 | 1.0000307 | 1.0001062 | 1.0001979 | 1.0004822 |
| I/m 10, restart + condensed | 2 | 1.0000301 | 1.0000955 | 1.0001360 | 1.0001717 |
| I/m 150, restart + condensed | 0 | 1.0000000 | 1.0000026 | 1.0001075 | 1.0016790 |
| I/m 150, restart + condensed | 0.5 | 1.0000026 | 1.0000221 | 1.0000923 | 1.0001809 |
| I/m 150, restart + condensed | 2 | 1.0000026 | 1.0000218 | 1.0000849 | 1.0001324 |
| I/m 10, restart only (lagged) | 2 | 1.00036 | 16.21 | non-finite | non-finite |

- Spinning restart+condensed cases conserve angular momentum to 4.9e-15–1.8e-14.
- Compact ratio 1 at spin 2 for **60 s**: 1.0000955, dL 2.84e-14.
- The committed default diverges in the same compact case (5.1e16 at 20 s, Note 362).
- Prototype cost: 0.25–0.27 ms/step vs about 0.03 ms lagged, because the prototype finds K with seven dry runs per beam. Production must not do that (see below).

**Oblique spin, about (0.3, 1, 1)/‖·‖ at 2 rad/s (remaining limit):**

| host | ratio | Slice 88 E/E0 | restart + condensed E/E0 |
|---|---|---|---|
| I/m 150 | 1 | 1.00126 | 1.00004 |
| I/m 150 | 10 | 4.55e10 | 1.00500 |
| I/m 10 | 1 | 4.12e12 | 1.01434 |
| I/m 10 | 10 | 7.42e10 | **non-finite** |

- Using the midpoint of ω instead of its endpoint in the frame made no material difference (compact ratio 1: 1.01607; ratio 10 still non-finite).
- Under oblique spin, angular-momentum drift grows with mass ratio in **both** the Slice 88 and the new scheme: 9.7e-6 at ratio 0.01 up to about 1e-2 at ratio 1. The likely cause is an ω-direction-dependent term (gyroscopic or torsion coupling) or the test's momentum measure. It is not caused by this fix. Opened as OQ-S89-6.

## Frozen Slice 89 build spec
1. **flex_body.advanceFlex: consistent start acceleration (restart).**
   - Every step, after `assembleOperators(f)`, recompute `state.qdd` from `categoryForces(f, q)` plus the current frame and point groups, the same way as the first-step path.
   - Keep the prestress/work ledger definitions, and re-verify the ledger residual gate.
   - Applies to all host kinds. The build must re-run the Kane spin-up (1% of peak), static sag and hanging-frequency gates. If the kinematic-host spin-up drifts beyond its gate, restrict restart to dynamic hosts and record why.
2. **world_flex: condensed reaction for dynamic hosts.**
   - At `beginFlexSubstep`, for each dynamic host, sum over its beams the predicted reaction impulse J0 (zero extra host Δv) and the 6×6 sensitivity K. Solve (I − M⁻¹K)Δv = M⁻¹J0 with 6×6 elimination, or with `solveAddedMass6x6Cholesky` when K is symmetrised. Apply Δv before `integrateBodyForces`.
   - After the modal step, carry only the residual (actual − predicted) impulse to the next substep, and book reaction work and impulse from the delivered totals.
   - **Production K:** the modal Newmark step is linear in the frame accelerations (a0, α) for fixed ω. Obtain K's columns from six extra right-hand sides through the already-factored Newmark matrix (n ≤ 24, so about 6n² extra flops), plus the momentum-balance map. ω-sensitivity is omitted first.
   - Unit test: analytic K matches the finite-difference K (ε = 1e-3, f64) to 1e-6 relative on the linear columns. Also report the energy difference between analytic-K and FD-K runs on the sweep; the build must match the FD numbers above to within 1e-4 in E/E0.
   - Deterministic: fixed host order, serial solve per host, results independent of worker count.
3. **Kinematic and static hosts:** no condensation (the host is prescribed). Their hashes are expected to change because of restart; document the before and after numbers.
4. **Diagnostics:**
   - New `flexCouplingNumber(w, host): T` returns κ = ρ(M⁻¹A_d) via `cyclicJacobi` (universal-sym-eigen-nim), computed from b_i and d_i (Note 361).
   - `flexCouplingWarning` flags κ > 0.5 **only** for cases still outside the verified regime: hosts with an oblique spin component along the beam axis, and jointed or contact-constrained hosts (OQ-S89-2). Document this in the API.
5. **Snapshots:** FLXB stays v1 if the persistent state is unchanged. Restart derives qdd and the residual impulse is the existing pending field, so stored fields keep their meaning; assert restore hashes.

## Gates (f64 values measured above; f32 to be measured in the build, allowed up to 2× the f64 excess over 1)
- G1 axis-aligned sweep, 20 s, spin 0/0.5/2 rad/s about z, I/m 10 and 150, ratios 0.01–100:
  - max E/E0 ≤ 1.005 for ratio ≤ 10;
  - ≤ 1.06 for ratio 100;
  - spinning-case drift dL ≤ 1e-12 (f64).
- G2 compact ratio 1, spin 2 rad/s, 60 s: max E/E0 ≤ 1.001.
- G3 oblique spin, ratio ≤ 1: max E/E0 ≤ 1.03. Oblique compact ratio 10 is recorded as a known limit, with κ warning firing (OQ-S89-4).
- G4 Slice 88 gates unchanged: FE modes, Kane spin-up, static sag, free-host momentum (angular-momentum drift ≤ 1e-12 f64), stiff-mode sweep, buckling flag, determinism (serial, 4 and 8 workers, restore), 0 allocs after `reserveScratch`.
- G5 cost: flex-scene step time ≤ 1.3× Slice 88 with the analytic K (the dry-run prototype is 8×). Measure on the wind-turbine scene and on a sweep pair.
- G6 end-to-end: everything runs through `PhysicsWorld.step()`; adversarial sweep as in G1–G3; full suite via `publish.sh run-locked -- nimble test`.

## Proof-of-viability scene: 120 s flexible-array satellite slew
`examples/satellite_array_slew.nim`:
- Bus: 1.2 m cube, 300 kg, I/m ≈ 0.24 m². Two 8 m aluminium-like solar-array beams on opposite faces. Total array mass and inertia are chosen so that κ ≥ 0.8, a regime the committed default cannot run (compact-host divergence).
- Zero gravity. A PD attitude controller applies torque about z through `applyTorque`: 90° slew, with a torque limit and a rate limit, then a 60 s hold. 7,200 steps at 60 Hz with 4 substeps, in f32 and f64: serial, 4 workers, 8 workers, and restore at 60 s.
- Measure and gate:
  - no non-finite values, and no growth flag;
  - angular momentum equals the integrated controller torque (residual ≤ 1e-9 relative, f64);
  - energy change equals controller work plus modal damping (ledger residual);
  - array tip deflection during the slew, against a quasi-static estimate from bus angular acceleration times the array's first-moment participation (within 10%);
  - pointing settle time and residual vibration after the slew;
  - identical hashes across reruns, worker counts and restore;
  - 0 allocations.
- Run a lagged-default control on the same scene (expected to diverge) to show the fix matters.
- Regression: rerun the 180 s wind turbine (Note 360) and record the change in 1P tip amplitude and residual.

## Cartograph
- Reuse: `solveAddedMass6x6Cholesky` (universal-marine-hydro3d-nim, already imported via fields/marine.nim) if K is symmetrised; otherwise a 6×6 partial-pivot elimination, checked against existing widgets first. `cyclicJacobi` (universal-sym-eigen-nim) for κ.
- Extraction candidate after validation: a `universal-condensed-coupling6-nim` widget (predict + sensitivity + condensed solve + residual carry for a rigid host with attached linear subsystems). Tests would include the one-mode model (restart+condensed E/E0 = 1 to 1e-7 for κ ≤ 0.97) and the FD-vs-analytic K check.

## Open questions
- OQ-S89-1 closed (Note 362). OQ-S89-3 resolved: rebuild K each substep from the factored matrix; no rotation caching.
- OQ-S89-4 [P1, narrowed]: oblique spin with an axial component on a compact host at ratio 10 still diverges. Candidate causes: the ω-dependence of K is omitted, or the torsion/axial prestress coupling. Follow-up after Slice 89.
- OQ-S89-6 (new): angular-momentum drift under oblique spin grows with mass ratio in Slice 88 and in the new scheme alike (9.7e-6 at 0.01 to about 1e-2 at ratio 1). Could be the momentum measure or a gyroscopic/torsion term. Investigate in the build, or as the next hardening slice.
- OQ-S89-2 still open: jointed hosts (the constraint solver sees rigid M). The turbine hub is jointed; the regression rerun is the first evidence.
