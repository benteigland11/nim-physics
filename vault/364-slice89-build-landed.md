# 364 — Build Slice 89 landed (Cycle 355, Slot 3, Odd Hardening Track): consistent-start Newmark + condensed flex–host coupling

Date: 2027-01-01, build wake started 20:17 ET. It finished the uncommitted Slice 89 work left by the interrupted 19:12 ET wake (files written 19:29–19:32 ET), verified it, and committed it. Publisher status at wake start: stage `pushed`, remote main 1f49118, nothing to recover.

## What was built
- `flex/flex_body.nim`
  - `advanceFlex(..., restart = false)`: when restart is set, q̈ₙ is re-evaluated from `categoryForces` with the current frame at the start of every step (Note 363), and `prevForces` is reset so the work ledger starts from those forces.
  - `flexParticipation(b, mode)`: host-frame unit-mass modal participation [∫φ dm; ∫r×φ dm + torsion].
- `dynamics/world_flex.nim`
  - `beginFlexSubstep(w, h)` now calls `fxPredict`. For each awake, dynamic, unconstrained host it:
    - computes J0, the beams' reaction for the host's external Δv this substep, with one dry run per beam on a preallocated `FlexDry` state copy;
    - builds the analytic K = Σ c_m b_m b_mᵀ with c_m = (1 + 1/(1 + h²ω_m²/4))/2;
    - solves (I − M⁻¹K)Δv = M⁻¹J0 by 6×6 partial-pivot elimination and applies Δv before `integrateBodyForces`.
  - `fxAdvanceOne` carries only the residual (actual − predicted) impulse to the next substep. Reaction work and angular impulse are booked from the delivered prediction.
  - Hosts with joints or contacts keep the Slice 88 lagged coupling (OQ-S89-2). So do static and kinematic hosts.
  - `flexCouplingNumber(w, host)` returns κ = ρ(M⁻¹K) by 6×6 power iteration.
  - Verification-only switches through `setFlexVerificationCoupling(w, lagged, fdSensitivity)`: the Slice 88 lagged negative control, and a finite-difference K (ε = 1e-3).
  - `world.nim`: both the serial and team kernels pass h to `beginFlexSubstep`.
- **Deviation from spec item 1:** restart is applied only to condensed hosts, not to all host kinds. Kinematic and static hosts keep the Slice 88 step, and their Slice 88 gates pass unchanged. Restart without condensation is worse than the old scheme (Note 363 table), which is why constrained hosts cannot use it.
- Tests:
  - new `test_slice89_coupling` (G1–G3, analytic vs FD K, κ, lagged negative control, determinism/allocs) and `test_slice89_scene` (120 s satellite slew);
  - `test_slice88_adversarial` tightened: every mass ratio through 100, and the compact host through ratio 3, must now stay within 1%;
  - `test_slice69_test_budget` tracked-config inventory 115 → 117, following the established per-slice bump.
- Example: `examples/satellite_array_slew.nim`.

## Gates (measured this wake)
**G1, 20 s axis-aligned sweep** (ratios 0.01–100; spin 0/0.5/2 rad/s about z; I/m 10 and 150). The worst cases were I/m 10 at spin 0:
| ratio | f64 max E/E0 | f32 max E/E0 |
|---|---|---|
| 10 | 1.0011009 | — |
| 100 | 1.0035091 | — |
- All other cases were ≤ 1.0009 (f64).
- Spinning dL was 4.4e-15 to 1.9e-14 (f64), under the 1e-12 gate. In f32 it was 1.7e-6 to 5.0e-5.
- Matches the Note 363 prototype: for example, I/m 10, spin 2, ratio 100 gave 1.0001550 vs 1.0001717.

**G2, compact ratio 1, spin 2, 60 s:** f64 1.0000954 with dL 6.6e-15 (prototype 1.0000955). f32 1.0003691.

**G3, oblique spin:**
- Ratio ≤ 1: the worst case is I/m 10, ratio 1: 1.014342 (f64) / 1.014327 (f32). The κ warning fires there (9,600 warnings).
- Known limit, I/m 10 at ratio 10: max E/E0 11.77 (f64) and 4925 (f32). Values stay finite and the warning fires (OQ-S89-4).
- Oblique dL is 9.5e-5 to 1.1e-2, the same as before (OQ-S89-6).

**Analytic vs FD K:**
- f64: 1.00009544 vs 1.00009545 E/E0, within the 1e-4 requirement.
- f32: 1.00019291 vs 1.00009768, a difference of 9.5e-5. This is f32 round-off in the FD columns.

**κ:** compact ratio 1 gives 0.76672 (Note 361 probe 0.76569).

**Lagged negative control,** compact ratio 1: 10.78 E/E0.

**G4:**
- Slice 88 adversarial passes with the tighter bounds. The worst result was f32 mass ratio 30 at 1.000175; the compact host had no failure through ratio 3.
- The full suite covers FE modes, spin-up, sag and momentum.
- Determinism: identical hashes serial / 4 / 8 workers / restore (f64 15880072970943855370, f32 3692185473381961334). 0 allocations.

**G5, cost:**
- Wind turbine (jointed hub, so lagged coupling is kept): 0.0692 → 0.0815 ms/step serial f64 (1.18×). Within the 1.3× gate.
- Satellite scene: condensed 0.0667 ms/step vs lagged control 0.0280 ms (2.4×). The dry run that computes J0 doubles the beam work. **Gate missed on this scene.** The lagged baseline diverges there, so it is not a usable alternative, but the cost is recorded as OQ-S89-7.
- 8 workers were slower than serial on both small scenes (satellite f64 0.1049 vs 0.0667 ms).

**G6:** everything runs through `PhysicsWorld.step()`. Full suite via `publish.sh run-locked -- nimble test`:
- first run: 162 files, 1,526 OK, 1 failure (inventory count 115 → 117, expected for new configs);
- after the bump: **162 files, 1,527 OK, 0 failures, wall 816.4 s**.

## Proof-of-viability: 120 s flexible-array satellite slew
Setup: 7,200 steps at 60 Hz × 4 substeps; zero gravity; PD 90° slew plus 60 s hold through `applyTorque`. κ is 0.9555 (f64), inside the regime where Slice 88 diverges.

| quantity | f64 | f32 |
|---|---|---|
| finite / growth flag | yes / no | yes / no |
| angular momentum vs integrated torque (relative residual) | 1.73e-14 | 7.0e-6 |
| energy ledger residual | 1.25e-6 | 1.2e-5 |
| max tip deflection vs quasi-static estimate | 2.5603 vs 2.5584 mm (0.08%) | 2.5603 vs 2.5664 mm (0.23%) |
| settle time / final pointing error | 60.02 s / 2.1e-10 rad | 60.02 s / 7.3e-6 rad |
| residual tip vibration | 2.97e-5 mm | 1.95e-7 mm |
| hash (serial = 4 workers = 8 workers = restore) | 2860978746069980567 | 4505970552857094860 |
| allocations | 0 | 0 |

**Lagged Slice 88 control on the same scene:** the growth flag fires in both precisions.
- f64: energy residual 2.3e7, tip 1.1e10 mm.
- f32: non-finite at step 4,057.

**Regression, 180 s wind turbine:** 1P tip 5.109431e-2 m vs FE 4.972771e-2 m (2.7482%). Envelope slope, motor work (859.498 J), energy split and residual (2.649e-6) are identical to Note 360 at every printed digit. Hashes changed (f64 17008124270649649438 → 18263186287369328321; f32 1535574628889057898 → 991243264303945389) and are still identical across serial / 4 / 8 / restore. The cause of the hash change was not investigated; the likely suspect is the new per-substep ledger or prediction bookkeeping. First evidence for OQ-S89-2: the jointed hub keeps the lagged path and is unchanged.

## Cartograph
- Searched `.cartograph/library` (universal-* names and widget metadata) and `.cartograph/departments` (woodworking only) for coupling, 6×6 solve, condensation, added-mass and eigen widgets. Candidates:
  - universal-rigid-face-coupling-nim and universal-fluid-coupling3d-nim: different problems;
  - universal-sym-eigen-nim: already imported by the flex layer.
- **Not reused, contrary to spec:**
  - `solveAddedMass6x6Cholesky`: I − M⁻¹K is not symmetric, so an inline 6×6 partial-pivot elimination is used.
  - `cyclicJacobi` for κ: replaced by a 6×6 power iteration (eigenvalues real and non-negative by similarity to a PSD matrix). Switching κ to the widget on the symmetrised M^{-1/2}KM^{-1/2} is tracked in OQ-S89-8.
- **Extraction deferred:** `universal-condensed-coupling6-nim`. The J0 dry run is engine-specific until OQ-S89-7 makes J0 analytic. No widget was created or checked in this wake.
- No production deployment, release or merge.

## New open questions
- **OQ-S89-7 [P1, cost]:** get J0 from the factored Newmark matrix (linear in frame accelerations) instead of a dry run per beam. Target ≤ 1.3× lagged on the satellite scene.
- **OQ-S89-8:** compute κ with universal-sym-eigen-nim on the symmetrised matrix, and extract the condensed-coupling widget once J0 is analytic.
- **OQ-S89-9:** explain the turbine hash change with unchanged physics digits. Also, small flex scenes run slower at 8 workers than serial.
