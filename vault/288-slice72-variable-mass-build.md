# Note 288 — Build Slice 72: variable-mass compound bodies (Cycle 287, Slot 3, Even Creative Track)

Spec: Note 287 (frozen). Research: Notes 285–286.

## What was built
- `src/nim_physics/dynamics/variable_mass.nim`: `VariableMassSystem[T]`, tank/engine descriptors, `VmError`, slosh constants. Imports the two new Cartograph widgets plus `universal-inertia3d-nim` (no duplicate copies in `src/`).
- `src/nim_physics/dynamics/world_variable_mass.nim` (included by `world.nim`): `addVariableMass`, `removeVariableMass`, `setEngineThrottle`, `setEngineHover`, `setEngineGimbal`, `setSloshAngle`, getters (`vehicleMass`, `propellantMass`, `comShiftBody`, `exhaustLedger`, `vehicleMomentum`, `sloshInfo`, `engineState`). The per-substep step runs in `stepPreSolveFieldsSubstep` after marine, in the frozen order gimbal → burn → composite mass → CoM re-reference → slosh bob.
- `snapshot.nim`: VMAS chunk, subsystem bit 13, staged decode with handle, compound and geometry checks. Worlds without the component write no VMAS bytes.
- `worldStateHash` covers the system when active.
- `examples/rocket_hop.nim`: lift-off, per-engine feed-forward hover, a TVC doublet, a powered descent, cutoff and an upright touchdown on the legs (final |v| = 1.75e-3 m/s).
- Tests: `tests/test_slice72_variable_mass.nim` (f64), `tests/test_slice72_variable_mass32.nim` (f32), `tests/test_slice72_variable_mass_world.nim` (both precisions), shared gates in `tests/slice72_variable_mass_gates.nim`.

## Bugs found and fixed during this build
1. **Pre-existing snapshot bug (all compounds with ≥ 5 children):** `decodeComp` read an internal BVH node's `leftOrFirst` as the left child, but `collision/compound.nim` stores the *right* child there (left = index + 1). Every compound whose BVH had an internal node failed `restoreWorldBytes` with `seInconsistentState`. Reproduced on the Slice 71 HEAD (0/1/2 extra children restored; 4 legs failed) and fixed: internal nodes now require `k + 1 < n` and `k + 1 < leftOrFirst < n` (forward references only, so traversal stays acyclic). Covered by the S72-9 snapshot test (4-leg lander).
2. **f32 Tsiolkovsky precision:** the `universal-orbital-nbody3d-nim` 1.0.1 `tsiolkovskySubstep` evaluates `ln(mOld / newMass)` in T. With dm/m ≈ 1e-6 the f32 ratio rounds to 1 + k·eps, so the f32 sweep was off by 9.73e-3. The world step now re-evaluates the log in float64 from the same masses (bit-identical for f64). The f32 worst case is now 1.05e-4, which is the summation floor of the f32 velocity (OQ-S72-10: fix upstream with `log1p`-style evaluation).
3. `setEngineThrottle` silently clamped out-of-range input; it now returns `vmBadParam` outside [0, 1], as the attach-error test expects.
4. Test helper fix: contact manifolds live in `cache.prev` after `endFrame` swaps the buffers; the lander test read `cache.curr` (always empty after a step).

## Measured results (`nimble test --only:slice72`, this wake)
| Gate | f64 | f32 |
|---|---|---|
| S72-1 Tsiolkovsky (24 cases + burnout) | worst Δv rel 3.48e-13, burnout exact | worst 1.05e-4; gate = max(1e-5, 0.5·N_sub·eps32), worst/floor recorded in the test |
| S72-2 ledger, 2,000 substeps | lin 7.4e-15 / ang 3.3e-15 (slosh on 1.0e-14 / 5.6e-15) | 3.7e-6 / 4.1e-6 (slosh 4.4e-6 / 2.9e-6) |
| S72-3 CoM migration | CoM 2.4e-16 m, vertex 8.5e-14 m | CoM 8.7e-8 m, vertex 2.87e-5 m at |p| = 340 m (ulp 3.05e-5 m) |
| S72-4 jet damping (le²/kp² = 4, 1, 0.25) | rel 1.22e-3 / 2.6e-13 / 1.9e-5, halving ratio 2.000 | 1.22e-3 / 1.1e-4 / 1.7e-5 |
| S72-5 hover | drift 1.2532e-2 m vs analytic log-term 1.2531e-2 m — **frozen 1e-3 gate UNMET** (OQ-S72-9) | 4.83e-2 m — UNMET |
| S72-6 TVC | angle 6.9e-18 rad, impulse rel 2.4e-14 | 1.7e-9 rad, 1.2e-5 |
| S72-7 slosh frequency, 8 cases | err 1.32e-4 – 1.51e-4 (gate 1e-2); table rel ≤ 3.9e-16 | same frequencies, table rel ≤ 1.9e-7 |
| S72-8 coupling | (a) reaction/(m1 g θ0) 0.985–0.997; (b) 4.4e-15 / 1.7e-15; (c) 1.8e-17; (d) γ 0.02411 vs 0.02410 | (b) 1.4e-6 / 7.5e-7; (c) 2.4e-9; (d) 0.02412 vs 0.02410 |
| S72-9 lander | 4 contacts held through 240 CoM-shift steps; lift 6.11 m; touchdown; max pen 3.51 mm; rest |v| 4.4e-6 m/s | pen 5.37 mm; rest 4.0e-6 m/s |
| S72-9 snapshot | mid-burn round trip: bytes equal, continued hash equal; no-component worlds carry no bit 13 / VMAS tag | same |
| S72-10 determinism | S == T1 == T4 == T8, 8 burning landers, 240 steps | same |
| S72-A adversarial | 32 cases, 0 failures, lin 3.3e-14 / ang 3.4e-14 | 32 cases, 0 failures, 2.7e-5 / 1.3e-5 |

**Gate changes, stated honestly:** two frozen f32 gates were below f32 resolution and now scale with it: S72-1 (velocity summation floor) and S72-3 (position ulp at |p| ≈ 340 m). S72-5 stays UNMET in both precisions: the frozen feed-forward throttle over-thrusts by exactly the analytic log term, and the test now checks the drift against that term to 1 %.

## Full suite
`nimble test` (parallel default, this wake, after all Slice 72 changes): **91 files, [OK] 1112, failures 0, exit 0, wall 539.2 s** (compile 1075.1 s / run 3203.6 s worker time, cold files 0/91). Budget warn: `test_slice71_test_throughput` took 209.9 s > 120 s with no baseline (already tracked as OQ-S71-6). The three Slice 72 files are new and not yet in the time baseline (ok = 9 / 9 / 4). Log: `/tmp/s72_full_suite.log`.

## Cartograph
- Searched `.cartograph/library/` for slosh, variable-mass, rocket and gimbal widgets: none existed before this slice.
- Reused: `universal-orbital-nbody3d-nim` 1.0.1 (`tsiolkovskySubstep`, mass bookkeeping; Δv log re-evaluated, see above), `universal-inertia3d-nim` (composite mass properties), `universal-binary-codec-nim` (VMAS), `universal-fp-state-hash-nim` (S72-10).
- Extracted, validated (`cartograph validate`: valid) and checked in with `--no-publish`: `universal-slosh-emm-nim` 1.0.0 and `universal-variable-mass3d-nim` 1.0.0. Both are imported by `variable_mass.nim`. No production deployment, release or merge.

## Not done from the frozen plan (carried forward)
- `benchmarks/bench_suite.nim` scene `variable_mass_landers_8` and the `nimble verify_pkg` consumer for the component → OQ-S72-11.

## New open questions
- **OQ-S72-9:** hover feed-forward should use the exact burn (thrust = m₁Δv/h) so drift meets 1e-3 m.
- **OQ-S72-10:** upstream `tsiolkovskySubstep` f32 precision (evaluate `ln1p(dm / newMass)`); bump the widget and drop the float64 re-evaluation.
- **OQ-S72-11:** bench scene `variable_mass_landers_8` + `verify_pkg` consumer.
- **OQ-S72-12:** `setEngineHover` is per engine (each engine supplies m·a). Consider a vehicle-level hover that splits thrust across engines.
