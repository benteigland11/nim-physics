# Note 304 — Build Slice 76 (Cycle 303, Slot 3 — Even Creative Track): Pressure-Field (Hydroelastic) Compliant Contact — AS BUILT

Spec: Note 303 (frozen). Research: Notes 301–302 (Elandt et al. 2019 pressure-field contact; Masterjohn et al. / Drake hydroelastic contact; Catto 2011 soft constraints).

## What was built
- `src/nim_physics/collision/pressure_field.nim`: analytic linear pressure fields and contact-surface quadrature (sphere rho-rule N=16, exact face-cell partition for boxes). It imports the extracted widget `cg/universal_pressure_field_contact3d_nim` (no duplicate copy).
- `src/nim_physics/dynamics/hydroelastic.nim` and `world_hydroelastic.nim`: opt-in per-body `HydroMaterial`. Compliant patches are solved as physical Catto-2011 soft rows per quadrature point inside the TGS pass, with a saturation backstop row (OQ-S76-6 decision) and a fallback counter.
- `dynamics/snapshot_hydro.nim`: snapshot coverage for hydro state.
- `examples/hydroelastic_grasp.nim`, and the `hydroelastic_stack` benchmark in `benchmarks/bench_suite.nim` (10-box stack plus 50 compliant spheres).
- Tests: `tests/slice76_gates.nim` with kernel/runtime/world/sweep tests in f64 and f32, plus `test_slice76_arc`.

## Verification (full suite via `publish.sh run-locked -- nimble test`, 2026-12-30 10:13–10:27 EST)
- **120 files, 1208 OK, 0 failures**, wall 789.4 s (budget status "warn": the target is 600 s and the limit 660 s, carried over from earlier slices).
- The first full run of the build (09:25–10:10 EST) had 1 failure: `test_slice39_packaging_and_dedup` Gate 4. The widget coverage ledger still expected 59 cg/ widgets and 57 src imports, but the new widget made it 60 and 58. The ledger was updated the same way every earlier extraction did it (60 / 58, widget added to ExpectedActiveSrc). This change adds a widget to the ledger and does not loosen the gate.
- S76-1 kernels: sphere rho-rule max rel err 4.883e-4 (f64; bound 1e-3), face-down box 4.8e-16 (f64) and 2.7e-7 (f32), tilted box ≤ 5.7e-6, equal pair 1.5e-4, unequal pair vs oracle 5.9e-5 (f64).
- S76-2 rest depth: f64 sphere 39 cases worst 2.3e-4, box 42 cases worst 1.95e-3, 0 unmet. f32 box: 6 KNOWN UNMET at E = 1e7–1e8 Pa with m = 0.01 kg, where the depths of ~1e-9 to 1e-8 m are below float32 resolution near the surface (OQ-S76-10).
- S76-3: damped COR (d=20) 0.0965/0.0490/0.0247/0.0124 at 0.5/1/2/4 m/s. Undamped apex ratio 0.7316 (4 substeps) and 0.9253 (16 substeps) against the frozen band [0.95, 1.01]: KNOWN UNMET (OQ-S76-9; implicit-Euler soft rows dissipate). Regression bounds pin it at ≥ 0.70 / 0.90.
- S76-4 resting box drift ≤ 1.4e-15 rad/s (f64) and ≤ 2.0e-6 (f32). S76-5 Newton III 1.7e-15 and momentum drift 8.9e-16 (f64).
- S76-6 incline: 20° stick 9.4e-13 m; 35° slide rel 9.2e-14 (f64) and 2.2e-5 (f32).
- S76-7 determinism: serial == parallel1 == parallel4 digests in f64 and f32 (also under ARC).
- S76-8 adversarial: 54 cases (15 saturating), no NaN and no escape, in both precisions.
- S76-9: the full legacy suite stays green, so worlds without HydroMaterial are unchanged.

## Cartograph
- Searched: no pre-existing pressure-field widget (Notes 301/302). Reused the planned hertz-mindlin and curve-validation context per Note 302.
- Extracted: `universal-pressure-field-contact3d-nim` v1.0.0. `cartograph validate` reports "Widget is valid", and `checkin` reports it is already in the library with identical content. It is live-imported from `src/nim_physics/collision/pressure_field.nim`.

## New open questions
- **OQ-S76-9:** undamped hydroelastic bounce loses energy (apex 0.73 at 4 substeps). Options: a symplectic/energy-corrected soft row, or substep-adaptive stiffness.
- **OQ-S76-10:** f32 compliant box rest depth at very stiff / very light settings (d ≲ 2e-8 m) can't be resolved in float32. Options: depth relative to the body frame, or a minimum-depth clamp with a documented floor.
