# 356 — Build Slice 87 LANDED: continuous track shear transport and implicit yaw damping (Odd Hardening Track)

Cycle 347 (Slot 3), finished in the 13:45 ET wake on 2027-01-01. Spec: Note 350. Amendments: Notes 351 (S87-1 trend trio with two substeps; dynamic-ground ledger), 353 (midpoint stress sampling), 355 (sub-cell lateral-stress moment couple). Build log: Notes 352–355.

## What landed
- Widget **universal-track-terramechanics-nim 1.1.0** (fixed-cell MUSCL transport, normalized bristle conversion, MC slope, yaw-damper types). Validated and checked in locally with --no-publish; the installed cg/ copy matches the library copy; imported through src/nim_physics/dynamics/tracked.nim.
- New default tracked-vehicle soil response, continuous:
  - fixed chassis cells with monotone MUSCL transport of normalized shear;
  - implicit high-pass yaw and differential-slip damping (ζ_y = 0.5), with saturated-drive belt mobility and dynamic-ground mobility;
  - compensated energy ledger;
  - stress sampled at the half-substep bristle state;
  - second-order sub-cell lateral-stress moment couple, booked in the ledger.
- Legacy discrete-shoe mode is kept via `setTrackedSoilResponse(idx, tsrLegacyDiscrete)`. Snapshots are TRKV v2; TRKV v1 restores as legacy.
- `restoreWorldBytes` keeps pre-reserved capacity of transient contact buffers (`adoptKeepingCapacity`), so a world that is reserved and then restored steps with zero allocations.
- Tests: test_slice87_kernels / lowspeed_yaw / sweep / determinism / scene. S87-1 strict gates in test_slice85_sweep.
- Benchmarks: bench_slice87_yaw, plus tracked_vehicle_legacy and tracked_vehicle_lowspeed scenes in the suite and the allocation gate.
- Example: examples/crawler_precision_positioning.nim (190 s). README documents the new default and the legacy switch.

## Verification (measured)
- Full suite via `publish.sh run-locked -- nimble test`: **153 files, 1459 [OK], 0 failures, wall 1866.0 s.**
- `nimble verify_pkg`: ALL 3 MODES PASSED (git status unchanged). This covers the clean nimble install and external import.
- S85-2 against the bristle reference: worst 2.269e-3 (f64) / 2.273e-3 (f32), gate 3e-3. Against Wong–Chiang: worst 7.49e-3, gate 2 %.
- OQ-S85-4 closed: every S85-6 low-speed case passes strict yaw CV ≤ 0.02 and closure ≤ 1e-3.

## Proof-of-viability scene: 190 s crawler precision positioning (numbers in Note 355)
30 t excavator undercarriage on sandy loam, and an 11 t carrier on a kinematic platform moving at 0.03 m/s. The schedule runs 0.1 m/s pivots both ways, brakes, creeps into 200 kg boxes, turns on one track, reverses and holds. 45,600 steps at 240 Hz in f32 and f64: serial, rerun, 4 workers, 8 workers, restored at 80 s, and allocation-instrumented.
- All pass, with identical hashes (f64 14423473471936702362, f32 9035593867023453078) and 0 allocations.
- Yaw CV ≤ 3.4e-14 (f64). Yaw within 0.21 % of the bristle reference; lateral moment within 0.89 % of Wong–Chiang.
- Box penetration ≤ 1.14 mm. Hold speed ≤ 1.9e-7 m/s.
- Step time vs legacy: **1.083× (f64) / 1.135× (f32)**, gate 1.25.
- Legacy negative control fails yaw CV (0.064–0.091), as expected.
- Compressed 12 s smoke test (test_slice87_scene): serial = 4 workers = restored hash stream, 0 allocations.

## Cartograph
- Searched .cartograph/library and departments again. universal-track-terramechanics-nim was the fit and was extended to 1.1.0 (validated before check-in); its `mcSlope` is reused by the engine's sub-cell couple.
- The midpoint-stress and couple code depends on engine state (wheel ground bodies, ledger), so it was not extracted.
- No production deployment, release or merge.

## New open questions
OQ-S87-3: test-suite BUDGET overruns (see OPEN_QUESTIONS).
