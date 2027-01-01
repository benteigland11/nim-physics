# 352 — Slice 87 build, full-suite findings (Cycle 347, Slot 3, Odd Hardening Track) — NOT LANDED YET

Date: 2027-01-01, 11:43 ET wake. Continues the Slice 87 build (spec Note 350, amendment Note 351). Slice 87 remains a local WIP; `cycle` stays at 347 until it lands.

## State at the start of this wake
- WIP checkpoints 1–6b were committed; step 7 (190 s viability scene, determinism test, benchmark scenes, README) was uncommitted from the interrupted previous wake and was committed as `WIP Slice 87 (7)`.
- Publisher: `stage: pushed` (remote main 1f49118); nothing to recover.

## Proof-of-viability scene (examples/crawler_precision_positioning.nim), already run by the previous wake
Results read from build/slice87_viability/*.json (written 11:38–11:39 ET). 190 s at 240 Hz = 45,600 steps.
- Continuous mode passes every gate in both precisions, for serial, 4 workers, 8 workers, restored-at-80 s, serial rerun and allocation-instrumented runs. Final hashes: f64 8654977550669678637, f32 2722306655533721611, identical across all six runs of each precision. Allocations after t = 1 s: 0.
- Crawler A (30 t), f64: window yaw 0.054394 / −0.054394 / 0.027234 rad/s, CV ≤ 3.6e-14, closure ≤ 6.1e-9; relative error vs bristle reference: yaw 0.12 % / 0.12 % / 0.02 %, lateral moment 0.40 % / 0.40 % / 0.17 %; vs Wong–Chiang 0.56 % / 0.56 % / 0.44 %. Heading at 98 s 0.00276 rad (0.16°).
- Crawler B (11 t, moving platform), f64: yaw 0.069216 / −0.069216 / 0.034589 rad/s; lateral-moment error vs Wong–Chiang 0.88 % / 0.88 % / 1.02 %.
- Box penetration max: ground 1.14 mm, chassis 0.80 mm (f64) / 0.55 mm (f32). Box displacement ≈ 1.39–1.40 m. Min support clearance 3.86 m. Hold speed ≤ 1.2e-7 m/s, hold yaw ≤ 5.1e-8 rad/s.
- Max ledger gate ratio: f64 4.1e-5, f32 4.2e-3.
- Serial median step: f64 0.0534 ms vs legacy 0.0493 ms (ratio 1.085); f32 0.0412 ms vs 0.0373 ms (1.107). Gate ≤ 1.25.
- Legacy runs fail the yaw CV gates as expected (CV 0.064–0.091): negative control.

## Full suite via publish.sh run-locked -- nimble test (this wake)
Two failures found by file ~80 of 153 (the run continued in the background; log: /workspace/nim-physics-cycle347/fulltest.log):

### F1 — test_slice87_scene (compressed 12 s smoke), both precisions: test bug, fixed, not yet re-verified
The smoke schedule saves at 8 s, after the boxes are created at 7 s, but the restored run never mapped the box handles, so `destroyBody` failed and penetration was measured on invalid handles (0.300 m ground / 0.030 m chassis). Serial and 4-worker smoke runs were fine. Fix (this wake): `SceneRun` records box handles, start positions and creep directions at creation; the restored run receives the saving run as `source` and adopts them when the snapshot is taken between creation and removal. The full 190 s scene is unaffected (it restores at 80 s, before boxes exist). **Re-run tests/test_slice87_scene.nim next wake.**

### F2 — test_slice85_turning S85-2 "engine within 3e-3 of the bristle reference": real accuracy regression of the new default
The spec (Note 350 §7) requires preserving the S85-2 gates. Worst dBr is 5.204e-3 (f64) / 5.210e-3 (f32) at mu 0.5, K 0.005, belt ±1.2. Probe this wake (/workspace/nim-physics-cycle347/probe_s852.nim, f64, mu 0.8, engine ratio minus bristle reference ratio):

| K | belt m/s | legacy | continuous, 1 substep | 2 substeps | 4 substeps |
|---|---:|---:|---:|---:|---:|
| 0.005 | 0.3 | −2.411e-3 | −3.316e-3 | −3.125e-3 | −3.031e-3 |
| 0.005 | 1.2 | −2.235e-3 | −4.810e-3 | −3.966e-3 | −3.579e-3 |
| 0.025 | 0.3 | −1.740e-3 | −2.261e-3 | −2.065e-3 | −1.967e-3 |
| 0.025 | 1.2 | −1.201e-3 | −3.472e-3 | −2.662e-3 | −2.266e-3 |

Reading: continuous mode always under-predicts turning resistance more than legacy. Part of the bias scales with belt speed × step and shrinks roughly by half per substep doubling (time-discretization, first order); a remaining part persists at 4 substeps and is larger at K = 0.005, where the fixed cell length (≈ L/20 = 0.13 m) is far longer than the shear length K (spatial resolution near the track entry). Legacy's Lagrangian shoes have an entry correction that continuous cells lack.

Hunches for the next wake to verify, not established: (a) the shear state used for the force lags the transport by one step (explicit ordering), giving an O(v·h/K) deficit; (b) the entry cell needs a sub-cell entry correction analogous to the legacy shoe-ring entry correction; (c) MUSCL limiter clipping at the entry face. Do not loosen the 3e-3 gate; fix the implementation, or write a new note with measurements if the spec must change.

## Cartograph
Widget universal-track-terramechanics-nim 1.1.0: installed cg/ copy and .cartograph/library copy report version 1.1.0 and identical src/. No new widget this wake; no production deployment, release or merge touched.

## Next wake (still Slot 3, cycle 347)
1. Read the rest of fulltest.log for any further failures.
2. Fix F2 in world_tracked.nim (or the 1.1.0 widget kernels via a Cartograph 1.1.x check-in), keep S87 gates and the viability scene green.
3. Re-run test_slice85_turning, test_slice87_scene, test_slice87_* and the 190 s scene, then the full suite, verify_pkg and nimble install; then land Slice 87.
