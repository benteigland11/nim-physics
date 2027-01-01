# 338 — Build Slice 84 LANDED (Cycle 335, Slot 3, Even Creative Track): skid-steer tracked vehicles

Date: 2026-12-31 (America/New_York). Base: main at 8d1751f (Note 337 spec freeze). Nothing pushed; no publish started (publisher status at wake start: stage pushed, remote main 756745c, last_nightly_push 2026-12-31 01:47 EST < 26 h old).

This wake finished and verified work begun by an earlier, interrupted Slot 3 wake (uncommitted tree: widget installed in cg/, tracked.nim, world_tracked.nim, snapshot_tracked.nim, test_slice84_tracked.nim, bench scene + manifest row). The viability example was missing and was written this wake. All gates below were rerun in this wake.

## 1. What was built
- **Widget `universal-track-terramechanics-nim` 1.0.0** (new; Cartograph validated 2027-01-01T01:45Z by the interrupted wake and present in `.cartograph/library/universal/`; `cg/` copy identical to library `src/`, imported from `src/nim_physics/dynamics/tracked.nim`, no copy in src/). Shoe ring with exact sub-step entry correction, 2D Janosi–Hanamoto stress and shear energy, trapezoidal pressure, Bekker track sinkage/compaction, high-pass guard. 9 widget tests.
- **Engine:** `dynamics/tracked.nim` (types, report, ledger, shared `suspensionSpringDamper` now also used by wheeled vehicles), `dynamics/world_tracked.nim` (included; `addTrackedVehicle`, `makeCrawler`, `setTrackedControls`, `setTrackedFirmGround`, `trackedState`, `trackedQuasiStatic`, `stepTrackedSubstep` after the wheeled pass, ledger closure after the solver), `dynamics/snapshot_tracked.nim` (TRKV chunk, hash in world hash). PhysicsWorld gains `trackedSystem`.
- **Tests:** `tests/test_slice84_tracked.nim` (S84-1..S84-8 + dynamic ground/sleep, f64 and f32, 18 tests) and `tests/test_slice84_dozer_scene.nim` (first 25 s of the viability scene, f64/f32, serial vs 4 workers, 2 tests).
- **Bench:** `tracked_vehicle` scene in `benchmarks/bench_suite.nim` (4 × 11 t crawlers, skid-steer), row in `alloc_manifest.tsv` (steady, ci 1, both), selector in `bench_alloc_gate.nim`.
- **Example:** `examples/dozer_worksite.nim` (S84-10 viability scene).

## 2. Gate results (measured this wake, standalone -d:release unless noted)
| Gate | f64 | f32 |
|---|---|---|
| S84-1 traction vs closed form (42 cases + Bekker round trip) | pass (≤ 5e-4) | pass |
| S84-2 drawbar (20 s, last 5 s) | pass (≤ 3 %) | pass |
| S84-3 sinkage / towed resistance | pass | pass |
| S84-4a braked spin vs Coulomb integral | rel 3.3e-4 (f32 shown) | 3.30e-4 |
| S84-4b free pivot | yaw 0.41432 rad/s, std/mean 4.32e-3, net Fy 3.3e-18 W, torque vs quasi-static 4.9e-4 | 4.32e-3, 1.7e-9 W, 5.0e-4 |
| S84-5 braked on 15°/25° sandy loam, 60 s | creep (f32) 0.0078 / 0.069 mm | ≤ 1 mm |
| S84-6 ledger, 60 s mixed run | rel 2.0e-15; planted leak 3.73e-3 | rel 1.06e-6; planted leak 3.73e-3 |
| S84-7 sweep, 144 cases | 0 failures, max pitch 4.71°, max ledger rel 8.8e-15, max coast flips 1 | 0 failures, 4.77°, 6.1e-6, 1 |
| S84-8 serial = 1/4/8 workers over 20 s; TRKV restore | bit-identical | bit-identical |
| dynamic ground + sleep/wake | pass | pass |

**Tolerance change (stricter, recorded honestly):** Note 337 froze the float32 ledger tolerance at 5e-3, but the planted 1 % unbooked shoe force only reaches 3.73e-3 relative residual, so at 5e-3 the planted-leak check could not fail (the interrupted wake's tree failed exactly this check). Measured float32 closure is ≤ 6.1e-6 across S84-5/6/7, so float32 now uses 1e-3 like float64. Nothing was loosened.

## 3. Proof of viability — 90 s 20 t dozer work site (S84-10)
`examples/dozer_worksite.nim`: 20 t crawler (patch 2.7 m, gauge 2.0 m, width 0.56 m, 6 road wheels/side), sandy-loam heightfield (141 × 41, 1 m cells) with a 20° ramp (26.5 m, 9.64 m rise) and plateau, 24 boxes (0.5 m, 150 kg). **21,600 steps at 240 Hz = 90 simulated s**, real `step()` and `stepParallel()` (4 workers), f64 and f32. Script adjusted from Note 337 so the brake phase is actually on the slope: accelerate 0–10 s, pivot 180° 10–20 s (yaw-unwrap stop), climb 20–40 s, push boxes 40–48 s, reverse onto the slope 48–60 s, braked 60–70 s (creep measured 62–70 s), reverse down 70–90 s. Wall ≈ 3.6 s per run.

| Phase (f64) | speed m/s | mean |slip| | sinkage mm | yaw rad/s | mean pitch ° | max pitch ° |
|---|---|---|---|---|---|---|
| accelerate | 1.874 | 0.0118 | 11.62 | 0.0000 | 0.07 | 0.16 |
| pivot | 0.063 | 0.6466 | 11.67 | 0.3142 | −0.07 | 1.51 |
| climb | 2.440 | 0.0205 | 15.62 | 0.0000 | 11.01 | 21.57 |
| push boxes | 2.516 | 0.0056 | 13.16 | 0.0001 | 2.93 | 20.98 |
| reverse to slope | 2.456 | 0.0750 | 14.95 | 0.0000 | 7.25 | 21.31 |
| braked on slope | 0.152 | (belt locked) | 19.17 | −0.0021 | 21.05 | 21.57 |
| reverse down | 2.001 | 0.0161 | 14.34 | 0.0010 | 8.15 | 21.15 |

- Steady climb (2,134 samples fully on the ramp, pitch within 1° of 20°): measured 2.4539 m/s vs quasi-static prediction 2.4416 m/s (solve Σ F_JH(N_i, s) − Σ R_c = m g sin θ, v = v_belt(1 − s)) → **rel 5.0e-3** (gate 10 %); f32 5.0e-3.
- Braked on the slope at x = −12.64 m (ground 5.33 m): creep **0.48 mm over 8 s = 0.061 mm/s** (gate 1 mm/s); f32 0.43 mm.
- Penetration below the analytic terrain: boxes max **0.144 cm** (f32 0.140), hull corners 0.000 cm (gate 2 cm). 16/24 boxes pushed off their spots.
- Ledger (f64): motor 1,359,149 J, brake −10,353 J, gravity 4,229 J, slip 833,107 J, exit 28,560 J, compaction 125,312 J, **residual rel 2.4e-15**; f32 rel 1.9e-5 (gate 1e-3).
- Nonfinite 0; **0 allocations inside step()** over steps 240–21,600 (nimAllocStats; the example's own audit strings allocate outside step and are reported separately); serial = 4-worker hash: f64 d2d398446d8739a3, f32 fc640acc81dcf066. **PASS** both precisions.
- Finding while writing the scene (my bug, not the engine): the first two drafts spawned the crawler below the ramp surface; a body starting under a one-sided heightfield falls through, as expected. Recorded because it cost two iterations; the heightfield and tracked contact were fine once the spawn was on the surface.
- Regression: `tests/test_slice84_dozer_scene.nim` runs the first 25 s (accelerate, pivot, climb start) in both precisions, serial vs 4 workers, in the default suite.

## 4. Full suite, bench, packaging
- **Full suite** (`publish.sh run-locked -- nimble test`, this wake, 22:4x–23:0x EST): **141 files, 1,300 OK, 0 failures**, wall 668.7 s (budget warn: 68.7 s over the 600 s target; see OQ-S84-10). A first `--resume` pass (139 files reused from the interrupted wake) failed 2 inventory gates, both stale counts rather than physics: `test_slice39_packaging_and_dedup` expected 63 cg/ widgets / 61 active src/ (now 64 / 62 with the new track widget, which was added to ExpectedActiveSrc), and `test_slice83_allocs` S83-12 expected manifest 83 rows, `expanded=124 selectors=36` (ci) and `169/44` (all) — the tracked_vehicle row makes these 84, 126/37 and 171/45. Counts updated to the real inventory; no check removed or loosened. The full rerun after the edit ran all 141 files cold.
- **Allocation audit** (`nimble bench_allocs --scene=tracked_vehicle`): f32 and f64 steady class, 60 warm-up + 20 frames, **0 allocs / 0 deallocs**, status ok, exit 0; hashes f32 D888286734138996, f64 340A301ADA11B46F.
- **Packaging** (`nimble verify_pkg`): all 3 modes (local, git-URL, develop) passed, consumer step() OK, git status unchanged.

## 5. Cartograph
Searched `.cartograph/library/universal` again this wake: the only track widget is our own `universal-track-terramechanics-nim` 1.0.0 (checked in by the interrupted wake). Reused: tire widget soils (`SoilParams`, `sandyLoamSoil` etc. and `bekkerSmallSinkage` for the S84-1 round trip) and `universal-bench-stats-nim` (allocation text parsing in the example). Not reused (honest): `universal-drivetrain-nim` (OQ-S84-7, deferred).

## 6. New / updated open questions
- **OQ-S84-9 [P2]:** free-pivot resisting moment is 0.0054 × μWL/4 in S84-4b (firm μ 0.8, 11 t) — far below the 0.54–0.60 × μWL/4 from the Note 336 prototype. S84-4b only checks self-consistency (torque vs the model's own quasi-static integral, 4.9e-4), so the absolute pivot moment is unvalidated. Check the ratio's definition in the test and compare against Wong–Chiang / the Note 336 prototype in a research wake.
- **OQ-S84-10 [P3]:** test_slice84_tracked takes ≈ 144 s in the runner (over the 120 s per-file budget warning); shard it or trim the sweep's runner cost.
