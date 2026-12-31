# 334 — Build Slice 83 LANDED (Cycle 331, Slot 3, Odd Hardening Track): zero-allocation tires, fail-closed allocation gate, six-car convoy

Date: 2026-12-31 (America/New_York). Base: main at 650b0d0 (Note 333 spec freeze). Implements Note 333 exactly; no public vehicle API, arithmetic or snapshot-format change. Nothing pushed; no publish started.

This wake finished and verified work begun by an earlier, interrupted Slot 3 wake (uncommitted tree with 18 changed + 5 new files). That work was reviewed against Note 333 and kept; all landing gates below were rerun in this wake.

## 1. What was built
- **Tire widget `universal-vehicle-tire3d-nim` 1.1.0 → 1.1.1** (Cartograph check-in, `--bump patch --no-publish`): the capturing nested `overload` closure inside `stepRelaxationAndWheelSpin` is replaced by a private inline helper (`frictionEllipseOverload`). Results bit-identical; widget tests add f32/f64 clamp on/off regressions.
- **Bench-stats widget `universal-bench-stats-nim` 1.0.0 → 1.1.0** (additive, `--bump minor --no-publish`): instrumentation-aware numeric allocation audit (`AllocAudit`, per-step audit with equality fast path, strict diagnostic-text decoding). Existing `parseAllocStatsText`/`measureAllocDelta` unchanged.
- **Fail-closed allocation gate:** `benchmarks/alloc_manifest.tsv` (83 rows, 44 selectors) + `benchmarks/bench_alloc_gate.nim` (strict manifest/CLI parser and shared evaluator). `benchmarks/bench_suite.nim` captures exact counts, adds the `vehicle_aero` scene and instruments subsystem steps; `benchmarks/bench_harness.nim` strict-mode fields (legacy timing defaults preserved). `nimble bench_allocs` forwards arguments and returns exact exit codes (0 pass / 1 violation / 2 invalid).
- **CI:** new `allocation-audit` job in `.github/workflows/ci.yml` (Nim 2.4.4, `nimble bench_allocs --scene=ci --prec=both --threads=4`, 15 min timeout). Not exercised on GitHub yet (no push this wake).
- **Default suite:** `tests/test_slice83_allocs.nim` + `.nims` (ORC, nimAllocStats, threads, opt speed), exactly 20 checks: S83-1/2/3/4/5/6/7/10/15 × f32/f64 + S83-8 + S83-12. Subprocess probe `tests/slice83_alloc_probe.nim` (compiled instrumented and uninstrumented). Fixture `tests/fixtures/slice83_reference.tsv` (pre-change kernel bits ×336 per precision, 24 sweep hashes, T2 16 and T3 48 outcomes per precision, convoy streams and smoke hashes). Metadata: expected_ok +20, T69-0 tracked .nims 100 → 101, time_budget entry.
- **Viability scene:** `examples/vehicle_alloc_convoy.nim` (`runConvoy[T: SomeFloat]`, `convoyPasses`, CLI `--full/--smoke/--baseline-record/--timing`).
- README documents strict audit, CI subset, diagnostic mode and the realloc limitation.
- `tools/run_tests.nim`: attempted cache key for the manifest's compile-time input — see OQ-S83-11 (falls back to always rebuilding, which is safe).

## 2. Landing gates (all measured this wake)
| Gate | Result |
|---|---|
| Full suite `publish.sh run-locked -- nimble test` (S83-9) | **139 files, 1280 OK, 0 failures, wall 653.0 s** (≤ 660 s limit; 53 s over 600 s target, budget mode warn). Expected 1260 + 20 = 1280 ✔ |
| New test in suite | test_slice83_allocs 24.5 s, 20 OK (≤ 60 s). Standalone cold compile+run 92 s; run only 5.5 s |
| `nimble bench_allocs` full (S83-10) | exit 0, **169/169 records**, 3 m 22 s incl. compile |
| `nimble bench_allocs --scene=ci` | exit 0, **124/124 records**, 1 m 23 s incl. compile |
| Vehicle records | vehicle_world, vehicle_drivetrain, vehicle_aero: 0/0 allocs measured **and** 0/0 warmup, f32 and f64 |
| S83-14 wave-2 ratchet | snapshot_wave2_save_restore 6,800/6,800 over 20 iterations = **340 per iteration** (≤ 340), both precisions; all other checkpoint records 0/0 |
| `nimble bench` | exit 0 (`--validate-hashes`) |
| Original-count hashes (warmup 10, frames 20, uninstrumented) | vehicle_world f32 091580EFF91663D3, f64 E580C2EE320DB4A1; vehicle_drivetrain f32 EE3D784A602B9CB3, f64 965248E0D108DC93 — identical on final binary and on a baseline binary built with the 1.1.0 tire source |
| Hill climb (unchanged example) | PASS, f64 2DB0761F4D822114, f32 A7F9ACEDD2F080CC |
| `nimble verify_pkg` | exit 0, ALL 3 MODES PASSED (local, git-URL, develop) + external consumer step() |
| Cartograph `validate` (rerun this wake, serially) | both widgets "Widget is valid"; library = cg = src/cg (1.1.1 / 1.1.0) |

### B matrix against the actual compiled benchmark binary (`build/benchmarks/bench_suite_allocs`)
- B1: `--scene=vehicle_world` → 0 (2 records); `--scene=vehicle_drivetrain,vehicle_aero` → 0 (4); `--scene=ci` → 0 (124).
- B2 (unknown, empty, trailing comma, duplicate, `all,vehicle_world`) → 2 each, 0 records emitted.
- B3 (`--prec=bad`, unknown option, frames 0/−1/2x/overflow, warmup −1, warmup 10 for vehicles, threads 0/257, empty csv, duplicate option) → 2 each, 0 records emitted.
- B4–B11: covered by the default-suite probe (S83-12 OK).
- **B12:** isolated copy (/tmp) with the original 1.1.0 tire source and the new gate: **exit 1**; vehicle_world 640/640 over 20 frames (32 per step), vehicle_drivetrain 960/960 (48 per step) in both precisions — reproduces the OQ-S82-8 regression and proves the gate catches it.

## 3. Proof of viability — 90 s six-car convoy (S83-15)
Scene per Note 333 §8: 6 cars (4 automatic + aero, 2 legacy), 120 Hz × 2 substeps, **10,800 steps = 90 simulated s per run**, warmup 120 steps, 10,680 measured. Bumps, sandy-loam soil box, moving kinematic platform over a 3 m trench, 0.5 m crest, 8 % climb/hilltop/descent, stop–sleep–wake. Real `world.step()` / `stepParallel()` API.

**Full matrix: 16/16 runs PASS** (instrumented release, Nim 2.4.4):
| MM | Precision | Modes | Warmup alloc/dealloc | Measured alloc/dealloc | Violating steps | Controls | Nonfinite | Final / stream hash | Wall per run |
|---|---|---|---|---|---:|---|---:|---|---|
| ARC | f32 | serial, par-1, par-4, par-8, serial rerun | 0/0 | 0/0 | 0 | 0/0 | 0 | E4C71F7CCD828693 / A48A4E8F104AD75B | 0.82–0.85 s |
| ARC | f64 | serial, par-1, par-4, par-8, serial rerun | 0/0 | 0/0 | 0 | 0/0 | 0 | 920A731166A053C8 / 868FC27B4F39F626 | 1.72–1.74 s |
| ORC | f32 | serial, par-4, serial rerun | 0/0 | 0/0 | 0 | 0/0 | 0 | E4C71F7CCD828693 / A48A4E8F104AD75B | 0.82–0.84 s |
| ORC | f64 | serial, par-4, serial rerun | 0/0 | 0/0 | 0 | 0/0 | 0 | 920A731166A053C8 / 868FC27B4F39F626 | 1.74–1.75 s |

All 18 checkpoint hashes + stream hash bit-identical across the 8 runs of each precision and equal to the pre-change reference (and to Note 333's prototype). Checkpoints are printed by `/tmp`-built `vehicle_alloc_convoy --full`; reproducible with `nim c -d:release -d:nimAllocStats --mm:arc --threads:on --path:src examples/vehicle_alloc_convoy.nim && ./vehicle_alloc_convoy --full`. f64 checkpoints: E48006DAF6E27D71 … 63B203DFA76C5B38, 920A731166A053C8; f32: E9FAA63184074902 … 4E44E6659DCD3616, E4C71F7CCD828693.

Physics (ARC serial, f64; f32 intermediate positions differ by up to 0.8 m, final x within 0.02 m, angles within 0.15°):
- Platform x 460.000 → **464.500 m** (displacement 4.500 m).
- Energy (chassis KE + PE + rotational + suspension + wheel spin): initial 85,336.07 J, final at rest 90,698.71 J, max 5,665,242 J during the run, aero heat 386,977 J. The +5,362.6 J at rest equals the static suspension energy Σ m²g²/(8k) = 5,362.5 J for the six cars (initial springs uncompressed before the first step), so the rest-state ledger closes; no blow-up.
- Penetration: 0 chassis–ground contact samples, minimum chassis clearance 0.276 m (f32 0.271 m) — no tunnelling.
- Per car (x at 20/50/70/90 s; vmax; max pitch/roll; max lateral deviation; soil sinkage; upshifts; sleeps/wakes):
  - Car 0 (auto 1300 kg): 238.96 / 658.15 / 946.29 / 955.10 m; 17.54 m/s; 10.49° / 0.18°; 0.582 m; 0.040 m; 2 up/2 down; 4/3
  - Car 1 (auto 1500 kg): 239.04 / 658.26 / 946.30 / 955.11; 17.36; 10.41° / 0.20°; 0.581; 0.098; 2/2; 3/2
  - Car 2 (auto 1200 kg): 238.94 / 658.12 / 946.27 / 952.85; 17.63; 10.36° / 0.17°; 0.582; 0.099; 2/2; 4/3
  - Car 3 (auto 2600 kg): 239.06 / 658.50 / 945.98 / 955.11; 17.03; 10.33° / 0.24°; 0.584; 0.100; 2/2; 3/2
  - Car 4 (legacy 1400 kg): 239.18 / 658.25 / 946.02 / 954.76; 17.12; 10.17° / 0.17°; 0.568; 0.098; –; 3/2
  - Car 5 (legacy 1600 kg): 239.16 / 658.28 / 945.83 / 954.83; 17.02; 10.06° / 0.18°; 0.569; 0.100; –; 3/2
- Every car: final speed 0.0000 m/s, final x > 920 m; coverage steps soil 554–623, platform 850–968, airborne 94–99, crest unload 44–46, bumps 225–226, climb 1016–1032, zero-throttle descent 911–926; legacy cars asleep at 82 s and woke on the throttle pulse (slept_before_wake, woke_at_input true for all six).
- Timing (informational, uninstrumented ARC serial, 3 alternating baseline/final runs): f32 median step 0.0586–0.0587 ms baseline vs 0.0576–0.0580 ms final, p99 ≈ 0.55 ms both; f64 median 0.0651–0.0653 vs 0.0640–0.0648 ms, p99 ≈ 2.0 ms both. Baseline and final produce identical final hashes.

## 4. Adversarial sweep (Note 333 §7, inside test_slice83_allocs)
K: 336 kernel calls per precision, 0 allocs, outputs + mutated state bit-identical to pre-change fixture. A: 24 world cases A00–A23 (1–8 wheels, low/high friction, sand, Torsen/LSD, aero), 48 serial runs; A00/A10/A15/A23 also 1/4/8 workers + rerun; hashes equal fixture. T1 transitions, T2 16 speed-threshold runs and T3 48 invalid-control runs (NaN/±Inf × 4 fields × npStrict/npSkipReported × legacy/auto) per precision: outcomes and hashes match fixture; post-restore measured steps 0 allocations. S83-6 reports save/restore allocations separately (same-world restore 20/0; fresh load 295/25; save 4/0 f32, 1/0 f64) — outside the zero gate by spec.

## 5. Cartograph
- Linked (.cartograph/departments + library present; departments contains only woodworking). Searched library: 66 canonical widgets; only `universal-bench-stats-nim` implements allocation statistics — reused and extended rather than creating a shadow implementation.
- **Checked in (no publish):** tire 1.1.1 ("Remove per-step tire closure allocation without changing results") and bench-stats 1.1.0 ("Add instrumentation-aware numeric allocation audit"), done serially by the interrupted wake at 17:18 / 17:19 EST after validation; re-validated this wake, both valid. Library sources == cg sources; src/cg → ../cg symlink; no duplicate copies.
- Reused unchanged: universal-drivetrain-nim 1.0.2, universal-aerodynamics3d-nim (local 1.1.0; paused check-in OQ-S82-10 untouched), universal-fork-join-pool-nim 1.3.0, universal-fp-state-hash-nim 1.0.0, universal-heightfield3d-nim 1.0.0.
- No new widget extracted: the manifest evaluator is engine/benchmark-specific; the generic part is already in bench-stats 1.1.0.
- No deploys, releases, merges; `.cartograph/library` not edited by hand.

## 6. New findings / open questions
- **OQ-S83-11 [P3]:** `tools/run_tests.nim` manifest cache-key patch never activates (`benchmarks/alloc_manifest.tsv` is outside the snapshot's file set), so the runner prints "binary not cached … unresolved compile-time input alloc_manifest.tsv" and rebuilds test_slice83_allocs every run. Correct but costs compile time; either add `benchmarks/` to the snapshot or remove the dead branch.
- **OQ-S83-12 [P2]:** suite wall 653.0 s is 7 s under the 660 s hard limit and 53 s over target; BUDGET warnings for test_slice71_test_throughput (208 s) and test_slice77_suite_throughput (446 s) having no baseline. The next slice adding tests needs a throughput fix or a re-baselined budget note first.
- **OQ-S83-13 [P3]:** convoy energy probe starts from uncompressed suspension (wheel state empty before first step); a settled initial ledger would make the rest-state energy comparison direct.
- Deferred unchanged: OQ-S83-5..10 (Note 333 §10).

**OQ-S82-8 RESOLVED** — tire fix + fail-closed gates pass.
