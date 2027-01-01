# Note 342 — Cycle 339 (Slot 3): Build Slice 85 LANDED (Odd Hardening Track)

Tracked-vehicle turning metrics checked against an independent Wong–Chiang reference, the S84-4b fix, suite sharding and a 120 s excavator viability scene. Spec: Note 341. Research: Notes 339–340.

This build was finished across interrupted wakes. An earlier Slot 3 wake wrote the code and tests. A later wake fixed the T69-1 manifest inventory, the `test_slice84_tracked` shard plan and its output, reran everything below and committed the slice.

## Built
- `TrackState.mzLateral` / `TrackReport.mzLateral`: the lateral-shear moment about each track's own contact centre, which is the turning resistance. `mz` is now the full ground yaw moment about the chassis centre (shear plus damper), which is about 0 in any steady turn. `mzLateral` is report-only and stays out of TRKV and the state hash, so the layout and hash are unchanged.
- `trackedCompactionYawMoment(w, idx)`: the yaw moment of the compaction resistance, used for the soft-soil closure.
- `plantedLateralScale`: a test-only fault hook, excluded from TRKV and the hash.
- The S84-4b sprocket-torque gate now uses the raw 3 % error with no fallback scale, and the moment metric is `mzLateral`.
- Tests: `tests/slice85_common.nim` (an independent quasi-static Coulomb / Wong–Chiang / bristle solver that calls no engine code), `test_slice85_turning` (S85-1..5, 7), `test_slice85_sweep` (S85-6) and `test_slice85_excavator_scene` (the first 35 s of the scene, serial vs 4 workers).
- Sharding: `test_slice84_tracked` is now in `tests/shards.json` with 3 LPT shards. Its final `echo` now prints only on failure, because the shard verifier rejects output outside test blocks. T69-1 inventory now has 8 files / 107 tests.

## Verified (all measured in this wake)
- **Full suite** (`publish.sh run-locked -- nimble test`): **144 files, 1313 [OK], 0 failures**, wall 693.9 s. The first run this wake had 2 failures, both from shard plumbing (T69-1 LPT plan and shard verification of `test_slice84_tracked`), and both are fixed. No physics gates changed.
- **`nimble verify_pkg`:** all 3 modes passed.
- **S85-1** reference self-check: Coulomb 0.89104, WC 0.87664, bristle 0.87095 × μWL/4.
- **S85-2** (8 cases per precision), worst f64 values: |engine − WC|/WC 8.51e-3 (gate 2 %), |engine − bristle ref| 2.41e-3 (gate 3e-3), torque 2.70e-3 (gate 1 %), slip 3.75e-4, closure 2.20e-4. f32 is nearly identical (dWC 8.32e-3).
- **S85-3** loam: net mz 216.1 N m is balanced by compaction yaw −215.6 N m. Closure is 1.25e-5 with compaction and 5.85e-3 without it, which confirms the Note 339 hypothesis.
- **S85-4** known gap: engine 0.76408 vs WC 0.82920 (gap 7.85 %, in band), bristle ref 0.76458.
- **S85-5** planted faults were caught: +5 % lateral stress (dTq 3.65e-2), and the Slice-84 net-mz metric (ratio 1e-5).
- **S85-6** sweep: 54 cases per precision, 0 failures, ledger ≤ 4.3e-14 (f64), and the radius trend is monotonic in 18/18 cases for both engine and reference. **Known unmet:** at belt speed below 0.5 m/s (18/18 low-speed cases) the yaw CV reaches 0.162 (gate 0.02), and closure reaches 1.21e-3 (gate 1e-3). These cases are held to finite values, ledger ≤ 1e-3 and a CV ceiling of 0.2, and are logged as OQ-S85-4. Probe: `vault/prototypes/cycle339_lowspeed_ripple_probe.nim`. The ripple is a 20-shoe ring shoe-pass effect at low belt speed.
- **S85-7**: hashes match serial vs 4 workers vs rerun (f64 81dd1bb8f3bace7c, f32 4fd8245421049826), and `mzLateral` is identical.

## Proof of viability — 120 s excavator work cycle (S85-8)
`examples/excavator_cycle.nim` runs a 30 t crawler on sandy loam: 28,800 steps at 240 Hz through `step` / `stepParallel`, in f64 and f32. Both precisions **PASS**. f64 numbers:
- travelled 59.7 m; serial 3.2 s wall, 4 workers 3.3 s wall.
- pivot A ratio 0.8621 (vs WC 5.38e-3, vs bristle 3.23e-3, closure 2.8e-9); pivot B 0.8628; counter-rotation spin 0.8623 (closure 1.7e-4); wide turn 0.8214 < pivot (reference 0.8215 < 0.8653).
- energy ledger rel 7.47e-15 (f32 2.34e-6); box pushing: max penetration 0.185 cm (f32 0.136 cm), hull corners 0.000 cm, 7/12 boxes moved, nonfinite 0.
- 0 allocations inside step() after warm-up. Hash serial = 4 workers (f64 8703d0fd1efd05da, f32 b5c1dcd8a563da43).

## Cartograph
I searched again and found no physics department. The relevant widgets are `universal-track-terramechanics-nim` 1.0.0 (reused, unchanged) and `universal-parallel-test-runner-nim` 1.3.0 (sharding through the existing CLI, unchanged). I extracted nothing. The Wong–Chiang solver is test-only reference code and should stay independent of the engine.

## Open
- **OQ-S85-3:** the full suite takes 693.9 s, against the 600 s target (budget stays in warn mode). `test_slice77_suite_throughput` has not been sharded yet.
- **OQ-S85-4:** the low-speed yaw ripple (CV up to 0.162 at belt 0.1 m/s) and closure of 1.2e-3. Candidates are a finer shoe pitch or sub-shoe pressure interpolation. Fix it before calling low-speed turning steady.
- OQ-S85-2 (an opt-in Wong–Chiang shoe law) is still deferred to an even slice.
