# 341 — Slice 85 Spec Freeze (Cycle 338, Slot 2, Odd Hardening Track): honest tracked-turning metrics, external Wong–Chiang reference, suite time budget

Date: 2027-01-01 (America/New_York). Base: main at ed85bcc (Notes 339–340). Publisher: stage pushed, nothing pending.

**SPEC FROZEN.** Scope: H1 (turning metrics + external reference), H2 (suite time budget), viability scene. **OQ-S85-2 (opt-in Wong–Chiang shoe law) is deferred** to a later even slice: it adds a physics model, and this hardening slice should only measure and document the current law's range honestly.

## 1. API changes (src/)
- `TrackReport[T]` gains `mzLateral*: T`: the lateral-shear moment about the track's own contact centre, Σ (x_k · s_y,k) over the shoes plus the damper's lateral term. `mz` keeps its meaning (ground yaw moment about the chassis centre); its doc comment must say so explicitly.
- `TrackState` gains the same accumulator, reset each substep next to `mz`, filled in the shoe loop of `world_tracked.nim` (`st[].mzLateral += sp.x * sy`). It is not snapshotted: report-only values are recomputed each step, the same as `mz`. Confirm TRKV's layout is unchanged and the world hash unchanged (S85-7).
- `func trackedCompactionYawMoment*[T](w; idx): T`: the yaw moment of the compaction resistance about the chassis centre, summed over both tracks (needed for S85-3 closure on soft soil).
- Doc-only: the `plasticShearStep` / `makeCrawler` doc comments state the measured range: the pivot moment is within 1 % of Wong–Chiang for K/L ≤ 0.01 and drifts to −7.8 % at K/L 0.037 (Note 340).
- No new Cartograph widget. `universal-track-terramechanics-nim` stays at 1.0.0 (no change needed).

## 2. Test changes
- **Fix S84-4b** (in `test_slice84_tracked.nim`): delete the wrong comment about "nearly zero sprocket torque" and the `scale` fallback; gate the raw motor torque vs `trackedQuasiStatic` within 3 % (measured ≈ 1e-3); report `Σ mzLateral / (μWL/4)` instead of the net `mz`.
- **New `tests/test_slice85_turning.nim`** (f64 + f32, real `step()` API, 240 Hz, 1 s settle + 20 s pivot, averaged over the last 10 s):
  - **S85-1 reference solver:** port `vault/prototypes/cycle337_pivot_law_solver.ts` into the test as `wcPivotReference`: an independent quasi-static solver for the Coulomb, Wong–Chiang and bristle laws (80 × 120 integration, 40-step bisection). It is test code only and must not call engine functions. Self-checks: Coulomb ratio 0.8910 ± 5e-4 and Wong–Chiang K 0.025 = 0.8766 ± 5e-4, as recorded in Note 340.
  - **S85-2 engine vs external reference:** firm μ ∈ {0.5, 0.8} × K ∈ {0.005, 0.025} × belt ±{0.3, 1.2} m/s (8 cases per precision). Gates: |ratio_engine − ratio_WC| / ratio_WC ≤ 2 %; |ratio_engine − ratio_bristle-ref| ≤ 3e-3 absolute; sprocket torque vs the bristle reference ≤ 1 %; slip vs the bristle reference ≤ 2e-3 absolute.
  - **S85-3 yaw closure:** per case, |Σ mz| ≤ 1e-3 × couple on firm ground. On loam, |Σ mz + compaction yaw moment| ≤ 1e-3 × couple (this checks the Note 339 hypothesis that compaction balances the 216 N m; if it fails, record the true balancing term rather than loosening the gate).
  - **S85-4 known model gap (documented, not hidden):** at K 0.1 (μ 0.8), record engine vs Wong–Chiang. Gate: the gap is between 5 % and 10 % (measured −7.8 % in the solver) and the engine stays ≤ 3e-3 from the bristle reference. If it closes or widens beyond that band, the law has changed, so the test must fail.
  - **S85-5 planted errors:** (a) a 5 % scaled lateral stress (a test-only hook reusing the `plantedLeak` pattern, `plantedLateralScale`) must fail S85-2; (b) feeding the test the net `mz` in place of `mzLateral` must fail S85-2 (this reproduces the Slice 84 bug).
  - **S85-6 adversarial sweep:** mass {2 t, 11 t, 40 t} × belt speed {0.1, 0.6, 2.0} m/s × μ {0.3, 0.8} × counter-rotation ratio {−1, −0.5, 0 (one track stopped)}, 20 s each at 240 Hz, f64 + f32. Gates: finite values, yaw closure ≤ 1e-3, ledger ≤ 1e-3, steady yaw CV ≤ 0.02 in the last 5 s. Radius > 0 cases check only monotonic trends (the moment ratio decreases as the turn radius grows, in both engine and reference).
  - **S85-7 determinism/snapshot:** `mzLateral` is identical serial vs 4 workers; TRKV bytes and world hash are unchanged vs Slice 84 for a fixed scene (golden hash recorded at build time from the pre-change tree).

## 3. H2 — suite time budget
The last full run took 668.7 s (Note 338). The critical path is test_slice57_snapshot_subsystems at 450.1 s (already sharded) and test_slice77_suite_throughput at 422.8 s (no baseline, no shards), then slice84_tracked at 160.6 s.
- Add `test_slice84_tracked` and `test_slice77_suite_throughput` to the shard inventory with `nimble test --update-shards` (no `--resume`). If slice77 cannot be split because it is one throughput measurement, record that and cut its wall time only by the method its own spec allows, without weakening any gate.
- Refresh the `tests/time_budget.tsv` baselines with `--update-time-budget` on a quiet machine.
- **Gate:** full `publish.sh run-locked -- nimble test` ≤ 600 s on a quiet box. If it stays over, record the honest numbers, keep the budget in warn mode, and log OQ-S85-3; do not delete tests.

## 4. Proof of viability — 120 s excavator work cycle (S85-8)
`examples/excavator_cycle.nim` + the regression `tests/test_slice85_excavator_scene.nim` (first 30 s).
- 30 t crawler (L 3.6 m, gauge 2.4 m, width 0.6 m) on a sandy-loam heightfield (100 × 60 m, 1 m cells) with a 2 m spoil mound and 12 loose boxes (0.6 m, 200 kg). 240 Hz, 28,800 steps, f64 and f32, serial vs 4 workers.
- Script: 0–10 s drive 15 m; 10–22 s pivot +90°; 22–34 s pivot −90°; 34–50 s 180° counter-rotation spin; 50–80 s large-radius turn (belt ratio 0.6, R ≈ 7 m); 80–95 s push into the boxes; 95–120 s reverse and stop.
- Must show: no NaN; ledger closure ≤ 1e-3 (f32 ≤ 1e-3); yaw closure ≤ 1e-3 in each steady turn phase; the pivot-phase moment ratio within 2 % of `wcPivotReference` for the 30 t geometry (K 0.025); in the large-radius phase, engine ratio < pivot ratio (trend agreement with the reference); sprocket power ≈ slip + compaction + Δshear-storage rates (from the ledger); box penetration < 2 cm; 0 allocations inside step() after warm-up; serial = 4-worker hash; measured wall time recorded.

## 5. Build order and fallback
1. `mzLateral` + compaction yaw helper; golden TRKV/hash check (S85-7).
2. Fix S84-4b; run test_slice84_tracked.
3. test_slice85_turning S85-1..6.
4. Example + scene regression.
5. H2 shards and budget; full suite via run-locked; `verify_pkg`; `bench_allocs --scene=tracked_vehicle`.
6. Note 342, OQ updates, cycle 339 → 340, builds 85.
Fallback: if S85-3 loam closure fails, ship with the true balancing term identified. If H2 misses 600 s, ship H1 with honest timing and OQ-S85-3. Never loosen a gate.

## 6. Cartograph
Searched again: no physics department; the relevant widgets are `universal-track-terramechanics-nim` 1.0.0 (unchanged), `universal-parallel-test-runner-nim` 1.3.0 (sharding/budget via the existing CLI, no change), and `universal-bench-stats-nim` (scene statistics in the example). Candidate extraction: none. The Wong–Chiang reference is a test oracle, not reusable engine code, until OQ-S85-2 builds the law.
