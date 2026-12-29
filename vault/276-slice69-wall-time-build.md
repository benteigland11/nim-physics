# 276 — Build Slice 69: Test-Suite Wall-Time Budget (BUILT)

*Cycle 275 (Slot 3) — Build Slice 69, odd Hardening/Usability/Performance/External Validation track. Implements Note 275 (spec freeze), building on Notes 273–274. Nim 2.4.4, 8 cores, shared box. Built across an earlier build wake that ended around 08:05 EST without committing and a continuation wake starting 08:14 EST on 2026-12-29. Committed locally, not pushed.*

## Result

The default `nimble test` now runs all **83 files / 1063 [OK] / 0 failures** in **501.6 s** at 8 workers (fresh incremental run, `--budget:strict`, load 0.61 → 10.08). The Slice 68 baseline was **928.7 s** (82 files, 1053 OK). That is a 46 % reduction, below the 600 s target, with no test, assertion, tolerance, seed, grid, step count or precision removed or reduced.

| Run (all `nimble test -j:8`) | Wall | Files | OK | Fail | Compile Σ | Run Σ | Cache |
|---|---|---|---|---|---|---|---|
| Baseline, Slice 68 (`build/s69_before`) | 928.7 s | 82 | 1053 | 0 | — | — | — |
| Migration (first run with new flags) | 1157.6 s | 83 | 1063 | 0 | 5641.2 s | 3152.0 s | cold 80/83 |
| Acceptance (`--budget:strict`) | 517.2 s | 83 | 1063 | 0 | 991.2 s | 3117.2 s | incremental, 0 cold |
| Confirmation (`--budget:strict --update-time-budget`) | **501.6 s** | 83 | 1063 | 0 | 975.5 s | 3011.9 s | incremental, 0 cold |

The confirmation run was repeated in the continuation wake because `build/test_runs/current` had been overwritten by the `--debug` resume check, and `--update-time-budget` needs a successful fresh full incremental default run. It wrote `tests/time_budget.tsv` with `@baseline_wall_s 501.642` plus per-file baselines. The runner's history (`build/test_runs/history.jsonl`, 2 comparable runs) gives median 509.4 s, IQR/MAD 7.8 s.

## What was built (per Note 275)

- **D2 checked optimization:** 27 additional `tests/test_*.nims` set plain `switch("opt", "speed")`; the 18 existing optimized configurations are unchanged; all 45 test `.nims` are now tracked (`.gitignore` fix, closes OQ-S69-10). No `-d:release`, `-d:danger`, `--checks:off`, blanket `--checks:on`, `-ffast-math`, `-O1` or `--opt:size`; root `config.nims` keeps `-ffp-contract=off`; stack/line traces stay on. T69-0 and T69-7 enforce this.
- **D3 compile-once sharding:** `tests/shards.json` shards Slices 57 (4 shards), 65, 15, 14 and 28 (2 each), 75 tests total. Each file compiles once (compile counts: 83 files × 1) and its shards run in parallel; shard logs merge into the canonical log. In the confirmation run every sharded file's union of [OK] tests equals its manifest inventory exactly (57: 14, 65: 20, 15: 11, 14: 10, 28: 20). Slice 57 now runs fully sharded (closes the open part of OQ-S69-8).
- **D1 instrumentation:** `phases.tsv` (compile/run per job), `per_test.tsv`, `<name>.compile.log` / `.run.log`, extended `summary.json`, `history.jsonl`. Max |total − compile − run| per file = 0.05 s (≤ 0.2 s required).
- **D5 resume keys:** versioned per-job SHA-256 over source contents, file configurations, effective flags, Nim/C compiler identities and shard partition; legacy `runkey.txt` is rejected.
- **D6 budget gate:** `tests/time_budget.tsv`; `--budget:warn` default, `--budget:strict` fails only above 660 s full wall. Per-file warnings in the confirmation run: 8 files over 120 s with no prior baseline (Slices 15, 56, 57, 65, 66 flows/grid/sweep32/sweep64); these now have baselines.
- **D4 exact DEM restitution cache:** `universal-hertz-mindlin-contact-nim` 1.1.0 adds a 64-entry exact-bit cache; `dem.nim` uses it via a thread-local cache and adds the read-only accessor `granularPairAlpha`.
- **`tools/compare_test_logs.nim`** (new) compares two runs' logs after the §4 timing-only normalization.
- **`tests/test_slice69_test_budget.nim`**: T69-0..T69-9, 10 OK, 94.0 s in the confirmation run (≤ ~120 s target).

## Gates

| Gate | Result |
|---|---|
| S69-1 coverage | **Pass.** 83 files, 1063 OK, 0 failures, exit 0; no file below its `expected_ok.tsv` count; shard unions exact. |
| S69-2 wall time | **Pass.** 517.2 s (acceptance) and 501.6 s (confirmation), both ≤ 600 s, strict mode. |
| S69-3 numeric identity | **Pass.** `compare_test_logs build/s69_before/current build/s69_final/current`: 82 files, 70 identical, 12 timing-only, 0 differences (acceptance run: same; migration run: 71/11/0). |
| S69-4 runtime checks | **Pass.** T69-7 passes; diff review confirms no forbidden flags (also T69-0). |
| S69-5 shards | **Pass.** T69-1..T69-4 (missing, duplicate, failing, crashing shards; compile failure; stale manifest falls back to unsharded). |
| S69-6 budget | **Pass.** T69-8 passes; runs write `budget.json`; `tests/time_budget.tsv` changed only through `--update-time-budget`. |
| S69-7 serial | **Pass.** `nimble test_serial --only:test_smoke`: 12 OK, live output. `--only:test_slice28`: 1 worker, no shards, 20 OK, wall 78.7 s. |
| S69-8 resume | **Pass.** T69-5, T69-6 and S59 tests pass. `nimble test --resume --only:test_slice28 --only:test_smoke` reused 2/2 (wall 0.1 s); the same with `--debug` (via `NIM_PHYSICS_TEST_ARGS`) reused 0/2 and reran both with `--opt:none` (32 OK). The next default run rebuilt default binaries automatically. |
| S69-9 packaging | **Pass.** `nimble install -y` exit 0; `nimble verify_pkg`: all 3 modes passed (local, git-URL, develop), consumer calls `step()`, git status unchanged. |
| S69-10 adversarial sweep | **Pass.** `test_slice69_test_budget` (worker counts 1/2/4/8, injected assertion failure, crash, compile failure, missing shard, duplicate output, new test, interrupted resume, flag/compiler/partition invalidation, invalid timings) and `test_slice59_test_runner` (7 OK) are green inside the full run. |

## Cartograph

- `.cartograph/departments` and `.cartograph/library` linked; only department is woodworking (not applicable). Library searched again for runners, sharding, hashing, budgets and memoization.
- **`universal-parallel-test-runner-nim` 1.0.0 → 1.1.0:** new `parallel_test_shards.nim` and `parallel_test_budget.nim` (manifest parsing, LPT partition, selectors, shard verify/merge, SHA-256 canonical keys, budget evaluation, normalization). Widget tests + example pass; `cartograph validate` passed; checked in with `--no-publish` at 07:31 EST. Installed `cg/` `src/` equals library `src/` (`diff -rq`).
- **`universal-hertz-mindlin-contact-nim` 1.0.0 → 1.1.0:** exact restitution cache; same validate/checkin flow; `src/` identical to library.
- **`universal-bench-stats-nim` 1.0.0** reused unchanged for history median/IQR/MAD.
- Not reused: fork-join pool (in-process), fp-state-hash (normalizes signed zero). No new widget (Slice 39 expects 55 installed widgets).
- No publish, deployment, release or merge.

## Notes and new questions

- `tools/run_tests.nim` mtime (08:01:01) is after the 07:59 acceptance run; the confirmation run at 08:15 used the current runner, so all gates above apply to the committed runner.
- Slices 56 and 57 alone take 253 s and 453 s of work; Slice 57 (4 shards) is now the critical path. See OQ-S69-11.
- **OQ-S69-13 (new):** the cold migration run takes 1157.6 s; any change to a widely included engine source triggers near-cold rebuilds (compile Σ 5641 s cold vs 976 s warm). Should a future hardening slice reduce compile cost (shared precompiled modules, fewer unique instantiations), since a broad engine edit can push the strict budget past 660 s?
