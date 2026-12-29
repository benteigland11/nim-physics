# Note 284 — Build Slice 71: Verified Binary Reuse and Exact Kernels (Full Test-Suite Time Budget)

**Cycle 283 (Slot 3 — Build Slice 71, Odd Hardening Track). BUILT. Time gates met on the confirmation forced run and the all-hit warm run. Gate S71-8 (new-test cost) is unmet and tracked as OQ-S71-6.** Implements Note 283. Baseline `a8cba2a`.

## 1. What was built

- `tools/run_tests.nim` (+929/−58): verified per-file binary reuse (s71-v1 keys: Nim-reported transitive imports/includes, toolchain, ordered flags, configs, widget versions, module inventory, compiler env; binary and compile-log hashes verified, metadata published last). **Every test still executes on every run.** New `--rebuild` and `--no-binary-cache` flags; `--resume`, `--rebuild` and `--no-binary-cache` are mutually exclusive. Budget classes C/F/W with `budget_class`, `forced_rebuild`, `compiled_files`, `binary_reused_files`, `changed_files`, `source_change_class` and hashing seconds recorded in summary.json/budget.json.
- Exact kernels (bit-identical, with original branches kept behind `-d:cgReferenceKernels`): compact content-validated Poisson stencil (`universal-mac-grid-poisson3d-nim` 1.3.0), mooring sweep coefficients (`universal-mooring-cable3d-nim` 1.1.0), boundary sampling in `src/nim_physics/fluid/eulerian_grid.nim`, plus a small change in `dynamics/world.nim`.
- Tests: `tests/test_slice71_test_throughput.nim` (+ `.nims`: `--opt:speed`, `nimAllocStats`) with T71-1..T71-6, golden trace `tests/slice71_reference.tsv` (288 rows, generated at `bf19a3b`) and helper `tests/slice71_world_trace.nim`. T69-0 tracked-config count 49 → 50 (new .nims, assertion strength unchanged). Widget tests: `test_compact_stencil.nim`, `test_mooring_sweeps.nim`, `test_binary_cache.nim`.
- Benchmark: `benchmarks/bench_slice71_kernels.nim`.

## 2. Cartograph

- Re-searched `.cartograph/library/` (runner, cache, Poisson, mooring, sampling). No new widget needed. Upgraded and imported from `cg/`: `universal-parallel-test-runner-nim` 1.2.0 (new `parallel_test_binary_cache.nim`), `universal-mac-grid-poisson3d-nim` 1.3.0, `universal-mooring-cable3d-nim` 1.1.0.
- All three pass `cartograph validate` (exit 0, Cycle 283). `cg/` sources match the local library copies (checked in with `--no-publish`). No production deployment, release or merge.

## 3. Measured results (8 workers; logs in `vault/prototypes/cycle283_logs/`)

| Run | Command | Wall | Files / OK / fail | Compile Σ | Class |
| --- | --- | --- | --- | --- | --- |
| B (before, `a8cba2a`) | `nimble test -j:8 --budget:warn` | 576.2 s (runner 573.1 s) | 87 / 1084 / 0 | 1189.6 s | — |
| A-F (first run after edits) | `--rebuild --budget:strict` | **1226.4 s — strict FAIL** | 88 / 1090 / 0 | 6014.4 s | F, source_change unavailable |
| A-F2 (confirmation, warm Nim caches) | `--rebuild --budget:strict` | **564.8 s ≤ 600 target** | 88 / 1090 / 0 | 1127.7 s | F, 88 compiled |
| A-W (all hits) | `--budget:strict` | **436.0 s ≤ 550 target** | 88 / 1090 / 0 | 6.7 s | W, 88/88 reused |

The first A-F run came straight after edits to `world.nim`, `eulerian_grid.nim` and three widgets. That left the per-file Nim caches stale for most files, so it was effectively the broad-rebuild case of OQ-S71-4, not an F run with warm caches. Note 283 §9 allows a single confirmation run; A-F2 is that run. Both are recorded honestly. Broad-edit first runs remain slow (OQ-S71-7).

Kernel benchmarks (medians of 3, ms, reference → optimized): Poisson CG 119.4 → 112.5 (−5.8 %; a second session gave −12.9 %); world mooring 48.8 → 42.5 (−12.9 %); boundary sampling 234.0 → 143.2 (−38.8 %).

## 4. Gates

| Gate | Result |
| --- | --- |
| S71-1 coverage | PASS: 88 files and 1090 OK in A-F, A-F2 and A-W (87 original files and 1084 OK, plus 6 from T71). No resumed results. |
| S71-2 time | PASS on A-F2 (564.8 s) and A-W (436.0 s); first A-F 1226.4 s recorded as above. |
| S71-3 identity | `tools/compare_test_logs` B vs A-F2 and B vs A-W: 87 files, 71 identical, 12 timing-only, 4 flagged. The 4 flagged files (`test_slice70_free_surface`, `…32`, `…_sweep`, `…_world`) differ only in the `time=…s` field of one S70 line each. All physics values (maxVolErr, maxDiv, retries, steps) are identical. No new normalization rule was added, so this is a manual inspection finding (OQ-S71-8). |
| S71-4 reuse and modes | PASS: T71-3..6 green in the suite; 88/88 reused in A-W. The copied-project modes check passed: cached, broad world edit (2 recompiled, independent hit), serial, debug, default restore, resume (3 resumed), resume invalidated by edit, update-baseline. |
| S71-5 world | PASS: T71-1/T71-2 green in the suite and under standalone `--mm:arc` and `--mm:orc` builds. World trace matches the golden file (288 rows) in both `-d:cgReferenceKernels` and optimized builds. |
| S71-6 no weakening | PASS: no test removed, skipped or weakened. Only test edit outside the new file: T69-0 config count 49 → 50 for the new .nims. Default flags unchanged. |
| S71-7 packaging | PASS: 3 widgets validate; `nimble install -y` exit 0; `nimble verify_pkg` all 3 modes passed (git status unchanged). |
| S71-8 cost | **UNMET:** `test_slice71_test_throughput` took 217.8 s (A-F2) and 206.4 s (A-W) of worker time, against a 90 s limit (no baseline entry). |

## 5. New open questions

- **OQ-S71-6:** reduce T71 fixture cost from about 210 s to ≤ 90 s without dropping named cases, and add it to the time baseline.
- **OQ-S71-7:** a broad first rebuild after engine-wide edits took 1226 s (compile Σ 6014 s). Investigate shared Nim caches across test files, or a split of `world.nim` dependencies.
- **OQ-S71-8:** `compare_test_logs` flags the S70 `time=` fields. Decide whether to declare them as measured-clock fields (a spec change) in a later hardening slice.
