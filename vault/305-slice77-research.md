# 305 — Slice 77 Research: Restoring the Full Test-Suite Budget Under Broad Engine Changes

*Cycle 304 (Slot 0) — Build Slice 77 at Cycle 307, Odd Hardening/Usability/Performance/External-Validation Track. Base: main at 90bda88. Nim 2.4.4, 8-core shared box. Proposed design; probe in Cycle 305 and freeze in Cycle 306.*

## 1. Question and selection

**Question:** How can the default full `nimble test` execute every existing test, in both precisions, within 600 s at 8 workers, including the first measured run after a normal engine change, and leave margin for later slices?

This is the regression of Hardening & Usability Backlog items 8 and 9. Slice 71 restored the budget (forced 564.8 s, warm 436.0 s, Note 284). Slice 76 at 90bda88 passed, but took **789.4 s** with `budget_status: warn` (target 600 s, limit 660 s). The overrun affects every subsequent build wake and makes feedback slower for the whole loop.

Alternatives considered:

- **OQ-S76-9** (undamped hydroelastic apex ratio 0.7316 at 4 substeps, 0.9253 at 16, frozen band [0.95, 1.01]) and **OQ-S76-10** (6 float32 cases whose rest depths are below float32 resolution) are pinned by regression assertions and affect only the opt-in hydroelastic material (Note 304). OQ-S76-9 is the leading corrective physics item for Slice 79.
- **OQ-S75-6** (f64 wide-tank residual 0.02642 rad/s) is likewise confined to an opt-in mode. Its candidate F3 pass risks stale impulses under colored-SIMD packing (Note 300).
- **External validation and benchmark coverage** (Backlog item 4) was completed in Slice 45 and supplemented by later slices; Slice 76 added the `hydroelastic_stack` benchmark. Adding more validation now would increase the work of an already over-budget suite.

Those items remain open and keep their frozen bounds.

## 2. Measured evidence

Only existing logs were read. No full suite or heavy benchmark was run. The aggregate inputs from `build/test_runs/current/` and the run history are preserved in `vault/prototypes/cycle304_logs/`.

### 2.1 The suite is limited by total work

| Quantity | Value |
|---|---:|
| Wall time | 789.4 s (120 files, 1208 OK, 0 failures, 8 workers) |
| Compile Σ | 1717.3 worker-s (27.7 %) |
| Run Σ | 4471.7 worker-s (72.3 %) |
| Total work Σ | 6189.0 worker-s |
| Σ / 8 | 773.6 s |
| Utilization Σ / (8 × wall) | 98.0 % |
| Load average, start → end | 0.21 → 7.76 |

Eight phases overlapped for 764.1 s of the run. The gap between wall time and Σ/8 is only 15.8 s. The last 89.4 s (700 s to the end) averaged 6.74 busy workers. Therefore shortening the tail cannot restore the budget.

| Target wall | Ideal work limit (8 × target) | Ideal saving | Saving at 98.0 % utilization |
|---|---:|---:|---:|
| 660 s (strict limit) | 5280 s | 909.0 s (14.7 %) | 1014.3 s |
| 600 s (target) | 4800 s | 1389.0 s (22.4 %) | 1484.8 s |
| 570 s | 4560 s | 1629.0 s (26.3 %) | 1720.0 s |
| 550 s (existing warm target; margin goal) | 4400 s | 1789.0 s (28.9 %) | 1876.8 s |

Eliminating **all** compilation, hypothetically, would still leave 4471.7 / 8 = **559.0 s** ideally, about 570.3 s at the recorded utilization. That is above the existing 550 s warm target. Runtime and compilation both need reductions.

### 2.2 Growth since Slice 71

Comparison with the archived Slice 71 confirmation run `vault/prototypes/cycle283_logs/A_F2.tar.gz` (564.8 s wall):

| Group | Compile then → now | Run then → now | Total then → now |
|---|---:|---:|---:|
| 88 files present in both runs | 1127.7 → 1351.9 s | 3314.1 → 3454.4 s | 4441.8 → 4806.3 s |
| 32 files added since | 0 → 365.4 s | 0 → 1017.3 s | 0 → 1382.7 s |

No old file disappeared. Among common files with at least 5 s in the phase, the median new/old ratio is 1.195 for compilation (71 of 78 slower) and 1.038 for execution (40 of 55 slower). Most of the growth is new tests, but the original files also compile more slowly. The two runs were on different days, so machine variation is not excluded.

`build/test_runs/history.jsonl` also shows the broad-edit problem of OQ-S71-7: Slice 74 took 1730.4 s (compile Σ 10012.1 s) and Slice 75 took 1903.0 s (compile Σ 9130.4 s; Note 300 says the Slice 75 run was confirmed with `--resume`). Slice 76 is faster than those, but still over budget. The current run started at low load (0.21), so starting contention does not explain it.

### 2.3 Slowest files and families

Per-file time sums compilation and all of its shard executions.

| File | Compile s | Run s | Total s |
|---|---:|---:|---:|
| `test_slice57_snapshot_subsystems` | 21.0 | 431.5 | 452.5 |
| `test_slice56_mooring_cables` | 21.0 | 233.5 | 254.5 |
| `test_slice71_test_throughput` | 20.4 | 232.3 | 252.6 |
| `test_slice66_eulerian_sweep64` | 4.8 | 178.3 | 183.2 |
| `test_slice69_test_budget` | 18.1 | 135.8 | 153.9 |
| `test_slice15_multiphysics_morton` | 10.6 | 121.6 | 132.2 |
| `test_slice65_snapshot_wave4` | 17.9 | 111.2 | 129.0 |
| `test_slice70_free_surface` | 9.5 | 115.1 | 124.6 |
| `test_slice66_eulerian_flows` | 14.6 | 109.7 | 124.3 |
| `test_slice66_eulerian_grid` | 18.3 | 104.5 | 122.8 |
| `test_slice14_pbf_fluid` | 22.0 | 100.3 | 122.3 |
| `test_slice66_eulerian_sweep32` | 4.6 | 112.4 | 117.0 |

| Family | Files | Compile s | Run s | Total s |
|---|---:|---:|---:|---:|
| Slice 75 | 8 | 92.1 | 549.2 | 641.4 |
| Slice 68 | 8 | 91.9 | 536.7 | 628.6 |
| Slice 66 | 4 | 42.3 | 505.0 | 547.3 |
| Slice 57 | 1 | 21.0 | 431.5 | 452.5 |
| Slice 73 | 4 | 40.2 | 347.4 | 387.7 |
| Slice 70 | 4 | 50.8 | 286.2 | 336.9 |
| Slice 56 | 1 | 21.0 | 233.5 | 254.5 |
| Slice 71 | 1 | 20.4 | 232.3 | 252.6 |
| Slice 76 | 9 | 82.4 | 104.7 | 187.1 |
| Slice 69 | 1 | 18.1 | 135.8 | 153.9 |

- The fluid families Slices 66, 68, 70, 73 and 75 together are 28 files and **2541.9 s** of work, of which 2224.6 s is execution (49.7 % of all execution).
- The longest single tests are S66-8 adversarial sweep f64 **178.3 s** and f32 **112.4 s**, T71-4 invalidation **105.8 s**, and S73-3 capsizing f64 **100.0 s**.
- The three runner self-test files (`test_slice59_test_runner`, `test_slice69_test_budget`, `test_slice71_test_throughput`) use **499.7 s** (41.4 s compile, 458.4 s run). `test_slice71_test_throughput` alone uses 252.6 s; OQ-S71-6 had asked to reduce its fixture cost to ≤ 90 s. Its four longest tests are T71-4 105.8 s, T71-3 50.3 s, T71-5 44.8 s and T71-6 29.2 s.
- Each nested runner launch hashes its inputs. `takeSnapshot(full = true)` hashes every project file in the roots and every standard-library `.nim` file, using the pure-Nim SHA-256 in `parallel_test_shards.nim`. `streamHash` allocates a 1 MiB buffer per file, and `dependencyIdentity` resolves canonical paths. After **every** compilation, `freshProblem` also calls `detectToolchain`, which hashes the Nim executable (13,527,352 bytes) and launches version subprocesses. The full run recorded 12.861 s of `hashing_s`; the installed standard library has 317 `.nim` files. This repeated work is a plausible part of nested-test cost, but these logs do not break it down.

### 2.4 Compile hot spots

- Compilation is spread across many files rather than concentrated in one: median 14.8 s, maximum 24.8 s (`test_slice24`).
- **70 of 120 files** spend more time compiling than running: 1056.2 s compile versus 252.6 s run. The 63 files under 30 s total use 881.5 s compiling and 180.5 s running.
- By per-file configuration: 60 files with `--opt:speed` use 835.6 s compile + 2778.7 s run; 19 with speed + `nimAllocStats` use 237.5 + 1374.4 s; 3 speed + ARC files use 47.3 + 85.9 s; **38 files with no per-file configuration** use 596.8 s compile + 232.8 s run. Switching the remaining default files to speed optimization would mostly save little, because they are compile-dominated.
- The 120 current per-file caches hold 12,595 generated C files totalling 2,829,387,044 bytes. `test_slice22` has 127 C files and 44,180,744 bytes; narrower `test_collision` has 58 and 3,995,693 bytes, yet still imports the umbrella `nim_physics`.
- `src/nim_physics/dynamics/world.nim` plus its five included `world_*.nim` files is 11,852 lines. `world.nim` imports many subsystems, and the public `src/nim_physics.nim` re-exports most of the engine.
- 45 files started compiling at or after 600 s (650.1 s compile, only 114.2 s run). These are small files left until the end by longest-processing-time ordering, which is expected.

### 2.5 Sharding

Seven files use compile-once sharding: `test_slice14_pbf_fluid`, `test_slice15_multiphysics_morton`, `test_slice28`, `test_slice57_snapshot_subsystems`, `test_slice65_snapshot_wave4`, `test_slice70_free_surface` and `test_slice70_free_surface32`. This gives 120 compile phases and 129 run phases. All 1208 named (file, test) entries in `per_test.tsv` are distinct.

Secondary shards wait a long time. Initial jobs are ranked by the whole file's previous time (lines 1836–1841 of `tools/run_tests.nim`), while a secondary shard is ranked only by its own estimated seconds (`shardEstimate`). `test_slice14_pbf_fluid` is the clearest case: its shard 1 started 695.6 s after compilation ended and was the last recorded phase, ending at 787.6 s. `test_slice57_snapshot_subsystems` shard 3 waited 514.6 s. Four of the five jobs still running latest were secondary shards.

Splitting more files would reduce the longest individual jobs, but it does not reduce total work and adds some setup. Sharding and priority changes are therefore secondary.

### 2.6 Why changed_files was 114 and no binary was reused

`binary_cache.tsv`: **114 `rdInputsChanged`** (dependency mode `exact`) and **6 `rdMissing`**. `changed_files` counts files whose previous binary key differs from the key computed from the current inputs (`tools/run_tests.nim` lines 1722–1737). The nine new Slice 76 files are among the 114, so each already had metadata from an earlier compilation before the full run.

The run was a default run, not a forced rebuild (`forced_rebuild: false`). Between the Slice 75 build (ff6d2be) and Slice 76 (90bda88), Slice 76 changed `src/nim_physics.nim`, `dynamics/world.nim` and `dynamics/snapshot.nim`, and added hydroelastic modules.

| Finding from current `build/tests/*.build.json` dependency lists | Files | Compile Σ |
|---|---:|---:|
| Changed-input files whose recorded dependencies include a path added or modified in Slice 76 | 113 | 1624.4 s |
| Among these, files depending on `dynamics/world.nim` | 113 | 1624.4 s |
| Changed-input file with **no** added or modified path in its recorded dependencies: `test_slice59_test_runner` | 1 | 2.9 s |
| Uncacheable Slice 74 files | 6 | 90.0 s |

Thus 113 of the 114 misses are explained by real changes to recorded dependencies. This analysis uses the dependency lists recorded by the current run, which also contain the newly added modules; the earlier metadata was overwritten.

The remaining file is still invalidated by a **global module inventory**: `walkSnapshot` records every `.nim` path under `src/`, `tests/`, `cg/` and custom roots, and `fileKey` adds that inventory to every file's key. Slice 76 added 17 `.nim` files across those roots. Such an inventory is a conservative way to detect import shadowing, which Nim resolves by searching the current directory and then its search paths [1]. The runner records only a single mismatch reason, so it cannot prove after the fact which key group differed for `test_slice59_test_runner`; the inventory is the only global change apparent from the git diff, which touched neither `tools/` nor `nim_physics.nimble`.

The six uncacheable files are Slice 74 `arc`, `dynamics`, `dynamics32`, `packaging`, `runtime` and `runtime32`. They import `examples/tendon_crane` and, for packaging, `benchmarks/`. Those directories are not snapshot roots. The earlier Slice 75 log `/tmp/c299/full.log` states exactly this reason (`dependency outside the initial snapshot`). Because these files never store metadata, they are reported as `rdMissing` on every run.

Conclusion: narrowing the global inventory would have recovered at most one file in this run. Binary reuse remains useful for unchanged reruns and local edits, but it cannot meet the forced-compilation gate.

## 3. Sources

1. Nim Compiler User Guide, search-path handling, generated C code directory and `--nimcache`: https://nim-lang.org/docs/nimc.html (installed Nim 2.4.4 copy `/home/box/.local/nim/doc/nimc.md`). Installed `compiler/commands.nim` implements `--compileOnly`, `--parallelBuild`, `--genScript` and the incremental modes `--ic:on`, `--ic:legacy` and others. Treat incremental compilation as experimental here until probes show identical results.
2. Nim Manual, Modules: https://nim-lang.org/docs/manual.html — imported modules are compiled recursively with the program. Splitting a module does not by itself guarantee less frontend work.
3. Nim Destructors and Move Semantics: https://nim-lang.org/docs/destructors.html — use moves and borrowed views where profiling shows copies, without changing arithmetic order.
4. Nimble User Guide, `nimble test`: https://nim-lang.github.io/nimble/create-packages.html — the predefined test task can be overridden in the `.nimble` file, as `nim_physics.nimble` does.
5. Nim Testament: https://nim-lang.org/docs/testament.html — Nim's own runner isolates test processes and offers megatests and skip lists. Keep process isolation; skip lists are not acceptable for this suite.
6. R. L. Graham, "Bounds on Multiprocessing Timing Anomalies", *SIAM Journal on Applied Mathematics* 17(2), 1969. https://people.irisa.fr/Sophie.Pinchinat/AA/Graham1969SIAM.pdf — basis of the existing longest-processing-time scheduler.
7. A. Mokhov, N. Mitchell and S. Peyton Jones, "Build Systems à la Carte", ICFP 2018. https://www.microsoft.com/en-us/research/publication/build-systems-a-la-carte/ — separate the decision about what to rebuild from scheduling.
8. Bazel, Remote caching: https://bazel.build/remote/caching — cache keys cover inputs, command lines and environment, and cached actions include stdout and stderr.
9. Jolt Physics, Performance Test: https://jrouwe.github.io/JoltPhysics/md__docs_2_performance_test.html — fixed scenes, iteration counts and thread counts, with profile snapshots. Use the same fixed scenes before and after a change.
10. MuJoCo, Simulation: https://mujoco.readthedocs.io/en/stable/programming/simulation.html — simulation data and arena memory are preallocated. Supports reusable scratch buffers in fluid steps.
11. Rapier, Determinism: https://rapier.rs/docs/user_guides/templates/determinism — Rapier documents that its `enhanced-determinism` feature cannot be combined with `simd8`. Optimization choices can change numerical domains; this project keeps exact equality as the acceptance rule.
12. Previous vault work: Notes 275, 281–284. Note 281 found that unchanged warm compilation regenerates zero C files, so a C-only cache would not remove frontend cost. Note 282 profiled Slice 66 (Poisson and sampling) and Slice 57 (mooring).

## 4. Cartograph search

`.cartograph/library` and `.cartograph/departments` were already linked; no relink was needed. Searched all 184 `widget.json` files under `.cartograph/library/` (65 unique widget ids including historical versions). `.cartograph/departments/` contains only **woodworking**, which has nothing relevant.

| Widget | Fit for Slice 77 |
|---|---|
| `universal-parallel-test-runner-nim` 1.2.0 | **Primary, exact fit.** Already imported by `tools/run_tests.nim`. Provides `compileInputKey`, `decideBinaryReuse`, `lptOrder`, `lptPartition`, `simulateMakespan`, shard validation, budget evaluation, SHA-256 and `compareTestLogs`. Extend in `cg/` as 1.3.0 for invalidation attribution, scheduling and faster exact hashing. |
| `universal-bench-stats-nim` 1.0.0 | **Good, exact fit for measurement.** `computeBenchStats` and `percentileSorted` give median, IQR and MAD for paired probes. No change needed. |
| `universal-mac-grid-poisson3d-nim` 1.3.0 | **Good conditional fit.** Pressure projection used by the largest fluid families; already contains Slice 71 exact optimizations. |
| `universal-vof-transport3d-nim` 1.1.0 | **Good conditional fit.** Free-surface transport; Slices 70, 73 and 75. |
| `universal-rigid-face-coupling-nim` 1.0.0 and `universal-fluid-coupling3d-nim` 1.22.0 | **Conditional fit.** Two-way fluid/rigid coupling, especially Slice 68. |
| `universal-mooring-cable3d-nim` 1.1.0 | **Conditional fit.** Slices 56 and 57; previously a profiled hotspot. |
| `universal-pbf-fluid3d-nim` 1.20.0 | **Conditional, lower priority.** Slices 14 and 15. |
| `universal-binary-codec-nim` 1.0.0 | **Low priority.** Snapshot encoding; Note 282 found most snapshot-test time was simulation. |
| `universal-fork-join-pool-nim` 1.3.0 | **Poor fit for the runner.** More inner threads would oversubscribe 8 outer workers. |
| `universal-fp-state-hash-nim` 1.0.0 | **No fit for cache keys.** Normalizes signed zero. Remains suitable for checking world-state determinism. |

All compared `cg/*/src` copies of these widgets are identical to the corresponding library versions. No separate build-cache or hashing widget was found. Prefer upgrading existing widgets over extracting a new one. A reusable exact fluid-rollback or hashing improvement should go into the widget that owns that code. Connect widgets in project code, because widgets do not import other widgets. Import from `cg/` only, validate, and check in locally with `--no-publish`. No edits to `.cartograph/library/`, and no deployment, release or merge.

## 5. Draft API and specification

Keep the existing default runner, 8 workers, `--parallelBuild:1`, separate per-file caches, serial mode and resume mode.

### D1 — Exact fluid and snapshot execution

Profile Slices 75, 73, 70, 68, 66 and 57 with `vault/prototypes/cycle281_profile_probe.py` before changing code. Candidate areas, to be confirmed by profiles: `sampleComp`/`compAt` and viscous or advective loops in `fluid/eulerian_grid.nim`; Poisson projection; free-surface rasterization and wetness checks (`fsRasterize`, `fsBodyWet`); the per-substep `fsSaveBackup` copies and reconstruction in `stepFreeSurfaceWorld`; mooring segments. Preserve summation order, iteration counts and solver stopping rules. Retain original branches under the existing `-d:cgReferenceKernels`. Cache only pure results, and validate every cache input. Rollback must still restore identical state after a numerical fault.

### D2 — Runner fixture cost

Build the nested runner once per suite run and share it **read-only** among the Slice 59, 69, 71 and 77 self-tests, after verifying a hash over the runner source, its dependencies, flags and toolchain. Each test still receives its own temporary project, ports and writable files. Reuse immutable fixture build products only by copying into isolated directories. Keep every adversarial case.

Reduce verification cost without removing checks: reuse hash buffers, avoid repeated canonical-path computation within one snapshot, and deduplicate identical hashing within a single snapshot. Every fresh verification point (start, after compilation, end) must still read current content. Do not replace content hashes with modification times. A faster SHA-256 implementation must produce identical digests.

### D3 — Compilation

- Narrow test imports from the umbrella `nim_physics` where a test does not need the world, keeping at least the public-API tests on the umbrella. A rough scan found only 4 compile-dominated umbrella tests with no obvious world use, together 20.0 s of compilation, so this alone is small.
- Probe moving included world subsystems into separate modules, only where it measurably reduces compilation, preserving the public API and initialization order.
- Probe Nim incremental compilation only in an isolated copy. Do not enable it by default unless f64, f32, ARC and ORC outputs are identical.
- Separate executables matched by precision also multiply compilation. Cycle 305 may probe one **optional grouped build** for a few compile-dominated files with identical flags, while still launching a separate process per original file. Adopt grouping only if crash isolation, per-file logs, `--only`, resume and the original file names all survive. It is not a prerequisite.

### D4 — Cache attribution and coverage

Expose the differing key group without weakening any key. Proposed pure API in `cg/universal_parallel_test_runner_nim`:

```nim
type
  GroupDigest* = object
    name*, digest*: string
  Invalidation* = object
    kind*: string          ## "hit", "new", "uncacheable", "invalid", "changed", "forced"
    groups*: seq[string]   ## differing key groups, in canonical order
    reason*: string

func explainReuse*(previous, current: openArray[GroupDigest]): Invalidation
func jobPriority*(compileEstimate, runEstimate, longestShard: float): float
```

- Store per-group digests in binary metadata under a backward-readable extension. Old metadata remains valid for reuse or causes a safe rebuild; it never causes an unverified hit.
- Append diagnostic columns to `binary_cache.tsv` or write a separate `invalidations.tsv`; add `invalidation` reason text for uncacheable files, persisted so later analysis does not depend on console logs.
- Add compiler-reported dependencies under `examples/` and `benchmarks/` to the snapshot, including their transitive inputs and symlink identities, so the six Slice 74 files become cacheable. Unknown roots remain uncacheable.
- Consider replacing the global module inventory with per-file **resolution guards**: for each import or include, record candidate paths that could shadow or change resolution. Keep the global inventory as fallback whenever an import, macro or config is not fully understood. Because §2.6 shows little benefit for broad world edits, implement this only if time remains after D1–D3.
- Store `changed_files` consistently and separately count new files. Existing JSON fields stay readable.

### D5 — Secondary scheduling

Prioritize a ready shard by its own cost plus a critical-path term. Probe `jobPriority` against the full recorded schedule with `simulateMakespan`. Refresh estimates from the latest per-test timings for scheduling only. Optionally add compile-once shards for `test_slice56_mooring_cables`, `test_slice71_test_throughput` and `test_slice69_test_budget`; single indivisible tests such as S66-8 cannot be shortened this way unless the test itself is split with an explicit mapping. Count no sharding as a reduction in total work.

### D6 — Acceptance protocol and growth reporting

- Primary acceptance: full `publish.sh run-locked -- nimble test -j:8 --rebuild --budget:strict` with warm Nim caches, analogous to Note 284 A-F2.
- Also record the **first full run immediately after a broad engine edit** and an unchanged default rerun. The current default Slice 76 run is the baseline; do not hide a broad-edit failure behind a fully reused run.
- Report total worker-seconds and the remainder to 600 s in every budget summary as an early warning for future slices. This is reporting only; do not relax thresholds.
- Update `tests/time_budget.tsv` only through the existing explicit update after a successful run.
- Preserve all runtime checks, assertions, tolerances, seeds, grids, step counts, substeps, precisions and ARC/ORC coverage. Keep `-ffp-contract=off`. No `-d:danger`, no disabled checks, no cached test **results** outside the existing interrupted-run `--resume`.

## 6. Draft gates

| Gate | Requirement |
|---|---|
| **S77-1 coverage** | All original 120 test files remain discoverable and every one of the 1208 named baseline (file, test) pairs executes exactly once in a fresh run; ≥ 1208 OK plus new tests, 0 failures, 0 skipped, 0 resumed results. |
| **S77-2 time** | Primary forced-compilation run at 8 workers ≤ **600 s**; margin goal ≤ **570 s**. Unchanged default rerun ≤ **550 s** (existing warm target). One confirmation run is allowed only under the pre-existing noise policy, and both results are recorded. |
| **S77-3 work** | Primary run total compile + run ≤ **4800 worker-s** including new tests. The first run after a broad edit is reported separately against the same 600 s target and 660 s limit; any miss is recorded as unmet, not exempted. |
| **S77-4 identity** | 0 unexplained differences in `tools/compare_test_logs.nim` against the Slice 76 baseline, using normalization rules declared before the build. Optimized and `-d:cgReferenceKernels` builds: 0 differing bits. |
| **S77-5 world** | f64 and f32 scenes through `step()`, `stepParallel()` (1 and 4 workers) and `tryStep()` match the 288-row `tests/slice71_reference.tsv` where applicable and new Slice 73–76 reference traces; ARC = ORC; 0 steady-state allocations where the existing benchmark requires 0. |
| **S77-6 cache safety** | 0 stale binary hits across the adversarial sweep in §7. Unchanged rerun reuses **120/120** original files, including the six previously uncacheable Slice 74 files, and still executes every test. |
| **S77-7 diagnostics** | For each mutated key group, diagnostics name that group exactly; unchanged runs report no changed groups. Diagnostic output contains 0 secret or environment-variable values. |
| **S77-8 targeted savings** | Runner self-tests (Slices 59, 69, 71) together ≤ **300 worker-s** (now 499.7 s); `test_slice71_test_throughput` ≤ **126.3 worker-s** (half of 252.6 s), with its original ≤ 90 s goal retained as stretch for OQ-S71-6. Fluid families (Slices 66, 68, 70, 73, 75) execution ≤ **1780 worker-s**, about 20 % below 2224.6 s. |
| **S77-9 new-test cost** | New Slice 77 tests use ≤ **60 worker-s** total. |
| **S77-10 scheduling and modes** | Simulated and recorded schedule never exceeds the requested worker count; scheduling loss (wall − Σ/8) ≤ **20 s**. Serial, debug, fast, custom flags, `--only`, `--no-shards`, `--resume`, `--rebuild` and `--no-binary-cache` preserve their results. |
| **S77-11 packaging** | Local `nimble install` and all 3 `nimble verify_pkg` modes pass; changed widgets validate; 0 duplicate implementations. |

These are draft targets. If Cycle 305 probes show that a targeted sub-goal is unrealistic, redistribute savings among sub-goals **before** freezing in Cycle 306; do not raise the 600 s or 660 s limits.

## 7. End-to-end and adversarial test plan

**End-to-end.** Add `tests/test_slice77_suite_throughput.nim`, discovered automatically by default `nimble test`. Prefer extending existing shared fixtures over building another copy of the runner.

1. In a temporary project, compile and run small tests importing the real engine: a rigid stack, a PBF/mooring scene, an Eulerian two-way scene, a free-surface tank with walls, and a hydroelastic contact, in f32 and f64.
2. Advance each through `step()`, `stepParallel(T1)`, `stepParallel(T4)` and `tryStep()`. Check world hashes and snapshot round trips. Inject a non-finite value and confirm the same fault and rollback as the reference kernels.
3. Run the temporary suite again unchanged: binaries are reused, execution counters increase, and logs match.
4. Edit `world.nim` or an included subsystem in the copy and confirm every dependent test recompiles and shows the edited behavior, while an independent test remains a hit.
5. Interrupt a run, resume it, and verify the union equals the full run.

**Adversarial sweep.**

- Cache inputs: edit test source, direct import, transitive import, include, widget source, example, benchmark, per-test `.nims`, root config, flags and each tracked environment variable. Include edits that preserve size and restore modification time.
- Resolution: add and remove shadowing modules beside the importing file and earlier on the search path; change symlink targets and parent-directory links; use macro-generated imports and unknown roots. Expected: rebuild or conservative fallback.
- Corruption and interruption: truncated or legacy metadata, altered binary bytes, altered saved compile log, failed recompilation, edits during compilation, and SIGINT during publication. None may yield a pass from stale state.
- Shared runner fixture: corrupt or replace the shared runner binary; it must be rejected and rebuilt. Two concurrent fixture projects must not observe each other's files.
- Failures: inject assertion failure, crash, timeout, missing output, duplicate shard output and an extra test into both fresh and reused binaries. Every case must fail.
- Numeric boundaries: empty and 1-cell fluid grids, periodic and open boundaries, masks that change between steps, NaN and ±Inf, signed zero, and f32/f64 pairs. Compare reference and optimized bits.
- Scheduling: worker counts 1, 2, 4 and 8; timings that are missing, zero, negative, NaN, infinite or huge; one indivisible long test; stale shard manifests. Every test runs exactly once.
- Budget boundaries: 550, 570, 600 and 660 s and values just above; strict mode must still fail above 660 s.
- Run the small combinatorial core across workers with shared immutable builds to stay within S77-9.

Finish with the S77-2 full runs through `publish.sh run-locked`, and package verification. Do not run benchmarks beside a locked suite run.

## 8. New open questions

- **OQ-S77-1:** Which functions now dominate Slices 73 and 75 free-surface tests, and how much of their time is rollback backup and wetness scanning?
- **OQ-S77-2:** How much of the 499.7 s of runner self-tests is compilation of fixtures, hashing, toolchain detection and waiting? Measure before changing the fixtures.
- **OQ-S77-3:** Can replacing included `world_*.nim` files with separate modules, or Nim `--ic:on`, reduce compilation without changing initialization, public API or bits?
- **OQ-S77-4:** Can per-file import-resolution guards replace the global module inventory safely, including macro imports and configuration-defined search paths?
- **OQ-S77-5:** What acceptance rule should apply to the first full run after a broad edit (OQ-S71-7), which took 1730.4 s and 1903.0 s in Slices 74 and 75?
- **OQ-S77-6:** Should future slices have a per-slice added-work allowance, given that the 32 files added since Slice 71 account for 1382.7 worker-s? Any such rule needs Ben's agreement if it limits test coverage.
- Carry-over: OQ-S71-6, OQ-S71-7, OQ-S71-8, OQ-S75-6, OQ-S76-9, OQ-S76-10.

## 9. Plan for Cycle 305 (Slot 1)

1. Profile one f64 and one f32 free-surface test and one Slice 68 test, sequentially and outside other locked runs.
2. Measure nested runner startup, hashing and fixture compilation in an isolated copied project.
3. Try one exact runtime optimization and one fixture/hashing improvement with alternating paired runs.
4. Probe compiler options on `test_slice22` and one optimized world test in isolated caches.
5. Replay the recorded schedule with alternative shard priorities and write a combined projection before the Cycle 306 freeze.
