# 273 — Slice 69 Research: Test-Suite Wall-Time Budget

*Cycle 272 (Slot 0) — Build Slice 69, odd Hardening/Usability/Performance/External Validation track. Base: main at 76d82e8. Nim 2.4.4.*

## 1. Question and why this was chosen

**Question:** How can the default full `nimble test` on the 8-core box return to roughly 8–10 minutes of wall time, and stay there under an automatic time-budget gate, while running every existing test with all runtime checks enabled?

This addresses OQ-S68-14 and Ben's top concern (approved 2026-12-27): long test runs interrupt nightly pushes and builds. The parallel runner shipped in Slice 59 at 60 files / 887 OK / 473.4 s. The latest full run is 82 files / 1053 OK / 928.7 s, a 96.2 % increase in wall time. Backlog items 0–7 are done. OQ-S68-11 (closed grid walls as rigid colliders) and OQ-S68-12 (voxel-volume buoyancy bias) are physics changes that need their own solver design and gates. OQ-S68-11 will not be folded in as a secondary item: reaching 10 minutes is already uncertain from the data below. Both remain queued.

## 2. Measured data

### 2.1 Latest full run

Source: `build/test_runs/current/summary.json`, `results.tsv` and the per-file logs. Run on 2026-12-29, 05:03:54–05:19:23 EST, 8 workers. `build/test_runs/timings.tsv` matches all 82 recorded durations. This wake did **not** rerun the full suite; another agent's workload was using several cores.

- 928.7 s wall; 82 files; 1053 [OK]; 0 failures. `tests/expected_ok.tsv` also lists 82 files and 1053 OK.
- Sum of per-file times: **7156.3 s**. Median file: 40.0 s. Lower bound = max(longest file, Σ/8) = max(533.1, **894.5**) = 894.5 s.
- Simulating LPT with the recorded times gives 895.2 s at 8 workers (1193.3 s at 6, 1789.8 s at 4). Even a hypothetical 16 or more workers could not beat the longest file, 533.1 s.
- Worker utilization: 7156.3 / (8 × 928.7) = **96.3 %**. All eight workers were busy for about 881.5 s. The last file to finish was `test_simd_and_thin_shell_ccd` (50.6 s, started at 878.1 s and ended at 928.7 s).
- The top 10 files account for 3483.2 s (48.7 %). 16 files took at least 120 s (sum 4476.9 s).
- The eight Slice 68 files recorded in this run took 88.5–144.0 s, summing to 863.2 s. Note 272 and OQ-S68-14 mention 142–197 s; that range does not match this final run's results file. The run used here is the final successful one. Slice 68 is only part of the problem: the five slowest files are Slice 57, 15, 65, 14 and 28.

**The suite is limited by total throughput, not by scheduling or by the single longest file.** Note 235 reached the same conclusion at Slice 59.

### 2.2 Compile versus run

The runner stores only one combined duration per file. The split below is reconstructed from artifact modification times: the runner relinks `build/tests/<name>` at the end of compilation, and the log `build/test_runs/current/<name>.log` is last written when the test ends. Run time ≈ log mtime − binary mtime; compile time ≈ recorded total − run time. Start time ≈ log mtime − recorded total.

Check on this reconstruction: all 82 files fall within the run window; the first eight starts are within 0.1 s of the run start; the last file ends at 928.7 s, matching the recorded wall time. Still, these are estimates, accurate to roughly the 0.1 s rounding of the recorded durations plus small process overhead.

| File | Total s | Compile s | Run s | OK | Build mode |
|---|---:|---:|---:|---:|---|
| `test_slice57_snapshot_subsystems` | 533.1 | 80.0 | 453.1 | 14 | speed |
| `test_slice15_multiphysics_morton` | 513.7 | 8.0 | 505.7 | 11 | default debug |
| `test_slice65_snapshot_wave4` | 481.9 | 22.6 | 459.3 | 20 | default debug |
| `test_slice14_pbf_fluid` | 427.7 | 22.5 | 405.2 | 10 | default debug |
| `test_slice28` | 361.2 | 10.0 | 351.2 | 20 | default debug |
| `test_slice56_mooring_cables` | 320.5 | 89.2 | 231.3 | 32 | speed |
| `test_slice40_cosserat_rods` | 256.0 | 18.9 | 237.1 | 8 | default debug |
| `test_slice66_eulerian_sweep64` | 207.9 | 3.8 | 204.1 | 1 | speed |
| `test_slice62_stream_function_waves` | 196.4 | 21.5 | 174.9 | 13 | default debug |
| `test_slice24` | 184.8 | 24.2 | 160.6 | 22 | default debug |

- All 82 files: **1879.6 s compiling (26.3 %)** and **5276.7 s running (73.7 %)**. Top 10: 300.7 s compiling and 3182.5 s running.
- This was a partially warm run: some earlier builds had already populated the caches. Compilation differs widely between files depending on what changed.
- **18 files already compile with `--opt:speed`** through their per-test `tests/test_*.nims` files (slices 56, 57, 66, 67, 68). They contribute 2745.7 s (807.4 s compile + 1938.3 s run). The other **64 files** use the default debug build and contribute 4410.6 s (1072.2 s compile + 3338.4 s run).
- The 34 files under 30 s contribute 541.6 s total (447.4 s compile + 94.2 s run), 7.6 % of all work. The 17 files under 15 s contribute only 149.1 s.

### 2.3 What the bounds imply

To reach 600 s at 8 workers, summed work must be at most 4800 s: a reduction of at least **2356.3 s (32.9 %)**. For 480 s, summed work must be at most 3840 s, a **46.3 %** reduction.

Hypothetical LPT simulations using the recorded data (not measurements):

| Scenario | Simulated wall at 8 workers |
|---|---:|
| Current recorded times | 895.2 s |
| Split every file above 120 s into ≤120 s pieces, adding 5 s per extra piece | 918.4 s (31 extra jobs) |
| Eliminate all compilation, keep all execution | 660.2 s |
| Optimize the 64 debug files: compiler cost ×1.5, their execution ÷3 | 685.0 s |
| Same, compiler cost ×2, execution ÷4 | 717.4 s |
| Same, compiler cost ×2, execution ÷2 | 824.9 s |
| All files: compile unchanged, execution ÷2 (hypothetical) | 570.6 s |

Splitting files does not remove total work. Optimizing only the currently unoptimized files may also be insufficient under the illustrative ratios above. The slice therefore needs a combination: selective optimization, cheaper optimized compilation, reduced repeated compilation, and removal of internal hotspots in files that are already optimized.

### 2.4 Duplication across nimcache directories

Hashing the generated `.c` files in the 82 per-test caches under `build/nimcache/` found 7870 files (1,833,673,095 bytes) and 5539 distinct contents (1,767,100,556 bytes). Only about 3.6 % of generated C bytes are exact duplicates. All 69 generated `nim_physics/dynamics/world.nim.c` outputs differed from one another; Nim generates program-specific code depending on what each test uses. A content-exact shared C cache would therefore save little between different test files. This does not rule out merging files, which the hashing did not measure.

### 2.5 Targeted probe

Source: `build/cycle272_probe/` (first two variants in `results_first.json`; remaining variants in `results.json`). One medium-sized file, `test_slice30`, was built sequentially at `nice -n 10` with `--parallelBuild:1` in isolated caches on the shared box (load averages at the start of builds ranged from 5.41 to 7.5). Single run per variant; these are indicative only.

| Variant | Cold compile s | Run s | Immediate warm recompile s | Result |
|---|---:|---:|---:|---|
| Default debug | 18.13 | 30.00 | 8.10 | 8 OK, 0 failed; identical to the recorded full-run log |
| `--opt:speed` plus blanket `--checks:on --assertions:on --stackTrace:on --lineTrace:on` | 131.35 | 8.37 | 6.13 | **4 OK, 4 failed**, exit 1 |
| Plain `--opt:speed` (existing `--fast` flags) | 70.53 | 7.24 | 6.13 | 8 OK, 0 failed; entire log byte-identical to debug |

- Plain `--opt:speed` made execution 4.14× faster. With warm compilation, debug totaled 38.10 s and optimized totaled 13.37 s. Cold optimized compilation was 3.89× the debug cold compile, so a cold optimized build was slower overall (77.77 s versus 48.13 s). Optimization pays off mainly when incremental caches are reused. The immediate warm recompile changes no source, so it is a best case.
- The four failures with blanket `--checks:on` were f32 cases (WSGG-2, SPEC-1, SPEC-2, COUPLED-1), all raising `FloatOverflowDefect` through `view_factors.nim: refreshDynamicRadiativeEnclosure`. The plain optimized build passed. Nim's `--checks:on` enables NaN/Inf checks that the default debug build does not use (`/home/box/.local/nim/compiler/options.nim`, `ChecksOptions` versus `DefaultOptions`). This confounds the first optimized probe's timing, so its durations should not be treated as a clean optimization measurement. The other two planned variants with that flag were cancelled after this was found.
- Warm compilation still costs about 6–8 s for this file even when nothing changed, which is mostly fixed work before execution.
- Sharding feasibility: the same debug binary was invoked twice with alternating exact test names (four each). Both invocations exited 0 and emitted exactly their assigned tests, eight in the disjoint union. They took **1.72 s and 26.70 s**, showing that round-robin assignment is unbalanced; partition by measured per-test duration. The probes did not measure unittest overhead separately; the smallest recorded files spent only about 0.0–0.3 s in execution, so unittest reporting itself is not a meaningful target.

Not measured in this wake: performance of the top ten files under newly changed flags, and the cost of line tracing alone. Those are Cycle 273 tasks.

### 2.6 Prior evidence in the vault

- Note 235: under default `--parallelBuild`, the opt8 experiment was stopped after 36/59 files; load average reached 37.13. With 8 workers and `--parallelBuild:1`, debug took 579.8 s. Of those 36 optimized files, 35 logs were byte-identical; the remaining difference in `test_slice43_ccd_and_scaling` was a timing line. All physics numbers matched.
- `--fast` (`--opt:speed`) has remained opt-in since then, pending a measurement without oversubscription.
- The historical opt8 log and debug data were not used as a speed comparison here because opt8 was oversubscribed.

## 3. Cited research

1. R. L. Graham, "Bounds on Multiprocessing Timing Anomalies", *SIAM Journal on Applied Mathematics* 17(2), March 1969. https://people.irisa.fr/Sophie.Pinchinat/AA/Graham1969SIAM.pdf — the decreasing-length list schedule has the bound 4/3 − 1/(3n), which the paper shows is best possible. For 8 workers this is 31/24 ≈ 1.292. The paper also shows scheduling anomalies: increasing resources or decreasing task lengths can increase finishing time. Our measured wall is within 3.9 % of the simple lower bound, so reordering jobs has little room left.
2. Nim Compiler User Guide. https://nim-lang.org/docs/nimc.html — describes `--nimcache`, `--forceBuild`, `--parallelBuild:0|1|…` (0 = auto-detect), and `--opt:none|speed|size`. The default is a debug build. `--stackTrace` and `--lineTrace` are on by default; `-d:release` and `-d:danger` turn both off. `danger` turns off all runtime checks. By default, Nim's generated C directory uses different suffixes for release and debug builds.
3. Local installed Nim 2.4.4 configuration, `/home/box/.local/nim/config/nim.cfg`: GCC speed mode is `-O3 -fno-ident -fno-math-errno`; the release define disables stack and line tracing. The project's root `config.nims` adds `-ffp-contract=off`.
4. Bazel test encyclopedia. https://bazel.build/reference/test-encyclopedia — a sharded test is launched once per shard with `TEST_TOTAL_SHARDS` and `TEST_SHARD_INDEX`; a runner must signal support through `TEST_SHARD_STATUS_FILE`. Bazel also separates size-based timeouts from correctness results. Bazel common test definitions, https://bazel.build/reference/be/common-definitions — notes that if a runner does not support sharding, every shard will most likely run every test.
5. pytest-xdist distribution. https://pytest-xdist.readthedocs.io/en/stable/distribution.html — the default `load` mode sends pending tests to any available worker; `loadscope`, `loadfile` and `loadgroup` keep related tests together because shared fixtures are expensive; `worksteal` reassigns work when durations differ greatly; `-n 0` disables parallel workers.
6. Go command documentation, https://raw.githubusercontent.com/golang/go/master/src/cmd/go/alldocs.go — `-parallel n` limits parallel test functions within one test binary, defaults to GOMAXPROCS, and warns that values above GOMAXPROCS may degrade performance through CPU contention. Several Nim tests here start their own T4/T8 thread pools, which explains why keeping the outer pool at 8 workers and `--parallelBuild:1` matters.
7. Nim `std/unittest`. https://nim-lang.org/docs/unittest.html — a test binary accepts test names, `suite::` selectors and a single-`*` glob on its command line. The current runner passes no arguments to test binaries. Not every test file mentions `unittest` directly (some import or include shared gate modules), so sharding must be opt-in per file.
8. ccache manual. https://ccache.dev/manual/latest.html — ccache reuses previous compilations based on inputs and compiler options; differences in input content or options prevent reuse. ccache is not installed on this box.

## 4. Cartograph search

Links were already present: `.cartograph/departments` and `.cartograph/library`. The only department is **woodworking**, which is unrelated; its doctor was not needed.

Searched all 171 `widget.json` files for test runner, parallel test, LPT, shard, time budget, timing, benchmark, worker/thread pool, scheduler, compile, cache, unittest and bin packing.

| Widget | Fit |
|---|---|
| `universal-parallel-test-runner-nim` v1.0.0 (extracted in Slice 59) | **Primary fit.** Already installed and live-imported by `tools/run_tests.nim`; installed `src/` is identical to the library. Provides `lptOrder`, `simulateMakespan`, `grahamLptBound`, log parsing, verdicts, resume keys and TSV codecs. It has no compile/run split, shard partition or time-budget evaluation. Extend this widget rather than creating a duplicate runner. |
| `universal-bench-stats-nim` v1.0.0 | **Good secondary fit.** Installed; `src/` matches the library. `computeBenchStats` and `percentileSorted` provide median, IQR, MAD and percentiles for noisy timing history. Use it from `tools/run_tests.nim`; widgets must not import other widgets, so the runner widget should receive computed thresholds as parameters. |
| `universal-fork-join-pool-nim` v1.3.0 | **Poor fit for the runner.** In-process thread pool for parallel loops. The runner needs separate compiled test processes. Relevant only as a source of nested CPU contention. |
| `modeling-cutlist-nest-python` | **No fit.** Matched bin packing, but is Python and cuts material layouts. |
| Graph/hypergraph coloring widgets | **No fit.** Matched generic scheduling terms; they color graphs. |

No widget for test sharding or time-budget regression gates was found. Plan: add pure shard-coverage and budget functions to the installed runner widget in `cg/`, validate and check in through the normal cg-widget flow, and import from that widget. No Cartograph production deployment, release or merge.

## 5. Draft design

### D1. Instrument first
`tools/run_tests.nim` already compiles and runs as separate processes. Record start offset, compile seconds, run seconds, exit status and effective flags in a separate `build/test_runs/current/phases.tsv`, keeping the existing `results.tsv` format readable. Add these fields and load averages to a rolling, mode-separated history. Optionally record per-test timestamps as output lines arrive, without changing the test logs. Store scheduling timings separately for debug and optimized modes.

### D2. Per-file optimization with all checks on
Choose flags per original file from Cycle 273 measurements. Candidate flags:
`--opt:speed --stackTrace:on --lineTrace:on`.
**Do not add a blanket `--checks:on`.** In the installed Nim 2.4.4, `compiler/options.nim` defines `ChecksOptions` to include NaN and Inf checks, whereas `DefaultOptions` does not; the Nim manual states that `floatChecks` are off by default. Blanket `--checks:on` therefore changes behavior (see §2.5). Plain `--opt:speed` retains the default bounds, range, field, object and overflow checks and assertions. If explicit check flags are wanted, enable only object, field, range, bounds and overflow checks plus assertions, preserving any module-local floating-point pragmas.
Compare against intermediate GCC optimization (`passC` with `-O1` or `-O2`) where compile cost dominates. Keep default debug for files where optimization increases total compile + run time.

- Do not use `-d:danger`, `--checks:off`, or `--assertions:off`. Prefer not to define `release`: `tests/test_slice43_ccd_and_scaling.nim` and `tests/test_simd_and_thin_shell_ccd.nim` change scenarios or limits when `release` is defined. Avoid `-ffast-math`; keep `-ffp-contract=off`.
- Keep stack and line tracing on in the default. If Cycle 273 shows a large gain from disabling only line tracing, record it as a separate decision at freeze; do not assume it.
- Add `--debug` to force the current unoptimized debug build for root-cause investigation, preserving existing per-file allocation-stat defines. Keep `--fast` accepted as a compatibility alias or as the existing force-optimized option.
- Put each flag variant in its own nimcache (or retain one stable default set) so switching modes does not repeatedly invalidate caches.
- Compare physics output byte for byte against debug. Only a predeclared list of timing-only log fields may be normalized.

### D3. Reduce work in already optimized files
Profile the hottest optimized files (`test_slice57`, `test_slice56`, Slice 66 and 68) and the hottest newly optimized files. If an engine hotspot is found, improve the implementation while preserving bitwise results. Within a test, reuse an identical computed result only if every original assertion still runs and the tests are independent; such reuse is optional and must be reviewed. Do not reduce grid sizes, step counts, seeds, precision variants or sweep ranges. This overrides the "smaller grids" suggestion in Note 272's OQ-S68-14.

### D4. Compilation reuse
- Keep separate nimcache directories per file; they provide isolation and resumable, race-free builds.
- Do not introduce one shared writable nimcache: concurrent Nim builds of different programs could overwrite each other's generated C, and §2.4 shows little exact duplication.
- Retain existing per-file incremental caches. If a compiler or flag changes, use a separate cache keyed by that mode.
- Treat merging tiny files as a low-priority experiment. Preserve each original `tests/test_*.nim` file and its ability to run standalone; an optional combined binary must preserve isolation, per-file attribution and resume behavior. Even eliminating all 34 sub-30-second files could save at most about 541.6 / 8 ≈ 67.7 s.
- Keep `--parallelBuild:max(1, cores div jobs)` and 8 workers by default.

### D5. Sharding: compile once, run partitions
Keep all 82 original files. Add an explicit shard manifest for selected unittest files. The runner compiles the file once, then schedules each shard as an independent job in the same LPT pool by passing exact test names to the same binary. This avoids duplicating compilation.

- Partition tests by measured duration using LPT; keep dependent setup/teardown groups and shared fixtures together.
- Shard only when it improves predicted wall time: mainly if, after other optimizations, a file approaches or exceeds Σ/8, or to reduce the final tail. The current tail beyond the lower bound is about 34 s.
- For a single very long test (for example `test_slice66_eulerian_sweep64`, one OK entry), an internal partition would need explicit support. Leave such files intact unless needed.
- Store a baseline inventory of test names. Every discovered test must belong to exactly one shard; a newly added test automatically runs (assign unassigned tests to a deterministic shard) and is reported for baseline update. If a binary does not honor filters, duplicate results fail the run.
- `--only:<file>` runs every shard of each matching original file. In serial mode (`-j:1`, `nimble test_serial`) run each original file once without sharding, in the existing order, with live output.
- Resume records each shard separately. The resume key must include the effective compiler flags, compiler version, optimization mode and shard manifest, in addition to current inputs. The present `computeKey` does not include flags; changing flags between runs is therefore a latent resume risk.

### D6. Time-budget regression gate
- Add a tracked `tests/time_budget.tsv` holding reference compile + run time per original file, summed across its shards, plus the full-suite budget. Change it only through an explicit `--update-time-budget` after a successful full run; never ratchet it automatically on a failing or noisy run.
- Per-file regression: current time > max(1.5 × baseline, baseline + 20 s). Use the maximum of the absolute and relative margins so short files do not trigger on noise. New files above 120 s produce a warning asking the author to inspect them; this is not a reason to drop tests.
- Full-suite regression: wall > 600 s, or wall > 1.2 × the accepted baseline, whichever is stricter after the new target is met.
- Enforce only on fresh, complete runs at the default 8 workers. `--only`, `--debug`, serial and resumed runs print timings but do not enforce the full-suite budget.
- Separate correctness from timing noise. By default, budget violations print `BUDGET` warnings and write a budget report, so contention on the shared box does not block a correct nightly push. `--budget:strict` exits nonzero on budget violations; every build slice's acceptance run uses strict mode. A suspected noisy violation must be confirmed by one repeat of the affected run or files before changing the baseline. Correctness failures always fail.
- Tests of the gate itself use synthetic timing tables, not sleeps.

### D7. Target
**Acceptance: ≤ 600 s wall (10 min)** for the full default suite on 8 workers, with 480 s (8 min) as a stretch goal. Measure a normal incremental full run comparable to the 928.7 s baseline, and separately report a cold-cache run if time permits; do not compare a fully warm result against a cold baseline or vice versa without saying so. If Cycle 273 shows that 600 s cannot be reached without weakening tests, freeze an explicit revised threshold and remaining work in Cycle 274 before building. Do not silently relax the gate after the build.

## 6. Draft gates

- **S69-1 — Coverage:** a fresh full default run discovers and runs all 82 existing `tests/test_*.nim` files (plus any new ones), reports **≥ 1053 OK and 0 failures**, with exit 0. Every original file meets its own `expected_ok.tsv` count. The multiset of original test names per file is preserved exactly across shards: no missing, duplicated or skipped tests.
- **S69-2 — Wall time:** default full suite, 8 workers, ≤ 600 s wall (stretch ≤ 480 s). Report load average, cache state and compile/run totals. Per-file compile and run timings are recorded for every file and their sum matches the file total within 0.2 s.
- **S69-3 — Numeric identity:** for every file whose flags or implementation changed, physics output is byte-identical to the baseline debug/current output, after removing only predeclared timing fields. Both f64 and f32 are covered.
- **S69-4 — Checks remain enabled and unchanged:** Default IEEE floating-point behavior is preserved. End-to-end probes compiled with the new default flags still catch an out-of-bounds access, integer overflow, failed `check`, failed `assert` and failed `doAssert`, and the runner exits nonzero.
- **S69-5 — Shard correctness:** synthetic and end-to-end tests cover missing shards, duplicate shards, a crashing shard, a newly added test, an unsupported non-unittest file, and `--only`. Each faulty partition fails or executes the new test, as specified in D5.
- **S69-6 — Budget gate:** synthetic histories show that a per-file regression, a new slow file and a full-suite overrun are detected; noise within margins is not. Partial, serial and resumed runs do not trigger the full-suite gate. Strict and default reporting modes behave as specified. The tracked budget never changes automatically.
- **S69-7 — Serial option:** `nimble test_serial` and `-j:1` still run every selected original test once, with live output and the same verdict. Verify through the existing end-to-end runner tests plus at least two real files, without requiring a multi-hour full serial run.
- **S69-8 — Resume:** interrupting a sharded run and rerunning with `--resume` reuses only completed successful jobs or shards and runs the rest. Changing source, flags, optimization mode or shard manifest invalidates reuse. Existing S59-5 remains passing.
- **S69-9 — No weakened tests:** review the diff to confirm no test, assertion, tolerance, seed, grid, step count or precision case was removed or relaxed, and no default run skips tests. `nimble verify_pkg` and a local nimble install remain green.
- **S69-10 — Runner end-to-end integration:** run `tools/run_tests.nim` end to end on a temporary project and on real physics files through their `step()` paths, across worker counts 1, 2, 4 and 8, with an adversarial sweep over timing values (zero, missing, NaN/negative baseline entries handled explicitly, ties).

## 7. Plan for Cycles 273 and 274

**Cycle 273 (Slot 1) — probe/prototype**
1. Add an instrumented prototype runner or wrapper in an isolated build directory; do not overwrite `build/test_runs/current/`.
2. On the top slow files, measure cold and warm compile and run times for current flags, `--opt:speed` with all checks and traces, and an intermediate C optimization level. Include at least `test_slice15`, `test_slice65`, `test_slice14`, `test_slice28`, `test_slice40`, and already optimized `test_slice57` and one Slice 68 file. Record per-test durations.
3. Profile the hottest already optimized file to determine whether engine-level improvements are available.
4. Prototype compile-once filtering for `test_slice15` and `test_slice57`; verify exact union of test output. Measure the overhead of unittest filtering.
5. Try one small merged pair and one shared-cache experiment only if the above leaves a gap; decide whether either is worthwhile.
6. Feed measured ratios into the LPT simulator and report whether 600 s is feasible.

**Cycle 274 (Slot 2) — spec freeze**
Freeze D1–D7 and gates S69-1..10: per-file flag manifest, shard manifest schema, budget thresholds and noise policy, CLI options, resume-key contents, normalization list for timing lines, target wall time, widget changes, and the named test inventory baseline. Build and run the full acceptance suite in Cycle 275.
