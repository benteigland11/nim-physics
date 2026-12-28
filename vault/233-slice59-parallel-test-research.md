# Note 233 — Cycle 232 (Slot 0 — Build Slice 59 Research, Odd Hardening Track): Parallel Default `nimble test` — Constraints, Prior Art, Runner Design

- **Cycle:** 232 (Slot 0). 232 mod 4 = 0. Build is Cycle 235 (Slot 3).
- **Date:** 2026-12-27
- **Priority:** approved by Ben 2026-12-27 (OPEN_QUESTIONS Hardening item 0). All three research wakes go to Slice 59.
- Nothing pushed; no messages sent; `.cartograph/library/` not edited. A separate verification run of `e4fa913` (in `/workspace/nim-physics-verification`) was using the box CPU during this wake, so no timing experiments ran here.

## 1. Current state (read this wake)
- `nim_physics.nimble` `task test`: sorts `tests/test_*.nim` and runs `exec "nim c -r --hints:off --path:src -o:build/tests/<name> <file>"` **one file at a time**. The first failing `exec` aborts the task, so later files never run and only one failure is reported.
- Toolchain: Nim 2.4.4, nimble v0.28.1. `nimble --help` lists `test [-c, --continue]` (keep going after a failure) but no parallel test option. Our custom `task test` replaces nimble's built-in test, so `--continue` does not apply anyway.
- `config.nims` adds `-ffp-contract=off` (Note 007: bitwise-identical floats across opt levels) and paths `src`, `.`.
- 59 test files. `grep` over `tests/` for `getTempDir`, `/tmp`, `Port(` found nothing, and no test writes shared files, so the only shared resources are **nimcache dirs and output binaries**. Default nimcache is keyed by the main file name, so files are already separated, but the runner will pass an explicit `--nimcache:build/nimcache/<name>` and `-o:build/tests/<name>`.
- Box: 8 cores (`nproc`), 15 GiB RAM.

## 2. Measured inputs (existing runs on this box; durations include compile + run)
| run | workers | files | sum of per-file wall | max file | wall |
|---|---|---|---|---|---|
| 26f2b7e verification (shared box) | 3 | 58 | 5155 s | 1292 s (slice56, under contention) | 18:45:18 → 19:22:59 (37.7 min) |
| Note 232 suite (shared box) | 5 | 59 | 3995 s | 507 s (slice15) | 19:13:07 → 19:30:00 (16.9 min) |
- Sequential baseline: Ben reports 45+ min. Slice 59 must measure a clean sequential baseline on an idle box (Slot 1).
- Slowest files (Note 232 run): slice15 507 s, slice14 412 s, slice57 391 s, slice28 347 s, slice56 266 s, slice40 248 s, slice24 163 s, slice45 157 s. The top 4 are 41% of the summed time.
- **Bound:** with m workers, wall ≥ max(longest file, Σ/m). At m = 8: Σ/8 ≈ 500 s ≈ the longest file (507 s), so roughly 8.5 min is the floor for these flags. Sharding alone cannot go below Σ/m. Going lower needs less total work per file (compile flags, §4c) as well as sharding.

## 3. Prior art
- **std/osproc `execProcesses(cmds, options, n = countProcessors(), beforeRunEvent, afterRunEvent): int`** runs commands with at most n concurrent processes and returns the highest absolute exit code (https://nim-lang.org/docs/osproc.html). It doesn't give per-command logs or timings, and the Nim stdlib is the source of truth for its behaviour. The runner will use `startProcess` + a bounded poll loop (same module) so it can keep per-file logs, durations, exit codes and crash detection.
- **std/unittest** filters tests by command-line arguments: test names, `"suite::"`, and a single `*` glob (`"fast_suite::mytest*"`). It has `JUnitOutputFormatter`, `OutputLevel` (PRINT_ALL/FAILURES/NONE) and `disableParamFiltering` (https://nim-lang.org/docs/unittest.html). **Trap:** filtering skips `test` bodies only. Code at module/suite scope outside `test` blocks still runs in every shard, and a mistyped pattern silently runs zero tests. Shards therefore need a coverage check.
- **Testament** (https://nim-lang.org/docs/testament.html) is the Nim compiler's category runner (megatest, `--skipFrom`, per-spec targets). Adopting it would mean adding spec headers to all 59 files, which is too invasive for this goal. Not adopted.
- **LPT scheduling:** longest-processing-time-first list scheduling is within 4/3 − 1/(3m) of the optimal makespan (Graham, "Bounds on multiprocessing timing anomalies", SIAM J. Appl. Math. 17(2), 1969). The sorted alphabetical order would start slice15 late; LPT with stored timings starts it first.

## 4. Candidate design (to prototype in Slot 1, freeze in Slot 2)
a. **`tools/run_tests.nim`** (compiled once by the nimble task into `build/tools/run_tests`). The `task test` becomes: compile the runner, then `exec` it with forwarded args.
   - Discovers `tests/test_*.nim` and writes a manifest (`build/test_runs/<runId>/manifest.txt`).
   - Uses a worker pool of `-j:N`, default `min(countProcessors(), 8)`, overridable with `NIM_PHYSICS_TEST_JOBS`. `-j:1` is the serial debug mode, also available as `nimble test_serial`.
   - Each job runs `nim c -r --hints:off --path:src --nimcache:build/nimcache/<name> -o:build/tests/<name> <file>`, with stdout+stderr going to `build/test_runs/<runId>/<name>.log`.
   - Jobs are ordered by LPT using `build/test_runs/timings.tsv` from the previous run; files with no timing go first.
   - Results: `results.tsv` (`name exit seconds okCount failedCount`) is appended as each job finishes, which makes resume possible.
   - Exit is nonzero if any file exits nonzero, is killed by a signal, has `[FAILED]` in its log, has 0 `[OK]` lines, or is in the manifest without a result. Every failure is listed at the end with the tail of its log. There is no fail-fast; `--fail-fast` is optional.
   - **Resume:** `--resume` reuses the latest run dir when its `runKey` matches and re-runs only files without a passing result. `runKey` = `git rev-parse HEAD` plus a digest of `git status --porcelain` and `git diff`, so a code change invalidates it. `--only:<glob>` targets a subset.
   - Optional per-test `timeout` kill with a clear "TIMEOUT" failure.
b. **Sharding the slowest files**, verified by coverage: run each shard binary with unittest filters (for example `"*(f64)::"` / `"*(f32)::"` for suites labelled by precision). Expected-name lists come from a serial reference run's `[OK]` names. The runner asserts that the union of shard `[OK]` names equals the reference and that the counts match. Compile once and run shards against the same binary. Only shard files whose suites split cleanly by label (slice57, slice24 and slice15 have labelled suites; slice14, slice28 and slice40 need a check).
c. **Lower total work without weakening tests:** evaluate compiling tests with `--opt:speed` while keeping all runtime checks on (no `-d:danger`, no `--checks:off`, assertions on). `-ffp-contract=off` should make printed numbers bit-identical, but that has to be proven by diffing every `[S..]` numeric log line and `[OK]` list between the debug and opt builds. If any line differs, keep the debug flags as default. Reported only after measurement.
d. **Memory:** cap concurrent *compiles* separately if peak RSS × workers approaches 15 GiB (measure peak RSS in Slot 1).

## 5. Cartograph search (this wake)
- `.cartograph/library/universal/`: no subprocess test-runner, job scheduler or shard widget. `universal-fork-join-pool-nim` is a thread pool for in-process work and does not fit OS-process orchestration. `universal-bench-stats-nim` is a possible fit for the before/after timing summary (check its API in Slot 1).
- Departments present: woodworking, modeling, modeling-sendcutsend-dfm-python. None covers Nim test infrastructure.
- **Extraction candidate for the build:** `universal-parallel-test-runner-nim`, a pure-Nim LPT scheduler, manifest/coverage check, `[OK]/[FAILED]` log parser and resume key, all generic over any unittest project. The project-specific CLI stays in `tools/`.

## 6. Questions for Slot 1 (Cycle 233)
1. Clean sequential baseline and idle-box parallel timings at `-j` 4/6/8 with the prototype runner, using the same 59 files and an identical `[OK]` name set.
2. `--opt:speed` with checks on: per-file runtime ratio, and a byte-identical diff of numeric log lines.
3. Shard feasibility for the top 4 files: do the suite labels split cleanly, and what does module-scope code cost per shard?
4. Peak RSS per compile/run, to choose the default `-j`.
5. Behaviour on Ctrl-C/kill: child processes reaped, partial `results.tsv` usable by `--resume`.
