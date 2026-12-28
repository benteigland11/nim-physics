# Note 234 — Cycle 233 (Slot 1 — Build Slice 59 Research Part B, Odd Hardening Track): Parallel Runner Prototype & First Idle-Box Measurements

- **Cycle:** 233 (Slot 1). 233 mod 4 = 1. Build is Cycle 235.
- **Date:** 2026-12-27
- **Prototype:** `vault/prototypes/cycle233_run_tests.nim`, compiled to `build/tools/run_tests` with `-d:release`. Experiment driver: `build/s59_experiments.sh` (untracked; outputs in `build/s59_exp/` and `build/test_runs/<tag>/`).
- The box was idle at the start (load average 0.27; the e4fa913 verification run had finished). Nothing pushed; no messages sent; `.cartograph/library/` not edited.

## 1. Prototype runner (what it does)
- CLI flags: `-j:N` (default `min(countProcessors(), 8)`), `--tag`, `--flags`, `--only:<substr>`, `--resume` and `--timeout:SEC`.
- Writes a manifest of `tests/test_*.nim`. Each file runs as `/bin/sh -c "nim c -r --hints:off --path:src <flags> --nimcache:build/nimcache_<tag>/<name> -o:build/tests_<tag>/<name> <file> > <log> 2>&1"` through `startProcess` with a 100 ms poll loop.
- Appends each result to `results.tsv` (`name exit seconds ok failed`) and writes per-file timings to `build/test_runs/timings.tsv`. The next run uses those timings for LPT ordering; files with no timing go first.
- Final verdict covers every manifest entry. A failure prints the last 15 log lines. Exit code is 1 on any failure.
- **Resume key:** `git rev-parse HEAD` plus a hash of `git status --porcelain` and `git diff` limited to `src tests cg nim_physics.nimble config.nims`. `--resume` reuses passing rows only when the key matches.

## 2. Functional probes (temporary files, deleted after the probe)
| probe | result |
|---|---|
| unittest file with one `check 1 == 2` | FAIL, exit=1 ok=1 failed=1, log tail shows `Check failed: 1 == 2` |
| file that sends itself SIGSEGV | FAIL, exit=1, log tail shows `SIGSEGV: Illegal storage access` |
| `--only:test_smoke` then the same with `--resume` | first run: 12 OK, 3.6 s; resume: "1 reused, 0 to run", exit 0 |
Runner exit code was 1 for the failure probes and 0 for the passing ones.

## 3. Full suite, 8 workers, debug flags (same as today's `nimble test`), fresh nimcache, alphabetical order (no timings yet)
- 20:13:03 → 20:26:09 EST: **wall 786.4 s (13.1 min)**. 59/59 files exited 0, **880 [OK], 0 [FAILED]**, which is the same total as Note 232's 5-worker run.
- Summed per-file wall: 4600.7 s, compared with 3995 s at 5 workers. With 8 workers on 8 cores, every file runs slower.
- Slowest: slice15 564.4 s, slice14 485.4 s, slice28 396.9 s, slice57 391.1 s, slice40 279.8 s.
- Peak total RSS of compiles plus test binaries (5 s sampling): **3.96 GB**. Largest single process: 697 MB. 8 workers fit easily in 15 GiB.
- **Bug found:** the runner's "0 [OK] means failure" rule flagged `test_compound_and_inertia` and `test_slice38_vibro_pbe_shields`. Both exit 0 and do not use std/unittest; they print `PASS` lines and `ALL ... GATES PASSED`. **Fix for the spec:** store a baseline `expected_ok.tsv` (per-file OK count from the last full green run). Fail when the count drops below baseline or there is any `[FAILED]`/nonzero exit. Accept and report increases. Non-unittest files have a baseline of 0, and the gate for them is exit code 0.

## 4. `--opt:speed` with all runtime checks on (8 workers, LPT from the run above). **Partial: still running at the end of this wake.**
- At 20:36:25 EST (10.3 min in), 18 files had passed. Partial durations include: slice56 455.5 s (debug run: 273.7 s), slice15 278.1 s (564.4), slice14 272.4 s (485.4), slice24 215.7 s, slice21 196.3 s.
- Early reading: runtime-heavy files roughly halve, but files whose time is mostly compilation get slower (C `-O3` compile of large translation units). Under LPT these all start at once, so there is no clear wall-time win yet. Finish the measurement before concluding anything. A byte-identical diff of numeric log lines against `build/test_runs/dbg8/*.log` is still to do.
- The driver then runs a **serial `-j:1` baseline** (tag `ser1`, LPT order) that will finish after this wake. Slot 2 reads `build/s59_exp/{opt8,ser1}.{out,start,end}`.

## 5. Sharding feasibility (read from source and logs)
- slice57 and slice28 split cleanly by precision suite: `"*(float64)::"` / `"*(float32)::"` and `"*(f64)::"` / `"*(f32)::"`. Their generic `runGates[T]` / `runSlice28Suite[T]` are called at module scope, but in a shard the filtered test bodies are skipped. How much setup sits outside `test` blocks still needs measuring.
- slice15 has 3 named suites (Part A, C1, B&C2) and can split by suite.
- slice14 is a single suite with 10 tests (FLD-1..10). Splitting it needs test-name patterns and per-test timing.
- Coverage guard: union of shard `[OK]` names = baseline names from the unsharded run.

## 6. Cartograph
No new search beyond Note 233 was needed: no runner widget exists. `universal-bench-stats-nim` (summary stats) remains the candidate for the before/after timing table. Planned extraction is unchanged: `universal-parallel-test-runner-nim` (LPT queue, manifest/baseline verdict, resume key, log parser).

## 7. Slot 2 (Cycle 234) to freeze
1. Read the opt8 and ser1 results. Decide on default flags: debug unless opt is faster in wall time **and** byte-identical on numeric lines.
2. Use the `expected_ok.tsv` baseline rule (§3).
3. Decide whether to shard: at j=8, LPT wall ≈ max(longest, Σ/8) ≈ max(564, 575) s. Splitting slice15/14 lowers the max only if Σ also drops, so sharding is secondary to compile-time reuse.
4. Consider compile-once reuse: when `--resume` is used and the key matches, reuse test binaries.
5. Make it portable. `/bin/sh -c` redirection is POSIX-only (Ben tests on Windows). Use `startProcess` with `poStdErrToStdOut` and a reader thread or non-blocking drain to the log file, or `cmd /c` on Windows.
6. Exact nimble wiring: `task test` compiles `tools/run_tests.nim` and execs it; add `task test_serial`. Write the test file `tests/test_slice59_test_runner.nim`: a self-test of the scheduler, baseline and resume logic on synthetic jobs. It must not recursively run the suite.
