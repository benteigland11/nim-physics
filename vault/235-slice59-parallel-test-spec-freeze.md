# Note 235 — Cycle 234 (Slot 2 — Build Slice 59 Pre-Flight Spec Freeze, Odd Hardening Track): Parallel Default `nimble test`

- **Cycle:** 234 (Slot 2). 234 mod 4 = 2. Build is Cycle 235 (Slot 3).
- **Date:** 2026-12-27
- Nothing pushed; no messages sent; `.cartograph/library/` not edited.

## 1. New measurements this wake (box: 8 cores, 15 GiB)
### 1a. Oversubscription found
At 20:43 EST the `--opt:speed` run (Note 234 §4) had load average **37.13** with dozens of `cc1` processes. Nim's `--parallelBuild` defaults to one C compiler per core, so 8 test jobs × up to 8 `cc1` each oversubscribed the box. That also explains the inflated summed per-file time in the Note 234 8-worker run.
- I stopped the opt8 run at 20:44 after **36/59** files (all passing; summed per-file wall 6727.9 s up to that point, versus 4600.7 s for the full debug run). Under oversubscription `--opt:speed` was clearly not faster.
- **Numeric identity, opt vs debug:** for the 36 files that finished, I diffed the logs with timing lines filtered out. **35 were byte-identical.** The one difference was `test_slice43_ccd_and_scaling`, and only in a timing line (`[SCALE-2] pool_micro: T4=15.54us T8=37.06us` vs `T4=13.84us T8=32.84us`), so every physics number matched. This agrees with `-ffp-contract=off` (Note 007).
### 1b. 8 workers + `--parallelBuild:1` + LPT order (timings from the Note 234 run), debug flags, fresh nimcache
- 20:44:26 → 20:54:06 EST: **wall 579.8 s (9.7 min)**. 59/59 files exited 0, **880 [OK], 0 [FAILED]**. The two non-unittest files were flagged again by the prototype's old 0-OK rule, which is a known false positive (Note 234 §3) and is fixed by §2c below.
- Summed per-file wall 4609.2 s. Mean load average 12.2 (sampled every 10 s), peak 27.3 at the start. The remaining load comes from tests that start their own T4/T8 thread pools.
- Slowest files: slice15 491.8 s, slice57 457.6 s, slice14 410.9 s, slice28 351.4 s, slice56 335.4 s. **Wall ≈ longest file + about 88 s of tail**, which is close to the LPT floor.
- Comparison: Note 234, 8 workers, alphabetical order, default parallelBuild: 786.4 s. The `--parallelBuild:1` + LPT combination saves **26%**.
### 1c. Serial baseline
`build/tools/run_tests -j:1 --tag:ser1` started at 20:54 EST in the background (`build/s59_exp2.sh`). It writes `build/s59_exp/ser1.{start,end,out}` and `build/test_runs/ser1/results.tsv`. If it is still running when the build wake starts, the build wake must **wait for it** (or leave it and take the "after" timing only once it ends) so the two runs don't contend.

## 2. FROZEN spec
### 2a. Files
- `tools/run_tests.nim` is the CLI. It is project-specific, about 250 lines, and imports the widget below. It is compiled by the nimble task into `build/tools/run_tests` with `-d:release --hints:off --nimcache:build/nimcache/_runner`.
- `cg/universal_parallel_test_runner_nim/` is a NEW Cartograph widget `universal-parallel-test-runner-nim`. It holds pure, I/O-free logic: `lptOrder(names, timings): seq[string]`, `parseLogCounts(text): tuple[ok, failed: int; okNames: seq[string]]`, `verdict(manifest, results, baseline): Verdict` (per-file status Pass, Fail, Crash, Missing, Regressed, plus a list of failures), `resumeKey(head, statusText, diffText): string` (FNV-1a 64) and TSV encode/decode for results, timings and baseline. It must be generic, with no nim-physics names inside it.
- `tests/expected_ok.tsv` (tracked) holds `name<TAB>okCount` from the last full green run and seeds the 880-OK baseline. The two non-unittest files are recorded as 0.
- `tests/timings_seed.tsv` (tracked) holds LPT seed timings from the 1b run. `build/test_runs/timings.tsv` overrides it once it exists, and the runner never writes tracked files unless asked with `--update-baseline`.
- `tests/test_slice59_test_runner.nim` is the self-test (§3).
### 2b. Runner behaviour
- **Discovery:** `<testsDir>/test_*.nim` sorted, written to `build/test_runs/<runId>/manifest.txt`. `--tests-dir` and `--build-dir` default to `tests` and `build`; they exist for the self-test.
- **Workers:** `-j:N`, default `min(countProcessors(), 8)`, overridden by env `NIM_PHYSICS_TEST_JOBS`. Workers are threads (`--threads:on`), each taking the next job from a lock-protected LPT queue. Each job runs `startProcess("nim", args = ["c", "-r", "--hints:off", "--path:src", "--parallelBuild:1", "--nimcache:<build>/nimcache/<name>", "-o:<build>/tests/<name>", <extra flags>, file], options = {poUsePath, poStdErrToStdOut})` and copies `outputStream` line by line into `<runDir>/<name>.log`. No `/bin/sh`, so it is portable to Windows. Per-job `--parallelBuild` = `max(1, countProcessors() div jobs)`, which gives 1 at 8 workers on 8 cores.
- **Flags:** the default matches today's `nimble test` (debug, all checks on). `--fast` adds `--opt:speed` and keeps all runtime checks; it is opt-in only until its wall time is measured without oversubscription (open question). `--flags:"..."` passes extra flags through.
- **Verdict:** a file fails if it exits nonzero, is killed or times out, has any `[FAILED]` line, has an OK count **below its baseline**, or is in the manifest with no result. A file not in the baseline must exit 0 and is reported as NEW. An OK count above baseline is reported, not failed. All failures are listed with the last 20 log lines, and the exit code is 1 if there are any. A non-unittest file (baseline 0) passes on exit 0 alone.
- **Serial mode:** `-j:1`, also available as `nimble test_serial`. It runs the same commands one after another in sorted order, with output also echoed live.
- **Resume:** `results.tsv` is appended and flushed after each job. `--resume` reuses rows that passed when `resumeKey` matches, where the key covers `git rev-parse HEAD` plus `git status --porcelain` and `git diff` over `src tests cg tools nim_physics.nimble config.nims`. Outside a git checkout the key is a hash of file mtimes and sizes under those paths. `--only:<substr>` (repeatable) selects files.
- **Interrupt:** `setControlCHook` kills running children, flushes `results.tsv`, prints "interrupted; rerun with `nimble test --resume`", and exits 130.
- **Timeout:** `--timeout:SEC` defaults to 0 (off). On timeout the child is killed and reported as TIMEOUT.
- **Summary line:** `run_tests: wall X s, files N, [OK] total, failures F`. Also write `<runDir>/summary.json`.
### 2c. nimble wiring
- `task test` creates `build/tools` and execs the runner compile. It then execs `build/tools/run_tests` with the task's extra arguments: NimScript `commandLineParams()` after the task name. Check this on nimble 0.28.1 in the build; if arguments are not forwarded, use the env-var route `NIM_PHYSICS_TEST_ARGS` and document it.
- `task test_serial`: same, with `-j:1`.
- README "Running tests" gets a short section: default parallel, `-j`, `--resume`, `test_serial`, `--only`.
### 2d. Sharding
Not in Slice 59. At 8 workers the wall is 579.8 s, while the longest file takes 491.8 s and Σ/8 = 576 s, so splitting cannot gain much without reducing total work. It is recorded as an open question together with `--fast`.

## 3. Test plan (`tests/test_slice59_test_runner.nim`, plus build gates)
- **S59-1 (widget):** `lptOrder`: unknown timings come first, then descending order, with ties broken by name. Graham bound check on a synthetic instance: simulated makespan ≤ (4/3 − 1/(3m))·OPT for m = 2, 3, 4 on brute-forced small instances (≤ 8 jobs).
- **S59-2 (widget):** `parseLogCounts` on real excerpts (OK, FAILED, suites, a non-unittest PASS line); a count of 0 is valid.
- **S59-3 (widget):** `verdict` table: pass; nonzero exit; `[FAILED]` with exit 0; crash; missing; OK below baseline; new file; OK above baseline. Each must produce the expected status and overall exit code.
- **S59-4 (e2e, real binary):** build a temp project dir with six tiny test files (pass, check-fail, SIGSEGV via `raise newException(...)`/`quit(1)` on Windows-safe paths, zero-OK non-unittest pass, a slow 2 s pass, and one listed in the baseline but deleted). Run the compiled runner with `--tests-dir/--build-dir` at `-j` 1, 2, 4 and 8. The adversarial sweep checks the same verdict set, an exit code of 1 every time, and every failure named in the output.
- **S59-5 (e2e resume):** in the temp project, run, then kill the runner after the first result (`--timeout` on a slow file, or stop the process), then `--resume`: the passing file is not rerun (its log mtime is unchanged), the remaining files run, and the final verdict equals that of a fresh run. Changing a file (which changes the key) makes everything rerun.
- **S59-6 (e2e interrupt):** run the runner as a child process, send SIGINT on POSIX, and check exit 130, no orphan children (`kill -0` on the recorded child PIDs fails), and a usable `results.tsv`.
- **Build gate (real suite):** `nimble test` (new default) over all 60 files (59 + slice59) with **every file at or above `expected_ok.tsv` and total [OK] ≥ 880 + new**, 0 FAILED, exit 0. Record the wall time against the serial `ser1` baseline and the 8-worker runs in this note. Also run `nimble test_serial --only:test_smoke` and `nimble verify_pkg`, and keep `nimble install` green (`tools/` is not part of the installed package; check `installDirs`).
- **Self-test recursion guard:** S59-4..6 only ever point the runner at a temp `--tests-dir`, never at `tests/`.

## 4. Cartograph
- Reuse: none fits (Note 233 §5). Extract: `universal-parallel-test-runner-nim` (§2a) via `cartograph create`, with tests and an example, then `cartograph validate` and `cartograph checkin` only if it passes. Install into `cg/` and import it from `tools/run_tests.nim` (no copy).
- Update the packaging-ledger test (`test_slice39_packaging_and_dedup.nim`) if it counts widgets.

## 5. Open questions (recorded)
- Measure `--fast` (`--opt:speed`, checks on) with `--parallelBuild:1`. Physics output already matches byte for byte (§1a).
- Sharding slice15/14/57/28 after `--fast`, if Σ/8 drops below the longest file.
- Windows: run `nimble test` on Ben's Windows laptop once it is set up.
