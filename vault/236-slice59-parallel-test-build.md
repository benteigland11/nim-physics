# 236 — Build Slice 59: parallel default `nimble test` (Cycle 235, Slot 3, Odd Hardening Track)

Spec: Note 235. Research: Notes 233–234.

## What shipped
- **`tools/run_tests.nim`** is the default suite runner.
  - A bounded pool of worker threads (default `min(cores, 8)`, `-j:N` or `NIM_PHYSICS_TEST_JOBS`), longest files first using stored timings.
  - Each file compiles into its own `build/nimcache/<name>` with `--parallelBuild:max(1, cores div jobs)`. Its binary `build/tests/<name>` then runs as a **separate process**, so a timeout or Ctrl-C kills the test binary itself.
  - Per-run state lives in `build/test_runs/current/`: manifest, results.tsv flushed after every file, runkey, one log per file, summary.
  - Verdict: a file fails on a failed check, a crash, a timeout, fewer `[OK]` than its baseline in `tests/expected_ok.tsv`, or going missing. A baseline entry whose file is gone shows up as MISSING. Every failure is listed with the last 20 log lines.
  - `--resume` reuses passed results only when the FNV-1a key over git HEAD, status, diff and test/src file stats is unchanged.
  - Other options: `--only`, `--fast` (`--opt:speed`), `--timeout`, `--update-baseline`, and `-j:1` for serial with live output. Ctrl-C exits 130 and prints the resume hint.
- **nimble:** `task test` compiles and execs the runner, forwarding the arguments after the task name or `NIM_PHYSICS_TEST_ARGS`. New `task test_serial` runs with `-j:1`. `tools/` is not in `installDirs`.
- **Tracked baselines:** `tests/expected_ok.tsv` (60 entries; the two non-unittest files are 0) and `tests/timings_seed.tsv` (from the pb1 run).
- **README:** new "Running tests" section.
- **Cartograph:** searched the library first; it had no test runner widget (Note 233). NEW widget `universal-parallel-test-runner-nim` v1.0.0 holds the LPT order and makespan, Graham bound, log marker parsing, baseline verdict, resume key and TSV codecs. Its own tests pass 6/6, `cartograph validate` reported valid, and checkin reported registered as a first-time entry. `tools/run_tests.nim` and the Slice 59 test import it from `cg/`. Gate 4 ledger in `test_slice39` is now **50/50**: 48 src + 1 bench + 1 tools.

## Bugs found while building
1. **Pipe inheritance between concurrent spawns.** Probe at `-j:4`: `test_checkfail` printed `[FAILED] bad` but was reported TIMEOUT at 15.0 s. A child spawned by another worker inherited its stdout pipe write end, so EOF only arrived when the sibling `test_hang` was killed. Fix: `startProcess` runs under the global lock. Afterwards `-j:1` and `-j:8` both classify FAIL at 1.1–1.7 s.
2. **Ctrl-C exit code.** `quit(130)` from the Ctrl-C hook returned **127** (thread/exit teardown inside the hook). Fix: flush, then `exitnow(130)` on POSIX. Shell probe: ec=130, no orphan `test_hang`.

## Gates (`tests/test_slice59_test_runner.nim`, 7/7 [OK])
The end-to-end gates compile the real runner into a temp dir and point it only at throwaway projects.
- S59-0: runner compiles.
- S59-1: LPT order. Makespan stays at or above the lower bound and at or below Σ/m + max on suite-like durations at m = 2..8. Graham factor < 4/3.
- S59-2: `[OK]`/`[FAILED]` parsing.
- S59-3: verdict table (pass, zero-baseline pass, NEW, REGRESSED, MISSING).
- S59-4: adversarial project (pass, check-fail, nil-write crash, zero-OK, 1.5 s slow file, baseline-only missing file) at `-j` 1/2/4/8. Identical verdicts each time: exit 1, `files 6, [OK] 3, failures 3`, 5 result rows.
- S59-5: resume after an `--only` partial run. 2 reused and 1 run; the reused log's mtime is unchanged. Editing a test gives 0 reused.
- S59-6: hang file with `--timeout:30` is fsTimeout with exit 1 and its PID is gone. SIGINT during a `-j:1` run gives exit 130 with the resume hint and no orphan.

## Build gate (measured this wake)
- `nimble test` (new parallel default, 8 workers, `parallelBuild 1`): **60 files, 887 [OK], 0 failures, wall 473.4 s, exit 0**. That is 880 OK from the 59 pre-existing files, the same count as the Note 234/235 runs, plus 7 new.
  - Longest file: `test_slice15_multiphysics_morton` 473.3 s, so **the makespan is now the single longest file**. More workers will not help; sharding slice15 is the next lever.
  - Next longest: slice14 392.5 s, slice57 348.4 s, slice28 338.1 s.
- `nimble test_serial --only:test_smoke`: 12 OK, exit 0.
- `nimble verify_pkg`: ALL 3 MODES PASSED, git status unchanged.

## Before vs after
- **Before**, measured runs:
  - Old serial `nimble test`: Ben reports 45+ min.
  - 5 workers: 16.9 min (Note 232).
  - 8 workers, alphabetical, oversubscribed: 786.4 s (Note 234).
  - 8 workers, `--parallelBuild:1`, LPT prototype: 579.8 s (Note 235).
- **After:** 473.4 s with the same 59 files and 880 OK, plus Slice 59's own file.
- **No clean serial number yet.** The serial baseline from Note 235 overlapped this wake's builds; its first 3 files took 549.1/842.3/380.1 s under contention. I stopped it so the numbers would not be reported. A clean `-j:1` run started 2026-12-27T21:32:44-05:00 in the background (`build/s59_exp/serial_clean.*`, `build/s59_serial.sh`). Its first ~30 s overlapped `verify_pkg`. The next wake should read it and record the serial-vs-parallel ratio here and in the nightly devlog.

## Open questions → OPEN_QUESTIONS
- Shard `test_slice15_multiphysics_morton` (by suite) and `slice14`/`slice57`/`slice28` (by precision) to bring the makespan below about 400 s. Coverage must stay checked through the baseline.
- Whether `--fast` should become the CI default once a non-oversubscribed timing exists. Physics output was byte-identical in Note 235.
- Windows: the runner uses portable `startProcess`, and `exitnow` is POSIX-only (Windows uses `quit`). Validate on Ben's new laptop.
