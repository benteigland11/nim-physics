# Note 308 — Build Slice 77 (Cycle 307, Slot 3, Odd Hardening Track): grouped compilation and exact runtime, AS BUILT, time budget NOT met

**Status:** committed with all tests passing and the **time gates unmet** (same handling as Slice 76's documented unmet items). Spec: Note 307.

## What was built (all from earlier Cycle 307 wakes, finished and recorded here)
- `tools/run_tests.nim` + `tools/test_group_runtime.nim`: up to four compatible test files compile into one generated group build (`tests/compile_groups.json`); every original file and shard still runs in its own process; `--no-groups` restores standalone builds. The group generator now compiles each member as its own module (s77-group-v2), so equal top-level names in different members cannot collide (T77-4 updated to require `grouped:eligible` there; grouped syntax errors still fall back and keep the original failure).
- Runner bug fix found during acceptance runs: `std/osproc` aliases `errHandle` to `outHandle` under `poStdErrToStdOut`, and `close(Process)` closes that descriptor twice. In the multithreaded runner the second close can free a descriptor another worker just opened ("failed to start: Bad file descriptor"). `closeProcess` drops the alias so the shared fd closes once.
- `tools/test_sha256_backend.nim` + runner widget `parallel_test_fast_sha256`: identical-digest accelerated SHA-256 with pure fallback; `parallel_test_groups`: group planning and invalidation diagnostics.
- Exact fluid runtime changes: `universal-mac-grid-poisson3d-nim` 1.4.0 (fused, ordered CG dot products, cached boundary Poisson), velocity-only sampling in `fluid/eulerian_grid.nim` / `eulerian_free_surface.nim`, `universal-mooring-cable3d-nim` 1.2.0 (carried tangents).
- New test `tests/test_slice77_suite_throughput.nim` (T77-1..T77-6), helpers `slice77_trace.nim`, `slice77_kernel.nim`, `runner_fixture.nim`, frozen references `slice77_reference.tsv`, `slice77_kernel_reference.tsv`; `-d:s77KernelOnly` builds only T77-1/T77-2.

## Measured (run B77r2, `publish.sh run-locked -- nimble test -j:8 --budget:strict`, 14:35–14:51 CST, logs in `vault/prototypes/cycle307_logs/B77r2/`)
- **121 files, 1214 OK, 0 failures**, 0 resumed (Slice 76: 120 files / 1208 OK). Strict budget **fail**, so the strict command exits 1; correctness is green.
- Wall **874.1 s** (target 600, limit 660; Slice 76 baseline run on this box 789.4 s). Compile 1378.4 worker-s (baseline 1717.3, −19.7 %); run 5584.1 worker-s (baseline 4471.7); total 6962.6 worker-s (gate S77-3 ≤ 4800: **unmet**). 52 compiler invocations, 26 grouped builds covering 95 files.
- New test cost: **706.5 s** (T77-1 21.1 s, T77-2 0.1 s, T77-3 263.7 s, T77-4 296.4 s, T77-5 62.8 s, T77-6 35.1 s). Gate S77-9 ≤ 60 worker-s: **unmet** — the runner-integration fixtures (nested runner runs that compile mini-projects) dominate.
- Per-file wall vs baseline (same box): slice70_free_surface 124.6 → 82.4 s, slice59 93.2 → 70.5 s, slice73_walls 101.7 → 98.9 s; but slice57 452.5 → 944.1 s, slice14 122.3 → 234.9 s, slice69 153.9 → 243.4 s, slice71 252.6 → 293.9 s, slice75_arc 93.2 → 126.6 s. **Hunch (unverified):** CPU oversubscription — the new test's nested runner/compiler processes run alongside thread-parallel tests (Slice 57 exercises stepParallel T4/T8) on 8 cores.
- Gate status: S77-1 coverage pass (counts above). S77-2, S77-3, S77-9 **fail**. S77-5 world traces pass inside T77-1/T77-2 (f32 and f64, compared with frozen reference). S77-4, S77-6, S77-7, S77-8, S77-10 were **not separately recorded** in an acceptance run this cycle; do not count them as met. S77-11: `cartograph validate` status success for all three changed widgets (mac-grid-poisson3d 1.4.0, mooring-cable3d 1.2.0, parallel-test-runner 1.3.0).

## Cartograph
- Reused and changed in place: `universal-mac-grid-poisson3d-nim`, `universal-mooring-cable3d-nim`, `universal-parallel-test-runner-nim` (all imported from `src/` / `tools/`, no shadow copies). Local checkin (`--no-publish`): mooring-cable3d 1.2.0 was already in the library with identical content; mac-grid-poisson3d and parallel-test-runner checkins **paused on Cartograph contamination warnings** and were not overridden, so they are not checked in yet (review the warnings next build wake). Nothing published or deployed.

## New open questions
- **OQ-S77-11:** cut the new test's runner-integration cost from about 658 s to ≤ 60 worker-s (share one verified runner build and one compiled fixture project across T77-3..T77-6; fewer nested compiles), without dropping any check.
- **OQ-S77-12:** verify or reject the oversubscription hunch: run the suite with `-d:s77KernelOnly`-equivalent scheduling or with the runner-integration test serialized, and compare Slice 57/14 wall times.
- **OQ-S77-13:** record the unrecorded gates (S77-4 grouped vs `--no-groups` identity, S77-6 warm W77 reuse, S77-7, S77-8, S77-10) in one acceptance run.
