# 274 — Slice 69 Probes: Test-Suite Wall Time

*Cycle 273 (Slot 1) — probe/prototype. Follows Note 273. Nim 2.4.4, GCC 14.2.0, 8 cores. No changes to src/ or tests/.*

## 1. Cartograph

Both .cartograph/departments and .cartograph/library are linked. The only department is woodworking, which does not apply. Rechecked the library for test runners, sharding, benchmark statistics, profiling, caching and scheduling.

- **universal-parallel-test-runner-nim**: installed; installed src matches the library. Still the right place for LPT scheduling (simulateMakespan), coverage verdicts and resumeKey.
- **universal-bench-stats-nim**: installed and identical to the library; use for noisy timing statistics.
- **universal-fork-join-pool-nim**: in-process parallelism only.
- No dedicated profiling, test-sharding or time-budget widget was found. Nothing was installed or checked in.

## 2. Compile and run probes

All artifacts are isolated under build/s69_exp/<variant>/<test>/ (result.json, compile logs, run.log, cache and binary). The recorded baseline under build/test_runs/current/ was read only.

Commands, from /workspace/nim-physics:

    export PATH=$HOME/.nimble/bin:$HOME/bin:$HOME/.local/bin:$PATH
    S69_DEADLINE=<epoch> python3 vault/prototypes/cycle273_walltime_probe.py build/s69_exp/jobs1.json 4
    python3 build/s69_exp/continue.py <epoch>      # queued follow-up variants into free worker slots
    python3 vault/prototypes/cycle273_walltime_analysis.py

Each prototype job ran:

    nice -n 10 nim c --hints:off --path:src --parallelBuild:1 --nimcache:build/s69_exp/<variant>/<test>/cache -o:build/s69_exp/<variant>/<test>/<test> <flags> tests/<test>.nim
    # same command again, immediately, for the warm compile
    nice -n 10 stdbuf -oL -eL build/s69_exp/<variant>/<test>/<test> [test filters]

Flags were none (default debug), --opt:speed, --passC:-O1, --opt:speed --lineTrace:off, or --opt:none (to override an existing per-test speed configuration). No probe used blanket --checks:on, -d:release or -d:danger. At most four compile/run jobs ran concurrently, plus a lightweight sampling process. Each measurement is a single run. One-minute load averages recorded at the start and end of jobs ranged from 0.83 to 4.73. Warm compile means an immediate rebuild with no source change, so it is a best case.

| File | Flags | Cold compile s | Warm compile s | Scope | Run s | OK / failed | Output vs. full-run baseline |
|---|---|---:|---:|---|---:|---:|---|
| test_slice15_multiphysics_morton | default debug | 18.43 | 7.04 | 9-test subset | 25.22 | 9 / 0 | completed tests match |
| test_slice15_multiphysics_morton | --passC:-O1 | 42.26 | 7.38 | full | 123.01 (stopped) | 9 / 0 | completed tests match |
| test_slice15_multiphysics_morton | --opt:speed | 77.89 | 7.62 | full | 100.43 | 11 / 0 | byte-identical |
| test_slice65_snapshot_wave4 | --opt:speed | 154.54 | 11.04 | full | 131.21 | 20 / 0 | only timing fields differ |
| test_slice57_snapshot_subsystems | --opt:speed | 162.92 | 12.95 | full | 393.56 (stopped) | 13 / 0 | completed tests match |
| test_slice14_pbf_fluid | --opt:speed | 184.94 | 12.51 | full | 92.30 | 10 / 0 | byte-identical |
| test_slice28 | --opt:speed | 88.42 | 7.14 | full | 70.18 | 20 / 0 | byte-identical |
| test_slice40_cosserat_rods | --opt:speed | 134.31 | 9.74 | full | 55.72 | 8 / 0 | byte-identical |
| test_slice62_stream_function_waves | --opt:speed | 152.22 | 10.93 | full | 54.61 (stopped) | 12 / 0 | completed tests match |
| test_slice68_two_way_coupling32 | --opt:none | 22.09 | 7.68 | full | 78.92 (stopped) | 2 / 0 | completed tests match |
| test_slice67_nonfinite_validation32 | --passC:-O1 | stopped at 44.64 | — | — | — | — | — |

Recorded baseline compile/run estimates from Note 273 are used below where a fresh full debug run would have taken several minutes.

| File | Baseline total s | Baseline estimated run s | Speed run s | Runtime speedup | Speed warm compile + run s | Speed cold compile + run s |
|---|---:|---:|---:|---:|---:|---:|
| test_slice15_multiphysics_morton | 513.7 | 505.7 | 100.43 | 5.04× | 108.05 | 178.32 |
| test_slice65_snapshot_wave4 | 481.9 | 459.3 | 131.21 | 3.50× | 142.24 | 285.75 |
| test_slice14_pbf_fluid | 427.7 | 405.2 | 92.30 | 4.39× | 104.81 | 277.24 |
| test_slice28 | 361.2 | 351.2 | 70.18 | 5.00× | 77.32 | 158.61 |
| test_slice40_cosserat_rods | 256.0 | 237.1 | 55.72 | 4.26× | 65.46 | 190.03 |

- **Same-session debug comparison:** test_slice15 without FSC-3 and FAC-3 (9 tests) took 25.22 s in default debug. The same nine tests took 6.43 s in the --opt:speed full run, a 3.92× difference. Debug cold compilation of this file was 18.43 s, versus 42.26 s for -O1 and 77.89 s for --opt:speed.
- **-O1 is intermediate:** on the first nine tests of test_slice15, -O1 took 122.22 s, while --opt:speed took 74.69 s. FSC-3 alone was 117.34 s with -O1 and 70.90 s with --opt:speed. The -O1 run was stopped at the time limit before FAC-3 and FAC-4. Thus -O1 saves cold compilation but loses some execution speed.
- **Output:** five full --opt:speed runs completed: 69 OK, 0 failed. Four whole logs were byte-identical to the recorded baseline. The fifth, test_slice65, differed only in the printed durations of S65-7 (the parenthesized seconds before -> PASS, and sweep wall time). Completed tests in the other interrupted and subset runs also matched the baseline tests. No physical value, hash, byte count or assertion result differed.
- **Already optimized files:** test_slice57 completed 13 of 14 tests in 393.56 s before the probe time limit. Its cold optimized compile took 162.92 s and its warm compile 12.95 s.
- **Interrupted runs:** test_slice62 (--opt:speed) reached the time limit after 12 of 13 tests. The test_slice68_two_way_coupling32 debug run was stopped deliberately after 78.92 s and 2 tests to free a worker; its cold --opt:none compile was 22.09 s, compared with 40.60 s estimated incremental optimized compilation in the baseline. The -O1 cold build of the compile-dominated test_slice67_nonfinite_validation32 was stopped after 44.64 s and yields no timing comparison.

- **Supplementary completion:** the one unfinished test of each of test_slice57 and test_slice62 was then run separately from the same optimized binary (python3 build/s69_exp/remaining.py). The remaining Slice 57 test took 34.40 s and the remaining Slice 62 test took 9.09 s. Combined with the earlier runs, all 14 Slice 57 tests match the baseline after normalizing its elapsed-time fields, and all 13 Slice 62 tests match exactly. These combined runs are not used as full-file timing measurements.
- **Line tracing (recorded data point only):** test_slice15 compiled with --opt:speed --lineTrace:off took 74.55 s cold and 7.18 s warm. On the same nine-test subset, execution took **5.37 s without line tracing**, **6.12 s** with the default traced --opt:speed binary run on that subset, and **25.22 s** in default debug. All three subset logs were byte-identical. The traced and untraced difference is about 12% in this single small comparison. Keep line tracing enabled by default; decide in Cycle 274 whether to investigate further (OQ-S69-5).

## 3. Hotspots and test-side work

The perf command, gdb and valgrind are not installed. vault/prototypes/cycle273_cpu_sampler.py attached Linux perf_event_open software CPU-clock sampling (99 Hz, user space) to the running probe binaries. The initial Slice 57 probe also used the built-in sampler, which in the first version recorded addresses without correcting for PIE; its samples are not used. The external sampler, corrected for PIE, provides the data below (build/s69_exp/profile_*.json).

**test_slice57_snapshot_subsystems** (38,901 samples over 13 completed tests): leaf samples were distributed across physics stepping. solveMoorSegmentEnv accounted for 11.1% + 6.3% in two specializations, and libm for 10.8%. Vector arithmetic (star 15.4%, minus 6.7%, plus 5.6%, combining specializations) was also substantial. Rod solving and rod Jacobians were smaller. There is no single dominant serialization function; the time is spent advancing mooring and rod simulations.

Per-test durations for test_slice57:

| Test | float64 s | float32 s |
|---|---:|---:|
| S57-1 round trip | 66.36 | 62.70 |
| S57-2 rollback loop | 17.46 | 16.61 |
| S57-3 compatibility | 1.07 | 1.22 |
| S57-4 corruption sweep | 67.94 | 61.50 |
| S57-5 stale handles | 0.94 | 0.89 |
| S57-6 partial snapshots | 0.49 | 0.44 |
| S57-A parameter sweep | 63.08 | stopped in this run; 34.40 s in separate supplementary run |

Reading tests/test_slice57_snapshot_subsystems.nim:

- S57-1 rebuilds and advances the same scene for each of four threading modes (serial, T1, T4, T8), two scenes and two snapshot points: 16 configurations per precision. The initial state for snapStep 137 repeats the first 60 steps used for snapStep 60. A cached initial trajectory per scene and precision could remove that repeated preparation. However, serial/T1/T4/T8 continuation checks are distinct coverage and must remain.
- S57-2, S57-3, S57-4 and S57-5 each build the default ocean and advance it 30 or 60 steps. S57-3, S57-4 and S57-5 perform the same initial 60-step preparation. They could restore or copy one cached world per precision and still execute every original assertion. S57-3 and S57-5 together were only about 2 s per precision, so this reuse alone is small. S57-4 is dominated by its corruption cases rather than that initial setup.
- The corruption loop in S57-4 copies the byte sequence and copies the world, then restores and hashes the destination for every truncation and bit flip. Reducing copies and doing less work for rejected restores is an engine/test implementation candidate. Every truncation and flip must still be executed.
- float64 and float32 are separate precision coverage. Do not drop either. Splitting the two precisions into shards reduces latency without reducing work.

**Newly optimized files:**

- test_slice65: restitutionForAlpha took **21.7%** of 12,954 samples (queryPairs specializations took another 15.1%). src/nim_physics/granular/dem.nim addGranularMaterial rebuilds the entire material-pair matrix whenever a material is added. Each pair calls alphaForRestitution, a pure 60-iteration bisection over a numerical ODE. src/nim_physics/dynamics/snapshot.nim:3245 calls addGranularMaterial for every material restored from a GRAN snapshot. A bounded exact-key memoization of e → alpha, or preserving existing entries and computing only new pairs, would keep identical results. Update the Hertz–Mindlin widget or dem.nim through the normal widget rules. The upper bound for test_slice65 is about 28 s, i.e. about 3.6 s of full-suite wall time; other granular files may benefit too.
- test_slice15: FSC-3 took 70.90 of 100.43 s and FAC-3 took 23.10 s. FSC-3 runs two densities × two precisions × 220 fluid/soft-body steps. The profile is mostly PBF/coupling solver and neighbor-grid construction. The four cases are independent and could be separated into different tests only if the original assertions and printed output are preserved; that would improve sharding, not total work.
- test_slice14: FLD-7 took 53.05 s and FLD-3 took 28.43 s of 92.30 s.
- test_slice28: DMR-4 took 26.25 s (f64) and 30.38 s (f32) of 70.18 s.

## 4. Compile-once sharding

Prototype: vault/prototypes/cycle273_unittest_sharding.py. Without S69_REUSE=1 it compiles the file once into its own cache. The runs below reused the single optimized binary already compiled by §2, rather than compiling it again:

    S69_REUSE=1 S69_WORKERS=2 S69_TIMEOUT=130 python3 vault/prototypes/cycle273_unittest_sharding.py test_slice15_multiphysics_morton speed 2
    S69_REUSE=1 S69_WORKERS=2 S69_TIMEOUT=130 python3 vault/prototypes/cycle273_unittest_sharding.py test_slice28 speed 2
    python3 build/s69_exp/supplement.py s57

Tests were partitioned by measured duration. Selectors were exact suite::test names, because f64 and f32 suites reuse the same test names. Before running, the prototype removed the last test from its stored manifest to simulate a newly added test; the test was automatically added back to the final shard and ran.

| File | Shards | Shard times s | Sharded wall s | Sum of shards s | Unsharded run s | OK | Per-test output |
|---|---:|---|---:|---:|---:|---:|---|
| test_slice15 (speed) | 2 | 70.57, 29.43 | 70.57 | 100.00 | 100.43 | 11 / 11 | exact |
| test_slice28 (speed) | 2 | 35.53, 32.76 | 35.53 | 68.29 | 70.18 | 20 / 20 | exact |
| test_slice57 (speed, partial) | 2 | 19.78, 19.23 | see note | 39.01 | — | 8 / 8 selected | exact |

The partial test_slice57 check ran S57-2, S57-3, S57-5 and S57-6, with one precision per shard, using the same optimized binary. It did not cover the other six tests. Its elapsed time was approximately that of the slower shard (19.78 s); a separate combined wall time was not recorded.

The verifier compared each suite, test name, status and output block with the recorded baseline. Suite header lines are repeated by every shard, because unittest prints every suite even when all its tests are filtered out. The binary SHA-256 was unchanged after sharding.

Startup with a nonmatching selector took **0.021 s** in each of three invocations for each of test_slice15, test_slice28 and test_slice57. Filtering overhead is negligible compared with these tests.

Validation rejected a missing assignment, a duplicate assignment, a missing shard and a synthetic crashed-shard result. These negative checks modified recorded results in memory. Empty shards are rejected before execution because unittest runs every test when given no arguments. test_slice40 contains * in the S40-3 test name; unittest accepts an exact match first, but the selector can also act as a glob, so the runner must verify the actual output of each shard.

Merged files and shared caches were not tried: the measurements and sharding used the available time. The conclusion from Note 273 still applies; retain isolated per-file caches.

## 5. Projected wall time and OQ-S69-1

LPT simulation at 8 workers. The five completed newly optimized files give a weighted runtime ratio of 0.230 (4.35× faster), ranging from 0.199 to 0.286. Files not measured use that weighted ratio unless stated otherwise. Each file keeps its original build if the projected optimized total is not lower. Already optimized files remain unchanged unless stated otherwise.

| Scenario | Sum s | Lower bound s | LPT 8 workers s |
|---|---:|---:|---:|
| Recorded baseline | 7156.3 | 894.5 | 895.2 |
| Optimize only the five measured files; recorded compile | 5647.6 | 706.0 | 707.7 |
| Optimize every beneficial debug file; recorded compile | 4584.6 | 573.1 | 575.2 |
| Same; compile = max(recorded compile, measured warm speed compile) — main estimate, 56 files changed | 4598.6 | 574.8 | 576.8 |
| Same main estimate + shard test_slice57 into four | 4598.6 | 574.8 | 576.9 |
| Optimize every beneficial debug file; 1.5× recorded compile | 4912.4 | 614.0 | 615.7 |
| Same; 2× recorded compile | 5115.1 | 639.4 | 640.1 |
| Unmeasured debug files gain only half of the measured fractional improvement | 5132.9 | 641.6 | 642.1 |
| Unmeasured debug files use the worst measured ratio (0.286) | 4675.8 | 584.5 | 585.5 |
| Main estimate minus all sampled test_slice65 restitution time (upper bound) | 4570.2 | 571.3 | 573.3 |
| Main compile estimate, and halve runtime of already optimized files (hypothetical) | 3629.4 | 453.7 | 454.4 |

The Slice 57 shard simulation uses its 13 measured test durations and assigns the remaining 59.5 s of the baseline run to the unfinished test; it is only an illustration.

**Verdict:** ≤ 600 s is possible in the main projection, but it is not reliably established. The margin is 23.2 s. The recorded full run took 928.7 s against a simulated 895.2 s, a difference of 33.5 s; adding a similar overhead would put the main estimate near 610 s. The first conversion requires cold optimized builds of roughly 78–185 s for each of the large files measured here, and a later engine change will recompile many files at the optimized rate. The 480 s stretch goal is not supported by these measurements.

Recommendation for Cycle 274: keep ≤ 600 s as the target for a normal incremental run with retained optimized caches, but do not make a cold or broadly invalidated build obey the same strict limit. Report cold migration separately. If the first complete optimized run exceeds 600 s, retain warnings and continue hotspot work rather than weakening tests.

## 6. Resume key design (OQ-S69-4)

Current computeKey in tools/run_tests.nim hashes git HEAD, git status, git diff and the sizes/mtimes of test and source files. It omits compiler flags and compiler version. It also does not hash the contents of untracked files outside the tracked diff.

Proposed versioned SHA-256 key, encoded as length-prefixed canonical fields:

1. **Source identity:** SHA-256 content of every tracked and untracked, nonignored file under src/, tests/, cg/, tools/, plus tests/expected_ok.tsv and nim_physics.nimble. Sort by relative path. Exclude vault-only and timing-history files if the freeze decides that documentation commits should not invalidate a run; retaining HEAD is conservative but causes unnecessary reruns.
2. **Compile identity per original file:** file name; runner mode (default per-file, --debug, --fast); the exact ordered effective Nim argument list excluding only output/cache paths; resolved per-file .nims settings; C compiler and linker flags including -ffp-contract=off; defines such as nimAllocStats; contents of config.nims, nim.cfg and any applicable tests/ or per-test configuration; Nim executable path, --version output, git hash and compiler build identity; C compiler path and version; target OS/architecture; and allowlisted build-affecting environment variables (for example NIMCACHE, CC, CFLAGS). Do not record arbitrary environment variables or secrets.
3. **Execution identity per job:** compile key, shard index and count, ordered list of exact suite::test selectors (or an explicit unsharded marker), and hash of the complete shard manifest and named test inventory.
4. Store each key with its own result row or sidecar. On resume, reuse only a successful, non-timed-out job whose key exactly matches, and whose log still exists and passes coverage checks. If a shard is rerun, compile once and verify the binary was built for the same compile key before executing remaining shards.
5. **Exclude** worker count, --resume itself, timeout reporting, --only selection and budget enforcement mode from the key; --only filters which results are requested. If a resumed invocation changes worker-dependent flags, those effective flags still affect the key.
6. Use **per-file compile keys** so changing one file's flags invalidates only that file. Shared source changes invalidate all files, or only dependent files if dependency tracking is later added.
7. Reject legacy FNV run keys and unknown schema versions. If computing any required compiler or configuration identity fails, do not reuse results.
8. Give each mode its own cache, e.g. build/nimcache/<test>/<mode>-<flags hash>, while keeping the binary path stable or mode-specific. Never overwrite a binary while another shard is executing it.

vault/prototypes/cycle273_resume_key.py is an executable model of this design. Running python3 vault/prototypes/cycle273_resume_key.py passed 15 checks: unchanged reuse, changes to Nim flags, C flags, Nim version, C compiler version, mode, per-file config, defines, shard tests, shard manifest, shard count, source and untracked source, plus rejection of legacy and failed records. These are synthetic checks, not an integration test of the Nim runner.

## 7. Proposed gate revisions for freeze

- **S69-2:** keep ≤ 600 s for a normal incremental default full run. Add a separately reported cold-cache measurement without applying the 600 s strict failure to that one-time migration. Consider a predeclared warning threshold or a decision to use 660 s if the complete build run misses 600 s; decide before the build, not afterwards.
- **S69-3:** predeclare normalization only for the observed timing fields: S57-A elapsed and S65-7 duration fields in the two f32/f64 tests. Extend the list only after reviewing any newly observed differences. Everything else remains byte-identical.
- **S69-5:** add a test name containing *, the same test name in two precision suites, repeated suite headers, and an empty shard, which must never be executed without selectors.
- **S69-8:** implement the per-file and per-shard key in §6, including C compiler version and configuration contents.
- **D2:** prefer plain --opt:speed for run-heavy files. Use -O1 only for compile-dominated files if further measurement supports it. Keep stack and line traces enabled by default.
- Other gates S69-1, S69-4, S69-6, S69-7, S69-9 and S69-10 remain as drafted.

## 8. Cycle 274 follow-up

- Finish full measurements for test_slice57, test_slice62, test_slice68_two_way_coupling32 and -O1 on test_slice15; measure -O1 or --opt:size on compile-dominated already optimized files such as test_slice67_nonfinite_validation32.
- Measure a representative incremental rebuild after changing one engine source file, since immediate warm rebuilds and cold builds are the two extremes.
- Run the complete test_slice57 as parallel shards; only a partial filtering check was done here.
- Evaluate exact memoization of DEM restitution coefficients and repeated preparation in Slice 57.
