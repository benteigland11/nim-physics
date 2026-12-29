# 281 — Slice 71 Research: Restoring the Full Test-Suite Time Budget

*Cycle 280 (Slot 0) — Build Slice 71, odd Hardening/Usability/Performance/External Validation track. Base: main at 6c39b52. Nim 2.4.4, 8-core shared box. Proposed direction only; refine in Cycle 281 and freeze in Cycle 282.*

## 1. Question and selection

**Question (OQ-S70-10, regression of Backlog #8):** How can the existing parallel default `nimble test` get every test back under the 600 s target at 8 workers, with enough margin to keep the 660 s strict limit, without removing or weakening any test?

Slice 69 reached 501.6 s. Slice 70's warm full run took 664.7 s: all tests passed (87 files, 1084 OK, 0 failures), but strict acceptance failed by 4.7 s. This blocks the automated acceptance gate for every following build. The top of `OPEN_QUESTIONS.md` names it as the leading candidate.

Numbered backlog items 0–5, 7 and 8 are implemented. Item 6 covered the original subsystems through wave 4; Eulerian state and anonymous aero wind callbacks still lack snapshot coverage. The deferred free-surface failures OQ-S70-8 (rotating bodies breaking wall containment) and OQ-S70-9 (swept-volume displacement) remain open and should be the leading corrective physics work for the next hardening slice. OQ-S68-11/12 also remain queued for the older coupled mode. Fixing those solver problems needs separate numerical gates. Combining them with a broad timing fix would also make timing attribution harder. Slice 71 therefore focuses on reducing total test work; a small budget-reporting fix is included because it affects how that work is measured.

## 2. Measured evidence

### 2.1 Recorded full runs

Sources: `build/s69_acceptance/current`, `build/s69_final/current`, `/tmp/s70/full1`, `/tmp/s70/full2warm` and `build/test_runs/history.jsonl`. This wake did not rerun the full suite. The `/tmp` records may disappear, so Cycle 281 should preserve its baseline records in a durable project location.

| Run | Wall s | Files / OK | Compile Σ s | Run Σ s | Total work Σ s | Σ/8 s | Utilization |
|---|---:|---:|---:|---:|---:|---:|---:|
| Slice 69 acceptance | 517.2 | 83 / 1063 | 991.2 | 3117.2 | 4108.4 | 513.5 | 99.3 % |
| Slice 69 confirmation (accepted baseline) | 501.6 | 83 / 1063 | 975.5 | 3011.9 | 3987.5 | 498.4 | 99.4 % |
| Slice 70 first run after `world.nim` changed | 1740.0 | 87 / 1084 | 9208.0 | 4274.9 | 13482.9 | 1685.4 | 96.9 % |
| Slice 70 warm | **664.7** | 87 / 1084 | **1403.5** | **3835.6** | **5239.1** | **654.9** | 98.5 % |

Utilization = total recorded phase work / (8 × wall). Warm work is 26.8 % compilation and 73.2 % execution.

### 2.2 Most of the increase is in pre-existing files

| Group | Slice 69 work s | Slice 70 warm work s | Change s | Share of increase |
|---|---:|---:|---:|---:|
| Four new Slice 70 files | 0 | 418.9 (58.9 compile + 360.1 run) | +418.9 | 33.5 % |
| 83 pre-existing files, compilation | 975.5 | 1344.7 | +369.1 | part of 66.5 % |
| 83 pre-existing files, execution | 3011.9 | 3475.5 | +463.6 | part of 66.5 % |

For files taking at least 5 s in a phase, the median Slice 70 / Slice 69 ratio among existing files is 1.374 for compilation (73 of 76 slower) and 1.123 for execution (44 of 48 slower). Comparing instead with the other Slice 69 run gives 1.368 and 1.103. Between the two Slice 69 runs, the corresponding ratios were 0.977 and 0.966. The Slice 70 runs started at loads 2.03 and 3.23; the accepted Slice 69 run started at 0.61. Contention and real code changes must therefore be separated by paired probes.

Slice 70 included 1,431 lines of free-surface implementation into `eulerian_grid.nim` and 779 lines into `world.nim`, and added the marine hydro import to `world.nim`. It also added small fault checks to shared substep loops. These are plausible causes of additional compiler work, not yet proven causes.

### 2.3 The suggested sharding fix cannot restore the budget

- Both Slice 70 gate files **already use compile-once sharding**, with S70-5 alone in shard 0.
- Per-file reported time sums compilation and all shard executions. For f64: 10.206 + 70.696 + 57.207 ≈ 138.1 s. Splitting S70-5 or S70-6 would not reduce this sum; adding jobs can only add overhead. Refreshing `tests/time_budget.tsv` after a passing run would silence the new-file warnings, but it does not change the full-suite limit.
- Even hypothetically deleting all four new Slice 70 files leaves 4820.2 / 8 = **602.5 s**, still above the 600 s target.
- The remaining scheduling gap is small: wall exceeded Σ/8 by 9.8 s. The last 64.7 s averaged 6.8 busy workers. Several late shards waited: f64 S70 shard 1 waited 128.9 s after shard 0 ended, and f32 shard 1 waited 121.5 s. Earlier placement of large shards could shrink the tail slightly, not remove total work.

Required savings against the current 5239.1 s of work:

| Wall target | Ideal work limit | Ideal saving | Approximate saving at current utilization |
|---|---:|---:|---:|
| 660 s | 5280 s | only the scheduling tail plus a few seconds | — |
| 600 s | 4800 s | 439.1 s (8.4 %) | about 510 s (9.7 %) |
| 550 s (proposed margin) | 4400 s | 839.1 s (16.0 %) | — |

A barely passing 655 s run would immediately regress when Slice 72 adds tests. Aim for 550 s where feasible, and freeze the target before implementation.

### 2.4 Where the work is

| Family (Slice 70 warm) | Compile Σ s | Run Σ s | Total s |
|---|---:|---:|---:|
| Slice 68 two-way coupling | 77.6 | 716.8 | 794.4 |
| Slice 66 Eulerian grid | 44.5 | 674.5 | 719.1 |
| Slice 57 snapshots | 23.8 | 503.4 | 527.2 |
| Slice 70 free surface | 58.9 | 360.1 | 418.9 |
| Slice 56 mooring | 21.8 | 261.2 | 283.0 |

- 49 files have `--opt:speed` in tracked per-file configuration: 749.4 s compiling and 3606.1 s running.
- The other 38 files, including the unoptimized `test_slice69_test_budget`, used 654.1 s compiling and only 229.5 s running. Slice 69 ran 98.0 s of nested runner tests. Apart from it, almost all remaining unoptimized files are dominated by compilation, so switching more files to `--opt:speed` has little expected benefit.
- 43 files under 30 s each used 643.5 s compiling and 175.4 s running.
- Longest single tests: S66-8 f64 229.5 s, S66-8 f32 153.2 s, S68 sweep f64 103.7 s.

### 2.5 Fresh runs always invoke the compiler

`tools/run_tests.nim` compiles every selected file on a fresh run. It already stores a SHA-256 compile key and binary hash in `build/tests/<name>.build.json`, but `binaryMatches` is used only to reuse a binary during a partial `--resume`. Skipping only the compiler when inputs are unchanged would still execute every test. This differs fundamentally from resuming or skipping test results.

The current compile key is global across `src/`, `tests/`, `cg/` and `tools/`, so changing any shared engine file invalidates all binaries. Binary reuse alone therefore helps repeated runs and documentation-only changes, but not the first run after a world edit. Per-file dependency tracking could allow tests that do not import the changed module to reuse their binaries after a local edit.

### 2.6 Cache classification misses broad rebuilds

The first Slice 70 run is described as cold in Note 280, but its summary records `cache_class: incremental`, `cold_files: 0`. Note 275 D6 defines coldness only by a missing cache marker or changed compiler options; it intentionally ignores source contents. That run failed the strict limit and also entered the noise history used for budget statistics. This is worth correcting in reporting. It must **not** become a new exemption: Note 275 D7 says broad engine changes are not automatically exempt.

## 3. Targeted old/new probe

Built `tests/test_slice22.nim` from separate exported copies of Slice 69 (`17cc627`) and Slice 70 (`6c39b52`), using default debug flags, `--parallelBuild:1` and `nice -n 10`. This file was chosen because its recorded run time rose from 5.1 s to 17.9 s. The two cold builds ran concurrently; all later builds and executions ran sequentially. Warm order was old/new, then new/old. One-minute load averages recorded after measurements were 1.30–2.03. Script and raw results: `vault/prototypes/cycle280_slice22_probe.py` and `vault/prototypes/cycle280_slice22_probe.jsonl`.

| Measurement | Slice 69 | Slice 70 |
|---|---:|---:|
| Cold compile s | 66.37 | 70.59 |
| Generated C files / bytes | 117 / 39,520,576 | 119 / 41,523,848 |
| Binary bytes | 13,683,600 | 14,343,344 |
| Unchanged warm compile s, rounds 1 and 2 | 20.52, 17.75 | 21.38, 22.15 |
| Execution s, rounds 1 and 2 | 4.85, 4.61 | 4.86, 5.23 |
| Rebuild after appending a comment to `world.nim` s | 22.20 | 23.80 |
| Rebuild after appending a comment to the test s | 20.24 | 21.79 |

- All four executions produced 20 OK and 0 failures. Old and new execution logs were byte-identical in both rounds.
- Every unchanged warm compile and every comment-only rebuild changed **zero** generated C files and zero object files. The compilation cost is still paid before execution.
- Generated C grew by 5.1 %. Warm compilation was slower in the new version in both rounds, but two rounds on one debug file are not enough to generalize.
- Standalone execution was about 4.6–5.2 s for both versions. The 17.9 s recorded for this file in the full Slice 70 warm run did not reproduce here; contention or other full-run conditions are possible explanations.
- Consequence: a content-based C compiler cache cannot remove most unchanged warm-build cost, because no C file is rebuilt already. Reusing the whole verified binary avoids the repeated frontend work.

## 4. Cited research

1. R. L. Graham, "Bounds on Multiprocessing Timing Anomalies", *SIAM Journal on Applied Mathematics* 17(2), 1969. https://people.irisa.fr/Sophie.Pinchinat/AA/Graham1969SIAM.pdf — LPT scheduling bound and scheduling anomalies (also cited in Note 273). With 98.5 % utilization, scheduling is a secondary lever.
2. G. M. Amdahl, "Validity of the Single Processor Approach to Achieving Large Scale Computing Capabilities", AFIPS Spring Joint Computer Conference, 1967. https://portal.acm.org/citation.cfm?doid=1465482.1465560 — speedup is limited by the fraction of work left unchanged.
3. A. Mokhov, N. Mitchell and S. Peyton Jones, "Build systems à la carte", ICFP 2018. https://www.microsoft.com/en-us/research/publication/build-systems-la-carte/ — framework distinguishing build scheduling and deciding what must be rebuilt. Supports treating compiler reuse as a separate, verifiable rebuild decision.
4. A. Memon et al., "Taming Google-Scale Continuous Testing", ICSE 2017. https://research.google/pubs/taming-google-scale-continuous-testing/ — at Google, few tests fail, and failing tests are generally closer to the code they test. The paper lists an anonymized dataset. Its test-selection approach is relevant only to optional local feedback; the default Nim Physics suite must still run every test.
5. Bazel remote caching. https://bazel.build/remote/caching — cached actions declare inputs, command lines and environment; an action cache maps to content-addressed outputs. This supports storing compiler output alongside a reused binary.
6. ccache manual. https://ccache.dev/manual/latest.html — reuses previous C/C++ compilation results. Note 273 found only about 3.6 % exact duplication among generated C bytes across different test files, and ccache was not installed then. Cross-file C caching remains a poor primary option, and §3 shows that unchanged warm builds already regenerate no C.
7. Nim Compiler User Guide. https://nim-lang.org/docs/nimc.html — Nim cache, optimization and diagnostic options. Installed Nim 2.4.4 `/home/box/.local/nim/compiler/commands.nim` exposes `--ic:on`, legacy symbol-file modes, `--genScript` and `--genCDeps`. These are probe candidates only; do not enable experimental compilation paths without identity and stability checks.
8. Nim Destructors and Move Semantics. https://nim-lang.org/docs/destructors.html — `sink` and `lent` can avoid unnecessary copies. Use Nim's move semantics only where profiling shows copies; preserve deterministic floating-point order.
9. T. Mytkowicz, A. Diwan, M. Hauswirth and P. F. Sweeney, "Producing Wrong Data Without Doing Anything Obviously Wrong!", ASPLOS 2009. https://dl.acm.org/doi/10.1145/1508284.1508275 ; follow-up measurement discussion in IEEE Computer, 2010: http://www.ccs.neu.edu/racket/Performance/mytkowicz-ieee.pdf — measurement setup, including environment size and link order, can bias performance conclusions. Use alternating paired runs and more than one representative test file.
10. Jolt Physics performance test. https://jrouwe.github.io/JoltPhysics/md__docs_2_performance_test.html — fixed scenes, iteration counts and thread counts, CSV output and profile snapshots. Keep engine benchmarks separate from test-runner timings.
11. MuJoCo simulation documentation. https://mujoco.readthedocs.io/en/stable/programming/simulation.html — allocates simulation data up front to avoid allocation and deallocation during simulation. The separate MuJoCo benchmark directory is https://github.com/google-deepmind/mujoco/tree/main/test/benchmark . Supports preallocated scratch buffers in Eulerian projection and snapshot hot paths.
12. Dimforge physmark, the physics benchmarking platform from Rapier's developers. https://github.com/dimforge/physmark — a separate benchmarking project. The Bullet SDK (https://github.com/bulletphysics/bullet3) is another reference engine; Jolt's author published a Jolt/Bullet comparison snippet at https://github.com/jrouwe/BulletPerformanceTest . Use the same scene definitions when comparing before and after.
13. M. Macklin et al., "Small Steps in Physics Simulation", SCA 2019. https://diglib.eg.org/bitstream/handle/10.1145/3309486-3340247/02-14-macklin.pdf — studies the distribution of solver work across substeps. Changing substeps or solver iterations would change numerical behavior, so Slice 71 must not use this as a way to shorten tests; only exact implementation improvements are allowed.

## 5. Cartograph search

`.cartograph/departments` and `.cartograph/library` were already linked; no relink was needed. The only department is **woodworking** (furniture and small-shop woodworking), which is unrelated. Searched all 176 on-disk `widget.json` files by name and full metadata for test runners, sharding, budgets, benchmarks, scheduling, compilation, caching, memoization, hashing, pools, SIMD, profiling and dependencies. Installed relevant `cg/*/src` directories were compared with the library and are identical.

| Widget | Fit |
|---|---|
| `universal-parallel-test-runner-nim` 1.1.0 | **Primary.** Already imported by `tools/run_tests.nim`. `canonicalKey`, `sha256Hex`, `evaluateBudget`, `isColdRun`, `lptOrder`, `lptPartition`, `simulateMakespan` and `compareTestLogs` cover keys, budgets, scheduling and log comparison. Extend this widget in `cg/` for compile-reuse decisions and cache-class reporting rather than creating another runner. |
| `universal-bench-stats-nim` 1.0.0 | **Good secondary fit.** `computeBenchStats` and `percentileSorted` for median, IQR and MAD. Use it to separate unchanged, changed-source and cold history. Widgets cannot import other widgets; connect them in `tools/run_tests.nim`. |
| `universal-mac-grid-poisson3d-nim` 1.2.0 | **Good execution-hotspot candidate.** Zero-allocation warm-started CG pressure projection. Optimize here if Slices 66, 68 or 70 spend most time in projection. |
| `universal-rigid-face-coupling-nim` 1.0.0 | **Conditional.** Low-rank rigid-body/grid Jacobian used by the largest family, Slice 68. Keep only if profiling identifies it. |
| `universal-vof-transport3d-nim` 1.0.1 | **Conditional.** Preallocated conservative transport scratch; relevant to Slice 70 tests. |
| `universal-mooring-cable3d-nim` 1.0.0 | **Conditional.** Note 274 found mooring segments among Slice 57 hotspots; Slices 56 and 57 together still contribute substantial run time. |
| `universal-binary-codec-nim` 1.0.0 | **Conditional.** Snapshot encoding; Note 274 found most Slice 57 time in simulation rather than serialization. |
| `universal-hertz-mindlin-contact-nim` 1.1.0 | **Pattern only.** Its exact-bit bounded cache shows how to memoize without changing results or hiding errors. No further change planned. |
| `universal-simd4-nim` 1.0.0 | **Low priority.** Deterministic SIMD could help proven vector hotspots, but previous deduplication waves already addressed much of this. |
| `universal-fork-join-pool-nim` 1.3.0 | **Poor fit for runner changes.** In-process parallelism; adding inner threads can oversubscribe the 8 outer workers. |
| `universal-fp-state-hash-nim` 1.0.0 | **No fit for compile keys.** Normalizes signed zero; use the runner's exact SHA-256. |

Check new candidates again during Cycle 281 profiling. Any improvement goes through `cg/`, then validation and local check-in with `--no-publish`; project code imports the widget from `cg/`. No direct edits to `.cartograph/library`, and no deployment, release or merge.

## 6. Draft Slice 71 specification direction

Keep the existing parallel `nimble test`, 8 workers, per-file caches, serial mode and resume mode.

- **D1 — Diagnose and instrument.** Record compile/run sums as today and add child-process CPU time where portable. Classify runs as unchanged, partially changed, broad source rebuild, or missing/incompatible cache. Keep historical JSON readable. Exclude broad rebuilds only from comparable noise statistics, never automatically from strict enforcement.
- **D2 — Verified binary reuse.** On a fresh default run, reuse a binary only when a versioned compile key matches exactly, the previous compilation succeeded, and the binary SHA-256 matches. Always execute every test. Save and restore the original compiler log so log comparison remains valid. Add `--rebuild` to force compilation. A failed or interrupted compile must invalidate the entry.
- **D3 — Per-file dependencies.** Probe recording each test binary's actual source dependencies, including imports, includes, compile-time reads, configuration files, macros that import modules, and external C/FFI inputs. If a used dependency is unchanged, reuse that file's binary even when another test or unrelated module changed. Fall back to the current global key whenever dependencies are incomplete or ambiguous. Do not weaken resume correctness.
- **D4 — Compiler work after broad changes.** Measure whether moving included free-surface code into separate modules reduces frontend time. Preserve the public API and mixin behavior documented in `world.nim`. Test Nim IC only as an isolated experiment. Do not merge test files in a way that loses crash isolation. Keep separate writable caches.
- **D5 — Exact execution improvements.** Profile Slices 68, 66, 57, 70 and 56 with the existing sampler `vault/prototypes/cycle273_cpu_sampler.py`. Reduce allocations and copies, reuse preallocated scratch, and cache only exact pure results. Reuse identical snapshot fixture preparation only if every assertion, thread mode and precision still executes independently.
- **D6 — Runner self-tests.** `test_slice69_test_budget` and `test_slice59_test_runner` create temporary runner fixtures. Share immutable fixture builds only where each case retains isolation and all injected failures. Do not drop adversarial cases.
- **D7 — Secondary sharding.** Retain current shards. Add shards or reprioritize late shards only if the measured end tail justifies it. Sharding is not counted as a reduction in total work.
- **D8 — Budget policy.** Keep 600 s target and 660 s strict limit. Acceptance must report a fresh full parallel run at 8 workers in which every file is compiled normally (using `--rebuild` or an equivalent forced-compilation path with warm Nim caches), comparable to Slice 70's 664.7 s run. This prevents a run that reuses all binaries from concealing an unresolved regression. Separately report a repeated default run and a run after a broad source edit. If Cycle 281 shows the forced-compilation path cannot meet 600 s, freeze an explicit decision before building; do not change limits after seeing results. Update `tests/time_budget.tsv` only through explicit strict `--update-time-budget` after success.

Preserve default runtime checks and stack/line traces. No `-d:danger`, `-d:release`, blanket checks changes, or `-ffast-math`; keep `-ffp-contract=off`. Do not reduce assertions, tolerances, seeds, grids, step counts or either precision.

## 7. Draft acceptance gates

| Gate | Requirement |
|---|---|
| S71-1 coverage | Parallel `nimble test`: all original 87 files and every named baseline test, plus new tests; at least 1084 OK, 0 failures; exact shard unions. |
| S71-2 time | Full forced-compilation incremental run at 8 workers ≤ 600 s target, ≤ 660 s strict maximum; proposed margin goal 550 s. One manual confirmation run allowed under the existing noise policy. |
| S71-3 identity | `tools/compare_test_logs.nim`: all baseline physics output identical after the predeclared timing-only normalization of Note 275. Split tests, if any, get an explicit mapping that preserves every original assertion. |
| S71-4 safe reuse | Unchanged binaries may skip compilation; every test still runs. Any changed input, corrupt binary, missing file or unknown metadata causes recompilation. |
| S71-5 reporting | Reconstruct the Slice 70 broad-rebuild case in a fixture and verify it is reported distinctly; a broad rebuild over 660 s still fails strict mode. History remains readable. |
| S71-6 modes | Serial, `--only`, `--debug`, `--fast`, custom flags, `--no-shards` and `--resume` retain existing behavior. |
| S71-7 world | End-to-end f32/f64 world `step()`, `stepParallel()` and `tryStep()` hashes and allocations unchanged. |
| S71-8 cost | New Slice 71 tests themselves should use ≤ 60 s of worker time; reuse fixture binaries where safe. |
| S71-9 packaging | Local `nimble install` and all `nimble verify_pkg` modes pass; no duplicate widget implementations. |
| S71-10 adversarial | The sweep in §8 passes, and existing Slice 59 and Slice 69 runner tests remain green. |

## 8. End-to-end and adversarial test plan

**World end-to-end test.** Add `tests/test_slice71_test_throughput.nim`, auto-discovered by the default parallel runner, with a tracked `.nims` if it needs specific flags. Use a temporary project containing small test binaries that import the real engine. Build and run rigid-body stacks, PBF/mooring, Eulerian two-way coupling and free-surface liquid through `step()`, `stepParallel(T1/T4)` and `tryStep()`, in f32 and f64. Run the temporary suite twice: first run compiles; second run may reuse binaries but must execute the tests again. Compare full world hashes, snapshot round trips and rejection/rollback on non-finite input. Then change one engine dependency and confirm the dependent binary rebuilds and produces the changed behavior.

**Adversarial sweep.** Cross worker counts 1, 2, 4 and 8 with fresh, resume and forced-rebuild modes, using a compact set of shared fixtures to control cost:
- Change, with identical file size and preserved modification time: test source, imported module, included file, transitive dependency, widget source, per-test `.nims`, root config, compiler flags and relevant environment variable.
- Add or remove a module that changes import resolution; change a symlink target; change compile-time external input; use unknown or truncated dependency metadata.
- Delete, truncate or alter a cached binary or metadata; use legacy metadata; interrupt during compilation; make recompilation fail after a previously successful build. A stale binary must never produce a pass.
- Inject an assertion failure, crash, missing test, duplicate shard output and timeout into both newly compiled and reused binaries. The failing test must still fail on a repeated run.
- Mutate shard partitions and add a new test; verify every test runs exactly once.
- Feed zero, negative, NaN, infinite, missing and extreme timing values to budget/classification functions; test threshold equality at 600 and 660 s.
- Verify that adding compile reuse does not turn a fresh run into a resumed test-result run, and that failed runs cannot update `time_budget.tsv`.

Finish with the full parallel `nimble test -j:8 --budget:strict` under the D8 protocol, plus world tests under ARC and ORC and package verification.

## 9. Plan for Cycles 281 and 282

**Cycle 281 (Slot 1):**
1. Save baseline timing records outside `/tmp`. Run paired, alternating old/new probes on at least one debug file and optimized files from Slices 66, 68, 57 and 70, in isolated caches.
2. Measure binary-hashing and key-computation overhead, and prototype dependency capture. Measure how many test files depend on each commonly changed module.
3. Profile the largest execution families and try one or two exact runtime optimizations.
4. Measure whether splitting the included free-surface modules changes compile time; try IC only if time permits.
5. Simulate the combined measured changes at 8 workers and report separate projections for forced compilation, unchanged reruns and broad source edits.

**Cycle 282 (Slot 2):** freeze D1–D8, key schema, fallback rules, acceptance protocol, named test inventory and widget changes. Build in Cycle 283.
