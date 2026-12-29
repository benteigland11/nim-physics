# 282 — Slice 71 Probes: Verified Binary Reuse and Runtime Hot Spots

*Cycle 281 (Slot 1) — Build Slice 71, odd Hardening/Usability/Performance/External Validation track. Base: main at 2bc2868. Nim 2.4.4, 8-core shared box. Follows Note 281. Proposed design; freeze in Cycle 282.*

## 1. Result

Verified reuse of compiled binaries is practical and cheap compared with invoking Nim on unchanged tests. The compiler can report actual transitive imports and includes during the same invocation that builds the executable. Every cache hit in the execution probes still ran the test.

Binary reuse mainly helps unchanged reruns and edits to individual tests. **86 of 87 test files depend on `world.nim`**, including the simple collision test. After a world edit, per-file dependency tracking would save almost nothing. A forced-compilation acceptance run still needs execution-time improvements.

No production runner, engine source, test, or widget was changed. The suite's tests were not removed, skipped or weakened.

## 2. Baseline and top ten tests

`vault/prototypes/cycle281_logs/baseline_runs.tar.gz` preserves summaries, manifests, phases, results, individual test timings and budgets from both Slice 69 runs and both Slice 70 runs, plus `build/test_runs/history.jsonl`: 25 files, 156,224 bytes compressed. `baseline_manifest.json` records source locations and SHA-256 hashes. This wake did not rerun the full suite.

Slice 70 warm run, sorted by total phase time, with shard execution times summed:

| Test file | Compile s | Run s | Total s | Compile share |
|---|---:|---:|---:|---:|
| `test_slice57_snapshot_subsystems` | 23.781 | 503.394 | 527.175 | 4.51% |
| `test_slice56_mooring_cables` | 21.803 | 261.222 | 283.025 | 7.70% |
| `test_slice66_eulerian_sweep64` | 6.961 | 229.514 | 236.475 | 2.94% |
| `test_slice66_eulerian_flows` | 12.354 | 164.313 | 176.667 | 6.99% |
| `test_slice66_eulerian_sweep32` | 4.485 | 153.166 | 157.651 | 2.84% |
| `test_slice15_multiphysics_morton` | 10.416 | 139.120 | 149.536 | 6.97% |
| `test_slice66_eulerian_grid` | 20.750 | 127.523 | 148.273 | 13.99% |
| `test_slice65_snapshot_wave4` | 15.629 | 125.629 | 141.258 | 11.06% |
| `test_slice70_free_surface` | 10.206 | 127.903 | 138.109 | 7.39% |
| `test_slice14_pbf_fluid` | 26.477 | 108.453 | 134.930 | 19.62% |

These ten files used 152.862 s compiling and 1,940.237 s running; 92.70% of their work was execution. All 87 files are in `vault/prototypes/cycle281_logs/per_file_timing.tsv`.

## 3. Dependency capture

Probes used an exported copy of HEAD in `/tmp/c281_probe/proj`, isolated Nim caches, `--parallelBuild:1` and `nice -n 10`. Each test retained its tracked `.nims` settings.

| Method | Observed result | Decision |
|---|---|---|
| Normal `nim c` with `--hints:on --hint:all:off --processing:filenames --listFullPaths:on` | Builds the executable and prints imports and includes with full paths, including a macro-generated import in the fixture. | **Use this.** Remove only recognized processing lines from saved compiler logs. |
| `--hints:off --processing:filenames` | Printed no module list. | Never accept an empty dependency list. |
| `--listFullPaths:on` | Changes filename display only. | Not a dependency mechanism by itself. |
| `--genScript` (deprecated alias `--genDeps`) | Writes `<nimcache>/<project>.deps` but does not build the executable. Initial passes: collision 5.738 s, Slice 66 flows 14.189 s, Slice 57 snapshots 15.659 s. Separate Slice 22 pass: 23.972 s. | Verification only; avoid a second compiler pass in the runner. |
| `nim genDepend` | Tiny program exited 1 after 0.577 s because Graphviz `dot` is not installed; it wrote `.deps` and `.dot` before failing. | Reject for automation. |
| Nim cache JSON | Contains linked objects and configuration paths, rather than a direct complete source list. | Offline analysis only. |

| Test | Files from processing output | Project files | Comparison with `--genScript` |
|---|---:|---:|---|
| `test_collision` | 249 | 133 | no project-file differences |
| `test_slice22` | 249 | 133 | identical full sets |
| `test_slice66_eulerian_flows` | 251 | 135 | no project-file differences |
| `test_slice57_snapshot_subsystems` | 250 | 133 | no project-file differences |

In an additional collision comparison, removing processing lines left no other diagnostics in either the normal or capturing build. The runner already uses `--hints:off` normally.

### Survey of all 87 tests

`cycle281_dependency_survey.py` decoded linked objects from existing `build/nimcache/<test>/<test>.json` files and added textual closure over project imports, includes and exports. Its project dependency sets exactly matched compiler output for collision, Slice 66 flows and Slice 57 snapshots. Use this survey only to estimate impact; production should use compiler-reported dependencies.

| Changed file | Dependent tests | Baseline compile work repeated s | Compile work potentially reusable s |
|---|---:|---:|---:|
| `src/nim_physics/dynamics/world.nim` | 86 / 87 | 1,401.452 | 2.068 |
| `src/nim_physics/fluid/eulerian_free_surface.nim` | 86 / 87 | 1,401.452 | 2.068 |
| `cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib.nim` | 86 / 87 | 1,401.452 | 2.068 |
| `src/nim_physics/dynamics/snapshot.nim` | 80 / 87 | 1,350.239 | 53.281 |
| `cg/universal_parallel_test_runner_nim/src/parallel_test_shards.nim` | 2 / 87 | 24.095 | 1,379.425 |
| `tests/test_slice57_snapshot_subsystems.nim` | 1 / 87 | 23.781 | 1,379.739 |

Only `test_slice59_test_runner` does not depend on `world.nim`.

## 4. No-op compilation versus cache hit

Round 1 compiled before checking the cache; round 2 reversed that order. Each cache value is the median of three Python prototype lookups. Each lookup hashes all dependencies, the Nim executable, configurations, widget metadata, module-name inventory and test binary.

| Test | Plain warm s | Warm with capture s | No-op compile rounds 1 / 2 s | Cache lookup rounds 1 / 2 s |
|---|---:|---:|---:|---:|
| `test_collision` | 4.105 | 4.411 | 5.264 / 4.890 | 0.0416 / 0.0409 |
| `test_slice22` | 18.425 | 17.957 | 21.288 / 21.695 | 0.0619 / 0.0549 |
| `test_slice66_eulerian_flows` | 11.347 | 11.175 | 11.188 / 11.571 | 0.0484 / 0.0706 |
| `test_slice57_snapshot_subsystems` | 17.036 | 14.897 | 14.568 / 16.850 | 0.0648 / 0.0505 |

All cache lookups hit. Every compilation recorded in this main probe changed zero generated C and object files. One-minute load averages ranged from 3.02 to 4.49. Capture overhead cannot be separated reliably from timing variation in these measurements.

Adding an unused procedure to the copied `world.nim` rebuilt `test_slice22` in 22.382 s, without changing generated C. This is not a measurement of a broad optimized rebuild.

Both `test_collision` and `test_slice22` executed twice; the second execution used a verified cached binary. Their outputs were byte-identical, with 18 and 20 OK respectively.

Mutations in the copied project invalidated all four entries when changing `world.nim`, the included free-surface file, widget source, widget metadata, root configuration or a command-line define. Editing only `test_collision.nim` invalidated only that test. Editing only the Slice 66 flows configuration invalidated only that test. Restoring original contents restored all four hits.

### Hashing with the actual Nim runner code

`cycle281_hash_probe.nim` calls the installed runner widget's `sha256Hex` and `canonicalKey`. It was built with `-d:release`, as Nimble builds the runner.

| Input | Files | Bytes | Three rounds s | Median s |
|---|---:|---:|---|---:|
| Tracked regular files in `src`, `tests`, `cg`, `tools` and root configuration | 686 | 6,239,003 | 0.0362 / 0.0350 / 0.0360 | 0.0360 |
| Existing baseline test binaries | 87 | 730,113,512 | 5.1949 / 3.7608 / 3.5340 | 3.7608 |
| Nim compiler executable | 1 | 13,527,352 | 0.0664 / 0.0655 / 0.0650 | 0.0650 |

The source list covers tracked regular files, not necessarily every file in the runner's directory walk. **Binary verification dominates hashing cost.** Hash shared inputs once per run and verify binaries in the existing workers using bounded streaming reads. Do not use modification times as proof of unchanged contents.

## 5. Adversarial prototype sweep

`cycle281_cache_probe.py` used a small Nim fixture containing transitive imports, an included file, a macro-generated import, conditional imports and a widget. All **45 cache-decision checks** matched expectations: 33 compilations and 12 hits. There was also one deliberate interruption.

- Content edits with the same size and restored modification time invalidated transitive imports, includes, macro imports and widget sources; rebuilt programs printed changed values.
- Changing a define rebuilt the program. Enabling a conditional branch added its imported module.
- Adding/removing per-test configuration and changing root configuration rebuilt. Shadowing changed output 1 → 2 → 1. Retargeting a symlink and then editing its target changed output 6 → 7 → 8.
- A flipped binary bit, removed executable permission, truncated metadata and a missing binary each caused recompilation.
- SIGKILL during forced rebuilding left no valid metadata; the next run rebuilt. Failed and repeated failed compilations did not execute the old binary. Repairing the source rebuilt.
- A reused binary whose runtime assertion failed still exited 1.
- An unrelated module edit reused the binary and executed the test again.
- A fixture using `staticRead` fell back to a global key and rebuilt after its external data changed.

The prototype does not cover all production modes, actual compiler upgrades or concurrent runners.

## 6. Runtime profiles and exact stencil experiment

`cycle281_profile_probe.py` samples the CPU clock at 99 Hz, based on the Cycle 273 sampler. It corrects ring-buffer sizing and wraparound errors encountered in that sampler's `execute` implementation. Values are flat self samples, not call stacks.

| Selected complete test | Wall s | Samples | Largest self-time functions |
|---|---:|---:|---|
| Slice 66 f64 S66-6 buoyant smoke plume through `PhysicsWorld.step()` | 35.064 | 3,460 | `applyPoisson` 1,248 (36.1%); `sampleComp` 1,014 (29.3%); `compAt` 273 (7.9%); `cgSolve` 219 (6.3%) |
| Slice 57 f64 S57-2 rollback loop and steady-state allocations | 18.921 | 1,863 | `solveMoorSegmentEnv` 367 (19.7%); `libm` 297 (15.9%); vector arithmetic; `solveRodElement` 88 (4.7%) |

Both tests passed. Fluid pressure and sampling already have interior fast paths. The snapshot profile mostly contains simulation work, consistent with Note 274.

### Poisson microbenchmark

`cycle281_poisson_probe.nim` precomputes stencil information for a fixed closed 24×48×24 grid containing scattered solid and open cells. Neighbor sums retain their original order. Seven alternating rounds performed 100 applications each, with optimized C and default Nim checks.

| Precision | Original median s | Precomputed median s | Speedup | Bit mismatches |
|---|---:|---:|---:|---:|
| float64 | 0.077059 | 0.024332 | 3.17× | 0 / 27,648 |
| float32 | 0.055795 | 0.014713 | 3.79× | 0 / 27,648 |

This is **only a microbenchmark**. Its auxiliary arrays are wasteful, and its implementation supports only a closed, nonperiodic grid. Production code should keep compact per-cell data, use the existing general path for periodic and open boundaries, and rebuild cached data if the mask, dimensions or boundaries change. Do not serialize derived cache data into snapshots. Preserve bitwise output and zero-allocation steady state.

## 7. Projections

Arithmetic projections from the Slice 70 warm record; these are not new full-suite runs. Adjusted values divide by eight and by the recorded utilization of 98.52%.

| Scenario | Work s | Work / 8 s | Adjusted s |
|---|---:|---:|---:|
| Forced compilation, no runtime improvement | 5,239.15 | 654.89 | 664.7 |
| Unchanged run, all binaries reused, plus 3.761 s binary hashing | 3,839.39 | 479.92 | 487.1 |
| Edit only `test_slice57_snapshot_subsystems`, same hashing allowance | 3,863.17 | 482.90 | 490.2 |
| Broad `world.nim` edit, no runtime improvement | about 5,239.15 | about 654.89 | about 664.7 |

These estimates omit some overhead and new tests. The adjusted values also apply the utilization factor to serial hashing, which is a small additional approximation.

With forced compilation and runtime-only improvements, reaching 600 s requires reducing runtime by at least 11.45% ideally, or about 13.30% after accounting for recorded utilization. **This wake did not show that forced compilation meets 600 s.**

Recommend that Cycle 282 retain the 600 s target, 660 s strict limit and forced full `--rebuild` run as primary acceptance. If that run fails, keep OQ-S70-10 open even if a reused-binary run is faster. Report forced, unchanged and broad-edit runs separately. Any additional acceptance measurement must be defined before building.

## 8. Refined Slice 71 API and specification

### D1 — Runner interface

- Default fresh `nimble test` reuses verified binaries and **executes every selected test and shard**.
- `--rebuild` forces normal compilation of all selected files, retaining existing Nim caches. It works with serial mode, `--only`, `--debug`, `--fast`, `--flags` and `--no-shards`.
- Reject `--resume --rebuild` with exit code 2.
- Preserve `--resume` result behavior and initially retain its existing conservative global resume key. Any binary used by a partial resume must pass binary verification.
- Include runner cache-schema version in keys. Initially, changes anywhere under `tools/` invalidate all entries.

### D2 — Key and pure widget API

Extend `cg/universal_parallel_test_runner_nim` with a pure `parallel_test_binary_cache.nim` module exported through `parallel_test_runner_lib.nim`. Keep file and process I/O in `tools/run_tests.nim`.

~~~nim
type
  DependencyMode* = enum dmExact, dmGlobal
  InputIdentity* = object
    path*, kind*, contentSha256*, linkTarget*, canonicalPath*: string
  CompileInputs* = object
    mode*: DependencyMode
    testName*, workingDirectory*, compilerMode*: string
    effectiveArgs*: seq[string]
    toolchain*, configs*, dependencies*, widgets*: seq[InputIdentity]
    moduleInventory*, environment*: seq[string]
    globalSources*: string
  ReuseDecision* = enum rdHit, rdMissing, rdInvalid, rdInputsChanged,
                         rdBinaryChanged, rdLogChanged, rdForced

func compileInputKey*(inputs: CompileInputs): string
proc decideBinaryReuse*(metadataText, currentKey, binarySha256, compileLogSha256: string;
                        binaryExecutable, forceRebuild: bool): ReuseDecision
~~~

Use existing `canonicalEncode`, `canonicalKey` and exact SHA-256, with schema `s71-v1`. Sort unordered inventories; preserve argument order.

Include in the key:
1. Schema, test name, working directory and compiler mode.
2. Ordered effective compiler arguments: defines, undefines, paths, imports, optimization, memory management and checks. Exclude output/cache locations and `parallelBuild` as the current runner does.
3. Nim executable path, content hash and full version; existing C compiler identities; host OS and architecture.
4. Root test and every compiler-reported import and include, including standard-library files. Record content, symlink target and canonical path.
5. `widget.json` and version for each dependent widget, plus any additional widget assets consumed by compilation.
6. Presence and content of root, ancestor, system, user and per-test configuration files (`config.nims`, `nim.cfg`, per-test `.nims`, `.cfg`, `.nimcfg`).
7. Inventory of module names and symlinks across search paths, detecting newly added or removed modules that change import resolution. Editing a file's content changes only dependent entries; adding a test may conservatively invalidate more entries.
8. Existing compiler-related environment variables, distinguishing absent from empty. Do not write environment values into reports.

A hit also requires completed metadata, an executable binary with matching SHA-256, and a matching saved compiler log. Restore that log to the current run directory. Compute shared input hashes once per invocation.

### D3 — Fallback

- Legacy `s69-v2` metadata, missing metadata, unknown schema, duplicate or unknown fields, empty dependencies or malformed data: recompile.
- Unsupported input that is nevertheless covered completely by the existing global source key: use a global entry.
- Arbitrary compile-time reads, subprocesses, environment access, external files outside tracked roots, or FFI inputs not covered by global tracking: compile normally and do not save reusable metadata unless those inputs are explicitly tracked.
- Scan conservatively for `staticRead`, `slurp`, `gorge`, `gorgeEx`, `staticExec`, compile-time file and environment access, directory enumeration, `{.compile.}`, `{.link.}` and local headers.
- Custom `--path`, `--lib`, `--import`, `--include` and compiler overrides must include all affected inputs or disable reuse. Restrict user-supplied `--genScript`, `--genDeps` and conflicting diagnostic switches.
- No `staticRead`, `slurp`, `gorge` or `staticExec` occurrences were found in the tracked engine, widget and test sources scanned; future code still needs fallback.

### D4 — Publication and interruption

1. Take an exclusive lock for the build directory to prevent concurrent runners from replacing binaries.
2. Snapshot inputs before compilation.
3. Before any miss or forced rebuild, delete old metadata. If deletion fails, fail that job.
4. Compile to a temporary output. On compile failure or timeout, leave no valid metadata and run no old binary.
5. Recheck inputs after compilation. If they changed during compilation, fail the job without publishing reusable metadata.
6. Move the binary into place atomically, save the compiler log atomically, and write completed metadata last atomically.
7. Create fresh test-result logs and execute all shards. Binary reuse must not set `reusedShards` or reuse test results.

### D5 — Reporting and budgets

Preserve readable legacy `cache_class` and add `source_change_class`:
- `unavailable` if at least half of selected files lack compatible previous metadata;
- otherwise `broad` if at least half have changed compile inputs;
- otherwise `partial` if any selected file changed;
- otherwise `unchanged`.

Record forced rebuilding separately, plus counts of compiled, reused, changed and failed files. Compare against prior identities even during forced rebuilds. Record child CPU time on POSIX when available.

Use `universal-bench-stats-nim` for separate histories of forced incremental, broad and reused-binary runs. Exclude broad runs only from comparable noise statistics.

**Fresh runs reusing binaries remain strictly budget-enforced.** The current runner exempts runs when `anyReused` is true because `reusedShards > 0`; binary reuse must not trigger that exemption. Broad rebuilds also remain strictly enforced.

Permit `--update-time-budget` only after a successful full forced-compilation run. Preserve historical compilation estimates for scheduling when recording reused runs.

### D6 — Runtime work

Prioritize a compact exact Poisson stencil in `universal-mac-grid-poisson3d-nim`. Then inspect `sampleComp`/`compAt` and invariant coefficients in `universal-mooring-cable3d-nim`, preserving floating-point order. Apply one optimization at a time and compare outputs. Retain all checks, traces, shards and `-ffp-contract=off`.

## 9. End-to-end and adversarial test plan

Add auto-discovered `tests/test_slice71_test_throughput.nim`, targeting ≤ 60 s worker time by sharing safe immutable fixture builds. Preserve all existing Slice 59 and Slice 69 checks; adjust only expectations that every fresh run invokes the compiler, and still verify actual compiler invocations and execution.

### End-to-end

1. In a temporary project, run tests importing the real engine in f32 and f64: rigid-body stacks, PBF/mooring, Eulerian coupling and free-surface liquid.
2. First parallel run compiles each file and exercises `step()`, `stepParallel(T1/T4)` and `tryStep()`.
3. Repeat unchanged: zero compiler invocations and every test executes again, verified by runtime counters. Compare world hashes, compiler diagnostics, snapshot round trips and non-finite rejection/rollback.
4. Use `--rebuild` and verify all files compile and all tests execute.
5. Edit one isolated test and verify only its dependents rebuild. Edit a shared engine dependency and verify all dependents rebuild and expose changed behavior.
6. Repeat a sharded fixture and verify exact shard unions with one compiled binary.
7. Run full `nimble test -j:8 --rebuild --budget:strict`, a repeated default full run, and a reported broad-edit run. Use `tools/compare_test_logs.nim`. Require all original 87 files, all 1,084 baseline OK tests and new tests. Run local `nimble install`, every `nimble verify_pkg` mode, and ARC/ORC world tests.

### Adversarial sweep

Distribute compact fixtures over 1, 2, 4 and 8 workers:
- Edit root test, direct import, transitive import, nested include, macro-generated import, template-only module and widget source, including same-size edits with restored modification times.
- Change widget metadata/version, compiler identities, root/ancestor/per-test configs, debug/fast modes, defines, undefines and captured environment variables.
- Add/remove shadowing modules, reorder search paths, introduce/retarget/break symlinks, and delete dependencies.
- Change compile-time data and environment; unknown external inputs must disable reuse.
- Delete, truncate or corrupt binary, metadata and saved compiler log; remove executable permission; test duplicate JSON keys, unknown fields, wrong types and legacy schemas.
- Interrupt before compilation, during compilation, after moving the binary, before publishing metadata, and during test execution. Restart fresh and resumed runs.
- Fail recompilation after a previous success and repeat the failure; never execute stale output.
- Modify a source during compilation; do not publish a reusable entry.
- Run two runners on one build directory; require serialization or rejection.
- Inject assertions, crashes, timeouts, missing tests and duplicate shard output into newly compiled and reused binaries; all must fail.
- Add tests and alter shard plans; verify every test executes exactly once.
- Reconstruct broad-rebuild classification. Check values below, at and above 600 and 660 s and invalid timing inputs. Verify broad and reused runs still fail strict mode above 660 s, old history remains readable, and only successful eligible forced runs update `tests/time_budget.tsv`.

## 10. Cartograph

`.cartograph/departments` and `.cartograph/library` were already linked. The only department is `woodworking`, which is unrelated. Searched 61 current widget manifests; recursive searches also encounter historical versions. Source trees of all 56 installed `cg/` widgets match the library.

| Widget | Fit |
|---|---|
| `universal-parallel-test-runner-nim` 1.1.0 | **Primary.** Existing exact SHA-256, canonical keys, strict JSON, scheduling, budgets and log comparison. Extend for reuse decisions and classification. |
| `universal-bench-stats-nim` 1.0.0 | **Secondary.** Compute separate timing histories through the runner. |
| `universal-fp-state-hash-nim` 1.0.0 | **Unsuitable for cache keys.** FNV-1a state hash normalizes signed zero. |
| `universal-binary-codec-nim` 1.0.0 | **Unsuitable as primary cache integrity check.** CRC-32C is for snapshot data. |
| `universal-spatial-hash3d-nim` 1.2.0 | **Unsuitable for cache keys.** Spatial broad-phase structure. |
| `universal-mac-grid-poisson3d-nim` 1.2.0 | **Primary runtime optimization.** `applyPoisson` accounted for 36.1% of fluid samples. |
| `universal-mooring-cable3d-nim` 1.0.0 | **Runtime candidate.** `solveMoorSegmentEnv` accounted for 19.7% of snapshot samples. |
| `universal-cosserat-rod3d-nim` | **Secondary runtime candidate.** Rod solving appeared in the snapshot profile. |
| `universal-hertz-mindlin-contact-nim` 1.1.0 | **Pattern only.** Existing exact-result cache. |
| `universal-fork-join-pool-nim` 1.3.0 | **Not selected.** Existing runner workers can verify binaries. |

No dedicated content-addressed build-cache widget was found. Implement future reusable changes in `cg/`, validate them, and check them in locally with `--no-publish` following project rules. Nothing was installed or changed in Cartograph.

## 11. Scope not covered

This wake focused on reuse, dependencies and two runtime profiles. It did not repeat paired old/new comparisons across all test families, measure splitting included free-surface modules, try incremental Nim compilation, or run the full suite. The forced-compilation time gate remains open.

## 12. Sources

1. `vault/281-slice71-test-suite-throughput-research.md` and `vault/275-slice69-wall-time-spec-freeze.md`.
2. Nim Compiler User Guide: https://nim-lang.org/docs/nimc.html . Installed Nim 2.4.4: `/home/box/.local/nim/compiler/main.nim`, `commands.nim`, `modulegraphs.nim` and `extccomp.nim`.
3. A. Mokhov, N. Mitchell and S. Peyton Jones, "Build systems à la carte", ICFP 2018. https://www.microsoft.com/en-us/research/publication/build-systems-la-carte/
4. Bazel remote caching. https://bazel.build/remote/caching
5. `tools/run_tests.nim`: `computeSourceKey`, `binaryMatches`, `compileFile` and final budget accounting.
