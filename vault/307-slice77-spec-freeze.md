# 307 — Slice 77 Spec Freeze: Grouped Compilation, Exact Fluid Kernels and Cheaper Verification

*Cycle 306 (Slot 2) — Build Slice 77, odd Hardening/Usability/Performance/External Validation track. Base: main at 77b7265. Nim 2.4.4, 8-core shared box. **SPEC FROZEN for the Cycle 307 (Slot 3) build.** This note supersedes differing proposals in Notes 305 and 306. This wake changed no production code.*

## 1. Decision and evidence

Restore the default full suite to **600 s target / 660 s strict** at 8 workers. Every existing test continues to execute in both precisions. The Slice 76 baseline is 789.4 s, 120 files, 1208 OK, 6189.0 worker-s (Note 305). Note 306 projected 723.7 s with fluid and hashing changes alone. The additional source of savings frozen here is **grouped compilation with one isolated process per original test file**.

Only short, isolated probes were run in this wake. Raw data and generators are under `vault/prototypes/cycle306*`.

### P1 — Grouped compilation

`cycle306_group_probe.py` compiled `test_slice76_kernel`, `test_slice76_kernel32` and a combined program containing both, in an isolated copy, with `--opt:speed --parallelBuild:1`. Each value is one measurement.

| Build | f64 s | f32 s | Separate sum s | Combined s |
|---|---:|---:|---:|---:|
| Cold Nim cache | 15.546 | 13.279 | 28.825 | 15.005 |
| Unchanged warm Nim cache | 4.975 | 5.509 | 10.484 | 5.478 |

The combined build took 47.9 % less time cold and 47.8 % less warm. Its 10 tests passed, and its output was the concatenation of the two standalone outputs. A second build, `cycle306_dispatch.nim`, embedded the unchanged original files and selected one member per process: f64 and f32 outputs were each **byte-identical** to standalone. That dispatch build reused a copied cache and took 13.499 s; it is a correctness check, not a comparable timing. `cycle306_scope.nim` confirmed that two block scopes can declare the same type, variable and procedure names independently.

A textual survey found 19 precision pairs, all with recorded matching runner flags. With literal includes supported as well, a conservative eligibility survey found **109 files in 29 groups of at most four**, accounting for **1535.3 s** of baseline compilation. Eighty-five files and 1232.0 s remain eligible without any include expansion (`cycle306_logs/groups_without_includes.json`). Eligibility must be rechecked by the production parser. The paired kernel probe is a small, favorable case.

### P2 — Generated-C overlap

`cycle306_generated_c.py` hashed 12,595 linked generated C files (2,829,387,044 bytes). Files with the same name, per-file configuration and exact bytes accounted for 2,933 duplicates and 82,781,035 bytes (**2.93 %**). A cross-test cache of byte-identical generated C objects is **not adopted**.

### P3 — Poisson fusion

`cycle306_fused_poisson.nim` compares baseline Slice 76, the Note 306 boundary-Poisson change, and that change plus fused ordered dot products and a cached initial operator. One warmup round was discarded; five alternating rounds followed, 12 solves each. Values are median milliseconds per operator solve with up to 60 CG iterations. This is a kernel microbenchmark.

| Case | Precision | Baseline ms | Note 306 ms | Fused ms |
|---|---|---:|---:|---:|
| open 16×12×10 | f64 | 1.5405 | 1.0146 | 0.8412 |
| periodic, closed 16×12×10 | f64 | 2.1956 | 1.3183 | 1.2367 |
| full closed 12×10×8 | f64 | 1.1557 | 0.6202 | 0.5969 |
| thin 1×5×7 | f64 | 0.0127 | 0.0063 | 0.0048 |
| open 16×12×10 | f32 | 1.5178 | 0.9323 | 0.8325 |
| periodic, closed 16×12×10 | f32 | 1.5931 | 0.9192 | 0.8587 |
| full closed 12×10×8 | f32 | 0.8976 | 0.5420 | 0.4676 |
| thin 1×5×7 | f32 | 0.0216 | 0.0101 | 0.0083 |

**0 mismatches in 135,380** bitwise comparisons; plain and operator solvers also agreed on iteration counts and residual bits. Fusion improved on Note 306 by 3.8–17.1 % in the six larger cases.

### P4 — Source analysis

`cycle306_analysis.nim`: 560 `src/`, `tests/` and `cg/` Nim sources, 6,645,306 bytes; median of three runs. Pure analysis took **269.795 ms**. Pure-Nim SHA-256 of the same contents took **30.632 ms**. Rereading each file, hashing it with pure Nim and looking up cached analysis took **36.357 ms**, with **0 analysis mismatches**. 1,000 canonical-path resolutions took 2.476 ms. The 114 current binary metadata files contain 29,861 dependency entries referring to 408 unique paths. Source analysis is therefore a confirmed target for content-keyed reuse.

## 2. R — Exact runtime changes

Public physics APIs, step ordering, tolerances, iteration limits, summation order and stopping rules stay unchanged. `-d:cgReferenceKernels` retains the original algorithms. Do not serialize derived caches.

### R1 — Poisson and CG: `universal-mac-grid-poisson3d-nim` **1.3.0 → 1.4.0**

File: `cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib.nim`.

1. Integrate Note 306's boundary path into `applyPoissonPrepared`: use the cached neighbor bits and diagonal prepared by `preparePoissonStencil`; maintain `ix, iy, iz` incrementally, including for non-fluid cells. Neighbor order remains −x, +x, −y, +y, −z, +z.
2. Add a static fusion parameter to the private prepared operator:
   ```nim
   proc applyPoissonPrepared[T: SomeFloat; fused: static bool = false](
     g: GridDims; mask: openArray[uint8]; x: openArray[T];
     y: var openArray[T]; s: CgScratch[T]): T
   ```
   When `fused`, accumulate `dq += x[c] * y[c]` immediately after each fluid cell, in ascending cell order, and return the accumulator. Use a local accumulator. Update all private call sites; keep only one optimized stencil body.
3. In `cgSolve` and `cgSolveOp`, use fused application and dot product when there is no extra operator. For any other `Op`, apply Poisson, then preserve `applyExtra(op, s.d, s.q)`, then call `dotFluid`. The extra operator must observe the same inputs and complete before the dot product.
4. When the system is non-singular, fuse `rr2` into the update loop after writing the new `s.r[c]`. When singular, retain update → `removeFluidMean` → separate dot product, in that order.
5. Use the cached operator for the initial residual in both solvers. Prepare the stencil before that initial application and reuse it throughout the iterations; remove the later duplicate preparation. Do not skip the arithmetic based on initial values. Leave `trueResidualOp` unchanged.
6. `applyPoisson` and `applyPoissonCached` keep their public signatures. `CgScratch` may gain only unexported, nonserialized data.

The prototype in `cycle306_logs/fused_poisson.patch` also calls cached application for the diagnostic `trueResidualOp`; **do not copy that unrelated hunk**. Implement the specification above, not the prototype verbatim.

### R2 — Velocity-only sampling: `src/nim_physics/fluid/eulerian_grid.nim`

Replace `sampleComp` with one private implementation:

```nim
proc sampleCompCore[T; withExtrema: static bool](
    f: EulerianFluid[T]; arr: openArray[T]; c: int; pos: array[3, T];
    mn, mx: var T): T {.inline.}

proc sampleComp[T](f: EulerianFluid[T]; arr: openArray[T]; c: int; pos: array[3, T];
                   mn, mx: var T): T {.inline.} =
  f.sampleCompCore[T, true](arr, c, pos, mn, mx)
```

Guard only the extrema assignments with `when withExtrema or defined(cgReferenceKernels)`. Keep all interpolation expressions and ordering. Switch to the no-extrema instance at exactly these callers, which discard both extrema:
- `sampleVelGrid` (three components);
- `advectVelocity`, MacCormack backward sample (current line 560);
- `eulerian_free_surface.nim`, `fsAdvect` (current line 835).

The forward samples that store `f.lo`/`f.hi`, and `sampleScalar`, retain full extrema. Do not commit the duplicate function from the Note 306 sampling patch.

Expose a read-only kernel entry point in the same module for differential tests:
```nim
proc sampleEulerianComponent*[T: SomeFloat](f: EulerianFluid[T]; c: int;
    pos: array[3, T]; withExtrema = true): tuple[value, lo, hi: T]
```
It samples the current component array of `f`; invalid component index raises `ValueError`. The no-extrema result sets `lo` and `hi` to +0. This additive function does not change simulation.

### R3 — Free-surface neighbor addressing

Add to the same Poisson widget:
```nim
func cellNeighborAt*(g: GridDims; c, i, j, k, axis, dir: int): int {.inline.}
func faceNeighborAt*(g: GridDims; a: int; q: array[3, int]; b, dir: int): int {.inline.}
```
`cellNeighborAt` takes already-decoded coordinates of `c`. `faceNeighborAt` reproduces `fsFaceNeighbor`, including the extra nonperiodic normal face and periodic normal seam. Both support only `axis/b ∈ 0..2` and `dir ∈ {-1,+1}`.

In `src/nim_physics/fluid/eulerian_free_surface.nim`, `fsExtrapolate` seeds faces by iterating z, y, x and using `cellNeighborAt`; its two queue passes use `faceNeighborAt`. Keep the behavior of `fsNb` and `fsFaceNeighbor` and all queue ordering. `fsComponents` may use the same helpers where coordinates are already known. No derived topology cache survives a step.

In `buildFaceMasks`, decode each face's two adjacent cells directly for interior faces and retain `cellKindAcross` at boundaries. `applyFixedFaces` keeps its current arithmetic.

### R4 — Mooring tangents

Upgrade `universal-mooring-cable3d-nim` **1.1.0 → 1.2.0**. `computeTangent` currently recomputes each interior segment's vector and norm for both adjacent nodes. Change `updateMoorTangents` to carry the previous segment vector, its norm and its normalized vector forward:
- segment `e`: `a = line.pos[e+1] - line.pos[e]`, `n = moorNorm(a)`, normalized value `a / n` when `n > 0`, else `a`;
- interior node `k`: sum normalized previous and next segments, then apply the original final normalization;
- endpoints: preserve the original endpoint expressions.

The carry lives on the stack for one call. Do not add fields to serialized objects. Reference build retains `computeTangent`.

**Conditional non-Eulerian work:** at the start of the build, save a short profile of one existing Slice 56 or 57 run and one of Slice 14 or 15. If `universal-cosserat-rod3d-nim`, `universal-pbf-fluid3d-nim`, `universal-spatial-hash3d-nim` or `universal-morton3d-nim` contains a function taking ≥ 10 % of that profile, one additional exact optimization in that owning widget is allowed. It must pass all gates below, bump only that widget's minor version, and be documented in Note 308. Spatial pair output order and Morton ordering must remain identical. This is bounded extra work, not permission to change physics.

## 3. C — Grouped compilation

### C1 — Interface and manifest

- Add **`tests/compile_groups.json`**, parsed with `strictJson`:
  ```json
  {"schema":1,"groups":[{"id":"s76_kernel","members":["test_slice76_kernel","test_slice76_kernel32"]}]}
  ```
- Validate before compiling: ids match `[a-z0-9_]+`, unique ids, 2–4 existing members per group, no member in two groups. An invalid manifest exits 2. A missing manifest means no grouping.
- Populate the manifest with all eligible original files, keeping precision pairs together and preferably grouping files with long runtimes together so those groups start early under LPT. Target at least **100** original files grouped. Leave the three runner self-tests and the new Slice 77 test standalone.
- Grouping is enabled by default for normal default-mode runs when the selected tests directory contains this manifest. Add `--no-groups` to force standalone compilation. Debug mode, custom flags and `--fast` remain standalone in Slice 77. Serial `-j:1` default mode may group; it must produce the same results.
- If `--only` or `--resume` leaves fewer than all members of a group needing work: with `--only`, compile a lone selected member standalone; if two or more are selected, build the **selected members** as a deterministic sub-group in manifest order. A cached sub-group is keyed by its exact members and uses a separate directory and binary name suffixed with the first 12 hexadecimal characters of the SHA-256 of its ordered member list. During `--resume`, exclude members whose saved results are valid before forming the remaining work; retain those saved results under existing rules.
- New runner flags and usage text also go into `nim_physics.nimble`.

### C2 — Generated wrapper

Add `tools/test_group_runtime.nim` and generation logic in `tools/run_tests.nim`; pure manifest validation and partitioning go into new `cg/universal_parallel_test_runner_nim/src/parallel_test_groups.nim`.

1. Generate `<build>/compile_groups/<id>/s77_<id>.nim` atomically. Never write generated files into `tests/`.
2. Parse each original test at compile time through `tools/test_group_runtime.nim`, following the probe. Hoist top-level `import` and `from` statements in their original order within each member. Put the remaining statements inside one block executed only when that member is selected. Preserve source line information where possible.
3. Expand literal top-level `include` statements recursively, maximum depth 16, detecting cycles. Resolve relative imports and includes against the file containing them and rewrite lifted relative imports to absolute paths. Preserve the meaning of nonrelative imports by adding the tests directory as a search path **after** the existing paths.
4. A member is ineligible if it, or an expanded include, uses `currentSourcePath`, `isMainModule`, `instantiationInfo`, `getAppFilename`, nested or conditional imports/includes, nonliteral includes, `push`/`pop` global pragmas, `export`, or declarations emitted by top-level macros. It is also ineligible if its normalized per-file configuration differs from the other members. The runner compiles an ineligible member standalone and records the reason in `groups.tsv`. Normalize configurations by ignoring only comment-only and blank lines; any directive difference makes them unequal.
5. Each member's per-file `.nims`, `.cfg` and `.nimcfg` settings apply to the group. Generate equivalent sibling configuration files for the wrapper from the representative member. Reject grouping if the tests directory and generated directory would discover different parent configurations; place generated wrappers under the repository build directory for the default project. For a custom build directory outside the project, compile that group standalone unless configuration equivalence is established.
6. Process selection uses per-child environment variable **`NIM_PHYSICS_GROUP_MEMBER=<original test name>`**. Preserve all command-line arguments, including shard selectors. Set the variable only for that child; never mutate the parent environment from workers. Clear any inherited value for standalone tests. Missing or unknown selection exits **2** and runs no test.
7. A grouped compilation error that is not an input-change error or timeout causes each member to compile standalone, so original diagnostics and verdicts are preserved. Count fallback compilation in worker time. Input changes and timeouts fail the affected members; do not hide them by retrying.

### C3 — Dependencies, publication and scheduling

- The compiler's processing output may not list files read by a macro. Explicitly add every original member, every expanded include and `tools/test_group_runtime.nim` to the group's dependencies. Analyze every original member and included file with `analyzeSource`; any unsafe member makes the group uncacheable, and any global-mode member makes the whole group global.
- Remove only the exact generated wrapper and its generated configuration paths from captured dependencies. Add key group `build_group` containing generator version `s77-group-v1`, group id, ordered members, selected build mode, and a digest of the generated wrapper with absolute project/build roots normalized. Ungrouped files retain the original ten key groups.
- Each member retains its own metadata file. Its dependency list contains the original member and the union of group dependencies. Verify freshness against the initial snapshot for every member before publishing.
- Publish the group binary once as `<build>/tests/_s77_<id>.<digest>`, then atomically publish a copy or POSIX hard link at each existing member binary path. Never write through an existing published file: replace by renaming a new temporary file. Per-member metadata is written last. Remove obsolete group metadata before rebuilding. Interruption must leave either no metadata or fully verified metadata.
- Record **one** actual compile phase per group, attached to the first member. Other members record no duplicate compile time. Add `compiler_invocations`, `grouped_builds` and `grouped_files` to `summary.json`; write `groups.tsv` with columns `group,file,mode,reason`. Summed worker time must equal actual work.
- Schedule a group once using the sum of its members' previous compile and run estimates. After compilation, release all members and their shards into the existing worker pool. The compiling worker may run the first member; it must not hold the other members until they all finish if another worker is free. Keep existing tie-breaking and worker limits. No additional shard plans are required.
- Cold classification uses the group cache `<build>/nimcache/_s77_<id>` and its existing marker format.
- `--rebuild` compiles every group once. `--no-binary-cache` compiles normally without publishing reusable metadata. A warm hit still executes every test.

Keep default compiler flags. Do not enable `--ic:on`, `-d:danger`, global `-O1`, or disabled line tracing. Do not separate the included `world_*.nim` files in this slice.

## 4. V — Runner verification, shared fixtures and diagnostics

### V1 — SHA-256: `universal-parallel-test-runner-nim` **1.2.0 → 1.3.0**

Add `src/parallel_test_fast_sha256.nim`, exported by `parallel_test_runner_lib.nim`:
```nim
type FastSha256* = ref object ## private fields; one independent context per stream
proc newFastSha256*(forcePure = false): FastSha256
proc updateFastSha256*(s: FastSha256; data: pointer; len: int)
proc finishFastSha256*(s: FastSha256): string
proc fastSha256Hex*(data: string; forcePure = false): string
proc sha256Backend*(): string ## "openssl" | "pure"
```
- Existing `sha256Hex`, `initSha256`, `updateSha256` and `finishSha256` remain the pure reference implementation. The new module imports and reuses them.
- Load optional OpenSSL 3 dynamically on Linux from `libcrypto.so.3`. On macOS try only `/opt/homebrew/opt/openssl@3/lib/libcrypto.3.dylib` and `/usr/local/opt/openssl@3/lib/libcrypto.3.dylib`. Windows and other platforms use pure Nim. No link-time dependency. `-d:cgPureSha256` forces pure Nim on every platform.
- Initialize the library once before runner workers start. One-shot inputs shorter than 256 bytes use pure Nim. Free every streaming context on success, exception and abandonment; use only `.gcsafe` independent contexts.
- A one-shot accelerator failure falls back to pure Nim. A streaming accelerator failure raises `IOError`, which makes that verification uncacheable or fails the affected run; it never returns a partial digest. Finished streams reject further updates.
- The prototype's reading of entire large files into memory is **not** adopted. `streamHash` reads current bytes in 64 KiB chunks into a buffer local to the worker/call, hashing through EOF. Handle empty files without taking the address of an empty buffer.
- Route runner content hashing (`streamHash`, `smallHash`, root-source hashes and compiler executable hashing) through the accelerated API. Internal pure key encoding may remain on the reference function; both produce identical digests.

### V2 — Snapshot and analysis reuse

1. Add a process-local, lock-protected analysis cache in `tools/run_tests.nim`, limited to 4,096 entries. Key: SHA-256 of the **freshly read** source bytes plus the analysis-mode flag. Both `addAnalyzed` and the fallback in `fileKey` read current bytes and use this cache. Cache only successful analyses; unreadable files retain current behavior. On overflow clear the cache. Do not persist it across processes.
2. Add per-snapshot memo tables to `BinarySnapshot`: canonical paths, parent-directory link encodings and widget metadata identities. Populate canonical entries during `takeSnapshot`; finish any concurrent access safely by building them before workers start. Missing entries are resolved freshly. When later reads need a path, `fileKey` may use a local memo for that call. Never share a memo between initial, post-compilation and final verification points.
3. Within one verification point, compute an identical dependency identity only once. Parent-directory link chains are identical for all files in the same directory; cache their encoded form by parent directory for that point only.
4. Toolchain: at every verification point, freshly resolve executables and freshly hash their contents. Cache only version-command output in process memory, keyed by resolved path, full current content SHA-256 and the toolchain-related environment. If any value differs or content cannot be read, rerun the original command. Preserve the existing encoded toolchain fields and failure behavior.
5. Every verification point still rereads current content. No modification time, file size or inode alone proves equality. Do not reuse verification results from a previous verification point.

### V3 — Cache coverage for examples and benchmarks

- Add project `examples/` and `benchmarks/` as allowed dependency roots. In full snapshots record all `.nim`, `.nims` and `.inc` files there, plus previously recorded dependencies. Add their module paths and symlinks to the resolution inventory, including absent-root markers.
- Light post-compilation snapshots check the same inventory. Record every compiler-reported dependency, including unusual included extensions, only if its identity was captured before compilation. Previously unknown unusual-extension dependencies remain uncacheable; store no unsafe metadata.
- Both lexical and canonical paths must be inside allowed roots or the standard library. Symlink escapes and unknown roots remain uncacheable.
- Do not extend literal compile-time data reads (`staticRead`, `slurp`) to these roots unless `globalCovers` is also extended to hash those exact inputs. In this slice, leave such reads uncacheable there.
- Retain the **global module inventory** (OQ-S77-4). Per-file resolution guards are deferred because Note 305 found at most one recoverable file and macro resolution is broader than literal imports.

### V4 — Invalidation diagnostics

Add to `parallel_test_binary_cache.nim`:
```nim
type
  GroupDigest* = object
    name*, digest*: string
  Invalidation* = object
    kind*: string          ## hit, new, uncacheable, invalid, changed, forced
    groups*: seq[string]
    reason*: string

func digestGroups*(groups: openArray[InputGroup]): seq[GroupDigest]
func explainReuse*(previous, current: openArray[GroupDigest]): Invalidation
```
- Group order: `identity, arguments, toolchain, dependencies, widgets, configuration, inventory, runner, environment, dependency_mode, build_group`. Each digest is SHA-256 of the canonical encoding of that group's name and fields.
- Keep metadata schema `s71-v1`. Add optional field `key_groups`, an object mapping names to digests. New metadata always writes it. Old metadata without it remains reusable if the existing key matches all current inputs; reject duplicate, unknown or malformed diagnostic fields. Legacy mismatch without group data reports `changed` with reason `legacy metadata`.
- `explainReuse` reports the union of differing, added or removed groups in canonical order. Runner precedence: forced → uncacheable → invalid → new → changed → hit. Binary corruption and compiler-log corruption report `invalid` with `reason` `binary` or `compile_log`.
- Write **`<run>/invalidations.tsv`**: `file, kind, groups, reason`, one row per selected file, groups comma-separated. Keep existing `binary_cache.tsv` columns unchanged. Persist uncacheable reasons here.
- Preserve the existing meaning of `changed_files`. Add `new_binary_files` and `changed_existing_files` to `summary.json`.
- Diagnostics contain only fixed reason categories, group names and project-relative paths. Never print environment values, toolchain environment fields or secrets.

### V5 — Shared nested runner and fixture copies

Add non-discovered helper **`tests/runner_fixture.nim`**:
```nim
type RunnerFixture* = object
  path*: string
  code*: int
  output*: string
  shared*: bool

proc acquireTestRunner*(repoRoot, privateDir: string): RunnerFixture
```
Use it in `test_slice59_test_runner`, `test_slice69_test_budget`, `test_slice71_test_throughput` and the new Slice 77 test.

- The outer runner creates a private per-run directory under the system temp directory and passes **`NIM_PHYSICS_SHARED_RUNNER_DIR`** to child tests. It is not a compilation-key input. If absent, the helper builds into the caller's private directory as before.
- Under a POSIX exclusive lock in that directory, compute a key from the runner's current source and transitive dependencies, the complete `tools/` and runner-widget trees, flags, configuration and toolchain. If the stored key and binary SHA-256 match, copy the verified binary into the caller's private directory. Otherwise rebuild into a temporary path, recheck inputs after compilation, and publish binary first and metadata last.
- Each caller receives a **private executable copy**, so corrupting, replacing or checking one copy cannot affect another caller. The shared master is read-only. S59-0 still requires a successful build and an existing runner.
- Nested runners must not inherit a conflicting shared directory; clear the variable for nested fixture suites unless that fixture explicitly tests sharing. On non-POSIX platforms use the existing private build.
- Keep T71-3 as a real cold engine compilation followed by cached reuse, rebuild and cache-disabled execution. Do not preseed its Nim cache, because it verifies cold classification. Other fixtures may reuse immutable runner builds through the shared helper. Every fixture project owns independent writable files; do not hard-link writable source trees.
- Keep every named test and every adversarial mutation in Slices 59, 69 and 71. Add diagnostic assertions to existing mutations where practical.

### V6 — Budget reporting and log comparison

- Add to every budget summary: total worker-seconds, signed wall-time margin `600 - wall_s`, and `compiler_invocations`. Add JSON fields `worker_s` and `wall_margin_600_s`. Reporting only.
- Retain W 550/600 s, F 600/660 s and C 1800/2100 s from Note 283.
- In `tools/compare_test_logs.nim`, retain rules N1–N9. Add **N10**, declared now, for `test_slice70_free_surface`, `test_slice70_free_surface32`, `test_slice70_free_surface_sweep` and `test_slice70_free_surface_world`: normalize only the final wall-clock field matching `retries=<digits> time=<number>s` at end of line, emitted by `tests/slice70_free_surface_gates.nim` line 160. The simulation-time field in `S70-4 ... time=<target> tip=...` remains significant. This resolves OQ-S71-8.

## 5. Projection and remaining risk

These are arithmetic extrapolations, not new full-suite measurements. Start from Note 306, which already reserves 60 worker-s for new tests. Scale baseline wall time by total work, as in Note 306.

| Scenario | Added assumptions | Total worker-s | Projected wall s |
|---|---|---:|---:|
| conservative | Note 306 conservative 5,801.845; grouped compilation saves 20 % of 1,535.3 s | 5,494.8 | 700.8 |
| central | Note 306 central 5,674.022; groups save 35 %; runner self-tests reach 300 worker-s total | 5,040.9 | 642.9 |
| extended | Same as central, but groups save 50 %; Slices 56, 57, 65, 14 and 15 runtime save another 10 % (998.1 s base) | 4,710.8 | 600.8 |

Fusion, mooring and extra sampling savings are **not** separately counted, to avoid overstating unmeasured carryover. The 600 s target remains uncertain. Do not raise limits or weaken tests if the build misses it; apply §8 and report the measured result.

## 6. End-to-end and adversarial test plan

Before any production edit, archive the current Slice 76 logs, manifest and timing files to `vault/prototypes/cycle307_logs/baseline/`, if they still correspond to Slice 76; otherwise generate a baseline from the unmodified commit. Create `vault/prototypes/cycle307_logs/baseline_tests.tsv` containing the **1208** distinct `(file, suite::test)` entries from `vault/prototypes/cycle304_logs/per_test.tsv`. Also generate **`tests/slice77_reference.tsv`** with the world-only part of the new trace helper compiled against unmodified baseline engine code. Do not make baseline world-trace generation depend on new kernel APIs. Record the generating commit and command.

Add one discoverable test file **`tests/test_slice77_suite_throughput.nim`** (both precisions), helper **`tests/slice77_trace.nim`**, and `tests/test_slice77_suite_throughput.nims` with checked `--opt:speed` and `nimAllocStats`. Update T69-0's exact configuration count from **82 to 83** only.

### Named tests

- **T77-1 — world traces and kernel bits.** For f64 and f32, run six scenes: rigid stack; PBF fluid with mooring; Eulerian two-way coupling; free-surface tank with Slice 73/75 walls; hydroelastic contact; periodic Eulerian fluid. Use small grids (at most 8×8×8), 12 steps at dt = 1/120 s. Advance each through `w.step`, `w.stepParallel` with 1 and 4 workers, and `w.tryStep`, starting each mode from identical initial conditions. Reuse `tests/slice71_world_trace.nim`, `tests/slice75_gates.nim` and `tests/slice76_gates.nim` constructors where possible.
- **T77-2 — kernel and fault sweep.** Poisson, sampling, neighbor and hashing boundaries described below.
- **T77-3 — grouped end-to-end runner.** In a temporary project, run real-engine f64/f32 tests and an independent test through the actual runner, grouped and with `--no-groups`. Repeat unchanged, edit a copied included world subsystem, add a shadowing module, interrupt and resume.
- **T77-4 — cache and diagnostic sweep.** Automated adversarial cases below, sharing immutable build products but never writable projects.
- **T77-5 — shared runner fixture.** Concurrent acquisition, corrupted master, changed runner input, isolated private copies and fallback without the shared environment.
- **T77-6 — modes, scheduling and budgets.** Mode equivalence and budget boundary checks.

### Exactness and determinism gates

1. Compare every floating-point field by raw bits: `cast[uint32]` for f32 and `cast[uint64]` for f64. Include positions, velocities, pressure, density, free-surface volume, mooring state, CG iteration counts and residuals. `worldStateHash` and `universal-fp-state-hash-nim` are additional checks only, because they normalize signed zero. **Pass: 0 differing bits.** NaN values must also have identical bit patterns.
2. Optimized output equals `slice77_reference.tsv`; the existing 288-row `tests/slice71_reference.tsv` remains unchanged and passing. Never regenerate either golden file after optimization.
3. Build a standalone reference variant of T77-1/T77-2 with `-d:cgReferenceKernels` and compare it with optimized ARC and ORC builds. These three extra builds run outside or are included once in the acceptance accounting; count any default-suite execution toward S77-9. To bound cost, the default new test compares optimized output with the frozen reference trace; the build wake separately runs reference, ARC and ORC variants.
4. Within each precision, repeat every scene twice. Serial, parallel 1, parallel 4 and transactional traces must be bitwise identical to one another for these deterministic scenes, and each mode must reproduce its own reference exactly. If the unmodified baseline already differs between two modes for one scene, record that baseline difference before implementation; require each mode to match its corresponding baseline. Outer runner worker counts 1, 2, 4 and 8 must produce identical test results.
5. Snapshot round trip: `saveWorldBytes` → `loadWorldBytes` for snapshot-supported scenes, followed by 4 steps, gives identical bits. Eulerian worlds that the engine refuses to snapshot must continue to refuse in the same way.
6. Steady-state allocation: 0 allocations per step after warmup for the existing Slice 71 allocation scene and for repeated CG solves with unchanged masks.

### Adversarial sweeps

- **Numerical:** grids 1×1×1, 1×5×7, 5×1×3, 4×3×1 and 4×5×6; closed, periodic and mixed boundaries; open sides; all-solid, all-open and scattered masks; change masks and dimensions between calls using the same scratch. Include maxIter 0 and 1, zero RHS, warm and cold starts, Dirichlet and pure-Neumann systems, and an extra coupling operator. Sampling covers interior, all faces, edges and corners, periodic coordinates and out-of-domain finite positions. Inject +0, −0, subnormals, NaN, +Inf and −Inf at kernel level. Through real `step()` and `tryStep()`, inject NaN into fluid velocity and a rigid-body position: same fault classification and same rollback bits as reference.
- **Hashing:** empty input, every length 0–130, plus 255, 256, 257, 1,023, 1,024, 16,383, 16,384, 65,535, 65,536, 65,537 bytes and 1 MiB; split streams at several boundaries; parallel independent streams; forced pure backend; compare with known FIPS 180-4 vectors for empty input, `abc`, and the two-block message. Pass: identical lowercase digests.
- **Cache inputs:** edit test source, direct import, transitive import, include, widget source and metadata, example, benchmark, per-test configuration, root configuration, flags and each tracked environment variable. Include same-size edits with restored modification time. Add/remove shadowing modules, change file and parent symlinks, use macro-generated imports and unknown roots.
- **Groups:** edit one member and require the affected group to rebuild; edit an unrelated standalone test and require the group to remain a hit. Introduce a grouped name collision or syntax error and check standalone fallback. Invalid manifests, duplicate members, missing selector and unknown selector fail. A crashing member must not prevent other members from running. Sharded grouped members produce exactly their original shard results.
- **Corruption and interruption:** truncated or legacy metadata, altered binary, altered compile log, failed compilation, edit during compilation, and interruption during publication. No stale pass. Inject assertion failure, crash, timeout, missing output, duplicate shard output and extra test into fresh and reused binaries; every case fails.
- **Diagnostics:** mutate each key group separately and require exactly that group; unchanged run reports no changed groups. Set a tracked environment variable to a distinctive sentinel and require 0 occurrences in diagnostic files and summary output.
- **Scheduling and budgets:** workers 1, 2, 4, 8; missing, zero, negative, NaN, infinite and huge estimates; stale shard manifests. Check budget values 550, 570, 600 and 660 s and each value +0.001 s. Equality passes the corresponding limit.

## 7. Full-suite protocol and gates

Run full suites sequentially under `/workspace/nim-physics-publish/publish.sh run-locked -- ...`. Do not run benchmarks beside them.

1. **B77 — first run after a broad edit:** immediately after completing implementation, execute the default `nimble test -j:8 --budget:strict`, without a preparatory full run. Targeted development builds may already have created group Nim caches. Record the source-change class and cold-file count.
2. If B77 is classified cold because the new group caches lack markers, record it as a migration run. Then apply a temporary effective edit to `world.nim` (an initialized volatile module-level variable, as in Note 306), run the default full suite again as B77, and restore `world.nim`. Verify that the working tree contains no temporary edit.
3. **F77:** `nimble test -j:8 --rebuild --budget:strict`, with warm Nim caches and zero cold files.
4. **W77:** immediately afterward, run the unchanged default `nimble test -j:8 --budget:strict`. Require zero outer compiler invocations and reuse of every file.

| Gate | Pass condition |
|---|---|
| **S77-1 coverage** | All 120 original files discovered; each of 1208 baseline named tests executes exactly once in every fresh acceptance run. ≥ 1208 + 6 OK, 0 failures, 0 skipped, 0 resumed results. Compare name multisets. |
| **S77-2 time** | F77 ≤ **600 s** (margin goal ≤ 570 s); W77 ≤ **550 s**; B77, the valid broad default run, ≤ **600 s**. Same strict limits: F/B 660 s, W 600 s. Between target and strict limit is partial. No class compensates for another. Cold migration never counts as acceptance. |
| **S77-3 work** | F77 compile + run ≤ **4800 worker-s**, including new tests. Report B77 and W77 work separately. |
| **S77-4 identity** | 0 unexplained differences against Slice 76 using only N1–N10. Grouped versus `--no-groups`: identical outputs for every original file after the same normalization. Compiler diagnostics may differ only by generated wrapper locations; physical output may not. |
| **S77-5 world** | T77-1 and T77-2 pass in f32 and f64; 0 bit differences against baseline and reference kernels; ARC = ORC; determinism and zero-allocation checks pass. |
| **S77-6 cache safety** | 0 stale hits and 0 missed failures in all adversarial cases. W77 reuses **120/120** original files and the new file, including six Slice 74 files, while executing all tests. |
| **S77-7 diagnostics** | Every individual mutation names exactly its changed group(s); unchanged files report none; 0 secret or environment values disclosed. |
| **S77-8 targeted savings** | On F77: runner self-tests Slices 59+69+71 ≤ **300 worker-s**; Slice 71 ≤ **126.3 worker-s** (≤ 90 s remains the OQ-S71-6 stretch goal); Slices 66, 68, 70, 73 and 75 execution ≤ **1780 worker-s**. Total compilation of original files ≤ **1200 worker-s**. |
| **S77-9 new-test cost** | New Slice 77 test ≤ **60 worker-s** compile + run in F77. |
| **S77-10 scheduling and modes** | Active workers never exceed requested workers; F77 wall − Σ/8 ≤ **20 s**. Serial, debug, fast, custom flags, `--only`, `--no-shards`, `--no-groups`, resume, rebuild and no-binary-cache preserve results. |
| **S77-11 packaging** | Changed and extracted widgets pass `cartograph validate`; `nimble install -y` and all 3 `nimble verify_pkg` modes pass; 0 duplicate implementations. Pure fallback compiles and gives identical digests. |

One confirmation run per failed class is allowed only under Note 275 D6 after checking contention. Report every run. Update `tests/time_budget.tsv` only through the existing explicit successful-run procedure.

## 8. Files, Cartograph and build order

**Files to touch:**
- `cg/universal_mac_grid_poisson3d_nim/`, `cg/universal_mooring_cable3d_nim/`, `cg/universal_parallel_test_runner_nim/`: source, tests, examples, metadata.
- `src/nim_physics/fluid/eulerian_grid.nim`, `src/nim_physics/fluid/eulerian_free_surface.nim`. No required change to `world.nim`.
- `tools/run_tests.nim`, new `tools/test_group_runtime.nim`, `tools/compare_test_logs.nim`, `nim_physics.nimble`.
- New `tests/compile_groups.json`, `tests/runner_fixture.nim`, `tests/slice77_trace.nim`, `tests/slice77_reference.tsv`, `tests/test_slice77_suite_throughput.nim` and its `.nims`.
- `tests/test_slice59_test_runner.nim`, `tests/test_slice69_test_budget.nim`, `tests/test_slice71_test_throughput.nim`, `tests/expected_ok.tsv`; other tests only for intentional widget-version pins.
- Vault Note 308, index, architecture, open questions, cycle state and logs.

### Cartograph search and fit

Both `.cartograph/library` and `.cartograph/departments` links were already present and resolve. Searched **184** `widget.json` files: **65** unique current widgets. The only department is **woodworking**, with no relevant widget. Also searched library contents outside history for SHA-256/OpenSSL; the only match was the parallel test runner. Compared current `src/` trees for the relevant installed widgets were identical to the library.

| Widget | Fit and frozen action |
|---|---|
| `universal-parallel-test-runner-nim` 1.2.0 | **Exact fit.** Extend to 1.3.0 for hashing, diagnostics, group manifest validation and group planning. Reuse `lptOrder`, `lptPartition`, `simulateMakespan`, `strictJson`, `canonicalEncode` and log comparison. |
| `universal-mac-grid-poisson3d-nim` 1.3.0 | **Exact fit.** Extend to 1.4.0; extract reusable cell/face neighbor addressing from project free-surface code into this widget. |
| `universal-mooring-cable3d-nim` 1.1.0 | **Good fit.** Extend to 1.2.0 for reused tangent calculations and isotropic sweep specialization. |
| `universal-bench-stats-nim` 1.0.0 | **Exact fit, unchanged.** Use `computeBenchStats` for paired timing summaries. |
| `universal-spatial-hash3d-nim` 1.2.0, `universal-morton3d-nim` 1.0.0, `universal-pbf-fluid3d-nim` 1.20.0 | **Reuse unchanged** in existing PBF paths and world tests. Profiled fluid hotspots are Eulerian, so replacing spatial-neighbor algorithms would not address the measured main cost. Conditional on R4 profile. |
| `universal-cosserat-rod3d-nim` 1.2.0 | **Conditional.** Previously appeared in the Slice 57 profile; change only under R4. |
| `universal-vof-transport3d-nim` 1.1.0, `universal-rigid-face-coupling-nim` 1.0.0, `universal-fluid-coupling3d-nim` 1.22.0 | **Reuse unchanged.** Existing transport and coupling paths; widgets do not import other widgets. |
| `universal-fp-state-hash-nim` 1.0.0 | **Reuse for determinism only.** Not valid for raw signed-zero equality or cache keys. |
| `universal-binary-codec-nim` 1.0.0, `universal-finite-check-nim` 1.1.0 | **No planned change.** Snapshot CRC is not a cache integrity hash; existing finite checks remain. |
| `universal-fork-join-pool-nim` 1.3.0, `universal-simd4-nim` 1.0.0, `universal-radix-sort64-nim` 1.0.0 | **Not selected for new runner work.** Additional inner parallelism would oversubscribe workers; reassociated SIMD reductions could change bits. Existing uses remain. |

No new widget is required: each extracted or changed piece has an owning widget. Import widgets from `cg/`, validate locally and check in with `--no-publish`. Do not modify the shared Cartograph library, deploy, release or merge.

### Build order and fallbacks

1. Preserve baseline logs and generate baseline reference traces.
2. Implement and verify R1–R4; record separate paired timings for Poisson-only and sampling-only changes on short representative cases, in both precisions.
3. Implement V1–V4 and V6.
4. Implement C and V5, then the new tests.
5. Run acceptance protocol and packaging; write Note 308 and commit locally. Do not push.

Fallbacks fixed in advance:
- Any bit mismatch: revert the responsible kernel or remove the responsible group from grouping and use standalone builds. A mismatch is never accepted.
- A kernel that regresses by ≥ 3 % in two alternating measurement series is reverted.
- If grouping causes nondeterministic or changed output that cannot be isolated, disable default grouping for the affected groups; retain `--no-groups`.
- If targeted measurements after steps 1–4 show compilation still above its gate, one predeclared adjustment is allowed before F77: increase maximum group size from 4 to **6** for compile-dominated groups only, and rerun T77-3/T77-4. Record the change.
- Cache correctness defect: disable binary reuse and do not claim full acceptance.
- If time runs out, preserve correct completed work; revert unfinished changes cleanly. Priority: R1–R2, cache correctness, grouping, shared fixtures, R3–R4.
- If F77 misses 600 s, record partial or failed status exactly as measured and leave the performance question open. Never remove, skip or weaken tests, cache test results, disable checks, or raise limits.

## 9. Decisions on open questions

- **OQ-S77-1:** resolved for sampled cases by Note 306; Slice 73 is covered by the broader acceptance comparison.
- **OQ-S77-2:** decided for implementation. Fixture measurements and P4 identify compilation, source analysis, hashing and toolchain checks; complete actual self-test totals will be measured by S77-8.
- **OQ-S77-3:** decided: no incremental compilation and no world split; use grouped compilation.
- **OQ-S77-4:** decided: retain global inventory.
- **OQ-S77-5 / OQ-S71-7:** decided: B77 follows the same 600/660 s F limits and must be reported separately. Cold runs do not count as acceptance.
- **OQ-S77-6:** reporting only: V6 reports worker time and margin. No new restriction on test coverage without Ben's agreement.
- **OQ-S77-7:** implementation plan frozen; measured success remains for the build.
- **OQ-S77-8:** build step 2 records separate contributions.
- **OQ-S77-9:** resolved by P4 and V2.
- **OQ-S77-10:** accepted with the platform fallbacks in V1 and packaging gate S77-11.
- Carried without change: OQ-S75-6, OQ-S76-9, OQ-S76-10.

## 10. Sources

1. Vault Notes 275 (D5–D7), 281–284, 304, 305 and 306; `vault/prototypes/cycle304_logs/`, `cycle305_logs/` and `cycle306_logs/`.
2. Source at 77b7265: `tools/run_tests.nim`, `tools/compare_test_logs.nim`, `src/nim_physics/fluid/eulerian_grid.nim`, `src/nim_physics/fluid/eulerian_free_surface.nim`, `cg/universal_mac_grid_poisson3d_nim/`, `cg/universal_mooring_cable3d_nim/`, `cg/universal_parallel_test_runner_nim/`, `tests/slice71_world_trace.nim`.
3. Nim Compiler User Guide: https://nim-lang.org/docs/nimc.html .
4. Nim Manual, modules and scope: https://nim-lang.org/docs/manual.html .
5. Nim Testament, megatests and process isolation: https://nim-lang.org/docs/testament.html .
6. NIST, FIPS 180-4, Secure Hash Standard: https://csrc.nist.gov/pubs/fips/180-4/upd1/final .
7. OpenSSL 3.0, EVP_DigestInit, EVP_DigestUpdate, EVP_DigestFinal: https://docs.openssl.org/3.0/man3/EVP_DigestInit/ .
8. J. R. Shewchuk, "An Introduction to the Conjugate Gradient Method Without the Agonizing Pain", 1994: https://www.cs.cmu.edu/~quake-papers/painless-conjugate-gradient.pdf . Fusion preserves the ordered dot products of this iteration.
9. A. Mokhov, N. Mitchell and S. Peyton Jones, "Build Systems à la Carte", ICFP 2018: https://www.microsoft.com/en-us/research/publication/build-systems-a-la-carte/ .
