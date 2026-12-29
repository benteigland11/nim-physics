# 283 — Slice 71 Spec Freeze: Verified Binary Reuse and Exact Runtime Kernels

*Cycle 282 (Slot 2) — Build Slice 71, odd Hardening/Usability/Performance/External Validation track. Base: main at `bf19a3b`. Nim 2.4.4, 8-core shared box. **SPEC FROZEN for the Cycle 283 (Slot 3) build.** This note supersedes differing proposals in Notes 281 and 282. This wake changed no production code.*

## 1. D0 — Budget decision (OQ-S71-5, OQ-S71-4)

**The strict gate applies to forced-compilation runs.** The following budgets are frozen before implementation. A fast cache-hit run never compensates for a failed forced run.

| Class | Definition | Target s | Strict limit s |
|---|---|---:|---:|
| **W — warm cache hit** | Fresh full run; every selected file reused a verified binary; zero compiler invocations | 550 | 600 |
| **F — forced or compiling** | Fresh full run with `--rebuild`, or any compiled file (local or broad edits, migration, invalid cache), with warm Nim caches | 600 | 660 |
| **C — cold Nim cache** | At least half of selected files lack a compatible Nim-cache marker | 1800 | 2100 |

- Equality passes. Above target: warning. Above strict limit: `--budget:strict` exits 3; default `--budget:warn` warns. Correctness failure exits 1 and takes precedence.
- **Rationale:** 86/87 tests depend on `world.nim`, so the first suite after a normal engine edit recompiles almost everything. Relaxing F would hide the regression behind OQ-S70-10. F remains comparable to Slice 70's warm 664.7 s run. W avoids most of the 1403.5 s of compilation (projected ~487 s), so it can meet a tighter budget and leave room for future tests. C was previously exempt from strict enforcement. Its separate ceiling bounds a rare full reconstruction; the recorded first Slice 70 run took 1740.0 s, although that run was not classified as cold. C is an engineering ceiling, not a measured prediction.
- Classify as C if `isColdRun(coldFiles, selectedFiles)`, including under `--rebuild`. Otherwise classify as W only when every selected file is a verified binary hit; otherwise F. A cold run cannot satisfy Slice 71 acceptance.
- Preserve eligibility: only fresh, complete, default, unfiltered, sharded runs at exactly 8 workers are enforced. Serial, debug, fast, custom-flag, `--only`, `--no-shards`, maintenance runs, and runs that reused **test results** through `--resume` remain exempt. Binary reuse must never set `reusedShards` or `anyReused`.
- Keep `tests/time_budget.tsv` schema 1 and its 600/660 values for F. The real project passes fixed W and C limits to the pure widget. Temporary fixture projects apply their own budget file to W and F and retain the previous cold behavior for backward compatibility; test the real C policy through the pure widget.
- Add `enforceCold*: bool` to `BudgetRun`. When true, cold runs also fail strict mode above the selected limit. Its default `false` preserves existing direct widget callers. Add a pure function `selectSuiteBudget` that returns a copy of `TimeBudget` with the selected class limits.
- **Full acceptance:** F ≤ 600 s and W ≤ 550 s. If a result is within the strict limit but above target, report **partial: strict pass, target missed**, keep OQ-S70-10 open, and do not claim full acceptance.
- Allow one manual confirmation run of a failed class under Note 275 D6 after checking contention. Report every run. No automatic retries, combined timings, or post-hoc changes to limits.
- Verify C with unit/fixture tests. Do not require a separate full cold run in this build; if one occurs, record and enforce its budget.

## 2. D1 — Runner and Nimble interface

- Default fresh `nimble test` remains parallel with `min(countProcessors(), 8)` workers. It reuses only verified binaries and **executes every selected test and shard**.
- Add `--rebuild`: compile every selected file, retaining per-file Nim caches. Use existing Nimble forwarding and `NIM_PHYSICS_TEST_ARGS`. Add the new options to the `test` task description and runner help.
- Add `--no-binary-cache`: compile normally, delete old binary metadata, and publish no reusable metadata.
- Reject any combination of two or more of `--resume`, `--rebuild`, and `--no-binary-cache` with exit code 2, before changing the build directory.
- Preserve `nimble test_serial` (`-j:1`, live output, unsharded), `--only`, `--debug`, `--fast`, `--flags`, `--no-shards`, `--timeout`, `--tests-dir`, `--build-dir`, `--src-path`, `--nim`, `--budget`, `--update-shards`, and `--update-baseline`. Safe binary reuse applies in serial, debug and fast modes, separated by mode and flags.
- Preserve `--resume` and its conservative global resume key. Keep `f.compileKey` as the existing global compile key for resume jobs, and add a separate `f.binaryKey`. Full resumed files retain existing successful results and logs. Partial resumed files must verify the global key, the new binary key and the binary before executing remaining jobs; otherwise recompile. Legacy metadata never authorizes binary reuse.
- Permit `--update-time-budget` only after a successful full `--rebuild` F run at 8 workers with warm Nim caches and no resumed results. Write compilation-inclusive times. Cached runs never overwrite the tracked budget.
- Keep `tests/shards.json` and all existing shards. Out of scope: additional sharding, module splitting, Nim IC, merged test files, changed solver iterations, and coroutines or extra inner parallelism.

## 3. D2 — Dependency capture and cache key

### Capture

Remove the runner's initial `--hints:off`. Insert these arguments immediately before the source file, after all user/mode arguments:

```text
--hints:on --hint:all:off --processing:filenames --listFullPaths:on
```

A temporary Nim 2.4.4 program in this wake emitted:
```text
Hint: > (toplevel): import: /tmp/c282_freeze/t.nim [Processing]
Hint: >> t: import: /tmp/c282_freeze/leaf.nim [Processing]
Hint: > t: include: /tmp/c282_freeze/inc.nim [Processing]
```
Configuration lines can begin with `Hint: (nims)`.

- Recognize lines starting with `Hint: `, ending with ` [Processing]`, and containing `: import: ` or `: include: `. Split at the first such delimiter. Preserve lexical normalized paths and canonical paths; deduplicate and sort.
- Remove only recognized processing lines from the saved compiler log. Preserve every other diagnostic.
- Empty capture, missing root test, unknown processing message or unreadable dependency: execute the successfully compiled binary for the current run only if compilation succeeded, but publish **no reusable metadata**.
- Use `--genScript` only as an independent check in tests, never as a second production pass.

### Key composition

Schema and prefix: **`s71-v1`**, `s71-v1:`. Use `canonicalEncode`, `canonicalKey` and exact SHA-256 with domain `binary`. Encode each named group separately with its field count. Sort unordered inventories; preserve argument order.

1. **Identity:** schema, capture version `processing-v1`, test name, absolute normalized working directory, compiler mode, and whether custom flags were supplied.
2. **Arguments:** ordered effective arguments, including defines, undefines, optimization, memory management, checks and search paths. Exclude only the runner-generated `--nimcache`, `-o` and `--parallelBuild`, matching the current exclusions.
3. **Toolchain:** all existing `detectToolchain()` fields, including resolved Nim path, Nim executable SHA-256, full `nim --version`, C compiler identities, host OS and architecture.
4. **Dependencies:** root test and all compiler-reported imports and includes, including standard-library files. Record lexical path, kind, content SHA-256, symlink target and canonical path, plus identities of any symlinked parent directories below the project root. A missing dependency is a miss.
5. **Widgets:** for each dependency under `cg/<widget>/` or `src/cg/<widget>/`, include the widget directory, `widget.json` identity and `meta.version`. Ignore only the existing non-compilation metadata `.validation_stamp.json` and `changelog.json`.
6. **Configuration:** existing `commonConfigs`, this test's own `.nims`, `.cfg` and `.nimcfg`, root `nim_physics.nimble`, and present/absent identities of `nimble.paths` in the working directory and tests directory. Config contents include `-ffp-contract=off`.
7. **Resolution inventory:** sorted `.nim` names and all symlinks, with targets, under `src/`, `tests/`, `cg/`, custom `--src-path` and `--tests-dir`. Follow the existing collector's symlink rules and skip widget `nimcache`. Content edits to unrelated modules do not change this inventory. Adding or removing modules may conservatively invalidate all entries.
8. **Runner sources:** content identities of all files under `tools/`. Any runner change invalidates every entry.
9. **Environment:** existing allowlist `NIMCACHE`, `NIMBLE_DIR`, `NIMFLAGS`, `CC`, `CFLAGS`, `CPPFLAGS`, `LDFLAGS`, `CXX`, `CXXFLAGS`, `LIBRARY_PATH`, `C_INCLUDE_PATH`, `CPLUS_INCLUDE_PATH`, `GCC_EXEC_PREFIX`, `COMPILER_PATH`, `NIMTEST_OUTPUT_LVL`, `NIMTEST_ABORT_ON_ERROR`, plus `PATH`. Distinguish absent from empty. Store only digests; never write environment values to metadata or reports.
10. **Dependency mode:** `exact` or `global`; global mode also includes `computeSourceKey`.

Excluded: git commit, vault documents, worker count, scheduling timings, `time_budget.tsv`, other tests' configurations, and shard assignment. Shard plans and expected counts remain in resume-job keys. Runtime inputs are observed again because tests always execute. Never use modification time as proof that a source or binary is unchanged.

Compute shared input hashes once per invocation before workers start. Verify binaries inside existing workers. Extend the runner widget's existing SHA-256 with streaming functions:

```nim
type Sha256State* = object
func initSha256*(): Sha256State
proc updateSha256*(s: var Sha256State; data: string)
proc finishSha256*(s: var Sha256State): string
```

Keep `sha256Hex(data: string): string` and make it use the same implementation. Read 1 MiB chunks. All hashing counts toward wall time.

## 4. D3 — Conservative fallback

Scan project dependencies and effective configuration once per unique file. Match Nim identifier spelling rules (first character exact; later characters case-insensitive; underscores ignored after the first character).

1. Detect identifiers `staticRead`, `slurp`, `gorge`, `gorgeEx`, `staticExec`, `CompileDate`, `CompileTime`.
2. Detect pragmas `compile`, `link` and `dynlib`, and foreign `header` values. Allow the existing system headers `<immintrin.h>`, `<xmmintrin.h>`, `<math.h>`, `<sched.h>`, `<unistd.h>`, `<windows.h>` and existing inline emission in `src/nim_physics/math/simd4.nim`. Other local headers disable reuse.
3. Runtime `readFile`, directory walks and environment reads are normal and do not disable caching by themselves. Disable caching if a `const` initializer, `static:` block, macro body or `{.compileTime.}` routine directly uses `readFile`, `readLines`, `fileExists`, `dirExists`, `getEnv`, `existsEnv`, `walkDir`, `walkFiles`, `walkDirRec`, `listFiles`, `execCmd`, `execCmdEx` or `startProcess`. Ignore comments and inspect each declaration through the end of its indented block. If a detected compile-time context calls a same-file procedure containing such I/O, also disable caching.
4. Do not treat generic I/O definitions inside the Nim standard library as unsafe; still hash those library files.
5. If a literal `staticRead` or `slurp` input is a relative file covered by the existing global collector, and all other unsupported constructs are likewise covered, use **global** mode. Resolve relative paths both against the including source directory and the working directory; if ambiguous, disable reuse. Any other unsupported input means **uncached**.
6. Disable reuse for dependencies outside the project source roots and the resolved Nim standard library, including external packages.
7. Custom flags that are normal defines/undefines, optimization, memory-management, checks or warning settings remain cacheable. Custom `--path`, `--lib`, `--import`, `--include`, `--patchFile`, `--cc`, include/link flags, configuration-skipping flags, and any unrecognized custom flag: compile normally without caching. Root `config.nims` known settings (`path` to `src` and `.`, and `passC -ffp-contract=off`) remain allowed. Other configuration settings that load paths or external inputs disable reuse.
8. Reject user flags that override dependency capture or output: `hints`, `hint`, `processing`, `listFullPaths`, `genScript`, `genDeps`, `genCDeps`, `compileOnly`, `run`, `r`, plus existing output restrictions. Normalize spelling as `restrictedFlag` does. Exit 2.
9. If source or toolchain identity cannot be determined, compile normally without caching.

At least **85 of 87** original test files must be cacheable in the default suite. If fewer are cacheable, inspect the causes and refine detection with tests; never ignore a real unsupported input just to reach the count.

## 5. D4 — Publication, interruption and locking

- Binary: `<build>/tests/<name>`.
- Metadata: `<build>/tests/<name>.build.json`.
- Persistent compiler log: `<build>/tests/<name>.compile.log`.

Exact metadata fields: `schema` (`s71-v1`), `state` (`complete`), `test`, `compile_key` (global resume key), `binary_key`, `mode` (`exact`/`global`), `dependencies` (array of absolute lexical paths), `binary_sha256`, `binary_size` (integer), `compile_log_sha256`. Use `strictJson` and reject duplicate, missing or unknown fields, incorrect types, wrong test names, empty dependencies and unknown schemas.

Sequence:
1. After validating arguments, acquire a nonblocking exclusive lock on `<build>/runner.lock` before modifying run files. On POSIX, call libc `flock` with `LOCK_EX | LOCK_NB` from `tools/run_tests.nim`, using a close-on-exec descriptor. If held, exit 2 without changing files. The OS releases it when the process dies. Do not unlink the lock file. Nested fixture runners use different build directories. On platforms without this lock, disable cross-run binary reuse.
2. Inspect prior metadata to determine the source-change classification.
3. A hit requires matching keys, a regular executable binary with matching size and SHA-256, and a matching compiler log. Restore that log atomically to the current run directory.
4. Before every miss or forced compilation, remove old metadata. If removal fails, fail the job. Remove leftover temporary output, then compile into the temporary output.
5. After compilation, compare the discovered project inputs and common inputs with the initial snapshot. The initial snapshot must include every file under the source roots, configurations, inventory and tools. If anything changed, fail the job, leave no metadata and do not run the binary.
6. Atomically move the binary into place, atomically save the persistent compiler log, and atomically write completed metadata **last**.
7. On compile failure or timeout, leave no valid metadata and never execute the previous binary.
8. Run all tests and shards with fresh results. A runtime failure retains a valid compiled binary, but the next fresh run executes it again and must fail again.
9. After workers finish, freshly recheck all input identities and compare each executed file's key. If inputs changed during the run, delete affected reusable metadata and fail the overall run. Include this final check in wall time.
10. An uncacheable successful build may run its new binary once, without publishing metadata.

## 6. D5 — Reporting

- Preserve legacy `cache_class` and existing output formats. Do not set legacy phase `reused=1` for a binary hit, because that denotes reused test results.
- Add `<run>/binary_cache.tsv` with columns `file`, `decision`, `dependency_mode`, `dependency_count`, `compiler_invoked`, `lookup_s`.
- Add to `summary.json` and `budget.json`: `budget_class`, effective `target_s` and `limit_s` (in summary as `budget_target_s`, `budget_limit_s`), `forced_rebuild`, `compiled_files`, `binary_reused_files`, `changed_files`, `uncacheable_files`, `compile_failed_files`, `source_change_class`, and hashing seconds.
- `source_change_class`: `unavailable` if at least half of selected files lack compatible prior metadata; else `broad` if at least half have changed compile inputs; else `partial` if any changed; else `unchanged`. Compare previous identities even during forced rebuilds. Corruption alone is not a source change.
- Retain readable legacy history. Add `history_by_class` for W, F, broad and C, using the last 10 successful finite positive samples of each class and `computeBenchStats`. Broad, unavailable and cached runs do not enter the legacy comparable forced-run history. Keep legacy records readable; append only.

## 7. D6 — Exact runtime optimizations

Implement in this order: Poisson, mooring sweep, then boundary sampling. Measure each one before moving to the next. All retained changes must be **bit-identical**; no numerical tolerance is accepted.

Add the generic compile-time define **`cgReferenceKernels`**. Under this define, all three modified areas use their original implementations. The default build uses optimized kernels. This define is for equivalence and benchmark builds only; never enable it in default tests or acceptance runs. Normal compiler arguments put it in the binary cache key. Keeping the original branches behind this define is an explicit reference mode, not a second public implementation.

### R1 — Poisson compact stencil: `universal-mac-grid-poisson3d-nim` 1.2.0 → **1.3.0**

File: `cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib.nim`.

- Add private fields to `CgScratch[T]`: `stencil: seq[uint16]`, `stencilMask: seq[uint8]`, `stencilDims: GridDims`, `stencilValid: bool`. Memory overhead is 3 bytes per cell. Existing public fields `r`, `d`, `q` remain unchanged.
- Encode for each fluid cell:
  - bits 0–5: neighboring cell is fluid, in order −x, +x, −y, +y, −z, +z;
  - bits 6–8: diagonal count, 0–6;
  - bit 9: current cell is fluid;
  - bit 10: current cell is interior, meaning all six neighbors are inside the domain.
  - For every neighbor, if its kind is not `cellSolid`, increment diagonal; if it is `cellFluid`, set its fluid bit. This preserves behavior for solid, open and other mask values.
- Add exported `proc applyPoissonCached*[T: SomeFloat](g: GridDims; mask: openArray[uint8]; x: openArray[T]; y: var openArray[T]; s: var CgScratch[T])` and private preparation. Keep public `applyPoisson` unchanged as the reference operator.
- At the first application within a CG iteration loop, compare the full mask and `GridDims` once per solve. If different or uninitialized, rebuild into existing capacity. Check validity only once per solve thereafter because the mask is read-only during a solve.
- Integrate into both `cgSolve` and `cgSolveOp`, before their iteration loops. Retain the original initial residual application. Prepare or validate the cache only after the initial residual shows that iterations are needed, then use the cached operator for every iteration. The public standalone applyPoissonCached must validate the cache on every call; internal loop calls may use a private function after the single per-solve validation. If `maxIter <= 0` or the initial solve has converged, do not allocate a new cache.
- Interior cells with all six fluid neighbors add six values in the original order, starting from `T(0)`. Other interior cells test each bit and add only fluid neighbors in the same order. Finish with `T(diagonal) * x[c] - s`. Nonfluid cells write `T(0)`.
- Boundary cells use the original `neighborKind` general path, covering periodic wrapping, closed walls and open domain sides. This includes grids with any dimension equal to 1 or 2. Do not read neighbors marked solid or open, because those entries of `x` may contain NaN or other irrelevant values.
- **Free surface and ghost pressure:** open cells mark air. An open neighbor increments the diagonal and contributes no pressure term, exactly as now. Free-surface `cgSolveOp` calls in `src/nim_physics/fluid/eulerian_free_surface.nim` automatically use the cache, followed by the unchanged `applyExtra` coupling term. Leave `addGhostPressureRhs`, `subtractGradientMac`, `subtractGradientMacGhost` and `trueResidualOp` unchanged. Ghost pressure values affect the right-hand side and velocity correction, not stored stencil coefficients; changing only ghost values therefore needs no stencil rebuild.
- Invalidation is by content at each solve, so changes between free-surface steps, moving bodies, resizing, checkpoint restore and copied worlds are handled without mutation callbacks.
- Do not serialize or hash derived stencil fields. Existing snapshot formats and world hashes must remain unchanged. Verify that restoring a snapshot leaves scratch either empty or content-checked before reuse.
- Preserve default bounds checks, CG tolerances, iteration counts and reduction order. No allocation after warm-up when dimensions are stable.

### R2 — Mooring invariant coefficients: `universal-mooring-cable3d-nim` 1.0.0 → **1.1.0**

Files: `cg/universal_mooring_cable3d_nim/src/mooring_cable3d_lib.nim`, `src/nim_physics/dynamics/world.nim` (`stepMooringSubstep`).

Add:
```nim
proc solveMoorSweepEnv*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; h: T; parity, nSegments: int)
```
It visits segments `parity, parity+2, ...` below `nSegments`. Replace the two world loops with parity 0 followed by parity 1, leaving seabed and end constraints between sweeps of successive iterations exactly as now.

- Within one sweep, compute coefficients lazily on the **first segment that passes both original early returns**, then reuse them for that sweep. Preserve exceptions and NaN behavior for sweeps in which every segment returns early.
- Coefficients, with original parenthesization:
  - `hh = h * h`
  - `alpha = line.l0 / lt.ea`
  - `at = alpha / hh`
  - `beta = lt.dampingBA / line.l0` if `lt.dampingBA >= T(0)`, else `-lt.dampingBA * sqrt(lt.ea * lt.massPerLen)`
  - if `beta > T(0)`: `gamma = at * (beta * hh) / h`
- Segment solving changes positions and `tensionLambda`, not `l0`, line type or `h`. End constraints run only after both sweeps. Therefore coefficients are invariant within a sweep. Recompute on the next sweep and never store them across substeps.
- Implement the single-segment and sweep procedures through one private inline template so arithmetic is shared. Keep public `solveMoorSegmentEnv` and `solveMoorSegment` signatures and behavior.
- Read only the scalar fields needed instead of copying the whole `line.lineType`. Retain the original dot-product computations.
- Preserve early returns for `len < T(1e-15)` and for slack segments (`C <= T(0)` and zero `tensionLambda`), pinned/isotropic/anisotropic branches, Gauss–Seidel order and all iteration counts.

### R3 — Fluid boundary sampling: `src/nim_physics/fluid/eulerian_grid.nim`

- Leave the existing interior fast paths of `sampleComp` and `sampleScalar` unchanged.
- In the boundary branch of `sampleComp`, precompute for each axis the two resolved indices and the corresponding ghost-side flags, using exactly the mapping in `compAt(..., homog=false)`. This replaces eight repetitions of three-axis boundary mapping with six axis mappings.
- Then visit corners `dk = 0..1`, `dj = 0..1`, `di = 0..1` and read `arr[f.compIdx(...)]`. Apply wall reflections in axis order x, y, z: `result = T(2) * vc(f.cfg.wallVelocity[ghost], c) - result`.
- Preserve the boundary branch's own accumulation: initialize `mn = T(Inf)`, `mx = T(-Inf)`, `result = T(0)`, update min/max for each corner, and add `wi * wj * wk * val` with its existing left-to-right multiplication. Do **not** substitute the interior interpolation formula.
- Preserve `compAt` for other callers. Keep this sampling change in `src/nim_physics/fluid/eulerian_grid.nim`: it depends directly on `EulerianFluid` layout and boundary configuration. Do not create a duplicate widget implementation.
- Freeze boundary sampling as a limited change. If its paired measurement does not improve execution, revert only R3.

### Prohibited changes

Keep default runtime checks, stack traces and `-ffp-contract=off`. No `-d:danger`, blanket release mode, disabled checks or `-ffast-math`. Do not reduce assertions, tolerances, seeds, grid sizes, step counts, precisions or thread modes.

## 8. End-to-end and adversarial test plan

Add auto-discovered **`tests/test_slice71_test_throughput.nim`** and tracked **`tests/test_slice71_test_throughput.nims`** with `switch("opt", "speed")` and `switch("define", "nimAllocStats")`. Add the required helper `tests/slice71_world_trace.nim`, which is not auto-discovered. Register counts with explicit `--update-baseline` after success.

Target ≤ **90 s worker time** for the new file, compiling the runner once and sharing immutable fixture builds. The previous 60 s proposal is too tight if the file also runs many real-engine scenarios; use golden reference traces to avoid compiling a second full engine in every suite run. All fixture files and mutations live in unique temporary directories and are cleaned in `finally`. Kill only processes started by the fixture.

### Named tests

| Test | Required checks |
|---|---|
| **T71-1** world-step equivalence | Run the real `PhysicsWorld` through `step()`, and report exact bit traces described below. |
| **T71-2** parallel, transactional and allocation equivalence | Repeat representative scenes with `stepParallel()` at 1 and 4 threads and `tryStep()`; snapshots, rollback and zero steady-state allocations. |
| **T71-3** runner cache and world end-to-end | Temporary suite with one real-engine test and one independent small test. First parallel run compiles all; second run compiles none and executes all again. Runtime append-only counters prove execution. Output traces match. Then `--rebuild` compiles all and executes all. |
| **T71-4** source and configuration invalidation | Every mutation below causes the expected rebuild and changed output, followed by a hit on repetition. Restore original contents and verify a valid entry can hit again only if its recorded inputs match. |
| **T71-5** corruption, failures and interruption | Corrupt/partial artifacts, simultaneous edits, locks, failed compilation and interruptions. |
| **T71-6** modes, shards and budgets | Serial, debug, fast, custom flags, resume, shard unions, classification and budget thresholds. |

### World-step matrix

For **both float32 and float64**, run:

- Closed Eulerian fluid with scattered solid cells; fully periodic fluid; mixed open/moving-wall fluid; and free-surface liquid with hydrostatic ghost pressure.
- Grid sizes **1×1×1, 2×3×4, 4×5×3, and 8×8×8** at the kernel level. At world level, run all four regimes on **4×5×3**, and additionally run closed and free-surface regimes on **3×4×3 and 8×8×8**, four steps per scene. Perturb initial velocity or pressure so CG actually iterates.
- World scenes include a kinematic solid moving through the grid between steps, changing free-surface topology, and at least one two-way coupled rigid body per precision on the 4×5×3 grid.
- Mooring per precision: lines with 1, 4 and 5 segments; slack and stretched segments; isotropic and anisotropic added mass; zero, positive and negative damping; pinned and free ends; submerged, partially submerged and dry nodes; seabed contact. Change line stiffness/damping between world steps to verify coefficients are recomputed.
- Kernel-only adversarial values: signed zeros, isolated fluid cells, all-solid and all-open grids, all three mask kinds, and NaN stored in nonfluid `x` cells. Change one scratch object's mask and dimensions between solves. Compare `cgSolve`, `cgSolveOp` with no extra operator and with a simple extra operator, including iteration counts.
- Sampling: verify boundary and corner behavior through the world scenes. Add widget/internal checks where existing module access permits; do not export private engine APIs solely for testing.

**Reference oracle:** before changing kernels, the build runs `tests/slice71_world_trace.nim` against unmodified `bf19a3b` and saves exact output to `tests/slice71_reference.tsv`. Record the generating commit in its header. For each scene and step, record a SHA-256 digest of the raw bits of pressure, three velocity components, relevant liquid/rigid-body state, mooring positions, velocities and tensions, plus CG iteration counts. Compare the resulting digests and iteration counts exactly, including the representation of signed zeros. If a baseline produces NaN in a kernel-only case, compare raw bits as well. T71-1 compares the optimized build with this committed file. Never regenerate expected traces from optimized code to resolve a mismatch.

Additionally, once during acceptance, compile the same trace helper with `-d:cgReferenceKernels` and run it; its output must match both the golden file and optimized output. Run T71-1/T71-2 world behavior under both `--mm:arc` and `--mm:orc` outside the main suite.

Parallel worlds are compared against the corresponding baseline parallel trace for the same thread mode. For mooring and rigid bodies, save/restore snapshots or checkpoints and continue; free-surface snapshot refusal remains unchanged. Send `Inf`/`NaN` time steps to `tryStep()` and require rejection with unchanged state. After warm-up, assert zero steady-state allocations in the fluid and mooring scenes under `-d:nimAllocStats`.

### T71-4 invalidation sweep

Use small fixture modules and a recording `--nim` wrapper that delegates to real Nim and logs compile invocations separately from version queries.

1. Edit the root test; direct import; transitive import; nested include; macro-generated import; and a module used by an expanded template.
2. Edit widget source; change only `widget.json` version; remove and restore widget metadata.
3. Change `-d:` define and undefine, including a conditional import that adds a dependency. Switch default → debug → fast → default.
4. Change Nim version using a delegating compiler wrapper whose `--version` output changes. Also change only the wrapper's bytes while keeping its version text, and replace or retarget the selected compiler executable. This tests the actual identity mechanism without installing another compiler.
5. Add, edit and remove per-test `.nims`, root `config.nims` and an ancestor configuration; change an allowlisted environment variable among absent, empty and nonempty.
6. Add and remove a shadowing import; retarget and break a symlink; delete a dependency and confirm compilation fails.
7. Change literal compile-time input for global fallback; use external `staticRead`, compile-time environment access and subprocess input to confirm no reusable metadata is saved. Disable capture using conflicting flags and expect exit 2.
8. Edit an unrelated test and require the other test to hit while both execute.
9. For content edits, include same-size changes with restored modification times.

### T71-5 corruption and interruption sweep

- Delete, truncate to zero, truncate halfway, flip one bit, and remove executable permission from a cached binary.
- Delete or truncate metadata and saved compiler log; inject duplicate JSON keys, unknown fields, wrong types, unknown schema and legacy `s69-v2` metadata. Every case rebuilds.
- Interrupt a forced rebuild using a wrapper synchronized by a marker file: before compilation, during compilation, after the compiler creates a partial output, and after the compiler finishes but before returning.
- No production fault hooks are required. Test publication stages by constructing on-disk states: metadata absent with a newly moved binary and old log; metadata absent with new binary and new log; and a leftover metadata temporary file. Each must rebuild. Also perform an actual interruption during compilation.
- Interrupt during test execution. Fresh restart executes every test; `--resume` preserves only valid completed results.
- Restore a previously successful binary state, introduce a syntax error, and run twice: both runs fail and neither executes the stale binary. Repair and confirm success.
- Make the compiler wrapper modify a source during compilation; require failure and no published metadata.
- Start two runners on one build directory; the second exits 2 and leaves the first runner's files intact. A different build directory can run concurrently. Kill the owning fixture runner and confirm the lock is released.
- Inject assertion failure, crash, timeout, missing test and duplicate shard output with both newly compiled and cached binaries. All fail.

### T71-6 modes and budget sweep

- Distribute fixtures across 1, 2, 4 and 8 workers rather than repeating every expensive case at every count.
- Sharded fixture: compile once, run every shard exactly once on fresh and cached runs; mutate shard plan and add a new test.
- Verify serial live output, `--only`, `--debug`, `--no-shards`, `--resume`, and conflicting option exit codes.
- Pure budget checks: below, equal to and above 550, 600, 660, 1800 and 2100 s; invalid timing values; W/F/C classification; reconstructed broad rebuild. Broad and cached runs must fail when over their strict limits.
- Read legacy history; refuse budget updates after cached, failed, resumed or cold runs; allow update after a successful forced run.

Preserve all existing tests. In Slice 59 and Slice 69 tests, change only assertions whose explicit subject is that every fresh run invokes Nim. Where an old test needs an actual compilation, give that invocation `--rebuild` and retain its assertions. Keep every old test name and assertion; document each such adjustment.

## 9. Measurement protocol and acceptance gates

Run full suites sequentially when the shared box is reasonably idle. Record load, workers, cache class, compiler invocation counts, compile sum, run sum and wall time. Never terminate other workloads.

1. **B — measured before:** at the beginning of Cycle 283, on unmodified `bf19a3b`, run one warm full `nimble test -j:8 --budget:warn`. Preserve its complete logs, manifest, `per_test.tsv`, phases and summaries in `vault/prototypes/cycle283_logs/`. If the preserved caches are cold, record that fact; do not label it warm. Also cite Slice 70's historical 664.7 s.
2. Implement and run targeted alternating before/after benchmarks: `test_collision` or `test_slice22`, Slice 66 fluid, Slice 57 snapshots and Slice 70 free surface. Use at least three alternating pairs for representative short scenarios and report medians.
3. **A-F — forced after:** `nimble test -j:8 --rebuild --budget:strict`. Require zero cold files and one compiler invocation per selected file.
4. **A-W — cached after:** immediately run `nimble test -j:8 --budget:strict` without changing inputs. Require zero compiler invocations and every file reused.
5. Verify a broad edit in an isolated fixture and by compiling a representative subset after appending a harmless comment to a copied `world.nim`; require dependent tests to rebuild. A forced full run bounds the compiler work of a broad edit because it compiles every file. Do not require a fourth full run solely for this classification check.

If preserving baseline logs and three full runs would exceed the available wake, still do not substitute projections for measurements. Preserve completed results and report the build as incomplete.

| Gate | Requirement |
|---|---|
| **S71-1 coverage** | Every original 87-file entry and all 1084 baseline named tests run in both A-F and A-W, plus T71-1..T71-6. At least 88 files and 1090 OK, 0 failures. Compare file, suite and test-name multisets, not only totals. Exact shard unions; no resumed results. |
| **S71-2 time** | A-F ≤ 600 s target / 660 s strict; A-W ≤ 550 s target / 600 s strict. Report B, A-F and A-W and per-file before/after differences. |
| **S71-3 identity** | `tools/compare_test_logs.nim` shows all original physics output identical, using only existing timing normalizations. No new normalization rules. Compiler-only runner tests may have documented output differences limited to cache diagnostics. |
| **S71-4 reuse and modes** | T71-3..T71-6 pass; ≥85/87 original files cacheable; serial/debug/resume checks pass. |
| **S71-5 world** | T71-1 and T71-2 pass under default memory management and ARC/ORC verification; all bits identical. |
| **S71-6 no weakening** | Diff review against `bf19a3b`: no removed, skipped or weakened test, no reduced numerical workload, no changed default flags. Existing Slice 59 and Slice 69 tests pass. |
| **S71-7 packaging** | Changed widgets pass `cartograph validate`; local `nimble install -y` and all three `nimble verify_pkg` modes pass. Update dependent version assertions only if they pin a widget version intentionally changed here, retaining the assertion's strength. |
| **S71-8 cost** | New test file ≤90 s worker time. If exceeded, reduce fixture overhead while retaining all named cases. |

## 10. Cartograph

Checked `.cartograph/departments` and `.cartograph/library`; both existing links resolve. The only department is woodworking, unrelated to this work. Read current `widget.json`, source signatures and test usage for the widgets below. Installed source trees match the library.

| Action | Widget | Use |
|---|---|---|
| **Extend** | `universal-parallel-test-runner-nim` **1.1.0 → 1.2.0** | Reuse `canonicalEncode`, `canonicalKey`, `sha256Hex`, `strictJson`, `requireFields`, `evaluateBudget`, `isColdRun`, `compareTestLogs`. Add pure `src/parallel_test_binary_cache.nim`, exported by `parallel_test_runner_lib.nim`; streaming SHA-256; classification and budget selection. Update widget tests and example. |
| **Extend** | `universal-mac-grid-poisson3d-nim` **1.2.0 → 1.3.0** | R1; extend `cgSolve`, `cgSolveOp`, leaving `applyPoisson` as reference. Add widget tests for all boundary regimes. |
| **Extend** | `universal-mooring-cable3d-nim` **1.0.0 → 1.1.0** | R2; add sweep API and differential widget tests. |
| **Reuse unchanged** | `universal-bench-stats-nim` **1.0.0** | `computeBenchStats(samplesMs)` for separate histories. |
| **Reuse unchanged** | `universal-vof-transport3d-nim` **1.0.1**, `universal-rigid-face-coupling-nim` **1.0.0** | Existing free-surface and two-way coupling paths exercised by world tests. |

Define the new pure runner API as follows:
```nim
type
  DependencyMode* = enum dmExact, dmGlobal
  ReuseDecision* = enum rdHit, rdMissing, rdInvalid, rdInputsChanged,
                        rdBinaryChanged, rdLogChanged, rdForced

func compileInputKey*(groups: openArray[tuple[name: string, fields: seq[string]]]): string
func decideBinaryReuse*(metadataPresent, metadataValid, inputsMatch, binaryMatch,
                        logMatch, binaryExecutable, forceRebuild: bool): ReuseDecision
func classifySourceChange*(selected, unavailable, changed: int): string
func splitProcessingOutput*(output: string): tuple[paths: seq[string], cleaned: string, valid: bool]
```
The Nim declaration may declare a named type for the group tuple; keep the same semantics. Filesystem and process I/O remain in `tools/run_tests.nim`. Widgets must not import other widgets; connect widgets in project code.

**Extract:** extract the reusable cache decision, processing-log parsing and source-change classification into the existing runner widget as the new module above. Do not create a separate build-cache widget; none was found, and the existing runner widget is the appropriate home. Do not extract Eulerian sampling in this slice because it is coupled to `EulerianFluid`. Avoid `universal-fp-state-hash-nim` for cache keys because it normalizes signed zeros.

Validate with `cartograph validate cg/<widget_dir>`, then local check-in `cartograph checkin cg/<widget_dir> --bump minor --reason "..." --no-publish`. For a reverted runtime widget, do not bump its version. Do not edit `.cartograph/library` directly or change Cartograph production deployments, releases or merges.

## 11. Build order and fallbacks

1. Record B and generate baseline golden traces.
2. Implement runner widget extension, runner cache and reporting; run Slice 59, Slice 69 and T71-3..T71-6.
3. Implement R1, then R2, then R3, measuring and checking identity after each.
4. Validate and locally check in widgets; run full A-F and A-W.
5. Run mode and packaging checks. Update `tests/expected_ok.tsv`; update time budget only through the allowed command.
6. Write `vault/284-slice71-test-throughput-build.md`, update vault docs and commit locally. Do not push.

**Exact file list:** `tools/run_tests.nim`; `nim_physics.nimble` (help text); `src/nim_physics/fluid/eulerian_grid.nim`; `src/nim_physics/dynamics/world.nim`; the three extended widgets under `cg/` (source, tests, examples, metadata); new Slice 71 test, helper, reference data and `.nims`; `tests/test_slice59_test_runner.nim`; `tests/test_slice69_test_budget.nim`; `tests/expected_ok.tsv`; `tests/time_budget.tsv` only via explicit update; vault documentation and logs. Update other tests only for their explicit widget-version pins, if present.

Fallbacks, fixed in advance:
- **Incorrect or mismatching kernel:** revert that kernel to its original implementation immediately. Any bit mismatch fails the gate.
- **A kernel has no measured benefit:** if two alternating measurement series show ≥3% regression in its representative scenario, disable/revert that kernel. Keep the other correct kernels.
- **F misses 600 s:** use the single confirmation run only if contention is plausible. Otherwise, one bounded additional action is allowed: start the longest cached or remaining shard jobs earlier using existing LPT estimates, without changing tests. If still missed, preserve correct code, record partial acceptance and leave OQ-S70-10 open for a later runtime-focused hardening slice.
- **W misses 550 s:** inspect lookup/hashing and runtime costs. Do not skip binary verification. Record the miss.
- **Cache correctness defect:** disable default binary reuse (default to normal compilation), retain tests, and do not claim full acceptance. Never ship a known stale-cache path.
- **Time runs out:** prioritize safe cache correctness and R1. R2 and R3 may remain unimplemented only if reverted cleanly and documented. Do not check in unfinished widgets.
- Under no fallback may tests be removed, skipped or weakened, or budgets be raised after measurement.

## 12. Sources

1. `vault/281-slice71-test-suite-throughput-research.md`, `vault/282-slice71-test-throughput-probes.md`, `vault/275-slice69-wall-time-spec-freeze.md` (D5–D7), and `vault/prototypes/cycle281_*`.
2. Current source at `bf19a3b`: `tools/run_tests.nim`, `nim_physics.nimble`, `cg/universal_parallel_test_runner_nim/`, `cg/universal_mac_grid_poisson3d_nim/`, `cg/universal_mooring_cable3d_nim/`, `src/nim_physics/fluid/eulerian_grid.nim`, `src/nim_physics/fluid/eulerian_free_surface.nim`.
3. Nim Compiler User Guide: https://nim-lang.org/docs/nimc.html .
4. A. Mokhov, N. Mitchell and S. Peyton Jones, "Build systems à la carte", ICFP 2018: https://www.microsoft.com/en-us/research/publication/build-systems-la-carte/ .
