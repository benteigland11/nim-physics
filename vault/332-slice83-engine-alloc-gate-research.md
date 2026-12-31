# 332 — Slice 83 research (Cycle 329, Slot 1, Odd Hardening Track): engine-wide allocation audit, uncounted reallocations, and a fail-closed whole-engine gate

Date: 2026-12-31 (from 16:17 EST). Base: `main` at eb3c7ab. Publisher status was checked before this wake: stage clean, remote main 756745c, no live run, last nightly push 2026-12-31 01:47 EST. Nothing was pushed and no full suite was run.

## 1. Question
After Note 331 traced the vehicle regression to a tire closure, can the same fail-closed allocation gate cover the whole engine? Which other hot paths allocate, does `-d:nimAllocStats` detect every kind of heap growth, and how should `nimble bench_allocs`, GitHub CI and the default tests enforce the result without multiplying compile cost?

## 2. Measurements
Environment: Nim 2.4.4, release builds, `--threads:on`, `-d:nimAllocStats`; ARC unless stated otherwise. Fresh binaries were built from eb3c7ab. Probes and raw CSV/logs are outside the repository in `/workspace/nim-physics-cycle329/`. Timings describe run cost only.

### 2.1 Existing benchmark suite
Each of the 43 selectors was run separately with `--prec=both --threads=4 --alloc-audit --warmup=10 --frames=20 --validate-hashes`. Some scenes ignore `--threads` or clamp warmup and frames. All finished processes exited 0 and printed no hash mismatch. The sum of process times was 114.83 s, including one 25 s timeout.

| Result | Records (f32 + f64) |
|---|---:|
| Step and kernel records reporting 0 allocations | 120 |
| Step records reporting nonzero allocations | 4 |
| Snapshot save/restore records reporting 0 | 20 |
| Snapshot save/restore records reporting nonzero | 4 |
| Records with no allocation measurement (n/a) | 20 |
| **Total CSV records** | **168** |

- The 120 zero records cover rigid pyramids and parallel multi-island pyramids, ragdoll joints and articulations, BVH, soft tet cubes, cloth and cloth CCD, terrain, compounds, rotational and small-body CCD, PBF, six-way multiphysics, Cosserat rods, public queries/events, MLS-MPM, electromagnetics, aerodynamics, orbital motion, marine, mooring, propulsion, granular simulation, Eulerian fluids, tendons, hydroelastic contact and CFD-DEM. Most parallel scenes ran with 4 workers; `cloth_swept_ccd_par` always ran 1, 2, 4 and 8.
- Vehicles reproduced Note 331: `vehicle_world` **32/step**, `vehicle_drivetrain` **48/step**, both precisions.
- `snapshot_wave2_save_restore` (a vehicle on dry sand, plus orbit and fracture) reported **340 allocations per combined save/restore iteration** in both precisions. This single measurement is copied into both the `_save` and `_restore` records (`benchmarks/bench_suite.nim:2154–2190`), so the two rows must not be added together. All other measured snapshot benchmarks reported 0.
- Rebuilding the benchmark against Note 331's isolated fixed tire widget gave **0** for both vehicle scenes with unchanged hashes. The wave-2 snapshot benchmark still reported **340** in both precisions, with the same hashes (E9A4A78B224AA226 f32, 498F1086FB70F5B5 f64). It is therefore a separate issue, not part of the tire regression. A baseline f64 trace of one save/restore iteration recorded all 340 allocations: **259** in fracture encoding/decoding (116 `encodeFracture`, 143 `decodeFracture`), **74** in `rdShape` and arena decoding, **5** in vehicle decoding and **2** in orbital decoding.
- `eulerian_free_surface_32` hit my 25 s research timeout after printing f32 = **0** allocations/step; f64 was not measured for that selector. CSV is written only at the end, so this stdout record is excluded from the 168.
- Unmeasured records: 4 `snapshot_subsystems_*_step` records (ocean and rod steps are timed without counting allocations), 2 propulsion kernel records and 14 steep-wave records. The three f64 `streamfn_solve_N*_ms` records are emitted during both the f32 and f64 passes, creating duplicate identities.
- `brittle_fracture_world` reported 0, but its own comment says it simulates 16 **pre-threshold** blocks. It does not exercise fracture.

### 2.2 Nim allocation statistics miss growth of existing sequences
Nim 2.4.4 `lib/system/memalloc.nim` increments allocation counters in `alloc`, `alloc0`, `allocShared` and `allocShared0`. `realloc` calls `reallocImpl` without incrementing them. `alignedRealloc` uses this uncounted path for normally aligned blocks; only over-aligned blocks use counted allocation and deallocation. A newly created sequence is counted, while growing an already allocated sequence may not be.

| Control operation | ARC alloc/dealloc | ORC alloc/dealloc |
|---|---:|---:|
| Int sequence of length 1, append 1,000 ints; buffer address changed | 0 / 0 | 0 / 0 |
| Int sequence of length 1, `setLen(2000)` | 0 / 0 | 0 / 0 |
| Raw `realloc(nil, 32)` | 0 / 0 | 0 / 0 |
| Raw realloc of that block to 4,096 bytes | 0 / 0 | 0 / 0 |
| Free that raw block | 0 / 1 | 0 / 1 |

A separate diagnostic benchmark counted calls to the generated runtime's `reallocImpl` inside the existing measurement windows (shared reallocations route through the same function in this build). It ran 37 selectors, excluding the three large Eulerian scenes, two large mixed PBF scenes and steep waves: **134 records**, with nimAllocStats results matching the original run. The default diagnostic run took 26.05 s. Every record in the following table reported **0** through nimAllocStats.

| Scene | Precision | Workers | Reallocs: warmup 10, 20 frames | warmup 10, 100 frames | warmup 60, 100 frames | warmup 180, 100 frames |
|---|---:|---:|---:|---:|---:|---:|
| cloth_swept_ccd_16x16 | f32 and f64 | 1 | 2 each | 2 each | 2 each | — |
| cloth_swept_ccd_par_24x24 | f32 and f64 | 1 | 2 each | 2 each | 2 each | — |
| cloth_swept_ccd_par_24x24 | f32 and f64 | 2 | 6 each | 6 each | 6 each | — |
| cloth_swept_ccd_par_24x24 | f32 and f64 | 4 | 8 each | 8 each | 8 each | — |
| cloth_swept_ccd_par_24x24 | f32 and f64 | 8 | 15 each | 15 each | 15 each | — |
| granular_pour | f32 and f64 | 1 | 16 each | 24 each | 0 each | — |
| cfd_dem_bed | f32 / f64 | 1 | 2 / 8 | 5 / 11 | 5 / 11 | 0 / 0 |

— means not run. A longer requested warmup did not change cloth CCD because its warmup is capped at 5; its measured frames are capped at 25 (serial) or 20 (parallel). CFD-DEM already enforces a minimum warmup of 60. Stack traces from f64 runs located cloth reallocations in `resolveSweptThinShellCcd` (`radixSortByKey` and `queryLeafRangeInto`), granular-pour reallocations in `contactLaw`/`demWallContact` and `demStepEnd`, and CFD-DEM reallocations in `demStepEnd`, `queryPairs`, `sortPairsReusable` and `rebuildNeighbors`. These are buffer growth events. Cloth counts did not increase when the measurement was extended; granular and CFD-DEM reached zero after longer warmup. This does not establish that every later contact pattern is reallocation-free.

### 2.3 Longer existing examples, measured per step
Instrumented copies of 11 existing examples counted only the simulation step; example-side logging and preprocessing were outside the window. Steps are numbered from 1. **All 21 runs produced identical counts under ARC and ORC**, and both processes exited 0 with the examples' assertions passing. CCD ran f32 and f64; the other examples are f64.

| Example | Steps | First 10 steps, alloc/dealloc | Steps 11–end, alloc/dealloc | Observed events (step: alloc/dealloc) |
|---|---:|---:|---:|---|
| box_stack (sleeping) | 300 | 0 / 0 | 0 / 0 | none |
| falling_boxes | 180 | 0 / 0 | 0 / 0 | none |
| ragdoll | 180 | 0 / 0 | 0 / 0 | none |
| cosserat_rod | 180 | 0 / 0 | 0 / 0 | none |
| fluid_dam_break | 60 | 0 / 0 | 0 / 0 | none |
| mooring_cable | 180 | 0 / 0 | 0 / 0 | none |
| mls_mpm_granular_coupling | 80 | 0 / 0 | 0 / 0 | none |
| CCD bullets, 10 runs (each precision: serial, rerun, 4 workers, SIMD, SIMD 8 workers) | 180 each | 1 / 0 in f32 SIMD; 0 otherwise | 0 / 0 | f32 SIMD step 1: 1/0 |
| granular_hopper | 180 | 9 / 0 | 8 / 0 | 1: 9/0; 14: 8/0 |
| hydroelastic_grasp | 360 | 1 / 0 | 4 / 0 | 1: 1/0; 29: 4/0 |
| brittle fracture, anchored wall | 40 | 2,479 / 2,447 | 0 / 0 | 1: 6/0; 2: 2,473/2,446; 3: 0/1 |
| brittle fracture, falling glass | 90 | 6 / 0 | 1,608 / 1,564 | 1: 6/0; 20: 860/825; 21: 0/1; 26: 748/737; 27: 0/1 |

CCD was shortened from 1,800 to 180 steps per run for this probe. It allocates its own `before` sequence each step; that belongs to the example and was outside the measured step.

Separate generated-C stack traces (ARC) recorded the same totals: 17 allocations in granular hopper, 5 in hydroelastic grasp, 2,479 in the wall and 1,614 in the glass example.
- Granular hopper: `stepGranularSubstep`, `demStepEnd`, `contactLaw` and neighbor rebuilding.
- Hydroelastic grasp: `hydroAddPatch`, `buildHydroPatches`, `refreshHydroPatches`.
- Fracture: 2,131 of 2,479 wall allocations and 1,217 of 1,614 glass allocations were attributed directly to `clipHalfSpace` under `voronoiFracturePolyhedron` → `stepBrittleFracture`; the rest came from fragment construction, registration and copying.

A uniform 10-step warmup would falsely fail granular hopper, hydroelastic grasp and delayed fracture. Fracture also has a **deallocation-only step** immediately after each fracture, which an allocation-only check misses. All 21 example runs had zero nimAllocStats allocations and deallocations after step 60.

### 2.4 Other closures in generated code
The benchmark's generated C contains closure environment types for three library functions: the tire widget's `stepRelaxationAndWheelSpin`, `colorHypergraph` in `universal_hypergraph_coloring_nim`, and `solveFreeHangingCatenary` in `universal_mooring_cable3d_nim`. Other closure environments belonged to benchmark setup.
- `colorHypergraph` is called by `ensureColors`, which returns early unless soft-body coloring is dirty (`src/nim_physics/soft/soft_body.nim:100–152`).
- `solveFreeHangingCatenary` has a capturing nested `resid`; its widget callers at lines 329 and 336 are in `initMoorLine`.
Static inspection of closures is useful for review but does not replace runtime measurement. No change to these two initialization paths is proposed for Slice 83.

### 2.5 Vacuous benchmark passes
The current binary exited **0** for `--scene=nonexistent`, `--prec=bad`, and `--scene=vehicle_world --prec=f64 --frames=0`, each with `--alloc-audit`. The first two produced no records; the last printed **0.00 allocations/step** for the vehicle scene that normally allocates 32. The CLI parser also ignores unknown options. A strict gate must reject all of these.

## 3. Nim ARC/ORC idioms
Results from `/workspace/nim-physics-cycle329/idioms.nim` were identical for ARC and ORC.

| Idiom | Allocations / deallocations |
|---|---:|
| Nested procedure capturing a local | 1 / 1 |
| Nested procedure using only its parameter | 0 / 0 |
| Module-level inline helper with explicit arguments | 0 / 0 |
| Template accessing the enclosing local | 0 / 0 |
| Returned capturing closure | 1 / 0 |
| Fresh nonempty sequence | 1 / 0 |
| Persistent sequence reset with `setLen(0)` and refilled within capacity | 0 / 0 |
| `openArray` read of a sequence | 0 / 0 |
| Copying and extending a sequence | 1 / 0 |
| Fresh conversion of an integer to string | 1 / 0 |
| Reusing a string buffer with `setLen(0)` and appending | 0 / 0 |
| Outer measurement around legacy `measureAllocDelta` of an empty block | 1 / 1 |
| Outer measurement around numeric `privateAccess` delta or lazy equality check, empty block | 0 / 0 |

Some values were destroyed after the measurement window ended. A separate control confirmed this: a template that read the counters immediately after its body saw **1 allocation / 0 deallocations** for a local sequence; wrapping the body in an inner `block` included the local destructor and saw **1 / 1**. Without nimAllocStats, every idiom reported zero, including the capturing closure.

Sources:
1. Nim manual, **Closures**: https://nim-lang.org/docs/manual.html (local Nim 2.4.4 `doc/manual.md:4437–4447`). Captured variables live in an environment that may be allocated on the heap or, if the compiler determines it is safe, on the stack.
2. Araq, Nim forum, **Nested procs, closures. Heap allocation: when?**, June 2016: https://forum.nim-lang.org/t/2294. He advised against closures in performance-sensitive code and suggested templates for non-escaping cases. This describes the compiler at that time; the measurements above show current behavior.
3. Nim forum, **Performance issue with closure**, April 2021: https://forum.nim-lang.org/t/7738. Participants recommended passing state explicitly to nimcall procedures. Araq said implementing closures correctly had left no resources for an optimizing implementation and recommended the workarounds.
4. Andreas Rumpf, **Introduction to ARC/ORC in Nim**: https://nim-lang.org/blog/2020/10/15/introduction-to-arc-orc-in-nim.html. ARC inserts destructor calls, and a value is destroyed when its scope ends.
5. Nim, **Memory Management**: https://nim-lang.org/docs/mm.html. ORC is the default; ARC omits the cycle collector; `--expandArc:functionName` shows inserted memory operations.
6. Nim, **Destructors and Move Semantics**, Lent type: https://nim-lang.org/docs/destructors.html. `sink` transfers ownership and `lent` returns a view, reducing copies.
7. Nim manual, **Open arrays** and **Templates**: https://nim-lang.org/docs/manual.html (local `doc/manual.md:1637` and `6350`).
8. Nim issue **#23742**, `setLen(0)`: https://github.com/nim-lang/Nim/issues/23742. The discussion describes `setLen` as a way to reuse existing memory. My empty-sequence control on Nim 2.4.4 reported 0/0.
9. Nim runtime, local `lib/system/memalloc.nim:63–89, 319–369`; https://nim-lang.org/docs/system.html. `AllocStats` fields are private; global atomic counters include worker threads. `std/importutils.privateAccess` allows named access to private fields, but that module is marked experimental: https://nim-lang.org/docs/importutils.html.
10. Nim compiler user guide, **Configuration files**: https://nim-lang.org/docs/nimc.html. The repository runner supports per-test `.nims` files (`tools/run_tests.nim`).

Policy for hot code: pass explicit arguments or a `var` context to inline helpers; use templates only for small non-escaping helpers; keep scratch buffers in the world; reserve during setup and reuse with `setLen(0)`; accept `openArray` views or return `lent` values instead of new sequences; format diagnostics outside the step. Verify every change at runtime.

## 4. Test instrumentation audit
Of 138 `tests/test_*.nim` entry files, a textual scan following local imports and includes under `tests/` found **33** that contain allocation-check code and enable `nimAllocStats` through a sibling config, and **41** that contain such code without enabling it. The latter include conditional checks that are silently skipped and calls to `measureAllocDelta`, which returns zero without instrumentation. Examples include `test_parallel_and_bench`, extended joints, thin-shell CCD, PBF, multiphysics, Cosserat rods, MLS-MPM, brittle fracture, Slice 50 vehicles and snapshot tests.

These 41 files touch **16 existing compile groups**. Only members with identical configuration signatures are compiled together (`tools/run_tests.nim`, `planGroups`), so changing one member can split its group. `tests/test_slice69_test_budget.nim` T69-0 freezes the number of `.nims` files (100) and requires some sets of tests to remain uninstrumented. `tests/time_budget.tsv` records a 600 s target, 660 s limit and 501.642 s baseline. Default tests use Nim's default ORC; `tests/test_slice76_arc.nims` shows the existing convention of setting `mm=arc` explicitly.

## 5. Cartograph
`.cartograph/library` → `/home/box/.local/share/cartograph/Widget_Library` and `.cartograph/departments` → `/home/box/.local/share/cartograph/Departments` are linked and resolve. Read all **67** canonical `widget.json` files and searched library sources for `getAllocStats`, `nimAllocStats`, `getOccupiedMem` and `getTotalMem`. Only `universal-bench-stats-nim` provides a reusable allocation-counter implementation; the other matches are tests inside four widgets. The departments directory contains only `woodworking`.

| Candidate | Fit |
|---|---|
| `universal-bench-stats-nim` 1.0.0 | **Primary.** Library and local source are identical. Extend to proposed 1.1.0 with the shared audit and gate evaluator. No new counter widget needed. |
| `universal-vehicle-tire3d-nim` 1.1.0 | Vehicle fix from Note 331, proposed 1.1.1. |
| `universal-fork-join-pool-nim` 1.3.0 | Parallel audit; create and shut down the pool outside measurement. |
| `universal-thin-shell-ccd-nim` 1.0.0 | Related to the cloth CCD path where buffers grew; use longer warmup or reserved scratch capacity. |
| `universal-convex-fracture3d-nim` 1.0.0 | Main source of fracture-event allocations. Candidate for later reusable clipping buffers; defer to another slice. |
| `universal-pressure-field-contact3d-nim` 1.0.0 | Hydroelastic coverage; the grasp example grew buffers at step 29. |
| `universal-hertz-mindlin-contact-nim` 1.1.0, `universal-radix-sort64-nim` 1.0.0 | Existing granular and sorting components used along paths that grew buffers; reuse for longer tests. |
| `universal-pair-events-nim` 1.0.0, `universal-binary-codec-nim` 1.0.0 | Existing event tracking and capacity-reusing binary writer; useful patterns for persistent event and checkpoint buffers. |
| `universal-parallel-test-runner-nim` 1.3.0 | Existing test-runner logic; retain per-test configuration and compile groups. |

No Cartograph library files were edited.

## 6. Refined Slice 83 specification (supersedes only the gate-related parts of Note 331; not frozen)

Retain Note 331's tire fix, gates S83-1 through S83-9, adversarial sweep and 90 s six-car convoy viability scene. The following decisions resolve the allocation API, compiler flags and gate scope.

### 6.1 Counter API: `universal-bench-stats-nim` 1.1.0
- Name the result accurately: Nim's public counters count **allocations and deallocations recorded by nimAllocStats**, not every reallocation. Document this limitation in the widget and benchmark output.
- Use public equality as the fast path:
  1. If uninstrumented, mark the audit invalid and fail at the end of the audit; do not return a successful zero.
  2. Read `s0 = getAllocStats()`, execute the body inside an inner `block`, then read `s1 = getAllocStats()` in `finally` so an exception still records the step and is then re-raised.
  3. If `(s1 - s0) == AllocStats()`, increment only integer step counts. No string is created.
  4. Otherwise parse `$(s1 - s0)` after the window. If parsing fails, mark the audit invalid.
- `privateAccess(AllocStats)` also compiled and returned numeric deltas without allocation on Nim 2.4.4, but `std/importutils` is experimental. Keep it out of the shipped widget. Never use the research probe's layout cast.
- `AllocAudit` stores exact integers: `steps`, `allocs`, `deallocs`, `reallocs` (with a separate `reallocsMeasured` flag), `violatingSteps`, `firstViolatingStep`, `maxStepAllocs`, `instrumented` and `invalid`. Initialize the audit through a constructor so instrumentation status cannot default to success.
- Strict steady state: every measured step must have **0 allocations and 0 deallocations**, plus 0 reallocations when the supplemental reallocation audit is enabled. No averaging, floating-point tolerance or net allocation check.
- `auditPassed` fails for missing instrumentation, invalid data or zero steps. Keep legacy `measureAllocDelta` behavior for compatibility.
- Measurement windows must not overlap other audited work; the counters are global. Finish pool initialization before the first measured step and keep pool dispatch synchronous through the end of each step.
- Planted controls: empty block passes; a transient sequence fails; a deallocation-only step fails; one violating step among many zero steps fails; missing instrumentation fails; zero steps fail. Add a growing-sequence control documenting that nimAllocStats can report zero while the supplemental realloc counter detects it.

### 6.2 Record classification and benchmark gate
Add a classification to every benchmark record. Every new record must declare one; an unclassified record fails the gate.

| Class | Policy |
|---|---|
| **Steady simulation / kernel** | Require zero allocations and deallocations on every measured step, in f32 and f64, for every emitted worker count. Applies to vehicles and all currently measured zero-valued simulation and kernel records. |
| **Checkpoint save/restore** | Save and restore may rebuild serialized data. Still count and print exact values. Require zero where the current benchmark is already zero. For `snapshot_wave2_save_restore` only, record a named, temporary exception capped at **340 allocations per combined iteration** in each precision (a ratchet: any increase fails; reaching zero removes the exception). Measure save and restore separately, preserving the existing hash checks. |
| **Topology event** | Actual brittle fracture: assert the fracture occurred, report counts separately, and require zero in the 60 steps after the final fracture plus the one following cleanup step observed here. The exception applies only to a declared event step and its immediately following step; it is not a general allowance for all steps. |
| **Timing only** | Explicit allowlist for propulsion kernel and steep-wave evaluation records. Other missing measurements fail. Instrument the four currently unmeasured `snapshot_subsystems_*_step` records and classify them as steady simulation. |

No other exception is allowed. Any exception must identify the exact record and precision, carry an open-question reference, and be printed as an exception. Do not make a whole scene exempt.

Warmup:
- Keep warmup fixed per scene and report its counts separately. Strict mode requires at least the scene's declared minimum and **at least one measured frame**.
- Default strict audit: warmup **60**, measured **20** frames. Remove the caps that prevent strict mode from honoring a longer warmup (single-island pile, cloth CCD, parallel cloth CCD, PBF). Preserve legacy timing-mode behavior for `nimble bench`.
- CFD-DEM reallocation audit: use warmup **180**, or reserve its scratch buffers before warmup; verify 100 subsequent steps.
- Tests that cross a later structural or phase transition must either declare that transition before the run and reserve capacity for it, or fail. Never restart warmup automatically after observing an allocation.
- Record and print the **effective** warmup and frame counts, not only the requested ones.

`nimble bench_allocs`:
- Always strict by default. Compile with `-d:release -d:nimAllocStats --mm:arc --threads:on` and pass `--alloc-audit --require-zero-alloc --validate-hashes`. The direct binary must also imply `--alloc-audit` when `--require-zero-alloc` is present.
- Forward CLI arguments using the same forwarding code as `bench_validation`, including comma-separated scene lists. Preserve full-manifest checking when no selector is given.
- Exit **1** after printing all records and writing any requested CSV if any allocation violation or hash mismatch occurred. Exit **2** before running for invalid CLI arguments. Exit **2** after reporting if records are missing, duplicated, unclassified or unexpectedly unmeasured.
- Validate unknown options, scene names, precision (`f32`, `f64`, `both`), positive thread counts, nonnegative warmup and positive frames. Reject malformed numbers instead of accepting partial runs.
- Maintain an explicit manifest of expected `(selector, record, precision, threads)` tuples. Require exactly one record per expected tuple for the selected set. A full run that emits nothing fails. Emit f64-only stream-function records once per process.
- Add a separate diagnostic option `--alloc-report-only` for investigating a regression. It prints a warning and cannot be combined into a passing CI result; CI never passes it.
- `nimble bench` remains the uninstrumented timing task. Its records must not be accepted by the strict evaluator as allocation evidence.
- A small isolated Nimble task confirmed that `exec "false"` makes Nimble exit 1, so the existing Nimble execution path propagates a failing child.

Suggested CI subset: exclude the heaviest selectors (`single_island_pile_simd`, `cloth_swept_ccd_par`, `pbf_morton_mixed_16k`, `pbf_morton_mixed_32k`, `steep_waves_eval`, `eulerian_smoke_32`, `eulerian_two_way_32`, `eulerian_free_surface_32`). The remaining **35 selectors / 122 records** took **19.02 s** in this wake with warmup 10 and 20 frames, excluding compilation; the proposed 60/180-step warmups will increase this and must be timed during the build. Serial cloth CCD, rigid parallel islands, PBF dam break, vehicles and snapshots remain in that subset. Define the subset in a checked-in manifest and treat omitted scenes as explicit exclusions, not as missing-record tolerance.

GitHub CI: add a separate **allocation audit** job to `.github/workflows/ci.yml` that installs the same Nim 2.4.4 and runs the strict CI subset through `nimble bench_allocs`, with no `continue-on-error`. Run the full benchmark audit locally before Slice 83 lands, recording its result. Do not change publisher scripts in this research wake.

### 6.3 Supplemental reallocation audit
Because nimAllocStats misses reallocations, add an opt-in Linux diagnostic build, `nimble bench_reallocs`, based on the instrumentation used here:
- Generate C into a dedicated nimcache, instrument the runtime reallocation entry points, compile and link with the normal safe checks.
- Fail if the expected runtime symbols are absent or instrumentation changes an unexpected number of sites. Run a planted sequence-growth control first and require a positive count.
- Feed realloc counts into the same evaluator. Keep counts separate from nimAllocStats to avoid double counting over-aligned reallocations.
- Require this diagnostic to pass before Slice 83 lands and run it on the full local audit. Until its compiler compatibility is proven across supported Nim versions, do not make ordinary `nimble test` depend on generated-C patching.

### 6.4 Enabling instrumentation in tests
- Create `tests/test_slice83_vehicle_allocs.nim` with a sibling `.nims` containing `switch("opt", "speed")`, `switch("define", "nimAllocStats")`, `switch("threads", "on")` and `switch("mm", "orc")`. Exercise both f32 and f64 in that binary.
- At the top of this test, use a compile-time `{.error.}` if `nimAllocStats` is not defined. This makes a manually compiled uninstrumented test fail instead of skipping.
- To limit compile cost, the default suite gets **one** consolidated ORC allocation-test binary. ARC is enforced by the instrumented ARC benchmark job. The full 90 s convoy remains required before landing for the ARC/ORC matrix in Note 331; use a reduced convoy smoke run in default `nimble test` and record its time. If measured suite time leaves room, add a second ARC test binary through the existing separate-file convention.
- Include cross-engine scenes in the same Slice 83 test: rigid stack sleep/wake, ragdoll joints, soft body, PBF or granular hopper, CCD serial and parallel, and hydroelastic grasp. Extract shared scene builders into a test helper rather than duplicating engine code.
- Restore coverage of the original Slice 50 vehicle allocation check by putting that check in the new instrumented test. Do not mass-edit the other 40 legacy tests in Slice 83. Add a repository check that lists every test containing allocation checks and its instrumentation status; freeze the current legacy list, and fail if a **new or unlisted** test contains an allocation check without enabling instrumentation. Migrate legacy tests later by whole compile groups.
- Leave root `config.nims` unchanged so normal engine builds and timing benchmarks remain uninstrumented.
- Update T69-0 counts, `tests/expected_ok.tsv`, time-budget data and any compile-group manifest. Run the full suite only through `/workspace/nim-physics-publish/publish.sh run-locked -- nimble test` during the build.

### 6.5 Additional gates
- **S83-10 Whole-engine steady state:** f32/f64 cross-engine scenes through real `step()` and `stepParallel()`; fixed declared warmup; assert scene activity (contacts, sleep/wake, CCD impacts, fluid or grain motion); zero allocations/deallocations on every measured step; identical hashes between serial, parallel and serial rerun.
- **S83-11 Lifecycle events:** granular growth and hydroelastic first contact occur only within declared warmup; delayed fracture records event allocations separately and returns to zero afterward.
- **S83-12 Benchmark manifest and exit codes:** subprocess tests invoke the compiled benchmark with unknown scene, bad precision, unknown option, zero frames, duplicate/missing synthetic records, an uninstrumented binary, and a planted nonzero record; check exact exit codes and that all records are still printed.
- **S83-13 Reallocation coverage:** supplemental diagnostic detects planted growth of an existing sequence; cloth CCD, granular pour and CFD-DEM report zero reallocations after the declared warmup.
- **S83-14 Snapshot classification:** `snapshot_wave2` remains at or below its recorded checkpoint-only ratchet in both precisions; every other measured checkpoint benchmark remains zero; post-restore simulation steps, after the declared rewarmup, require zero.

### 6.6 Viability evidence
The Slice 83 build must still run Note 331's 90 s six-car convoy. Add a companion **30 s mixed-physics scene at 120 Hz (3,600 steps)** combining falling rigid bodies, a ragdoll, cloth with swept CCD, granular material, a small fluid body and one fracture. Use real `step()` and `stepParallel()` with 4 workers, for f32 and f64. Arrange the scene so fracture and initial contact occur during the first 5 seconds; report counts for that declared initialization phase, then require zero allocations/deallocations on every step from 5 to 30 seconds. Assert that each subsystem took part, state remains finite, no projectile tunnels, fracture actually occurred, and serial, parallel and serial-rerun hashes match. This companion demonstrates that the broader gate holds in a realistic simulation.

## 7. Next wake (cycle 330)
Freeze the exact sweep and convoy geometry, the benchmark manifest and CI subset, per-scene warmups, and the mixed-physics scene design. Follow-up work outside the tire fix: remove allocations from fracture checkpoint encoding/decoding, and reduce transient allocations during actual fracture.
