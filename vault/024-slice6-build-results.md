# 024 — Build Slice 6 Results: Deterministic Parallelism, Zero-Alloc Refactor & Benchmark Suite

**Cycle:** 23 (Slot 3 — Build Wake, Build #6)
**Date:** 2026-12-17
**Compiler / Runtime:** Nim 2.4.4, GCC 14.2.0 (x86-64, `--passC:"-ffp-contract=off"`), tested under `--mm:arc` and `--mm:orc`, Debug and `-d:release`, and `-d:nimAllocStats`.

---

## 1. Summary of What Was Built

1. **Deterministic Parallelism Layer (`src/nim_physics/parallel/`)**:
   - `pool.nim` — re-exports `cg/universal_fork_join_pool_nim/src/fork_join_pool_lib` (`ForkJoinPool`, `BarrierMode`, `initForkJoinPool`, `shutdown`, `parallelFor`, spin-then-park zero-syscall barrier, `--threads:off` serial fallback).
   - `hypergraph_color.nim` — re-exports `cg/universal_hypergraph_coloring_nim/src/hypergraph_coloring_lib` (`HypergraphOrder`, `HypergraphColorResult`, `buildCsrFromFixedArity`, `colorHypergraph`, `verifyHypergraphColoring`, growable multi-word `uint64` bitsets, `< 0` static-vertex masking).
   - Exported from `src/nim_physics.nim`.

2. **Zero-Allocation Steady-State Refactoring Across Layers 2, 3, and 5**:
   - `src/nim_physics/fields/fields.nim`: replaced closure-capturing `stepParticleVerlet` / `stepParticleYoshida4` overloads for `ConservativeField[T]` and `CompositeConservativeField[T]` with direct zero-closure, zero-allocation implementations.
   - `src/nim_physics/collision/gjk_epa.nim`: added zero-closure `gjkClosestShapes`.
   - `src/nim_physics/collision/broadphase.nim`: added zero-allocation `heapsortBodyPairs` and `queryPairs(tree, outPairs, scratchStack)`.
   - `src/nim_physics/collision/manifold.nim`: refactored `clipFacesToManifold` to use fixed-capacity stack ping-pong buffers (`clipPolygonAgainstPlaneInto`, `reduceManifoldTo4Into`), eliminating all per-contact-pair heap allocations (caught by our `ALLOC-1` gate: dropped from 180–518 allocs/step to **0.00 allocs/step**).
   - `src/nim_physics/dynamics/islands.nim` & `graph_color.nim`: added zero-allocation `buildIslandsInto` and `colorConstraintsInto`.
   - `src/nim_physics/dynamics/solver.nim` & `joints.nim`: extracted exact single-constraint helpers (`warmStartOneContact`, `solveOneContact`, `applyRestitutionOneContact`, `warmStartOneJoint`, `solveOneJoint`) shared by both serial and parallel paths.
   - `src/nim_physics/dynamics/world.nim`: added `WorldScratch[T]`, `ParallelWorldConfig`, incremental persistent `w.bvh` refresh, zero-closure speculative GJK, and deterministic `stepParallel(w, dt, pool, pCfg)` (parallel narrowphase + LPT-sorted multi-island solving).
   - `src/nim_physics/soft/soft_body.nim` & `xpbd.nim`: added `SoftScratch[T]`, lazy hypergraph coloring (`tetColors`, `edgeColors`, `hingeColors`, `ensureColors`), zero-alloc `stepSoftBody`, and deterministic hypergraph-colored `stepSoftBodyParallel`.

3. **Reproducible Benchmark Suite (`benchmarks/` & `nim_physics.nimble`)**:
   - `benchmarks/bench_harness.nim`: re-exports `cg/universal_bench_stats_nim/src/bench_stats_lib` + `universal-fp-state-hash-nim` + CLI flags (`--frames`, `--warmup`, `--threads`, `--prec`, `--scene`, `--csv`, `--validate-hashes`).
   - `benchmarks/bench_suite.nim`: 6 canonical scenes covering rigid stacking, multi-island pyramids & ragdolls, BVH scaling (256–4096), soft SNH cubes (up to 8,640 tets), cloth self-collision, and Yoshida4 fields across `f32` and `f64`.
   - Added `nimble bench` and `nimble bench_allocs` tasks.

4. **Verification Suite (`tests/test_parallel_and_bench.nim`)**:
   - Added `PAR-1..PAR-4`, `ALLOC-1..ALLOC-3`, and `BENCH-1` covering both `float32` and `float64`.

---

## 2. Cartograph Widget Search, Reuse & Extraction Log

- **Searched:** `.cartograph/departments/` (only `woodworking`; no physics/concurrency/benchmarking department) and `.cartograph/library/universal/` (confirmed no existing Nim widgets for benchmark statistics, fork-join thread pools, or arbitrary-arity hypergraph coloring).
- **Reused:** `universal-fp-state-hash-nim` (in `benchmarks/bench_harness.nim` and `worldStateHash`), plus existing math/collision/dynamics/soft widgets across the engine.
- **Extracted, Validated & Checked In (3 new widgets in `Widget_Library/universal/`):**
  1. `universal-bench-stats-nim` (v1.0.0) — `cg/universal_bench_stats_nim/src/bench_stats_lib.nim` (0 validation warnings).
  2. `universal-fork-join-pool-nim` (v1.0.0) — `cg/universal_fork_join_pool_nim/src/fork_join_pool_lib.nim` (verified under both `--threads:on` and `--threads:off`; checked in with `--override-warnings` for documented `createShared` cross-thread `PoolState` and `ptr/cast` in test/example).
  3. `universal-hypergraph-coloring-nim` (v1.0.0) — `cg/universal_hypergraph_coloring_nim/src/hypergraph_coloring_lib.nim` (0 validation warnings).

---

## 3. Verified Test & Numerical Invariant Results

All **7 test suites** pass under `nimble test` (`test_smoke`, `test_math_invariants`, `test_integrators_and_rotation`, `test_collision`, `test_dynamics`, `test_soft_and_fields`, `test_parallel_and_bench`).

### Slice 6 Gates (`-d:release -d:nimAllocStats`, both `--mm:arc` and `--mm:orc`)
| Gate | `float32` | `float64` | Status |
| --- | --- | --- | :---: |
| **PAR-1** (`stepParallel` == serial `step` across T=1,2,4,8) | Pyramids=`0x9C08A300E7E0B92E`, Ragdolls=`0x306474AF3403F521` | Pyramids=`0x0960E3FF0C42E088`, Ragdolls=`0x7AB582FDCAB2D8BE` | **PASS (100% exact)** |
| **PAR-2** (Hypergraph coloring: Kuhn, Freudenthal, hinges, static mask, 96-star) | Exact conflict-free coloring & >64-color bitset | Exact conflict-free coloring & >64-color bitset | **PASS** |
| **PAR-3** (`stepSoftBodyParallel` across T=1,2,4,8) | Tet=`0x3D0F1F7EA37C4B8D`, Cloth=`0x3A08F8A720CE3034` | Tet=`0xC6E76EB9A5C942CD`, Cloth=`0x7486FEA2C4F7B7DE` | **PASS (100% exact)** |
| **PAR-4** (`ForkJoinPool` 100k exact sum, `bmCond` & `bmSpinPark`) | Exact sum, edge counts 0/1/7/100k | Exact sum, edge counts 0/1/7/100k | **PASS** |
| **ALLOC-1** (Rigid steady-state 100 steps, serial & parallel) | `worldSer=0`, `worldPar=0` (ARC & ORC) | `worldSer=0`, `worldPar=0` (ARC & ORC) | **PASS (0 allocs)** |
| **ALLOC-2** (Soft Tet & Cloth steady-state 50 steps) | `softTet=0`, `softCloth=0` (ARC & ORC) | `softTet=0`, `softCloth=0` (ARC & ORC) | **PASS (0 allocs)** |
| **ALLOC-3** (Fields Yoshida4 steady-state 1000 steps) | `fields=0` (ARC & ORC) | `fields=0` (ARC & ORC) | **PASS (0 allocs)** |
| **BENCH-1** (`universal-bench-stats-nim` exactness & `parseAllocStatsText`) | Exact quantiles & parser | Exact quantiles & parser | **PASS** |
| **BENCH-2** (`bench_suite --validate-hashes --csv=...`) | All T=1,2,4,8 hashes identical | All T=1,2,4,8 hashes identical | **PASS** |

---

## 4. Measured Benchmark & Scaling Results (`-d:release --mm:arc`)

### Parallel Scaling Summary (`--frames=40 --warmup=10 --validate-hashes`, plus `nimble bench_allocs`)
| Scene | Prec | T=1 Med (ms) | T=2 Med (ms) | T=4 Med (ms) | T=8 Med (ms) | T=4 Speedup | T=8 Speedup | Allocs/step | Hash (all T) |
| --- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `rigid_pyramids_8x6` | f32 | 1.5043 | 0.8645 | 0.5322 | 0.3495* | **2.83×** | **4.32×*** | **0.00** | Exact |
| `rigid_pyramids_8x6` | f64 | 1.4143 | 0.8340 | 0.5349 | 0.3706 | **2.64×** | **3.82×** | **0.00** | Exact |
| `rigid_ragdolls_8x6` | f32 | 0.1622 | 0.1124 | 0.0819 | 0.0506* | **1.98×** | **2.92×*** | 0.60† | Exact |
| `rigid_ragdolls_8x6` | f64 | 0.1505 | 0.1164 | 0.0788 | 0.0611 | **1.91×** | **2.46×** | 0.60† | Exact |
| `soft_snh_cube_n12_par` (8,640 tets) | f32 | 3.9293 | 3.6501 | 2.1868 | 1.5581 | **1.80×** | **2.52×** | **0.00** | Exact |
| `soft_snh_cube_n12_par` (8,640 tets) | f64 | 3.5803 | 3.5189 | 2.4130 | 1.6767 | **1.48×** | **2.14×** | **0.00** | Exact |

*Notes:*
- **PAR-5 Scaling Gate:** `rigid_pyramids_8x6` achieved **2.83× (f32)** and **2.64× (f64)** at `T=4` (well above the `>= 1.8×` gate).
- `*` T=8 measurements from `nimble bench_allocs` (on a shared host, T=8 can experience occasional OS-scheduler contention when other jobs run concurrently; `T=4` is consistently low-variance).
- `†` `rigid_ragdolls_8x6` showed 0.60 allocs/step during the short 5-frame warmup in `bench_allocs` because the ragdolls first strike the floor during the measurement window (one-time scratch capacity growth); once settled (as in `ALLOC-1`), steady-state allocations are `0.00`.

### Single-Thread Baseline Highlights (`--frames=40 --warmup=10`)
| Scene | f32 Med (ms) | f64 Med (ms) | Allocs/step |
| --- | ---: | ---: | ---: |
| `rigid_pyramid_10` (55 boxes) | 0.5229 | 0.4959 | 0.00 |
| `rigid_pyramid_15` (120 boxes) | 1.2103 | 1.1435 | 0.00 |
| `bvh_scaling_256` / `1024` / `4096` | 0.0573 / 0.4116 / 2.4923 | 0.0447 / 0.4994 / 2.2590 | 0.00 |
| `soft_snh_cube_n3` / `n5` | 0.0629 / 0.2876 | 0.0561 / 0.2550 | 0.00 |
| `cloth_16x16_sh` / `24x24_sh` | 1.2408 / 2.9033 | 1.2129 / 2.8384 | 0.00 |
| `fields_yoshida4_1000` (1000 steps) | 0.0900 | 0.0426 | 0.00 |

---

## 5. Newly Discovered Open Questions

1. **Single-Large-Island Parallelism (Graph-Colored Constraint Batches + Wide-4 SIMD):** Multi-island parallelism scales cleanly (2.6–4.3× on 8 independent pyramids), but a single massive connected pile (`rigid_pyramid_15` or 1,000-body pile) forms one island and runs serially today. Next research focus: parallelizing within a single large island via our existing `graph_color.nim` buckets + Box2D-v3-style wide-4 SIMD (`Vec3W`) solver batches while preserving 100% bitwise determinism.
2. **EPA Zero-Alloc Scratch Buffers:** `clipFacesToManifold` (box-box) is now 0-alloc, while `epaPenetration` in `gjk_epa.nim` still allocates `verts`/`faces`/`horizon` `seq`s on deep general-convex penetrations (capsules/convex hulls). Moving EPA onto fixed-capacity stack arrays will make general convex narrowphase 0-alloc too.
3. **Parallel Broadphase & BVH Refit:** At 4,096+ bodies, broadphase (`2.3–2.5 ms`) becomes a meaningful fraction of the frame; investigating parallel AABB refit + batch pair queries is worthwhile for large-scale scenes.
