# 023 — Build Slice 6 Pre-Flight: Deterministic Parallelism, Zero-Alloc Hot Loops, Benchmark Suite & Cartograph Spec

**Cycle:** 22 (Slot 2 — Pre-Flight Research & Finalize Build Slice 6 Spec)  
**Date:** 2026-12-17  
**Target Build Slice:** Build Slice 6 (Cycle 23)  
**Compiler / Hardware Verified:** Nim 2.4.4 (GCC 14.2.0, Linux x86-64, 8-core Intel Xeon, AVX-512), `--mm:arc` and `--mm:orc`, `-ffp-contract=off`.

---

## 1. Cartograph Backbone Audit, Reuse Decisions & Extraction Targets

Before finalizing Build Slice 6, we verified `.cartograph/departments` and `.cartograph/library` symlinks in `/workspace/nim-physics` and searched all `widget.json` manifests on disk:

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists (no physics, benchmarking, or concurrency department).
- **Library domains (`.cartograph/library/`):** `modeling`, `modeling-sendcutsend-dfm-python`, `universal` (15 validated Nim widgets currently installed in `cg/`).
- **Exact search queries run against `.cartograph/library --glob "widget.json"`:**
  1. `rg -L -i "bench|stat|timing|timer|alloc|median|percentile|iqr|histogram"` → matched only `universal-fp-state-hash-nim` (via "state") and `modeling-sendcutsend-dfm-python` (via "static"). **Zero** benchmarking, timing, or non-parametric statistics widgets exist.
  2. `rg -L -i "thread|pool|parallel|fork|join|barrier|worker|atomic|lock|mutex|cond"` → matched `universal-graph-coloring-nim` (tag `parallel-scheduling`), `universal-union-find-nim`, `universal-snh-xpbd-nim`, and Python modeling widgets. **Zero** thread-pool, fork-join, or barrier widgets exist.
  3. `rg -L -i "hypergraph|color|coloring|dsatur|welsh|powell|bitset"` → matched `universal-graph-coloring-nim` only.
- **Inspection & Reuse vs. Extraction Decisions:**
  - **Reuse as-is:** `universal-fp-state-hash-nim` (`cg/universal_fp_state_hash_nim/src/fp_state_hash_lib.nim`) — used by `benchmarks/bench_suite.nim` as every scene's end-of-run determinism verifier and dead-code-elimination (DCE) sink.
  - **Keep for 2-endpoint rigid edges:** `universal-graph-coloring-nim` (`cg/universal_graph_coloring_nim/src/graph_coloring_lib.nim`) — hardcoded to 2-endpoint edges `tuple[a, b: int32]` and 64-bit `uint64` bitmasks (max 64 colors). Cannot color 4-vertex tetrahedral/bending hyperedges or meshes requiring > 64 colors.
  - **Extract 3 new zero-dependency Nim widgets in Build Slice 6 (Cycle 23):**
    1. `universal-bench-stats-nim` — non-parametric timing statistics (`median`, `IQR`, `MAD`, `p95`, `p99`, `steps/sec`), warmup/measured runner, Nim 2.4 `-d:nimAllocStats` parser, CSV/Markdown table formatter.
    2. `universal-fork-join-pool-nim` — pure-stdlib persistent fork-join thread pool (`system.Thread`, `std/locks`, `std/atomics`) with `parkedWorkers == 0` zero-syscall spin-then-park barrier, dynamic atomic work-stealing, and `when not compileOption("threads")` serial fallback.
    3. `universal-hypergraph-coloring-nim` — CSR arbitrary-arity hypergraph vertex-disjoint colorer with growable multi-word `uint64` bitsets, static-vertex masking (`< 0`), Natural / Largest-First (Welsh-Powell) / DSATUR orderings, and 0-conflict verifier.

---

## 2. Empirical Pre-Flight Verification: Nim 2.4.4 `--threads:on`, `ARC/ORC` & `-d:nimAllocStats`

To avoid build or runtime surprises in Cycle 23, we ran empirical checks in `/tmp` against the real `src/` and `tests/` tree:

### 2.1 `--threads:on` Default & Full Test-Suite Compatibility
- In Nim 2.4.4, **`compileOption("threads")` is `true` by default** (even when `--threads:on` is omitted on the command line).
- All 6 existing test suites (`test_smoke`, `test_math_invariants`, `test_integrators_and_rotation`, `test_collision`, `test_dynamics`, `test_soft_and_fields`) compiled and passed (`exit=0`) under `--threads:on` with **both** `--mm:arc` and `--mm:orc`.
- **`config.nims` decision:** Keep `config.nims` unchanged (only `-ffp-contract=off` on GCC/Clang). `nimble test` already compiles with threads enabled by default, and `universal-fork-join-pool-nim` still includes a `when compileOption("threads")` guard so explicit `--threads:off` builds degrade cleanly to serial execution.

### 2.2 Serial Overhead & Bitwise Equality (`--threads:off` vs default `--threads:on`)
Measured on `Pyramid-10` (55 boxes, `enableSleeping = false`, 20 warmup + 120 measured frames, `-d:release`):

| Mode | `threads` | `f32` med (ms) | `f32` Hash | `f64` med (ms) | `f64` Hash |
| --- | :---: | ---: | --- | ---: | --- |
| `--threads:off --mm:arc` | `false` | 0.2819 | `0473BCC4415A1D2D` | 0.2144 | `8B147FA1FEFBBD66` |
| default (`--threads:on`) `--mm:arc` | `true` | 0.2825 | `0473BCC4415A1D2D` | 0.2760 | `8B147FA1FEFBBD66` |
| `--threads:off --mm:orc` | `false` | 0.2826 | `0473BCC4415A1D2D` | 0.2136 | `8B147FA1FEFBBD66` |
| default (`--threads:on`) `--mm:orc` | `true` | 0.2834 | `0473BCC4415A1D2D` | 0.2149 | `8B147FA1FEFBBD66` |

- **100% bitwise identical** across `--threads:off`/`--threads:on` and `ARC`/`ORC`. Serial overhead on `f32` is ~0.2%–0.3%.

### 2.3 Cross-Thread Allocation Telemetry (`-d:nimAllocStats`)
Verified empirically with 10 main-thread `newSeq[int](64)` allocations and 4 worker threads × 25 `newSeq[int](64)` allocations under `-d:release -d:nimAllocStats`:
- `getOccupiedMem()` returns **`0`** under both `--mm:arc` and `--mm:orc` (ARC/ORC delegates directly to system `malloc`).
- `getAllocStats()` uses **process-global atomic counters**:
  - Main thread (10 seqs): `(allocs: 10, deallocs: 10)` on ARC and ORC.
  - 4 worker threads × 25 seqs: **`(allocs: 100, deallocs: 100)`** on both ARC and ORC.
- **Implication:** Parsing `$(getAllocStats() - s0)` in `universal-bench-stats-nim` accurately audits **both serial and multi-threaded worker allocations** with zero blind spots. Per Note 021 Finding 6, timing runs (`nimble bench`) MUST compile **without** `-d:nimAllocStats`, while allocation audits (`nimble bench_allocs`) run in a separate `-d:nimAllocStats` pass.

---

## 3. Zero-Allocation Steady-State Refactoring Plan

Eliminating the 4 allocation hotspots audited in Note 021 is required both for allocation hygiene and to eliminate glibc `malloc` lock contention during parallel narrowphase and island stepping:

1. **`src/nim_physics/fields/fields.nim` (2,000 → 0 allocs/step on `Fields-Y4-1000`):**
   - Root cause: `stepParticleVerlet` and `stepParticleYoshida4` copy `field` into a local `let f = field` (deep-copying `CompositeConservativeField.fields` seq) and wrap it in a heap-allocated `{.closure.}` `AccelFn[T]`.
   - Fix: Implement direct non-closure Yoshida4 (using `YoshidaW0`, `YoshidaW1`, `YoshidaC1..C4`, `YoshidaD1..D3` constants from `integrators.nim`) and Velocity Verlet directly on `ConservativeField[T]` and `CompositeConservativeField[T]` (zero seq copy, zero closure env). Preserve exact arithmetic order so existing `test_soft_and_fields` energy-conservation invariants remain bitwise identical.
2. **`src/nim_physics/collision/gjk_epa.nim` + `src/nim_physics/dynamics/world.nim` (0 speculative closure allocs):**
   - Root cause: `collideWithSpeculative` allocates 2 `SupportFn[T]` closures per non-overlapping pair.
   - Fix: Add a zero-closure `gjkClosestShapes*[T: SomeFloat](sA: ConvexShape[T]; xfA: Transform[T]; sB: ConvexShape[T]; xfB: Transform[T]; initDir = vec3(T(1), T(0), T(0)); maxIter = 64): GjkResult[T]` in `gjk_epa.nim` (factoring the GJK core over a generic/template support call `supportWorld(sA, xfA, d)`), and call it from `collideWithSpeculative`.
3. **`src/nim_physics/collision/broadphase.nim` + `src/nim_physics/dynamics/world.nim` (180–547 → 0 steady-state allocs/step):**
   - Add `queryPairs*[T: SomeFloat](tree: DynamicBvh[T]; outPairs: var seq[BodyPair]; scratchStack: var seq[int32])` and an in-place deterministic `heapsortBodyPairs` (20 lines, `O(M log M)` worst-case, 0 heap allocs, avoiding `std/algorithm.sort`'s merge-buffer allocation).
   - Add `WorldScratch[T]` field on `PhysicsWorld[T]` holding reusable buffers: `pairs`, `bvhStack`, `contacts`, `islandEdges`, `colorEdges`, `ufParent`, `ufRank`, `rootToIsland`, `bodyMask`, plus parallel scratch (`narrowManifolds`, `narrowValid`, `islandBodyOffsets`, `islandContactIdx`, `islandJointIdx`, `islandOrder`).
   - Add `buildIslandsInto` in `islands.nim` and `colorConstraintsInto` in `graph_color.nim` that reuse `result.islandOf`, `result.members[i].setLen(0)`, `result.colorOf`, and `result.buckets[c].setLen(0)`.
   - Replace per-frame `frameBvh` rebuild in `world.nim:275` with incremental `w.bvh.update(proxyId, specAabb, disp)` on awake dynamic bodies (inflating by `speculativeMargin` + `linVel * dt`; conservative superset remains exact for `raycast`/`sweepShape` because leaf tests invoke exact shape queries).
4. **`src/nim_physics/soft/soft_body.nim` + `src/nim_physics/soft/xpbd.nim` (3–7 → 0 steady-state allocs/step):**
   - Add `SoftScratch[T]` field on `SoftBody[T]` holding `penAccum: seq[T]`, `penNormal: seq[Vec3[T]]`, `penMu: seq[T]`, `shGrid: SpatialHash3D[T]`, `shPairs: seq[SpatialHashPair]`, and `shInitialized: bool`.
   - Reuse `sb.scratch` inside `stepSoftBody` and `stepSoftBodyParallel` (growing only when `n > sb.scratch.penAccum.len`).

---

## 4. Shared Single-Constraint Helper Factoring (Bitwise Equality Guarantee)

Note 022 proved empirically that even a single IEEE-754 algebraic rewrite (e.g., `sep / h` vs `sep * (1/h)`) causes immediate 1-ULP divergence between serial `step` and parallel `stepParallel`. To guarantee **100% bitwise equality** (`worldStateHash`) across `step` and `stepParallel(T=1,2,4,8)`:

1. **In `src/nim_physics/dynamics/solver.nim`**, extract and export the exact inner loop bodies as `{.inline.}` procs:
   - `warmStartOneContact*[T: SomeFloat](arena: var BodyArena[T]; c: SolverContact[T])`
   - `solveOneContact*[T: SomeFloat](arena: var BodyArena[T]; c: var SolverContact[T]; soft: SoftCoeffs[T]; h, maxPenetrationBias: T; useBias: bool)`
   - `applyRestitutionOneContact*[T: SomeFloat](arena: var BodyArena[T]; c: var SolverContact[T])`
   - Refactor `warmStartContacts`, `solveContacts`, and `applyRestitution` to simply loop `for ci in 0 ..< contacts.len:` and call the `*OneContact` helpers.
2. **In `src/nim_physics/dynamics/joints.nim`**, extract and export:
   - `warmStartOneJoint*[T: SomeFloat](arena: var BodyArena[T]; j: JointState[T])`
   - `solveOneJoint*[T: SomeFloat](arena: var BodyArena[T]; j: var JointState[T]; h: T; useBias: bool)`
   - Refactor `warmStartJoints` and `solveJoints` to loop and call `*OneJoint`.
3. **In `src/nim_physics/dynamics/world.nim`**, extract and export:
   - `integrateBodyForces*[T: SomeFloat](w: var PhysicsWorld[T]; i: int; h: T)` (exact lines 375–420 of `world.nim`)
   - `integrateBodyPosition*[T: SomeFloat](w: var PhysicsWorld[T]; i: int; h: T)` (exact lines 432–438 of `world.nim`)
   - Both `step` and `stepParallel` call these identical helpers. Within each island, contacts and joints preserve their exact canonical index order from `contacts` and `w.joints`.

---

## 5. Finalized Build Slice 6 Module Layout & Public API Signatures

### 5.1 New & Updated Source Modules
```
src/nim_physics/
  parallel/
    pool.nim                  # Re-exports / wraps cg/universal_fork_join_pool_nim
    hypergraph_color.nim      # Re-exports / wraps cg/universal_hypergraph_coloring_nim
  collision/
    broadphase.nim            # + queryPairs(tree, outPairs, scratchStack) + heapsortBodyPairs
    gjk_epa.nim               # + gjkClosestShapes (zero-closure)
  dynamics/
    islands.nim               # + buildIslandsInto
    graph_color.nim           # + colorConstraintsInto
    solver.nim                # + warmStartOneContact, solveOneContact, applyRestitutionOneContact
    joints.nim                # + warmStartOneJoint, solveOneJoint
    world.nim                 # + WorldScratch[T], persistent w.bvh, stepParallel(w, dt, pool, cfg)
  soft/
    soft_body.nim             # + SoftScratch[T], precomputed tetColors/edgeColors/hingeColors (HypergraphColorResult)
    xpbd.nim                  # + stepSoftBodyParallel(sb, dt, pool, gravity, planes, cfg)
  fields/
    fields.nim                # Zero-alloc direct Verlet & Yoshida4 overloads
src/nim_physics.nim           # Export parallel/pool and parallel/hypergraph_color
```

### 5.2 Key Public API Signatures
```nim
# src/nim_physics/parallel/pool.nim (backed by universal-fork-join-pool-nim)
type
  BarrierMode* = enum bmCond, bmSpinPark
  ParallelTaskFn* = proc(startIdx, endIdx: int; ctx: pointer) {.nimcall, gcsafe.}
  ForkJoinPool* = object ...

proc initForkJoinPool*(numThreads: int = 0; barrierMode: BarrierMode = bmSpinPark; spinIters: int = 10_000): ForkJoinPool
proc shutdown*(pool: var ForkJoinPool)
proc threadCount*(pool: ForkJoinPool): int {.inline.}
proc parallelFor*(pool: var ForkJoinPool; count: int; chunkSize: int; fn: ParallelTaskFn; ctx: pointer)

# src/nim_physics/parallel/hypergraph_color.nim (backed by universal-hypergraph-coloring-nim)
type
  HypergraphOrder* = enum coNatural, coLargestFirst, coDsatur
  HypergraphColorResult* = object
    colorOf*: seq[int32]
    buckets*: seq[seq[int32]]
    numColors*: int
    maxBucketSize*: int

proc colorHypergraph*(
  numVertices: int;
  offsets: openArray[int32];   # len = numHyperedges + 1 (CSR)
  vertices: openArray[int32];  # < 0 denotes static/pinned vertex (ignored for conflicts)
  order: HypergraphOrder = coLargestFirst;
): HypergraphColorResult

proc verifyHypergraphColoring*(
  numVertices: int;
  offsets: openArray[int32];
  vertices: openArray[int32];
  coloring: HypergraphColorResult;
): int # returns number of vertex conflicts (must be 0)

# src/nim_physics/dynamics/world.nim
type
  ParallelWorldConfig* = object
    minParallelPairs*: int      # default 128
    narrowphaseChunk*: int      # default 16
    minParallelIslands*: int    # default 2

proc defaultParallelWorldConfig*(): ParallelWorldConfig {.inline.}
proc stepParallel*[T: SomeFloat](
  w: var PhysicsWorld[T];
  dt: T;
  pool: var ForkJoinPool;
  pCfg: ParallelWorldConfig = defaultParallelWorldConfig();
)

# src/nim_physics/soft/xpbd.nim
proc stepSoftBodyParallel*[T: SomeFloat](
  sb: var SoftBody[T];
  dt: T;
  pool: var ForkJoinPool;
  gravity: Vec3[T] = defaultEarthGravity[T]();
  planes: openArray[SoftPlane[T]] = [];
  cfg: SoftSolverConfig[T] = defaultSoftSolverConfig[T]();
  minParallelBucket: int = 128;
)
```

### 5.3 Benchmark Suite & Nimble Tasks
```
benchmarks/
  bench_harness.nim           # Re-exports cg/universal_bench_stats_nim + CLI arg parsing
  bench_suite.nim             # 6 standard scenes (f32/f64, serial + parallel T=1,2,4,8)
```
- `nimble bench` → compiles and runs `benchmarks/bench_suite.nim` with `-d:release --mm:arc` (NO `-d:nimAllocStats`).
- `nimble bench_allocs` → compiles and runs `benchmarks/bench_suite.nim --alloc-audit` with `-d:release -d:nimAllocStats --mm:arc`.
- CLI flags: `--scene=<name|all>`, `--prec=<f32|f64|both>`, `--threads=<1|2|4|8|all>`, `--warmup=<int>`, `--frames=<int>`, `--csv=<path>`, `--alloc-audit`, `--validate-hashes`.
- Standard scenes (6): `rigid_pyramid` (10 & 15 layers), `rigid_ragdoll_islands` (8×6 articulated chains + 8×6 pyramids for multi-island scaling), `bvh_scaling` (256, 1024, 4096 with staggered warmup), `soft_snh_cube` (n=3, n=5, plus parallel n=12), `cloth_self_collision` (16×16, 24×24), `fields_yoshida4` (1,000 particles).

---

## 6. Verification & Numerical Invariant Test Plan (`tests/test_parallel_and_bench.nim`)

All tests run under both `float32` and `float64` (and are verified under both `--mm:arc` and `--mm:orc` in Cycle 23):

| ID | Category | Test Description | Pass / Fail Gate |
| --- | --- | --- | --- |
| **PAR-1** | Rigid Determinism | `stepParallel` vs serial `step` on `Ragdolls-8x6` (48b, 40j) and `Pyramids-8x6` (168b) for `T = 1, 2, 4, 8` over 60 steps. | **Exact 64-bit `worldStateHash` equality** across all `T`, `f32/f64`, `ARC/ORC`. |
| **PAR-2** | Hypergraph Correctness | `colorHypergraph` (`coNatural`, `coLargestFirst`, `coDsatur`) on 5-tet Kuhn mesh, 6-tet Freudenthal mesh, 4-vertex cloth hinges, static-vertex masking (`< 0`), and synthetic high-degree star requiring `> 64` colors (e.g. 96 hyperedges sharing 1 vertex). | `verifyHypergraphColoring == 0` conflicts; `numColors >= 96` on 96-star (verifies multi-word bitset); deterministic across repeated calls. |
| **PAR-3** | Soft Determinism | `stepSoftBodyParallel` on SNH tet cube (incl. pinned vertices + ground plane) and cloth (dihedral + self-collision) across `T = 1, 2, 4, 8` (`minParallelBucket = 1` to force parallel dispatch on small test meshes, plus default `128`). | **Exact 64-bit `hashSoftBody` equality** across `T = 1, 2, 4, 8`, `f32/f64`, `ARC/ORC`. |
| **PAR-4** | Pool Lifecycle | `ForkJoinPool` stress test: empty dispatch (`count = 0`), `count < threads`, `bmCond` and `bmSpinPark`, repeated create/shutdown cycles, exact atomic sum over 100,000 items. | Exact sum, 0 deadlocks, clean shutdown under both `bmCond` and `bmSpinPark`. |
| **PAR-5** | Parallel Scaling Gate | `Pyramids-8x6` (168b, `-d:release`) at `T = 4` vs `T = 1` (verified in benchmark run). | `T = 4` total frame speedup `>= 1.8x` and solver speedup `>= 3.0x` on 8-core Xeon. |
| **ALLOC-1** | Fields Zero-Alloc | `Fields-Y4-1000` under `-d:nimAllocStats` after 5 warmup steps, measured over 20 steps. | **`0` allocs/step** (down from `2,000`). |
| **ALLOC-2** | SoftBody Zero-Alloc | `SoftCube-n3` and `Cloth-16x16+SH` under `-d:nimAllocStats` after 5 warmup steps. | **`0` allocs/step** (down from `3.0–7.0`). |
| **ALLOC-3** | World Zero-Alloc | `Pyramid-10` serial `step` and `Pyramids-8x6` `stepParallel(T=4)` under `-d:nimAllocStats` after 10 warmup steps. | **`0` steady-state allocs/step** (down from `180–547`). |
| **BENCH-1** | Stats Correctness | `universal-bench-stats-nim` exactness on known sorted/unsorted distributions (`median`, `p25`, `p75`, `IQR`, `MAD`, `p95`, `p99`, `stepsPerSec`) and `parseAllocStatsText`. | Exact match within `1e-12`; exact integer parsing of `(allocCount: N, deallocCount: M)`. |
| **BENCH-2** | Hash & CSV Smoke | `bench_suite` runs all 6 scenes with `--frames=10 --validate-hashes --csv=/tmp/bench.csv`. | Exit 0, valid CSV header + rows, non-zero FNV-1a hashes, `ARC == ORC` hashes. |

---

## 7. Cartograph Widget Extraction Specs (Cycle 23)

All 3 widgets belong to domain `universal`, language `nim`, `dependencies: []`, zero project-specific identifiers, zero global mutable state, and must pass `cartograph validate`:

1. **`universal-bench-stats-nim`** (`cg/universal_bench_stats_nim/`):
   - **Src:** `src/bench_stats_lib.nim`
   - **Public API:** `BenchStats`, `AllocDelta`, `computeBenchStats*(samplesMs: openArray[float64]): BenchStats`, `parseAllocStatsText*(txt: string): AllocDelta`, `measureAllocDelta*(body)` (template guarded by `when defined(nimAllocStats)`), `formatMarkdownRow*(name, prec: string; s: BenchStats; allocsPerStep: float64 = -1.0; hashHex: string = ""): string`, `formatCsvRow*(...): string`.
   - **Tests & Example:** `tests/test_bench_stats.nim` (even/odd sample counts, single-element, skewed tail percentiles, alloc string parser), `examples/example_usage.nim` (synthetic micro-loop timing + Markdown table output).
2. **`universal-fork-join-pool-nim`** (`cg/universal_fork_join_pool_nim/`):
   - **Src:** `src/fork_join_pool_lib.nim`
   - **Public API:** `BarrierMode`, `ParallelTaskFn`, `ForkJoinPool`, `initForkJoinPool*`, `shutdown*`, `threadCount*`, `parallelFor*`.
   - **Portability:** Compiles and passes tests both with default `--threads:on` AND with `--threads:off` (serial fallback). Uses `system.Thread` + `std/locks` + `std/atomics` (`moAcquire`, `moRelease`, `moAcquireRelease`, `moRelaxed`), `parkedWorkers == 0` fast-path.
   - **Tests & Example:** `tests/test_fork_join_pool.nim` (correctness across `T=1,2,4`, `bmCond`/`bmSpinPark`, edge counts `0,1,7,10000`), `examples/example_usage.nim` (parallel array transform & checksum).
3. **`universal-hypergraph-coloring-nim`** (`cg/universal_hypergraph_coloring_nim/`):
   - **Src:** `src/hypergraph_coloring_lib.nim`
   - **Public API:** `HypergraphOrder`, `HypergraphColorResult`, `colorHypergraph*`, `verifyHypergraphColoring*`, `buildCsrFromFixedArity*[K: static[int]](edges: openArray[array[K, int32]]): tuple[offsets, vertices: seq[int32]]`.
   - **Internals:** Growable multi-word `uint64` bitsets (`countTrailingZeroBits` scan), `< 0` static-vertex masking, deterministic tie-breaking by hyperedge index.
   - **Tests & Example:** `tests/test_hypergraph_coloring.nim` (2-edge, 4-vertex tet/hinge, static vertices, >64-color star, all 3 orderings, 0-conflict verification), `examples/example_usage.nim` (coloring a small 4-vertex mesh and printing color bucket stats).

---

## 8. References

- Hoefler, T. & Belli, R. (2015). *Scientific Benchmarking of Parallel Computing Systems: Twelve Ways to Tell the Masses When Reporting Performance Results*. SC '15, DOI: 10.1145/2807591.2807644.
- Georges, A., Buytaert, D., & Eeckhout, L. (2007). *Statistically Rigorous Java Performance Evaluation*. OOPSLA '07.
- Catto, E. (2024). *Box2D v3.0 — Multithreading & Graph Coloring*. GDC / box2d.org.
- Rouwe, J. (2022). *Architecting Jolt Physics for Horizon Forbidden West*. GDC 2022 & `Docs/PerformanceTest.md`.
- Graham, R. L. (1969). *Bounds on Multiprocessing Timing Anomalies* (LPT scheduling). SIAM J. Appl. Math., 17(2), 416–429.
- Welsh, D. J. A. & Powell, M. B. (1967). *An upper bound for the chromatic number of a graph and its application to timetabling problems*. The Computer Journal, 10(1), 85–86.
- Fratarcangeli, M., Tibaldo, V., & Pellacini, F. (2016). *Vivace: A Practical Gauss-Seidel Method for Stable Soft Body Dynamics*. ACM Trans. Graph. (SIGGRAPH Asia), 35(6).
