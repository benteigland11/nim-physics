# Note 032: Build Slice 8 Results — Parallel Broadphase, LSD Radix Sort, Substep SenseBarrier, Stack EPA, Parallel Cloth CCD & f64 Auto-Dispatch

**Cycle:** 31 (Slot 3 — Build Wake: Build Slice 8)  
**Date:** 2026-12-18  
**Status:** Complete — all 9 `nimble test` suites and `S8-1..S8-8` gates passing across `float32`/`float64`, Debug/Release, ARC/ORC, and `-d:useAvx2`.

---

## 1. What Was Built

1. **Zero-Alloc 8-Pass Byte LSD Radix Sort (`universal-radix-sort64-nim` v1.0.0 + `src/nim_physics/parallel/radix_sort.nim`):**
   - Implemented `radixSortU64` and `radixSortByKey[T]` with 1-pass 8-byte histogram pre-scan and Box2D-v3 constant-byte zero-pass skip.
   - Re-exported via `src/nim_physics/parallel/radix_sort.nim` and wired into `collision/broadphase.nim` (`sortBodyPairsRadix`) and `soft/xpbd.nim` (VF hit sorting & EE pair sorting).
2. **Livelock-Free `ForkJoinPool` + `parallelTeam` + Reusable `SenseBarrier` (`universal-fork-join-pool-nim` v1.2.0):**
   - Added bounded caller-side spin-then-park (`callerParked: Atomic[bool]` with `moSequentiallyConsistent` ordering to prevent StoreLoad lost-wakeup races).
   - Added 1:1 `parallelTeam(pool, fn, ctx)` where caller runs `tid = 0` and each worker runs fixed `workerId = 1..numWorkers` exactly once per epoch.
   - Added centralized sense-reversing `SenseBarrier` (`initSenseBarrier`, `wait`, `reset`, `deinit`) plus pool-owned zero-alloc `pool.teamBarrier(spinIters)` so repeated substep epochs incur **0.00 allocs/step**.
   - **Integration bug caught & fixed during verification:** Reusing a `SenseBarrier` across multiple `parallelTeam` epochs with an odd number of `wait()` calls leaves `s.sense == true` when the next epoch starts with `var sense = false`. Fixed by adding `SenseBarrier.reset()` and calling it before each substep `parallelTeam` (covered by an explicit 200-epoch odd-wait stress test in `S8-3`).
3. **Parallel Broadphase + Read-Only Warm-Start Narrowphase (`universal-dynamic-bvh3d-nim` v1.1.0, `collision/broadphase.nim`, `dynamics/contact_cache.nim`, `dynamics/world.nim`):**
   - Added `nodePoolLen` and read-only `queryLeafRange` to both `universal-dynamic-bvh3d-nim` and `src/nim_physics/collision/broadphase.nim`.
   - Added 4-arg zero-alloc `queryPairs(tree, outPairs, scratchStack, scratchPairs)` using `sortBodyPairsRadix`.
   - Added `lookupPrevIndex` (read-only binary search) and `applyWarmStartFromEntry` to `dynamics/contact_cache.nim` (shared by serial `transferWarmStart` for identical FP instructions).
   - Wired `refreshBroadphaseParallel`, fused read-only warm-start + `buildSolverContact` in `narrowTaskWorker`, and substep-level `SenseBarrier` team dispatch (`substepTeamWorker`) in `dynamics/world.nim`.
4. **Zero-Alloc Stack-Buffered `epaPenetration` (`universal-gjk-epa3d-nim` v1.1.0, `collision/gjk_epa.nim`):**
   - Replaced the 3 heap `seq`s in `epaPenetration` with fixed stack arrays (`MaxEpaVerts = 72`, `MaxEpaFaces = 256`, `MaxEpaHorizon = 128`) using `int16` vertex indices, swap-remove horizon edges, and order-preserving dead-face compaction.
5. **Deterministic Two-Phase Parallel Swept Thin-Shell / Cloth CCD (`soft/soft_body.nim`, `soft/xpbd.nim`):**
   - Refactored both `resolveSweptThinShellCcd` (serial) and `resolveSweptThinShellCcdParallel` (multi-threaded) into the same deterministic two-phase detect-then-project pipeline (VF hits sorted by `(uint64(vi) shl 32) or uint64(ti)`, EE pairs extracted via parallel `edgeBvh.queryLeafRange` + LSD radix sort + parallel `accdEdgeEdge`, followed by canonical serial XPBD projection + Mueller §3.5 friction).
   - Wired `resolveSweptThinShellCcdParallel` into `stepSoftBodyParallel`.
6. **`float64` Wide-4 Auto-Dispatch (`math/simd4.nim`, `dynamics/world.nim`):**
   - Exported `useWide4Kernel(T)` (`(T is float32 and useSse2F32) or (T is float64 and useAvx2F64)`) and gated all `soColoredSimd` call sites in `step()`, `runColorPhaseParallel()`, and `stepParallel()`.

---

## 2. Verification & Measured Results

### 2.1 Test Suites & Build Matrix

- `nimble test` (Debug, all **9** suites): **PASS** (`exitCode = 0`):
  `test_collision`, `test_dynamics`, `test_integrators_and_rotation`, `test_math_invariants`, `test_parallel_and_bench`, `test_simd_and_thin_shell_ccd`, `test_slice8_parallel_and_stack_epa`, `test_smoke`, `test_soft_and_fields`.
- `tests/test_slice8_parallel_and_stack_epa.nim` under `-d:nimAllocStats`:
  - Debug: **PASS**
  - Release ARC (`-d:release --mm:arc -d:nimAllocStats`): **PASS**
  - Release ORC (`-d:release --mm:orc -d:nimAllocStats`): **PASS**
  - Release ARC + AVX2 (`-d:release --mm:arc -d:useAvx2 -d:nimAllocStats`): **PASS**

### 2.2 Gate Summary (`S8-1 .. S8-8`)

| Gate | Measured Result | Status |
|---|---|---|
| **S8-1** | `radixSortU64` & `sortBodyPairsRadix` match `std/algorithm.sort` across `n = 0, 1, 100, 10_000`, strictly stable on 2,000 duplicate-key records, **0 allocs** across 5 repeated 10k sorts | PASS |
| **S8-2** | 1,000-body pile (`10,027` overlap pairs): parallel `queryLeafRange` + LSD radix merge 100% identical to serial `queryPairs` at `T = 1, 2, 4, 8` (`f32` & `f64`) | PASS |
| **S8-3** | 200 back-to-back odd-wait `parallelTeam` + `SenseBarrier` epochs across `T = 1, 2, 4, 8` with 0 deadlocks/livelocks; 5×5×5 stack 30 frames exact hash match across `T = 1, 2, 4, 8` for `soColoredScalar` & `soColoredSimd` | PASS |
| **S8-4** | Read-only `ContactCache` warm-start parity: 100% bitwise-identical `worldStateHash` between serial `step()` and `stepParallel()` over 30 frames (`f32` & `f64`) | PASS |
| **S8-5** | Stack-buffered `epaPenetration`: 4/4 shapes converged (rotated boxes, 20:1 thin slabs, icosahedra, tetrahedra) in `f32` & `f64`, **0 heap allocs** over 20 repeated calls under `-d:nimAllocStats`, 0 overflows | PASS |
| **S8-6** | 2×(8×8) self-colliding cloth CCD (15 frames): 100% bitwise-identical `hashSoftBody` across `T = 1, 2, 4, 8` (`f32 = 0x714D62A69AA9847F`, `f64 = 0x60C0012A29C79FC6`) and Debug/Release/ARC/ORC; 0 tunneling (`minTopY = -0.0056 > minBotY`) | PASS |
| **S8-7** | `useWide4Kernel(float32) == true`, `useWide4Kernel(float64) == false` (default) and `true` (`-d:useAvx2`); 0-bit hash delta between `soColoredScalar` & `soColoredSimd` (`f32 = 0xDE3F32B007CCDC36`, `f64 = 0xECBBF45572DB77AA`) | PASS |
| **S8-8** | All 9 `nimble test` suites pass; `nimble bench_allocs` reports **0.00 allocs/step** across `single_island_pile` (`T = 1, 2, 4, 8`), `bvh_scaling` (256/1024/4096), and `cloth_swept_ccd_16x16` | PASS |

### 2.3 Measured Release Benchmark Highlights (`-d:release --mm:arc`, `--validate-hashes`)

| Benchmark | Precision | T=1 Med (ms) | T=2 Med (ms) | T=4 Med (ms) | T=8 Med (ms) | T=8 Speedup | Allocs/step | Hash Parity |
|---|---|---:|---:|---:|---:|---:|---:|:---:|
| `single_island_pile_scalar` | f32 | 24.533 | — | — | — | 1.00× | 0.00 | `C97A67E1A8C16A14` |
| `single_island_pile_simd` | f32 | 17.596 | 13.453 | 9.094 | **6.999** | **3.51×** (vs scalar) | **0.00** | `C97A67E1A8C16A14` |
| `single_island_pile_scalar` | f64 | 26.731 | — | — | — | 1.00× | 0.00 | `CD7946248402997B` |
| `single_island_pile_simd` | f64 | 26.791 | 17.776 | 12.363 | **8.882** | **3.01×** | **0.00** | `CD7946248402997B` |
| `rigid_pyramids_8x6` | f32 | 1.491 | 0.872 | 0.617 | **0.377** | **3.96×** | 0.00 | `860D461DBE5D8523` |
| `rigid_pyramids_8x6` | f64 | 1.387 | 0.843 | 0.507 | **0.332** | **4.18×** | 0.00 | `7D6C9E94C6F4B3D5` |
| `soft_snh_cube_n12_par` | f32 | 3.937 | 3.496 | 2.333 | **1.663** | **2.37×** | 0.00 | `5AFCF8D0A8D4BF48` |
| `soft_snh_cube_n12_par` | f64 | 3.607 | 3.491 | 2.369 | **1.515** | **2.38×** | 0.00 | `19CFBC4D8C04A5F2` |
| `bvh_scaling_4096` | f32 / f64 | 2.834 / 2.836 | — | — | — | — | **0.00** | exact |
| `cloth_swept_ccd_16x16` | f32 / f64 | 7.703 / 7.763 | — | — | — | — | **0.00** | exact |

---

## 3. Cartograph Registry Activity

- **Departments checked:** `.cartograph/departments/` contains only `woodworking` (no physics department).
- **Library search:** Confirmed no existing radix-sort widget in `.cartograph/library/`; confirmed existing Nim widgets `universal-fork-join-pool-nim`, `universal-dynamic-bvh3d-nim`, and `universal-gjk-epa3d-nim` installed in `cg/`.
- **New widget created, validated, and checked in:**
  - `universal-radix-sort64-nim` **v1.0.0** — `cartograph validate` PASS (0 warnings), `cartograph checkin` PASS.
- **Existing widgets upgraded, validated, and checked in:**
  - `universal-fork-join-pool-nim` **v1.0.0 -> v1.2.0** (`callerParked` spin-then-park, `parallelTeam`, `SenseBarrier` with `reset()`, and pool-owned zero-alloc `teamBarrier()`) — `cartograph validate` PASS, `cartograph checkin` PASS (with documented override for `createShared` concurrency primitives).
  - `universal-dynamic-bvh3d-nim` **v1.0.0 -> v1.1.0** (`nodePoolLen`, read-only `queryLeafRange`) — `cartograph validate` PASS (0 warnings), `cartograph checkin` PASS.
  - `universal-gjk-epa3d-nim` **v1.0.0 -> v1.1.0** (15.6 KB stack-buffered `epaPenetration` with order-preserving dead-face compaction) — `cartograph validate` PASS (0 warnings), `cartograph checkin` PASS.

---

## 4. Newly Discovered Open Questions

1. **`rigid_ragdolls_8x6` residual `0.60 allocs/step`:** In `nimble bench_allocs`, `rigid_ragdolls_8x6` shows `0.60 allocs/step` (likely from dynamic island/joint scratch growth or waking events). Worth auditing and eliminating to achieve 0.00 across every benchmark scene.
2. **Parallel cloth CCD benchmark scene at 32×32 / 48×48:** Add a multi-threaded `cloth_swept_ccd_par` entry to `benchmarks/bench_suite.nim` comparing `T = 1, 2, 4, 8` throughput directly.
3. **Next physics frontier (Slice 9 candidates):** Articulated multibody / Featherstone reduced-coordinate solver, triangle-mesh / heightfield static terrain collisions (BVH midphase), or continuous rotational CCD / speculative joint limits.
