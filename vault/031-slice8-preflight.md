# Note 031: Build Slice 8 Pre-Flight — Parallel Broadphase, LSD Radix Sort, Substep SenseBarrier, Stack EPA, Parallel Cloth CCD & f64 Auto-Dispatch

**Cycle:** 30 (Slot 2 — Pre-Flight Specification for Build Slice 8 / Cycle 31)  
**Date:** 2026-12-18  
**Status:** Frozen implementation spec ready for Cycle 31 (Slot 3)

---

## 1. Scope & Architecture Overview

Build Slice 8 closes the remaining Amdahl's Law bottlenecks and allocation hotspots identified after Build Slice 7 (Notes 028–030) while preserving **100% bitwise-identical FNV-1a state hashes** across `T = 1, 2, 4, 8`, `float32`/`float64`, Debug/Release, ARC/ORC, and `-d:useAvx2`:

1. **Zero-Alloc 8-Pass Byte LSD Radix Sort (`universal-radix-sort64-nim` + `src/nim_physics/parallel/radix_sort.nim`):**
   Replaces `O(n log n)` heapsort on broadphase `BodyPair`s and cloth CCD hit streams with Box2D-v3-style constant-byte zero-pass-skip LSD radix sort (`6.0x` faster on 9.5k pairs, `0` steady-state allocs).
2. **Parallel Broadphase + Read-Only Warm-Start Narrowphase (`universal-dynamic-bvh3d-nim` v1.1.0, `collision/broadphase.nim`, `dynamics/contact_cache.nim`, `dynamics/world.nim`):**
   Read-only chunked `DynamicBvh` leaf pair extraction (`queryLeafRange` + `parallelTeam`) + deterministic LSD radix merge + read-only binary-search `ContactCache` lookup fused into `narrowTaskWorker`.
3. **Livelock-Free `ForkJoinPool` + Persistent Substep `SenseBarrier` (`universal-fork-join-pool-nim` v1.1.0, `dynamics/world.nim`):**
   Adds bounded caller-side spin-then-park (`callerParked: Atomic[bool]`), dedicated `parallelTeam` 1:1 thread-slot dispatch, and reusable `SenseBarrier` so intra-island colored solving uses **1 dispatch per substep** instead of ~175 (`4.00x` faster at T=8 on 9.5k contacts; eliminates 192 ms oversubscription livelock).
4. **Zero-Alloc Stack-Buffered `epaPenetration` (`universal-gjk-epa3d-nim` v1.1.0, `collision/gjk_epa.nim`):**
   Replaces the 3 heap `seq`s in EPA with fixed stack arrays (`72` verts, `256` faces with order-preserving dead-face compaction, `128` horizon edges = **15.6 KB** stack frame; `1.23x–1.25x` faster, `0` heap allocs).
5. **Parallel Swept Thin-Shell / Cloth CCD (`soft/soft_body.nim`, `soft/xpbd.nim`):**
   Parallelizes `triBvh` VF queries + `accdVertexFace`, `edgeBvh` leaf-range pair queries + LSD radix sort, and `accdEdgeEdge` (`97.6%` of 48x48 cloth CCD time) using a deterministic two-phase detect-then-project pipeline.
6. **`float64` Wide-4 Auto-Dispatch (`math/simd4.nim`, `dynamics/world.nim`):**
   Exports `useWide4Kernel(T)` and automatically skips Wide-4 AoSoA pack/unpack for `float64` when `-d:useAvx2` is off (`0`-bit hash delta, avoids `1.20x` scalar-fallback packing overhead).

---

## 2. Pre-Flight Codebase Audit — 5 Integration Traps Caught

Auditing the live files before Cycle 31 surfaced five concrete traps that would otherwise cause deadlocks, hash divergence, or missed upgrades:

1. **Trap #1 — `SenseBarrier` inside dynamic `parallelFor` can deadlock -> requires `parallelTeam`:**
   `ForkJoinPool.parallelFor` uses dynamic atomic work-claiming (`nextIdx.fetchAdd(chunk)`). If a substep barrier runs inside `parallelFor(nThreads, 1, ...)`, a fast thread can finish chunk 0 and claim chunk 1 before a slow worker wakes up, leaving `SenseBarrier` waiting forever for a thread that never enters. **Fix:** Add `parallelTeam(pool, fn, ctx)` to `universal-fork-join-pool-nim` where caller (`tid = 0`) and each worker (`tid = 1..numWorkers`, fixed `workerId`) invoke `fn(tid, totalThreads, ctx)` **exactly once per epoch**.
2. **Trap #2 — Dual BVH and GJK/EPA implementations (`src/` vs `cg/`):**
   `src/nim_physics/collision/broadphase.nim` (`DynamicBvh[T]`, `BodyPair`) and `src/nim_physics/collision/gjk_epa.nim` (`epaPenetration`) are standalone modules alongside Cartograph widgets `cg/universal_dynamic_bvh3d_nim` and `cg/universal_gjk_epa3d_nim`, whereas `src/nim_physics/parallel/pool.nim` directly re-exports `cg/universal_fork_join_pool_nim`. **Fix:** Upgrade all three Cartograph widgets to `v1.1.0` (validate + checkin), import `cg/universal_radix_sort64_nim` into `broadphase.nim`, and apply the stack-EPA + `queryLeafRange` upgrades to both the widgets and `src/nim_physics/collision/{broadphase,gjk_epa}.nim`.
3. **Trap #3 — `soColoredSimd` `float64` dispatch lives in multiple call sites in `world.nim`:**
   `w.cfg.solveOrder == soColoredSimd` is checked in `step()`, `stepParallel()`, and `runColorPhaseParallel()`. Gating only `stepParallel()` would still pay AoSoA packing overhead in serial `step()` on non-AVX2 `float64`. **Fix:** Compute `let useWide4 = (w.cfg.solveOrder == soColoredSimd) and useWide4Kernel(T)` at every call site in `world.nim`.
4. **Trap #4 — Overflow color `ov` and `joints` are NOT conflict-free inside `SenseBarrier`:**
   Inside the substep `parallelTeam` worker, body force integration (`0 ..< nBodies`), conflict-free contact colors (`0 ..< ov`), and body position integration (`0 ..< nBodies`) partition statically across `tid = 0 ..< nThreads`. Overflow color `ov` (`lastColors.buckets[ov]`) and `warmStartJoints`/`solveJoints` MUST run strictly on `if tid == 0:`, bracketed by `barrier.wait()` before and after.
5. **Trap #5 — Cloth CCD serial vs. parallel bitwise identity requires two-phase detect-then-project:**
   `resolveSweptThinShellCcd` in `soft/xpbd.nim` currently mutates `sb.localPos` inline during VF/EE detection. If parallel CCD separates detection from projection while serial CCD mutates inline, `T = 1` and `T = 4` hashes diverge whenever a vertex hits >=2 triangles in one pass. **Fix:** Use the same deterministic two-phase detect-then-project structure in both `resolveSweptThinShellCcd` (serial) and `resolveSweptThinShellCcdParallel` (multi-threaded), sorting VF hits by `(uint64(vi) shl 32) or uint64(ti)` and EE hits in canonical `BodyPair` order before serial XPBD projection.

---

## 3. Finalized Module API Specifications

### 3.1 New Cartograph Widget: `universal-radix-sort64-nim` (re-exported via `src/nim_physics/parallel/radix_sort.nim`)

```nim
## Pure-Nim, zero-allocation deterministic 8-pass byte LSD radix sort
## with Box2D-v3 constant-byte zero-pass skip.
proc radixSortU64*(keys: var seq[uint64]; scratch: var seq[uint64]) {.gcsafe.}

proc radixSortByKey*[T](
  items: var seq[T];
  scratch: var seq[T];
  keyFn: proc(item: T): uint64 {.nimcall, gcsafe.};
) {.gcsafe.}
```
- If `items.len <= 1`: return immediately.
- Pre-scan all 8 bytes in 1 pass (`counts: array[8, array[256, int]]`); skip any byte `b` where `counts[b][firstByte] == n` (typically skips 4–5 of 8 passes for 32-bit body indices packed into `uint64`).
- Ensure `scratch.len >= items.len` once (0 allocs on steady-state calls). Ping-pong between `items` and `scratch`; copy back if an odd number of passes executed.
- Strictly stable, `gcsafe`, no `echo`/`quit`/FFI/globals (passes `cartograph validate`).

### 3.2 Cartograph Upgrade: `universal-fork-join-pool-nim` v1.1.0 (auto-re-exported by `src/nim_physics/parallel/pool.nim`)

```nim
type
  ParallelTeamFn* = proc(tid, numThreads: int; ctx: pointer) {.nimcall, gcsafe.}

  SenseBarrier* = object
    ## Centralized sense-reversing barrier (Mellor-Crummey & Scott 1991)
    ## with bounded spin-then-park on a condvar.

proc initSenseBarrier*(numThreads: int; spinIters: int = 2_000): SenseBarrier
proc deinit*(b: var SenseBarrier)
proc wait*(b: var SenseBarrier; localSense: var bool) {.inline, gcsafe.}

proc parallelTeam*(
  pool: var ForkJoinPool;
  fn: ParallelTeamFn;
  ctx: pointer;
)
```
- **Caller-side spin-then-park fix in `PoolState`:** Add `callerParked: Atomic[bool]`, `isTeamEpoch: bool`, `teamFn: ParallelTeamFn`, `teamCtx: pointer`, and per-worker `WorkerArg = object state: ptr PoolState; workerId: int`.
- When `barrierMode == bmSpinPark`, caller spins up to `spinIters` checking `doneWorkers.load(moAcquire) < numWorkers`, then acquires `s.lock`, sets `callerParked = true`, re-checks `doneWorkers`, and waits on `doneCond`. Last worker signals `doneCond` if `bmCond` or `callerParked` (zero syscalls on uncontended fast path).
- Under `--threads:off`, `SenseBarrier.wait` is a no-op and `parallelTeam` calls `fn(0, 1, ctx)` inline.

### 3.3 Cartograph Upgrade: `universal-dynamic-bvh3d-nim` v1.1.0 & `src/nim_physics/collision/broadphase.nim`

```nim
func nodePoolLen*[T: SomeFloat](tree: DynamicBvh[T]): int32 {.inline.} =
  int32(tree.nodes.len)

proc queryLeafRange*[T: SomeFloat](
  tree: DynamicBvh[T];
  startNode, endNode: int32;
  outPairs: var seq[BodyPair];
  scratchStack: var seq[int32];
) {.gcsafe.}

proc sortBodyPairsRadix*(pairs: var seq[BodyPair]; scratch: var seq[BodyPair]) {.gcsafe.}
```
- `broadphase.nim` imports `cg/universal_radix_sort64_nim` and replaces `heapsortBodyPairs` with `sortBodyPairsRadix` (key `(uint64(uint32(p.a)) shl 32) or uint64(uint32(p.b))`). Keeping `broadphase.nim` free of `pool` keeps Layer 2 decoupled from Layer 6 parallelism.

### 3.4 Cartograph Upgrade: `universal-gjk-epa3d-nim` v1.1.0 & `src/nim_physics/collision/gjk_epa.nim`

```nim
const
  MaxEpaVerts* = 72     # 4 initial + up to 64 iterations = 68 <= 72
  MaxEpaFaces* = 256    # order-preserving compaction when fLen + hLen > 256
  MaxEpaHorizon* = 128
```
- `verts: array[MaxEpaVerts, EpaVert]`, `faces: array[MaxEpaFaces, EpaFace]` (`int16` vertex indices), `horizon: array[MaxEpaHorizon, tuple[u, v: int16]]` (swap-remove matching `seq.del`). Total stack frame: ~15.6 KB, 0 heap allocs.
- On capacity pressure (`fLen + hLen > MaxEpaFaces`), compact alive faces in-place preserving order; if still full or `vLen >= MaxEpaVerts` or `hLen >= MaxEpaHorizon`, return best face cleanly with `esMaxIterations`.

### 3.5 `src/nim_physics/math/simd4.nim`

```nim
template useWide4Kernel*(T: typedesc): bool =
  (T is float32 and useSse2F32) or (T is float64 and useAvx2F64)
```

### 3.6 `src/nim_physics/dynamics/contact_cache.nim`

```nim
func lookupPrevIndex*[T: SomeFloat](c: ContactCache[T]; key: PairKey): int {.inline, gcsafe.}
func applyWarmStartFromEntry*[T: SomeFloat](prevEntry: CachedContact[T]; m: var ContactManifold[T]) {.inline, gcsafe.}
```
- `transferWarmStart` delegates to `applyWarmStartFromEntry` so serial and parallel warm-starting execute identical floating-point instructions.

### 3.7 `src/nim_physics/dynamics/world.nim`

- Add `minParallelBroadphaseLeaves* = 128` and `substepBarrierSpinIters* = 2_000` to `ParallelWorldConfig`.
- Add `pairRadixBuf`, `bpThreadPairs`, `bpThreadStacks`, `narrowContacts` to `WorldScratch[T]` (0 steady-state allocs).
- **Parallel Broadphase (`refreshBroadphaseParallel`):** Serial incremental BVH leaf updates -> `pool.parallelTeam` calling `w.bvh.queryLeafRange` per thread -> serial concat + `sortBodyPairsRadix`.
- **Fused Read-Only Parallel Narrowphase:** `narrowTaskWorker` runs `evalNarrowPair`, read-only `lookupPrevIndex` + `applyWarmStartFromEntry`, and `buildSolverContact` into `narrowContacts[k]`.
- **Substep-Level `SenseBarrier` Intra-Island Dispatch:** Single `pool.parallelTeam` per substep covering: `integrateBodyForces` -> `barrier` -> colors `0 ..< ov` (`cpWarmStart`) -> `barrier` -> `tid == 0` overflow + `warmStartJoints` -> `barrier` -> `velIters` x (colors `0 ..< ov` `cpSolveBias` -> `barrier` -> `tid == 0` overflow + `solveJoints(..., true)` -> `barrier`) -> `integrateBodyPosition` -> `barrier` -> colors `0 ..< ov` (`cpSolveRelax`) -> `barrier` -> `tid == 0` overflow + `solveJoints(..., false)` -> `barrier`. Empty color buckets (`bLen == 0`) skip `barrier.wait` uniformly across all threads.

### 3.8 `src/nim_physics/soft/soft_body.nim` & `src/nim_physics/soft/xpbd.nim`

- Add pre-allocated `ccdVfHits`, `ccdVfRadixBuf`, `ccdEeHits`, `ccdEdgeRadixBuf`, and per-thread `ccdThread*` scratch seqs to `SoftScratch[T]`.
- Both `resolveSweptThinShellCcd` (serial) and `resolveSweptThinShellCcdParallel(sb, cfg, pool)` use the same two-phase detect-then-project pipeline (VF sorted by `(uint64(vi) shl 32) or uint64(ti)`, EE via `edgeBvh.queryLeafRange` + `sortBodyPairsRadix` + parallel `accdEdgeEdge`, then serial XPBD projection + friction).
- Wire `resolveSweptThinShellCcdParallel` into `stepSoftBodyParallel`.

---

## 4. Numerical Invariant & Performance Verification Plan

Add `tests/test_slice8_parallel_and_stack_epa.nim` verifying:

| Gate | Description | Pass Criterion |
|---|---|---|
| **S8-1** | `universal-radix-sort64-nim` correctness, stability, skip-pass, 0-alloc | Exact match vs `std/algorithm.sort` on empty, 1, 100, 10k random/clustered/duplicate keys & `BodyPair`s; `allocDelta == 0` on repeated calls |
| **S8-2** | Parallel `DynamicBvh` broadphase + LSD radix merge exactness | 100% identical `seq[BodyPair]` vs serial `queryPairs` at T=1, 2, 4, 8 on 1,000-body pile |
| **S8-3** | `ForkJoinPool.parallelTeam` + `SenseBarrier` + caller spin-then-park | No deadlock/livelock over 200 back-to-back epochs at T=1, 2, 4, 8; `worldStateHash` 100% bitwise identical across T=1..8 for `soColoredScalar` & `soColoredSimd` (`f32`/`f64`) |
| **S8-4** | Read-only `ContactCache` warm-start parity | 100% bitwise-identical `worldStateHash` between serial `step()` and `stepParallel()` over 30 frames of 5x5x5 stack with friction & sleeping |
| **S8-5** | Stack-buffered `epaPenetration` accuracy & 0-alloc | Exact depth/normal match (`<= 1e-12` f64, `<= 1e-5` f32) across rotated boxes, 20:1 slabs, icosahedra, tetrahedra; `0` heap allocs inside `epaPenetration`; `0` overflows |
| **S8-6** | Parallel swept thin-shell / cloth CCD determinism & invariants | 100% bitwise-identical `softBodyStateHash` across T=1, 2, 4, 8 on self-colliding cloth; all `CCD-1..CCD-7` invariants pass with 0 tunneling |
| **S8-7** | `float64` `useWide4Kernel` auto-dispatch | `useWide4Kernel(float32) == useSse2F32`, `useWide4Kernel(float64) == useAvx2F64`; 0-bit hash delta between `soColoredScalar` & `soColoredSimd` in default and `-d:useAvx2` builds |
| **S8-8** | Full regression & zero-alloc steady state | All 9 `nimble test` suites pass across `float32`/`float64`, Debug/Release, ARC/ORC, and `-d:useAvx2`; `0` steady-state allocs/step |

---

## 5. Cartograph Widget Plan (Cycle 31)

1. **Create & check in new widget:** `universal-radix-sort64-nim` (`cartograph create radix-sort64 --domain universal --language nim`, pure `gcsafe`, tests + offline example, `cartograph validate`, `cartograph checkin`).
2. **Upgrade & check in existing widgets (v1.0.0 -> v1.1.0):**
   - `universal-fork-join-pool-nim`: add `callerParked` spin-then-park, `parallelTeam`, and `SenseBarrier`; expand tests + example; `validate` + `checkin`.
   - `universal-dynamic-bvh3d-nim`: add `nodePoolLen` and `queryLeafRange`; expand tests + example; `validate` + `checkin`.
   - `universal-gjk-epa3d-nim`: convert `epaPenetration` to 15.6 KB stack buffers with order-preserving dead-face compaction; expand tests + example; `validate` + `checkin`.

---

## 6. Build Slice 8 Execution Order (Cycle 31)

1. Create, test, validate, and check in `universal-radix-sort64-nim`; add `src/nim_physics/parallel/radix_sort.nim`.
2. Upgrade, validate, and check in `universal-fork-join-pool-nim` v1.1.0 (`callerParked`, `parallelTeam`, `SenseBarrier`).
3. Upgrade, validate, and check in `universal-dynamic-bvh3d-nim` v1.1.0 and update `src/nim_physics/collision/broadphase.nim` (`queryLeafRange` + LSD radix sort).
4. Upgrade, validate, and check in `universal-gjk-epa3d-nim` v1.1.0 and update `src/nim_physics/collision/gjk_epa.nim` (stack EPA).
5. Update `src/nim_physics/math/simd4.nim` (`useWide4Kernel`), `dynamics/contact_cache.nim` (`lookupPrevIndex`/`applyWarmStartFromEntry`), and `dynamics/world.nim` (parallel broadphase, fused read-only narrowphase, substep `SenseBarrier` team dispatch, `useWide4Kernel` auto-dispatch).
6. Update `src/nim_physics/soft/{soft_body,xpbd}.nim` (deterministic two-phase parallel cloth CCD).
7. Add `tests/test_slice8_parallel_and_stack_epa.nim`, run `nimble test` (Debug, Release, ARC, ORC, `-d:useAvx2`) + benchmark verification, record results in `vault/032-slice8-build-results.md`, increment `cycle` & `builds_completed`, and commit locally.

---

## 7. Citations & Sources

1. Catto, E. (2024–2026). *Box2D v3 `src/broad_phase.c` & `src/solver.c`* (LSD radix sort with constant-byte skip, persistent worker-team substep dispatch). https://github.com/erincatto/box2d
2. Mellor-Crummey, J. M., & Scott, M. L. (1991). "Algorithms for Scalable Synchronization on Shared-Memory Multiprocessors." *ACM TOCS* 9(1), 21–65. (Sense-reversing centralized barrier.)
3. van den Bergen, G. (2004). *Collision Detection in Interactive 3D Environments*. Morgan Kaufmann. (EPA polytope expansion & horizon extraction.)
4. Li, M. et al. (2021). "Codimensional Incremental Potential Contact." *ACM TOG* 40(4) (ACCD thin-shell VF/EE swept narrowphase).
