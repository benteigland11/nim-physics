# 029 — Parallel Broadphase, LSD Radix Sort & Giant-Island Amdahl Profile (Cycle 28, Slot 0)

*Date: 2026-12-18 (America/Chicago) | Loop: Cycle 28, Slot 0 (Research & Synthesis for Build Slice 8)*

## 1. Research Question

After Build Slice 7 landed Wide-4 SIMD contact kernels and intra-island graph-colored parallelism, Cycle 27 identified an apparent ~8–10 ms serial Amdahl bottleneck on a 1,000-body single-island pile (10×10×10 dynamic boxes + static floor) and 2.3–9.8 ms serial broadphase pair-query times on 4,096-body scenes.

This wake empirically profiles **every stage** of `stepParallel` on Nim 2.4.4 (`--mm:arc --threads:on -d:release`, 8 vCPU Linux box), cross-checks reference architectures (Box2D v3 2026 `broad_phase.c`, Jolt Physics `BroadPhaseQuadTree`), and prototypes deterministic parallel broadphase pair extraction, 8-pass byte LSD radix sort, and parallel warm-start + `buildSolverContact` fusion.

---

## 2. Reference Engine Synthesis

### 2.1 Box2D v3 (Erin Catto, `broad_phase.c`, 2026)
- **Three-phase parallel pair generation (`b2BeginPairs` -> `b2SelfPairsTask` / `b2CrossPairsTask` -> `b2EndPairs`):**
  1. Dynamic trees are queried read-only in parallel across workers.
  2. Each worker appends canonical 64-bit pair keys `(uint64(lo) << 32) | uint64(hi)` into its own per-worker buffer (`taskContexts[workerIndex].pairKeys`) with zero locking.
  3. `b2EndPairs` concatenates all worker buffers linearly and runs **`b2RadixSortKeys`** — an 8-pass byte LSD radix sort over `uint64_t` keys with a **constant-byte zero-pass skip**:
     ```c
     if (offsets[(source[0] >> shift) & 0xFF] == count) { continue; }
     ```
     Because body/shape indices are typically `< 65,536` (2 bytes each), **4 of the 8 byte passes skip in O(1)**, reducing sorting from $O(M \log M)$ pointer-chasing comparisons to **4 sequential linear passes**.
- **Determinism:** Sorting all emitted 64-bit pair keys before contact creation makes the downstream contact list, island graph, and solver order 100% independent of worker scheduling and thread count.

### 2.2 Jolt Physics (Jorrit Rouwe, `BroadPhaseQuadTree.h`)
- Separates `UpdatePrepare()` (parallelizable read/build) from `UpdateFinalize()` (fast atomic swap), and uses lock-free read-only queries during narrowphase.
- Keeps contact-cache lookup thread-safe via immutable previous-frame lookup tables or lock-free hash buckets.
- **Takeaway for `nim-physics`:** Our `ContactCache.prev` is already an immutable, sorted `seq[CachedContact[T]]` during narrowphase! Replacing the serial merge cursor with a **read-only binary search into `cache.prev`** lets `narrowTaskWorker` execute warm-start transfer AND `buildSolverContact` in parallel inside the existing narrowphase dispatch with **zero locks** and **100% bitwise-identical** results.

---

## 3. Empirical Per-Stage Profile (Nim 2.4.4, `--mm:arc --threads:on -d:release`, `nproc=8`)

### 3.1 10×10×10 Single-Island Pile (`float32`, 1,000 dynamic boxes + static floor, settled 20 steps)
Workload: **10,576** broadphase pairs, **4,981–5,148** active contacts, **2** islands (1 giant pile + static floor), **24** colors (`c0:497 .. c16:45, c17:22 .. c20:104`).

| Stage | Current Serial / Baseline | Prototype / Finding | Share / Speedup |
|---|---:|---:|---:|
| `bvh.update` (1,000 dynamic bodies) | **0.039 ms** | Already negligible | 0.2% of step |
| `bvh.queryPairs` (serial traversal + heapsort) | **2.068–2.083 ms** | — | 12.7% of T=1 step |
| — of which `heapsortBodyPairs` alone | **0.844–0.869 ms** | `radixSortPairKeys`: **0.142–0.144 ms** | **6.0× faster sort** |
| **Prototype `queryPairsParallel` + LSD radix** | — | **1.321 ms** (T=1), **0.597 ms** (T=8) | **1.57× (T=1), 3.49× (T=8)**, 100% exact |
| Serial `transferWarmStart` (5,148 contacts) | **0.419 ms** | Fused parallel binary-search + `buildSolverContact` | — |
| Serial `buildSolverContact` (5,148 contacts) | **0.620 ms** | Combined serial: **1.081 ms** -> Parallel T=4 **0.878 ms**, T=8 **0.726 ms** (compact=0.46–0.55 ms) | **1.23× (T=4), 1.49× (T=8)**, `equalMem == true` |
| `buildIslandsInto` (Union-Find) | **0.041–0.042 ms** | **NOT a bottleneck** | 0.25% of step |
| `colorConstraintsInto` (24-color bitmask) | **0.024–0.025 ms** | **NOT a bottleneck** (negative finding!) | 0.15% of step |
| `packColorBucketsWide4` | **0.259–0.263 ms** | Minor (1.6% of T=1 step) | — |

### 3.2 4,096-Body Dense 3D Grid BVH (`16×16×16`, 46,620 canonical pairs, `float32`)

| Threads | Serial `queryPairs` | `queryPairsParallel` + LSD Radix | Radix Sort Only | Speedup | Exact Pair Match |
|---:|---:|---:|---:|---:|---|
| T=1 | 9.748 ms | **6.018 ms** | 0.625 ms | **1.62×** | `true` (46,620/46,620) |
| T=4 | 9.776 ms | **2.789 ms** | 0.612 ms | **3.51×** | `true` (46,620/46,620) |
| T=8 | 9.800 ms | **2.107 ms** | 0.615 ms | **4.65×** | `true` (46,620/46,620) |

### 3.3 Major Discovery — `ForkJoinPool` Spin-Wait Livelock at `T == nproc` (T=8)

Full `stepParallel` timing on the 10×10×10 pile (`soColoredSimd`, `nproc=8`):

| Threads | Default (`minColor=32`) | `minColor=256` | `serialColor` (parallel narrowphase only) |
|---:|---:|---:|---:|
| T=1 | 16.355 ms | 17.300 ms | 16.983 ms |
| T=2 | 12.480 ms | 11.914 ms | 13.783 ms |
| T=4 | **9.916 ms** | 12.012 ms | 10.995 ms |
| T=8 | **42.026 ms (4.24× regression!)** | **39.431 ms** | **10.312 ms** |

**Root Cause Analysis:**
1. `ForkJoinPool` empty dispatch itself is fast: 700 empty dispatches take only **0.269 ms** (T=2), **0.656 ms** (T=4), and **2.105 ms** (T=8, 3.01 µs/dispatch).
2. However, in `cg/universal_fork_join_pool_nim/src/fork_join_pool_lib.nim:183-185`, the calling/main thread waits on an **unbounded spin loop** in `bmSpinPark` mode:
   ```nim
   while s.doneWorkers.load(moAcquire) < s.numWorkers:
     cpuRelax()
   ```
3. `runColorPhaseParallel` dispatches **~700 tiny `parallelFor` barriers per step** (17 active colors × ~41 phases across 4 substeps × 8 velocity iterations, where each color bucket has only 11–124 wide-4 chunks ≈ 5–25 µs of work).
4. When `T == nproc` (8 threads on an 8-vCPU shared Linux box), any OS timeslice preemption of 1 worker causes the main thread and 6 other workers to spin-burn 100% CPU in `cpuRelax()` until the preempted worker is rescheduled, turning a 9 ms step into **42 ms**!

---

## 4. Architectural Decisions for Build Slice 8

1. **Reject persistent/incremental graph coloring:** Direct profiling proved `colorConstraintsInto` takes **24 µs** (0.15% of step) and `buildIslandsInto` takes **41 µs** (0.25%). Adding persistent coloring invalidation complexity is unwarranted at 1k–10k contacts.
2. **Adopt Box2D-v3-style LSD Radix Sort + Parallel BVH Pair Queries:**
   - Replace `heapsortBodyPairs` with zero-alloc 8-pass byte LSD radix sort on 64-bit `PairKey`s (with constant-byte zero-pass skip): **6.0× faster sorting**, **1.57×–1.62× faster serial broadphase**, and **3.49×–4.65× faster parallel broadphase** at T=8 with **100% exact bitwise pair identity**.
   - Maintain a dense `activeLeaves: seq[int32]` (or iterate active leaf proxy IDs from `w.arena.metas`) and chunk across `nChunks = nThreads * 4` deterministic per-chunk `seq[uint64]` buffers (zero steady-state allocations).
3. **Fuse Parallel Warm-Start & `buildSolverContact` into `narrowTaskWorker`:**
   - Read-only binary search into sorted `w.cache.prev` + `buildSolverContact` inside `narrowTaskWorker` eliminates 1 extra barrier and preserves `equalMem == true` bitwise identity with serial `step()`.
   - Use **two-phase prefix-sum compaction** (or lightweight serial copy of only valid indices) when `nContacts` is large so the serial merge stays < 0.2 ms.
4. **Fix `ForkJoinPool` Spin-Wait Livelock (to be benchmarked in Cycle 29):**
   - Add bounded spin-then-park (or spin-then-yield) on the **caller thread** in `ForkJoinPool` (`bmSpinPark` must wake `doneCond` if caller parks, or yield after `spinIters`).
   - Evaluate a **substep-level persistent color-barrier dispatch** (1 `parallelFor` per substep instead of ~175 per substep) + adaptive active-worker cap for small color buckets.

---

## 5. Cartograph Registry Audit & Widget Plan

- **Searched:** `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/` via `rg -l -i "bvh|broadphase|parallel|radix|sort|merge|cache|pool|color|prefix|hash" .cartograph/library --glob "widget.json"`.
- **Existing matches (reused):**
  - `universal-dynamic-bvh3d-nim` v1.0.0 — currently uses `heapsortBodyPairs` in `queryPairs`; candidate for LSD radix sort upgrade + read-only `queryLeafRange` helper.
  - `universal-fork-join-pool-nim` v1.0.0 — candidate for bounded caller-side spin-then-park fix to eliminate `T == nproc` spin livelock.
- **Gap identified (new Build Slice 8 widget candidate):**
  - **`universal-radix-sort64-nim`** — Pure-Nim, zero-allocation, deterministic 8-pass byte LSD radix sort for `seq[uint64]` keys and `seq[(uint64, T)]` payloads with Box2D-v3 constant-byte zero-pass skip. No radix-sort or sorting widget exists in `.cartograph/library/`.

---

## 6. Citations & Sources

1. Catto, E. (2026). *Box2D v3 `src/broad_phase.c`* (`b2SelfPairsTask`, `b2RadixSortKeys`, `b2EndPairs`). https://github.com/erincatto/box2d/blob/main/src/broad_phase.c
2. Catto, E. (2024). *Determinism :: Box2D*. https://box2d.org/posts/2024/08/determinism/
3. Rouwe, J. (2021–2026). *Jolt Physics `BroadPhaseQuadTree.h` & Architecture Documentation*. https://github.com/jrouwe/JoltPhysics
4. Duff, T. et al. (2017). "Building an Orthonormal Basis, Revisited." *JCGT* 6(1), 1–8. (Used in read-only parallel tangent impulse re-projection.)
