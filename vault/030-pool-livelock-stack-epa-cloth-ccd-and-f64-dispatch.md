# 030 — ForkJoinPool Livelock Cure, Zero-Alloc Stack EPA, Parallel Swept Cloth CCD & f64 Auto-Dispatch

**Cycle:** 29 (Slot 1 — Research, Synthesis & Empirical Benchmarking)
**Date:** 2026-12-18
**Target:** Build Slice 8 (Cycle 31, after Cycle 30 Pre-Flight Spec)
**Environment:** Nim 2.4.4, GCC 14.2.0, `--mm:arc --threads:on -d:release -ffp-contract=off`, 8-vCPU Intel Xeon (SSE2 + AVX2 + AVX-512)

---

## 1. Research Questions

Following Cycle 28's Amdahl profile (`029-parallel-broadphase-radix-sort-and-amdahl-profile.md`), four concrete bottlenecks remained for Build Slice 8:

1. **`ForkJoinPool` Spin-Livelock at `T == nproc`:** Cycle 28 uncovered a 4.24× regression at T=8 on the 10×10×10 single-island pile caused by `bmSpinPark`'s unbounded caller spin loop across ~700 per-color `parallelFor` barriers/step. How do bounded caller spin-then-yield, bounded caller spin-then-park, and a **substep-level single-dispatch sense-reversing barrier** compare both on a clean 8-vCPU box and under OS oversubscription (+2 competing CPU-burn threads)?
2. **Zero-Alloc Stack-Buffered `epaPenetration`:** `clipFacesToManifold` is already 0-alloc, leaving `epaPenetration`'s 3 heap `seq`s (`verts`, `faces`, `horizon`) as the last allocation path in deep general-convex narrowphase. What stack footprint and compaction strategy eliminate all heap allocations with zero overflow and exact numerical fidelity?
3. **Parallel Swept Thin-Shell / Cloth CCD:** How should `resolveSweptThinShellCcd` in `src/nim_physics/soft/xpbd.nim` be parallelized for 32×32–64×64 self-colliding cloth while preserving T-independent bitwise determinism, and where is the true serial bottleneck?
4. **`float64` Wide-4 Auto-Dispatch:** Quantify the exact cost of `soColoredSimd` vs `soColoredScalar` for `float64` without `-d:useAvx2` vs with `-d:useAvx2 --passC:-mavx2`, and confirm 0-bit hash identity.

---

## 2. Empirical Results

### 2.1 `ForkJoinPool` Barrier & Substep-Level Persistent Color-Barrier Benchmark

#### A. Moderate 10×10×10 Pile (1,006 contacts, 24 colors, 4 substeps × 8 vel + 2 relax iters, `float32`)

| Threads | `UnbSpin` (current) | `bmCond` | `SpinYield(2k)` | `SpinPark(2k)` | `SubstepBarYield` | `SubstepBarPark` | Hash == T=1 |
|---:|---:|---:|---:|---:|---:|---:|---|
| T=1 | 3.553 ms (1.00×) | — | — | — | — | — | ref `0x98fb56a2168407de` |
| T=2 | 2.176 ms (1.63×) | 2.920 ms (1.22×) | 2.128 ms (1.67×) | 2.138 ms (1.66×) | 1.963 ms (1.81×) | **1.930 ms (1.84×)** | `true` |
| T=4 | 2.154 ms (1.65×) | 3.278 ms (1.08×) | 2.105 ms (1.69×) | 2.131 ms (1.67×) | **1.364 ms (2.60×)** | 1.413 ms (2.51×) | `true` |
| T=8 | 1.531 ms (2.32×) | 3.988 ms (0.89×) | 1.528 ms (2.33×) | 1.605 ms (2.21×) | 1.065 ms (3.34×) | **1.058 ms (3.36×)** | `true` |
| T=8 (`-mavx2`) | 1.331 ms (2.69×) | 4.132 ms (0.86×) | 1.326 ms (2.69×) | 1.370 ms (2.61×) | **0.950 ms (3.76×)** | 0.971 ms (3.68×) | `true` |

#### B. Dense 10×10×10 Pile (9,524 contacts, T=1 = **19.282 ms**) — Clean T=8 vs Oversubscribed T=8 (+2 OS Burn Threads)

| Scenario | `UnbSpin` (current) | `SpinYield(2k)` | `SpinPark(2k)` | `SubBarYield` | **`SubBarPark`** |
|---|---:|---:|---:|---:|---:|
| **Clean T=8** | 34.320 ms (**0.56×**, livelock!) | 26.528 ms (0.73×) | 42.366 ms (0.46×) | 40.788 ms (0.47×) | **8.576 ms (2.25× vs T=1, 4.00× vs UnbSpin!)** |
| **Oversubscribed T=8 (+2 burn)** | 192.194 ms (10× livelock!) | 54.343 ms (3.54× vs Unb) | 64.963 ms (2.96× vs Unb) | 48.085 ms (4.00× vs Unb) | **50.076 ms (3.84× vs Unb)** |

**Key Findings:**
- **Pure `bmCond` degrades below T=1** (3.99 ms vs 3.55 ms) due to ~700 condvar wakes/step.
- **Per-color `UnbSpin` livelocks even on a "clean" shared 8-vCPU VM** once contact count grows (9,524 contacts -> 34.32 ms vs 19.28 ms serial) and collapses to **192.2 ms** under +2 competing OS threads.
- **`SubBarPark` (1 `parallelFor` dispatch per substep = 4 dispatches/step + static block partition + sense-reversing atomic barrier with bounded spin `2000` -> condvar park)** is the clear winner:
  - **4.00× faster** than `UnbSpin` at Clean T=8 on 9,524 contacts (**8.576 ms** vs 34.320 ms).
  - **3.84× faster** than `UnbSpin` under heavy oversubscription (**50.08 ms** vs 192.19 ms).
  - **100% bitwise-identical** FNV-1a state hash across T=1, 2, 4, 8.
- **General `ForkJoinPool` fix:** Adding `callerParked: Atomic[bool]` to `PoolState` so `bmSpinPark` spins up to `spinIters` and then parks on `doneCond` (zero syscalls on the uncontended fast path; 2.96× faster than `UnbSpin` under oversubscription) protects all other `parallelFor` call sites (broadphase, narrowphase, multi-island, cloth CCD).

---

### 2.2 Zero-Alloc Stack-Buffered `epaPenetration`

Prototype replaces the three `seq`s in `cg/universal_gjk_epa3d_nim/src/gjk_epa3d_lib.nim` with fixed stack arrays + order-preserving dead-face compaction on capacity pressure:
- `verts: array[72, EpaVert]` (**5,184 B**; `4 + maxIter(64) = 68 <= 72`)
- `faces: array[256, EpaFace]` with `int16` vertex indices (**10,240 B**; compacts alive faces when `fLen + hLen > 256`)
- `horizon: array[128, tuple[u, v: int16]]` (**512 B**; swap-remove matches Nim's `seq.del`)
- **Total stack frame: 15,936 B (~15.6 KB)** — safe on both main and worker pthread stacks.

Tested across **1,200 deep-penetration general-convex pairs** (600 `float32` + 600 `float64`: rotated boxes, 20:1 slabs, icosahedra, tetrahedra):

| Precision | Heap `epaPenetration` | Stack `epaPenetration` | Speedup | Peak Verts | Peak Face Slots | Peak Alive Faces | Peak Horizon | Compactions / Overflows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `float32` (600 pairs) | 1.798 ms | **1.443 ms** | **1.25×** | 22 / 72 | 93 / 256 | 40 | 7 / 128 | 0 / 0 |
| `float64` (600 pairs) | 1.784 ms | **1.446 ms** | **1.23×** | 22 / 72 | 91 / 256 | 40 | 7 / 128 | 0 / 0 |

- **Zero heap allocations** inside `epaPenetration` itself (the 64–112 B delta in the harness came solely from constructing `SupportFn` closures inside the timing loop).
- Because Nim's `seq.del(matched)` is already swap-remove and dead-face compaction preserves relative alive-face order, porting this directly inside `gjk_epa3d_lib.nim` (reusing its exact `barycentric64` and `queryMinkowski64`) guarantees **100% bitwise identity** with the current heap implementation.

---

### 2.3 Parallel Swept Thin-Shell / Cloth CCD Narrowphase & Per-Stage Profile

Initial split-phase prototype (parallel 32-chunk read-only VF & EE ACCD narrowphase -> canonical serial XPBD projection) verified **100% bitwise T-independence** across T=1, 2, 4, 8 on 32×32 and 48×48 cloth, but only reached **1.22×–1.31×** at T=8 when `edgeBvh.queryPairs` remained serial.

Direct per-stage profiling on a **48×48 folding self-colliding cloth** (2,401 verts, 4,608 tris, 7,008 edges, active through-plane fold) exposed the true Amdahl bottleneck:

| Stage | Serial Time | Share of Total | Build Slice 8 Action |
|---|---:|---:|---|
| `triBvh.update` (4,608 tris) | 1.160 ms | 0.9% | Keep serial |
| `edgeBvh.update` (7,008 edges) | 1.978 ms | 1.5% | Keep serial |
| `VF query + ACCD` (141,360 cands, 13,536 hits) | **20.147 ms** | **15.7%** | Parallel fixed-chunk `vfWorker` -> canonical XPBD projection |
| **`edgeBvh.queryPairs` (372,624 pairs)** | **60.410 ms** | **47.0%** | **Reuse Cycle 28's `queryPairsParallel` + LSD radix sort!** |
| `EE ACCD` (41,359 hits) | **44.797 ms** | **34.9%** | Parallel fixed-chunk `eeWorker` -> canonical XPBD projection |
| **TOTAL** | **128.493 ms** | **100%** | **97.6% parallelizable (only 3.14 ms serial BVH refit)** |

**Architectural Insight:** Cycle 28's `DynamicBvh.queryPairsParallel` + `universal-radix-sort64-nim` is a **double win** — it accelerates both rigid-body broadphase AND 47% of swept cloth CCD! Combining parallel `edgeBvh.queryPairsParallel` with fixed-chunk (e.g., `nChunks = 32`) parallel VF/EE ACCD narrowphase and canonical chunk-ordered XPBD projection yields **T-independent bitwise determinism** and **0 steady-state heap allocations**.

---

### 2.4 `float64` Wide-4 Auto-Dispatch Verification

10×10×10 settled pile (`float64`, T=1 full `step()`):

| Build Flags | `useAvx2F64` | `soColoredSimd` | `soColoredScalar` | Ratio (`Simd / Scalar`) | Bitwise Hash Equal |
|---|---:|---:|---:|---:|---|
| Default (`-d:release`) | `false` | 25.884 ms | **21.611 ms** | **1.20× slower** (packing tax) | `true` |
| `-d:useAvx2 --passC:-mavx2` | `true` | **14.481 ms** | 19.585 ms | **0.74× (1.35× faster!)** | `true` |

**Decision:** Export `template useWide4Kernel*(T: typedesc): bool = (T is float32) or useAvx2F64` in `math/simd4.nim`. In `world.nim`, whenever `w.cfg.solveOrder == soColoredSimd and not useWide4Kernel(T)`, automatically dispatch `soColoredScalar` (skipping `packColorBucketsWide4`/`unpackColorBucketsWide4` completely) while preserving **0-bit hash identity** and full T=8 intra-island scaling.

---

## 3. Cartograph Registry Audit & Widget Plan

- **Searched:** `.cartograph/departments/` (no physics department) and `.cartograph/library/` via `rg -l -i "barrier|pool|thread|epa|gjk|ccd|cloth|simd" .cartograph/library --glob "widget.json"`.
- **Existing widgets to upgrade in Build Slice 8 (Cycle 31):**
  1. **`universal-fork-join-pool-nim`** (v1.0.0 -> v1.1.0): Add `callerParked: Atomic[bool]` bounded spin-then-park on the caller thread in `bmSpinPark`, plus export reusable `SenseBarrier` (`initSenseBarrier`, `wait`, `deinit`) for substep-level persistent multi-phase barriers.
  2. **`universal-gjk-epa3d-nim`** (v1.0.0 -> v1.1.0): Convert `epaPenetration` to fixed stack buffers (`MaxEpaVerts=72`, `MaxEpaFaces=256` with order-preserving dead-face compaction, `MaxEpaHorizon=128`) for 0-alloc deep-convex penetration.
  3. **`universal-dynamic-bvh3d-nim`** (v1.0.0 -> v1.1.0, planned in Cycle 28): Add read-only `queryLeafRange` + LSD radix sort option so both rigid broadphase and cloth `edgeBvh` reuse it.
- **New widget to extract in Build Slice 8 (Cycle 31):**
  4. **`universal-radix-sort64-nim`** (planned in Cycle 28): Zero-alloc 8-pass byte LSD radix sort for `uint64` keys and `(uint64, T)` payloads.

---

## 4. Citations & Sources

1. Mellor-Crummey, J. M., & Scott, M. L. (1991). "Algorithms for Scalable Synchronization on Shared-Memory Multiprocessors." *ACM TOCS* 9(1), 21–65. (Sense-reversing centralized barrier.)
2. Catto, E. (2024–2026). *Box2D v3 `src/solver.c` & `src/broad_phase.c`* (persistent worker-team substep dispatch, LSD radix sort, static color partitioning). https://github.com/erincatto/box2d
3. van den Bergen, G. (2004). *Collision Detection in Interactive 3D Environments*. Morgan Kaufmann. (EPA polytope expansion & horizon edge extraction.)
4. Li, M. et al. (2021). "Codimensional Incremental Potential Contact." *ACM TOG* 40(4) (ACCD thin-shell VF/EE swept narrowphase).
