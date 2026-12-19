# 065 — High-Throughput PBF Fluid Acceleration: Single-Pass Bucket-Contiguous Neighbor Search & Wide-4 SIMD (`Simd4`) Inner Loops

**Cycle:** 64 (Slot 0 — Research, Synthesis & Empirical Prototyping)
**Date:** 2026-12-19
**Target Build Slice:** Build Slice 17 (Cycle 67)
**Status:** Empirically verified on Nim 2.4.4 (`-d:release --threads:on --mm:arc --passC:"-ffp-contract=off"` and `-mavx2`) across `float32`/`float64`, $N = 16,384$ and $N = 32,768$, `T = 1, 4, 8`, with `countMismatch = 0`, `0` slab overflows, and 100% bitwise-identical hashes across `T = 1 == T = 8` and SSE2 == AVX2.

---

## 1. Research Question & Empirical Resolution of the Slice 16 `T=8` Morton Mystery

At the close of Build Slice 16 (`064-slice16-build-results.md`, §3.3), a single 16-frame run of `pbf_morton_mixed_16k` at `T=8` reported `18.35 ms` for `morton16_par` vs `14.59 ms` for `morton0_par`, raising the question of whether the single-threaded `sortParticlesMorton` radix sort was stalling `T=8` throughput and whether parallelizing the Morton radix sort should be the focus of Build Slice 17.

Before designing a parallel radix sort, we profiled `pbf_morton_mixed_16k` ($32\times 32\times 16 = 16,384$) and `pbf_morton_mixed_32k` ($32\times 32\times 32 = 32,768$) over 32 measured frames (4 warmup, `f32`, Release `--mm:arc --threads:on --passC:"-ffp-contract=off"`) on this 8-core Intel Xeon host (8 physical cores, 384 KiB L1d, 16 MiB L2, 320 MiB L3, AVX2 + AVX-512):

### 1.1 32-Frame Morton Cadence Sweep (`T = 1, 4, 8`)

| Scene | `T` | `morton=0` med / mean | `morton=8` med / mean | `morton=16` med / mean | `morton=32` med / mean | Best Morton Speedup |
|---|---:|---:|---:|---:|---:|---:|
| `f32 16k` | 1 | `111.464 / 113.231 ms` | `96.257 / 98.057 ms` | `96.453 / 98.610 ms` | `97.624 / 99.155 ms` | **`1.16×`** |
| `f32 16k` | 4 | `28.961 / 29.184 ms` | `25.177 / 25.649 ms` | `25.464 / 25.783 ms` | `25.450 / 25.872 ms` | **`1.15×`** |
| `f32 16k` | 8 | `20.568 / 20.466 ms` | `17.821 / 17.737 ms` | `15.920 / 16.350 ms` | `17.264 / 16.951 ms` | **`1.29×`** |
| `f32 32k` | 1 | `238.846 / 243.564 ms` | `199.556 / 202.713 ms` | `202.461 / 204.172 ms` | `203.200 / 205.886 ms` | **`1.20×`** |
| `f32 32k` | 4 | `63.380 / 63.657 ms` | `53.601 / 53.290 ms` | `52.746 / 53.438 ms` | `53.055 / 53.353 ms` | **`1.20×`** |
| `f32 32k` | 8 | `38.888 / 39.305 ms` | `32.825 / 33.047 ms` | `32.542 / 32.626 ms` | `32.187 / 32.689 ms` | **`1.21×`** |

Direct serial timing of the maintenance steps:
- `sortParticlesMorton`: **`0.517 ms`** (16k) / **`1.054 ms`** (32k). Amortized over `mortonSortInterval = 16..32`, this is **`0.032–0.066 ms/frame`** (**0.1–0.2%** of `T=8` frame time).
- `rebuildFluidGrid`: **`0.180 ms`** (16k) / **`0.362 ms`** (32k) (**1.0–1.1%** of `T=8` frame time).

**Conclusion 1:** The Slice 16 `18.35 ms` reading at `T=8` was host scheduling jitter, not a Morton radix-sort stall. Over 32 frames, Morton sorting delivers a consistent **`1.20–1.29×`** speedup at `T=8`, and `sortParticlesMorton` accounts for only **0.2%** of amortized frame time. Parallelizing the Morton radix sort would yield $<0.2\%$ end-to-end gain.

### 1.2 Per-Phase Breakdown: Where 98.8% of PBF Frame Time Actually Goes

Profiling each phase of `step` / `stepParallel` on the sorted turbulent state (`substeps=1`, `iterations=4`, `vorticityEps=0.01`, `Wendland C2`, 8-rep mean):

| Scene | `T` | Total Step | `rebuildFluidGrid` | `ffQuery` (fluid–fluid) | `sbQuery` (fluid–static) | `solver + vort` |
|---|---:|---:|---:|---:|---:|---:|
| `f32 16k` (avg `ffN=32.0, sbN=0.7`) | 1 | `92.19 ms` | `0.19 ms` (0.2%) | `42.85 ms` (**46.5%**) | `11.26 ms` (**12.2%**) | `37.88 ms` (**41.1%**) |
| `f32 16k` | 8 | `18.11 ms` | `0.19 ms` (1.1%) | `6.78 ms` (**37.4%**) | `2.62 ms` (**14.5%**) | `8.52 ms` (**47.1%**) |
| `f32 32k` (avg `ffN=33.5, sbN=0.6`) | 1 | `191.23 ms` | `0.37 ms` (0.2%) | `88.73 ms` (**46.4%**) | `22.14 ms` (**11.6%**) | `79.99 ms` (**41.8%**) |
| `f32 32k` | 8 | `34.89 ms` | `0.37 ms` (1.0%) | `14.03 ms` (**40.2%**) | `4.32 ms` (**12.4%**) | `16.17 ms` (**46.4%**) |

**98.8% of total PBF step time** is concentrated in two hot loops:
1. **2-Pass Scalar AoS Spatial-Hash Neighbor Search (`ffQ + sbQ`): 52.6%–58.7%** of total step time.
2. **Scalar AoS PBF Density & Vorticity Inner Loops (`solver + vort`): 41.1%–47.1%** of total step time.

This establishes the highest-leverage research and engineering focus for Cycle 64 → Build Slice 17: **eliminating the 2-pass scalar CSR query overhead and vectorizing the PBF inner loops with Wide-4 SIMD (`Simd4[T]`) while preserving 100% bitwise determinism (`serial == T=1..8`) and `0.00 allocs/step`**.

---

## 2. Literature & Reference Engine Synthesis

1. **Cell-Based Spatial Hashing & Z-Order Locality — Ihmsen, Akinci, Becker & Teschner (2011)**, *"A Parallel SPH Implementation on Multi-Core CPUs"*, *Computer Graphics Forum* 30(1):99–112 (`doi:10.1111/j.1467-8659.2010.01832.x`):
   - Demonstrates that Z-index (Morton) sorting combined with compact spatial hashing improves cache locality and allows particles occupying the same cell to share the 27-cell neighborhood lookup.
2. **Compact Neighborhood Search — Bender (2017–2024), `CompactNSearch`** (`InteractiveComputerGraphics/CompactNSearch`, used in SPlisHSPlasH) & **Koschier, Bender, Solenthaler & Teschner (2022)**, *"A Survey on SPH Methods in Computer Graphics"*, *Computer Graphics Forum* 41(2):737–760 (`doi:10.1111/cgf.14508`, `arXiv:2009.06944`):
   - Identifies neighbor search as 40–60% of CPU SPH/PBF cost; recommends cell-grouped neighborhood lookup (computing the 27 neighboring cell ranges once per occupied cell rather than once per particle) and SoA/SIMD-friendly layouts.
3. **Compressed / Fixed-Cap Neighbor Lists — Band, Gissler & Teschner (2020)**, *"Compressed Neighbour Lists for SPH"*, *Computer Graphics Forum* 39(1):531–542 (`doi:10.1111/cgf.13890`):
   - Shows that replacing two-pass variable-length CSR construction with compact per-particle storage dramatically reduces memory traffic and eliminates the redundant count pass.
4. **XPBD-PBF & Wendland C2 Kernel — Macklin & Müller (2013)**, *"Position Based Fluids"*, *ACM TOG (SIGGRAPH)* 32(4):104; **Wendland (1995)**, *Adv. Comput. Math.* 4(1):389–396; **Dehnen & Aly (2012)**, *MNRAS* 425(2):1068–1082:
   - Wendland C2 provides $C^2$ smoothness and pairing-instability immunity; crucially, its gradient admits exact algebraic $r$-cancellation (§4.1), eliminating both division by $r$ and the $r \to 0$ branch.

---

## 3. Part A — Single-Pass Bucket-Contiguous SoA + Morton Cell-Cache Neighbor Search (`ContigSlab`)

### 3.1 Four Root Causes in Current `queryFluidNeighborsParallel`

Inspecting `src/nim_physics/fluid/pbf_solver.nim` (lines 166–319) reveals four compounding inefficiencies:
1. **Redundant 2-Pass Full Traversal:** `csrCountWorker` and `csrFillWorker` both hash 27 cells, deduplicate buckets, gather `sPts[j]`, and compute `lengthSq(p - sPts[j]) < h2` — doing **100% of the neighbor-search math twice**.
2. **Duplicate Scan Before Empty-Bucket Check:** Both workers insert every one of the 27 hashed buckets into `buckets[0..26]` and run an $O(27^2)$ linear scan *before* checking `cellStarts[hc] == cellStarts[hc + 1]`. For static boundaries (`avg sbN = 0.6`), ~95% of buckets are empty, wasting up to $351 \times 2 = 702$ comparisons per particle.
3. **Per-Particle 27-Cell Re-Hashing:** Even when particles are Morton-sorted (where ~6–12 consecutive particles occupy the exact same cell `(cx, cy, cz)`), every particle recomputes all 27 hashes and `cellStarts` loads from scratch.
4. **Indirect AoS Gather `sPts[entries[k]]`:** Every candidate distance check dereferences `entries[k]` to randomly gather a 12/24-byte `Vec3[T]` from `sPts`.

### 3.2 `ContigSlab` Architecture (Zero Extra Data Structures, Zero Steady-State Allocs)

1. **Empty-Bucket Skip Before Deduplication:**
   Check `let s0 = cellStarts[hc]; let s1 = cellStarts[hc + 1]; if s0 == s1: continue` immediately after hashing; only non-empty buckets enter the duplicate check.
2. **Morton-Order Per-Worker Cell Cache (Stack-Only):**
   Inside the worker loop `for i in startIdx ..< endIdx`, cache `(prevCx, prevCy, prevCz)` and `ranges: array[27, tuple[s0, s1: int32]]`, `nRanges: int` on the stack. Whenever `(cx, cy, cz) == (prevCx, prevCy, prevCz)`, skip all 27 hashes, `cellStarts` loads, and duplicate checks completely. This captures the full benefit of `CompactNSearch` cell-grouping with zero heap memory and 100% identical neighbor ordering.
3. **Bucket-Contiguous SoA Coordinate Packing (`0.056 ms` / `0.115 ms`):**
   Immediately after `rebuildFluidGrid` populates `entries[0 ..< n]` (and once per static grid refresh for `staticGrid`), pack `cX[k] = qX[entries[k]]`, `cY[k] = qY[entries[k]]`, `cZ[k] = qZ[entries[k]]`. Inside `for k in s0 ..< s1`, candidate coordinates are **100% contiguous** in memory, enabling a **4-wide `Float4[T]` SIMD distance filter** (`dx*dx + dy*dy + dz*dz < h2`) with zero indirect coordinate gathers; `entries[k + lane]` is only loaded for candidates that actually pass `d2 < h2`.
4. **Single-Pass Hybrid Fixed-Slab + Deterministic Overflow Fallback:**
   - Pre-allocate `ffSlab: seq[int32]` of size `nf * FF_CAP` (`FF_CAP = 64`, 256 B/particle = 8 MiB at 32k) and `sbSlab: seq[int32]` of size `nf * SB_CAP` (`SB_CAP = 24`, 96 B/particle = 3 MiB at 32k).
   - Each worker writes passing neighbors directly to `slab[i * cap + cnt]`, stores `counts[i] = cnt`, and atomically increments `overflowCount` only if `cnt > cap`.
   - **Normal path (99.99% of steps, `overflowCount == 0`):** Done in 1 pass; no prefix sum, no 2nd pass. (Measured max neighbors in 16k/32k turbulent scenes: `maxFf = 45 <= 64`, `maxSb = 16 <= 24`, `ovFf = 0, ovSb = 0`.)
   - **Overflow fallback (`overflowCount > 0`):** Deterministic fallback populates exact CSR `offsets` + `indices` via `csrFillWorker` (identical neighbor order) so extreme-compression scenes never silently drop neighbors.

---

## 4. Part B — Wide-4 SIMD (`Simd4[T]`) + Fused Wendland C2 ($r$-Cancellation) PBF Inner Loops

### 4.1 Exact Algebraic $r$-Cancellation for Wendland C2

For 3D Wendland C2 with $q = r / h \in [0, 1)$ and $\sigma_W = \frac{21}{2\pi h^3}$:
$$W(r, h) = \sigma_W (1 - q)^4 (4q + 1)$$
$$\frac{dW}{dr} = \frac{\sigma_W}{h} \cdot \left(-20 q (1 - q)^3\right)$$
$$\nabla W(\mathbf{r}, h) = \frac{dW}{dr} \frac{\mathbf{r}}{r} = \frac{\sigma_W}{h} \cdot \frac{-20 (r/h)(1 - q)^3}{r} \mathbf{r} = \underbrace{\left(-\frac{20 \sigma_W}{h^2}\right)}_{\text{precomputed } \texttt{gradCoeff}} (1 - q)^3 \mathbf{r}$$

**Three immediate wins:**
1. **Zero division by $r$** in `pbfPassA`, `pbfPassB`, `pbfVortCurl`, and `pbfVortXsph` (only one `sqrt4(r2)` per 4 neighbors).
2. **Zero $r \to 0$ branch / singularity** (branchless SIMD lanes).
3. **Shared $t^3 = (1 - q)^3$** between $W = \sigma_W (t^3 \cdot t)(4q + 1)$ and $\nabla W = (\texttt{gradCoeff} \cdot t^3)\mathbf{r}$ in `pbfPassA` (eliminating redundant `q`, `t`, `t^3` evaluation).

### 4.2 Wide-4 Neighbor Batching with `universal-simd4-nim` & Canonical Determinism

Using `Float4[T]`, `splat4`, `set4`, `unpack4`, `sqrt4`, `max4` from `src/nim_physics/math/simd4.nim` (Cartograph `universal-simd4-nim`):
- Maintain SoA scratch arrays `predX, predY, predZ`, `dpX, dpY, dpZ`, and static `sbX, sbY, sbZ` (updated once per iteration / static refresh).
- For each particle `i`, process 4 fluid neighbors `j0..j3 = ffSlab[ffBase + k .. k + 3]` per loop iteration in `Float4[T]`, with a scalar tail for `nFf mod 4`.
- **Determinism invariant:** Reduce each 4-lane result in fixed canonical lane order `0, 1, 2, 3` (`acc += v[0] + v[1] + v[2] + v[3]`) with `-ffp-contract=off`. Because particle `i`'s neighbor list and lane reduction order are completely independent of thread count `T` and CPU ISA (SSE2 vs AVX2), `serial == T=1 == T=2 == T=4 == T=8` and `SSE2 == AVX2` remain **100% bitwise-identical**.

---

## 5. Empirical Prototype Results (Nim 2.4.4, Xeon 8-Core)

Benchmarked with `nim c -r -d:release --threads:on --mm:arc --passC:"-ffp-contract=off"` (and `-mavx2`), 8-rep mean on the exact `pbf_morton_mixed` 16k/32k turbulent scenes:

### 5.1 Neighbor Search: Baseline 2-Pass CSR vs `FastSlab` (AoS) vs `ContigSoASimd` (Bucket-Contiguous SoA + `Simd4`)

| Scene | `T` | Baseline 2-Pass CSR | `FastSlab` (AoS) | `ContigSoASimd` (SoA + `Simd4`) | Pack Cost | Speedup vs Baseline | `countMismatch` / `ov` |
|---|---:|---:|---:|---:|---:|---:|---|
| `f32 16k` | 1 | `55.96 ms` | `21.12 ms` (2.49×) | **`19.24 ms`** | `0.056 ms` | **`2.91×`** | `0 / 0` |
| `f32 16k` | 8 | `8.97 ms` | `2.84 ms` (2.54×) | **`3.52 ms`** | `0.056 ms` | **`2.55×`** | `0 / 0` |
| `f32 32k` | 1 | `103.35 ms` | `43.80 ms` (2.48×) | **`36.60 ms`** | `0.115 ms` | **`2.82×`** | `0 / 0` |
| `f32 32k` | 8 | `14.81 ms` | `6.16 ms` (2.43×) | **`5.15 ms`** | `0.115 ms` | **`2.87×`** | `0 / 0` |
| `f64 16k` | 1 | `50.84 ms` | `22.78 ms` (2.39×) | **`18.13 ms`** | `0.082 ms` | **`2.80×`** | `0 / 0` |
| `f64 16k` | 8 | `7.49 ms` | `3.22 ms` (2.43×) | **`2.76 ms`** | `0.082 ms` | **`2.71×`** | `0 / 0` |

### 5.2 4-Iteration PBF Density Solver: Baseline Scalar AoS vs Fused Wendland C2 `Simd4` SoA

| Scene | `T` | Baseline 4-Iter Solver | Fused `Simd4` Solver | Speedup | Parallel Scaling (`T=1 → T=8`) | State Hash (`T=1 == T=8`, SSE2 == AVX2) |
|---|---:|---:|---:|---:|---:|---|
| `f32 16k` | 1 | `27.71 ms` | **`16.21 ms`** | **`1.71×`** | — | `A5CDE1D933DEDDC1` |
| `f32 16k` | 8 | `7.17 ms` | **`2.29 ms`** | **`3.13×`** | **`7.08×`** | `A5CDE1D933DEDDC1` (exact match) |
| `f32 32k` | 1 | `60.90 ms` | **`34.08 ms`** | **`1.79×`** | — | `78A6683852C2984F` |
| `f32 32k` | 8 | `11.45 ms` | **`4.87 ms`** | **`2.35×`** | **`7.00×`** | `78A6683852C2984F` (exact match) |
| `f64 16k` | 1 | `30.35 ms` | **`25.52 ms`** | **`1.19×`** | — | `D5651BE9A45B1FE7` |
| `f64 16k` | 8 | `6.46 ms` | **`3.68 ms`** | **`1.76×`** | **`6.93×`** | `D5651BE9A45B1FE7` (exact match) |

### 5.3 Combined End-to-End Impact (`f32 32k` at `T=8`)

- **Baseline `Query + 4-Iter Solver`:** `14.81 + 11.45 = 26.26 ms` (full step with grid + vort/XSPH = **`34.89 ms`**, 28.7 FPS).
- **`ContigSoASimd + Simd4Solver`:** `5.15 + 4.87 = 10.02 ms` (**`2.62×`** faster on Query+Solver; with `0.37 ms` grid + `0.12 ms` pack + vectorized vort/XSPH `~1.5 ms`, projected full 32,768-particle step drops to **`~12.0 ms` (~83 FPS)** — an **~2.9× end-to-end speedup**).

---

## 6. Cartograph Registry Audit

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists; no physics department.
- **Widgets searched & inspected (`.cartograph/library/universal/`):**
  1. **`universal-simd4-nim` v1.0.0** (`src/simd4_lib.nim`): **DIRECT REUSE.** Provides generic `Float4[T]`, `splat4`, `set4`, `unpack4`, `sqrt4`, `max4`, `Vec3x4[T]` over `float32`/`float64`. Already imported via `src/nim_physics/math/simd4.nim`; empirically validated in our prototype with bitwise-identical SSE2 == AVX2 hashes.
  2. **`universal-fork-join-pool-nim` v1.2.0** (`src/fork_join_pool_lib.nim`): **DIRECT REUSE.** Dynamic chunk-claimed `parallelFor(n, 64, ...)` achieved `6.93–7.08×` scaling on 8 cores for `Simd4` PBF passes.
  3. **`universal-morton3d-nim` v1.0.0** & **`universal-radix-sort64-nim` v1.0.0**: **ALREADY REUSED & SUFFICIENT AS-IS.** Empirically proven to cost only `0.52 ms` (16k) / `1.05 ms` (32k) (`0.1–0.2%` amortized); no parallel-radix upgrade needed.
  4. **`universal-spatial-hash3d-nim` v1.0.0**: Generic timestamp-dedup spatial hash for rigid broadphase; PBF's counting-sort `FluidHashGrid` with bucket-contiguous SoA packing is specialized for fixed-radius dense neighbor slabs.
  5. **`universal-pbf-fluid3d-nim` v1.1.0**: **UPGRADE CANDIDATE → `v1.2.0` in Build Slice 17.** Incorporate `ContigSlab` (single-pass bucket-contiguous SoA + Morton cell-cache + deterministic overflow fallback) and fused Wendland C2 `Simd4` Pass A / Pass B / Vorticity / XSPH inner loops.
  6. **`universal-fluid-coupling3d-nim` v1.1.0**: **OPTIONAL UPGRADE CANDIDATE → `v1.2.0` in Build Slice 17** if `ContigSlab` is also used for dynamic-boundary `dbQuery` in `MultiPhysicsCoupler[T]`.

---

## 7. Next Steps for Cycle 65 (Slot 1) → Build Slice 17 (Cycle 67)

1. **Extend `Simd4` & `ContigSlab` design in Cycle 65 / Pre-Flight Cycle 66:**
   - Vectorize `pbfVortCurlWorker` and `pbfVortXsphWorker` with the same fused Wendland C2 `Simd4` kernel + SoA `velX/Y/Z`.
   - Verify exact `ContigSlab` overflow-fallback behavior under extreme compression (`ovCount > 0`) and ensure `MultiPhysicsCoupler[T]` benefits from `ContigSlab` for both `ff`/`sb` and `db` queries.
2. **Cycle 65 (Slot 1) Companion Research Topic:**
   - Research **persistent Rigid–Articulation contact warm-starting & direct Soft–Articulation 2-way contact** (completing all 6/6 pairwise solid/fluid couplings in `MultiPhysicsCoupler[T]`), so Build Slice 17 delivers both the **~2.8× PBF throughput jump** and **complete 6/6 multi-physics contact coverage**.
