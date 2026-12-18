# 021 — Reproducible Physics Benchmark Suite & ARC/ORC Allocation Audit

**Cycle:** 20 (Slot 0 — Research, synthesis, and vault building toward Build Slice 6)  
**Date:** 2026-12-17  
**Focus:** Designing a statistically rigorous, deterministic `benchmarks/` suite for `nim-physics` across Layers 1–5 (`float32` vs `float64`, `--mm:arc` vs `--mm:orc`), and empirically auditing real frame times and per-step heap allocations on Nim 2.4.4 + GCC 14.2.0.

---

## 1. Cartograph Discovery & Widget Inventory

Before designing the benchmark harness or writing any code, we audited `.cartograph/` (already linked in `/workspace/nim-physics/.cartograph/`):

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists — no physics or benchmarking department.
- **Library (`.cartograph/library/universal/`):** 15 validated Nim widgets currently exist, all extracted from Build Slices 1–5: `universal-aabb3d-nim`, `universal-cloth-bending-nim`, `universal-contact-manifold3d-nim`, `universal-dynamic-bvh3d-nim`, `universal-fp-state-hash-nim`, `universal-gen-arena-nim`, `universal-gjk-epa3d-nim`, `universal-graph-coloring-nim`, `universal-onb3d-nim`, `universal-quat3d-nim`, `universal-rigid-rotation-nim`, `universal-snh-xpbd-nim`, `universal-spatial-hash3d-nim`, `universal-symplectic-integrators-nim`, `universal-union-find-nim`.
- **Search result:** Zero benchmarking, timing, or non-parametric statistics widgets exist in `.cartograph/library/`.
- **Reuse & Extraction Plan for Build Slice 6:**
  - **Reuse:** `universal-fp-state-hash-nim` (already installed in `cg/universal_fp_state_hash_nim`) as every benchmark scene's end-of-run bitwise determinism verifier AND dead-code-elimination (DCE) sink.
  - **Extract:** `universal-bench-stats-nim` — a portable, zero-dependency Nim benchmarking & non-parametric statistics widget (`median`, `IQR`, `MAD`, `p95`, `p99`, `steps/sec`, warmup/measured runner, Nim 2.4 `-d:nimAllocStats` parser, CSV/Markdown table output).

---

## 2. Literature Synthesis: Rigorous Physics Benchmarking

1. **Jolt Physics `PerformanceTest` (Rouwe, `Docs/PerformanceTest.md`):**
   - Standardizes scenes that stress distinct subsystems: `Pyramid` (large contact island & solver), `ConvexVsMesh` (mixed narrowphase), `Ragdoll` / `RagdollSinglePile` (articulated joints & multi-island scaling).
   - Provides `-no_sleep` (so sleeping doesn't mask solver throughput), `-repeat=N`, `-f` (per-frame CSV for tail-latency analysis), and **`-validate_hash=<hash>`** (hashing all body transforms at end-of-run so every benchmark run doubles as a determinism regression check).
2. **Hoefler & Belli (2015), *"Scientific Benchmarking of Parallel Computing Systems: Twelve Ways to Tell the Masses When Reporting Performance Results"* (SC '15, DOI: 10.1145/2807591.2807644):**
   - Never report arithmetic mean ± standard deviation alone for timing distributions; OS jitter and periodic algorithmic bursts (e.g. BVH fat-AABB refits) produce strongly skewed or bimodal distributions.
   - Always report **non-parametric summaries**: median, interquartile range (IQR = p75 - p25), and upper tail percentiles (p95, p99), alongside sample count `N` and warmup count.
   - Never mix instrumentation overhead (such as atomic allocation counters) into timed runs; measure timing and allocation counts in separate passes or binaries.
3. **Georges, Buytaert & Eeckhout (2007), *"Statistically Rigorous Java Performance Evaluation"* (OOPSLA '07):**
   - Separate warmup iterations (cache & allocator steady-state) from measured iterations, and prevent compiler dead-code elimination by consuming final simulation state into an observable checksum/hash.

---

## 3. Empirical Baseline Measurements (Nim 2.4.4 + GCC 14.2.0)

**Hardware:** 8-core Intel Xeon (8 cores × 1 thread, L1d 48 KiB/core, L2 2 MiB/core, L3 320 MiB shared, AVX2/FMA/AVX-512).  
**Compiler:** Nim 2.4.4 [Linux: amd64] + GCC 14.2.0 (`-d:release`, `-ffp-contract=off` from `config.nims`).  
**Runs:**
- **ARC + `-d:nimAllocStats`:** `nim c -r -d:release -d:nimAllocStats --mm:arc`
- **ORC (clean timing):** `nim c -r -d:release --mm:orc`

| Scene | Prec | ARC+AllocStats med (ms) | IQR (ms) | p95 (ms) | Allocs/step | ORC clean med (ms) | State Hash (FNV-1a 64-bit) | ARC == ORC? |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | :---: |
| `Pyramid-10` (55 boxes, no sleep) | f32 | 0.173 | 0.000 | 0.180 | **282.0** | 0.172 | `9736D05B819AE190` | Exact |
| `Pyramid-10` (55 boxes, no sleep) | f64 | 0.164 | 0.000 | 0.169 | **180.0** | 0.164 | `431F9A9EA861EEC4` | Exact |
| `Pyramid-15` (120 boxes, no sleep) | f32 | 0.366 | 0.001 | 0.372 | **547.0** | 0.365 | `980FFBFE6F0CCC0F` | Exact |
| `Pyramid-15` (120 boxes, no sleep) | f64 | 0.412 | 0.003 | 0.419 | **370.0** | 0.410 | `550DDCF6D32FD1EE` | Exact |
| `BVH-1024` (update + queryPairs) | f32 | 0.695 | 0.498 | 1.794 | 2.0 | 0.683 | `000000000000F3D7` | Exact |
| `BVH-1024` (update + queryPairs) | f64 | 0.632 | 0.510 | 1.898 | 2.0 | 0.617 | `000000000000F2A9` | Exact |
| `BVH-4096` (update + queryPairs) | f32 | 5.385 | 5.313 | 12.154 | 2.0 | 5.262 | `0000000000038401` | Exact |
| `BVH-4096` (update + queryPairs) | f64 | 4.879 | 4.621 | 10.555 | 2.0 | 4.817 | `0000000000038F9E` | Exact |
| `SoftCube-n3` (135 tets, SNH, 8×2) | f32 | 0.166 | 0.001 | 0.172 | 3.0 | 0.166 | `26D40458CE6D8DA6` | Exact |
| `SoftCube-n3` (135 tets, SNH, 8×2) | f64 | 0.146 | 0.001 | 0.150 | 3.0 | 0.146 | `B530B1F6B0F9DCB0` | Exact |
| `SoftCube-n5` (625 tets, SNH, 8×2) | f32 | 0.760 | 0.005 | 0.765 | 3.0 | 0.760 | `45BBF5EBA64747A7` | Exact |
| `SoftCube-n5` (625 tets, SNH, 8×2) | f64 | 0.670 | 0.002 | 0.676 | 3.0 | 0.670 | `3D5BD0D18851AE21` | Exact |
| `Cloth-16x16+SH` (289v, dihedral+SH) | f32 | 1.666 | 0.034 | 1.692 | 7.0 | 1.663 | `D0775E548F1519E2` | Exact |
| `Cloth-16x16+SH` (289v, dihedral+SH) | f64 | 1.621 | 0.041 | 1.649 | 7.0 | 1.628 | `309D46A964D88AC9` | Exact |
| `Cloth-24x24+SH` (625v, dihedral+SH) | f32 | 3.893 | 0.088 | 3.918 | 7.0 | 3.861 | `0BF31D586D475ADE` | Exact |
| `Cloth-24x24+SH` (625v, dihedral+SH) | f64 | 3.756 | 0.089 | 3.799 | 7.0 | 3.778 | `9EFBEE74FF2F8374` | Exact |
| `Fields-Y4-1000` (Yoshida4 × 1000) | f32 | 0.151 | 0.000 | 0.157 | **2000.0** | 0.133 | `839B34F05E9D4242` | Exact |
| `Fields-Y4-1000` (Yoshida4 × 1000) | f64 | 0.155 | 0.000 | 0.156 | **2000.0** | 0.139 | `A2B01785E13E73CA` | Exact |

*(Note: For `BVH-*`, the hash column records cumulative overlapping pair count across measured frames rather than position FNV-1a.)*

---

## 4. Six Key Empirical Findings & Root Causes

### Finding 1: `stepParticleYoshida4` allocates 2 heap blocks per particle (`2,000 allocs/step`)
In `src/nim_physics/fields/fields.nim:199-205`:
```nim
proc stepParticleYoshida4*[T: SomeFloat](state: var ParticleState[T]; field: CompositeConservativeField[T]; dt: T) =
  let f = field                                                          # (1) deep-copies field.fields seq!
  stepYoshida4(state, proc (pos: Vec3[T]): Vec3[T] = evalAccel(f, pos), dt) # (2) heap-allocates closure env!
```
- **Impact:** 2,000 heap allocations/deallocations per step for 1,000 particles. Eliminating the seq copy + closure (via a direct non-closure generic/template Yoshida4 overload or `stepParticlesYoshida4` batch proc) reduces this to **0 allocs/step**.

### Finding 2: `PhysicsWorld.step` allocates `180-547` heap blocks per frame
Root causes verified directly in `src/nim_physics/dynamics/world.nim`:
1. **Per-frame BVH rebuild (`world.nim:275`):** `var frameBvh = initDynamicBvh[T](max(16, nBodies * 2))` allocates and inserts all `N` bodies from scratch every single step instead of incrementally updating `w.bvh`.
2. **Speculative-contact closures (`world.nim:177-179`):** `collideWithSpeculative` creates two `{.closure.}` `SupportFn[T]` procs (`suppA`, `suppB`) for every non-overlapping broadphase pair, allocating 2 heap closure environments per pair.
3. **Per-frame scratch seqs (`world.nim:274, 295-297, 358-361`):** `pairs`, `contacts`, `islandEdges`, `colorEdges`, plus `buildIslands` and `colorConstraints` allocate fresh `seq`s every step.
- **Fix path:** Store reusable scratch buffers on `PhysicsWorld[T]`, update `w.bvh` incrementally, and add a zero-closure `gjkClosestShapes(sA, xfA, sB, xfB)` helper. Target: **0 steady-state allocs/step** after warmup.

### Finding 3: `stepSoftBody` allocates `3-7` heap blocks per frame
Verified in `src/nim_physics/soft/xpbd.nim:105-118`:
- `penAccum`, `penNormal`, `penMu` are allocated via `newSeq` every step (`3 allocs/step` on `SoftCube`).
- `shGrid = initSpatialHash3D[T](...)` allocates 4 internal seqs every step when `enableSelfCollision = true` (`+4 = 7 allocs/step` on `Cloth+SH`).
- **Fix path:** Store reusable scratch workspace (`SoftScratch[T]` or fields on `SoftBody[T]`) so steady-state `stepSoftBody` achieves **0 allocs/step**.

### Finding 4: Scalar `float64` is 3.6%-13.7% faster than `float32` on SoftCube, Cloth, and BVH
- `SoftCube-n5`: `0.670 ms` (f64) vs `0.760 ms` (f32) — **f64 is 13.4% faster**.
- `SoftCube-n3`: `0.146 ms` (f64) vs `0.166 ms` (f32) — **f64 is 13.7% faster**.
- `BVH-4096`: `4.879 ms` (f64) vs `5.385 ms` (f32) — **f64 is 10.4% faster**.
- **Cause:** On x86-64 scalar SSE2, `addss/mulss` and `addsd/mulsd` have identical latency/throughput, while any `float64` intermediate or `std/math` double-precision call (`sqrt`, `atan2`) in the `float32` path emits `cvtss2sd` / `cvtsd2ss` conversion instructions. (True `float32` speedups require explicit SIMD lane packing, as previously confirmed in Note 009.)

### Finding 5: Synchronized BVH fat-AABB refit waves cause bimodal frame times
- `BVH-4096` shows `med = 5.385 ms`, `IQR = 5.313 ms`, `p95 = 12.154 ms` because bodies initialized on frame 0 with similar speeds cross their fat-AABB margins together in periodic waves.
- **Benchmark design rule:** Both `BVH` scenes should include a staggered-phase warmup AND report `median / IQR / p95 / p99` so refit spikes are visible rather than hidden behind an arithmetic mean.

### Finding 6: Nim 2.4.4 `system.AllocStats` quirk & instrumentation separation
- In `/home/box/.local/nim/lib/system/memalloc.nim:67-70`, `AllocStats` is exported as a type with subtraction (`-`), but its fields `allocCount` and `deallocCount` are **unexported**.
- To read exact heap allocation counts portably in Nim 2.4.4 under `-d:nimAllocStats`, parse `$(getAllocStats() - s0)` (format `(allocCount: N, deallocCount: M)`).
- Because `-d:nimAllocStats` uses `atomicInc` on every heap allocation, it added `+0.016-0.018 ms` (+13%) to `Fields-Y4-1000` (2,000 allocs/step). Therefore, **timing runs MUST compile without `-d:nimAllocStats`**, and allocation auditing MUST run as a separate `--alloc-audit` binary/pass.
- **Determinism:** All 18/18 benchmark scenarios produced **bit-for-bit identical 64-bit FNV-1a state hashes** between `--mm:arc` and `--mm:orc`.

---

## 5. Proposed `benchmarks/` Suite Architecture (Target: Build Slice 6)

```
benchmarks/
  bench_harness.nim     # Thin wrapper re-exporting cg/universal_bench_stats_nim + CLI flags
  bench_suite.nim       # Unified CLI runner for all 6 standard scenes
```

**Nimble tasks:** `nimble bench` (clean `-d:release --mm:arc` timing) and `nimble bench_allocs` (`-d:release -d:nimAllocStats --mm:arc` allocation audit).

**Standard Scenes (all parameterized over `T: SomeFloat` for `f32` & `f64`):**
1. `rigid_pyramid` — 10-layer (55b) and 15-layer (120b) box pyramids, `timeBeforeSleep = 1e9`, 4 substeps × 2 vel iters.
2. `rigid_ragdoll_islands` — 8 independent 6-body articulated chains (joints + multi-island scaling; prepares directly for Cycle 21 parallel island benchmarking).
3. `bvh_scaling` — Dynamic AABB Tree update + `queryPairs` at `N = 256, 1024, 4096`.
4. `soft_snh_cube` — Coupled 2×2 Block SNH tetrahedral cube (`n=3` 135 tets, `n=5` 625 tets), 8 substeps × 2 contact passes.
5. `cloth_self_collision` — `16×16` and `24×24` cloth grids with signed-`atan2` dihedral bending + `SpatialHash3D` self-collision.
6. `fields_yoshida4` — 1,000 particles integrated with 4th-order symplectic Yoshida under composite conservative fields.

**CLI flags:** `--scene=<name|all>`, `--prec=<f32|f64|both>`, `--warmup=<int>`, `--frames=<int>`, `--csv=<path>`, `--validate-hashes`.
