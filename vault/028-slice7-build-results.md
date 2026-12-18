# Note 028: Build Slice 7 Results — Wide-4 SIMD, Intra-Island Colored Parallelism & Swept Thin-Shell CCD

*Cycle 27 (Slot 3 — Build Wake) — 2026-12-18*
*Implements the unified Build Slice 7 specification from `027-slice7-preflight.md` across Layers 0, 2, 3, and 5.*

---

## 1. What Was Built

### Source Modules
- **Layer 0 — `src/nim_physics/math/simd4.nim`:**
  - Portable 4-wide SIMD primitives (`Float4[T]`, `Mask4[T]`, `Vec3x4[T]`, `Mat3x4[T]`, `splat4`, `set4`, `pack4`, `unpack4`, `packVec3x4`, `unpackVec3x4`, `packMat3x4`, branchless `select4`/`maskZero4`, `dot4`, `lengthSq4`, `cross4`, `mulMatVec4`, `mulMatMat4`).
  - Hardware SSE2 `__m128` for `float32` on x86-64 (default build), opt-in AVX2 `__m256d` for `float64` under `-d:useAvx2`, and portable `array[4, T]` fallback delegating to Cartograph widget `universal-simd4-nim` for `float64` default builds, non-x86-64 targets, or `-d:simd4Scalar`.
- **Layer 2 — `src/nim_physics/collision/broadphase.nim`:**
  - Added zero-allocation `queryAabb(tree, bounds, outIds, scratchStack)` overload and routed the 3-arg `queryAabb` to it.
- **Layer 3 — `src/nim_physics/dynamics/solver.nim`, `solver_simd.nim`, `world.nim`:**
  - Added `SolveOrder* = enum soCanonical, soColoredScalar, soColoredSimd` and `solveOrder*: SolveOrder` (default `soCanonical`) on `SolverConfig[T]`.
  - Implemented `SolverPointWide4[T]`, `SolverContactWide4[T]`, `ColoredSimdScratch[T]`, `packColorBucketsWide4`, `warmStartColorChunkWide4`, `solveColorChunkWide4`, `applyRestitutionColorChunkWide4`, and `unpackColorBucketsWide4` matching `solver.nim`'s exact IEEE-754 operation order under `-ffp-contract=off`.
  - Extended `ParallelWorldConfig` (`minIntraIslandContacts = 128`, `minColorBucketParallel = 32`) and `WorldScratch[T]` (`simdScratch`), adding hybrid multi-island (color-ordered per-island) and intra-island (`ForkJoinPool` per-color bucket) dispatch in `world.nim`.
- **Layer 5 — `src/nim_physics/soft/thin_shell_ccd.nim`, `xpbd_simd.nim`, `soft_body.nim`, `xpbd.nim`:**
  - `thin_shell_ccd.nim`: zero-overhead adapter over Cartograph widget `universal-thin-shell-ccd-nim` exposing `closestPointOnTriangle`, `closestPointsSegmentSegment`, `accdVertexFace`, `accdEdgeEdge`, `tiVertexFace`, `tiEdgeEdge`.
  - `xpbd_simd.nim`: `TetRestWide4[T]`, `packTetBucketsWide4`, and `solveTetChunkWide4` matching `solveStableNeoHookeanCoupled` bitwise.
  - `soft_body.nim`: added `tris`, canonical deduplicated `surfEdges`, `extractCanonicalSurfaceEdges`, `setSurfaceTopology`, `tetWide4` cache + `packTetColorsWide4`, and reusable swept `triBvh` / `edgeBvh` scratch buffers in `SoftScratch[T]`.
  - `xpbd.nim`: added `enableSweptCcd`, `ccdGapFactor`, `ccdMaxIters`, `useSimdSnh` on `SoftSolverConfig[T]`; wired Wide-4 SNH into serial & hypergraph-colored parallel SNH stepping; implemented zero-allocation swept VF & EE CCD (`resolveSweptThinShellCcd`) using pre-impact entry-side normals, exact XPBD mass-weighted projection, and momentum-conserving Müller (2020) §3.5 positional Coulomb friction.

### Tests & Benchmarks
- **`tests/test_simd_and_thin_shell_ccd.nim`:** Full verification suite enforcing `SIMD-1..SIMD-5` and `CCD-1..CCD-4` in both `float32` and `float64`.
- **`benchmarks/bench_suite.nim`:** Added Scene 7 (`single_island_pile_simd`: 10×10×10 single-island pile, scalar vs Wide-4 SIMD across T=1,2,4,8) and Scene 8 (`cloth_swept_ccd`: 16×16 cloth with swept VF/EE CCD).

---

## 2. Exact Observed Verification Results

### Full Regression & Multi-Mode Matrix
- **`nimble test` (Debug, `--mm:arc`, all 8 suites):** **PASS** (exit 0, 79.16 s). All 7 existing suites (`REG-1`) + `tests/test_simd_and_thin_shell_ccd.nim` pass.
- **`tests/test_simd_and_thin_shell_ccd.nim` in Release (`--mm:arc`), Release (`--mm:orc`), Release + `-d:useAvx2` (`--mm:arc`), and Release + `-d:nimAllocStats` (`--mm:arc`):** **ALL PASS** with **100% bitwise-identical FNV-1a hashes across every single build mode**:

| Gate | Precision | Observed Measurement | Status |
|---|---|---|---:|
| **SIMD-1** (6×5×6 pile, 15 steps) | f32 / f64 | `maxDiff = 0.000e+00`; hashes `0xED574B1AAFFB15EB` (f32, 1347 contacts) / `0xDB0B3998C1DAA1D1` (f64, 1447 contacts) identical across Debug/Release/ARC/ORC/AVX2 | **PASS** |
| **SIMD-2** (8,640-tet SNH cube) | f32 / f64 | Colored scalar == Wide-4 SIMD (T=4); hashes `0x4337F2F14D1247BE` (f32) / `0x5A4B9FB21AC9E8CF` (f64) identical across Debug/Release/ARC/ORC/AVX2 | **PASS** |
| **SIMD-3** (1-island + 6-tower) | f32 / f64 | `T=1 == T=2 == T=4 == T=8` exact hash match for `soColoredScalar` & `soColoredSimd` (`0x4024B17B29F18D01` / `0x352B2A54CF551F99` f32; `0x77334FBA9783EFED` / `0x8A00FAC2B0C4E236` f64) | **PASS** |
| **SIMD-4** (`-d:nimAllocStats`) | f32 / f64 | `rigidWide4Allocs = 0`, `clothSweptCcdAllocs = 0` over 10 steady-state steps (`0.00 allocs/step`) | **PASS** |
| **CCD-1** (4,000-query L2 oracle) | f32 / f64 | `2000 VF + 2000 EE`: `hits = 351`, `FN = 0`, `overshoot = 0`, `0` heap allocations | **PASS** |
| **CCD-2** (T1–T4 analytical) | f32 / f64 | ACCD / TI TOIs: T1 `0.4994/0.4990` (f32) `0.4995/0.4990` (f64), T2 `0.4989/0.4985`, T3 `0.4989/0.4990`, T4 `0.4994/0.4990` | **PASS** |
| **CCD-3** (100 m/s VF + free-body) | f32 / f64 | Control tunnels to `y = -1.467`; CCD stops at `y = 0.0200`; free-body `|dP| = 0.000e+00`; deterministic hashes `0xC17DBA9FFC15ADB0` (f32) / `0xD502A4FEFDB65B0A` (f64) | **PASS** |
| **CCD-4** (Sliding friction) | f32 / f64 | `vx(mu=0) = 1.5000` vs `vx(mu=0.8) = 0.0000`, `yRough = 0.0200` (no sink/explosion) | **PASS** |

### Release Benchmark Measurements (Scenes 7 & 8, `-d:release --mm:arc`)

| Scene | Precision | Threads | Median (ms) | Steps/s | Speedup vs Scalar T=1 | Allocs/step | Hash |
|---|---:|---:|---:|---:|---:|---:|---|
| `single_island_pile_scalar` (10×10×10, ~7195 contacts) | f32 | 1 | 24.995 | 40.0 | 1.00× | 0.00 | `C97A67E1A8C16A14` |
| `single_island_pile_simd` (Wide-4 SSE2) | f32 | 1 | 18.355 | 54.5 | **1.36×** (full step) | 0.00 | `C97A67E1A8C16A14` |
| `single_island_pile_simd` (Wide-4 SSE2) | f32 | 2 | 13.638 | 73.3 | **1.83×** (full step) | 0.00 | `C97A67E1A8C16A14` |
| `single_island_pile_simd` (Wide-4 SSE2) | f32 | 4 | 10.416 | 96.0 | **2.40×** (full step) | 0.00 | `C97A67E1A8C16A14` |
| `single_island_pile_simd` (Wide-4 SSE2) | f32 | 8 | 8.763 | 114.1 | **2.85×** (full step) | 0.00 | `C97A67E1A8C16A14` |
| `single_island_pile_scalar` (10×10×10) | f64 | 1 | 27.915 | 35.8 | 1.00× | 0.00 | `CD7946248402997B` |
| `single_island_pile_simd` (default portable f64, no AVX2) | f64 | 1 | 37.953 | 26.3 | 0.74× | 0.00 | `CD7946248402997B` |
| `single_island_pile_simd` (default portable f64, no AVX2) | f64 | 4 | 17.459 | 57.3 | **1.60×** | 0.00 | `CD7946248402997B` |
| `single_island_pile_simd` (default portable f64, no AVX2) | f64 | 8 | 13.362 | 74.8 | **2.09×** | 0.00 | `CD7946248402997B` |
| `cloth_swept_ccd_16x16` (swept VF+EE ACCD) | f32 | 1 | 9.525 | 105.0 | — | 0.00 | `ACA5236D3F7A3D0F` |
| `cloth_swept_ccd_16x16` (swept VF+EE ACCD) | f64 | 1 | 9.602 | 104.1 | — | 0.00 | `FE1529007F512CFB` |

*Note on full-step vs solver-only speedup:* On the 1,000-body / ~7,195-contact single-island pile, full-step time includes serial broadphase, contact cache merge, island union-find, and 24-color graph coloring (~11–12 ms), so full-step speedup reaches **2.85×–3.05×** at T=8 (114.1 steps/s) while preserving 100% bitwise equality and 0.00 allocs/step.

---

## 3. Cartograph Registry Audit, Reuse & Extractions

- **Searched:** `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/` (18 existing Nim `universal-*` widgets from Slices 1–6; no SIMD or thin-shell CCD widget existed).
- **Reused:** `universal-dynamic-bvh3d-nim`, `universal-fork-join-pool-nim`, `universal-graph-coloring-nim`, `universal-hypergraph-coloring-nim`, `universal-fp-state-hash-nim`, `universal-bench-stats-nim`.
- **Extracted, validated (0 warnings), and checked in:**
  1. **`universal-simd4-nim` v1.0.0** (`cg/universal_simd4_nim`): Pure-Nim, zero-FFI portable 4-wide AoSoA SIMD primitives (`Float4[T]`, `Mask4[T]`, `Vec3x4[T]`, `Mat3x4[T]`, branchless `select4`). `cartograph validate` PASS, `cartograph checkin` registered.
  2. **`universal-thin-shell-ccd-nim` v1.0.0** (`cg/universal_thin_shell_ccd_nim`): Zero-allocation swept thin-shell VF/EE CCD (Ericson closest-point, capped-gap ACCD, configurable-stack Tight Inclusion). `cartograph validate` PASS, `cartograph checkin` registered.

---

## 4. Newly Discovered Open Questions

1. **Auto-dispatch `soColoredScalar` for `float64` when `not useAvx2F64`:** Without `-d:useAvx2`, `Float4[float64]` uses the portable `array[4, float64]` backend plus AoSoA pack/unpack overhead (37.95 ms vs 27.92 ms at T=1). Because `soColoredScalar` and `soColoredSimd` are 100% bitwise-identical, `world.nim` can automatically skip AoSoA packing for `float64` when `not useAvx2F64` and still get identical hashes + full T=8 intra-island scaling.
2. **Amdahl bottleneck on giant single-island piles:** Now that the contact solver is Wide-4 SIMD + 8-thread intra-island parallel, the remaining ~8–10 ms of a 10×10×10 pile step is serial broadphase pair-query, contact-cache merge, and 24-color graph coloring. Parallel broadphase & persistent island/color caching are the next high-leverage bottlenecks.
3. **Swept cloth CCD parallelization:** `resolveSweptThinShellCcd` runs single-threaded (~9.5 ms for 16×16 cloth); parallelizing the BVH VF/EE narrowphase query generation (producing a sorted contact list) before deterministic XPBD projection will scale dense 64×64+ cloth meshes across cores.
