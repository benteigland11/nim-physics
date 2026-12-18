# 060 — Build Slice 15 Results: 3D Morton Z-Order Locality & Two-Way Fluid–Soft / Fluid–Articulation Coupling

*Cycle 59 (Slot 3 — Build Wake) | Date: 2026-12-18*

## 1. What Was Built

Build Slice 15 completes the **4-paradigm multi-physics loop** (Rigid $\leftrightarrow$ Fluid $\leftrightarrow$ Soft $\leftrightarrow$ Articulation) and brings **3D Morton Z-order spatial locality** to Layer 6 fluids for both `float32` and `float64`:

1. **Part A — 3D Morton Z-Order Locality:**
   - Created & checked in Cartograph widget `universal-morton3d-nim` v1.0.0 (`cg/universal_morton3d_nim/`): pure Nim, zero dependencies, 21-bit unsigned/signed 3D Morton encode/decode (`Lut8` 1 KB lookup fast path + magic-bit inverse + relative-origin cell key for constant-byte radix pass skipping).
   - Added `src/nim_physics/math/morton3d.nim` re-exporting `universal-morton3d-nim`.
   - Integrated periodic Morton particle re-sorting (`PbfConfig.mortonSortInterval`, default `0` for 100% Slice 14 backward compatibility), one-time static-boundary Z-sort (`sortStaticBoundariesMorton`), and optional `particleIds*: seq[int32]` tracking into `src/nim_physics/fluid/pbf_solver.nim`, reusing Cartograph's `universal-radix-sort64-nim` via `src/nim_physics/parallel/radix_sort.nim`.
2. **Part B — Thread-Safe Exact Spatial Inverse Inertia on `Articulation[T]`:**
   - Added `Mat6[T]`, `mulMat6Vec`, `quadFormMat6`, `crossQuadFormMat6`, `queryFullTreeImpulseResponse`, and `precomputeSpatialInvInertia` (computing exact per-link $6 \times 6$ diagonal $K_L$ and optional full $L \times L$ cross-link block matrix $K_{b,a}$ from cached ABA Pass 2 factors) to `src/nim_physics/dynamics/articulation.nim`.
3. **Part C — Multi-Physics Fluid Coupling (`src/nim_physics/fluid/fluid_multiphysics.nim`):**
   - `FluidSoftCoupler[T]`, `buildSoftFluidBinding` (with automatic tetrahedral exterior boundary-face extraction when `sb.tris` is empty, configurable hydrodynamic inset defaulting to `0.5 * particleSpacing` for tet meshes and `0.0` for thin cloth), `registerSoftBody`, `stepFluidWithSoftBodies`, and `stepFluidWithSoftBodiesParallel` (exact shared-vertex generalized inverse mass $S_i$ on stack, canonical ascending-$i$ reaction reduction).
   - `FluidArticulationCoupler[T]`, `registerArticulation` (automatic per-link Akinci sampling from `ArtLinkDef.shape` + `colliderOffset`) + `registerArticulationBinding`, `stepFluidWithArticulations`, and `stepFluidWithArticulationsParallel` (100% read-only parallel Pass A over $K_L$ / $K_{b,a}$, canonical ascending-$i$ spatial impulse reduction + `applyImpulseFullTree`).
   - Exported `morton3d` and `fluid_multiphysics` through `src/nim_physics.nim`.

---

## 2. Measured Verification Results

### 2.1 Full `nimble test` Suite
- **Result:** **16 / 16 test files PASSED** (`exit code 0`), including `tests/test_slice14_pbf_fluid.nim` (all Slice 14 golden hashes preserved unchanged: `FLD-9 f32 pure=0x31077F9021211F25`, `f64 pure=0x72868687503CA28E`) and `tests/test_slice15_multiphysics_morton.nim`.

### 2.2 Slice 15 Invariant Gates (`-d:release --mm:arc` & `--mm:orc`, `--threads:on -d:nimAllocStats --passC:"-ffp-contract=off"`)

All 12 gates passed identically under **both Release ARC and Release ORC** (100% bitwise-identical hashes between ARC and ORC, and across `serial, T = 1, 2, 4, 8`):

| Gate | `float64` Measured | `float32` Measured | Allocs / Step | Status |
|---|---|---|---|---|
| **MRT-1** | 0 mismatches (corners, signed, 5,000 random triples) | 0 mismatches | — | PASS |
| **MRT-2** | `|dP| = 8.092e-17`, `|dL| = 4.443e-16`, `dPsi = 1.364e-12` | `|dP| = 1.908e-06`, `|dL| = 3.725e-09`, `dPsi = 3.510e-04` | — | PASS |
| **MRT-3** | Hash `0x7CF6414198F149A7` (`ser=T1=T2=T4=T8`) | Hash `0x07B10F6820E35585` (`ser=T1=T2=T4=T8`) | **`0.00`** (`ser=0, T4=0`) | PASS |
| **FSC-1/2** | `|dP| = 1.161e-13`, `|dL| = 3.560e-03`, `|v_soft| = 1.5582 m/s` | `|dP| = 1.304e-04`, `|dL| = 3.558e-03`, `|v_soft| = 1.5582 m/s` | — | PASS |
| **FSC-3** | `rho=0.5`: `0.490` (err `1.0 pp`); `rho=0.8`: `0.866` (err `6.6 pp`) | `rho=0.5`: `0.498` (err `0.2 pp`); `rho=0.8`: `0.886` (err `8.6 pp`) | — | PASS |
| **FSC-4** | `deflectX = 1.2507 m`, `|dP| = 9.463e-15`, `|dL| = 1.588e-04` | `deflectX = 1.2507 m`, `|dP| = 1.743e-04`, `|dL| = 1.563e-04` | — | PASS |
| **FSC-5** | Hash `0x6A2D30D1D4668A5A` (`ser=T1=T2=T4=T8`) | Hash `0xA992A5BB45F3400A` (`ser=T1=T2=T4=T8`) | **`0.00`** (`ser=0, T4=0`) | PASS |
| **FAC-1** | `diag = 3.841e-14`, `sym = 3.892e-14`, `cross = 3.841e-14` | `diag = 8.629e-06`, `sym = 3.052e-05`, `cross = 2.180e-05` | — | PASS |
| **FAC-2** | `|dP|/|P0| = 1.318e-04`, `|dL| = 1.681e-02`, `artMoved = 1.2398 m/s` | `|dP|/|P0| = 1.302e-04`, `|dL| = 1.681e-02`, `artMoved = 1.2398 m/s` | — | PASS |
| **FAC-3** | `submerged = 0.373` (in `[0.35, 0.65]`) | `submerged = 0.368` (in `[0.35, 0.65]`) | — | PASS |
| **FAC-4** | Hash `0x5B0E7B527B8ED0C1` (`ser=T1=T2=T4=T8`) | Hash `0x71EE9F3D60F7CAAA` (`ser=T1=T2=T4=T8`) | **`0.00`** (`ser=0, T4=0, T8=0`) | PASS |

---

## 3. Cartograph Widgets Reused, Upgraded & Extracted

| Action | Widget ID | Version | Validation & Checkin Status |
|---|---|---|---|
| **REUSE** | `universal-radix-sort64-nim` | 1.0.0 | Reused in `sortParticlesMorton` & `sortStaticBoundariesMorton` |
| **REUSE** | `universal-fork-join-pool-nim` | 1.2.0 | Reused in parallel CSR & parallel Pass A (`FluidSoftCoupler` & `FluidArticulationCoupler`) |
| **REUSE** | `universal-bench-stats-nim` | 1.0.0 | Reused for `-d:nimAllocStats` zero-allocation audits |
| **EXTRACT** | `universal-morton3d-nim` | 1.0.0 | `cartograph validate` PASS (0 warnings) & checked in to local library |
| **UPGRADE** | `universal-pbf-fluid3d-nim` | 1.0.0 $\rightarrow$ 1.1.0 | Added self-contained optional Morton Z-sort + `particleIds`; `cartograph validate` PASS (0 warnings) & checked in |
| **EXTRACT** | `universal-fluid-coupling3d-nim` | 1.0.0 | Extracted after `FSC-1..5` & `FAC-1..4` passed: self-contained barycentric Akinci deformable sampler, tet boundary extractor, shared-vertex inverse mass, canonical reaction reducer; `cartograph validate` PASS (0 warnings) & checked in |

---

## 4. Implementation Findings & Newly Opened Questions

1. **Tetrahedral `initTetSoftBody` Surface Extraction:** `initTetSoftBody` leaves `sb.tris` empty (unlike `initClothSoftBody`), so `buildSoftFluidBinding` now automatically extracts exterior boundary triangles (faces belonging to exactly one tetrahedron) whenever `sb.tris.len == 0 and sb.tets.len > 0`.
2. **Unified 4-Paradigm Coupled Scene Orchestrator:** Currently Rigid+Fluid (`fluid_coupling.nim`), Soft+Fluid (`fluid_multiphysics.nim`), and Articulation+Fluid (`fluid_multiphysics.nim`) each run their own coupled step. A future slice can unify all four paradigms (Rigid + Soft + Articulation + Fluid) into a single coupled `MultiPhysicsWorld` step with shared dynamic-boundary CSR queries so rigid bodies, soft bodies, and articulations interact simultaneously through the same fluid pressure field.
3. **Large-Scale Morton Cache-Locality Benchmark ($N = 8,192..32,768$):** Add a dedicated Layer 6 turbulent dam-break Morton speedup benchmark to `benchmarks/bench_suite.nim` comparing `mortonSortInterval = 0` vs `8` across `T = 1, 2, 4, 8`.
4. **Hydrodynamic Drag & Added-Mass Models:** PBF pressure coupling captures buoyancy and normal momentum transfer; adding optional tangential fluid-solid drag (Akinci 2012 boundary viscosity term) would give natural settling without external damping on floating soft/articulated chains.
