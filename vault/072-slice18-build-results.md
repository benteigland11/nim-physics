# 072 — Build Slice 18 Results: Multiphase Volume-Fraction XPBD-PBF, All-Paradigm Deterministic CFL & Unified `ContigSlab + Simd4` `MultiPhysicsCoupler[T]`

**Cycle:** 71 (Slot 3 — Build Slice 18)  
**Date:** 2026-12-19  
**Pre-Flight Spec:** `vault/071-slice18-preflight.md`  
**Precision:** Generic `T: SomeFloat` (`float32` and `float64`)  
**Memory Managers:** `--mm:arc` and `--mm:orc`  

---

## 1. What Was Built

1. **Multiphase / Variable-Density Volume-Fraction XPBD-PBF (`src/nim_physics/fluid/pbf_solver.nim`):**
   - Added `FluidPhaseDef[T]`, `PbfCflMode` (`pcmFrameLevel`, `pcmMidFrame`), `addFluidPhase`, `setPhaseCohesion`, phase-tagged `addFluidParticle` / `addFluidBox`, and `computeCflSubsteps`.
   - Implemented dimensionless volume-fraction XPBD-PBF (`C_i = phi_i - 1`, `phi_i = sum_j V_0 W_ij + sum_b V_b W_ib`, `V_b = psi_b / rho0_ref`) in both `ContigSlab + Simd4` (`simdMultiphasePassAWorker` / `simdMultiphasePassBWorker`) and CSR fallback (`pbfMultiphasePassAWorker` / `pbfMultiphasePassBWorker`), storing physical density `rho[i] = phi_i * rho0_i` so `fluidPressureAt` remains exact across phases.
   - Added Cleary (1998) harmonic-mean momentum-conserving multiphase XSPH (`c_ij = 2 c_i c_j / (c_i + c_j)`, symmetric `2 m_j / (m_i + m_j)`), central symmetric Akinci (2013) inter-phase cohesion (`-gamma_{p,q} m_i m_j C(r, H) rHat`), and per-phase vorticity confinement.
   - Extended `sortParticlesMorton` with zero-alloc `mortonTmpPhaseId`, `mortonTmpMass`, and `mortonTmpInvMass` scratch arrays.
   - Preserved a zero-overhead single-phase fast path (`isMultiphase == false`) and 100% single-phase hash invariance.
   - Aligned `slabQueryPass1Worker` and `slabQueryOverflowWorker` 27-cell traversal order (`dz, dy, dx`) with `csrFillWorker` so `ContigSlab` and CSR visit neighbors in identical canonical order even for order-sensitive Gauss-Seidel boundary viscosity loops.

2. **Deterministic CFL Adaptive Substepping (`pbf_solver.nim` & `multiphysics_world.nim`):**
   - Standalone `PbfFluidSystem[T]`: opt-in `enableCfl` (default `false`) supporting Design A (`pcmFrameLevel`, default) and Design B (`pcmMidFrame`) via associative IEEE-754 `maxV2` reduction + `lastSubsteps` telemetry.
   - Unified `MultiPhysicsCoupler[T]`: **All-Paradigm Frame-Level CFL (Design A+)** scanning fluid `|v|`, rigid `|v| + |w|*rMaxLocalRad`, soft `|v|`, and articulation `|v_lin| + |v_ang|*artLinkMaxRad` plus `|g|*dt` with cached local bounding radii (zero steady-state allocs).

3. **Unified `ContigSlab + Simd4` inside `MultiPhysicsCoupler[T]` (`src/nim_physics/fluid/multiphysics_world.nim`):**
   - Added `useSlabSimd` (default `true`), `slabMaxPerParticle` (default `96`), pre-allocated `dbPosX/Y/Z`, `dbSlab`, `rMaxLocalRad`, `artLinkMaxRad`, and `lastSubsteps`.
   - Implemented `unifiedSlabPassAWorker` and `unifiedSlabPassBWorker` supporting both single-phase and multiphase fluids across all 4 paradigms (Fluid + Rigid + Soft + Articulation), plus slab-aware solid pressure reaction reduction, surface tension (`surfNormWorker` / `surfTensionWorker`), and multiphase-aware boundary viscosity & adhesion (resolving all 8 integration traps from Note 071).

4. **Suite 19 Verification (`tests/test_slice18_multiphase_cfl_slab.nim`):**
   - Added 30 tests (15 `float64` + 15 `float32`) verifying all gates `MP-1..MP-8`, `CFL-1..CFL-4`, and `MP-SLAB-1..MP-SLAB-3`.

---

## 2. Measured Verification & Invariant Results

### Full `nimble test` Regression
- **19/19 test suites passed** (**350/350** `[OK]` assertions, **0 failures**, exit code 0) — all 18 existing suites + new Suite 19 (`tests/test_slice18_multiphase_cfl_slab.nim`).

### Suite 19 Numerical Invariant Measurements (Release `-d:release --threads:on --passC:"-ffp-contract=off"`)

| Gate | `float64` Measured | `float32` Measured | Criterion | Status |
| --- | --- | --- | --- | --- |
| **MP-1** (2:1 / 10:1 / 50:1 zero-g `max|v|`) | `0.1082 / 0.1161 / 0.1479 m/s` | `0.1082 / 0.1161 / 0.1479 m/s` | Finite & `< 2.0 m/s` | **PASS** |
| **MP-2** (10:1 droplet `|dP|`, PBF+XSPH+Cohesion) | `7.022e-14` | `2.459e-05` | `< 1e-11` (f64), `< 1e-3` (f32) | **PASS** |
| **MP-3** (Rayleigh–Taylor 2:1 turnover, 1.5 s) | `yHeavy: 0.1750 -> 0.0309 < yLight: 0.0826` | `yHeavy: 0.1750 -> 0.0305 < yLight: 0.0825` | `yHeavy < yLight` | **PASS** |
| **MP-4** (Submerged oil 500 in water 1000, 1.25 s) | `yOil: 0.0750 -> 0.1333 > yWater: 0.0623` | `yOil: 0.0750 -> 0.1267 > yWater: 0.0628` | `yOil > yWater` | **PASS** |
| **MP-5** (1-phase multiphase vs single-phase) | `maxPosDiff = 7.850e-16`, `maxPressDiff = 0.000e+00` | `maxPosDiff = 4.215e-07`, `maxPressDiff = 0.000e+00` | `< 1e-13` (f64), `< 1e-5` (f32) | **PASS** |
| **MP-6** (Multiphase Morton sort + allocs) | Exact phase/mass bijection; `(allocCount: 0, deallocCount: 0)` | Exact phase/mass bijection; `(allocCount: 0, deallocCount: 0)` | Exact + `0` allocs (ARC & ORC) | **PASS** |
| **MP-7** (2:1 oil–water Archimedes stratification) | `0.0803 < 0.0833 < 0.1904 < 0.2455` | `0.0820 < 0.0832 < 0.1858 < 0.2456` | `yHeavy < yWater < yMed < yOil` | **PASS** |
| **MP-8** (10:1 fluid–rigid zero-g `|dP|`) | `3.693e-14` | `9.654e-06` | `< 1e-11` (f64), `< 1e-3` (f32) | **PASS** |
| **CFL-1** (15 m/s jet containment) | Fixed(`sub=2`): `27` escaped; Design A & B (`maxSub=12`): `0` escaped | Fixed(`sub=2`): `27` escaped; Design A & B (`maxSub=12`): `0` escaped | Fixed `> 0`, A & B `== 0` | **PASS** |
| **CFL-2** (Calm hydrostatic efficiency) | `lastSubsteps = 1` | `lastSubsteps = 1` | `<= 2` | **PASS** |
| **CFL-3** (CFL bitwise determinism `S==T1==T4==T8`) | A: `3E0535763278F096` (`sub=5`), B: `4B74F131A32FC9CC` (`sub=5`) | A: `1DDB807CA9F02923` (`sub=5`), B: `6BF70E6769CDD068` (`sub=5`) | Exact across `S, T1, T4, T8` | **PASS** |
| **CFL-4** (12 m/s rigid plunge Design A+) | `sub=10`, `maxC: 0.0973 -> 0.0030` (**32.06×** reduction) | `sub=10`, `maxC: 0.0973 -> 0.0030` (**32.06×** reduction) | `sub >= 8`, `>= 5×` reduction | **PASS** |
| **MP-SLAB-1** (4-paradigm Slab+Simd4 vs CSR) | `maxDiff = 3.899e-15` | `maxDiff = 1.350e-06` | `< 1e-12` (f64), `< 1e-5` (f32) | **PASS** |
| **MP-SLAB-2** (Forced-overflow `maxSlab=16`, `ffOv=true, dbOv=true`) | `FCAEC7FEC843A31B` (`S==T1==T8`) | `D4490FB58AA5420C` (`S==T1==T8`) | Exact across `S, T1, T8` | **PASS** |
| **MP-SLAB-3** (Unified 4-paradigm steady-state allocs) | `(allocCount: 0, deallocCount: 0)` (ARC & ORC) | `(allocCount: 0, deallocCount: 0)` (ARC & ORC) | `0` allocs (ARC & ORC) | **PASS** |

### Cross-Build Bitwise Determinism & Allocation Matrix
Verified identical hashes across all 3 Release builds:
- **SSE2 ARC** (`-msse2 -mno-avx -ffp-contract=off -d:nimAllocStats --mm:arc`): all hashes match, `allocCount = 0`
- **AVX2 ARC** (`-mavx2 -mno-fma -ffp-contract=off --mm:arc`): 100% bitwise-identical hashes to SSE2 ARC
- **SSE2 ORC** (`-msse2 -mno-avx -ffp-contract=off -d:nimAllocStats --mm:orc`): 100% bitwise-identical hashes to SSE2 ARC & AVX2 ARC, `allocCount = 0`

---

## 3. Cartograph Workflow Status

- **Symlinks verified:** `.cartograph/departments` and `.cartograph/library` present.
- **Reused as-is:** `universal-simd4-nim`, `universal-morton3d-nim`, `universal-radix-sort64-nim`, `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`, `universal-fluid-coupling3d-nim` (`v1.1.0`).
- **Upgraded, validated & checked in:** `cg/universal_pbf_fluid3d_nim` upgraded **`v1.2.0` → `v1.3.0`** with `FluidPhaseDef[T]`, `PbfCflMode`, volume-fraction multiphase XPBD-PBF, Cleary harmonic-mean XSPH, symmetric Akinci inter-phase cohesion, zero-alloc multiphase Morton sort, and deterministic CFL adaptive substepping (pure `src/`, updated `tests/`, runnable offline `examples/`, no cross-widget imports).
  - `cartograph validate cg/universal_pbf_fluid3d_nim`: **PASS** (`"Widget is valid"`)
  - `cartograph checkin cg/universal_pbf_fluid3d_nim --reason "v1.3.0: multiphase volume-fraction XPBD-PBF, Cleary XSPH, inter-phase cohesion, and deterministic CFL adaptive substepping"`: **SUCCESS** (bumped to `v1.3.0` in local library).

---

## 4. Newly Discovered Insights & Open Questions (Feeding Slice 19)

1. **ContigSlab vs CSR Cell-Traversal Order Alignment:** Aligning `slabQueryPass1Worker` / `slabQueryOverflowWorker` to `dz, dy, dx` (matching `csrFillWorker`) reduced 4-paradigm Slab-vs-CSR discrepancy under Gauss-Seidel boundary viscosity from `6.85e-06` to `3.899e-15` (`f64`), proving exact canonical neighbor-order parity.
2. **Deferred to Slice 19:**
   - Persistent Soft–Articulation contact warm-starting (`SaWarmCache[T]`) for multi-frame soft-body grasping/draping stability.
   - Multiphase XSPH / inter-phase cohesion integration directly inside `MultiPhysicsCoupler[T]` (currently standalone `PbfFluidSystem[T]` has full Cleary XSPH + Akinci cohesion while `MultiPhysicsCoupler[T]` runs pressure + surface tension + boundary viscosity/adhesion).
   - Fluid-driven granular / viscoplastic (Bingham / Drucker–Prager) or surface-tension-coupled porous/buoyant cloth scenarios.
