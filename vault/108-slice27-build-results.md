# 108 — Build Slice 27 Results: Dynamic BVH Radiative View Factors & Thermoelastic SNH Coupling

- **Cycle:** 107 (Slot 3 — Build Slice 27)
- **Date:** 2026-12-20
- **Status:** Complete & verified across all 28 `nimble test` suites (539 `[OK]`, 0 failures), `float64`/`float32`, Debug/Release, `--mm:arc`/`--mm:orc`, `-march=native -ffp-contract=off`, `-d:nimAllocStats` (`(0, 0)` steady-state allocs), and `S == T1 == T4 == T8` multi-threaded determinism.
- **Spec:** `vault/107-slice27-preflight.md` (synthesizing Notes 105 & 106).

---

## 1. Implementation Summary

- **`src/nim_physics/collision/queries.nim`:** Upgraded `raycast` and `sweepAabb` to fixed `array[64]` stack traversal (heap overflow only if depth > 64); added zero-allocation `raycastNoAlloc` (`{.nimcall, gcsafe.}` callback + `ctx: pointer`) and concave-aware `raycastSphereSurface` (exit root $t_+$ when `inwardFacing = true`).
- **`src/nim_physics/fluid/rheology.nim`:** Added `RadiativeEnclosureScratch`, `ensureEnclosureScratch`, `projectSymmetricViewFactorsZeroAlloc`, `buildGrayBodyExchangeMatrixZeroAlloc`, `tsmEntropicRubber`, `evalStiffnessDeriv2`, `ThermalExpansionKind`/`ThermalExpansionModel[T]` (`texNone`, `texIsotropicExp`, `texIsotropicLinear`), `evalThermalStretch`, `evalThermalStretchRate`, `SnhStrainSummary`, `SnhThermoEval`, and `evalSnhThermoO1` (with Mayer compensation).
- **`src/nim_physics/fluid/view_factors.nim` (new, exported by `src/nim_physics.nim`):** Implemented dynamic BVH-accelerated radiative view-factor engine `DynamicRadiativeEnclosure[T]` with 4D QMC samplers (`qskPrng`, `qskHalton4D`, `qskRobertsR4`), Duff ONB cosine-weighted hemisphere sampling (`universal-onb3d-nim`), quad/disc/exterior-sphere/inward-sphere patches, deterministic parallel-over-patches tracing via `ForkJoinPool`, pose-dirty transform caching, and zero-alloc Sinkhorn–Knopp + Gebhart–Oppenheim exchange updates.
- **`src/nim_physics/soft/{constraints,xpbd_simd,xpbd,soft_body,coupling}.nim`:** Plumbed zero-mutation `invThermalStretch: T = T(1)` through `solveStableNeoHookeanCoupled` (scalar), `solveTetChunkWide4` (Wide-4 SIMD), `solveConstraintsOnce`, `solveConstraintsColoredParallel`, `stepSoftBody`, `stepSoftBodyParallel`, `stepSoftWithWorldZeroAlloc`, and `stepSoftWithWorld` with exact `== T(1)` fast path; added centered `float64` `computeSnhStrainSummary[T]` in `soft_body.nim`.
- **`src/nim_physics/fluid/multiphysics_world.nim`:** Fixed `setRadiativeEnclosure` for split-face radiosity (`+=` ambient accumulation, self-pair skip, canonical ascending-pair edge aggregation); added `syncRadiativeEnclosurePoses`, `applyDynamicRadiativeEnclosure`, `ThermoelasticCouplingMode` (`thmDiscreteEnthalpy` vs `thmHelmholtzThermoelastic`), `hasAnyThermalExpansion`, `hasAnySoftThermoelastic`, `syncSoftThermoStrainPrev`, `updateSoftThermoSummaries`, active `invThermalStretch` plumbing in `stepMultiphysicsWorld`, and incremental-difference `float64` Helmholtz residual + Mayer-compensated SPD Jacobian in `applyCoupledThermalImplicitPcg`.

---

## 2. Measured Verification Results (`tests/test_slice27.nim` & Full `nimble test`)

- **Full regression suite:** `nimble test` — **28/28 suites passed (539 `[OK]`, 0 failures)**.

| Gate | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|
| `DVF-1` (C-11, C-14, Spheres, 6-Face Cube, Discs) | `errC11=2.324e-03`, `errC14=1.802e-03`, `rmsCube=2.580e-03`, flat diag `0.0` | `errC11=2.324e-03`, `errC14=1.802e-03`, `rmsCube=2.580e-03`, flat diag `0.0` | **PASS** |
| `DVF-2` (Moving reflective baffle $\varepsilon=0.10$, split-face) | `W12_full=0.000e+00`, `ambAccumErr=0.000e+00` | `W12_full=0.000e+00`, `ambAccumErr=7.451e-09` | **PASS** |
| `DVF-3` (Dynamic-shutter transient in live PCG) | `relFirstLaw=1.194e-16`, `Sgen=645.3158 J/K`, `refreshes=11`, `cacheHits=9` | `relFirstLaw=3.645e-08`, `Sgen=645.3133 J/K`, `refreshes=11`, `cacheHits=9` | **PASS** |
| `THEXP-1` (Free expansion/contraction, scalar == Wide-4 SIMD) | `V=1.349859`, `relErr=3.287e-12`, `hash(scalar)==hash(SIMD)` exact | `V=1.349864`, `relErr=3.383e-06`, `hash(scalar)==hash(SIMD)` exact | **PASS** |
| `THEXP-2` (Clamped-cube thermal stress vs PK1 & $-3K_{\text{SNH}}\alpha_L\Delta T$) | `sigma=-1345.47 Pa`, `relPk1=4.005e-14`, `relLin=5.070e-04` | `sigma=-1345.47 Pa`, `relPk1=2.261e-13`, `relLin=5.070e-04` | **PASS** |
| `KELV-1` (Adiabatic Aluminum stretch cooling) | `dT=-1.08635 K` (Kelvin `-1.08238 K`, `relErr=3.667e-03`), `relFirstLaw=0.000e+00` | `dT=-1.08640 K` (`relErr=3.710e-03`), `relFirstLaw=1.591e-08` | **PASS** |
| `GJ-1` (Entropic rubber stretch heating & contraction) | `dT=+0.11175 K`, `U_el=2.910e-11`, `dL=-0.02030 m`, `relFirstLaw=0.000e+00` | `dT=+0.11176 K`, `U_el/E_el<=1e-6`, `dL=-0.02029 m`, `relFirstLaw=1.900e-08` | **PASS** |
| `THEXP-3` (High-$\eta_{\text{th}}=2.5$ Mayer-comp conduction+rad PCG) | `T_rig=798.17 K`, `T_soft=301.76 K`, `pcgIters=9`, `relFirstLaw=0.000e+00` | `T_rig=798.17 K`, `T_soft=301.76 K`, `pcgIters=3`, `relFirstLaw=9.858e-08` | **PASS** |
| `COUP-27` (Simultaneous BVH baffle + active $F_{\text{th}}(T)$ + Helmholtz PCG) | `W02_closed=0.0`, `W02_open=0.169373`, `V_soft=1.017988`, `relFirstLaw=2.070e-16` | `W02_closed=0.0`, `W02_open=0.169373`, `V_soft=1.017986`, `relFirstLaw=1.115e-08` | **PASS** |
| `REG-1 / ALLOC-1 / DET-1` | `(0, 0)` allocs (ARC & ORC), `S==T1==T4==T8==ARC==ORC==AVX2` hash `0xb966d13904228950` | `(0, 0)` allocs (ARC & ORC), `S==T1==T4==T8==ARC==ORC==AVX2` hash `0x807fdb2236e1f633` | **PASS** |

---

## 3. Cartograph Reuse, Extensions & Extraction

| Widget ID | Version | Action & Scope | Validation / Check-in |
|---|---|---|---|
| `universal-dynamic-bvh3d-nim` | `1.1.0` | Reused for dynamic radiative patch BVH | Existing |
| `universal-onb3d-nim` | `1.0.0` | Reused Duff et al. (2017) branchless ONB in `view_factors.nim` | Existing |
| `universal-fork-join-pool-nim` | `1.0.0` | Reused for deterministic parallel-over-patches tracing | Existing |
| `universal-rheology3d-nim` | `1.7.0 -> 1.8.0` | Added zero-alloc radiative scratch, `tsmEntropicRubber`, `evalStiffnessDeriv2`, `ThermalExpansionModel`, `evalSnhThermoO1` | **Valid** & checked in (advisory warning only on pre-existing `StefanBoltzmannSigma`) |
| `universal-snh-xpbd-nim` | `1.1.0 -> 1.2.0` | Added zero-mutation `invThermalStretch` and centered `float64` `computeSnhStrainSummary` | **Valid** & checked in (0 warnings) |
| `universal-fluid-coupling3d-nim` | `1.9.0 -> 1.10.0` | Added split-face `aggregateRadiativePatches` and Helmholtz `evalFcSnhThermoO1` helpers | **Valid** & checked in (advisory warning only on pre-existing `FcStefanBoltzmannSigma`) |
| `universal-view-factor3d-nim` | `1.0.0` *(new)* | Extracted pure-Nim zero-dep 4D QMC + fixed-stack BVH dynamic view-factor engine (`src/`, `tests/`, `examples/`) | **Valid** & checked in (0 warnings) |

---

## 4. Newly Discovered Open Questions (Next Research Cycle: Cycles 108–111)

1. **Participating-Media Fluid Radiation (Optically-Thin Emission/Absorption & P1 Diffusion) inside PBF/Monolithic Thermal PCG:** Couple fluid absorption/emission coefficient $\kappa_a$ and scattering into the monolithic thermal PCG and dynamic enclosure view factors (Beer–Lambert attenuation along BVH rays + fluid radiative source/sink preserving First-Law energy balance).
2. **Deformable Mesh Radiative Patch Tracking & Thermal Expansion Area Coupling:** Extend `syncRadiativeEnclosurePoses` from centroid rigid-offset patches to live deformed soft-body surface patches (updating patch normals/areas as $\mathbf{F}_{\text{th}}(T)$ expands or bends the soft body) while keeping BVH refit zero-allocation.
3. **Conjugate Boiling / Evaporation Mass Transfer & Buoyancy-Driven Vapor Plumes:** Evaluate phase-change vaporization latent heat sinks, vapor-fraction buoyancy, and Stefan-condition interface mass transfer coupled with heated rigid/soft walls.
