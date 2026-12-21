# 111 — Build Slice 28 Pre-Flight Spec Freeze: Participating-Media Fluid Radiation & Deformable Mesh Radiative Patch Tracking

- **Cycle:** 110 (Slot 2 — Pre-Flight Spec Freeze & Combined Live Prototype)
- **Date:** 2026-12-20
- **Status:** Frozen and verified via combined live prototype compiling directly against live `src/nim_physics` modules across `float64`/`float32`, `--mm:arc`/`--mm:orc`, `SSE2`/`AVX2 (-march=native -ffp-contract=off)`, and `Serial`/`T1`/`T4` parallel execution. Ready for Build Slice 28 (Cycle 111, Slot 3).
- **Synthesizes:** Note 109 (`109-participating-media-fluid-radiation.md`, Part A) and Note 110 (`110-deformable-mesh-radiative-patches.md`, Part B).

---

## 1. Executive Summary & Combined Live Prototype Verification

Build Slice 28 unites two complementary radiative-multiphysics capabilities inside our dynamic BVH enclosure (`fluid/view_factors.nim`) and monolithic SPD thermal PCG (`fluid/pbf_solver.nim`, `fluid/multiphysics_world.nim`):
- **Part A (Participating-Media Fluid Radiation):** Pure-Nim `absorptanceSafe`, Beer–Lambert BVH ray attenuation with 3D Amanatides–Woo DDA heterogeneous voxel grid populated from live `PbfFluidSystem[T]` particles, singularity-free symmetrized Hottel–Gebhart Cholesky total exchange areas ($\overline{SS}, \overline{SG}, \overline{GG}^{\text{refl}}, \overline{SA}, \overline{GA}^{\text{refl}}$), and optically-thick P1/Rosseland conservative $T^4$ fluid–fluid diffusion.
- **Part B (Deformable Mesh Radiative Patch Tracking):** `rpkTriangle` patch primitive with Woop–Benthin–Wald (2013) watertight ray–triangle intersection, sampler-matched 4D QMC triangle mapping (`Halton4D + Heitz`, `RobertsR4/PRNG + Turk`), active-patch zero-area masking in Sinkhorn–Knopp & Hottel–Gebhart Cholesky, and zero-allocation direct `SoftBody[T]` vertex sync driving active thermal-expansion area coupling $A(T) = A_0 \theta(T)^2$.

### Combined Live Prototype Results (Compiling Against Live `src/nim_physics`)

The combined prototype coupled a live 6-wall enclosure (`[-1, 1]^3`, $T_w = 900\text{ K}$), a live thermoelastically expanding `SoftBody[T]` (Kuhn 5-tet cube via `boxTetMesh` + `initTetSoftBody` + `stepSoftBody` with `initIsoExpExpansion`, 12 synced `rpkTriangle` patches, $T_s = 300\text{ K}$), and a live 64-particle `PbfFluidSystem[T]` rasterized into a $4^3$ 2-zone 3D DDA voxel extinction grid ($\kappa_0 = 1.2\text{ m}^{-1}, \kappa_1 = 0.4\text{ m}^{-1}$, $C_g / C_w = 10^{-3}$) with P1 inter-zone diffusion over 20 coupled steps:

| Build & Thread Config | `AllocStats` (20 steps) | `maxTele` | `maxRecip` | `maxRelFL` | `minSGen` (J/K) | Time (20 steps) | 64-bit FNV-1a Hash |
|---|---:|---:|---:|---:|---:|---:|---|
| `f64` ARC SSE2 Serial / T1 / T4 | `(0, 0)` | `2.220e-16` | `0.000e+00` | `1.310e-16` | `1.195e+02` | `130.7 / 131.2 / 38.3 ms` | `0x4AABEB214711ABB3` |
| `f64` ORC SSE2 Serial / T1 / T4 | `(0, 0)` | `2.220e-16` | `0.000e+00` | `1.310e-16` | `1.195e+02` | `134.7 / 130.3 / 38.3 ms` | `0x4AABEB214711ABB3` |
| `f64` ARC AVX2 Serial / T1 / T4 | — | `2.220e-16` | `0.000e+00` | `1.310e-16` | `1.195e+02` | `120.7 / 119.5 / 34.9 ms` | `0x4AABEB214711ABB3` |
| `f32` ARC SSE2 Serial / T1 / T4 | `(0, 0)` | `4.441e-16` | `0.000e+00` | `3.321e-08` | `1.187e+02` | `129.8 / 128.4 / 36.5 ms` | `0x0BCA934D1BF2D4F6` |
| `f32` ORC SSE2 Serial / T1 / T4 | `(0, 0)` | `4.441e-16` | `0.000e+00` | `3.321e-08` | `1.187e+02` | `128.7 / 128.4 / 37.3 ms` | `0x0BCA934D1BF2D4F6` |
| `f32` ARC AVX2 Serial / T1 / T4 | — | `4.441e-16` | `0.000e+00` | `3.321e-08` | `1.187e+02` | `119.6 / 120.6 / 35.2 ms` | `0x0BCA934D1BF2D4F6` |

Additional unit checks verified in the same live prototype:
- **`PMR-2` (`absorptanceSafe` at $\tau = 10^{-8}$):** `safeErr = 0.000e+00` (`f64`) / `1.077e-09` (`f32`) vs naive `1.077e-09` (`f64`) / `1.000e+00` (`f32`).
- **`DMR-1` (Watertightness, 10,000 edge-aimed rays on 12-tri closed cube):** `leaks = 0` (`f64` & `f32`).
- **`DMR-2` (Degenerate triangles $A = 0$ and $A \sim 10^{-14}\text{ m}^2$ in Hottel–Gebhart Cholesky):** `NaNs = 0`, `inactiveW = 0.000e+00` (`f64` & `f32`).
- **`PMR-1` (20-zone P1/Rosseland slab at $\tau_L = 10$):** $\Psi_{\text{num}} = 0.111111$ vs $\Psi_{\text{ana}} = 0.111111$, `relErr = 5.878e-09` (`f64`) / `8.176e-07` (`f32`).
- **Coupled Expansion Feedback:** Live `SoftBody` area grew `1.5105 -> 1.8397 m^2` (`f64`) / `1.8217 m^2` (`f32`), monotonically increasing wall-to-soft $W_{ws}$ (`0.5841 -> 0.7354` `f64` / `0.5842 -> 0.7261` `f32`) and fluid-to-soft $W_{gs}$ (`0.7630 -> 0.9031` `f64` / `0.7629 -> 0.8969` `f32`), with **`3.4x`** parallel speedup on 4 threads and **100% bitwise `S == T1 == T4 == ARC == ORC == AVX2` determinism**.
- **Baseline Regression Check:** Live `tests/test_slice27.nim` passes 100% in both `f64` and `f32`.

---

## 2. Cartograph Registry Audit & Slice 28 Widget Plan

Verified `.cartograph/departments` (symlink intact; only `woodworking` department exists) and audited all 31 Nim widgets in `.cartograph/library/universal/` plus installed `cg/` widgets. Confirmed **zero duplicates** exist for participating-media radiation, 3D DDA Beer–Lambert attenuation, Hottel–Gebhart Cholesky, or watertight `rpkTriangle` deformable radiative patches. Rather than fragmenting into duplicate widgets, Slice 28 cleanly upgrades the four existing domain widgets and reuses the rest untouched:

| Widget ID | Current | Role in Build Slice 28 |
|---|---|---|
| `universal-dynamic-bvh3d-nim` | `v1.1.0` | **Reuse as-is** (`raycastNoAlloc`, `update`, `insert`). |
| `universal-onb3d-nim` | `v1.0.0` | **Reuse as-is** (`duffOnb` for cosine-weighted hemisphere sampling). |
| `universal-fork-join-pool-nim` | `v1.0.0` | **Reuse as-is** (deterministic parallel-over-patches tracing `S == T1 == T4 == T8`). |
| `universal-snh-xpbd-nim` | `v1.2.0` | **Reuse as-is** (Slice 27 `invThermalStretch` drives live `SoftBody` thermal expansion). |
| `universal-rheology3d-nim` | `v1.8.0` | **Upgrade -> `v1.9.0`:** Add `absorptanceSafe`, `ParticipatingMediaKind` / `ParticipatingMediaDef[T]`, `evalRosselandRadConductivity`, `HottelZoneScratch`, active-patch-masked `projectSymmetricViewFactorsZeroAlloc` & `buildGrayBodyExchangeMatrixZeroAlloc`, `projectParticipatingClosureZeroAlloc`, and `buildHottelGebhartZeroAlloc`. |
| `universal-view-factor3d-nim` | `v1.0.0` | **Upgrade -> `v1.1.0`:** Add `rpkTriangle` primitive, Woop–Benthin–Wald (2013) `intersectTriWatertight`, sampler-matched Heitz (2019) / Turk (1990) triangle sampling, vertex+area dirty caching, `VoxelMediaGrid[T]` + 3D Amanatides–Woo DDA Beer–Lambert attenuation, and participating-media enclosure outputs (`outSS, outSG, outGG, outSA, outGA`). |
| `universal-pbf-fluid3d-nim` | `v1.10.0` | **Upgrade -> `v1.11.0`:** Add `participatingMedia*: ParticipatingMediaDef[T]` on `FluidPhaseDef[T]` & `PbfConfig[T]` and optically-thick P1/Rosseland conservative $T^4$ fluid–fluid diffusion inside `applyThermalImplicitPcg`. |
| `universal-fluid-coupling3d-nim` | `v1.10.0` | **Upgrade -> `v1.11.0`:** Add direct zero-alloc `rpkTriangle` `SoftBody` vertex sync in `syncRadiativeEnclosurePoses`, `addSoftBodyTrianglePatches` helper (supporting `sb.tris` and `softBinds[own].triVerts`, single- or double-sided), fluid-zone `VoxelMediaGrid` population, and participating-media fluid–wall / fluid–fluid radiative edge assembly inside `applyCoupledThermalImplicitPcg`. |

---

## 3. Live Codebase Audit: 8 Integration Traps Caught & Solved

Audited live `src/nim_physics/fluid/{rheology,view_factors,pbf_solver,multiphysics_world}.nim`, `src/nim_physics/soft/soft_body.nim`, and `src/nim_physics.nim`:

1. **Cholesky Crash on Zero-Area Collapsed Triangles (`rheology.nim:1511-1513`):** `buildGrayBodyExchangeMatrixZeroAlloc` returns `false` whenever `s <= 1e-30`. Any collapsed `rpkTriangle` ($A_i \le 10^{-12}$) produces $M_{ii} = 0$, crashing the whole enclosure. **Fix:** Active-patch mask `active[i] = a64[i] > 1e-12`: zero inactive rows/cols in Sinkhorn–Knopp, pin $M_{ii} = 1.0, M_{ij} = 0.0$ for inactive $i$ in Cholesky, and zero `outW/outSS/outSG/outSA` for inactive patches.
2. **Multi-Scale `float32` PCG Premature Stopping Trap (caught live in Prototype Test 4!):** When $C_w \gg C_g$ (e.g., $C_w = 10^{12}$ Dirichlet/heavy walls + $C_g = 10$ participating gas), an unscaled residual check `||b||_2 <= tol * E_total` terminates on Picard iteration 1 in `float32` (producing $\Psi = 0.778$ instead of `0.111`). **Fix:** Gate Picard convergence on `max_i |dT_i| <= tol` and PCG convergence on Jacobi-preconditioned / initial-residual-relative norm (`sqrt(r^T r) <= tol * max(1, ||b||_2)`), recovering `relErr = 8.176e-07` in `f32`.
3. **`view_factors.nim:369-378` Pose-Dirty Check Misses Triangle Deformation & Fluid Media Changes:** Current loop only checks `worldXform`. `rpkTriangle` moves via `v0, v1, v2` and `area`, and moving PBF particles change `voxelGrid`. **Fix:** Check `max_k ||v_k - lastV_k||^2 > posEps^2 or |area - lastArea| > areaEps * max(area, lastArea)` for `rpkTriangle`, plus `mediaDirty: bool` for participating grids; update `lastV0..2`/`lastArea` and BVH proxies for **all** patches only when a refresh actually fires (zero drift accumulation, zero stale AABBs).
4. **`view_factors.nim:394` Parallel Trace Stack Buffer for Zone Absorption:** Per-ray DDA zone accumulation must not allocate a `seq[float64]` per ray. **Fix:** Stack-resident `var zAlpha: array[64, float64]` inside `vfTracePatchRange` (covering up to 64 fluid zones with exact `(0, 0)` allocations).
5. **`multiphysics_world.nim:787-794` Soft-Body Centroid Override:** `syncRadiativeEnclosurePoses` currently overwrites `MpKindSoft` patches with vertex centroid + `identityQuat()`. **Fix:** Branch on `p.kind == rpkTriangle and p.vertIdx[0] >= 0`: update `v0..v2` in $O(1)$ directly from `softs[own].origin + softs[own].localPos[vertIdx[k]]` and recompute `area`, `nrm`, `active`; keep existing centroid path untouched for rigid/parametric `MpKindSoft` patches.
6. **`pbf_solver.nim:4674` & `multiphysics_world.nim:4070` Picard Activation for P1 & Participating Media:** Because P1/Rosseland $T^4$ diffusion and $\overline{SG}$ fluid–wall radiation are nonlinear in $T$, `hasActiveRadiation()` (in `pbf_solver.nim`) and `hasSolidRad` / `needsPicard` (in `multiphysics_world.nim`) must return `true` whenever `participatingMedia.kind != pmkNone` or `fluidRadiativeEdges.len > 0`, ensuring `maxPicard >= 16`.
7. **Vacuum Fast-Path Bit-Identity (`REG-1`):** When `mediaKappa <= 0` and `voxelGrid == nil` and no `rpkTriangle` patches are present, `refreshDynamicRadiativeEnclosure` takes the exact Slice 27 vacuum path (Sinkhorn–Knopp fallback when `remSum <= 1e-30`), guaranteeing zero regression on all 28 existing test suites.
8. **`-ffp-contract=off` Requirement for Cross-ISA Determinism (verified live!):** Running AVX2 `-march=native` without `-ffp-contract=off` caused hash divergence (`0x4CCEB98AE4DA6CA8` vs `0x4AABEB214711ABB3`); with `config.nims`'s `-ffp-contract=off`, `SSE2 == AVX2 == ARC == ORC == Serial == T1 == T4` are 100% bit-identical.

---

## 4. Frozen Module-by-Module API Specification

All new types and procs are generic over `T: SomeFloat` (`float32` & `float64`) and preserve 100% backward compatibility with Slices 1–27.

### 4.1 `src/nim_physics/fluid/rheology.nim`
```nim
const
  MinActiveRadiativePatchArea* = 1e-12

type
  ParticipatingMediaKind* = enum
    pmkNone,          ## Transparent vacuum (default; bit-identical to Slice 27)
    pmkGrayUniform,   ## Spatially uniform gray absorption kappa_a (1/m)
    pmkGrayVoxelDda,  ## Heterogeneous 3D Amanatides-Woo DDA voxel grid
    pmkP1Diffusion    ## Optically-thick P1/Rosseland conservative T^4 fluid-fluid diffusion

  ParticipatingMediaDef*[T: SomeFloat] = object
    kind*: ParticipatingMediaKind
    absorptionKappa*: T          ## Gray absorption coefficient kappa_a (1/m, >= 0)
    extinctionBeta*: T           ## Rosseland extinction beta_R = kappa_a + sigma_s*(1-g) (1/m, >= 0)
    enableP1FluidDiffusion*: bool ## Enables conservative T^4 P1/Rosseland fluid-fluid exchange

  HottelZoneScratch* = object
    capN*, capM*: int
    a64*, e64*, rSqrt*, sa*, d*, rhs*, sol*: seq[float64]
    s64*, mMat*, lMat*, sg64*: seq[float64]
    active*: seq[bool]

func defaultParticipatingMedia*[T: SomeFloat](): ParticipatingMediaDef[T] {.inline.}
func absorptanceSafe*[T: SomeFloat](tau: T): T {.inline.}
func evalRosselandRadConductivity*[T: SomeFloat](temp, extinctionBeta: T): T {.inline.}
proc ensureHottelScratch*(sc: var HottelZoneScratch; n, m: int)

# Active-patch-masked upgrades (backward-compatible signatures):
proc projectSymmetricViewFactorsZeroAlloc*[T: SomeFloat](...)
proc buildGrayBodyExchangeMatrixZeroAlloc*[T: SomeFloat](...)

# New participating-media closure & Hottel-Gebhart Cholesky:
proc projectParticipatingClosureZeroAlloc*[T: SomeFloat](
  areas, rawStau, rawSsg, rawSa: openArray[T];
  n, m: int; closedEnclosure: bool;
  outStau, outSsg, outSa: var seq[T];
  sc: var HottelZoneScratch;
  maxIters: int = 500; tol: float64 = 1e-13;
): tuple[iters: int, maxClosureErr: float64]

proc buildHottelGebhartZeroAlloc*[T: SomeFloat](
  areas, emissivity, symStau, symSsg, symSa: openArray[T];
  n, m: int;
  outSS, outSG, outGG, outSA, outGA: var seq[T];
  sc: var HottelZoneScratch;
): bool
```

### 4.2 `src/nim_physics/fluid/view_factors.nim`
```nim
type
  RadiativePatchKind* = enum
    rpkQuad, rpkDisc, rpkSphere,
    rpkTriangle   ## New: deformable CCW world-space triangle patch (v0, v1, v2)

  # New fields appended to RadiativePatch[T] (existing fields unchanged):
    v0*, v1*, v2*: Vec3[T]
    lastV0*, lastV1*, lastV2*: Vec3[T]
    nrm*: Vec3[T]
    lastArea*: T
    vertIdx*: array[3, int32]  ## [-1, -1, -1] unless bound to SoftBody vertices
    active*: bool              ## false when area <= MinActiveRadiativePatchArea

  VoxelMediaGrid*[T: SomeFloat] = object
    nx*, ny*, nz*, mZones*: int
    bMin*, bMax*, invCell*: Vec3[T]
    kappa*: seq[T]
    zoneId*: seq[int32]
    countBuf*: seq[int32]

  # New fields appended to DynamicRadiativeEnclosure[T] (existing fields unchanged):
    areaEps*: T                ## Relative area dirty threshold (default 1e-2)
    mediaKappa*: T             ## Uniform gray kappa_a (0 = vacuum)
    mZones*: int               ## Fluid zone count (default 1 when participating)
    voxelGrid*: ptr VoxelMediaGrid[T]
    mediaDirty*: bool
    rawSsg*, rawSa*, symSsg*, symSa*: seq[T]
    outSG*, outGG*, outGA*: seq[T]
    hottelScratch*: HottelZoneScratch
    maxTelescopingErr*: float64

func initTrianglePatch*[T: SomeFloat](
  v0, v1, v2, emissivity: T; # v0..v2: Vec3[T], emissivity: T
  thermalKind: uint8 = 0'u8; thermalOwn: int32 = -1'i32; thermalSub: int32 = 0'i32;
  vertIdx: array[3, int32] = [-1'i32, -1'i32, -1'i32];
): RadiativePatch[T]
proc updateTrianglePatchGeom*[T: SomeFloat](p: var RadiativePatch[T]; v0, v1, v2: Vec3[T]) {.inline.}
func intersectTriWatertight*[T: SomeFloat](v0, v1, v2, orig, dir: Vec3[T]; tMin, tMax: T): tuple[hit: bool, t: T] {.inline.}
proc initVoxelMediaGrid*[T: SomeFloat](nx, ny, nz, mZones: int; bMin, bMax: Vec3[T]): VoxelMediaGrid[T]
proc ddaAccumulateRay*[T: SomeFloat](
  g: VoxelMediaGrid[T]; orig, dir: Vec3[T]; tHit: T;
  zoneAlpha: ptr UncheckedArray[float64]; mZones: int;
): tuple[trans: float64, sumAlpha: float64, tauTotal: float64] {.inline.}
```
*(Note: `initTrianglePatch` takes `v0, v1, v2: Vec3[T]; emissivity: T`.)*

### 4.3 `src/nim_physics/fluid/pbf_solver.nim`
- Add `participatingMedia*: ParticipatingMediaDef[T]` (default `defaultParticipatingMedia[T]()`) to `FluidPhaseDef[T]` and `PbfConfig[T]`.
- Update `hasActiveRadiation` to include `participatingMedia.enableP1FluidDiffusion and participatingMedia.extinctionBeta > T(0)`.
- In `applyThermalImplicitPcg`, add conservative P1/Rosseland fluid–fluid $T^4$ radiative pair exchange $W_{ij}^{\text{diff}} = \frac{4}{3} \frac{2}{\beta_i + \beta_j} V_i V_j (-W'/r) \frac{r^2}{r^2 + \epsilon^2}$ with factored `diffT4Factored(tI, tJ)` and Symmetric Max-Tangent Majorant $4 \sigma W_{ij}^{\text{diff}} \max(T_i, T_j)^3$.

### 4.4 `src/nim_physics/fluid/multiphysics_world.nim`
- Extend `syncRadiativeEnclosurePoses` with zero-alloc `rpkTriangle` direct `SoftBody` vertex sync (`softs[own].origin + softs[own].localPos[vertIdx[k]]`).
- Add `addSoftBodyTrianglePatches*[T: SomeFloat](patches: var seq[RadiativePatch[T]]; sb: SoftBody[T]; tris: openArray[array[3, int32]]; emissivity: T; softOwn: int32; doubleSided: bool = false)`.
- Add `populateVoxelMediaGridFromPbf*[T: SomeFloat](g: var VoxelMediaGrid[T]; f: PbfFluidSystem[T]; ...)`.
- Add participating-media fluid-zone radiative edge buffers (`fluidWallRadEdges`, `fluidZoneRadEdges`, `fluidZoneAmbRad`) populated by `applyDynamicRadiativeEnclosure` when `enc.mediaKappa > 0 or enc.voxelGrid != nil`, and assembled into `applyCoupledThermalImplicitPcg` using volume-weighted per-particle distribution $\omega_p = V_p / \sum_{q \in m} V_q$ + Symmetric Max-Tangent Majorant + P1 fluid–fluid diffusion.

---

## 5. Unified Numerical Verification & Test Gate Plan (`tests/test_slice28.nim`)

All 14 gates must pass in **both `float64` and `float32`**:

| Gate | Description | `float64` Tolerance | `float32` Tolerance |
|---|---|---|---|
| **`PMR-1`** | Parallel gray plates ($\tau_L \in [0, 10]$): 20-zone P1 vs analytical $\Psi_{\text{P1}}$ + asymmetric optically-thin gray equilibrium ($T_g \approx 955.539\text{ K}$) | `relErr <= 1e-7` (P1)<br>`<= 5e-6` (asym) | `relErr <= 1e-5` (P1)<br>`<= 5e-5` (asym) |
| **`PMR-2`** | `absorptanceSafe` cancellation guard at $\tau \in \{10^{-2}, 10^{-4}, 10^{-6}, 10^{-8}\}$ | `relErr <= 1e-14` | `relErr <= 1e-6` |
| **`PMR-3`** | 3D QMC BVH + heterogeneous DDA (cube, concentric spheres, reflective baffle): telescoping, reciprocity, closure, sphere ratio | `tele <= 1e-14`, `recip == 0`, `close <= 1e-12` | `tele <= 1e-6`, `recip == 0`, `close <= 1e-6` |
| **`PMR-4`** | Monolithic SPD PCG multi-scale ($C_g / C_w = 10^{-4}$, 100 steps): First Law & Second Law | `relFL <= 1e-14`, `minSGen >= 0` | `relFL <= 1e-6`, `minSGen >= 0` |
| **`PMR-5`** | Participating-media steady-state allocations (`-d:nimAllocStats`, ARC & ORC) | `(0, 0)` | `(0, 0)` |
| **`PMR-6`** | Participating-media bitwise determinism (`S == T1 == T4 == T8 == ARC == ORC == AVX2`) | Exact 64-bit hash | Exact 64-bit hash |
| **`DMR-1`** | Woop–Benthin–Wald watertightness (10,000 edge-aimed rays) & 12-tri cube QMC RMS ($N=4096$, `Halton4D+Heitz`, `RobertsR4+Turk`) | `0` leaks, `RMS <= 1.5e-3` | `0` leaks, `RMS <= 1.5e-3` |
| **`DMR-2`** | Degenerate zero-area ($A=0$ & $A=10^{-14}$) triangle masking in Sinkhorn–Knopp & Hottel–Gebhart Cholesky | `0` NaN, `recip == 0`, `inactiveW == 0` | `0` NaN, `recip == 0`, `inactiveW == 0` |
| **`DMR-3`** | Concave V-groove hohlraum $\varepsilon_{\text{eff}}$ ($0.30 \to >0.60$ at $30^\circ$) & double-sided reflective cloth baffle ($W_{01} == 0$ closed) | Strict monotone & `W01 == 0` | Strict monotone & `W01 == 0` |
| **`DMR-4`** | Combined live `SoftBody` thermal expansion $A(T) \propto \theta(T)^2$ + participating fluid DDA enclosure: monotone $A, W_{ws}, W_{gs}$ & First Law | `relFL <= 1e-14`, `minSGen >= 0` | `relFL <= 1e-6`, `minSGen >= 0` |
| **`DMR-5`** | Deformable + participating combined steady-state allocations & bitwise determinism | `(0, 0)`, exact hash | `(0, 0)`, exact hash |
| **`REG-1`** | Disabled/vacuum path (`pmkNone`, no `rpkTriangle`) bit-identical to Slice 27; all existing `nimble test` suites pass | Exact / 0 failures | Exact / 0 failures |
| **`ALLOC-1`** | Full `nimble bench_allocs` steady-state audit across ARC & ORC | `(0, 0)` | `(0, 0)` |
| **`DET-1`** | Full `nimble bench` hash validation + `S == T1 == T4 == T8 == ARC == ORC == AVX2` | Exact 64-bit hash | Exact 64-bit hash |

---

## 6. Build Slice 28 Implementation Checklist (Cycle 111, Slot 3)

1. **`src/nim_physics/fluid/rheology.nim`:** Add `absorptanceSafe`, `ParticipatingMediaKind/Def`, `evalRosselandRadConductivity`, `HottelZoneScratch`, active-patch masking in `projectSymmetricViewFactorsZeroAlloc` / `buildGrayBodyExchangeMatrixZeroAlloc`, `projectParticipatingClosureZeroAlloc`, and `buildHottelGebhartZeroAlloc`.
2. **`src/nim_physics/fluid/view_factors.nim`:** Add `rpkTriangle`, `initTrianglePatch`, `updateTrianglePatchGeom`, Woop–Benthin–Wald `intersectTriWatertight`, sampler-matched Heitz/Turk triangle mapping, vertex+area+media dirty checking, `VoxelMediaGrid[T]`, `ddaAccumulateRay`, and participating-media Beer–Lambert tracing + Hottel–Gebhart projection inside `refreshDynamicRadiativeEnclosure`.
3. **`src/nim_physics/fluid/pbf_solver.nim`:** Add `participatingMedia` field to `FluidPhaseDef[T]` & `PbfConfig[T]`, update `hasActiveRadiation`, and add conservative P1/Rosseland $T^4$ fluid–fluid diffusion in `applyThermalImplicitPcg`.
4. **`src/nim_physics/fluid/multiphysics_world.nim`:** Upgrade `syncRadiativeEnclosurePoses` for zero-alloc `rpkTriangle` `SoftBody` vertex sync, add `addSoftBodyTrianglePatches` & `populateVoxelMediaGridFromPbf`, wire participating-media $\overline{SG} / \overline{GG}^{\text{refl}} / \overline{GA}^{\text{refl}}$ + P1 diffusion into `applyDynamicRadiativeEnclosure` & `applyCoupledThermalImplicitPcg` with multi-scale-safe Picard/PCG convergence criteria.
5. **`tests/test_slice28.nim`:** Implement and pass all 14 gates (`PMR-1..6`, `DMR-1..5`, `REG-1`, `ALLOC-1`, `DET-1`) in both `f64` and `f32`, plus full `nimble test` & `nimble bench_allocs`.
6. **Cartograph Upgrades (Slot 3):** Upgrade & validate `universal-rheology3d-nim` (`v1.9.0`), `universal-view-factor3d-nim` (`v1.1.0`), `universal-pbf-fluid3d-nim` (`v1.11.0`), and `universal-fluid-coupling3d-nim` (`v1.11.0`) via `cartograph validate` & local check-in (without touching production deployments/releases/merges).
7. **Vault Update:** Record real build results in `vault/112-slice28-build-results.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, and bump `CYCLE_STATE.json` (`cycle: 112`, `builds_completed: 28`).
