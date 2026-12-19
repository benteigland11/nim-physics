# 071 — Build Slice 18 Pre-Flight Specification: Multiphase XPBD-PBF, All-Paradigm Deterministic CFL & Unified `ContigSlab + Simd4` `MultiPhysicsCoupler[T]`

**Cycle:** 70 (Slot 2 — Pre-Flight Specification)  
**Date:** 2026-12-19  
**Feeds:** Cycle 71 (Slot 3 — Build Slice 18)  
**Builds on:** `069-multiphase-pbf-and-deterministic-cfl-substepping.md` (Cycle 68), `070-multiphysics-slab-simd4-multiphase-coupling-and-unified-cfl.md` (Cycle 69), `068-slice17-build-results.md` (Cycle 67)  
**Verified Prototype:** `vault/prototypes/cycle70_slice18_preflight.nim`

---

## 1. Executive Summary

Build Slice 18 delivers three tightly composed Layer 6 upgrades across `src/nim_physics/fluid/pbf_solver.nim` and `src/nim_physics/fluid/multiphysics_world.nim` while preserving **100% backward compatibility with all 18/18 existing test suites**, **`0.00 allocs/step`** on ARC & ORC, and **bitwise-exact determinism** (`serial == T=1,2,4,8`, `SSE2 == AVX2`, `ARC == ORC`):

1. **Multiphase / Variable-Density Volume-Fraction XPBD-PBF (`pbf_solver.nim`):**
   - Adds opt-in multi-material phase definitions (`FluidPhaseDef[T]` with `restDensity`, `xsphViscosity`, `vorticityEps`) plus a symmetric inter-phase cohesion matrix `cohesionMatrix` (Akinci 2013 `evalCohesionC(r, h)`).
   - Replaces mass summation with dimensionless volume-fraction constraint `C_i = max(0, phi_i - 1)` where `phi_i = sum_j V_0 W_ij + sum_b V_b W_ib` and `V_b = psi_b / rho0_ref`, eliminating Solenthaler–Pajarola interface pressure spikes up to 50:1 density ratios.
   - Adds Cleary (1998) harmonic-mean momentum-conserving multiphase XSPH and zero-alloc multiphase Morton permutation (`phaseId`, `pMass`, `pInvMass` alongside `pos`, `vel`, `particleIds`).
   - Keeps a **zero-overhead single-phase fast path** (`isMultiphase == false`) so existing single-phase code and hashes remain untouched.
2. **Deterministic CFL Adaptive Substepping (`pbf_solver.nim` & `multiphysics_world.nim`):**
   - Standalone `PbfFluidSystem[T]`: opt-in `enableCfl` (`default: false`) supporting **Design A (`pcmFrameLevel`, default)** and **Design B (`pcmMidFrame`)** via associative IEEE-754 `maxV2` reduction (`serial == T=1..8` bitwise-exact) and `lastSubsteps` telemetry.
   - Unified `MultiPhysicsCoupler[T]`: **All-Paradigm Frame-Level CFL (Design A+)** scanning fluid `|v|`, rigid `|v| + |w|*R_r`, soft `|v|`, and articulation `|v_lin| + |v_ang|*R_{a,l}` plus `|g|*dt` using cached local bounding radii (0 allocs), catching fast solid plunges on Frame 0 while maintaining uniform `subDt` for contact warm-starting.
3. **Unified `ContigSlab + Simd4` inside `MultiPhysicsCoupler[T]` (`multiphysics_world.nim`):**
   - Extends single-pass `ffSlab` / `sbSlab` / `dbSlab` + bucket-contiguous SoA `dynGrid` + fused $r$-cancelled Wendland C2 `Simd4` workers to unified 4-paradigm Pass A/B (**2.76×–2.98×** coupled speedup at `N = 16,250, T = 8`), supporting both single-phase and multiphase fluid with phase-independent Akinci `V_b = dbPsi[b] * invRho0Ref`.

---

## 2. Live Codebase Audit — 8 Integration Traps Caught & Resolved

Audited live `src/nim_physics/fluid/{pbf_solver,multiphysics_world,kernels,boundary,fluid_coupling,fluid_multiphysics}.nim` and `cg/universal_pbf_fluid3d_nim/src/pbf_fluid3d_lib.nim`:

1. **Trap 1 (`multiphysics_world.nim:931` calls `rebuildFluidGrid` instead of `refreshStaticGridIfDirty`):**
   - Line 931 currently calls `f.staticGrid.rebuildFluidGrid(f.staticBoundaryPos)`, which does **not** populate `f.scratch.sbPosX/Y/Z` or `f.staticGrid.posX/Y/Z` needed by `queryFluidNeighborsSlab` and `Simd4` workers.
   - **Resolution:** Replace lines 930–932 with `f.refreshStaticGridIfDirty()` so static boundary SoA arrays and `staticGrid.posX/Y/Z` are always packed once on first step / boundary change.
2. **Trap 2 (`multiphysics_world.nim` reaction, surface-tension, and boundary-viscosity/adhesion loops read CSR `ffOff/ffIdx` & `dbOff/dbIdx`):**
   - Lines 1126–1157 (solid pressure reaction reduction), 1166–1187 (`surfNormWorker` / `surfTensionWorker`), and 1190–1267 (Monaghan–Cleary boundary viscosity & Akinci adhesion) all iterate CSR offsets (`dbOff/dbIdx` or `ffOff/ffIdx`).
   - **Resolution:** When `useSlabSimd` is active in `stepMultiPhysicsImpl`, iterate `c.dbSlab` (`counts[i]` in `slab[base + k]` + overflow `ovOff[i] ..< ovOff[i+1]`) for the reaction and boundary-visc/adhesion loops, and `f.scratch.ffSlab` (via a clean slab-aware template/worker) for surface tension. Keep the legacy CSR path intact for non-Wendland kernels or `useSlabSimd = false`.
3. **Trap 3 (Multiphase `rho[i]` & `fluidPressureAt` physical units):**
   - In volume-fraction mode, `C_i = phi_i - 1`, where `phi_i` is dimensionless. Downstream consumers (`surfNormWorker`, `surfTensionWorker`, boundary viscosity `rhoi`) expect `f.scratch.rho[i]` in kg/m³.
   - **Resolution:** Store `f.scratch.rho[i] = phi_i * rho0_i` in Pass A. Meanwhile, `fluidPressureAt(f, i, subDt)` equals `-lambda_i / (V_0 * subDt^2)` — because `f.particleMass / f.cfg.restDensity == V_0` is invariant across uniform-spacing phases, the existing formula `-f.cfg.restDensity * f.scratch.lam[i] / (f.particleMass * subDt * subDt)` is **already exact** for every phase (verified `maxPressDiff = 0.000e+00` in `cycle70_slice18_preflight.nim`). Do **not** replace `f.particleMass` with `f.pMass[i]` in `fluidPressureAt`.
4. **Trap 4 (Multiphase boundary viscosity & adhesion per-particle mass/density):**
   - Lines 1195–1250 of `multiphysics_world.nim` use scalar `mi = f.particleMass`, `invM`, and `rho0 = f.cfg.restDensity`.
   - **Resolution:** In multiphase mode, read `mi = f.pMass[i]`, `invMi = f.pInvMass[i]`, `rho0i = f.phases[int(f.phaseId[i])].restDensity` per particle `i` so passivity clamps and adhesion forces respect each phase's exact inertia and density.
5. **Trap 5 (Zero-alloc `c.dbPosX/Y/Z` and `c.dbSlab` sizing when `dbCount` varies):**
   - `c.dbPos` has length `totalDb`, while `dbCount <= totalDb` if a rigid body handle becomes invalid.
   - **Resolution:** Pre-allocate `dbPosX, dbPosY, dbPosZ: seq[T]` and `dbSlab: FluidSlabNeighbors` on `MultiPhysicsCoupler[T]` once alongside `dbPos`; pass `toOpenArray(0, dbCount - 1)` to `rebuildFluidGridSoa(c.dynGrid, ...)` and `queryFluidNeighborsSlab[Parallel]`.
6. **Trap 6 (Zero-alloc cached local bounding radii for All-Paradigm CFL Design A+):**
   - Computing `max ||localPt||` over rigid/articulation boundary clouds every frame wastes cycles.
   - **Resolution:** Cache `rMaxLocalRad: seq[T]` in `registerRigid` and `artLinkMaxRad: seq[seq[T]]` in `registerArt`. For articulation link `l`, `arts[a].v[l]` is in link-local coordinates, so `length(v.lin) + length(v.ang) * artLinkMaxRad[a][l]` is an exact, rotation-invariant, zero-alloc upper bound on boundary sample speed.
7. **Trap 7 (Single-phase backward compatibility & hash invariance):**
   - Existing tests (`test_slice14..17`) construct `PbfFluidSystem` without calling `addFluidPhase`.
   - **Resolution:** Keep `f.isMultiphase = false` by default; only populate `phaseId`, `pMass`, `pInvMass` when phases are added or `addFluidParticle(..., phaseId)` is used. In `fluidStateHash`, hash `phaseId[i]` only when `f.isMultiphase` is true so all existing single-phase hashes stay 100% unchanged.
8. **Trap 8 (`sortParticlesMorton` multiphase permutation & zero allocs):**
   - When `f.isMultiphase` (`f.phaseId.len == n`), `sortParticlesMorton` must permute `phaseId`, `pMass`, and `pInvMass` using pre-allocated `mortonTmpPhaseId`, `mortonTmpMass`, `mortonTmpInvMass` in `PbfScratch[T]` (allocated in `reserveFluidScratch`), guaranteeing `0.00 allocs/step` under `-d:nimAllocStats`.

---

## 3. Verified Pre-Flight Prototype Results (`vault/prototypes/cycle70_slice18_preflight.nim`)

Compiled directly against live `src/nim_physics` with Nim 2.4.4, `-d:release --threads:on --passC:"-ffp-contract=off"` across **SSE2 ARC**, **AVX2 ARC**, **SSE2 ORC**, and `-d:nimAllocStats`:

| Check | `float64` (SSE2 ARC / AVX2 ARC / SSE2 ORC) | `float32` (SSE2 ARC / AVX2 ARC / SSE2 ORC) | Status |
| --- | --- | --- | --- |
| Single-Phase Parity vs live `PbfFluidSystem` (`maxPosDiff`) | `4.996e-16` | `3.686e-07` | **PASS** |
| Single-Phase `fluidPressureAt` Parity (`maxPressDiff`) | `0.000e+00` | `0.000e+00` | **PASS** |
| 2:1 Multiphase + Dynamic Boundary `Slab96` Hash | `23649D75B9F97E02` (identical all 3 builds) | `AB544508A91AFE91` (identical all 3 builds) | **PASS** |
| `Slab96` Bitwise `serial == T1 == T4 == T8` | `true / true / true` | `true / true / true` | **PASS** |
| `Slab96` Steady-State Allocs (`-d:nimAllocStats`) | `(allocCount: 0, deallocCount: 0)` (ARC & ORC) | `(allocCount: 0, deallocCount: 0)` (ARC & ORC) | **PASS** |
| Forced-Overflow `Slab16` (`ov = 425`) Hash & `S == T8` | `F6308B66DBE8D99A` (`true`, identical all 3 builds) | `D027F8AF36E69A1E` (`true`, identical all 3 builds) | **PASS** |

---

## 4. Exact Frozen Module API Specifications for Build Slice 18

### 4.1 `src/nim_physics/fluid/pbf_solver.nim`

```nim
type
  PbfCflMode* = enum
    pcmFrameLevel    ## Design A (default): nSub = clamp(ceil(dt / dtCfl), minSub, maxSub), uniform subDt
    pcmMidFrame      ## Design B (opt-in): dynamic tRem loop recomputing dtCfl before each substep

  FluidPhaseDef*[T: SomeFloat] = object
    restDensity*: T        ## e.g. 1000.0 (water), 500.0 (oil), 5000.0 (heavy liquid)
    xsphViscosity*: T      ## Per-phase XSPH coefficient c_p >= 0
    vorticityEps*: T       ## Per-phase vorticity confinement eps_p >= 0

# PbfConfig[T] additions (100% backward-compatible defaults):
  enableCfl*: bool         ## Default: false
  cflFactor*: T            ## Default: T(0.45)
  cflMinSubsteps*: int     ## Default: 1
  cflMaxSubsteps*: int     ## Default: 16
  cflMode*: PbfCflMode     ## Default: pcmFrameLevel

# PbfScratch[T] additions (pre-allocated in reserveFluidScratch):
  mortonTmpPhaseId*: seq[uint16]
  mortonTmpMass*: seq[T]
  mortonTmpInvMass*: seq[T]
  # Optional cohesion dv scratch (reuses dpX/dpY/dpZ or dp)

# PbfFluidSystem[T] additions:
  isMultiphase*: bool      ## Default: false (zero-overhead single-phase fast path)
  phases*: seq[FluidPhaseDef[T]]
  cohesionMatrix*: seq[T]  ## Flattened P x P symmetric matrix gamma[p * P + q] (empty = disabled)
  phaseId*: seq[uint16]    ## Per-particle phase index (len == pos.len when isMultiphase)
  pMass*: seq[T]           ## Per-particle mass m_i = rho_{0,p} * sp^3
  pInvMass*: seq[T]        ## Per-particle inverse mass w_i = 1 / m_i
  lastSubsteps*: int       ## Number of substeps executed in most recent step/stepParallel
```

**New Public Procs in `pbf_solver.nim`:**
- `proc addFluidPhase*[T: SomeFloat](f: var PbfFluidSystem[T]; def: FluidPhaseDef[T]): uint16`
  - Appends `def` to `f.phases`, sets `f.isMultiphase = true`, backfills existing particles (if any) to phase `0` with `f.cfg.restDensity`, and resizes `cohesionMatrix` (if non-empty) preserving existing entries. Returns the new phase ID.
- `proc setPhaseCohesion*[T: SomeFloat](f: var PbfFluidSystem[T]; p, q: uint16; gamma: T)`
  - Sets symmetric `gamma[p, q] = gamma[q, p] = gamma` (auto-sizing `cohesionMatrix` to `P * P` initialized to `0`).
- `proc addFluidParticle*[T: SomeFloat](f: var PbfFluidSystem[T]; pos: Vec3[T]; vel: Vec3[T]; phase: uint16)`
- `proc addFluidBox*[T: SomeFloat](f: var PbfFluidSystem[T]; minCorner: Vec3[T]; nx, ny, nz: int; phase: uint16; vel: Vec3[T] = zeroVec3[T]())`
- `proc computeCflSubsteps*[T: SomeFloat](f: PbfFluidSystem[T]; dt: T; extraMaxSpeed: T = T(0)): int`
  - Deterministic IEEE-754 `maxV2` reduction across fluid particles + `sqrt(dx * |g|)` / `extraMaxSpeed`, returning `clamp(ceil(dt / dtCfl), cflMinSubsteps, cflMaxSubsteps)`.

**Multiphase Kernels:**
- `simdMultiphasePassAWorker` / `simdMultiphasePassBWorker`: fused $r$-cancelled Wendland C2 `Simd4` workers with volume-fraction `phi_i`, `vol0 = sp^3`, `invM[j]` 4-wide gather in Pass A, and `invM[i]` scaling in Pass B.
- `pbfMultiphasePassAWorker` / `pbfMultiphasePassBWorker`: legacy CSR fallback for non-Wendland kernels or `useSlabSimd = false`.
- `multiphaseVortXsphCohesionWorker`: Cleary (1998) harmonic-mean `c_ij = 2 c_i c_j / (c_i + c_j)` + symmetric `2 m_j / (m_i + m_j)` momentum-conserving XSPH + central Akinci (2013) `-gamma_{p_i, p_j} m_i m_j C(r, H) rHat` cohesion + vorticity confinement.

### 4.2 `src/nim_physics/fluid/multiphysics_world.nim`

```nim
# MultiPhysicsConfig[T] additions (backward-compatible defaults):
  useSlabSimd*: bool       ## Default: true (ContigSlab + Simd4 unified 4-paradigm Pass A/B)
  slabMaxPerParticle*: int32 ## Default: 96

# MultiPhysicsCoupler[T] additions (zero-alloc scratch + telemetry):
  dbPosX*, dbPosY*, dbPosZ*: seq[T]
  dbSlab*: FluidSlabNeighbors
  rMaxLocalRad: seq[T]           ## Cached max ||localPt|| per registered rigid body
  artLinkMaxRad: seq[seq[T]]     ## Cached max ||localPt|| per articulation link
  lastSubsteps*: int             ## Substeps executed in most recent stepMultiPhysics*
```

- **Unified `ContigSlab + Simd4` Path:** Active when `c.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi`. Uses `f.refreshStaticGridIfDirty()`, `rebuildFluidGridSoa(f.fluidGrid, ...)`, `rebuildFluidGridSoa(c.dynGrid, dbPosX, dbPosY, dbPosZ)`, `queryFluidNeighborsSlab[Parallel]` for `ffSlab`, `sbSlab`, `dbSlab`, and `unifiedSlabPassAWorker` / `unifiedSlabPassBWorker` supporting both single-phase and volume-fraction multiphase fluid.
- **All-Paradigm Frame-Level CFL (Design A+):** When `f.cfg.enableCfl` is `true`, `stepMultiPhysicsImpl` computes `vMaxSolid` across registered rigid bodies (`|v| + |w| * rMaxLocalRad[r]`), soft bodies (`max |v_v|`), and articulations (`max (|v_lin| + |v_ang| * artLinkMaxRad[a][l])`), adds `|gravity| * dt`, and picks `nSub = clamp(ceil(dt * vMax / (cflFactor * dx)), cflMinSubsteps, cflMaxSubsteps)` with uniform `subDt = dt / T(nSub)`.

---

## 5. Numerical Invariant Test Plan (`tests/test_slice18_multiphase_cfl_slab.nim`)

All tests run for **both `float32` and `float64`** (plus ARC/ORC Release determinism & `-d:nimAllocStats`):

| Gate | Description | Pass Criterion |
| --- | --- | --- |
| **MP-1** | Zero-g density-contrast interface stability (2:1, 10:1, 50:1) | Volume-fraction `max|v|` finite & bounded (no Solenthaler–Pajarola blowup at 50:1); `f32`/`f64` agreement |
| **MP-2** | 10:1 off-center droplet collision momentum conservation (PBF + Cleary XSPH + Akinci cohesion) | `|dP| < 1e-11` (`f64`), `|dP| < 1e-3` (`f32`) |
| **MP-3** | Rayleigh–Taylor 2:1 turnover (heavy over light under gravity) | Inverted COM: `yCOM_heavy < yCOM_light` after 1.5 s (`f64` & `f32`) |
| **MP-4** | Submerged oil (500) in water (1000) buoyancy | `yCOM_oil > yCOM_water` after 1.25 s (`f64` & `f32`) |
| **MP-5** | Single-phase equivalence (1-phase multiphase vs single-phase `PbfFluidSystem`) | `maxPosDiff < 1e-13` (`f64`), `< 1e-5` (`f32`); `fluidPressureAt` exact |
| **MP-6** | Multiphase Morton sort + `0.00 allocs/step` (`-d:nimAllocStats`) | Permutes `phaseId`/`pMass`/`pInvMass` accurately, `allocCount == 0` steady-state |
| **MP-7** | 2:1 oil–water Archimedes interface stratification in `MultiPhysicsCoupler` | `yHeavy(1500) < yWater < yMed(750) < yOil` (`f64` & `f32`) |
| **MP-8** | 10:1 multiphase fluid–rigid zero-g collision momentum conservation | `|dP| < 1e-11` (`f64`), `|dP| < 1e-3` (`f32`) |
| **CFL-1** | 15 m/s fluid jet wall-impact containment (Design A & Design B) | `0` escaped particles (vs `> 0` tunneling for fixed `substeps = 2`) |
| **CFL-2** | Calm-fluid CFL efficiency | `lastSubsteps <= 2` on hydrostatic calm frames |
| **CFL-3** | Bitwise determinism of CFL substepping (`serial == T=1 == T=4 == T=8`) | Exact 64-bit `fluidStateHash` & identical `lastSubsteps` |
| **CFL-4** | All-Paradigm CFL Design A+ on 12 m/s rigid plunge into quiescent fluid | Frame-0 `lastSubsteps >= 8` and `maxC` reduced `>= 5×` vs fixed/fluid-only |
| **MP-SLAB-1** | Unified 4-paradigm `ContigSlab + Simd4` parity vs legacy CSR | `maxPosDiff < 1e-12` (`f64`), `< 1e-5` (`f32`) across all 4 paradigms |
| **MP-SLAB-2** | Forced-overflow `dbSlab` / `ffSlab` (`maxSlab = 16`) bitwise determinism | Exact `multiPhysicsStateHash` across `serial == T=1 == T=8` and `SSE2 == AVX2` |
| **MP-SLAB-3** | Unified `MultiPhysicsCoupler` `0.00 allocs/step` steady-state | `allocCount == 0` under `-d:nimAllocStats` (ARC & ORC) |
| **REG-1..18** | Full `nimble test` regression | All 18 existing suites + new Suite 19 pass cleanly |

---

## 6. Cartograph Registry Audit & Widget Upgrade Plan

- **Reused as-is:** `universal-simd4-nim`, `universal-morton3d-nim`, `universal-radix-sort64-nim`, `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`, `universal-fluid-coupling3d-nim` (`v1.1.0`).
- **Upgraded in Build Slice 18:** `universal-pbf-fluid3d-nim` **`v1.2.0` → `v1.3.0`**:
  - Add `FluidPhaseDef[T]`, `PbfCflMode`, optional multiphase volume-fraction XPBD-PBF, Cleary momentum-conserving multiphase XSPH, symmetric inter-phase cohesion, zero-alloc multiphase Morton sort, and deterministic CFL adaptive substepping (zero overhead when single-phase).
  - Run `cartograph validate cg/universal_pbf_fluid3d_nim` and `cartograph checkin cg/universal_pbf_fluid3d_nim --reason "v1.3.0: multiphase volume-fraction XPBD-PBF, Cleary XSPH, inter-phase cohesion, and deterministic CFL adaptive substepping"` only after validation passes.
