# 067 — Build Slice 17 Pre-Flight Specification: ContigSlab + Simd4 PBF Acceleration, Persistent Rigid–Articulation Warm-Starting & 6/6 Soft–Articulation Coupling

**Cycle:** 66 (Slot 2 — Pre-Flight Specification)  
**Date:** 2026-12-18  
**Feeds:** Cycle 67 (Slot 3 — Build Slice 17)  
**Builds on:** `065-pbf-single-pass-neighbor-search-and-simd4-vectorization.md` (Cycle 64), `066-solid-articulation-warmstart-soft-art-coupling-and-pbf-vort-simd4.md` (Cycle 65), `064-slice16-build-results.md` (Cycle 63)  
**Verified Prototype:** `vault/prototypes/cycle66_slice17_preflight.nim`

---

## 1. Executive Summary

Build Slice 17 lands two high-impact upgrades across Layer 6 (`fluid/pbf_solver.nim` and `fluid/multiphysics_world.nim`) while maintaining **100% backward compatibility**, **`0.00 allocs/step`** on ARC & ORC, and **bitwise-exact determinism** (`serial == T=1,2,4,8`, `SSE2 == AVX2`, `ARC == ORC`):

1. **Single-Pass `ContigSlab` Neighbor Search + Fused $r$-Cancelled Wendland C2 `Simd4` PBF Pipeline (`pbf_solver.nim`):**
   - Adds bucket-contiguous SoA coordinates (`posX, posY, posZ`) to `FluidHashGrid[T]` (`rebuildFluidGridSoa`) and a fixed-stride `FluidSlabNeighbors` (`ContigSlab`) representation with Morton cell-cache, empty-bucket skip, 4-wide `Simd4` distance filtering, and a deterministic 2nd-pass CSR overflow fallback.
   - Adds fused $r$-cancelled Wendland C2 `Simd4` workers for Pass A (density + $\lambda$), Pass B ($\Delta \mathbf{p}$), Vorticity Curl, and Vorticity Confinement + XSPH — covering **both** fluid–fluid (`ffSlab`) and static-boundary (`sbSlab`) neighbors.
   - Enabled by default (`PbfConfig.useSlabSimd = true`, `slabMaxPerParticle = 96`) when `kernelKind == fkWendlandC2` and `solverMode == psmJacobi`; legacy `queryFluidNeighbors` / CSR path remains intact for `fluid_coupling.nim`, `fluid_multiphysics.nim`, `multiphysics_world.nim`, non-Wendland kernels, and Gauss-Seidel mode.
2. **Persistent Rigid–Articulation Contact Warm-Starting + Direct Soft–Articulation 2-Way Contact (`multiphysics_world.nim`):**
   - Completes **all 6/6 pairwise couplings** in `MultiPhysicsCoupler[T]` (`Fluid–Rigid`, `Fluid–Soft`, `Fluid–Art`, `Rigid–Soft`, `Rigid–Art`, `Soft–Art`).
   - Adds double-buffered `RaWarmCache[T]` (`featureId` + local-point fallback, Duff ONB tangent reprojection via `duffOnb`, bounce guard `vn0 < -rigidArtRestitutionThresh`), cutting quadruped standing tilt **17.8×** at `iters=4, ws=0.95`.
   - Adds `resolveSoftArtContacts` using `testVertexVsShape` + Featherstone `K_L` + Duff ONB Coulomb friction + mass-weighted positional pushback, plus AABB broadphase pre-filtering (`computeAabb` + `overlaps`) in both `resolveRigidArtContacts` and `resolveSoftArtContacts`.

---

## 2. Live Codebase Audit — 7 Integration Traps Caught & Resolved

Audited `src/nim_physics/fluid/{pbf_solver,kernels,boundary,fluid_coupling,fluid_multiphysics,multiphysics_world}.nim`, `src/nim_physics/math/simd4.nim`, `src/nim_physics/dynamics/{articulation,contact_cache}.nim`, `src/nim_physics/soft/coupling.nim`, and `tests/test_slice{14,15,16}_*.nim`:

1. **Trap 1 (`test_slice14_pbf_fluid.nim` `FLD-5` reads `f.scratch.ffOff`/`ffIdx` directly after `f.step`):**
   - Line 334 of `tests/test_slice14_pbf_fluid.nim` loops `f.scratch.ffOff[i] ..< f.scratch.ffOff[i + 1]` after `f.step(dt)` to measure final enstrophy. If `stepImpl` uses `ffSlab` without populating `ffOff`/`ffIdx`, `FLD-5` would read 0 neighbors and fail.
   - **Resolution:** Export a unified `iterator fluidNeighbors*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): int32` (iterating `ffSlab` + overflow when `ffSlab.active`, else `ffOff`/`ffIdx`) and update `FLD-5` in `test_slice14_pbf_fluid.nim` to use `for j in f.fluidNeighbors(i):`.
2. **Trap 2 (Shared `FluidHashGrid[T]` across 4 fluid modules):**
   - `fluid_coupling.nim`, `fluid_multiphysics.nim`, and `multiphysics_world.nim` all use `FluidHashGrid[T]` + `queryFluidNeighbors[Parallel]`.
   - **Resolution:** Keep `rebuildFluidGrid` and `queryFluidNeighbors[Parallel]` 100% unchanged; add `posX*, posY*, posZ*: seq[T]` to `FluidHashGrid[T]` populated only by `rebuildFluidGridSoa`, plus `queryFluidNeighborsSlab[Parallel]`.
3. **Trap 3 (`sbSlab` static boundary SoA packing & zero-alloc `reserveFluidScratch`):**
   - Static boundary coordinates (`sbPosX/Y/Z`) are packed once inside `refreshStaticGridIfDirty` (when `staticGridDirty` is true), not every substep.
   - `reserveFluidScratch` pre-allocates `ffSlab`, `sbSlab`, `fluidGrid.posX/Y/Z`, `staticGrid.posX/Y/Z`, and SoA scratch (`predX/Y/Z`, `velX/Y/Z`, `dpX/Y/Z`, `vortX/Y/Z`) so `-d:nimAllocStats` stays at `0.00 allocs/step`.
4. **Trap 4 (Overflow buffer growth during forced-overflow stress):**
   - In `cycle66_slice17_preflight.nim`, forced overflow (`maxSlab = 16`) saw 1 reallocation when `totalOv` grew slightly on a later step.
   - **Resolution:** Grow `ovIdx` geometrically (`max(int(totalOv), max(256, s.ovIdx.len * 2))`) so steady-state overflow stays at 0 allocs.
5. **Trap 5 (Canonical horizontal reduction for `SSE2 == AVX2` bitwise determinism):**
   - `hsum4(v)` unpacks and reduces in fixed binary-tree lane order `((a[0] + a[1]) + (a[2] + a[3]))` under `-ffp-contract=off`. Verified bitwise-identical across SSE2, AVX2, ARC, and ORC.
6. **Trap 6 (`kernels.nim` Wendland C2 is already $r$-cancelled):**
   - `FluidKernel[T]` already precomputes `cW = 21 / (2*pi*h^3)` and `cGradW = -210 / (pi*h^5)` matching `evalW` and `evalGradW`. Reusing `f.kernel.cW`, `f.kernel.cGradW`, `f.kernel.invH`, `f.kernel.h2` yields `maxPosDiff = 4.441e-16` (`f64`) / `2.389e-07` (`f32`) vs scalar baseline.
7. **Trap 7 (`computeAba` freshness before `precomputeSpatialInvInertia` in `MultiPhysicsCoupler`):**
   - Ensure `arts[aIdx].computeAba(zeroVec3[T]())` has run at the current `q` before `precomputeSpatialInvInertia` in `resolveRigidArtContacts` / `resolveSoftArtContacts`, and reuse the same precomputed `artKDiag` when both rigid–art and soft–art contacts are active in the same substep.

---

## 3. Pre-Flight Prototype Verification Results (`vault/prototypes/cycle66_slice17_preflight.nim`)

Compiled with Nim 2.4.4, `-d:release --threads:on --passC:"-ffp-contract=off"` (SSE2 ARC, AVX2 ARC, SSE2 ORC, `-d:nimAllocStats`), 2 substeps × 4 iterations, `mortonSortInterval = 8`, 8-step mean at `T = 8`:

| Scene | `maxSlab` | Baseline `T=8` | `ContigSlab + Simd4` `T=8` | Speedup | `cntMis (ff, sb)` | Overflow `(ff, sb)` | `maxPosDiff` vs Baseline | `serial==T1==T8` & `SSE2==AVX2==ORC` Hash | Steady Allocs |
|---|---:|---:|---:|---:|---|---|---:|---|---|
| `f32 16k` normal | 96 | `24.16 ms` | **`9.75 ms`** | **`2.48×`** | `(0, 0)` | `(0, 0)` | `2.389e-07` | `EF701637BCC2298E` (exact) | `0` (ARC & ORC) |
| `f32 16k` **OVERFLOW** | 16 | `25.86 ms` | **`17.01 ms`** | **`1.52×`** | `(0, 0)` | `(257628, 2195)` | `3.589e-07` | `10244BF558E7CF12` (exact) | `1` (growth; 2× cap fixes) |
| `f32 32k` normal | 96 | `56.03 ms` | **`20.42 ms`** | **`2.74×`** | `(0, 0)` | `(0, 0)` | `3.589e-07` | `B93F4873CA1C2934` (exact) | `0` (ARC & ORC) |
| `f64 16k` normal | 96 | `24.73 ms` | **`16.13 ms`** | **`1.53×`** | `(0, 0)` | `(0, 0)` | `4.441e-16` | `442868D01F09FAED` (exact) | `0` (ARC & ORC) |

---

## 4. Exact Module API Specifications for Build Slice 17

### 4.1 `src/nim_physics/fluid/pbf_solver.nim`
- **`PbfConfig[T]` additions:**
  - `useSlabSimd*: bool` (default `true`)
  - `slabMaxPerParticle*: int32` (default `96`)
- **`FluidHashGrid[T]` additions:**
  - `posX*, posY*, posZ*: seq[T]`
  - `proc rebuildFluidGridSoa*[T: SomeFloat](g: var FluidHashGrid[T]; px, py, pz: openArray[T])`
- **New `FluidSlabNeighbors` type & procs:**
```nim
type
  FluidSlabNeighbors* = object
    maxSlab*: int32
    counts*, slab*: seq[int32]
    ovCounts*, ovOff*, ovIdx*: seq[int32]
    hasOverflow*: bool
    active*: bool

proc reserveSlab*(s: var FluidSlabNeighbors; n: int; maxSlab: int32 = 96'i32)
proc queryFluidNeighborsSlab*[T: SomeFloat](
  g: FluidHashGrid[T]; qx, qy, qz: openArray[T]; h: T; excludeSelf: bool;
  s: var FluidSlabNeighbors;
)
proc queryFluidNeighborsSlabParallel*[T: SomeFloat](
  g: FluidHashGrid[T]; qx, qy, qz: openArray[T]; h: T; excludeSelf: bool;
  s: var FluidSlabNeighbors; pool: var ForkJoinPool;
)
iterator fluidNeighbors*[T: SomeFloat](f: PbfFluidSystem[T]; i: int): int32
```
- **`PbfScratch[T]` additions:** `predX/Y/Z`, `velX/Y/Z`, `dpX/Y/Z`, `vortX/Y/Z`, `sbPosX/Y/Z: seq[T]`, and `ffSlab*, sbSlab*: FluidSlabNeighbors`.
- **Fast path in `stepImpl`:** When `f.cfg.useSlabSimd and f.cfg.kernelKind == fkWendlandC2 and f.cfg.solverMode == psmJacobi`, run `rebuildFluidGridSoa` + `queryFluidNeighborsSlab[Parallel]` + fused Wendland C2 `Simd4` workers; otherwise run legacy CSR scalar path (`f.scratch.ffSlab.active = false`).

### 4.2 `src/nim_physics/fluid/multiphysics_world.nim`
- **`MultiPhysicsConfig[T]` additions (backward-compatible defaults):**
```nim
enableRigidArtWarmStart*: bool     ## Default: true
rigidArtWarmStartScale*: T         ## Default: T(0.95)
rigidArtRestitutionThresh*: T      ## Default: T(0.25) m/s (bounce guard)
enableSoftArtContact*: bool        ## Default: true (completes 6/6 pairwise couplings)
softArtPgsIters*: int              ## Default: 6
softArtBaumgarte*: T               ## Default: T(0.2)
softArtSlop*: T                    ## Default: T(0.0005)
softArtPosPushFrac*: T             ## Default: T(0.8)
softArtFriction*: T                ## Default: T(0.5)
softArtRestitution*: T             ## Default: T(0.1)
```
- **New internal scratch in `MultiPhysicsCoupler[T]` (zero-alloc):**
  - `raWarmPrev, raWarmCurr: seq[RaWarmEntry[T]]` (double-buffered, swapped per substep, Duff ONB tangent reprojection via `duffOnb`)
  - `saContacts: seq[SaContact[T]]` (pre-allocated, `setLen(0)` per substep)
  - `softAabbs: seq[Aabb[T]]` (reused per substep for `overlaps(linkAabb, sbAabb)`)
  - `raWarmHits*: int` (per-substep hit counter for verification)
- **Broadphase AABB pre-filter:** `computeAabb(link.shape, linkXf)` checked via `overlaps` before `collideShapes` and `testVertexVsShape`.

---

## 5. Numerical Invariant Test Plan (`tests/test_slice17_slab_simd_and_6way_coupling.nim`)

All gates verified across **`float32` and `float64`** under **Debug, Release ARC, Release ORC**:

1. **`PBF-SLAB-1` (Normal & Forced-Overflow Exactness):** `cntMis == 0` and exact neighbor-set equality for both `ffSlab` and `sbSlab` at `maxSlab = 96` (0 overflow) and `maxSlab = 16` (>90% overflow) against `queryFluidNeighbors`.
2. **`PBF-SLAB-2` (Physical Equivalence, Determinism & Zero-Alloc):** `useSlabSimd = true` vs `false` matches to `< 1e-13` (`f64`) / `< 1e-5` (`f32`); `serial == T=1 == T=2 == T=4 == T=8` bitwise-exact hash; `0.00 allocs/step` under `-d:nimAllocStats`.
3. **`RA-WS-1` (Quadruped Standing Convergence):** Warm-started `iters=4, ws=0.95` reduces steady tilt by $\ge 10\times$ vs cold `iters=4` and beats cold `iters=16`, with `raWarmHits > 0`.
4. **`RA-WS-2` (Bounce Guard & Conservation):** High-speed impact (`vn0 = -2.0 m/s`, `e = 0.75`, `mu = 0`) skips warm-start (`raWarmHits == 0`) even with populated cache, preserving `|e_meas - 0.75| < 1e-10` (`f64`) / `1e-4` (`f32`) and `|dP|, |dL| < 1e-13` (`f64`).
5. **`SA-1` (Zero-G Soft–Articulation Exact Conservation):** Off-center multi-vertex impact on 2-link floating-base articulation (`e = 0.6`, `mu = 0.5`, `posPushFrac = 0`) conserves `|dP| < 1e-13`, `|dL| < 1e-13` (`f64`) and `< 1e-5` (`f32`).
6. **`SA-2` (Gravity Soft–Articulation Arm Deflection):** Soft cube dropped onto PD-controlled revolute-Z articulated arm matches analytical static equilibrium within 5% and keeps steady penetration `< 0.008 m`.
7. **`SA-3` (Unified 6/6 `MultiPhysicsCoupler` Zero-Alloc & Determinism):** All 6 pairwise couplings active simultaneously yield `0.00 allocs/step` (`-d:nimAllocStats`) and bitwise-identical hashes across `serial == T=1,2,4,8`.

---

## 6. Cartograph Reuse & Extraction Plan for Build Slice 17

- **Departments checked:** `.cartograph/departments/` has only `woodworking` (no physics department).
- **Direct reuse:** `universal-simd4-nim` (`src/nim_physics/math/simd4.nim`), `universal-onb3d-nim` (`duffOnb`), `universal-contact-manifold3d-nim` (`featureId`), `universal-featherstone-aba-nim` v1.1.0, `universal-fork-join-pool-nim`, `universal-morton3d-nim`.
- **Widget upgrade (`cartograph validate` + `cartograph checkin`):** Upgrade `universal-pbf-fluid3d-nim` `v1.1.0 -> v1.2.0` with `FluidSlabNeighbors` (`ContigSlab` + deterministic overflow fallback) and self-contained portable 4-wide $r$-cancelled Wendland C2 fast path (zero cross-widget imports), with tests covering normal + forced-overflow exactness and physical equivalence.
