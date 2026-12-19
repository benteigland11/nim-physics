# 076 — Build Slice 19 Results: Viscoplastic/Granular Rheology, Persistent Soft–Articulation Warm-Starting & Unified Multiphase XSPH/Cohesion

- **Cycle:** 75 (Slot 3 — Build Slice 19 Implementation)
- **Date:** 2026-12-19
- **Upstream Spec:** `075-slice19-preflight.md` (Cycle 74), `073-viscoplastic-granular-pbf-and-non-newtonian-rheology.md` (Cycle 72), `074-sa-warmstart-and-coupled-multiphase-xsph.md` (Cycle 73)
- **Test Suite:** `tests/test_slice19_rheology_sawarm_mpxsph.nim` (26/26 passed: 13 invariant gates × `float64` & `float32`)
- **Full Regression Suite:** `nimble test` — **20/20 test files, 376/376 tests passed, 0 failures** (100% backward compatibility with Slices 1–18)

---

## 1. Summary of Changes

1. **New Module `src/nim_physics/fluid/rheology.nim`** (re-exported by `src/nim_physics.nim`):
   - Generic `T: SomeFloat` 3D constitutive rheology primitives: `FluidRheologyKind` (`rkNone`, `rkNewtonian`, `rkPowerLaw`, `rkBingham`, `rkHerschelBulkley`, `rkDruckerPrager`), `FluidRheologyDef[T]`, `GranularFrictionDef[T]`, `SymMat3[T]`, `defaultRheology`, `defaultGranularFriction`, `papFactor` (3-term Taylor expansion for $mdot{gamma} < 10^{-4}$), `evalEffectiveViscosity` (including Jop et al. 2006 $mu(I)$ inertial-number friction), `evalStrainRateInvariant`, `invertSymMat3`, `mulSymMat3Vec3`, and `evalMacklinGranularPair` (Macklin et al. 2014 Eq. 23–24 pairwise hard-sphere contact + static/kinetic Coulomb friction).
2. **Updated `src/nim_physics/fluid/pbf_solver.nim`:**
   - Added `rheology` to `FluidPhaseDef[T]` and `rheology`, `rheologyMaxIters`, `rheologyTol`, `granular` to `PbfConfig[T]` (all 100% backward-compatible defaults: `rkNone`, `granular.enabled = false`).
   - Added lazy zero-allocation rheology PCG scratch reservation (`hasActiveRheology`, `ensureRheologyScratch`) hooked into `reserveFluidScratch`, `addFluidPhase`, and guarded at the top of `applyRheologyImplicitPcg`.
   - Implemented matrix-free **Weiler et al. (2018)** $3	imes 3$ Block-Jacobi PCG viscoplasticity (`applyRheologyImplicitPcg`) over **both** `ContigSlab + Simd4` (Wendland C2 fast path) **and** CSR fallback (all kernels), with static wall slip (`boundarySlip`) and deterministic 64-element chunk dot reductions.
   - Implemented **Macklin et al. (2014)** Jacobi pairwise granular friction (`applyMacklinGranularFriction`) executed immediately after PBF pressure iterations and **before** committing `vel = (pred - pos) * invSubDt; pos = pred`.
   - Updated `fluidPressureAt` to the universal multiphase rest-volume formula `-lam[i] / (vol0 * subDt^2)`.
3. **Updated `src/nim_physics/fluid/multiphysics_world.nim`:**
   - Added persistent Soft–Articulation contact warm-starting (`SaWarmEntry[T]`, `packSaWarmKey`, double-buffered sorted two-pointer merge `saWarmPrev`/`saWarmCurr`, Duff 2017 ONB tangent reprojection, XPBD resting-contact bounce guard `rest > 0 and vn0 < -restThresh`, Hertz-capped Baumgarte `softArtMaxBiasRate = 24.0`, `dtRatio = clamp(subDt / saPrevSubDt, 0.25, 2.0)`, and early-return cache swaps).
   - Added opt-in unified multiphase Cleary XSPH, Macklin–Müller vorticity confinement (with precision-aware `vortNormEps`), and Akinci (2013) inter-phase cohesion (`applyUnifiedFluidXsphCohesion`, enabled via `enableFluidXsphCohesion = true`) reusing existing `PbfScratch[T]` SoA buffers (0 new scratch fields) across both Slab and CSR, serial and `ForkJoinPool` parallel.
   - Hooked granular friction (pre-commit), implicit rheology PCG (post-commit), and unified multiphase XSPH/cohesion into `stepMultiPhysicsImpl`.

---

## 2. Exact Measured Invariant Gate Results

Compiled with Nim 2.4.4 Release (`-d:release -d:nimAllocStats --threads:on --passC:"-ffp-contract=off"`) across **SSE2 ARC**, **SSE2 ORC**, and **AVX2 ARC** (`-mavx2`):

| Gate | Description | `float64` Measured | `float32` Measured | Pass Criterion |
|---|---|---:|---:|---|
| **RHEO-1** | 10:1 Multiphase Bingham+Newtonian Conservation | PCG `|dP|=1.422e-13`, `|dL|=5.337e-14` (`it=57`); 8-step `|dP|=1.093e-12`, `KE: 50.215->41.559` | PCG `|dP|=2.093e-05`, `|dL|=3.338e-06` (`it=17`); 8-step `|dP|=5.880e-05`, `KE: 50.215->41.559` | `< 1e-9` (f64) / `< 5e-4` (f32), `KE1 < KE0` |
| **RHEO-2** | Rigid-Body Rotation Invariance ($omega=3$ rad/s) | `max|dv| = 0.000e+00` (`it=0`) | `max|dv| = 0.000e+00` (`it=0`) | `< 1e-13` (f64) / `< 1e-6` (f32) |
| **RHEO-3** | 3D Channel Poiseuille, Bingham Blocking & Power-Law | `vNewt=0.5478`, `vBing=0.0144` (**97.4%** blocked), `vThin=0.5391 > vThick=0.5040` | `vNewt=0.5478`, `vBing=0.0144` (**97.4%** blocked), `vThin=0.5391 > vThick=0.5039` | `>= 95%` blocked, `vThin > vThick` |
| **RHEO-4** | Granular Column Collapse (Water / DP / Macklin) | Water `0.0°`, DP `19.5°`, Macklin(0/0.36/0.58) `6.5° / 26.6° / 34.8°` | Water `0.0°`, DP `19.5°`, Macklin(0/0.36/0.58) `1.1° / 26.6° / 34.8°` | Water `<5°`, DP `>18°`, monotonic `+10°` |
| **RHEO-5** | Slab+Simd4 vs CSR Fallback Parity (3:1 Combined) | `max|dv| = 3.327e-15` (`it=16/16`) | `max|dv| = 3.341e-06` (`it=8/8`) | `< 1e-13` (f64) / `< 1e-5` (f32) |
| **RHEO-6** | Parallel Determinism & Zero-Alloc (ARC & ORC) | `E231156C1505D512` (`S==T1==T4==T8`, `SSE2==AVX2==ORC`), `(0, 0)` allocs | `C963B0142C823F92` (`S==T1==T4==T8`, `SSE2==AVX2==ORC`), `(0, 0)` allocs | Bitwise exact & 0 allocs |
| **SA-WS-1** | 2-Link Articulated Arm Convergence | `errCold2=0.00208`, `errWarm2=0.00003` (**74.0×** lower), `100.0%` hit rate | `errCold2=0.00205`, `errWarm2=0.00001` (**233.5×** lower), `100.0%` hit rate | `< 5e-4`, `>= 5×`, `>= 95%` hits |
| **SA-WS-2** | 20° Inclined Articulated Ramp Static Friction | `ref16=0.35853`, `cold1=0.32505`, `warm1=0.36242` (**8.6×** lower err) | `ref16=0.35860`, `cold1=0.32499`, `warm1=0.36207` (**9.7×** lower err) | `>= 5×` lower error |
| **SA-WS-3** | Zero-G Conservation & Poisoned Bounce Guard | `|dP|=2.255e-16`, `|dL|=1.735e-18` (`hits=9`); bounce `hits=0`, `vOut=1.500000` | `|dP|=3.580e-07`, `|dL|=1.473e-09` (`hits=9`); bounce `hits=0`, `vOut=1.500000` | `< 1e-12`/`< 1e-5`, `hits=0`, `vOut=1.5` |
| **SA-WS-4** | Variable-`subDt` 4× CFL Jump Spike Elimination | `uncapped=0.7357` -> `capped24+dtRatio=0.1839` (**4.00×** cut), `(0, 0)` allocs | `uncapped=0.7357` -> `capped24+dtRatio=0.1839` (**4.00×** cut), `(0, 0)` allocs | `>= 2.5×` reduction & 0 allocs |
| **MP-XSPH-1** | 10:1 Multiphase Coupled XSPH+Cohesion Conservation | Slab `|dP|=6.711e-14`, CSR `|dP|=6.548e-14` | Slab `|dP|=3.979e-05`, CSR `|dP|=3.193e-05` | `< 1e-11` (f64) / `< 1e-4` (f32) |
| **MP-XSPH-2** | Oil–Water + Rigid + Soft KE Damping & Separation | `KE: 3.4327->0.1940` (**17.69×** damp), `yOil=0.2508 > yWater=0.1087` | `KE: 3.4313->0.1940` (**17.68×** damp), `yOil=0.2508 > yWater=0.1087` | `>= 1.8×` damp, `yOil > yWater` |
| **MP-XSPH-3** | All-3-Pillars Combined 4-Paradigm Det. & Zero-Alloc | `FB70498DCC7285D6` (`S==T1==T4==T8`, `SSE2==AVX2==ORC`), `(0, 0)` allocs | `F6D3D6D2B6D1BD76` (`S==T1==T4==T8`, `SSE2==AVX2==ORC`), `(0, 0)` allocs | Bitwise exact & 0 allocs |

---

## 3. Cartograph Registry Audit, Extractions & Upgrades

- **Searched `.cartograph/library/`** before creating/upgrading widgets; reused `universal-pbf-fluid3d-nim`, `universal-fluid-coupling3d-nim`, `universal-featherstone-aba-nim`, `universal-snh-xpbd-nim`, `universal-simd4-nim`, `universal-fork-join-pool-nim`, `universal-fp-state-hash-nim`, `universal-morton3d-nim`, and `universal-onb3d-nim`.
- **Created, validated & checked in (local library):**
  - `universal-rheology3d-nim` **v1.0.0** (`cg/universal_rheology3d_nim`) — pure-Nim generic 3D viscoplastic & granular rheology library with unit tests & offline example.
- **Upgraded, validated & checked in (local library):**
  - `universal-pbf-fluid3d-nim` **v1.3.0 -> v1.4.0** (`cg/universal_pbf_fluid3d_nim`) — Weiler (2018) Block-Jacobi PCG viscoplasticity (Slab & CSR), Macklin (2014) Jacobi granular friction, and universal multiphase `vol0` pressure formula.
  - `universal-fluid-coupling3d-nim` **v1.1.0 -> v1.2.0** (`cg/universal_fluid_coupling3d_nim`) — `SaWarmEntry[T]` canonical two-pointer merge with Duff ONB tangent reprojection, Hertz-capped Baumgarte + `dtRatio`, and unified multiphase Cleary XSPH + Akinci cohesion pairwise kernel.

---

## 4. Newly Discovered Open Questions

1. **Implicit Fluid–Dynamic-Solid Viscous Coupling:** Currently Weiler (2018) PCG couples fluid particles with static walls (`sbSlab`/`sbOff`) via `boundarySlip`, while dynamic rigid/soft/articulation drag uses explicit central Monaghan–Cleary boundary viscosity (Step 8). For ultra-viscous Bingham mud or magma ($mu_{	ext{eff}} > 10^3	ext{ Pa}cdot	ext{s}$) dragging lightweight dynamic solids, coupling `dbSlab` velocity into the implicit PCG RHS/diagonal would eliminate explicit drag CFL limits.
2. **Rigid-Body & Soft-Body Granular Wall Friction:** Macklin (2014) granular friction currently applies hard-sphere + Coulomb friction against fluid-fluid and static boundary neighbors. Extending it to dynamic boundary particles (`dbSlab`) with equal-and-opposite reaction impulses would enable dry sand piles resting on moving articulated shovels or tilted rigid scoops.
3. **Thermal / Phase-Change Rheology Coupling:** Adding a per-particle temperature scalar field $T_i$ with explicit/implicit SPH heat diffusion would allow Arrhenius viscosity $mu(T)$ and solid-to-liquid melting/freezing (wax, lava, solder) directly on top of `FluidRheologyDef[T]`.
