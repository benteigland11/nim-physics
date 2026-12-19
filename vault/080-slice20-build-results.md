# 080 — Build Slice 20 Results: Monolithic Fluid–Solid Viscosity, CRBA Cholesky Preconditioning, Dynamic-Boundary Granular Friction & Coupled Thermal Phase-Change SPH

**Cycle:** 79 (Slot 3 — Build Wake, `builds_completed: 20`)
**Date:** 2026-12-19
**Spec References:** `077-monolithic-viscous-coupling-and-dynamic-granular.md`, `078-thermal-phase-change-sph-and-cholesky-art-precond.md`, `079-slice20-preflight.md`

---

## 1. Summary of What Was Built

Build Slice 20 landed all four planned subsystems across three core modules with **zero breaking changes**, **zero steady-state heap allocations** (`(allocCount: 0, deallocCount: 0)` under both ARC and ORC), and **bitwise-exact serial/parallel determinism** (`serial == T1 == T4 == T8`):

1. **`src/nim_physics/fluid/rheology.nim`**
   - Added `ThermalViscKind*` (`tvkNone`, `tvkArrhenius`, `tvkVft`, `tvkMushyZone`), `ThermalPhaseDef*[T]`, `ThermalViscDef*[T]`, `EnthalpyState*[T]`.
   - Added `defaultThermalPhase*[T]`, `defaultThermalVisc*[T]`, `clearyConductance*[T]` ($4 k_i k_j / (k_i + k_j)$), `enthalpyFromTemp*[T]`, `evalEnthalpyState*[T]` (Voller & Prakash 1987 piecewise-linear mushy-zone inversion), and `evalThermalViscosity*[T]` (Arrhenius, VFT, and Carman–Kozeny mushy-zone viscosity + solid yield stress $\tau_{y,s}(1-f_l)$).

2. **`src/nim_physics/fluid/pbf_solver.nim`**
   - Added thermal config fields (`thermalPhase`, `thermalVisc`, `thermalMaxIters`, `thermalTol`, `thermalMaxLatentIters`) and lazy per-particle thermal state (`temp`, `enthalpy`, `liquidFrac`, `staticBoundaryTemp`, `staticBoundaryConductivity`), plus `initFluidTemperature*`, `setFluidTemperature*`, `setStaticBoundaryTemperature*`, and Morton-sort permutation of thermal arrays.
   - Added `evalFluidRheologyMu*` composing thermal viscosity $\mu(T, f_l)$ and mushy-zone yield stress $\tau_{y,s}(1-f_l)$ with the existing non-Newtonian constitutive models.
   - Added `applyThermalImplicitPcg*`: unconditionally-stable implicit Cleary–Monaghan (1999) $\Delta T$-increment PCG + Voller–Prakash (1987) conservative Newton–Picard latent-heat outer loop with deterministic 64-element chunk dot reduction and safe `rho <= 0` fallback to `restDensity`.
   - Added `prepareFluidNeighbors*` and conditional thermal hashing in `fluidStateHash` (zero impact on existing suites when thermal is disabled).

3. **`src/nim_physics/fluid/multiphysics_world.nim`**
   - Added opt-in `MultiPhysicsConfig[T]` flags (`enableMonolithicViscosity`, `monolithicViscMaxIters`, `monolithicViscTol`, `enableDynamicBoundaryGranular`, `enableSolidThermalCoupling`), `SolidThermalState[T]`, thermal setters (`setRigidThermal`, `setSoftThermal`, `setArtLinkThermal`), `prepareCoupledNeighbors*`, `dynamicBoundaryCount*`, and `flushRigidImpulses*`.
   - Added exact $O(N_{\text{pairs}} + L n_{\text{dof}})$ CRBA + dense SPD Cholesky helpers: `artTotalDof*`, `artForwardVel*`, `artMassMatrixVec*`, `addOuterProductSpatial*`, `assembleArtCrbaEff*`, `factorDenseCholesky*`, `solveDenseCholesky*`.
   - Implemented `applyMonolithicViscousPcg*`: symmetric positive-definite monolithic PCG jointly solving fluid particles, rigid bodies (6×6 `factorSpd6`/`solveChol6`), unpinned soft-body vertices (3×3 `invertSymMat3`), and articulated chains (CRBA dense Cholesky), with deterministic 64-element chunk dot reduction.
   - Implemented `applyDynamicBoundaryGranularFriction*`: Macklin et al. (2014) Eq. (23)–(24) hard-sphere + static/kinetic Coulomb friction between fluid grains and dynamic solid boundary particles, with `1/nContacts` averaging and equal-and-opposite impulses back to rigid/soft/articulation solids.
   - Implemented `applyCoupledThermalImplicitPcg*`: two-way fluid–solid Cleary–Monaghan $\Delta T$-PCG + Voller–Prakash conservative enthalpy latent-heat solver.
   - Wired all three into `stepMultiPhysicsImpl` with the Trap 2 guard (skipping standalone `applyViscoplasticityImplicitPcg` when `enableMonolithicViscosity` is enabled).

4. **`tests/test_slice20.nim`**
   - Added full verification suite covering `MV-1..4`, `DG-1..2`, and `TH-1..3` across both `float64` and `float32`, compiled & verified under Debug (`nimble test`), Release ARC (`-d:release -d:nimAllocStats`), and Release ORC (`--mm:orc -d:release -d:nimAllocStats`).

---

## 2. Verified Numerical Invariants (`tests/test_slice20.nim`)

All 20 test suites in `nimble test` pass with **0 failures** (`NIMBLE_TEST_EXIT=0`, `ORC_EXIT=0`). Exact measured numbers from `tests/test_slice20.nim` (Release ARC & ORC):

| Gate | Description | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :--- | :--- |
| **MV-1** | High-viscosity ($\mu = 500\text{ Pa}\cdot\text{s}$) 20:1 rigid + pinned soft + articulation; 5 frames | KE `1.81558 -> 1.75205`, pinned vel `0.0`, maxV `0.3746 m/s` | KE `1.81558 -> 1.75199`, pinned vel `0.0`, maxV `0.3746 m/s` | PASS |
| **MV-2** | Free-space monolithic viscous momentum & rigid-rotation nullspace | `|dP| = 3.100e-14`, `|dL| = 1.613e-15`, rot `max|dv| = 0.000e+00 (it=0)` | `|dP| = 1.888e-05`, `|dL| = 3.024e-06`, rot `max|dv| = 0.000e+00 (it=0)` | PASS |
| **MV-3** | 14-link floating chain (20 DOF): CRBA mat-vec parity & CRBA-Cholesky vs Diag PCG iters | `CRBA maxErr = 3.469e-18`; `21 vs 61` iters (**`2.90x`** faster) | `CRBA maxErr = 1.863e-09`; `11 vs 73` iters (**`6.64x`** faster) | PASS |
| **MV-4** | Bitwise determinism (`ser == T1 == T4 == T8`) & steady-state zero-alloc (ARC & ORC) | Hash `0x15CEFC5B1D3D0445`, `(allocCount: 0, deallocCount: 0)` | Hash `0x53800CFD08CAC0F6`, `(allocCount: 0, deallocCount: 0)` | PASS |
| **DG-1** | Free-space granular collision with dynamic rigid body | `|dP| = 4.751e-16`, `dKE = -9.44564e-01` | `|dP| = 1.075e-07`, `dKE = -9.44564e-01` | PASS |
| **DG-2** | Accelerating tray Coulomb stick/slide ($\mu_s = 0.7, \mu_k = 0.55$) | Stick `slip = 0.000e+00`; Slide `vP = 1.3489` vs `1.3489` (**`0.000%`** err) | Stick `slip = 0.000e+00`; Slide `vP = 1.3489` vs `1.3489` (**`0.001%`** err) | PASS |
| **TH-1** | High-Fourier ($\text{Fo} = 6.0$) at $T_0 = 1000\text{ K}$ DMP & energy conservation | `T in [1002.4134, 1007.5866]`, `relE = 0.000e+00` (9 iters) | `T in [1002.4134, 1007.5866]`, `relE = 3.109e-07` (9 iters) | PASS |
| **TH-2** | 1D Stefan solidification ($\Delta x = 0.015\text{ m}, \text{Ste} = 0.2, t = 12\text{ s}$) + isolated enthalpy | Front `0.09447 m` vs `0.09494 m` (**`0.50%`** err); `isoRelH = 5.821e-16` | Front `0.09447 m` vs `0.09494 m` (**`0.50%`** err); `isoRelH = 1.042e-07` | PASS |
| **TH-3** | Coupled thermal–viscous–solid solidification, determinism & zero-alloc (ARC & ORC) | `viscContrast = 5.46e+04x`, `relE = 1.240e-16`, `|dP| = 1.039e-13`, `|dL| = 1.631e-14`, `(0, 0)` allocs | `viscContrast = 5.46e+04x`, `relE = 6.657e-08`, `|dP| = 1.435e-06`, `|dL| = 1.409e-07`, `(0, 0)` allocs | PASS |

---

## 3. Subtle Engineering Findings Resolved During Build

1. **Exact Barycentric Triangle Position for Soft-Body Angular Momentum & Rigid-Rotation Nullspace:**
   When a soft-body triangle's Akinci boundary sample is projected onto the triangle face, the interpolated surface velocity $v_b = \sum_k \beta_k v_k$ equals $\omega \times p_{\text{tri}}$ at the **barycentric point** $p_{\text{tri}} = \sum_k \beta_k x_k$, not at an offset sample position. Using `pTri` directly in the fluid–soft pairwise displacement `dx = x_i - pTri` makes the viscous force strictly collinear with `x_i - pTri`, guaranteeing both exact angular momentum conservation (`|dL| = 1.613e-15`) and exact rigid-body rotation nullspace (`max|dv| = 0.000e+00`, 0 PCG iterations) in both `float64` and `float32`.
2. **Safe `rho <= 0` Fallback Before Standalone Thermal Calls:**
   Calling `applyThermalImplicitPcg` or `applyCoupledThermalImplicitPcg` directly after `prepareFluidNeighbors`/`prepareCoupledNeighbors` (without a prior PBF density pass) initially saw uninitialized `rho[i] == 0`. Falling back to `restDensity` when `rho[i] <= 0` makes standalone thermal solves safe and exact.
3. **Deterministic 64-Element Chunk Dot Reduction:**
   Both `applyMonolithicViscousPcg` and `applyThermalImplicitPcg`/`applyCoupledThermalImplicitPcg` accumulate PCG inner products in fixed 64-element chunks, guaranteeing bitwise-identical `serial == T1 == T4 == T8` hashes under `-ffp-contract=off`.

---

## 4. Cartograph Reuse & Widget Upgrades

Before building, we audited `.cartograph/library/` and confirmed all 3 existing widgets had zero-dependency Nim implementations to extend rather than duplicate. After full `nimble test` verification, all 3 widgets were upgraded, validated with `cartograph validate`, and checked in with `cartograph checkin`:

| Widget ID | Version Bump | What Was Extracted / Upgraded | Validation |
| :--- | :--- | :--- | :--- |
| `universal-rheology3d-nim` | `v1.0.0 -> v1.1.0` | Added `ThermalViscKind`, `ThermalPhaseDef`, `ThermalViscDef`, `EnthalpyState`, `clearyConductance`, `enthalpyFromTemp`, `evalEnthalpyState`, `evalThermalViscosity` + unit tests | `cartograph validate` + `checkin` PASS |
| `universal-pbf-fluid3d-nim` | `v1.4.0 -> v1.5.0` | Added `PbfThermalPhaseDef`, `PbfThermalState`, `initPbfThermalState`, `applyPbfThermalImplicitPcg` (Cleary–Monaghan $\Delta T$-PCG + Voller–Prakash conservative enthalpy latent heat) + unit tests | `cartograph validate` + `checkin` PASS |
| `universal-fluid-coupling3d-nim` | `v1.2.0 -> v1.3.0` | Added `factorDenseCholeskyFc`, `solveDenseCholeskyFc`, `clearyPairThermalCoeffFc`, `evalDynamicBoundaryGranularPairFc` + unit tests | `cartograph validate` + `checkin` PASS |

---

## 5. New Open Questions Discovered (Queue for Cycle 80+ -> Build Slice 21)

1. **Thermal Buoyancy (Boussinesq / Variable-Density Thermal Expansion) & Natural Convection:** Coupling `temp[i]` into gravitational buoyancy force $\mathbf{f}_b = -\beta (T_i - T_{\text{ref}}) \mathbf{g}$ (Rayleigh–Bénard / differentially-heated cavity benchmark) and verifying energy/vorticity scaling.
2. **Surface Tension / Marangoni Thermocapillary Flow:** Temperature-dependent surface tension $\gamma(T)$ driving tangential Marangoni stresses along free surfaces (weld-pool / droplet migration).
3. **Adaptive / Multi-Resolution SPH or Coupled Eulerian-Lagrangian (FLIP/MPM) Continuum Bridge:** Evaluating whether the next architectural leap should be a 3D MLS-MPM elastoplasticity/snow/sand/metal module sharing the same `MultiPhysicsWorld` rigid/soft/articulation coupling infrastructure, or GPU/SIMD kernel acceleration + benchmark suite.
