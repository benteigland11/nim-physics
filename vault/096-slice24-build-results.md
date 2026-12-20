# 096 — Build Slice 24 Results (Cycle 95, Slot 3)

**Date:** 2026-12-20T12:59:48.866Z
**Pre-Flight Spec:** `vault/095-slice24-preflight.md`
**Research Notes:** `vault/093-dynamic-wetting-hysteresis-cox-voinov-thermocapillary.md`, `vault/094-heterogeneous-dynamic-thermal-and-solid-contact-conduction.md`

## 1. Summary of Shipped Capabilities

Build Slice 24 implemented and verified both opt-in, zero-allocation multiphysics subsystems across `float64` and `float32`, `--mm:arc` and `--mm:orc`, Debug and Release builds, with `(0, 0)` steady-state heap allocations and bitwise-exact `serial == T1 == T4 == T8` determinism:

1. **Dynamic Wetting (Hysteresis, Cox–Voinov & Thermocapillary TL-CSS):**
   - `src/nim_physics/fluid/rheology.nim`: Extended `WettingModel[T]` with `thetaRecRad`, `thetaAdvRad`, `hysteresisVelScale`, `coxVoinovLogRatio`, `coxVoinovViscosity`, `sigmaT`, `tRef`, `sigmaMin`, and `thetaT`; added `hasDynamicWetting`, `hasVelocityDependentWetting`, `evalWettingSigmaAndAngles`, and `evalDynamicWettingCosTheta` (velocity-regularized hysteresis, Cox–Voinov cubic law with Landau–Levich clamp, and unconditionally passive backward-Euler secant damping).
   - `src/nim_physics/fluid/pbf_solver.nim`: Added lazily-reserved `wallVelX/Y/Z` scratch arrays, `hasActiveDynamicWetting`, thermocapillary `sigmaT` inclusion in `collectMultiPhysicsCflBounds`, kernel-weighted moving-wall velocity accumulation inside `surfGrad1Worker` (zero extra neighbor pass), and dynamic-wetting dispatch in `tlWettingWorker` preserving Galilean invariance and exact momentum conservation.

2. **Heterogeneous Dynamic Thermal Walls & Conjugate Solid–Solid Contact Conduction:**
   - `src/nim_physics/fluid/rheology.nim`: Added `ThermalContactKind` (`tccNone`, `tccConstant`, `tccCmyPlastic`, `tccHertzElastic`), `ThermalContactModel[T]`, `defaultThermalContactModel`, and `evalSolidContactConductance`.
   - `src/nim_physics/soft/coupling.nim`: Added `normalImpulse*: seq[T]` to `SoftRigidScratch[T]` accumulating per-substep soft–rigid normal contact impulses (including static rigid bodies).
   - `src/nim_physics/fluid/multiphysics_world.nim`: Added `heatSourceW` ($Q_s$) on `SolidThermalState[T]`, heterogeneous dynamic thermal boundary sample setters (`k_b`, `h_b`, `q''_b`, `n_b`) with live rigid/articulation normal rotation and deformed soft-body triangle normals, canonical pair-aggregated `solidThermalEdges` across all 4 solid–solid paths (`Rigid–Rigid` from `w.cache.prev` scaled by $h_{\text{rigid}} = \text{subDt}/\max(1, w.\text{cfg.substeps})$, `Rigid–Soft` via `c.srContacts`, `Rigid–Art`, and `Soft–Art`), and dry-mode (`nf == 0`) + 4-domain wet-mode monolithic conjugate conduction inside `applyCoupledThermalImplicitPcg`.

---

## 2. Verification Results

### 2.1 Slice 24 Test Suite (`tests/test_slice24.nim`) — All 11 Gates Across 8 Build/Precision Configurations

Tested with `--threads:on -d:nimAllocStats --passC:"-ffp-contract=off"` across **Debug ARC**, **Debug ORC**, **Release ARC**, and **Release ORC**, in both `float64` and `float32`. Every gate passed in all 8 configurations:

| Gate | Description | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :--- | :---: |
| **DWET-1** | Furmidge hysteresis retention (`[30,70]`, `[50,110]`, `[100,150]`) + stick-slip | `maxErr = 1.570%`, monotonic stick-slip `v(0.5s): 0.00059..0.00322` | `maxErr = 1.570%`, monotonic stick-slip `v(0.5s): 0.00059..0.00322` | PASS |
| **DWET-2** | Cox–Voinov cubic law, Landau–Levich clamp & secant passivity (`g=0.1..500`) | `maxCubicErr = 8.882e-16`, `clampTheta = 0.0500`, `g=500: 2.450e-16` | `maxCubicErr = 2.384e-07`, `clampTheta = 0.0500`, `g=500: -7.707e-07` | PASS |
| **DWET-3** | Thermocapillary `sigma(T)`, `theta(T)`, combined & Brzoska threshold | `sigma(T)=-7.137e-03`, `theta(T)=-1.111e-02`, `comb=-1.822e-02` | `sigma(T)=-7.137e-03`, `theta(T)=-1.111e-02`, `comb=-1.822e-02` | PASS |
| **DWET-4** | Dynamic-wall Galilean invariance & linear/angular momentum conservation | `|Fx_rest-Fx_boost|=1.897e-18`, `rest |dP|=1.607e-17, |dL|=2.933e-19` | `|Fx_rest-Fx_boost|=5.311e-10`, `rest |dP|=4.486e-08, |dL|=1.393e-09` | PASS |
| **DTW-1** | Heterogeneous dynamic boundary patches on rotated rigid wall | `adiab=0.000e+00`, `half=100.965`, `robin=3.959`, `flux=0.812`, `rotDiff=0` | `adiab=0.000e+00`, `half=100.969`, `robin=3.922`, `flux=0.703`, `rotDiff=0` | PASS |
| **DTW-2** | Internal volumetric heat source `heatSourceW` on finite-capacity solids | `T=300.020000`, `|dE - dt*Qs|/E0 = 0.000e+00` | `T=300.020020`, `|dE - dt*Qs|/E0 = 6.510e-08` | PASS |
| **SCC-1** | Dry-mode (`nf == 0`) contact conduction (RR `wSub=1,4`, RS, RA, SA) | `RR Fn(1/4)=19.62000 (Mg=19.62)`, `RS=15.328`, `RA=9.810`, `SA=true` | `RR Fn(1/4)=19.62000 (Mg=19.62)`, `RS=15.313`, `RA=9.810`, `SA=true` | PASS |
| **SCC-2** | CMY (`Fn^0.95`), Hertz (`Fn^(1/3)`) & manifold-point-count invariance | `CMY exp=0.950000`, `Hertz exp=0.333333`, `4 pts -> 1 edge`, exact kernel match | `CMY exp=0.950000`, `Hertz exp=0.333333`, `4 pts -> 1 edge`, exact kernel match | PASS |
| **SCC-3** | 4-domain (`Fluid + Rigid + Soft + Articulation`) monolithic conduction | `worst |dE - dt*Qs|/E0 = 1.097e-15`, `edges=1` | `worst |dE - dt*Qs|/E0 = 1.951e-08`, `edges=1` | PASS |
| **REG-1** | Exact bit-identity with Slice 23 when Slice 24 flags are off | `hash = 0x4fe538fcf9016f0e` (identical) | `hash = 0x47b8eb50eeff5309` (identical) | PASS |
| **DET-1 / ALLOC-1** | Bitwise `S==T1==T4==T8` determinism & steady-state allocs | `hash = 0x4c8a3fa8050a931c`, `allocs(S)=(0,0)`, `allocs(T4)=(0,0)` | `hash = 0xb9963e4f4ff3c7ea`, `allocs(S)=(0,0)`, `allocs(T4)=(0,0)` | PASS |

All four build modes (Debug ARC, Debug ORC, Release ARC, Release ORC) produced **identical** `DET-1` FNV-1a hashes (`0x4c8a3fa8050a931c` in `f64`, `0xb9963e4f4ff3c7ea` in `f32`) and `(0, 0)` steady-state allocations.

### 2.2 Full `nimble test` Regression Suite

- **Command:** `nimble test`
- **Result:** **25 / 25 test suites passed** (24 existing suites + `tests/test_slice24.nim`), **481 `[OK]` checks**, **0 failures**, exit code `0`.

---

## 3. Cartograph Widget Upgrades, Validation & Check-In

Searched `.cartograph/library/universal/` before implementing (zero duplicate widgets created; no production deployments, releases, or merges). All three existing Cartograph widgets were upgraded cleanly in `cg/`, validated with `cartograph validate`, and checked in with `cartograph checkin`:

| Widget | Version Bump | Validation | Check-In Status |
| :--- | :--- | :---: | :--- |
| `cg/universal_rheology3d_nim` | `v1.4.0 -> v1.5.0` | `PASS` | Checked in (`status: success`; `--override-warnings` for SI constant `StefanBoltzmannSigma`) |
| `cg/universal_pbf_fluid3d_nim` | `v1.8.0 -> v1.9.0` | `PASS` | Checked in (`status: success`, 0 warnings) |
| `cg/universal_fluid_coupling3d_nim` | `v1.6.0 -> v1.7.0` | `PASS` | Checked in (`status: success`, 0 warnings) |

---

## 4. Next Open Questions for Cycle 96+ (Build Slice 25)

1. **Anisotropic Porous Media & Deformable Porosity Feedback `K(J)`:** Extending scalar isotropic Darcy–Forchheimer drag to SPD permeability tensors `K` (aligned with rigid/link/tet material frames) and Kozeny–Carman porosity feedback `phi(J) = 1 - (1 - phi_0)/J` on deforming soft bodies.
2. **Frictional Heating at Solid–Solid Contacts:** Coupling tangential friction dissipation `P_f = |J_t \cdot v_t| / dt` into solid–solid thermal contact nodes via partition coefficient `beta_heat` (Blok/Charron heat partitioning) inside `applyCoupledThermalImplicitPcg`.
3. **Radiation View-Factor & Surface-to-Surface Exchange:** Extending free-surface Stefan–Boltzmann cooling to pairwise gray-body solid-to-solid / fluid-to-solid radiative exchange inside the monolithic thermal PCG.
