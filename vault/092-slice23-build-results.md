# 092 — Build Slice 23 Results (Cycle 91, Slot 3)

**Date:** 2026-12-20T08:17:13.141Z
**Pre-Flight Spec:** `vault/091-slice23-preflight.md`
**Research Notes:** `vault/089-wetting-contact-angle-triple-line-css.md`, `vault/090-heterogeneous-thermal-walls-and-deformable-porous-drag.md`

## 1. Summary of Shipped Capabilities

Build Slice 23 implemented and verified all three vertical-slice subsystems across `float64` and `float32`, `--mm:arc` and `--mm:orc`, Debug and Release builds, with zero steady-state allocations and bitwise-exact `serial == T1 == T4 == T8` determinism:

1. **Triple-Line Young–Laplace Wetting & Wall Adhesion (`TL-CSS`):**
   - `src/nim_physics/fluid/rheology.nim`: Added `XiWallTripleLineWendlandC2 = 0.848080`, `WettingModel[T]`, `defaultWettingModel[T]`, `initWettingModel[T]`, and inline kernel `evalTripleLineYoungForce[T]`.
   - `src/nim_physics/fluid/pbf_solver.nim`: Added single-phase and per-phase `WettingModel[T]`, `interfacialWettingAngles` / `setInterfacialWetting` (storing `theta` at `[p*P+q]` and `PI - theta` at `[q*P+p]`), `hasActiveWetting`, wall-gradient accumulation inside `computeSurfaceUnityGrad(..., computeWallGrad)` for both Slab and CSR paths, `applyTripleLineWetting` (single-phase free-surface and multi-phase liquid–liquid with opposite outward-normal signs, syncing both `f.vel` and Slab `scratch.velX/Y/Z`), and wetting `sigma0` inclusion in `collectMultiPhysicsCflBounds`.
   - `src/nim_physics/fluid/multiphysics_world.nim`: Added `applyCoupledTripleLineWallReaction` accumulating equal-and-opposite dynamic-boundary reaction impulses with lever arm at fluid position `x_i` in canonical ascending particle index order.

2. **Heterogeneous Static Thermal Walls (Per-Particle `k_b`, Series Robin–Cleary `h_b`, Imposed Flux `q''_b`, Morton Invariance, & Unified Coupled PCG):**
   - `src/nim_physics/fluid/rheology.nim`: Added `XiWallFluxDirectedWendlandC2 = 0.491153`, `XiWallFluxIsotropicWendlandC2 = 0.592824`, `evalRobinWallConductance[T]`, and `evalWallImposedFluxPower[T]`.
   - `src/nim_physics/fluid/pbf_solver.nim`: Added per-particle `staticBoundaryConductivityPerParticle`, `staticBoundaryRobinH`, `staticBoundaryImposedFlux`, `staticBoundaryNormal`, `xiWallFlux`, `xiWallFluxIso`, and `setStaticBoundaryThermalProps`; updated `sortStaticBoundariesMortonInternal` to lockstep-permute all 5 optional static-boundary thermal arrays via pre-allocated scratch buffers; updated `applyThermalImplicitPcg` (`thermBuildRhsDiagWorker`, `thermSpmvWorker`, `thermConservFluxWorker`) for per-particle `k_b`, Robin `h_b`, and Neumann `q''_b` (including adiabatic walls `k_b = 0` with active heater).
   - `src/nim_physics/fluid/multiphysics_world.nim`: Unified static thermal walls (`sbSlab` / `sbOff`, `k_b`, `h_b`, `q''_b`, `n_b`) into `applyCoupledThermalImplicitPcg` (matrix diagonal/RHS build, SpMV, and conservative Picard update).

3. **Two-Way Porous Darcy–Forchheimer Drag for Soft Bodies & Featherstone Articulations:**
   - `src/nim_physics/fluid/multiphysics_world.nim`: Added `PorousMediumParams[T] = DarcyPorousDef[T]` alias, `porousSoft`, `porousArt`, `setSoftPorousDarcy`, `hasActivePorousSoft`, `setArtPorousDarcy`, `hasActivePorousArt`, pre-allocated scratch buffers, `applyPorousSoftDarcyDrag` (nearest-sample `(i, s)` deduplication, pinned-vertex `invMass == 0` handling, GS & per-vertex-`N_v` Jacobi), and `applyPorousArtDarcyDrag` (pre-flushes pending `c.artLinkImp` via `applyImpulseFullTree` before reading link velocities, per-articulation-`N_a` Jacobi with single `O(n_L)` ABA flush & exact ABA GS).
   - `src/nim_physics.nim`: Automatically re-exports all new Slice 23 symbols via `rheology`, `pbf_solver`, and `multiphysics_world`.

---

## 2. Verification Results

### 2.1 Slice 23 Test Suite (`tests/test_slice23.nim`) — All 11 Gates Across 8 Build/Precision Configurations

Tested with `--threads:on -d:nimAllocStats --passC:"-ffp-contract=off"` across **Debug ARC**, **Debug ORC**, **Release ARC**, and **Release ORC**, in both `float64` and `float32`. Every gate passed in all 8 configurations:

| Gate | Description | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :--- | :---: |
| **WET-1** | Jurin capillary lift (`30°..150°`) & Slab == CSR parity | `maxRelErr = 0.877%`, `maxSlabCsrDiff = 4.337e-19` | `maxRelErr = 0.877%`, `maxSlabCsrDiff = 0.000e+00` | PASS |
| **WET-2** | Dynamic PBF sessile droplet radius monotonicity | `r(30°)=0.05853 > r(90°)=0.05726 > r(150°)=0.05593` | `r(30°)=0.05853 > r(90°)=0.05726 > r(150°)=0.05593` | PASS |
| **WET-3** | Multi-phase liquid–liquid–solid (1:1 & 5:1 density) | `1:1 err=0.877%, bal=3.47e-18`; `5:1 err=0.877%, bal=3.47e-18` | `1:1 err=0.877%, bal=2.56e-09`; `5:1 err=0.877%, bal=2.79e-09` | PASS |
| **WET-4** | Floating dynamic wall momentum conservation + capillary CFL | `|dP|=1.553e-17`, `|dL|=3.078e-19`, `|P_wall|=7.941e-07` | `|dP|=4.462e-08`, `|dL|=1.385e-09`, `|P_wall|=7.940e-07` | PASS |
| **HTW-1** | Composite heterogeneous wall (Cu / Ceramic / Adiabatic) | `adiabLeak=0.000e+00`, `dE_Cu=831.02 J > dE_Cer=111.82 J` | `adiabLeak=0.000e+00`, `dE_Cu=831.01 J > dE_Cer=111.80 J` | PASS |
| **HTW-2** | Series Robin–Cleary (`Bi in [0.1, 1e4]`) & imposed flux `q''` | `maxRobinErr=1.189%`, `fluxErr(dir)=0.000%`, `fluxErr(iso)=0.000%` | `maxRobinErr=1.202%`, `fluxErr(dir)=0.055%`, `fluxErr(iso)=0.055%` | PASS |
| **HTW-3** | Unified `applyCoupledThermalImplicitPcg` + Morton invariance | `adiab |dE|/E=3.239e-16`, `heated dE=190.92 J`, `mortonDiff=0.000e+00` | `adiab |dE|/E=5.435e-09`, `heated dE=190.90 J`, `mortonDiff=0.000e+00` | PASS |
| **DPD-1** | Two-way porous `SoftBody[T]` drag (Jac / GS / Pinned) | Jac `|dP|=1.11e-16, maxdE=-2.729e-05`; GS `|dP|=9.22e-16, maxdE=-1.610e-04`; Pin `v0=0, maxdE=-2.116e-03` | Jac `|dP|=5.96e-08, maxdE=-2.718e-05`; GS `|dP|=5.06e-07, maxdE=-1.612e-04`; Pin `v0=0, maxdE=-2.117e-03` | PASS |
| **DPD-2** | Two-way porous `Articulation[T]` drag (Jac / GS / Pre-flush) | Jac `|dP|=4.58e-16, |dL|=1.69e-16, maxdE=-1.223e-03`; GS `|dP|=1.11e-16, |dL|=1.11e-16, maxdE=-3.385e-04` | Jac `|dP|=1.33e-07, |dL|=3.34e-08, maxdE=-1.223e-03`; GS `|dP|=1.07e-07, |dL|=3.33e-08, maxdE=-3.383e-04` | PASS |
| **REG-1** | Opt-in defaults inactive when unconfigured | Verified inactive across all Slice 23 flags | Verified inactive across all Slice 23 flags | PASS |
| **DET-1** | Bitwise determinism (`S==T1==T4==T8`) & steady-state allocs | `hash=0x4fe538fcf9016f0e`, `allocs(S)=(0,0)`, `allocs(T4)=(0,0)` | `hash=0x47b8eb50eeff5309`, `allocs(S)=(0,0)`, `allocs(T4)=(0,0)` | PASS |

All four build modes (Debug ARC, Debug ORC, Release ARC, Release ORC) produced **identical** `DET-1` FNV-1a hashes (`0x4fe538fcf9016f0e` in `f64`, `0x47b8eb50eeff5309` in `f32`) and `(0, 0)` steady-state allocations.

### 2.2 Full `nimble test` Regression Suite

- **Command:** `nimble test`
- **Result:** **24 / 24 test suites passed** (23 existing suites + `tests/test_slice23.nim`), **459 `[OK]` checks**, **0 failures**, exit code `0`.

---

## 3. Cartograph Widget Upgrades, Validation & Check-In

All three existing Cartograph widgets were upgraded cleanly in `cg/` (without editing `.cartograph/library/`), validated with `cartograph validate`, and checked in with `cartograph checkin`:

| Widget | Version Bump | Validation | Check-In Status |
| :--- | :--- | :---: | :--- |
| `cg/universal_rheology3d_nim` | `v1.3.0 -> v1.4.0` | `PASS` | Checked in (`status: success`; `--override-warnings` for SI constant `StefanBoltzmannSigma`) |
| `cg/universal_pbf_fluid3d_nim` | `v1.7.0 -> v1.8.0` | `PASS` | Checked in (`status: success`, 0 warnings) |
| `cg/universal_fluid_coupling3d_nim` | `v1.5.0 -> v1.6.0` | `PASS` | Checked in (`status: success`, 0 warnings) |

---

## 4. Newly Discovered Notes & Open Questions for Cycle 92+

1. **Dynamic Contact-Angle Hysteresis & Cox–Voinov Capillary Speed Dependence:** Slice 23 implements equilibrium Young–Laplace contact angle `thetaEq`. Advancing/receding contact-angle hysteresis (`thetaAdv > thetaRec`) and dynamic contact-line velocity dependence (Cox–Voinov / Hoffman–Tanner) remain natural follow-ups.
2. **Temperature-Dependent Wetting (`sigma0(T)` + `thetaEq(T)`):** Coupling TL-CSS wall adhesion to local fluid/wall temperature fields enables thermocapillary wall crawling and Marangoni-driven contact-line motion.
3. **Heterogeneous Dynamic Thermal Boundaries:** Slice 23 unifies per-particle `k_b, h_b, q''_b` on *static* thermal walls inside `applyCoupledThermalImplicitPcg`. Extending per-sample heterogeneous thermal resistance/flux to *dynamic* rigid/soft/articulation boundary samples is a clean next step.
