# 084 — Build Slice 21 Results: Thermal Buoyancy, Conservative CSS Marangoni & Free-Surface Thermal BCs

**Cycle:** 83 (Slot 3 — Build Wake, `builds_completed: 21`)
**Date:** 2026-12-19
**Spec References:** `081-thermal-buoyancy-and-marangoni-thermocapillary-sph.md`, `082-thermal-surface-bcs-and-coupled-thermal-multiphysics.md`, `083-slice21-preflight.md`

---

## 1. Summary of What Was Built

Build Slice 21 landed all three planned coupled thermal–fluid–solid subsystems across three core modules with **zero breaking changes**, **zero steady-state heap allocations** (`(allocCount: 0, deallocCount: 0)` under both ARC and ORC), and **bitwise-exact serial/parallel determinism** (`serial == T1 == T4`):

1. **`src/nim_physics/fluid/rheology.nim`**
   - Added `ThermalBuoyancyKind*` (`tbkNone`, `tbkBoussinesq`, `tbkThermalExpansion`), `ThermalBuoyancyDef*[T]`, `MarangoniKind*` (`mgkNone`, `mgkLinearCss`, `mgkQuadraticCss`), `MarangoniDef*[T]`, `ThermalSurfaceBcDef*[T]`, and `StefanBoltzmannSigma* = 5.670374419e-8`.
   - Added `defaultThermalBuoyancy*[T]`, `defaultMarangoni*[T]`, `defaultThermalSurfaceBc*[T]`, `evalBoussinesqAccel*[T]`, `evalThermalRestDensity*[T]`, `evalMarangoniDeltaSigma*[T]`, `evalMarangoniStressTensor*[T]`, `evalSurfaceHeatFlux*[T]`, and `evalSurfaceHeatFluxJac*[T]`.

2. **`src/nim_physics/fluid/pbf_solver.nim`**
   - Added opt-in config fields (`thermalBuoyancy`, `marangoni`, `thermalSurfaceBc`) and zero-alloc scratch buffers (`thermVol0`, `surfGrad1`, `surfDelta`, `marStress`) for the shared boundary-masked free-surface indicator $\nabla 1_i$ and unified surface delta $\delta_i = 2|\nabla 1_i|/\Xi_1$.
   - Wired Boussinesq acceleration injection and non-Boussinesq `tbkThermalExpansion` with **symmetric volume-fraction Pass B** ($\Delta\lambda_i V_{0,j} + \Delta\lambda_j V_{0,i}$) and strictly geometric boundary volume $V_b = \psi_b / \rho_{0,\text{ref}}$ across both `stepSubstepSlab` and `stepSubstepCsr`.
   - Implemented Conservative Capillary Stress Tensor (CSS) Marangoni acceleration using symmetric pairwise-antisymmetric `SymMat3[T]` stresses, sharing $\nabla 1_i$ with Bierwisch (2021) §2.2.4 Robin convection, Newton-linearized $T^4$ Stefan–Boltzmann radiation, and imposed heat flux embedded as strictly-SPD diagonal additions inside `applyThermalImplicitPcg*` (including lumped-cooling support when $k_i = 0$ and `f32` relative tolerance scaling).

3. **`src/nim_physics/fluid/multiphysics_world.nim`**
   - Wired Boussinesq buoyancy, symmetric `thermVol0` non-Boussinesq expansion, dynamic-boundary $V_b$ masking of $\nabla 1_i$, equal-and-opposite fluid–solid CSS Marangoni reactions (rigid/soft/articulation), and coupled free-surface thermal BCs into `stepMultiPhysicsImpl` with pre-viscosity Marangoni ordering and pre-monolithic rigid impulse flush.

4. **`tests/test_slice21.nim`**
   - Added full verification suite covering `TB-1..3`, `MG-1..4`, `TBC-1..4`, and cross-precision `f32`/`f64` parity, verified under Debug (`nimble test`), Release ARC (`-d:release -d:nimAllocStats --mm:arc`), and Release ORC (`-d:release -d:nimAllocStats --mm:orc`).

---

## 2. Verified Numerical Invariants (`tests/test_slice21.nim`)

All **22 test suites** in `nimble test` pass with **0 failures** (`exitCode = 0`). Exact measured numbers from `tests/test_slice21.nim` (Release ARC & ORC):

| Gate | Description | `float64` Measured | `float32` Measured | Status |
| :--- | :--- | :--- | :--- | :--- |
| **TB-1** | Natural convection circulation vs stable stratification | `conv Lz = -9.0563e-02` (ctrl `-6.774e-15`, `1.34e+13x`), `vHotY = +0.0535`, `vColdY = -0.0372`; `strat Lz = 8.149e-15` | `conv Lz = -9.0561e-02` (ctrl `2.272e-06`, `3.99e+04x`), `vHotY = +0.0535`, `vColdY = -0.0372`; `strat Lz = -2.639e-06` | PASS |
| **TB-2** | Non-Boussinesq thermal expansion column (target `+10.0% +- 2.5%`) | `yMean: 0.13027 -> 0.14497 m` (**`+11.28%`**) | `yMean: 0.13027 -> 0.14394 m` (**`+10.49%`**) | PASS |
| **TB-3** | Non-uniform thermal-expansion momentum conservation (Slab & CSR) | Slab `|dP| = 1.207e-15`, `|dL| = 4.735e-17`; CSR `|dP| = 1.428e-15`, `|dL| = 5.131e-17` | Slab `|dP| = 8.567e-07`, `|dL| = 8.349e-09`; CSR `|dP| = 8.871e-07`, `|dL| = 4.279e-08` | PASS |
| **MG-1** | Single-free-surface CSS Marangoni traction (exact `-10.0 Pa`) | `tau_x = -10.8721 Pa` (`8.72%` err), `max|a_y| = 4.590e-16` | `tau_x = -10.8721 Pa` (`8.72%` err), `max|a_y| = 8.580e-07` | PASS |
| **MG-2** | Free-droplet CSS Marangoni linear & angular momentum conservation | `|sum F| = 1.132e-18 N`, `|sum T| = 8.661e-21 N*m` | `|sum F| = 1.740e-09 N`, `|sum T| = 6.414e-12 N*m` | PASS |
| **MG-3** | Dynamic Marangoni basin eddy & `f32`/`f64` parity | `vTopX = +0.01298 m/s`, `vBotX = -0.01089 m/s` | `vTopX = +0.01297 m/s`, `vBotX = -0.00985 m/s` (`0.0783%` parity) | PASS |
| **MG-4** | Coupled fluid–rigid CSS Marangoni conservation & solid masking | `|sum F_coupled| = 6.484e-16 N`, `beadSpd = 5.5868e-04 m/s` | `|sum F_coupled| = 4.055e-07 N`, `beadSpd = 5.5868e-04 m/s` | PASS |
| **TBC-1** | Bierwisch §3.8 Robin plate (`<4% L2`) & wall masking | `Robin L2 = 0.74%`, `botDelta = 0.000e+00` | `Robin L2 = 0.74%`, `botDelta = 0.000e+00` | PASS |
| **TBC-2** | Bierwisch §3.9 constant heat flux & enthalpy balance (`<1%`) | `ConstFlux L2 = 1.34%`, `globalH err = 0.239%` | `ConstFlux L2 = 1.34%`, `globalH err = 0.238%` | PASS |
| **TBC-3** | Stiff Stefan–Boltzmann radiation (`dt = 50 s`) & phase-change solidification | `RadErr = 0.011%`, `T = 1140.55 K`, `maxNewt = 4`, `relH = 6.725e-16`, `minFl = 0.793` | `RadErr = 0.011%`, `T = 1140.55 K`, `maxNewt = 3`, `relH = 4.102e-07`, `minFl = 0.793` | PASS |
| **TBC-4** | Combined buoyancy+Marangoni+Rad/Robin+rigid determinism & zero-alloc (ARC & ORC) | Hash `0x2869aa98fa67a7de` (`ser==T1==T4`), `(0, 0)` allocs | Hash `0x902a6c17dd92cf69` (`ser==T1==T4`), `(0, 0)` allocs | PASS |
| **Parity** | Cross-precision `f32`/`f64` parity | `TB-2 |f64-f32| = 0.7910 pp`, `MG-3 relDiff = 0.0783%` | — | PASS |

---

## 3. Cartograph Reuse & Extraction Record

- **Registry & Library Search:** Confirmed `.cartograph/departments/` has no physics department and `.cartograph/library/` contains no duplicate buoyancy, Marangoni, or thermal surface BC widgets.
- **Widgets Upgraded, Validated (`cartograph validate`), and Checked In (`cartograph checkin`):**
  1. `universal-rheology3d-nim` (**`v1.1.0 -> v1.2.0`**): Added thermal buoyancy, CSS Marangoni, and free-surface thermal BC definitions/evaluators, tests, and example usage. Validated cleanly (1 advisory warning on `StefanBoltzmannSigma` physical constant).
  2. `universal-pbf-fluid3d-nim` (**`v1.5.0 -> v1.6.0`**): Added Boussinesq/symmetric-`thermVol0` thermal expansion, Conservative CSS Marangoni, and diagonal Robin/Stefan–Boltzmann/Flux surface BCs sharing $\nabla 1_i$ + invariant tests. Validated cleanly with 0 warnings.
  3. `universal-fluid-coupling3d-nim` (**`v1.3.0 -> v1.4.0`**): Added dynamic-boundary $V_b$ masking for $\nabla 1_i$ and equal-and-opposite fluid–solid CSS Marangoni reaction helper + tests + example. Validated cleanly with 0 warnings.
- No Cartograph production deployments, releases, or merges were modified.

---

## 4. Next Open Research Questions (Cycle 84+)

1. **Multi-Material / Multi-Phase Thermal & Marangoni Coupling:** Extending thermal buoyancy, interfacial Marangoni tension ($\nabla_s \sigma(T)$ at liquid–liquid interfaces), and latent-heat phase change across multi-phase fluid species with distinct $\rho_0, c_p, k, \beta$.
2. **Electrohydrodynamic / Magnetohydrodynamic (EHD/MHD) or Porous-Media / Darcy–Brinkman Drag Coupling:** Coupled body-force and porous-drag terms for engineering multiphysics (e.g., mushy-zone Carman–Kozeny Darcy drag in solidifying alloys, or electromagnetic Lorentz/Kelvin forces).
3. **Adaptive Time-Stepping & Thermal/Capillary CFL Controller:** Integrating thermal conduction, Marangoni capillary wave speed ($\sqrt{\sigma/(\rho \Delta x)}$), and buoyant Brunt–Väisälä timescales into the existing CFL controller in `pbf_solver.nim`.
