# 104 — Build Slice 26 Results: Gray-Body Radiative Enclosure Exchange, Temperature-Dependent Friction mu(T), Soft-Body Thermal Softening E(T) & Passive Archard Wear

- **Cycle:** 103 (Slot 3 — Build Slice 26)
- **Date:** 2026-12-20
- **Spec:** `vault/103-slice26-preflight.md` (from Notes 101 & 102)
- **Status:** **Complete — 27/27 `nimble test` suites (519 `[OK]`, 0 `[FAILED]`) passing** across `float64` & `float32`, Debug, Release ARC, Release ORC, `-d:nimAllocStats`, and `--passC:-march=native` (AVX2).

---

## 1. What Was Built

1. **Surface-to-Surface Gray-Body Radiative Enclosure Exchange & Thermomechanical Primitives (`src/nim_physics/fluid/rheology.nim`):**
   - Added `diffT4Factored`, Howell analytical view factors (`viewFactorCoaxialDisks` C-41, `viewFactorParallelRectangles` C-11, `viewFactorPerpRectangles` C-14), `projectSymmetricViewFactors` (Sinkhorn–Knopp reciprocity/closure projection with zero-preservation), and `buildGrayBodyExchangeMatrix` (float64-promoted dense SPD Cholesky of $\mathbf{M} = \mathbf{A} - \mathbf{R}^{1/2}\mathbf{S}\mathbf{R}^{1/2}$ supporting $\varepsilon \in [0, 1]$ including blackbodies and mirrors).
   - Added `ThermalFrictionKind` (`tfmNone`, `tfmSigmoidFade`, `tfmArrhenius`, `tfmJohnsonCook`), `ThermalFrictionModel[T]`, `evalInterfaceTemp` (Blok/Charron effusivity-weighted $T_{\text{int}}$), `evalThermalFriction`, and `combineThermalFriction`.
   - Added `ThermalSofteningKind` (`tsmNone`, `tsmGlassLogSigmoid`, `tsmGlassLinSigmoid`, `tsmJohnsonCook`, `tsmLinearClamped`), `ThermalSofteningModel[T]`, `evalStiffnessScale`, `evalStiffnessDeriv`, and `evalArchardWearVolume`.

2. **Energy-Consistent Soft-Body Thermal Softening & `f32`-Safe XPBD SNH (`src/nim_physics/soft/{constraints,xpbd_simd,xpbd,soft_body,coupling}.nim`):**
   - Added optional `invStiffScale: T = T(1)` to `solveStableNeoHookeanCoupled` (`constraints.nim`) and `solveTetChunkWide4` (`xpbd_simd.nim`) with thresholded scale-normalized $2\times 2$ determinant (`1e15` f32 / `1e140` f64) to cure `float32` overflow at $1000\times$ softening while preserving 100% bitwise identity at normal stiffness.
   - Added `evalSoftBodyRefStrainEnergy` in `soft_body.nim` and propagated `invStiffScale` through `solveConstraintsOnce`, `stepSoftBody`, `stepSoftBodyParallel`, `stepSoftWithWorldZeroAlloc`, and `stepSoftWithWorld`, plus optional `pairFrictionOverride` / `pairFrictionUserPtr` on soft–rigid coupling.

3. **Zero-Overhead Pair-Specific Rigid–Rigid Friction Hook (`src/nim_physics/dynamics/{solver,world}.nim`):**
   - Added optional `pairFrictionOverride` and `pairFrictionUserPtr` on `PhysicsWorld[T]` (default `nil`, bit-identical when unset), wired into all 3 `buildSolverContact` call sites (including parallel narrowphase).

4. **Monolithic Nonlinear Radiative + Enthalpy Thermal PCG & Thermomechanical Coupling (`src/nim_physics/fluid/multiphysics_world.nim`):**
   - Extended `SolidThermalState[T]` with zero-defaulted `radAmbientExchange`, `frictionModel`, `softeningModel`, `wearCoeff`, `hardness0`, and passive `wearVolumeM3` telemetry.
   - Integrated Symmetric Max-Tangent Majorant gray-body radiation (with `diffT4Factored`, Dirichlet fixed-temperature walls, $D_{ii}$-normalized residual, and global positivity damping) and soft-body discrete enthalpy residual $(\phi(T^*)-\phi(T^0))W_0$ + SPD majorant $c_{\text{eff}}$ into the unified outer Picard loop of `applyCoupledThermalImplicitPcg` (dry & wet), synchronized with post-Picard conservative commit.
   - Wired effusivity-weighted $\mu(T_{\text{int}})$ across all 4 contact paths (Rigid–Rigid, Soft–Rigid, Rigid–Art, Soft–Art) with $O(1)$ `denseToRigidBind` lookup, and zero-double-count passive Archard wear accumulation ($\Delta V = k_w (Q_{\text{fric}}/\mu_{\text{eff}}) / (H_0 \phi(T))$).

5. **Verification Suite (`tests/test_slice26.nim`, 689 lines):**
   - Covers `RAD-1..4`, `TF-1..2`, `TS-1..2`, `TW-1`, `COUP-1`, and `REG-1 / ALLOC-1 / DET-1` in both `float64` and `float32`.

---

## 2. Measured Numerical Invariant Results

Measured live in `-d:release --mm:arc` (plus `--mm:orc`, `-d:nimAllocStats`, and `--passC:-march=native`):

| Gate | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|
| `RAD-1` (Analytical Gebhart–Oppenheim: plates, spheres, $\varepsilon=1$, $\varepsilon=0$, 6-face cube) | `cubeFsum=1.000000000000`, `maxClosErr=2.220e-16` | `cubeFsum=1.000000000000`, `maxClosErr=5.960e-08` | **PASS** |
| `RAD-2` (Howell C-41/C-11/C-14 reciprocity, Sinkhorn–Knopp, `diffT4Factored`) | `C41_recip=2.124e-16`, `C14_recip=0.000e+00`, `SK_clos=9.803e-14` | `C41_recip=0.000e+00`, `C14_recip=0.000e+00`, `SK_clos=9.803e-14` | **PASS** |
| `RAD-3` (Stiff hot-foil shock 2500 K vs 300 K inside monolithic PCG, dry & wet) | `T=(502.36, 499.76) K`, `relE=0.000e+00`, `Sgen=34.9881 J/K` | `T=(502.36, 499.76) K`, `relE=1.420e-07`, `Sgen=34.9880 J/K` | **PASS** |
| `RAD-4` (3-Plate Dirichlet radiation shield steady-state at $\Delta t = 10^6\text{ s}$) | `T_shield=877.357108 K` (`exact=877.357150 K`, `relErr=4.791e-08`) | `T_shield=877.357117 K` (`exact=877.357149 K`, `relErr=3.734e-08`) | **PASS** |
| `TF-1` (All 3 `ThermalFrictionModel` laws finite/non-neg/monotone on $[1, 5000]\text{ K}$ + effusivity $T_{\text{int}}$) | PASS | PASS | **PASS** |
| `TF-2` (Live `MultiPhysicsCoupler` brake-fade & warm-grip First-Law across all 4 contact paths) | `vCold=6.570`, `vHotFade=7.820`, `vHotGrip=5.713`, `relE=1.617e-16` | `vCold=6.570`, `vHotFade=7.820`, `vHotGrip=5.713`, `relE=8.679e-08` | **PASS** |
| `TS-1` (Live `SoftBody` cyclic heating/cooling enthalpy conservation inside monolithic PCG) | `W0=2222.22 J`, `T_end=300.000000 K`, `relEnthalpyErr=2.269e-16` | `W0=2222.22 J`, `T_end=299.999847 K`, `relEnthalpyErr=3.654e-07` | **PASS** |
| `TS-2` (Live `SoftBody` $1000\times$ softening stability scalar & `useSimdSnh=true` + `f32` micro-tet det) | PASS | PASS | **PASS** |
| `TW-1` (Passive Archard wear monotonicity, zero stick, zero geometry mutation) | `stick=0.000e+00`, `cold=1.423e-10`, `hot=1.399e-09 m^3` | `stick=0.000e+00`, `cold=1.423e-10`, `hot=1.399e-09 m^3` | **PASS** |
| `COUP-1` (Simultaneous 4-feature coupled test: radiation + conduction + $\mu(T)$ + $E(T)$ enthalpy + wear) | `relFirstLaw=4.431e-16`, `Tsoft=385.19 K`, `wear=4.808e-10 m^3` | `relFirstLaw=3.569e-07`, `Tsoft=385.19 K`, `wear=4.808e-10 m^3` | **PASS** |
| `REG-1 / ALLOC-1 / DET-1` (Disabled bit-identity, steady-state allocs, `S==T1==T4==T8`, ARC/ORC/AVX2) | `hash=0x7fa202b78a7cc0b8`, `(0, 0)` allocs (S & T4) | `hash=0xc40ac386fe8aaaa3`, `(0, 0)` allocs (S & T4) | **PASS** |

- **Full `nimble test`:** **27/27 test suites passed (519 `[OK]`, 0 `[FAILED]`, exit code 0)**.

---

## 3. Cartograph Widget Audit, Upgrades & Check-Ins

Searched `.cartograph/library/universal/` before implementation; reused and upgraded the three matching Nim widgets in place (no duplicate widgets created), validated each via `cartograph validate`, and checked each in to `.cartograph/library/universal/`:

| Widget ID | Version Bump | What Was Synced | Validation Status |
|---|---|---|---|
| `universal-rheology3d-nim` | `1.6.0 -> 1.7.0` | Gray-body radiation primitives (`diffT4Factored`, Howell C-41/C-11/C-14, Sinkhorn–Knopp, Gebhart–Oppenheim Cholesky) + $\mu(T)$, $E(T)$, and Archard wear laws | **Valid** & checked in (advisory warning only on physical constant `StefanBoltzmannSigma`) |
| `universal-snh-xpbd-nim` | `1.0.0 -> 1.1.0` | Optional `invStiffScale: T = T(1)` + thresholded `f32`-safe scale-normalized $2\times 2$ determinant | **Valid** & checked in (0 warnings) |
| `universal-fluid-coupling3d-nim` | `1.8.0 -> 1.9.0` | Extended `SolidThermalState[T]`, monolithic radiative + enthalpy Picard/PCG terms, $\mu(T_{\text{int}})$ & passive Archard wear helpers | **Valid** & checked in (advisory warning only on physical constant `FcStefanBoltzmannSigma`) |

---

## 4. Newly Discovered Open Questions (Next Research Cycle: Cycles 104–107)

1. **Dynamic / Ray-Traced View Factors $F_{ij}(\mathbf{q}(t))$ for Moving Enclosures:** Slice 26 builds $\mathbf{W}$ from user-supplied or analytical static view factors; for moving articulated/rigid assemblies with changing mutual occlusion, research low-variance BVH-accelerated hemicube / quasi-Monte-Carlo ray view-factor updates with incremental Sinkhorn–Knopp re-projection and temporal caching.
2. **Active Thermal Expansion $\alpha(T)$ & Thermomechanical Strain-Energy Coupling for Rigid/Soft Bodies:** Extend Slice 26's modulus softening $E(T)$ to volumetric thermal expansion $\mathbf{F}_e = \mathbf{F}\mathbf{F}_{\text{th}}(T)^{-1}$ in XPBD SNH (rest-volume scaling $V_0(T)$ + Gough–Joule thermoelastic coupling) without violating First-Law enthalpy conservation.
3. **Participating-Media Fluid Radiation / Optically-Thin Absorption & Emission ($\kappa_a$) or Coupled Conjugate Boiling/Evaporation:** Evaluate whether the next multiphysics milestone should target participating-media radiative transfer (P1 / optically-thin emission-absorption in PBF fluid) or phase-change mass transfer / boiling bubble buoyancy & latent heat sink.
