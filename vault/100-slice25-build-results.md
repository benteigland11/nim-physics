# 100 — Build Slice 25 Results: Anisotropic SPD Porous Media, Deformable Porosity K(J) & Frictional Heating

- **Cycle:** 99 (Slot 3 — Build Slice 25)
- **Date:** 2026-12-20
- **Spec:** `vault/099-slice25-preflight.md` (from Notes 097 & 098)
- **Status:** **Complete — 26/26 `nimble test` suites (513 `[OK]`) passing** across `float64` & `float32`, Debug, Release ARC, Release ORC, `-d:nimAllocStats`, and `-march=native` (AVX2).

---

## 1. What Was Built

1. **Anisotropic SPD Porous Media & Deformable Porosity `K(J)`:**
   - `src/nim_physics/fluid/rheology.nim`: Added `dpkAnisotropicPorous`, `PorosityFeedbackKind` (`pfkNone`, `pfkKozenyCarman`, `pfkHolmesMow`), `symMat3FromPrincipal`, `evalDeformablePermeabilityScale` (with smooth pore-collapse clamp `J_eff = max(J, (1 - phi0)/(1 - phiMin))`), `solveAnisoDarcyForchheimerCoupled`, and `float64`-promoted `solveAnisoDarcyForchheimerPrincipal` (eliminating `float32` pre-rounding on high-contrast $k_1/k_2 = 10^6$ tensors).
   - `src/nim_physics/fluid/pbf_solver.nim`: Added lazily-allocated `darcyAlphaTensor: seq[SymMat3[T]]` in `PbfScratch[T]`, `hasActiveAnisoDarcy`, and 3×3 anisotropic Darcy–Brinkman diagonal/SpMV folding in `rheoDiagWorker`, `rheoSpmvWorker`, and the Darcy-only path of `applyRheologyImplicitPcg`.
   - `src/nim_physics/fluid/multiphysics_world.nim` & `src/nim_physics/fluid/fluid_multiphysics.nim`: Wired `sampleTetIdx` mapping on deformable `SoftBody` porous samples (evaluating local $J = \det(\mathbf{F})$ from `TetRest`), anisotropic/deformable Darcy–Forchheimer drag across Rigid, Soft, and Articulation bodies, and 3×3 `darcyAlphaTensor` folding into `applyMonolithicViscousPcg`.

2. **Exact Discrete Frictional Heating & Blok / Charron / Tian–Kennedy Heat Partitioning:**
   - `src/nim_physics/fluid/rheology.nim`: Added `FrictionHeatPartitionKind` (`fhpEqual`, `fhpConductivity`, `fhpCharron`, `fhpBlokPeclet`), `FrictionHeatModel[T]`, and `evalFrictionHeatPartition`.
   - `src/nim_physics/dynamics/solver.nim` & `src/nim_physics/dynamics/solver_simd.nim`: Added `frictionEnergyJ` to `SolverContact[T]` and `SolverContactWide4[T]`; accumulated exact signed midpoint tangential impulse work ($\Delta Q_t = -\tfrac{1}{2}(\mathbf{v}_t^- + \mathbf{v}_t^+)\cdot\Delta\mathbf{J}_t$) across warm-start, Gauss–Seidel iterations, and all substeps while leaving velocity updates bit-for-bit identical (`REG-1`).
   - `src/nim_physics/soft/coupling.nim`: Added `frictionEnergyJ` and sweep-speed accumulation in `SoftRigidScratch[T]` for both static positional and dynamic two-way soft–rigid contacts.
   - `src/nim_physics/fluid/multiphysics_world.nim`: Added `volumetricHeatCapacity` / `thermalEffusivity` on `SolidThermalState[T]`, `frictionHeating: FrictionHeatModel[T]` on `MultiPhysicsConfig[T]`, exact midpoint frictional work accumulation in `resolveRigidArtContacts` and `resolveSoftArtContacts`, canonical pair swap/merge of `sweepSpeedA/B` and `frictionEnergyJ` in `gatherSolidThermalEdges` (reading Rigid–Rigid from post-step `w.scratch.contacts`), and dry/wet partitioned heat injection in `applyCoupledThermalImplicitPcg` independent of `solidContactThermal.kind`.

3. **Verification Suite:**
   - `tests/test_slice25_aniso_porous_friction_heat.nim` (722 lines): Covers `APOR-1..4`, `FHEAT-1..3`, `REG-1`, `ALLOC-1`, and `DET-1` in both `float64` and `float32`.

---

## 2. Measured Numerical Invariant Results

Measured live in `-d:release --mm:arc` (plus `-d:nimAllocStats` ARC/ORC and `-march=native`):

| Gate | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|
| `APOR-1` (Refraction $k_1/k_2=100$, $SO(3)$ $k_1/k_2\le 10^6$) | `refrErr=9.899e-08 rad`, `maxSO3Err=3.581e-12`, `maxIters=16` | `refrErr=9.844e-08 rad`, `maxSO3Err=7.980e-08`, `maxIters=16` | **PASS** |
| `APOR-2` (Citardauq iso parity, Rigid/Art $\Delta P, \Delta L, \Delta E_k$) | `isoParity=2.148e-16`, `rigP_err=1.983e-16`, `rigL_err=6.951e-15`, `dKeRig=-2.080`, `dKeArt=-1.359e+04` | `isoParity=2.718e-08`, `rigP_err=7.140e-08`, `rigL_err=7.071e-07`, `dKeRig=-2.080`, `dKeArt=-1.359e+04` | **PASS** |
| `APOR-3` (Live `SoftBody` `TetRest` $K(J)$ & pore-collapse clamp) | `mapped=12/12`, `phiCol=1.00e-04`, `kCompKC=6.173e-02`, `kColHM=1.479e-08`, `pErr=0.000e+00` | `mapped=12/12`, `phiCol=1.00e-04`, `kCompKC=6.173e-02`, `kColHM=1.479e-08`, `pErr=9.419e-08` | **PASS** |
| `APOR-4` (Monolithic 3×3 Darcy–Brinkman PCG) | `itOnly=1`, `itVisc=1`, `itMono=1`, `vHigh=1.3105 > vLow=0.5311`, `dKeMono=-4.702e-03` | `itOnly=1`, `itVisc=1`, `itMono=1`, `vHigh=1.3105 > vLow=0.5311`, `dKeMono=-4.702e-03` | **PASS** |
| `FHEAT-1` (Rigid–Rigid First-Law across all `solveOrders`) | `1step=8.67e-17`, `10step=5.55e-17`, `sub4=4.16e-16`, `spin=5.86e-17`, `colSc=4.16e-16`, `colSm=4.16e-16` | `1step=0.00e+00`, `10step=1.33e-07`, `sub4=4.13e-07`, `spin=3.89e-08`, `colSc=4.13e-07`, `colSm=4.13e-07` | **PASS** |
| `FHEAT-2` (Blok/Charron/Cond/Equal + dry/wet BE parity) | `bEq=0.50`, `bCond=0.75`, `bChar=0.75`, `bBlok0=0.75`, `bBlokAdia=1.00`, `dryErr=7.53e-15`, `isoTccNoneErr=7.31e-14` | `bEq=0.50`, `bCond=0.75`, `bChar=0.75`, `bBlok0=0.75`, `bBlokAdia=1.00`, `dryErr=1.32e-04`, `isoTccNoneErr=9.97e-05` | **PASS** |
| `FHEAT-3` (SoftBody & Articulation First-Law) | `SR_dyn_err=1.18e-16 (q=2.5943 J)`, `softPosQ=1.6008 J`, `raQ=0.0619 J`, `saQ=0.2820 J` | `SR_dyn_err=3.33e-08 (q=2.5943 J)`, `softPosQ=1.6009 J`, `raQ=0.0619 J`, `saQ=0.2820 J` | **PASS** |
| `REG-1 / ALLOC-1 / DET-1` | `hash=0x0d9061ce7c57e692`, `S==T1==T4==T8==ARC==ORC==AVX2`, `(0, 0)` allocs (S & T4, ARC & ORC) | `hash=0xcafbe8747ed0f376`, `S==T1==T4==T8==ARC==ORC==AVX2`, `(0, 0)` allocs (S & T4, ARC & ORC) | **PASS** |

- **Full regression suite (`nimble test`):** **26/26 suites, 513 `[OK]` checks passed** (exit code 0).

---

## 3. Cartograph Reuse, Upgrades & Check-Ins

- **Audit:** Checked `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/universal/` (31 Nim widgets; zero duplicates; no Cartograph production deploys/releases/merges).
- **Upgraded, Validated & Checked In:**
  1. `universal-rheology3d-nim` (**`v1.5.0 -> v1.6.0`**): Added anisotropic SPD porous tensor drag (`dpkAnisotropicPorous`, `solveAnisoDarcyForchheimerCoupled`, `solveAnisoDarcyForchheimerPrincipal`), deformable porosity feedback `K(J)` (`PorosityFeedbackKind`, `evalDeformablePermeabilityScale`), and frictional heat partitioning (`FrictionHeatPartitionKind`, `FrictionHeatModel`, `evalFrictionHeatPartition`). Validated & checked in.
  2. `universal-pbf-fluid3d-nim` (**`v1.9.0 -> v1.10.0`**): Synced lazy `darcyAlphaTensor`, `hasActiveAnisoDarcy`, and 3×3 anisotropic Darcy–Brinkman diagonal/SpMV folding. Validated & checked in.
  3. `universal-fluid-coupling3d-nim` (**`v1.7.0 -> v1.8.0`**): Synced `sampleTetIdx` deformable/anisotropic porous drag across Rigid/Soft/Articulation, monolithic viscous `darcyAlphaTensor`, exact midpoint frictional work across all 4 solid–solid paths, and dry/wet partitioned heat injection in `applyCoupledThermalImplicitPcg`. Validated & checked in.

---

## 4. Next Open Questions for Cycle 100+ (Build Slice 26)

1. **Radiation View-Factor & Surface-to-Surface Gray-Body Exchange:** Extending free-surface Stefan–Boltzmann radiative cooling to pairwise solid-to-solid and fluid-to-solid gray-body radiative exchange ($Q_{ij} = \sigma F_{ij} A_i \varepsilon_{\text{eff}} (T_i^4 - T_j^4)$) linearized inside the monolithic thermal PCG with unconditional passivity and exact energy conservation.
2. **Temperature-Dependent Frictional Coefficient $\mu(T)$ & Thermal Softening / Wear Feedback:** Closing the thermomechanical loop where frictional heating feeds back into contact friction $\mu(T)$ (brake fade / ice-melting lubrication) or soft-body elastic modulus $E(T)$ without violating passivity or determinism.
3. **Two-Way Porous Capillary Imbibition / Unsaturated Richards-Equation Saturation:** Coupling dynamic wetting hysteresis (Slice 24) with anisotropic porous permeability (Slice 25) to model capillary wicking into porous solids.
