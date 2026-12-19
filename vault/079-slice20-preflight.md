# 079 — Build Slice 20 Pre-Flight Spec Freeze: Monolithic Fluid–Solid Implicit Viscosity, Dynamic-Boundary Granular Friction & Thermal/Phase-Change SPH Rheology

**Cycle:** 78 (Slot 2 — Pre-Flight Spec Freeze for Build Slice 20 / Cycle 79)
**Date:** 2026-12-19
**Builds on:** Notes `076` (Slice 19 build results), `077` (Monolithic SPD fluid–solid viscosity & dynamic-boundary granular friction), `078` (Thermal/phase-change SPH rheology & CRBA dense Cholesky articulation preconditioning)
**Live Verification Prototype:** `vault/prototypes/slice20_preflight_verify.nim` (Nim 2.4.4, `-d:release --mm:arc` & `--mm:orc`, `-ffp-contract=off`, `float32` & `float64`)

---

## 1. Executive Summary

Build Slice 20 (Cycle 79, Slot 3) lands three tightly integrated, opt-in capabilities across Layer 6 (`src/nim_physics/fluid/`) and three upgraded Cartograph widgets while preserving **100% backward compatibility** and bitwise-identical golden hashes across all 19 existing `nimble test` suites:

1. **Monolithic SPD Fluid–Dynamic-Solid Implicit Viscosity PCG + Dense CRBA Articulation Cholesky (`multiphysics_world.nim`):**
   - Replaces unstable frozen-$v_b$ boundary viscosity with a single monolithic SPD PCG solve over `(fluid + dynamic rigid + dynamic soft + dynamic articulation)` when `MultiPhysicsConfig.enableMonolithicViscosity == true`.
   - Exact $6\times 6$ SPD rigid-body Cholesky block (`factorSpd6` / `solveSpd6`), exact $3\times 3$ soft-vertex block (`invertSymMat3`), and exact $O(N_{\text{pairs}} + L\,n_{\text{dof}})$ CRBA assembly of $\mathbf{M}_{\text{art}} + \mathbf{D}_{\text{art}}$ via link-local effective spatial inertia $\mathbf{I}_\ell^{\text{eff}} = \mathbf{I}_\ell^{\text{sp}} + \mathbf{D}_\ell^{\text{sp}}$ + dense $n_{\text{dof}}\times n_{\text{dof}}$ Cholesky preconditioning (fallback to diagonal if $n_{\text{dof}} > 32$ or non-SPD).
   - Unconditionally stable across 100:1 light solids and $\mu = 10^4\,\text{Pa}\cdot\text{s}$ with exact rigid-body rotation nullspace, monotonic kinetic energy dissipation, exact linear/angular momentum conservation, `0.00 allocs/step`, and bitwise-exact `serial == T=1..8`.
2. **Dynamic-Boundary Macklin (2014) Granular Coulomb Friction (`multiphysics_world.nim`):**
   - Opt-in `enableDynamicBoundaryGranular: bool = false` running alongside fluid–fluid `applyMacklinGranularFriction`, computing impulse-space static/kinetic Coulomb friction against dynamic rigid, soft, and articulation boundary samples with **Macklin (2014) Eq. (11) $1/n_{\text{contacts}}$ Jacobi averaging** and equal-and-opposite solid impulses ($-\mathbf{J}_{\text{pos}} / \Delta t_{\text{sub}}$).
3. **Thermal / Phase-Change SPH Rheology & Two-Way Fluid–Solid Heat Transfer (`rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`):**
   - Pure-math constitutive primitives in `rheology.nim` (`ThermalPhaseDef[T]`, `ThermalViscDef[T]`, `EnthalpyState[T]`, `clearyConductance`, `enthalpyFromTemp`, `evalEnthalpyState`, `evalThermalViscosity`: Arrhenius, VFT, and mushy-zone Carman–Kozeny $\mu(T, f_l) + \tau_{y,s}(1 - f_l)$).
   - Cleary & Monaghan (1999) harmonic-mean SPH thermal conduction in **increment form ($\Delta T$-PCG)** avoiding `float32` Kelvin-offset stalling, plus Voller & Prakash (1987) **conservative Newton–Picard latent-heat enthalpy PCG** (updating enthalpy conservatively from converged implicit pairwise fluxes — never explicit post-updates).
   - Opt-in two-way fluid–solid thermal coupling (`enableSolidThermalCoupling: bool = false`) coupling dynamic rigid/soft/articulation thermal nodes (or isothermal walls when $C_{\text{solid}} = 0$) directly into the same SPD $\Delta T$-PCG so total thermal energy $E_{\text{th}} = \sum m_i H_i + \sum C_s T_s$ is conserved to machine precision.

---

## 2. Live Codebase Audit & Integration Traps Caught

Auditing `src/nim_physics/fluid/{rheology,pbf_solver,multiphysics_world}.nim`, `src/nim_physics/dynamics/{arena,spatial,articulation}.nim`, and `src/nim_physics/math/mat3.nim` caught **7 live traps** before implementation:

1. **`BodySim[T]` stores `invMass` / `invInertiaBody` / `invInertiaWorld`, not `mass` / `inertiaWorld`:**
   - Compute exact world-space rigid inertia directly from `sim.rot` and `sim.invInertiaBody`: $\mathbf{I}_{w,r} = \mathbf{R}\,\operatorname{diag}(1/I_{bx}^{-1}, 1/I_{by}^{-1}, 1/I_{bz}^{-1})\,\mathbf{R}^T$ (guarding locked axes where `invInertiaBody[k] <= 0`), avoiding 3×3 matrix inversion precision loss. Static/kinematic bodies (`kind != btDynamic or invMass <= 0`) stay frozen and enter only the fluid RHS/diagonal.
2. **Double-viscosity trap in `stepMultiPhysicsImpl` (lines 2197–2200 & Step 8):**
   - `stepMultiPhysicsImpl` currently invokes standalone `applyRheologyImplicitPcg(f, subDt, useSlab, pool)` at line 2198 AND explicit central Monaghan–Cleary boundary viscosity at Step 8 (`doVisc`).
   - **Rule:** When `c.cfg.enableMonolithicViscosity and dbCount > 0 and f.hasActiveRheology()`, skip standalone `applyRheologyImplicitPcg` and Step 8 `doVisc`, and run `applyMonolithicViscousPcg` once to solve the coupled fluid + dynamic-solid system without double-counting.
3. **Thermal array permutation on Morton Z-sort & golden-hash preservation:**
   - When `f.isThermal` (or `f.hasActiveThermal()`), `f.temp`, `f.enthalpy`, and `f.liquidFrac` MUST be permuted inside `sortParticlesMorton` using pre-allocated zero-alloc `mortonTmpTemp`, `mortonTmpEnthalpy`, `mortonTmpLiquidFrac`, and hashed inside `fluidStateHash` **only when thermal is active** (leaving all 19 non-thermal test suites 100% bitwise identical).
4. **Live `spatial.nim` & `mat3.nim` API names:**
   - Composite spatial inertia pull-up is `transformInertiaToParent` (not `transformInertiaInv`); 6×6 SPD Cholesky is already available as `factorSpd6` / `solveSpd6`; `Mat3[T]` stores `cols: array[3, Vec3[T]]` (not `c0/c1/c2`), identity is `identity3[T]()`, and kernel init is `initFluidKernel[T](h, kind)`.
5. **Articulation `ajFixed` links, `armature`, and `floatingBase` layout:**
   - Total DOF count is `nDof = (if art.floatingBase: 6 else: 0) + art.nV`. `ajFixed` links have 0 DOF but still carry boundary damping $\mathbf{D}_\ell^{\text{sp}}$ that pulls up to parent links via `transformInertiaToParent`. Joint DOFs add `link.armature` to the diagonal of $\mathbf{M}_{\text{art}} + \mathbf{D}_{\text{art}}$.
   - Avoid nested `proc` closures over `var seq[T]` in ARC/ORC (memory-safety compile error); use zero-alloc `template` or flat helper procs.
6. **Soft-body pinned vertices (`invMass[v] == 0`):**
   - Pinned vertices have infinite mass and frozen velocity; exclude them from monolithic PCG unknowns (they contribute only to fluid RHS and fluid diagonal).
7. **Deterministic parallel dot reductions:**
   - Every inner product in monolithic viscous PCG and thermal/enthalpy PCG MUST use 64-element chunk summation into pre-allocated `pcgChunkSums` followed by sequential chunk accumulation, guaranteeing bitwise-identical `serial == T=1 == T=2 == T=4 == T=8`.

---

## 3. Frozen Public API & Data Layouts

### 3.1 `src/nim_physics/fluid/rheology.nim` (reusing `universal-rheology3d-nim` v1.1.0)
- `ThermalViscKind* = enum tvkNone, tvkArrhenius, tvkVft, tvkMushyZone`
- `ThermalPhaseDef*[T: SomeFloat]`: `enabled: bool`, `conductivity, specificHeat, latentHeat, tSolidus, tLiquidus, tRef: T`
- `ThermalViscDef*[T: SomeFloat]`: `kind: ThermalViscKind`, `muRef, tRef, activationTemp, vftT0, mushyFactor, mushyYieldMax, muMin, muMax: T`
- `EnthalpyState*[T: SomeFloat]`: `temp, liquidFrac, dH_dT: T`
- Pure `func`s: `defaultThermalPhase[T]()`, `defaultThermalVisc[T]()`, `clearyConductance[T](kI, kJ)`, `enthalpyFromTemp[T](tp, temp)`, `evalEnthalpyState[T](tp, H)`, `evalThermalViscosity[T](tv, temp, liquidFrac)`.

### 3.2 `src/nim_physics/fluid/pbf_solver.nim` (reusing `universal-pbf-fluid3d-nim` v1.5.0)
- Add to `FluidPhaseDef[T]` & `PbfConfig[T]`:
  - `thermal*: ThermalPhaseDef[T]` (default `enabled: false`)
  - `thermalVisc*: ThermalViscDef[T]` (default `kind: tvkNone`)
  - `thermalMaxIters*: int = 60`, `thermalTol*: T = 1e-6 (f32) / 1e-12 (f64)`, `thermalPicardIters*: int = 6`
- Add to `PbfFluidSystem[T]` (lazily allocated only when thermal enabled):
  - `temp*, enthalpy*, liquidFrac*: seq[T]`
  - `lastThermalIters*: int`
- Add to `PbfScratch[T]` (lazily allocated, `0.00 allocs/step` steady state):
  - `thermB*, thermDiag*, thermDt*, thermR*, thermZ*, thermP*, thermAp*, thermCeFF*, thermTStar*: seq[T]`
  - `mortonTmpTemp*, mortonTmpEnthalpy*, mortonTmpLiquidFrac*: seq[T]`
- Public helpers:
  - `hasActiveThermal*[T](f: PbfFluidSystem[T]): bool`
  - `setParticleTemperature*[T](f: var PbfFluidSystem[T]; idx: int; temp: T)`
  - `initThermalState*[T](f: var PbfFluidSystem[T]; defaultTemp: T)`
  - `applyThermalImplicitPcg*[T](f: var PbfFluidSystem[T]; subDt: T; useSlab: bool; pool: ptr ForkJoinPool): int`
- In rheology evaluation: when thermal viscosity is active (`tv.kind != tvkNone`), combine `evalThermalViscosity(tv, f.temp[i], f.liquidFrac[i])` into `rheoMuEff[i]` (and add `extraYield * papFactor(regM, gdot)` when viscoplastic yield is active).

### 3.3 `src/nim_physics/fluid/multiphysics_world.nim` (reusing `universal-fluid-coupling3d-nim` v1.3.0)
- Add to `MultiPhysicsConfig[T]` (all opt-in, default `false`):
  - `enableMonolithicViscosity*: bool = false`
  - `monolithicViscMaxIters*: int = 80`
  - `monolithicViscTol*: T = 1e-5 (f32) / 1e-9 (f64)`
  - `enableDynamicBoundaryGranular*: bool = false`
  - `enableSolidThermalCoupling*: bool = false`
- Solid thermal metadata on bindings (`RigidThermalState[T]`, `ArtLinkThermalState[T]`, `SoftThermalState[T]`): `enabled: bool`, `temp: T`, `heatCapacity: T` (`0` = isothermal Dirichlet boundary), `conductivity: T`.
- Zero-alloc monolithic PCG scratch on `MultiPhysicsCoupler[T]`:
  - Per-rigid 6D vectors (`rPcgX, rPcgB, rPcgR, rPcgZ, rPcgP, rPcgAp`) + `rChol6: seq[Cholesky6[T]]`
  - Per-soft-vertex 3D SoA + `sDiagInv: seq[seq[SymMat3[T]]]`
  - Per-articulation flat DOF vectors (`aPcgX, aPcgB, aPcgR, aPcgZ, aPcgP, aPcgAp`) + `aDLinkSp, aIcBuf: seq[seq[SpatialInertia[T]]]` + `aCrbaA, aCholL, aCholY: seq[seq[T]]` + `aUseChol: seq[bool]`
  - Granular dynamic-boundary contact counter `granDbCount: seq[int32]` + position delta accumulator `granDbDp: seq[Vec3[T]]`.

---

## 4. Pre-Flight Empirical Verification (`slice20_preflight_verify.nim`)

Verified on Nim 2.4.4 (`-d:release --mm:arc` and `--mm:orc`, `-ffp-contract=off`, `float64` & `float32`):

| Check | `float64` (ARC & ORC) | `float32` (ARC & ORC) | Status |
|---|---|---|---|
| CRBA Fixed-Base 8-link (`nd=9`, rev+pris+sph+fixed+armature) | `asmErr=3.553e-14`, `symErr=0.000e+00`, `solveRes=4.844e-13` | `asmErr=7.629e-06`, `symErr=0.000e+00`, `solveRes=1.351e-04` | PASS |
| CRBA Floating-Base 8-link (`nd=14`, rev+pris+sph+fixed+armature) | `asmErr=2.842e-14`, `symErr=1.421e-14`, `solveRes=1.394e-12` | `asmErr=1.144e-05`, `symErr=7.629e-06`, `solveRes=1.173e-03` | PASS |
| Thermal $\Delta T$-PCG + Coupled Solid ($T_0=1000\,\text{K}$, $\text{Fo}>5$) | `iters=5`, `|dE|/E=0.000e+00`, `dmpViol=0.000e+00`, `ser==par:true` | `iters=3`, `|dE|/E=0.000e+00`, `dmpViol=0.000e+00`, `ser==par:true` | PASS |
| Enthalpy Roundtrip + Mushy/Arrhenius $\mu(T, f_l)$ | `T_s=260.00(fl=0,mu=1342.8)`, `T_m=273.00(fl=0.50)`, `T_l=290.00(fl=1,mu=0.0074)` | Identical to 4 digits (`>1.8e5x` contrast) | PASS |

---

## 5. Frozen Build Slice 20 Verification Gates (`tests/test_slice20.nim`)

All gates must pass for **both `float32` and `float64`**, Debug & Release, `--mm:arc` & `--mm:orc`, with **all 19 existing test suites untouched**:

- **MV-1 (Monolithic Stability & Energy Dissipation):** Lightweight dynamic rigid ($m_R = 0.005\,\text{kg}$, 100:1 light), soft tetrahedron (with pinned vertex), and floating articulation in $\mu = 10^4\,\text{Pa}\cdot\text{s}$ fluid: $\text{KE}_1 \le \text{KE}_0$ strictly, no NaN/Inf, solid velocity locks cleanly to stream.
- **MV-2 (Momentum Conservation & Rigid-Rotation Nullspace):** Free-space fluid + dynamic rigid + soft + articulation monolithic PCG: $|\Delta\mathbf{P}|, |\Delta\mathbf{L}| \le 10^{-8}$ (`f64`) / $10^{-3}$ (`f32`); rigid-body rotation residual $\le 10^{-13}$ (`f64`) / $10^{-4}$ (`f32`).
- **MV-3 (Articulation CRBA Dense Cholesky Preconditioner):** Exact assembly error vs $O(L)$ `(M+D)*e_k` $\le 10^{-12}$ (`f64`) / $10^{-4}$ (`f32`); $\ge 2.5\times$ PCG iteration reduction over diagonal preconditioner on an 8–16 link chain.
- **MV-4 (Parallel Determinism & Zero-Alloc):** Bitwise-exact `serial == T=1 == T=4 == T=8` state hash and `0.00 allocs/step` steady state under ARC & ORC.
- **DG-1 (Dynamic-Boundary Granular Conservation & Dissipation):** Free-space oblique grain impact on dynamic rigid/soft/articulation boundaries with `1/nContacts` Jacobi averaging: $|\Delta\mathbf{P}| \le 10^{-13}$ (`f64`) / $10^{-4}$ (`f32`), $\Delta\text{KE} < 0$.
- **DG-2 (Accelerating Tray Coulomb Transition):** $\mu_s = 0.7, \mu_k = 0.55$: exact static stick (`slip <= 1e-6`) for $a < \mu_s g$, kinetic slide velocity within `< 1%` of $\mu_k g t$ for $a > \mu_s g$.
- **TH-1 (High-Fo Cleary–Monaghan $\Delta T$-PCG):** $\text{Fo} > 5$ at $T_0 = 1000\,\text{K}$: unconditionally stable, exact DMP (`0.0` violation within roundoff), $|\Delta E_{\text{th}}|/E_{\text{th}} \le 10^{-12}$ (`f64`) / $10^{-5}$ (`f32`).
- **TH-2 (Stefan Solidification Enthalpy PCG):** Conservative Newton–Picard latent-heat enthalpy PCG matches analytical 1D Stefan front $s(t) = 2\lambda\sqrt{\alpha t}$ within `< 5%` and conserves total enthalpy within $10^{-11}$ (`f64`) / $10^{-5}$ (`f32`).
- **TH-3 (Coupled Thermal–Viscous–Solid Multiphysics):** Two-way fluid–solid heat transfer + mushy-zone/Arrhenius $\mu(T, f_l)$ feeding monolithic viscous PCG across $\ge 10^4\times$ viscosity contrast: simultaneous thermal energy conservation, linear/angular momentum conservation, `0.00 allocs/step`, and bitwise-exact `T=1 == T=4`.

---

## 6. Cartograph Reuse & Upgrade Execution Plan (Cycle 79)

- **Departments:** `.cartograph/departments/` has only `woodworking` (no physics department).
- **Widget upgrades (validate + checkin after all gates pass; zero production deployment/release/merge changes):**
  1. `universal-rheology3d-nim` (`v1.0.0 -> v1.1.0`): Add `ThermalPhaseDef`, `ThermalViscDef`, `EnthalpyState`, `clearyConductance`, `enthalpyFromTemp`, `evalEnthalpyState`, `evalThermalViscosity` + unit tests + example.
  2. `universal-pbf-fluid3d-nim` (`v1.4.0 -> v1.5.0`): Add opt-in Cleary–Monaghan $\Delta T$-PCG & conservative Newton–Picard latent-heat enthalpy PCG + thermal viscosity hook.
  3. `universal-fluid-coupling3d-nim` (`v1.2.0 -> v1.3.0`): Add monolithic SPD fluid–solid viscous PCG (with 6×6 rigid Cholesky & CRBA dense $n_{\text{dof}}\times n_{\text{dof}}$ articulation Cholesky), two-way fluid–solid thermal coupling, and dynamic-boundary Macklin granular friction with `1/nContacts` averaging.
  4. `universal-featherstone-aba-nim`: Reused read-only (`Articulation[T]`, `SpatialInertia[T]`, `transformInertiaToParent`, `factorSpd6`).
