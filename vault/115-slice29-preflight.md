# 115 — Build Slice 29 Pre-Flight Spec Freeze: Conjugate Boiling, Vapor-Plume Buoyancy, Subcooled Condensation & Optical Coupling

- **Cycle:** 114 (Slot 2 — Build Slice 29 Pre-Flight Spec Freeze)
- **Date:** 2026-12-21
- **Inputs:** Note 113 (`113-conjugate-boiling-and-nukiyama-pcg.md`), Note 114 (`114-vapor-plume-condensation-and-optical-coupling.md`), live codebase audit of `src/nim_physics/fluid/{rheology,view_factors,pbf_solver,multiphysics_world}.nim`, and live combined prototype `vault/prototypes/cycle114_slice29_combined_proto.nim`.
- **Target Build Wake:** Cycle 115 (Slot 3 — Build Slice 29).

---

## 1. Executive Summary & Combined Live Prototype Verification

Build Slice 29 unifies **Part A** (3-phase conservative enthalpy `Solid -> Liquid -> Vapor`, $C^0$ Nukiyama pool boiling curve with Positive Majorant monolithic SPD thermal PCG) and **Part B** (PBF-stable void-fraction vapor buoyancy, unconditionally stable semi-implicit Harmathy / Schiller–Naumann drift-flux drag, symmetric Ranz–Marshall subcooled bulk condensation inside the same monolithic SPD thermal PCG, and vapor-fraction optical attenuation $\kappa_a(\bar{\alpha}_v)$ + Levermore–Pomraning blackbody flux-limited P1 conductance).

### Combined Live Prototype Results (`vault/prototypes/cycle114_slice29_combined_proto.nim`)

Compiled directly against live `src/nim_physics` (`math/vec3`, `determinism`, `parallel/pool`, `fluid/rheology`, `fluid/view_factors`) simulating a 24-particle 3D vertical water column above a heated copper plate ($T_w^0 = 464\text{ K}$, $C_w = 1.5\text{ J/K}$) dynamically quenching across **all 3 boiling regimes** (`Film -> Transition (negative slope) -> CHF -> Nucleate`) while a rising vapor plume condenses in a $355\text{ K}$ subcooled upper zone and updates a live `VoxelMediaGrid`:

| Metric | `float64` | `float32` | Gate |
|---|---:|---:|---|
| Zuber CHF $q''_{\text{CHF}}$ / $\Delta T_{\text{CHF}}$ | `1.1078 MW/m^2` @ `19.90 K` | `1.1078 MW/m^2` @ `19.90 K` | `BOIL-1` |
| Berenson Leidenfrost $q''_{\min}$ / $\Delta T_{\text{Leid}}$ | `19.016 kW/m^2` @ `85.94 K` | `19.016 kW/m^2` @ `85.94 K` | `BOIL-1` |
| Boiling regimes traversed dynamically | `3` (Film, Transition, Nucleate) | `3` (Film, Transition, Nucleate) | `BOIL-2` |
| Coupled First-Law `maxRelFirstLaw` | `2.056e-16` | `2.657e-09` | `BOIL-2` / `COND-1` |
| Max void-fraction buoyancy (`vbkVirtualMass`) | `1.8455 g` ($\le 2g$) | `1.8455 g` ($\le 2g$) | `PLUME-1` |
| Max flux-limited P1 / blackbody ratio | `0.6201` ($\le 1.0$) | `0.6201` ($\le 1.0$) | `OPT-1` |
| Subcooled vapor packet condensation drop | `0.002000` (100% monotone) | `0.002000` (100% monotone) | `COND-1` |
| Voxel `kappaDirtyEps` cache hits (40 steps) | `31 / 40` (`77.5%`) | `31 / 40` (`77.5%`) | `OPT-1` |
| Steady-state heap allocs (ARC & ORC) | `(0, 0)` | `(0, 0)` | `ALLOC-1` |
| Bitwise hash `S==T1==T4==ARC==ORC==AVX2` | `0x8FCF9B16C326E2D1` | `0xDE6596A0F735E490` | `DET-1` |

---

## 2. Cartograph Registry Audit & Slice 29 Widget Plan

Audited `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/universal/` before freezing the spec:
- Confirmed **zero duplicate** boiling, 3-phase enthalpy, Nukiyama curve, drift-flux buoyancy, Ranz–Marshall condensation, or vapor-optical widgets exist.
- Confirmed live checked-in versions of our reusable physics widgets:
  - `universal-rheology3d-nim` **v1.9.0** -> upgrade to **v1.10.0** in Cycle 115 (3-phase enthalpy, $C^0$ Nukiyama curve & Positive Majorant, void fraction, vapor buoyancy, Harmathy/Schiller–Naumann drag, Ranz–Marshall condensation conductance, vapor-optical $\kappa_a(\alpha_v)$ & flux-limited P1 weight).
  - `universal-pbf-fluid3d-nim` **v1.11.0** -> upgrade to **v1.12.0** in Cycle 115 (lazy `vaporFrac` + Morton permutation, incremental `dH` 3-phase Picard update, void-fraction buoyancy + semi-implicit drag in all 3 integration paths, symmetric Ranz–Marshall condensation + flux-limited P1 in `applyThermalImplicitPcg`).
  - `universal-fluid-coupling3d-nim` **v1.11.0** -> upgrade to **v1.12.0** in Cycle 115 (conjugate Nukiyama wall boiling + Positive Majorant SPD coupling in `applyCoupledThermalImplicitPcg`, incremental `dH` Picard update, and `rasterizeFluidVaporToVoxelGrid` with `kappaDirtyEps` gating).
- All widget upgrades will be validated with `cartograph validate` before `cartograph checkin` during Cycle 115.

---

## 3. Live Codebase Audit: 8 Integration Traps Caught & Solved

1. **`enthalpyFromTemp` Plateau Collapse in Picard Loop (`pbf_solver.nim:4932`, `multiphysics_world.nim:4812`):**
   - *Trap:* Both live PCG solvers currently do `thermHCur[i] = enthalpyFromTemp(tp, thermTStar[i])`. On an isothermal or narrow vaporization band ($L_{\text{vap}} = 2.257\text{ MJ/kg}$), mapping $T^* \to H^*$ loses unique `vaporFrac` or amplifies `dT` rounding by $L_{\text{vap}}/\Delta T_{\text{boil}} \sim 10^6$.
   - *Fix:* When `hasBoilingPhase(tp)` is true, perform **incremental conservative `dH` update**: `thermHCur[i] += cEff[i] * dti`, then invert `st = evalEnthalpyState3Phase(tp, thermHCur[i])` to update `thermTStar[i]` and `thermCeFF[i]`. Keep 2-phase path untouched when `latentHeatVap <= 0` (`REG-1` bit-identical).
2. **Negative-Slope Transition Boiling & Cubic Nucleate Overshoot (`multiphysics_world.nim` DB loop + `pbf_solver.nim` static wall loop):**
   - *Trap:* Naive Newton tangent breaks SPD when $\partial q''_{\text{trans}}/\partial T_w < 0$; positive secant overshoots below $T_{\text{sat}}$ on cubic nucleate shocks.
   - *Fix:* Assemble **Positive Majorant** $G_{\text{maj}} = A_{\text{eff}} \max(h_{\text{sec}}, |\partial q''/\partial T_w|)$ into both diagonal and off-diagonal `Ap`, assemble exact nonlinear residual $Q_{\text{boil}} = A_{\text{eff}} q''_{\text{boil}}(T_w - T_{\text{sat}})$ on the RHS and post-Picard flux projection, and set `maxPicard = max(24, f.cfg.thermalPicardIters)` whenever boiling is active.
3. **`f.vaporFrac` Missing from `sortParticlesMorton`, `initThermalState`, `addFluidParticle`, and `fluidStateHash` (`pbf_solver.nim`):**
   - *Trap:* Morton sorting permutes `temp`, `enthalpy`, `liquidFrac` (`pbf_solver.nim:1608-1621`); omitting `vaporFrac` scrambles vapor plumes.
   - *Fix:* Add lazy `vaporFrac*: seq[T]` on `PbfFluidSystem[T]` and `mortonTmpVaporFrac*: seq[T]` on `PbfScratch[T]`; allocate and permute only when `hasActiveBoiling()` is true; include in `fluidStateHash` only when `hasActiveBoiling()` so `REG-1` is 0-byte / 0-bit overhead.
4. **PBF Rest-Density Explosion vs Void-Fraction Buoyancy Across All 3 Step Paths (`pbf_solver.nim:5132, 5143, 5526`):**
   - *Trap:* Lowering PBF rest density $\rho_{0,i}$ for steam causes a `1602.48x` density-constraint explosion, and `stepPbfFluid` has **three** external-force loops (slab+Jacobi, slab+GS, CSR).
   - *Fix:* Keep PBF rest density fixed at $\rho_{0,\ell}$; apply `evalVaporBuoyancyAccel` ($\le g$ or $\le 2g$) + `evalSemiImplicitDragFactor` in all 3 loops, plus optional pairwise momentum-conserving liquid–vapor drag.
5. **Optically-Thin Steam Blackbody Violation in P1 Fluid-Fluid Radiation (`pbf_solver.nim`, `multiphysics_world.nim:4935`):**
   - *Trap:* When boiling lowers $\beta_R$ from $200\text{ m}^{-1}$ (liquid) to $0.5\text{ m}^{-1}$ (steam), naive Rosseland `wDiff` violates the Stefan–Boltzmann blackbody limit by `128.21x`.
   - *Fix:* Wrap `wDiff` with `evalFluxLimitedP1Weight(wDiff, volI, volJ, pm.enableFluxLimiter)` (default `enableFluxLimiter = false` for Slice 28 bit-identity; `true` caps $w_{\text{eff}} \le \min(V_i, V_j)^{2/3}$).
6. **Subcooled Bulk Condensation Stiffness & Energy/Mass Conservation (`pbf_solver.nim`, `multiphysics_world.nim`):**
   - *Trap:* Explicit condensation latent-heat sources overshoot $f_v < 0$ or $T_j > T_{\text{sat}}$.
   - *Fix:* Inject symmetric positive Ranz–Marshall pairwise conductance $G_{\text{cond},ij} \ge 0$ directly into the monolithic SPD thermal PCG matrix + post-Picard pairwise flux projection, preserving First-Law energy to machine precision and monotone $f_v$ decay.
7. **Dynamic Voxel Optical Refresh Thrashing (`multiphysics_world.nim:815`, `view_factors.nim:653`):**
   - *Trap:* Re-tracing BVH rays every substep on tiny $\Delta \alpha_v$ wastes compute; binary occupancy cannot represent graded steam plumes.
   - *Fix:* Add zero-alloc `rasterizeFluidVaporToVoxelGrid` using reusable `alphaSumBuf` & `prevKappaBuf` on `MultiPhysicsCoupler[T]` (or `VoxelMediaGrid[T]`), flipping `enc.mediaDirty = true` only when $\max_c |\kappa_c^{\text{new}} - \kappa_c^{\text{prev}}| > \kappa_{\text{dirtyEps}}$.
8. **`float32` Landmark Overflow & Cross-ISA Determinism (`config.nims`):**
   - *Trap:* Computing Rohsenow $\mu_\ell^3, L_{\text{vap}}^2$ in `float32` overflows/underflows; FMA contraction diverges SSE2 vs AVX2.
   - *Fix:* Precompute all Nukiyama landmarks in `float64` inside `precomputeBoilingCurve`, accumulate PCG dot products in `float64` (`thermDetDot`), and verify `S == T1 == T4 == T8 == ARC == ORC == AVX2` under `-ffp-contract=off`.

---

## 4. Frozen Module-by-Module API Specification

### 4.1 `src/nim_physics/fluid/rheology.nim` (Cartograph `universal-rheology3d-nim` v1.10.0)
- **3-Phase Enthalpy:**
  - `ThermalPhase3Def*[T: SomeFloat]` (or backward-compatible optional fields on `ThermalPhaseDef[T]`: `latentHeatVap*: T = T(0)`, `tBoilLo*: T = T(373.15)`, `tBoilHi*: T = T(373.65)`, `specificHeatVapor*: T = T(2080.0)`, `conductivityVapor*: T = T(0.025)` — adding defaulted fields to `ThermalPhaseDef[T]` keeps every existing `PbfConfig` / `FluidPhaseDef` initializer 100% source- and bit-compatible!).
  - `EnthalpyState3Phase*[T: SomeFloat]` with `temp`, `liquidFrac`, `vaporFrac`, `dH_dT`.
  - `hasBoilingPhase*`, `enthalpyFromTemp3Phase*`, `evalEnthalpyState3Phase*`, `evalPhaseConductivity3Phase*`.
- **Nukiyama Pool Boiling Curve:**
  - `BoilingRegime* = enum brSubcooled, brNucleate, brTransition, brFilm`
  - `NukiyamaBoilingDef*[T: SomeFloat]`, `defaultNukiyamaBoiling*[T]()`, `waterAtmNukiyamaBoiling*[T]()`, `precomputeBoilingCurve*[T](b: var NukiyamaBoilingDef[T])`, `evalNukiyamaFluxAndMajorant*[T](b: NukiyamaBoilingDef[T]; tWall: T)`.
- **Vapor Plume, Drag, Condensation & Optical Coupling:**
  - `VaporBuoyancyKind* = enum vbkNone, vbkMixtureBoussinesq, vbkVirtualMass`
  - `VaporPlumeDef*[T: SomeFloat]`, `defaultVaporPlume*[T]()`, `evalVoidFraction*`, `evalVaporBuoyancyAccel*`, `evalHarmathyTerminalVel*`, `evalSemiImplicitDragFactor*`, `evalRanzMarshallCondConductance*`.
  - `VaporOpticalDef*[T: SomeFloat]`, `defaultVaporOptical*[T]()`, `evalVaporOpticalKappa*`, `evalVaporOpticalBeta*`, `evalFluxLimitedP1Weight*`.
  - Extend `ParticipatingMediaDef[T]` with `enableFluxLimiter*: bool` (default `false` for Slice 28 bit-identity).

### 4.2 `src/nim_physics/fluid/pbf_solver.nim` (Cartograph `universal-pbf-fluid3d-nim` v1.12.0)
- Add `boiling*: NukiyamaBoilingDef[T]`, `vaporPlume*: VaporPlumeDef[T]`, `vaporOptical*: VaporOpticalDef[T]` (all default-disabled) to `PbfConfig[T]` and `FluidPhaseDef[T]`.
- Add lazy `vaporFrac*: seq[T]` to `PbfFluidSystem[T]` and `mortonTmpVaporFrac*: seq[T]` to `PbfScratch[T]`.
- Helpers: `hasActiveBoiling*`, `hasActiveVaporPlume*`, `hasActiveCondensation*`, `hasActiveVaporOptical*`, `setParticleVaporFrac*`.
- Permute `vaporFrac` in `sortParticlesMorton` when `f.vaporFrac.len == n`; hash `vaporFrac` in `fluidStateHash` only when `hasActiveBoiling()`.
- Apply `evalVaporBuoyancyAccel` + `evalSemiImplicitDragFactor` in all 3 `stepPbfFluid` integration paths (slab+Jacobi, slab+GS, CSR).
- Upgrade `applyThermalImplicitPcg`: incremental `dH` 3-phase Picard update when `hasActiveBoiling()`, static-wall Nukiyama Positive Majorant boiling, symmetric Ranz–Marshall fluid–fluid condensation edges, and flux-limited P1 weight when `enableFluxLimiter` or `vaporOptical.enabled`.

### 4.3 `src/nim_physics/fluid/multiphysics_world.nim` (Cartograph `universal-fluid-coupling3d-nim` v1.12.0)
- Upgrade `applyCoupledThermalImplicitPcg`:
  - Dynamic-boundary fluid–solid Nukiyama boiling with Positive Majorant $G_{\text{maj}}$ on both solid and fluid diagonals + `Ap` coupling + exact post-Picard flux projection.
  - Incremental `dH` 3-phase Picard update when `f.hasActiveBoiling()`, with `maxPicard = max(24, f.cfg.thermalPicardIters)`.
  - Symmetric Ranz–Marshall fluid–fluid condensation conductance + flux-limited P1 conductance.
- Add zero-alloc `rasterizeFluidVaporToVoxelGrid` (updating `VoxelMediaGrid.kappa` from per-voxel average void fraction $\bar{\alpha}_v$ and setting `enc.mediaDirty = true` only when $\max_c |\Delta \kappa_c| > \kappa_{\text{dirtyEps}}$).

---

## 5. Unified Numerical Verification & Test Gate Plan (`tests/test_slice29.nim`)

| Gate | Description | Pass Criterion (`f64` / `f32`) |
|---|---|---|
| `BOIL-1` | 3-phase enthalpy monotonicity + 1D Neumann–Stefan vaporization front + $C^0$ Nukiyama water @ 1 atm landmarks | Front err `< 0.5%`; CHF `1.1078 MW/m^2` @ `19.9 K`; Leid `19.016 kW/m^2` @ `85.9 K`; $C^0$ jumps `< 1e-7` / `< 1e-4` |
| `BOIL-2` | Coupled solid-wall quench across Film -> Transition (negative slope) -> CHF -> Nucleate in monolithic SPD PCG | All 3 regimes visited; SPD PCG converges; First-Law `< 1e-13` / `< 1e-5` |
| `PLUME-1` | Void-fraction $\alpha_v(f_v; S)$ + PBF-stable `vbkMixtureBoussinesq` ($\le g$) & `vbkVirtualMass` ($\le 2g$) | Zero PBF density explosion; `maxBuoy <= 2.001g` |
| `PLUME-2` | Harmathy ($0.2397\text{ m/s}$) / Schiller–Naumann semi-implicit drag on stiff $d_b = 0.2\text{ mm}$ bubbles | Unconditionally stable; terminal vel match `< 1e-3`; pairwise momentum conservation `< 1e-13` / `< 1e-5` |
| `COND-1` | Symmetric Ranz–Marshall subcooled bulk condensation in monolithic SPD PCG | Monotone $f_v$ decay; exact finite-bath equilibrium; First-Law `< 1e-13` / `< 1e-5` |
| `OPT-1` | Vapor-fraction $\kappa_a(\bar{\alpha}_v)$ voxel rasterization + `kappaDirtyEps` gating + flux-limited P1 | `q_lim <= q_BB` strictly; `>= 50%` voxel cache hits; Rosseland bit-identity when `enableFluxLimiter=false` |
| `REG-1` | Slice 28 vacuum & participating-media regression when boiling/plume disabled | 100% bitwise-identical hashes & 0-byte `vaporFrac` overhead |
| `ALLOC-1` | Steady-state heap allocations under `-d:nimAllocStats` (`--mm:arc` & `--mm:orc`) | Strict `(0, 0)` allocations/deallocations |
| `DET-1` | Cross-thread, cross-MM, cross-ISA determinism | Exact bitwise equality `S == T1 == T4 == T8 == ARC == ORC == AVX2` |

---

## 6. Build Slice 29 Implementation Checklist (Cycle 115, Slot 3)

1. Implement Section 4.1 in `src/nim_physics/fluid/rheology.nim`.
2. Implement Section 4.2 in `src/nim_physics/fluid/pbf_solver.nim`.
3. Implement Section 4.3 in `src/nim_physics/fluid/multiphysics_world.nim`.
4. Add `tests/test_slice29.nim` covering all 9 gates (`BOIL-1..2, PLUME-1..2, COND-1, OPT-1, REG-1, ALLOC-1, DET-1`) in both `float32` and `float64`.
5. Run full `nimble test` + `--mm:orc` + `-d:nimAllocStats` + `-march=native` verification.
6. Upgrade, `cartograph validate`, and `cartograph checkin` `universal-rheology3d-nim` v1.10.0, `universal-pbf-fluid3d-nim` v1.12.0, and `universal-fluid-coupling3d-nim` v1.12.0.
7. Record Build Slice 29 results in `vault/116-slice29-build-results.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, and increment `cycle` + `builds_completed` in `vault/CYCLE_STATE.json`.
