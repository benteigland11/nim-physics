# 083 — Build Slice 21 Pre-Flight Spec Freeze: Thermal Buoyancy, Conservative Marangoni & Free-Surface Thermal BCs

**Cycle:** 82 (Slot 2 — Build Slice 21 Pre-Flight Spec Freeze)
**Date:** 2026-12-19
**Target Build:** Cycle 83 (Slot 3 — Build Slice 21)
**Prototype:** `vault/prototypes/cycle82_slice21_preflight_proto.nim`
**Prior Research:** `081-thermal-buoyancy-and-marangoni-thermocapillary-sph.md` (Cycle 80), `082-thermal-surface-bcs-and-coupled-thermal-multiphysics.md` (Cycle 81)

---

## 1. Live Codebase Audit: 11 Integration Traps Caught Before Coding

Audited live `src/nim_physics/fluid/rheology.nim` (342 lines), `pbf_solver.nim` (4,026 lines), `multiphysics_world.nim` (4,158 lines), and `src/nim_physics.nim` (37 lines), catching 11 concrete traps that would have caused silent bugs, momentum leaks, or 2× force errors in Build Slice 21:

1. **Trap 1 (CRITICAL — 2× Factor Reconciliation Between Note 081 & Note 082):**
   - In Cycle 80's `cycle80_buoyancy_marangoni_proto.nim`, the calibration slab had **two** free surfaces (top `iy = ny - 1` and bottom `iy = 0`) without a bottom wall, so `sum_{iy=0..ny-1} |grad1| * dx = 0.99831` was **2×** a single free surface (`0.499157`).
   - On a **single** free surface (top free surface + 3-layer static bottom wall, verified in `cycle82_slice21_preflight_proto.nim` Test 1), the exact unified surface delta function for **both** Conservative CSS Marangoni and Bierwisch (2021) thermal surface BCs is:
     $$\delta_i = \frac{2\,|\nabla 1_i|}{\Xi_1}, \qquad \Xi_1 = 1.0 \quad (\text{exact } 0.99831 \text{ for Wendland C2 at } H = 2.1\Delta x)$$
   - Using $\delta_i = |\nabla 1_i|$ without the factor of 2 would halve Marangoni traction on every real single-free-surface basin! With $\delta_i = 2|\nabla 1_i|/\Xi_1$, Test 1 confirms `sum(V*delta)/A_top = 0.997606` (`0.239%` err) AND single-surface CSS traction `-10.8721 Pa` vs `-10.0000 Pa` (`max|a_y| = 1.416e-16` f64 / `7.876e-07` f32).

2. **Trap 2 (CRITICAL — Symmetric Volume-Fraction Pass B for Non-Boussinesq `tbkThermalExpansion`):**
   - Single-phase `pbfPassBWorker` / `simdPassBWorker` computes `(dLam[i] + dLam[j]) * invRho0` with a scalar `invRho0`. Naively substituting per-particle `invRho0[i]` breaks pairwise antisymmetry whenever $T_i \neq T_j$, leaking linear momentum (`|dP| = 2.098e-04` in Test 2!).
   - **Exact fix:** Precompute per-particle thermally expanded rest volume $V_{0,i}(T_i) = m_i / \rho_{0,i}(T_i)$ into `scratch.thermVol0[i]` once per substep, keep boundary volume strictly geometric ($V_b = \psi_b / \rho_{0,\text{ref}}$, Note 082 Trap 3), evaluate $C_i = \sum_j V_{0,j} W_{ij} + \sum_b V_b W_{ib} - 1$, and use the **symmetric** Pass B update:
     $$\Delta \mathbf{p}_i = w_i \sum_j \left(\Delta\lambda_i V_{0,j} + \Delta\lambda_j V_{0,i}\right) \nabla_i W_{ij} + w_i \Delta\lambda_i \sum_b V_b \nabla_i W_{ib}$$
   - Verified in Test 2 on a non-uniformly heated 3D droplet: `|dP| = 4.277e-19`, `|dL| = 1.696e-21` (`f64`) and `|dP| = 2.579e-10`, `|dL| = 8.640e-14` (`f32`) — **exact machine precision** (15 orders of magnitude better than naive Pass B in `f64`).
   - Zero overhead when `buoyancy.kind != tbkThermalExpansion`: default `simdPassAWorker` / `simdPassBWorker` fast path remains untouched.

3. **Trap 3 (Multiple Prediction & Density Paths Across `pbf_solver.nim` and `multiphysics_world.nim`):**
   - `pbf_solver.nim` has `stepSubstepSlab` (line 3432) and `stepSubstepCsr` (line 3701) plus `solveGaussSeidelIter`, AND `multiphysics_world.nim` has its own inline gravity prediction (line 3516) and its own `unifiedSlabPassAWorker` / `unifiedPassAWorker`.
   - **Fix:** Centralize Boussinesq acceleration injection and `thermVol0` preparation in helpers invoked by ALL three paths (`stepSubstepSlab`, `stepSubstepCsr`, and `multiphysics_world.nim`'s fluid substep).

4. **Trap 4 (`hasActiveThermal()` & `if ki > T(0)` Gate Blocking Lumped Radiative/Convective Cooling):**
   - In `pbf_solver.nim` (line 747, 2931, 3000, 3060) and `multiphysics_world.nim` (line 3267), `hasActiveThermal()` only checks `thermal.enabled`, and all flux accumulation is guarded by `if ki > T(0):`.
   - **Fix:** Extend `hasActiveThermal()` to return true when `thermal.enabled` OR `thermalSurfaceBc.enabled` (single-phase or multiphase). Evaluate Robin/Stefan–Boltzmann/flux diagonal, RHS, SpMV, and conservative enthalpy terms **outside** `if ki > T(0):` so zero-conduction lumped radiation/convection tests work seamlessly.

5. **Trap 5 (Picard Loop Activation & `float32` Relative Tolerance in Both Thermal Solvers):**
   - Both `applyThermalImplicitPcg` (line 3148, 3269) and `applyCoupledThermalImplicitPcg` (line 3267) only run `maxPicard > 1` when `hasLatent` is true, and stop on fixed `maxDt <= 1e-4` (`f32`) which stalls at $T \sim 1000\text{ K}$ (Note 082 Trap 2).
   - **Fix:** Set `let needsPicard = hasLatent or hasActiveRadiation(f)`, update `thermTStar[i]` from `evalEnthalpyState(tp, thermHCur[i])` whenever `needsPicard` is true, and stop on relative tolerance `maxRelDt <= (when T is float32: T(1e-5) else: T(1e-10))` where `relDt = abs(dti) / max(abs(tStar[i]), T(1))`.

6. **Trap 6 (Shared Boundary-Masked $\nabla 1_i$ & $\delta_i$ Across Marangoni and Thermal Surface BCs):**
   - Compute `surfGrad1X/Y/Z` and `surfDelta` **once per substep** whenever `hasActiveMarangoni(f)` OR `hasActiveThermalSurfaceBc(f)`, using committed `pos`, geometric fluid volume $V_{0,j}$, static boundary $V_b = \psi_b / \rho_{0,\text{ref}}$, and (in `multiphysics_world.nim`) dynamic solid boundary $V_b = \text{dbPsi}_b / \rho_{0,\text{ref}}$.
   - Threshold `gLen * h >= surfaceGradMin` (`0.05` default) zeroes interior `surfDelta[i]` identically.

7. **Trap 7 (Substep Ordering — Marangoni Before Implicit Viscosity & Solid Flush):**
   - Substep order after density commit (`pos = pred`, `vel = (pred - pos0) / subDt`):
     1. Compute shared `surfGrad1` + `surfDelta` (if Marangoni or ThermalSurfaceBc active)
     2. Run `applyThermalImplicitPcg` / `applyCoupledThermalImplicitPcg` (uses `surfDelta`)
     3. Run `applyMarangoniCss` (uses `surfGrad1`, `surfDelta`, updated `temp`; in `multiphysics_world.nim`, accumulates equal-and-opposite `-F_ib` into `rLinImp`/`rAngImp`/`artLinkImp`/`softs.vel` right **before** the pre-monolithic-viscosity solid impulse flush on line 3795!)
     4. Run `applyRheologyImplicitPcg` / `applyMonolithicViscousPcg` (implicit viscosity unconditionally stabilizes high-Marangoni flows!)
     5. Run XSPH / Vorticity / Akinci Surface Tension / Adhesion.

8. **Trap 8 (Zero-Allocation Scratch Reservation & Morton Sorting):**
   - Add lazy scratch arrays to `PbfScratch[T]`: `surfGrad1X/Y/Z`, `surfDelta`, `marPi: seq[SymMat3[T]]`, `marDvX/Y/Z`, `thermVol0`.
   - Pre-reserve them inside `reserveFluidScratch` whenever the corresponding feature is enabled so `0.00 allocs/step` holds under ARC & ORC.
   - No new per-particle persistent fields are introduced (temperature/enthalpy/liquidFrac are already permuted in `sortParticlesMorton`), so Morton sort requires zero extra permutation buffers.

9. **Trap 9 (Bitwise-Exact `T=1 == T=4 == T=8` Parallelism):**
   - `surfGrad1Worker`, `marangoniBuildTensorWorker`, and `marangoniFluidForceWorker` are particle-parallel over `i` with zero write contention (`ForkJoinPool`).
   - In `multiphysics_world.nim`, fluid–solid Marangoni reaction reduction uses a **canonical ascending-`i` loop** (matching pressure reaction line 3616 and boundary viscosity line 3873), guaranteeing bitwise-exact `T=1 == T=4` hashes.

10. **Trap 10 (`fluidStateHash` & Initial Thermal State Sync):**
    - Because `hasActiveThermal()` now includes `thermalSurfaceBc.enabled`, `fluidStateHash` automatically hashes `temp` and `enthalpy`.
    - When `hasActiveBuoyancy()` or `hasActiveMarangoni()` is enabled with `thermal.enabled == false`, ensure `temp` is initialized to `tRef` if `temp.len != nf` so out-of-bounds reads cannot occur.

11. **Trap 11 (Umbrella Exports & Cartograph Mirror Sync):**
    - `src/nim_physics.nim` re-exports `fluid/rheology`, `fluid/pbf_solver`, and `fluid/multiphysics_world`; all new Slice 21 types/procs are exported from `rheology.nim` and visible at top level.
    - Cartograph widgets `universal-rheology3d-nim`, `universal-pbf-fluid3d-nim`, and `universal-fluid-coupling3d-nim` must stay synced, pass `cartograph validate`, and be checked in via `cartograph checkin`.

---

## 2. Empirical Cycle 82 Combined Pre-Flight Verification

Compiled & run on Nim 2.4.4 (`-d:release --mm:arc --threads:on --passC:"-ffp-contract=off"`) via `vault/prototypes/cycle82_slice21_preflight_proto.nim`:

| Verification Test | `float64` Result | `float32` Result | Status |
| :--- | :---: | :---: | :---: |
| **Test 1: Single-free-surface $\delta_i = 2|\nabla 1_i|/\Xi_1$ area** | `0.997606` (`0.239%` err) | `0.997606` (`0.239%` err) | PASS |
| **Test 1: Single-free-surface CSS Marangoni $\tau_x$ (exact `-10 Pa`)** | `-10.8721 Pa`, `max|a_y|=1.416e-16` | `-10.8721 Pa`, `max|a_y|=7.876e-07` | PASS |
| **Test 2: Symmetric `tbkThermalExpansion` Pass B (non-uniform $T$)** | `|dP|=4.277e-19`, `|dL|=1.696e-21` | `|dP|=2.579e-10`, `|dL|=8.640e-14` | PASS |
| **Test 2: Naive asymmetric Pass B (control)** | `|dP|=2.098e-04` (leaks!) | `|dP|=2.098e-04` (leaks!) | Trap proven |
| **Test 3: Combined Buoyancy+Marangoni+Rad/Robin+Rigid `T=1==T=4`** | **Exact** (`0x7fe4e162603aa370`) | **Exact** (`0x1083b9ab636dc91a`) | PASS |
| **Test 3: Combined fluid+rigid CSS Marangoni `|sum F|`** | `2.777e-18 N` | `1.948e-09 N` | PASS |
| **Test 3: Radiation Newton–Picard iters & `T_mean` parity** | `2 iters`, `989.625 K` | `2 iters`, `989.625 K` | PASS |

---

## 3. Frozen Build Slice 21 Module API Spec

### 3.1 `src/nim_physics/fluid/rheology.nim`
```nim
const StefanBoltzmannSigma* = 5.670374419e-8  ## W / (m^2 * K^4)

type
  ThermalBuoyancyKind* = enum
    tbkNone              ## Default: zero overhead
    tbkBoussinesq        ## a_b = -beta * (T - tRef) * gravity
    tbkThermalExpansion  ## Variable rest volume V_{0,i}(T) = V_{0,ref} * clamp(1 + beta*(T - tRef), minScale, maxScale)

  ThermalBuoyancyDef*[T: SomeFloat] = object
    kind*: ThermalBuoyancyKind
    beta*: T             ## Volumetric thermal expansion coefficient (1/K), default 0
    tRef*: T             ## Reference temperature T_ref (K), default 293.15
    minDensityScale*: T  ## Lower clamp on (1 + beta*dT), default 0.5
    maxDensityScale*: T  ## Upper clamp on (1 + beta*dT), default 2.0

  MarangoniKind* = enum
    mkNone               ## Default: zero overhead
    mkConservativeCss    ## Pairwise-antisymmetric Capillary Stress Tensor (exact linear momentum)

  MarangoniDef*[T: SomeFloat] = object
    kind*: MarangoniKind
    sigma0*: T           ## Reference surface tension at tRef (N/m), default 0.0728
    sigmaT*: T           ## d(sigma)/dT (N/(m*K), typically < 0), default 0
    tRef*: T             ## Reference temperature (K), default 293.15
    deltaXi*: T          ## Surface delta normalization Xi1 (default 1.0 for Wendland C2 H=2.1*dx)
    surfaceGradMin*: T   ## Threshold on |grad1| * H to activate surface layer (default 0.05)

  ThermalSurfaceBcDef*[T: SomeFloat] = object
    enabled*: bool       ## Default: false (zero overhead)
    hConv*: T            ## Robin convective coefficient (W/(m^2*K)), >= 0
    emissivity*: T       ## Radiative emissivity in [0, 1], 0 disables radiation
    tAmbient*: T         ## Ambient air/radiation temperature T_a (K), default 293.15
    surfaceHeatFlux*: T  ## Uniform imposed surface heat flux q''_ext (W/m^2, + = heating)
    deltaXi*: T          ## Surface delta normalization Xi1 (default 1.0)
    surfaceGradMin*: T   ## Threshold on |grad1| * H (default 0.05)
```
Pure exported functions:
- `defaultThermalBuoyancy*[T]()`, `defaultMarangoni*[T]()`, `defaultThermalSurfaceBc*[T]()`
- `evalBoussinesqAccel*[T](def: ThermalBuoyancyDef[T]; temp: T; gravity: Vec3[T]): Vec3[T]`
- `evalThermalRestDensity*[T](def: ThermalBuoyancyDef[T]; rho0Ref, temp: T): T`
- `evalMarangoniDeltaSigma*[T](def: MarangoniDef[T]; temp: T): T`
- `evalMarangoniStressTensor*[T](def: MarangoniDef[T]; grad1: Vec3[T]; temp, h: T): SymMat3[T]`
- `evalSurfaceHeatFlux*[T](def: ThermalSurfaceBcDef[T]; temp: T): T`
- `evalSurfaceHeatFluxJac*[T](def: ThermalSurfaceBcDef[T]; temp: T): tuple[qSurf, dQdTNeg: T]`

### 3.2 `src/nim_physics/fluid/pbf_solver.nim`
- Add `buoyancy*: ThermalBuoyancyDef[T]`, `marangoni*: MarangoniDef[T]`, `thermalSurfaceBc*: ThermalSurfaceBcDef[T]` to both `PbfConfig[T]` and `FluidPhaseDef[T]` (all default disabled).
- Add helpers: `hasActiveBuoyancy*`, `hasActiveMarangoni*`, `hasActiveThermalSurfaceBc*`, `hasActiveRadiation*`, `ensureSurfaceScratch*`, `computeSurfaceUnityGrad*`, `applyMarangoniCss*`.
- Integrate symmetric `thermVol0` volume-fraction Pass A/B for `tbkThermalExpansion` (Slab & CSR).
- Integrate diagonal Robin / Stefan–Boltzmann / Flux surface BCs + scaled Newton–Picard tolerance into `applyThermalImplicitPcg`.

### 3.3 `src/nim_physics/fluid/multiphysics_world.nim`
- Integrate Boussinesq acceleration & `thermVol0` into `MultiPhysicsCoupler[T]`'s fluid substep (Slab & CSR).
- Include dynamic solid boundary particles (`dbPos`, `dbPsi`) in shared `computeSurfaceUnityGrad` so solid-adjacent fluid has $\delta_i \approx 0$.
- Integrate Robin / Stefan–Boltzmann / Flux surface BCs + scaled Newton–Picard tolerance into `applyCoupledThermalImplicitPcg`.
- Apply canonical ascending-`i` equal-and-opposite fluid–solid CSS Marangoni reaction impulses (`-F_ib`) onto dynamic rigid, soft, and articulated bodies right before the pre-monolithic-viscosity impulse flush.

---

## 4. Frozen Build Slice 21 Verification Gates (`tests/test_slice21.nim`)

All gates must pass across `float64` and `float32`, ARC and ORC, Debug and Release (`-ffp-contract=off`):

- **TB-1 (Natural Convection vs Stable Stratification):** Differentially-heated settled 3D open-top cavity develops coherent convective circulation ($|L_z| > 10^4\times$ zero-$eta$ control; hot wall rises, cold wall sinks), while stably stratified (hot-top, cold-bottom) column remains quiescent.
- **TB-2 (Non-Boussinesq Thermal Expansion Column):** Heated 3D PBF column ($\beta\Delta T = +10\%$) expands vertically by $+10\% \pm 2.5\%$ with geometric $V_b = \psi_b / \rho_{0,\text{ref}}$ and exact `f32`/`f64` agreement.
- **TB-3 (Non-Uniform Thermal-Expansion Momentum Conservation):** Free 3D droplet with internal $\nabla T$ and `tbkThermalExpansion` conserves linear and angular momentum to `<= 1e-13` (`f64`) / `<= 1e-5` (`f32`).
- **MG-1 (Single-Free-Surface Marangoni Traction):** Flat half-space with 3-layer static bottom wall matches Bierwisch (2021) §3.7 $-10\text{ Pa}$ within `< 12%` with zero normal leakage (`max|a_y| <= 1e-13` f64 / `1e-5` f32).
- **MG-2 (Free-Droplet Marangoni Momentum Conservation):** 3D droplet with internal $\nabla T$ preserves `|sum F| <= 1e-15 N` (`f64`) / `<= 1e-7 N` (`f32`) and `|sum T| <= 1e-15 N*m` (`f64`).
- **MG-3 (Dynamic Marangoni Basin Eddy):** 3D heated basin develops hot-to-cold surface current and cold-to-hot subsurface return eddy with `< 1%` `f32`/`f64` parity.
- **MG-4 (Coupled Fluid–Rigid CSS Marangoni):** Asymmetric rigid bead inside heated 3D droplet in `MultiPhysicsCoupler[T]` conserves total fluid+rigid linear momentum `|sum F| <= 1e-14 N` (`f64`) / `<= 1e-6 N` (`f32`) and masks solid-adjacent $\delta_i$.
- **TBC-1 (Bierwisch §3.8 Robin Plate & Wall Masking):** 3D slab with convective cooling matches Carslaw–Jaeger analytical profile within `< 4%` $L_2$, and static wall masking suppresses bottom-wall $\delta_i$ to `<= 1e-12` (`f64`) / `<= 1e-5` (`f32`).
- **TBC-2 (Bierwisch §3.9 Constant Heat Flux & Enthalpy Balance):** 3D slab heated by imposed $q''_{\text{ext}}$ matches analytical temperature profile and global enthalpy balance within `< 1%`.
- **TBC-3 (Stiff Stefan–Boltzmann Radiation & Phase-Change Solidification):** Lumped radiative cooling matches analytical $T(t)$ within `< 0.5%`; extreme-stiffness $\Delta t = 50\text{ s}$ remains strictly $> T_a$ (never negative Kelvin); radiative+convective Voller–Prakash solidification conserves total enthalpy within `<= 1e-12` (`f64`) / `<= 1e-5` (`f32`) in `<= 6` Newton iters.
- **TBC-4 (Combined Multiphysics Determinism & Zero-Alloc Gate):** Combined buoyancy + CSS Marangoni + Robin/radiation + rigid coupling achieves bitwise-exact `serial == T=1 == T=4` FNV-1a state hashes and `0.00 allocs/step` after warmup under both ARC and ORC.

---

## 5. Cartograph Reuse & Upgrade Execution Plan (Cycle 83)

- **Registry & Library Audit (verified Cycle 82):** `.cartograph/departments/` contains only `woodworking` (no physics department). Searching `.cartograph/library/` `widget.json` for `buoyancy|marangoni|boussinesq|thermocapillary|stefan|boltzmann|robin|radiation|thermal` returns only our existing `universal-rheology3d-nim` (`v1.1.0`) and `universal-fluid-coupling3d-nim` (`v1.3.0`), alongside `universal-pbf-fluid3d-nim` (`v1.5.0`). No duplicates will be created.
- **Widget Upgrades (validate + checkin in Cycle 83 after `nimble test` passes; zero production deployment/release/merge changes):**
  1. `universal-rheology3d-nim` (`v1.1.0 -> v1.2.0`): Add `ThermalBuoyancyKind/Def`, `MarangoniKind/Def`, `ThermalSurfaceBcDef`, `StefanBoltzmannSigma`, and all pure evaluators + unit tests + example.
  2. `universal-pbf-fluid3d-nim` (`v1.5.0 -> v1.6.0`): Add Boussinesq/Thermal-Expansion (symmetric `thermVol0` + geometric $V_b$), Conservative CSS Marangoni, and diagonal Robin/Stefan–Boltzmann/Flux surface BCs sharing $\nabla 1_i$ + invariant tests.
  3. `universal-fluid-coupling3d-nim` (`v1.3.0 -> v1.4.0`): Add dynamic-boundary $V_b$ masking for $\nabla 1_i$ and canonical equal-and-opposite fluid–solid CSS Marangoni reaction helper + unit tests.
