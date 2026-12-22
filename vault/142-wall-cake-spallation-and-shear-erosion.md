# 142 — Dynamic Wall-Cake Spallation, Mechanical Shear Erosion & Thermal-Shock Delamination

- **Cycle:** 141 (Slot 1 — Build Slice 36 Research Part B)
- **Date:** 2026-12-22
- **Prototype:** `vault/prototypes/cycle141_wall_cake_spallation_proto.nim`
- **Status:** Verified across `float64` & `float32`, `--mm:arc` & `--mm:orc`, SSE2 & AVX2, and parallel `S == T1 == T4 == T8`

---

## 1. Problem Statement & Motivation

Build Slice 34 (Note 136) introduced Talbot (1980) cold-wall thermophoretic soot deposition into `PbfFluidSystem.sbFoulVol[b]` and Beer–Lambert spectral fouling optics in `DynamicRadiativeEnclosure`. Build Slice 35 Part A (Note 140) added porous soot-cake thermal resistance (`evalSootDepositConductivity`, `evalFouledRobinWallConductance`) and hot-wall oxidative burn-off (`applyWallSootBurnOffSubstep`).

However, on **cold or moderately heated walls** ($T_w < 750\text{ K}$, such as EGR coolers, heat-exchanger tubes, and cooled combustor liners), oxidative burn-off is kinetically frozen, yet experimental deposits still reach a finite asymptotic thickness or shed chunks during high-flow / thermal-transient events:
1. **Hydrodynamic shear erosion & blow-off:** Once wall shear stress $\tau_w$ exceeds the deposit's adhesive/cohesive threshold $\tau_{\text{crit}}$, soot particles abrade from the cake surface (Partheniades 1965; Kern & Seaton 1959; Paz et al. 2013, 2016).
2. **Thickness-weakened flake spallation (mud-cracking):** Thick, highly porous ($\phi_s \approx 0.96$) soot cakes experience mud-cracking and higher hydrodynamic lever-arm drag, causing coarse $10\text{–}500\,\mu\text{m}$ flakes to spall at high gas velocities ($> 45\text{ m/s}$, Sluder et al. 2013; Lance et al. 2018).
3. **Thermal-shock delamination:** Rapid gas–wall temperature swings $\Delta T = |T_g - T_w|$ generate in-plane thermal mismatch stress $\sigma_{\text{th}}$ whose stored elastic strain energy release rate $G_{\text{th}}$ weakens $\tau_{\text{crit}}$ and triggers spontaneous zero-shear delamination once $G_{\text{th}} \ge G_c$ (Loo & Bridgwater 1985).
4. **Closed-loop multi-physics coupling:** Spalled solid carbon must re-entrain conservatively into fluid `sootFv` (fine surface abrasion) and `partFv` (coarse spalled flakes) without exceeding physical volume-fraction headroom `fvCap`, while imparting momentum-conserving entrainment drag and immediately restoring both Slice 35 wall thermal conductance $G_{\text{eff}}$ and Slice 34 spectral enclosure optics.

---

## 2. Cartograph Discovery & Build Slice 36 Part B Reuse Plan

Audited `.cartograph/departments/` (contains `woodworking` only) and all 33 widgets in `.cartograph/library/universal/`:

- **`universal-rheology3d-nim` (v1.16.0):** Already holds `SootFoulingThermalDef[T]`, `WallSootOxidationDef[T]`, `evalOneMinusExpNegOverX`, `evalSootDepositConductivity`, `evalCakeThicknessFromSolidVol`, `evalFouledRobinWallConductance`, `evalArthurCoCo2Branching`, and `evalWallSootOxidationRate`.
- **`universal-pbf-fluid3d-nim` (v1.17.0):** Already holds lazy Morton-permuted `sbFoulVol`, `sootFv`, `partFv`, static-boundary `sbSlab`/`sbOff`/`sbIdx` neighbor structures, `staticBoundaryNormal`, `staticBoundaryPsi`, `staticBoundaryTemp`, `applySootThermophoresisSubstep`, and `applyWallSootBurnOffSubstep`.
- **`universal-fluid-coupling3d-nim` (v1.18.0):** Already holds `syncWallSootFoulingToEnclosure` mapping `f.sbFoulVol` onto `enc.patches[pi].sootFoulThickness` (zero-alloc, automatic `foulDirtyEps` cache invalidation).
- **`universal-view-factor3d-nim` (v1.5.0):** Already holds `SootFoulingOptics[T]` and Kirchhoff-preserving Beer–Lambert soot-fouling optical regeneration.
- **`universal-fork-join-pool-nim` & `universal-fp-state-hash-nim`:** Already provide deterministic parallel workers and canonical FNV-1a float hashing.

### Planned Slice 36 Cartograph Actions (Part B)
1. **Upgrade `universal-rheology3d-nim` (v1.16.0 -> v1.17.0):** Add `WallSootErosionMode`, `WallSootSpallationDef[T]`, `WallSootSpallationStepResult`, `defaultWallSootSpallation[T]`, `evalThermalShockRatio`, `evalEffectiveCriticalShear`, and `evalWallSootSpallationStep`. Reuses live `evalCakeThicknessFromSolidVol` and `evalOneMinusExpNegOverX` with zero duplication.
2. **Upgrade `universal-pbf-fluid3d-nim` (v1.17.0 -> v1.18.0):** Add `wallSootSpallation*: WallSootSpallationDef[T]` to `PbfConfig[T]` and `FluidPhaseDef[T]`, `hasActiveWallSootSpallation`, preallocated scratch buffers in `PbfScratch[T]`, and deterministic 2-pass parallel `applyWallSootSpallationSubstep` over existing `i -> b` neighbor lists (zero new neighbor lists, `0 B` steady-state allocs).
3. **Reuse Unchanged (for Part B):** `universal-fluid-coupling3d-nim` (upgraded v1.18.0 -> v1.19.0 in Part A for multi-band acoustics; `syncWallSootFoulingToEnclosure` already sees reduced `sbFoulVol` automatically), `universal-view-factor3d-nim` (v1.5.0), `universal-fork-join-pool-nim`, and `universal-fp-state-hash-nim`.

---

## 3. Mathematical Formulation & Primary Citations

### 3.1 Local Wall-Shear Stress Estimator $\tau_{w,b}$ (Zero New Neighbor Lists)
For each static boundary particle $b \in [0, N_s)$ and neighboring fluid particle $i$ within kernel support $h$ ($\mathbf{r}_{ib} = \mathbf{x}_i - \mathbf{x}_b$, $r_{ib} = \|\mathbf{r}_{ib}\|$):
- **Wall normal $\hat{\mathbf{n}}_b$:** Use normalized `staticBoundaryNormal[b]` when $\|\mathbf{n}_b\| > 10^{-6}$; otherwise fall back to the geometric displacement normal $\mathbf{r}_{ib}/r_{ib}$ so walls initialized without explicit normals remain well-posed.
- **Grazing-safe wall-normal distance:**
  $$y_{\text{eff},ib} = \begin{cases} \max(\mathbf{r}_{ib}\cdot\hat{\mathbf{n}}_b,\; \eta_{\text{wall}} h), & \mathbf{r}_{ib}\cdot\hat{\mathbf{n}}_b > 0 \\ \max(r_{ib},\; \eta_{\text{wall}} h), & \text{otherwise} \end{cases}$$
  with default $\eta_{\text{wall}} = 0.25$, preventing $1/y$ singularity when a fluid particle grazes a boundary node.
- **Tangential velocity & combined laminar/turbulent shear:**
  $$\mathbf{v}_{t,ib} = \mathbf{v}_i - (\mathbf{v}_i\cdot\hat{\mathbf{n}}_b)\hat{\mathbf{n}}_b, \qquad \tau_{ib} = \mu_i \frac{\|\mathbf{v}_{t,ib}\|}{y_{\text{eff},ib}} + \frac{1}{2} C_f \rho_i \|\mathbf{v}_{t,ib}\|^2$$
  where $\mu_i$ uses `rheoMuEff[i]` when implicit rheology is active (else phase/config `rheology.viscosity`) and $C_f \ge 0$ is an optional turbulent skin-friction coefficient ($C_f = 0$ for pure laminar).
- **Kernel-weighted boundary average:**
  $$W_b = \sum_{i \sim b} W(r_{ib}, h), \qquad \tau_{w,b} = \frac{1}{W_b} \sum_{i \sim b} W(r_{ib}, h)\,\tau_{ib}, \qquad T_{g,b} = \frac{1}{W_b} \sum_{i \sim b} W(r_{ib}, h)\,T_i$$
  In laminar Couette flow $v_x(y) = \dot{\gamma} y$, every neighbor with $y_{ib} \ge \eta_{\text{wall}} h$ gives $\tau_{ib} = \mu \dot{\gamma}$ identically, so $\tau_{w,b} = \mu \dot{\gamma}$ to machine precision.

### 3.2 Cake Thickness, Mud-Cracking Weakening & Loo–Bridgwater (1985) Thermal Shock
Reusing `evalCakeThicknessFromSolidVol` from `rheology.nim`, the Akinci patch area is $A_b = (\psi_b / \rho_{0,\text{ref}})^{2/3}$ and porous cake thickness is $\delta_{\text{cake},b} = V_{\text{solid},b} / ((1 - \phi_s) A_b)$.

1. **Thickness mud-cracking weakening** (Sluder et al. 2013; Lance et al. 2018):
   $$f_\delta(\delta_{\text{cake}}) = \frac{1}{1 + \delta_{\text{cake}} / \delta_{\text{ref}}}$$
   (disabled to $1$ when $\delta_{\text{ref}} \le 0$).
2. **Stored elastic thermal-shock strain energy release rate** (Loo & Bridgwater 1985):
   $$\sigma_{\text{th}} = \frac{E_c \Delta\alpha_{\text{th}} \Delta T_b}{1 - \nu_c}, \qquad G_{\text{th},b} = \frac{(1 - \nu_c)\,\sigma_{\text{th}}^2\,\delta_{\text{cake},b}}{2 E_c} = \frac{E_c (\Delta\alpha_{\text{th}} \Delta T_b)^2 \delta_{\text{cake},b}}{2(1 - \nu_c)}, \qquad \xi_{\text{th},b} = \frac{G_{\text{th},b}}{G_c}$$
   where $\Delta T_b = |T_{g,b} - T_{w,b}|$.
3. **Effective critical shear stress:**
   $$\tau_{\text{crit,eff},b} = \tau_{\text{crit},0}\,f_\delta(\delta_{\text{cake},b})\,\max\!\left(f_{\min},\; 1 - \xi_{\text{th},b}\right)$$

### 3.3 Unified 3-Mode Removal Law & Exact Affine Exponential-Euler Integration
1. **`wsePartheniades`** (Partheniades 1965):
   $$\dot{m}''_{\text{surf},b} = M_e \max\!\left(0,\; \frac{\tau_{w,b}}{\tau_{\text{crit,eff},b}} - 1\right)^{p_e}, \qquad \dot{V}_{\text{surf},b} = \frac{A_b}{\rho_C}\dot{m}''_{\text{surf},b}, \qquad \lambda_b = 0$$
2. **`wseKernSeaton`** (Kern & Seaton 1959):
   $$\lambda_b = \beta_{\text{KS}} \max(0,\; \tau_{w,b} - \tau_{\text{crit,eff},b}), \qquad \dot{V}_{\text{surf},b} = 0$$
   Setting $\tau_{\text{crit},0} = 0$ recovers the exact classical Kern–Seaton asymptotic ODE $m''_C(t) = m''_\infty (1 - e^{-\beta_{\text{KS}} \tau_w t})$ with $m''_\infty = \dot{m}''_d / (\beta_{\text{KS}} \tau_w)$.
3. **`wseCombinedSpallation`** (Partheniades surface abrasion + hydrodynamic flake blow-off above $\tau_{\text{spall}} = \gamma_{\text{spall}} \tau_{\text{crit,eff},b}$ + Loo–Bridgwater spontaneous delamination for $\xi_{\text{th},b} > 1$):
   $$\lambda_b = k_{\text{spall}} \max\!\left(0,\; \frac{\tau_{w,b}}{\tau_{\text{spall}}} - 1\right) + k_{\text{th}} \max(0,\; \xi_{\text{th},b} - 1)$$

Integrating the affine ODE $\frac{dV}{dt} = -\lambda_b V - \dot{V}_{\text{surf},b}$ over $\Delta t$ using live `evalOneMinusExpNegOverX` gives the cancellation- and overflow-free exact step:
$$\Delta V_{\text{raw},b} = \left(\lambda_b V_{\text{solid},b} + \dot{V}_{\text{surf},b}\right) \Delta t \cdot \frac{1 - e^{-\lambda_b \Delta t}}{\lambda_b \Delta t}, \qquad \Delta V_b = \operatorname{clamp}(\Delta V_{\text{raw},b},\; 0,\; V_{\text{solid},b})$$
Surface abrasion routes by `fineToPartFrac` (default `0.0` $\to$ `sootFv`); flake/thermal spallation routes by `flakeToPartFrac` (default `1.0` $\to$ `partFv`).

### 3.4 Exact 2-Pass Parallel Capacity Limiter & Multi-Substep Entrainment Drag
- **Pass 1a (canonical serial `i -> b`):** Accumulate $W_b$, $\tau_{w,b}$, $T_{g,b}$ (zero write races, bitwise `S == T1 == T4 == T8`).
- **Pass 1b (parallel over $b$):** Evaluate requested $(\Delta V_{\text{soot,req},b}, \Delta V_{\text{part,req},b})$ via `evalWallSootSpallationStep`.
- **Pass 1c (parallel over $i$):** Gather incoming $\Delta V_{\text{in,soot},i}, \Delta V_{\text{in,part},i}$ from neighbor walls $b \sim i$ and compute exact acceptance factor $\phi_i = \min\!\left(1,\; \frac{V_i \max(0, f_{v,\text{cap}} - f_{v,\text{soot},i} - f_{v,\text{part},i})}{\Delta V_{\text{in,tot},i}}\right)$.
- **Pass 2a (parallel over $i$):** Update `sootFv[i]`, `partFv[i]`, and apply momentum-conserving entrainment drag using the **full pre-step inertial mass** (fluid + previously entrained soot):
  $$m_{\text{old},i} = m_i + \rho_C V_i \left(f_{v,\text{soot},i}^{\text{old}} + f_{v,\text{part},i}^{\text{old}}\right), \qquad \mathbf{v}_i^{\text{new}} = \frac{m_{\text{old},i}}{m_{\text{old},i} + \rho_C \Delta V_{\text{acc},i}}\,\mathbf{v}_i^{\text{old}}$$
  *(Live prototype trap caught: using bare $m_i/(m_i + \Delta m_i)$ instead of $m_{\text{old},i}/(m_{\text{old},i} + \Delta m_i)$ caused a `1.429e-02` multi-substep momentum error; fixing to $m_{\text{old},i}$ drove `momConsErr` to `0.000e+00` in f64 and `4.348e-09` in f32!)*
- **Pass 2b (canonical serial `i -> b`):** Subtract the exact accepted volume $\sum_{i \sim b} (w_{ib}/W_b) \phi_i \Delta V_{\text{req},b}$ from `sbFoulVol[b]`, guaranteeing machine-exact discrete solid carbon volume conservation.

---

## 4. Live Prototype Verification Results

Compiled and executed `vault/prototypes/cycle141_wall_cake_spallation_proto.nim` across **ARC SSE2**, **ARC AVX2** (`-d:release --passC:-mavx2`), and **ORC SSE2** with `-d:nimAllocStats --threads:on`:

| Benchmark / Invariant | `float64` | `float32` | Pass Criterion |
| --- | ---: | ---: | --- |
| **T1** Couette wall shear `maxRelErr` (explicit normal) | `5.329e-16` | `3.725e-08` | `< 1e-13` / `< 1e-5` |
| **T1** Geometric fallback normal `directErr` | `0.000e+00` | `3.725e-08` | exact |
| **T1** Grazing clamp ($y = 10^{-6}\text{ m} \to 8.0\text{ Pa}$) | `0.000e+00` | `0.000e+00` | bounded |
| **T2** Partheniades zero below $\tau_{\text{crit}}$ & slope `maxRelErr` | `0.000e+00` | `2.526e-08` | exact & monotonic |
| **T3** Kern–Seaton decay `err(dt=0.01 / dt=1.0)` | `8.791e-14` / `1.898e-15` | `6.706e-08` / `6.706e-08` | $\Delta t$-invariant |
| **T3** Coupled asymptotic fouling ($t = 50\text{ s}$) `err` | `8.333e-08` | `1.049e-07` | `< 1e-6` / `< 1e-4` |
| **T4** Loo–Bridgwater $\xi_{\text{th}} = 0.7680$ subcritical | `tauCritEff=1.9333 Pa, dV=0` | `tauCritEff=1.9333 Pa, dV=0` | softened, no spall |
| **T4** Loo–Bridgwater $\xi_{\text{th}} = 1.9200$ supercritical | `err=1.156e-16`, `16.81%` spall | `err=3.687e-07`, `16.81%` spall | zero-shear flake spall |
| **T5** 3D PBF solid carbon volume conservation `volConsErr` | `3.309e-16` | `1.178e-07` | `< 1e-14` / `< 1e-5` |
| **T5** Capacity limiter `max(sootFv + partFv)` vs `fvCap=0.02` | `0.020000` | `0.020000` | `<= fvCap` |
| **T5** Entrainment drag `momConsErr` & `dKE` | `0.000e+00`, `-4.610e-04 J` | `4.348e-09`, `-4.610e-04 J` | exact $P$, $\Delta E_k \le 0$ |
| **T5** Slice 35 thermal conductance restoration $G_{\text{eff}}$ | `7.5786e-4 -> 9.9948e-3 W/K` (**13.19×**) | `7.5786e-4 -> 9.9948e-3 W/K` (**13.19×**) | restored toward clean |
| **T5** Slice 34 Beer–Lambert optical transmittance | `3.720e-44 -> 9.957e-01` | `3.720e-44 -> 9.957e-01` | optical recovery |
| **T5** Parallel determinism `S == T1 == T4 == T8` | `0x3fb9107697da7beb` | `0x3b2f0bdf67639aa8` | bitwise exact |
| **T6** Steady-state allocs (500 substeps, ARC & ORC) | `0 B`, `(0, 0)` | `0 B`, `(0, 0)` | zero allocs |
| **T6** Cross-config `ARC SSE2 == ARC AVX2 == ORC SSE2` | `0xc1ea24690845f12f` | `0x2358fd87e7091ebe` | bitwise exact |

---

## 5. Substep Integration & Pre-Flight Notes for Cycle 142 (Slot 2)

1. **Substep ordering in `pbf_solver.nim`:** Call `applyWallSootSpallationSubstep` immediately after `applyWallSootBurnOffSubstep` and immediately before `applyThermalImplicitPcg` (in all 3 solver entry points: SIMD slab, scalar slab, and CSR) so thermal PCG sees the post-spallation `sbFoulVol[b]` in the same substep.
2. **Viscosity source:** When `f.scratch.rheoMuEff.len == nf` and `f.hasActiveImplicitVelocitySolve()`, read `f.scratch.rheoMuEff[i]`; otherwise fall back to phase/single `rheology.viscosity`.
3. **Morton permutation:** `sbFoulVol`, `sootFv`, and `partFv` are already Morton-permuted in `pbf_solver.nim`; no new persistent particle arrays are required—only lazy `PbfScratch[T]` buffers.
4. **Radiative enclosure sync:** `syncWallSootFoulingToEnclosure` in `multiphysics_world.nim` already reads `f.sbFoulVol` and updates `enc.patches[pi].sootFoulThickness`, automatically triggering `foulDirtyEps` spectral regeneration.

---

## 6. Primary Citations

1. **Kern, D. Q., & Seaton, R. E. (1959).** "A Theoretical Analysis of Thermal Surface Fouling." *British Chemical Engineering*, **4**(5), 258–262.
2. **Partheniades, E. (1965).** "Erosion and Deposition of Cohesive Soils." *Journal of the Hydraulics Division*, ASCE, **91**(HY1), 105–139.
3. **Loo, C. E., & Bridgwater, J. (1985).** "Theory of thermal stresses and deposit removal." *Powder Technology*, **42**(1), 55–65. DOI: `10.1016/0032-5910(85)80038-3`.
4. **Sluder, C. S., Storey, J. M., Lance, M. J., & Barone, T. L. (2013).** "Removal of EGR Cooler Deposit Material by Flow-Induced Shear." *SAE Technical Paper* **2013-01-1292**, SAE 2013 World Congress, Oak Ridge National Laboratory (OSTI `1092224`).
5. **Paz, C., Suárez, E., Eirís, A., & Porteiro, J. (2013).** "Experimental study of soot particle fouling on ribbed plates: Applicability of the critical local wall shear stress criterion." *Experimental Thermal and Fluid Science* (Elsevier, PII `S0894177712001926`); and **Paz et al. (2016)**, "A Simplified Model for Deposition and Removal of Soot Particles in an Exhaust Gas Recirculation Cooler," *ASME J. Eng. Gas Turbines Power*, **138**(1), 011505.
6. **Lance, M. J., Mills, Z. G., Seylar, J. C., Storey, J. M. E., & Sluder, C. S. (2018).** "The effect of engine operating conditions on exhaust gas recirculation cooler fouling." *International Journal of Heat and Mass Transfer*, DOI: `10.1016/j.ijheatmasstransfer.2018.0...`.
