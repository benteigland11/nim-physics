# 081 — Thermal Buoyancy (Boussinesq & Thermal Expansion) and Conservative Marangoni Thermocapillary Flow in 3D XPBD-PBF

**Cycle:** 80 (Slot 0 — Research & Synthesis)
**Date:** 2026-12-19
**Target:** Build Slice 21 (extending Slice 20's thermal/phase-change SPH stack in `rheology.nim`, `pbf_solver.nim`, and `multiphysics_world.nim`)
**Prototypes:**
- `vault/prototypes/cycle80_buoyancy_marangoni_proto.nim`
- `vault/prototypes/cycle80_convection_marangoni_dyn.nim`
- `vault/prototypes/cycle80_diag.nim`

---

## 1. Problem Statement & Motivation

Build Slice 20 (`080-slice20-build-results.md`) landed unconditionally-stable Cleary–Monaghan (1999) $\Delta T$-increment thermal conduction, Voller–Prakash (1987) conservative enthalpy latent-heat phase change, two-way fluid–solid heat transfer, and Arrhenius/VFT/mushy-zone thermal viscosity $\mu(T, f_l)$. However, temperature currently acts only through *diffusive* viscosity $\mu(T, f_l)$ and solid yield stress $\tau_{y,s}(1 - f_l)$ — it does not yet drive **thermally induced fluid motion**:

1. **Thermal Buoyancy / Natural Convection:** Temperature-induced density variations driving plumes, Rayleigh–Bénard rolls, and differentially-heated cavity circulation.
2. **Marangoni Thermocapillary Surface Flow:** Temperature-dependent surface tension $\sigma(T) = \sigma_0 + \sigma_T (T - T_{\text{ref}})$ ($\sigma_T = d\sigma/dT < 0$ for most liquids) driving tangential free-surface currents from hot (low-$\sigma$) to cold (high-$\sigma$) regions — critical for weld pools, molten metal casting, microfluidics, and droplet migration.

This note synthesizes the literature, resolves three non-obvious single-phase SPH/PBF numerical traps empirically on Nim 2.4.4 (`-d:release --mm:arc -ffp-contract=off`, `float64` & `float32`), and designs the Slice 21 module API and Cartograph upgrade plan.

---

## 2. Literature Synthesis

### 2.1 Thermal Buoyancy in SPH / PBF
- **Boussinesq Approximation (Oberbeck 1879; Boussinesq 1903; de Vahl Davis 1983):**
  When $\beta \Delta T \ll 1$, density variations are neglected everywhere except in the gravitational body force:
  $$\mathbf{a}_{b,i} = -\beta (T_i - T_{\text{ref}}) \mathbf{g}$$
  where $\beta = -\frac{1}{\rho}\left(\frac{\partial \rho}{\partial T}\right)_P$ is the volumetric thermal expansion coefficient ($\text{K}^{-1}$; e.g., $2.07\times 10^{-4}\text{ K}^{-1}$ for water at 20 °C, $3.41\times 10^{-3}\text{ K}^{-1}$ for air).
  - Sign check: for $\mathbf{g} = (0, -g, 0)$ and hot fluid $T_i > T_{\text{ref}}$, $\mathbf{a}_{b,i} = (0, +\beta(T_i - T_{\text{ref}})g, 0)$ (upward).
  - Dimensionless groups:
    $$\mathrm{Ra} = \frac{g \beta \Delta T L^3}{\nu \alpha}, \qquad \mathrm{Pr} = \frac{\nu}{\alpha}, \qquad \nu = \frac{\mu}{\rho_0}, \qquad \alpha = \frac{k}{\rho_0 c_p}$$
  - Classical analytical & benchmark stability criteria:
    - **Rayleigh–Bénard instability:** $\mathrm{Ra}_c = 1707.76$ (no-slip top/bottom) and $\mathrm{Ra}_c = 27\pi^4/4 \approx 657.51$ (free-slip).
    - **Differentially-Heated Cavity (de Vahl Davis 1983, *Int. J. Numer. Methods Fluids* 3:249–264):** At $\mathrm{Pr} = 0.71$, reference Nusselt numbers are $\mathrm{Nu} = 1.118$ ($\mathrm{Ra} = 10^3$), $2.243$ ($\mathrm{Ra} = 10^4$), and $4.519$ ($\mathrm{Ra} = 10^5$).
    - **Brunt–Väisälä Stratification:** For stable linear stratification $\partial T / \partial y = \Gamma > 0$ (hot top, cold bottom), fluid remains quiescent and small vertical perturbations oscillate at $N = \sqrt{\beta g \Gamma}$.
- **Non-Boussinesq Thermal Expansion (Variable Rest Density in PBF):**
  For large $\beta \Delta T$ where volumetric expansion itself matters (e.g., heated liquid column rising by $\Delta H / H \approx \beta \Delta T$), PBF naturally supports temperature-dependent rest density:
  $$\rho_{0,i}(T_i) = \frac{\rho_{0,\text{ref}}}{\mathrm{clamp}\!\left(1 + \beta (T_i - T_{\text{ref}}),\; f_{\min},\; f_{\max}\right)}$$
  with safe default bounds $[f_{\min}, f_{\max}] = [0.5, 2.0]$. Because PBF enforces $C_i = \max(\rho_i / \rho_{0,i} - 1, 0)$, heating lowers $\rho_{0,i}$, expanding particle volume AND creating buoyancy directly through hydrostatic pressure gradients.

### 2.2 Single-Phase SPH Marangoni Thermocapillary Flow
Surface tension force per unit volume decomposes into normal curvature and tangential Marangoni components (Brackbill, Kothe & Zemach 1992):
$$\mathbf{f}_S = \left(\sigma \kappa \hat{\mathbf{n}} + \nabla_s \sigma\right) \delta_s, \qquad \nabla_s \sigma = (\mathbf{I} - \hat{\mathbf{n}}\hat{\mathbf{n}}^T) \nabla \sigma = \sigma_T (\mathbf{I} - \hat{\mathbf{n}}\hat{\mathbf{n}}^T) \nabla T$$
Two major SPH discretizations exist in the literature:

1. **M1 — Single-Phase CSF with Renormalized Gradient (Bierwisch 2021, *Materials* 14(16):4530, `doi:10.3390/ma14164530`):**
   - Surface delta function from the unity gradient (Eq. 20): $\delta_i = \Xi_1 |\nabla 1_i|$ where $\nabla 1_i = \sum_j \frac{m_j}{\rho_j} \nabla W_{ij}$ (including solid boundary $\psi_b/\rho_0$ so walls are not misclassified as free surfaces).
   - Outward unit normal $\hat{\mathbf{n}}_i = -\nabla 1_i / |\nabla 1_i|$ (since $\nabla_i W_{ij}$ points from $i$ toward interior neighbors $j$).
   - Renormalized temperature gradient (Eq. 25): $\nabla T_i = \sum_j \frac{m_j}{\rho_j}(T_j - T_i) \mathbf{L}_i \nabla W_{ij}$ with $\mathbf{L}_i^{-1} = \sum_j \frac{m_j}{\rho_j} \nabla W_{ij} \otimes (\mathbf{x}_j - \mathbf{x}_i)$.
   - Tangential acceleration (Eq. 36): $\mathbf{a}_i^{\text{CSF}} = \frac{\delta_i}{\rho_i} \sigma_T (\mathbf{I} - \hat{\mathbf{n}}_i \hat{\mathbf{n}}_i^T) \nabla T_i$.
   - **Limitation:** Single-particle form is **not** pairwise antisymmetric — on a free-floating 3D droplet in vacuum with an internal $\nabla T$, $\sum_i m_i \mathbf{a}_i^{\text{CSF}} \neq 0$, causing spurious center-of-mass drift!

2. **M2 — Conservative Perturbation Capillary Stress Tensor (CSS — Lafaurie et al. 1994; Hu & Adams 2006; Adami et al. 2010):**
   Define the symmetric rank-2 tangential capillary stress tensor using the temperature perturbation $\Delta\sigma_i = \sigma(T_i) - \sigma_0$ (clamped so $\sigma(T_i) \ge 0$):
   $$\mathbf{\Pi}_i^{\text{Mar}} = \Delta\sigma_i \left(\mathbf{I} - \hat{\mathbf{n}}_i \hat{\mathbf{n}}_i^T\right) \delta_i$$
   and take the symmetric pairwise SPH divergence:
   $$\mathbf{a}_i^{\text{CSS}} = +\sum_j m_j \left(\frac{\mathbf{\Pi}_i^{\text{Mar}}}{\rho_i^2} + \frac{\mathbf{\Pi}_j^{\text{Mar}}}{\rho_j^2}\right) \nabla_i W_{ij}$$
   **Key Mathematical Properties (Verified Empirically Below):**
   - **Exact linear momentum conservation:** Because $\nabla_i W_{ij} = -\nabla_j W_{ji}$ and the bracket is symmetric in $(i, j)$, $\mathbf{F}_{ij} = -\mathbf{F}_{ji}$ identically, so $\sum_i m_i \mathbf{a}_i^{\text{CSS}} = \mathbf{0}$ to machine precision!
   - **Exact zero spurious normal force on flat free surfaces even in single-phase SPH (no air particles):** Because $(\mathbf{I} - \hat{\mathbf{n}}\hat{\mathbf{n}}^T)\hat{\mathbf{n}} = \mathbf{0}$, for any flat surface $\hat{\mathbf{n}} = \hat{\mathbf{y}}$, the normal row of $\mathbf{\Pi}_i$ is identically zero! One-sided normal kernel deficiency cannot leak into $a_y$, while tangential $\partial_x W_{ij}, \partial_z W_{ij}$ neighbor sums remain symmetric!
   - **Zero $3\times 3$ matrix inversion per particle:** Avoids building and Tikhonov-inverting $\mathbf{L}_i^{-1}$ for every surface particle.
   - **Clean composition with Akinci (2013) cohesion:** At uniform $T = T_{\text{ref}}$, $\Delta\sigma_i = 0 \implies \mathbf{\Pi}_i^{\text{Mar}} \equiv \mathbf{0}$ identically.

---

## 3. Empirical Nim 2.4.4 Verification & Traps Caught

All prototypes compiled and run on Nim 2.4.4 (`-d:release --mm:arc --passC:"-ffp-contract=off"`) across both `float64` and `float32`.

### 3.1 Trap 1 Caught: Discrete Single-Phase $\Xi_1 \approx 1.0017$ (NOT Continuum $2.0$)
In continuum math, $\int_{-\infty}^0 |\nabla c(y)|\, dy = c(-\infty) - c(0) = 1 - 0.5 = 0.5$, suggesting $\Xi_1 = 2.0$. However, in discrete particle summation $\sum_{y_i \le 0} |\nabla 1_i| \Delta x$, the surface layer at $y = 0$ carries a **full** particle volume $\Delta x^3$ (extending to $+\Delta x/2$) rather than a trapezoidal half-weight $\frac{1}{2}\Delta x$. Measuring $\Xi_1 = 1 / \sum_{y_i \le 0} |\nabla 1_i| \Delta x$ directly across all 3 `kernels.nim` kernels:

| Kernel | $H/\Delta x = 1.8$ | $H/\Delta x = 2.0$ | **$H/\Delta x = 2.1$ (default)** | $H/\Delta x = 2.4$ | $H/\Delta x = 2.8$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `fkWendlandC2` | 1.1095 | 1.0180 | **1.0017** | 1.0150 | 1.0086 |
| `fkCubicSpline` | 1.0387 | 0.9804 | **0.9804** | 1.0187 | 0.9860 |
| `fkPoly6Spiky` | 1.1079 | 1.0457 | **1.0421** | 1.0590 | 1.0113 |

**Verdict:** Using $\Xi_1 = 1.0$ (exact to $0.17\%$ for our default `fkWendlandC2` at $H = 2.1\Delta x$) avoids a **2× systematic force error** that naive continuum $\Xi_1 = 2.0$ would introduce.

### 3.2 Experiment 1 & 2: Flat-Surface Marangoni Traction (Bierwisch 2021 §3.7) & 3D Droplet Momentum Conservation
- **EXP 1 Setup:** 3D half-space slab ($\Delta x = 1\text{ mm}$, $H = 2.1\Delta x$, `fkWendlandC2`, $\nabla T = 10^4\text{ K/m}$, $\sigma_T = -1\text{ mN/(m}\cdot\text{K)}$, exact $\tau_x = -10.0000\text{ Pa}$).
- **EXP 2 Setup:** 3D free-floating spherical droplet in vacuum ($N = 515$ particles, $R = 10\text{ mm}$, $\nabla T = 5000\text{ K/m}$).

| Formulation | EXP 1 $\tau_x$ (f64) | EXP 1 Err | EXP 1 $\max|a_y|$ (f64 / f32) | EXP 2 $|\sum \mathbf{F}|$ (f64 / f32) | EXP 2 $|\sum \mathbf{T}|$ (f64 / f32) | EXP 2 Equator $a_x$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **M1 (CSF + $\mathbf{L}$-corr $\nabla T$)** | $-9.9882\text{ Pa}$ | $0.12\%$ | `2.38e-16` / `4.05e-06` | **`3.66e-03 N`** / `3.66e-03 N` | `4.42e-22` / `2.84e-13` | $-2.9081\text{ m/s}^2$ |
| **M1 (CSF + raw $\nabla T$)** | $-8.4920\text{ Pa}$ | $15.08\%$ | `2.38e-16` / `4.05e-06` | — | — | — |
| **M2 (Conservative CSS, $\rho_i$)** | **$-9.8978\text{ Pa}$** | **$1.02\%$** | **`3.30e-15` / `3.07e-05`** | **`3.05e-19 N` / `2.40e-09 N`** | **`6.95e-22` / `8.08e-13`** | **$-3.2861\text{ m/s}^2$** |
| **M2 (CSS, $\rho_0$)** | $-8.4920\text{ Pa}$ | $15.08\%$ | `2.57e-15` / `3.19e-05` | — | — | — |

**Key Takeaway:** Using actual SPH density $\rho_i$ in M2 (Conservative CSS) automatically compensates for free-surface kernel deficiency (dropping traction error from $15.08\%$ down to **$1.02\%$** with zero matrix inversion!), preserves **machine-precision linear momentum** (**16 orders of magnitude** better than CSF in `f64`), and exhibits **zero spurious normal force** on flat free surfaces.

### 3.3 Experiment 6: Dynamic Free-Surface Marangoni Basin Flow (40 Steps, `fkWendlandC2`)
3D basin ($10\times 5\times 3$ fluid particles, $\Delta x = 2\text{ mm}$, $\sigma_T = -2\text{ mN/(m}\cdot\text{K)}$, cold left wall $300\text{ K}$, hot right wall $400\text{ K}$, $\mu = 0.02\text{ Pa}\cdot\text{s}$, 2-layer static Akinci boundary shell included in $\nabla 1_i$):
- **`float64`:** `vx_surface = -2.4158e-03 m/s` (hot right $\to$ cold left), `vx_bottom = +7.3924e-04 m/s` (subsurface return eddy).
- **`float32`:** `vx_surface = -2.4188e-03 m/s`, `vx_bottom = +7.3964e-04 m/s` (**$0.12\%$ f32/f64 agreement**).
- **Trap 2 Caught:** Static (and dynamic) boundary particles weighted by $\psi_b / \rho_0$ **must** be included in $\nabla 1_i$; otherwise fluid particles adjacent to side/bottom walls register large $|\nabla 1_i|$ and experience spurious Marangoni wall traction.

### 3.4 Experiment 3 & 4: Natural Convection vs Stable Stratification & Trap 3 Caught
- **Trap 3 Caught (Closed-Box Lattice Over-Pressure):** On a Cartesian lattice with `fkWendlandC2` at $H = 2.1\Delta x$, initial $\rho_i / \rho_0 \approx 1.015 > 1$. In a sealed rigid box with unilateral PBF density clamping $C_i = \max(\rho_i/\rho_0 - 1, 0)$, the fluid cannot expand and bounces off the ceiling at $\text{rms}|\mathbf{v}| \approx 0.05\text{ m/s}$, masking gentle buoyancy velocities. In an open-top settled cavity ($8\times 8\times 3$, $\Delta x = 1\text{ cm}$, $\beta = 5\times 10^{-3}\text{ K}^{-1}$, $\Delta T = 40\text{ K}$, $\mu = 0.05\text{ Pa}\cdot\text{s}$, $k = 50\text{ W/(m}\cdot\text{K)}$, 40 settle steps + 60 convective steps):

| Case | `float64` ($v_{y,L}, v_{y,R}, v_{x,T}, v_{x,B}, L_z$) | `float32` ($v_{y,L}, v_{y,R}, v_{x,T}, v_{x,B}, L_z$) |
| :--- | :--- | :--- |
| **Control ($\beta = 0$)** | `vy=-6.84e-5`, `vx=±1.5e-13`, **`Lz=+7.92e-17`** | `vy=-5.2e-4`, `vx=-2.1e-3/+1.4e-4`, **`Lz=+6.59e-07`** |
| **Stable (hot top)** | `vy=-4.38e-4`, `vx=±6.3e-14`, **`Lz=-7.21e-16`** (quiescent) | `vy=-1.3e-3/+2.5e-4`, **`Lz=+3.24e-05`** (20× below conv.) |
| **Diff-Heated (hot left)** | **`vy_L=+5.07e-3`, `vy_R=-6.02e-3`, `vx_T=+1.50e-2`, `vx_B=-7.80e-3`, `Lz=-6.31e-4`** | **`vy_L=+7.06e-3`, `vy_R=-7.60e-3`, `vx_T=+1.56e-2`, `vx_B=-7.38e-3`, `Lz=-6.56e-4`** |

Exact clockwise convective roll forms in both `float64` and `float32` ($4\%$ $L_z$ parity), while stably stratified hot-top/cold-bottom remains quiescent ($L_z = -7.21\times 10^{-16}$ in `f64`).

---

## 4. Draft Build Slice 21 API & Invariant Plan

### 4.1 Pure Constitutive Helpers (`src/nim_physics/fluid/rheology.nim`)
```nim
type
  ThermalBuoyancyKind* = enum
    tbkNone              ## Disabled (0 overhead)
    tbkBoussinesq        ## Explicit body accel: a_b = -beta * (T - tRef) * g
    tbkThermalExpansion  ## Variable rest density: rho0(T) = rho0 / clamp(1 + beta*(T - tRef), minF, maxF)

  ThermalBuoyancyDef*[T: SomeFloat] = object
    kind*: ThermalBuoyancyKind
    beta*: T             ## Volumetric thermal expansion coeff (1/K), e.g. 2.07e-4 water
    tRef*: T             ## Reference temperature (K); <= 0 falls back to ThermalPhaseDef.tRef
    minDensityScale*: T  ## Lower clamp on 1 + beta*(T - tRef) (default: 0.5)
    maxDensityScale*: T  ## Upper clamp on 1 + beta*(T - tRef) (default: 2.0)

  MarangoniKind* = enum
    mkNone               ## Disabled (0 overhead)
    mkConservativeCss    ## Default: pairwise-antisymmetric CSS Pi = dSigma * (I - n*n^T) * delta_i
    mkTangentialCsf      ## Optional: Bierwisch (2021) Eq. 36 purely tangential CSF + L_i gradT

  MarangoniDef*[T: SomeFloat] = object
    kind*: MarangoniKind
    sigma0*: T           ## Reference surface tension at tRef (N/m), used for non-negative clamp
    sigmaT*: T           ## d(sigma)/dT (N/(m*K)), typically negative (e.g. -1.6e-4 water)
    tRef*: T             ## Reference temperature (K); <= 0 falls back to ThermalPhaseDef.tRef
    deltaXi*: T          ## Surface delta normalization Xi1 (default: 1.0 for Wendland C2 H=2.1*dx)
    surfaceGradMin*: T   ## Threshold on |grad1| * H to activate surface stress (default: 0.05)
```
Pure functions: `defaultThermalBuoyancy[T]`, `defaultMarangoni[T]`, `evalBoussinesqAccel[T]`, `evalThermalRestDensity[T]`, `evalMarangoniDeltaSigma[T]`, `evalMarangoniStressTensor[T]`.

### 4.2 Solver Integration (`pbf_solver.nim` & `multiphysics_world.nim`)
- Add `buoyancy*: ThermalBuoyancyDef[T]` and `marangoni*: MarangoniDef[T]` to `PbfConfig[T]` and `FluidPhaseDef[T]` (default `tbkNone` / `mkNone`, zero overhead and bitwise-identical existing tests when disabled).
- Inject Boussinesq acceleration inside the PBF substep external-force pass (`stepSubstepSlab` / `stepSubstepCsr`), and evaluate `evalThermalRestDensity` in the PBF density constraint when `tbkThermalExpansion` is active.
- Add zero-alloc scratch arrays in `PbfScratch[T]` for `marGrad1`, `marPi` (6 floats per particle via `SymMat3[T]` — since $\mathbf{\Pi}_i$ is symmetric!!), and compute `applyMarangoniForce` after density/neighbor assembly including static + dynamic boundary $\psi_b$ in $\nabla 1_i$.
- Ensure full parallel `ForkJoinPool` execution with deterministic per-particle reads/writes (exact `ser == T1 == T4 == T8`).

### 4.3 Planned Numerical Invariant Gates (Slice 21)
- **TB-1 (Stable Stratification):** Hot-top / cold-bottom settled column stays quiescent ($|L_z| < 10^{-12}$ f64, $< 10^{-4}$ f32).
- **TB-2 (Differentially-Heated Natural Convection):** Clockwise roll ($v_{y,\text{hot}} > 0, v_{y,\text{cold}} < 0, v_{x,\text{top}} > 0, v_{x,\text{bot}} < 0, L_z < 0$) matching between `f64` and `f32`.
- **TB-3 (Non-Boussinesq Thermal Expansion):** Heating a settled liquid column by $\Delta T$ raises its free-surface COM by $\Delta y_{\text{COM}} / y_{\text{COM}} \approx \frac{1}{2}\beta\Delta T$ (within tolerance) and conserves total particle mass identically.
- **MG-1 (Bierwisch 2021 §3.7 Flat-Surface Traction):** Integrated tangential surface traction $\tau_x$ within $2\%$ of $\sigma_T \nabla_s T = -10.0\text{ Pa}$ with spurious normal acceleration $< 10^{-13}$ (f64) / $< 10^{-4}$ (f32).
- **MG-2 (3D Droplet Free-Space Momentum Conservation):** Conservative CSS preserves $|\sum \mathbf{F}| < 10^{-15}$ (f64) / $< 10^{-7}$ (f32) and $|\sum \mathbf{T}| < 10^{-15}$ (f64) / $< 10^{-8}$ (f32) while driving tangential surface current.
- **MG-3 (Dynamic Marangoni Basin + Determinism & Zero-Alloc):** Surface current flows hot $\to$ cold with subsurface return eddy, bitwise-exact `ser == T1 == T4 == T8`, and `(allocCount: 0, deallocCount: 0)` under ARC & ORC.

---

## 5. Cartograph Registry Audit & Upgrade Plan

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists; no physics department.
- **Library search (`.cartograph/library/universal/`):** Searched `widget.json` for `buoyancy|marangoni|convection|boussinesq|thermocapillary`. No standalone buoyancy or Marangoni widgets exist.
- **Reuse & Upgrade Plan (no duplicates):**
  1. Upgrade `universal-rheology3d-nim` (`v1.1.0 -> v1.2.0`): add `ThermalBuoyancyKind`, `ThermalBuoyancyDef`, `MarangoniKind`, `MarangoniDef`, `evalBoussinesqAccel`, `evalThermalRestDensity`, `evalMarangoniDeltaSigma`, and `evalMarangoniStressTensor` (returning `SymMat3[T]`!) + unit tests.
  2. Upgrade `universal-pbf-fluid3d-nim` (`v1.5.0 -> v1.6.0`): integrate Boussinesq/Thermal-Expansion buoyancy and Conservative CSS Marangoni force into the standalone PBF widget + invariant tests.

---

## 6. Citations

1. **Bierwisch, C. (2021).** *Consistent Thermo-Capillarity and Thermal Boundary Conditions for Single-Phase Smoothed Particle Hydrodynamics.* Materials (Basel), 14(16):4530. `doi:10.3390/ma14164530`.
2. **de Vahl Davis, G. (1983).** *Natural convection of air in a square cavity: A bench mark numerical solution.* Int. J. Numer. Methods Fluids, 3(3):249–264. `doi:10.1002/fld.1650030305`.
3. **Hu, X. Y. & Adams, N. A. (2006).** *A multi-phase SPH method for macroscopic and mesoscopic flows.* J. Comput. Phys., 213(2):844–861.
4. **Lafaurie, B., Nardone, C., Scardovelli, R., Zaleski, S. & Zanetti, G. (1994).** *Modelling merging and fragmentation in multiphase flows with SURFER.* J. Comput. Phys., 113(1):134–147.
5. **Adami, S., Hu, X. Y. & Adams, N. A. (2010).** *A new surface-tension formulation for multi-phase SPH using a reproducing divergence approximation.* J. Comput. Phys., 229(13):5011–5021.
6. **Brackbill, J. U., Kothe, D. B. & Zemach, C. (1992).** *A continuum method for modeling surface tension.* J. Comput. Phys., 100(2):335–354.
7. **Young, N. O., Goldstein, J. S. & Block, M. J. (1959).** *The motion of bubbles in a vertical temperature gradient.* J. Fluid Mech., 6(3):350–356.
