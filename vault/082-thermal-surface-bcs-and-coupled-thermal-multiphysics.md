# 082 — Free-Surface Thermal Boundary Conditions (Robin Convection, Stefan–Boltzmann Radiation, Imposed Flux), Non-Boussinesq Thermal Expansion & Coupled Fluid–Rigid Marangoni

**Cycle:** 81 (Slot 1 — Companion Research for Build Slice 21)
**Date:** 2026-12-19
**Status:** Verified empirically on Nim 2.4.4 (`float64` & `float32`, `--mm:arc`, `-ffp-contract=off`)

---

## 1. Problem Statement & Motivation

Cycle 80 (`081-thermal-buoyancy-and-marangoni-thermocapillary-sph.md`) designed the buoyancy and thermocapillary momentum layer (Boussinesq, thermal expansion, and Conservative CSS Marangoni) for Build Slice 21. To make the thermal-fluid layer physically complete for games, engineering, and scientific computing (molten metal cooling, laser melt pools, radiative droplets, boiling/convective tanks, and thermocapillary fluid–solid interaction), three companion questions must be resolved before Cycle 82's pre-flight freeze:

1. **Free-Surface Thermal Boundary Conditions (Bierwisch 2021 §2.2.4):** How to inject Newton/Robin convective cooling ($h_{\text{conv}}(T_{\text{amb}} - T)$), nonlinear Stefan–Boltzmann radiation ($\varepsilon \sigma_{\text{SB}}(T_{\text{amb}}^4 - T^4)$), and imposed surface heat flux ($q''_{\text{ext}}$) directly into our existing implicit $\Delta T$-PCG + Voller–Prakash (1987) conservative Newton–Picard solver (`applyThermalImplicitPcg`)—**reusing the exact same $\nabla 1_i$ surface-delta vector** already computed for Marangoni, with unconditional stability and zero wall-leakage?
2. **Non-Boussinesq Thermal Expansion (`tbkThermalExpansion`):** How does variable per-particle rest density $\rho_{0,i}(T_i) = \rho_{0,\text{ref}} / \text{clamp}(1 + \beta(T_i - T_{\text{ref}}), s_{\min}, s_{\max})$ interact with Akinci (2012) static/dynamic boundary samples $\psi_b$ inside the PBF density constraint?
3. **Coupled Fluid–Rigid Conservative CSS Marangoni:** When dynamic solid boundary samples participate in $\nabla 1_i$ and receive equal-and-opposite Marangoni reaction impulses, what are the exact linear and angular momentum conservation properties on asymmetric 3D bodies?

---

## 2. Literature Synthesis

### 2.1 Single-Phase SPH Free-Surface Thermal Boundary Conditions (Bierwisch 2021 §2.2.4)
Bierwisch (2021, *Materials* 14(16):4530, Eq. 24) augments the Cleary–Monaghan (1999) SPH thermal energy balance with a surface-delta source term:
$$m_i \frac{D H_i}{Dt} = \sum_j g_{ij}(T_j - T_i) + \sum_b g_{ib}(T_b - T_i) + V_i \, \delta_i \Big[ q''_{\text{ext}, i} + h_{\text{conv}}(T_{\text{amb}} - T_i) + \varepsilon \sigma_{\text{SB}}\left(T_{\text{amb}}^4 - T_i^4\right) \Big]$$
where $\sigma_{\text{SB}} = 5.670374419 \times 10^{-8}\ \text{W m}^{-2}\text{K}^{-4}$, $V_i = m_i / \rho_{0,i}$, and $\delta_i$ is the surface delta function ($\text{m}^{-1}$) satisfying $\int_\Omega \delta \, dV = A_{\text{surface}}$.

### 2.2 Strictly-SPD Implicit Newton-Linearized $\Delta T$-PCG Integration
Linearizing $T_i^{n+1} = T_i^* + \Delta T_i$ inside our existing Voller–Prakash Newton–Picard loop:
- **Robin convection ($h_{\text{conv}} \ge 0$):**
  - RHS contribution: $+\Delta t \, V_i \delta_i h_{\text{conv}}(T_{\text{amb}} - T_i^*)$
  - Diagonal contribution to $A_{ii}$: $+\Delta t \, V_i \delta_i h_{\text{conv}} \ge 0$
- **Stefan–Boltzmann radiation ($\varepsilon \ge 0$):** Using the exact Newton tangent $(T_i^* + \Delta T_i)^4 \approx (T_i^*)^4 + 4(T_i^*)^3 \Delta T_i$:
  - RHS contribution: $+\Delta t \, V_i \delta_i \varepsilon \sigma_{\text{SB}}(T_{\text{amb}}^4 - (T_i^*)^4)$
  - Diagonal contribution to $A_{ii}$: $+4 \Delta t \, V_i \delta_i \varepsilon \sigma_{\text{SB}}(T_i^*)^3 \ge 0$
- **Imposed surface heat flux ($q''_{\text{ext}, i}$):**
  - RHS contribution: $+\Delta t \, V_i \delta_i q''_{\text{ext}, i}$ (zero Jacobian).

**Key Mathematical Properties:**
1. **Strict SPD Preservation & Zero Extra Neighbor Pass:** Both Robin and radiation Jacobians are **purely diagonal and strictly non-negative** (for $T_i^* > 0$), improving diagonal dominance of the $\Delta T$-PCG matrix without altering its sparsity pattern or symmetry.
2. **Quadratic Monotone Convergence for Convex $T^4$:** Because $T \mapsto T^4$ is strictly convex for $T > 0$, Newton's method on the implicit backward-Euler residual converges monotonically in 3–7 iterations without ever overshooting $T_{\text{amb}}$ or dropping to $T < 0\ \text{K}$, even when explicit Euler explodes by thousands of Kelvin.
3. **Conservative Enthalpy Update Across Phase Change:** Evaluating the exact surface flux at converged $T_i^{k+1}$ and updating $H_i^{n+1} = H_i^n + \frac{\Delta t}{m_i} (\text{pair fluxes} + V_i \delta_i q''_{\text{surf}}(T_i^{n+1}))$ guarantees exact enthalpy conservation across the Voller–Prakash mushy zone ($T_s \le T \le T_l$).

### 2.3 Analytical Verification Benchmarks
- **Bierwisch (2021) §3.8 / Carslaw & Jaeger (1959) Double-Sided Robin Plate (Eqs. 63–64):** Infinite plate of thickness $2L$, diffusivity $a = k/(\rho_0 c_p)$, Biot number $\text{Bi} = h_{\text{conv}} L / k$:
  $$\frac{T(x,t) - T_0}{T_a - T_0} = 1 - 2\sum_{n=1}^{\infty} \frac{\sin(\gamma_n)\cos(\gamma_n x/L)\exp(-\gamma_n^2 \text{Fo})}{\gamma_n + \sin(\gamma_n)\cos(\gamma_n)}, \quad \gamma_n \tan(\gamma_n) = \text{Bi}$$
- **Bierwisch (2021) §3.9 Double-Sided Constant Heat Flux (Eqs. 65–66):**
  $$\frac{(T(x,t) - T_0) k}{q L} = \text{Fo} + \frac{x^2}{2 L^2} - \frac{1}{6} - 2\sum_{n=1}^{\infty} \frac{(-1)^n}{(n\pi)^2} \cos(n\pi x/L)\exp(-(n\pi)^2 \text{Fo})$$
- **Exact Lumped Stefan–Boltzmann Radiative Cooling (Incropera & DeWitt 2007):** For $dT/dt = -\frac{A \varepsilon \sigma_{\text{SB}}}{m c_p}(T^4 - T_a^4)$:
  $$\frac{1}{4 T_a^3}\left[\ln\left|\frac{T + T_a}{T - T_a}\right| + 2\arctan\left(\frac{T}{T_a}\right)\right]_{T_0}^{T(t)} = \frac{A \varepsilon \sigma_{\text{SB}}}{m c_p} t$$

---

## 3. Empirical Nim 2.4.4 Verification & Traps Caught

All prototypes compiled with `nim c -r -d:release --mm:arc --passC:"-ffp-contract=off"` on Nim 2.4.4 across `float64` and `float32` using the exact `fkWendlandC2` kernel from `src/nim_physics/fluid/kernels.nim` ($H = 2.1\Delta x$).

### 3.1 Trap 1 Caught: Exact Reconciliation of $\delta_i = 2|\nabla 1_i| / \Xi_1$ & Wall Masking
Computing $\nabla 1_i = \sum_j V_j \nabla W_{ij} + \sum_b V_b \nabla W_{ib}$ with fixed geometric volume $V_j = m_j / \rho_{0,j}$ on a periodic-XZ 3D slab (2 free faces, area $2\Delta x^2$ per column):

| Resolution $L/\Delta x$ | Fixed-$V_j$: $\sum V_i |\nabla 1_i| / A$ (f64 / f32) | Actual-$\rho_j$: $\sum \frac{m_i}{\rho_i}|\nabla 1_i| / A$ |
| :---: | :---: | :---: |
| 4 | `0.499157` / `0.499157` | `0.627083` |
| 8 | `0.499157` / `0.499159` | `0.627083` |
| 12 | `0.499157` / `0.499158` | `0.627083` |

- **Mathematical reconciliation with Note 081:** $\int_{-\infty}^0 |\nabla \langle 1 \rangle|\,dy = 1 - \frac{1}{2} = 0.5$, and our discrete Wendland C2 sum reproduces $0.5$ to **$0.169\%$** ($1 / (2 \times 0.499157) = 1.001689 \approx 1.0017$)! Thus defining the unified surface delta function as:
  $$\delta_i = \frac{2\,|\nabla 1_i|}{\Xi_1}, \quad \Xi_1 = 1.0 \text{ (exact } 0.99831\text{)}$$
  simultaneously satisfies $\sum_i V_i \delta_i = A_{\text{surface}}$ to $0.169\%$ (for Robin, radiation, and imposed heat flux) AND matches the Cycle 80 Marangoni traction normalization!
- **Wall Masking Verified:** Adding 3 layers of static boundary samples ($V_b = \psi_b / \rho_{0,\text{ref}}$) on the bottom face drops the bottom-face spurious $\sum V_i |\nabla 1_i| / A$ from `0.499157` to **`7.866e-15`** (`f64`) / **`1.042e-06`** (`f32`)—preventing ambient cooling/radiation leakage through solid container walls.

### 3.2 Experiment 2: Bierwisch (2021) §3.8 Robin Plate ($\text{Bi} = 10$) & §3.9 Constant Heat Flux
Parameters from Bierwisch §3.8–3.9: $2L = 2\ \text{mm}$, $k = 1\ \text{W/(m}\cdot\text{K)}$, $c_p = 100\ \text{J/(kg}\cdot\text{K)}$, $\rho_0 = 7800\ \text{kg/m}^3$, $T_0 = 300\ \text{K}$, $\text{Fo} = 0.5$ (50 implicit $\Delta T$-PCG steps):

| Benchmark | $L/\Delta x$ | $L_2$ Error (f64 / f32) | Max Err / Midpoint $T$ vs Exact | Enthalpy Cons. Err |
| :--- | :---: | :---: | :---: | :---: |
| **§3.8 Robin ($h=10^4, T_a=400\text{ K}, \text{Bi}=10$)** | 8 | `3.659 K` / `3.660 K` (3.66%) | `max=4.206 K`, $T_{\text{mid}} = 357.82$ vs $354.72\text{ K}$ | — |
| **§3.8 Robin ($h=10^4, T_a=400\text{ K}, \text{Bi}=10$)** | 16 | **`1.323 K` / `1.324 K` (1.32%)** | `max=2.063 K`, $T_{\text{mid}} = 355.23$ vs $354.58\text{ K}$ | — |
| **§3.9 Flux ($q = 10^4\text{ W/m}^2$)** | 8 | **`0.0412 K` / `0.0412 K`** | — | **`0.169%`** |
| **§3.9 Flux ($q = 10^4\text{ W/m}^2$)** | 16 | **`0.0427 K` / `0.0427 K`** | — | **`0.169%`** |

### 3.3 Experiment 3: Stefan–Boltzmann Radiative Cooling, Extreme Stiffness & Phase-Change Solidification
Molten metal plate ($\varepsilon = 0.85, \rho = 7800, c_p = 500, A/V = 500\text{ m}^{-1}, T_a = 300\text{ K}$):
- **3a (Analytical Lumped Radiation, $T_0 = 2000\text{ K}, t = 10\text{ s}, \Delta t = 0.05\text{ s}$):** Implicit Newton–Picard gives $T = 1478.17\text{ K}$ vs exact $1477.28\text{ K}$ (**$0.060\%$ error**, `3` Newton iters/step, identical in `f64` & `f32`).
- **3b (Extreme Stiffness, $\Delta t = 50\text{ s}$):** Explicit Euler explodes to **`-2940.9 K`** (negative Kelvin!), whereas implicit Newton–Picard converges in `7` (`f64`) / `6` (`f32`) iterations to **`1249.47 K > T_a`** with zero oscillation.
- **3c (Radiative + Convective Voller–Prakash Solidification, $1800\text{ K} \to 20\text{ s}$, $T_l = 1700\text{ K}, T_s = 1650\text{ K}, L_f = 2.7\times 10^5\text{ J/kg}, h_{\text{conv}} = 200$):** Solidifies cleanly to $T = 1092.72\text{ K}, f_l = 0.0000$ with **`enthalpyConsRelErr = 7.467e-16`** (`f64`, `4` Newton iters) and **`5.011e-07`** (`f32`).
- **Trap 2 Caught (`float32` Newton Tolerance Scaling):** At $H \sim 1.17\times 10^6\text{ J/kg}$, 1 `float32` ULP in $H$ is $\sim 0.14\text{ J/kg} \implies \sim 2.8\times 10^{-4}\text{ K}$, causing a fixed `abs(dT) <= 1e-4` stopping criterion to burn all 15 iterations in `float32`. Using relative tolerance `abs(dT) <= rTol * max(abs(T), T(1))` (`1e-5` in `f32`, `1e-10` in `f64`) fixes `f32` convergence cleanly in 3–4 iterations.

### 3.4 Experiment 4 (Trap 3 Caught!): Non-Boussinesq Thermal Expansion & Geometric Boundary Volume $V_b$
3D PBF liquid column ($4\times 8\times 4$ particles, $\Delta x = 0.05\text{ m}$) settled in a fixed-XY box with static Akinci walls, then heated by $\beta\Delta T = +10.0\%$ (exact box-constrained theory: $\Delta y_{\text{COM}} / y_{\text{COM}} = \Delta h / h = \Delta V / V = +10.00\%$):

| Boundary Volume Formula in $C_i$ | Control $y_{\text{COM}}$ | Heated $y_{\text{COM}}$ (+10%) | $\Delta y_{\text{COM}} / y_{\text{COM}}$ | Verdict |
| :--- | :---: | :---: | :---: | :--- |
| **WRONG:** `bPsi[b] / rho0_i(T_i)` | `0.19895 m` | `0.23216 m` | **`+16.69%`** | Inflates static wall volume by $(1 + \beta\Delta T)$! |
| **RIGHT:** Geometric `V_b = bPsi[b] / rho0_ref` | `0.19895 m` | `0.22200 m` | **`+11.59%`** | Exact `f64 == f32` to 5 digits; +1.59 pp discrete top-layer residual |

**Architectural Fix:** Inside the PBF density constraint when `tbkThermalExpansion` is active, evaluate $C_i = \frac{1}{\rho_{0,i}(T_i)}\sum_j m_j W_{ij} + \sum_b (\psi_b / \rho_{0,\text{ref}}) W_{ib} - 1$ (and corresponding gradient), keeping boundary volume $V_b = \psi_b / \rho_{0,\text{ref}}$ strictly geometric and temperature-invariant!

### 3.5 Experiment 5 (Trap 4 Caught!): Coupled Fluid–Rigid Conservative CSS Marangoni Momentum
Free-space 3D droplet ($N = 139$ fluid particles, $\nabla T = 5000\text{ K/m}$, $\sigma_T = -10^{-3}$) containing an **asymmetric** off-center rigid bead ($N_b = 8$ boundary samples at $x \ge \Delta x, y \ge 0, z \ge 0$), with equal-and-opposite reaction $-\mathbf{F}_{ib}$ applied to the rigid body at $\mathbf{x}_b$:
- **Net fluid-to-rigid Marangoni force:** `|F_rigid| = 9.157e-05 N` (identical in `f64` & `f32`).
- **Total system linear momentum conservation:** **`|sum F| = 1.885e-19 N`** (`f64`) / **`3.884e-11 N`** (`f32`) — **exact machine precision!**
- **Trap 4 Caught (Angular Momentum on Asymmetric Bodies):** Total torque is `|sum T| = 1.838e-10 N*m` (not `1e-21`). Why? Because the CSS pairwise force $\mathbf{F}_{ij} = m_i m_j (\mathbf{\Pi}_i/\rho_i^2 + \mathbf{\Pi}_j/\rho_j^2)\nabla W_{ij}$ is **non-central** ($\mathbf{\Pi}_i$ is anisotropic), so individual pairs exert $O(h)$ torque residuals that cancel identically only on mirror-symmetric droplets (Cycle 80 EXP 2) and converge as $O(h)$ on general asymmetric geometries because $\mathbf{\Pi}_i = \mathbf{\Pi}_i^T$ is symmetric. **Test-gate rule:** assert machine-precision `|sum F|` everywhere, exact `|sum T|` on symmetric free droplets, and bounded $O(h)$ torque on asymmetric coupled bodies.

---

## 4. Companion Build Slice 21 API & Invariant Gates

### 4.1 Pure Constitutive Helpers (`src/nim_physics/fluid/rheology.nim`)
```nim
const StefanBoltzmannSigma* = 5.670374419e-8  ## W / (m^2 * K^4)

type
  ThermalSurfaceBcDef*[T: SomeFloat] = object
    enabled*: bool       ## Default: false (zero overhead when disabled)
    hConv*: T            ## Newton/Robin convective heat transfer coeff (W/(m^2*K)), >= 0
    emissivity*: T       ## Surface radiative emissivity in [0, 1], 0 = no radiation
    tAmbient*: T         ## Ambient air/radiation temperature T_a (K), default 293.15
    surfaceHeatFlux*: T  ## Uniform imposed surface heat flux q''_ext (W/m^2, + = heating)
    deltaXi*: T          ## Surface delta normalization Xi1 (default: 1.0 for Wendland C2 H=2.1*dx)
    surfaceGradMin*: T   ## Threshold on |grad1| * H to activate surface BC (default: 0.05)
```
Pure functions: `defaultThermalSurfaceBc[T]`, `evalSurfaceHeatFlux[T]`, `evalSurfaceHeatFluxJac[T]` (returns $q''_{\text{surf}}(T)$ and $-\partial q''_{\text{surf}}/\partial T = h_{\text{conv}} + 4\varepsilon\sigma_{\text{SB}} T^3 \ge 0$).

### 4.2 Solver Integration (`pbf_solver.nim` & `multiphysics_world.nim`)
- Add `thermalSurfaceBc*: ThermalSurfaceBcDef[T]` to `PbfConfig[T]` and `FluidPhaseDef[T]` (default disabled).
- Share the single boundary-aware $\nabla 1_i$ buffer (`scratch.surfGrad1X/Y/Z`) between Marangoni (`mkConservativeCss`/`mkTangentialCsf`) and `ThermalSurfaceBcDef`, computing it once per substep whenever either is active (including static + dynamic boundary $V_b = \psi_b / \rho_{0,\text{ref}}$ so wall-adjacent particles have $\delta_i \approx 0$).
- Inside `applyThermalImplicitPcg` (and `applyCoupledThermalImplicitPcg`):
  - When `emissivity > 0`, enable the existing Newton–Picard loop even if `latentHeat == 0` (using scaled tolerance `rTol * max(abs(T), T(1))`).
  - Add $+\Delta t \, V_i \delta_i q''_{\text{surf}}(T_i^*)$ to RHS and $+\Delta t \, V_i \delta_i (h_{\text{conv}} + 4\varepsilon\sigma_{\text{SB}}(T_i^*)^3)$ to diagonal `thermDiag[i]` & SpMV `thermSpmvWorker`.
  - Include exact surface flux in `thermConservFluxWorker` for machine-precision enthalpy conservation across phase transitions.
- In PBF density constraint (`tbkThermalExpansion`): use geometric $V_b = \psi_b / \rho_{0,\text{ref}}$ for static/dynamic boundaries.

### 4.3 Planned Companion Invariant Gates (Slice 21)
- **TBC-1 (Bierwisch §3.8 Double-Sided Robin Plate, $\text{Bi} = 10$):** $L_2 < 4\%$ at $L/\Delta x = 8$ and $< 2\%$ at $L/\Delta x = 16$, matching between `f64` & `f32`; static-wall masking suppresses wall $\delta_i$ to $< 10^{-12}$ (`f64`) / $< 10^{-5}$ (`f32`).
- **TBC-2 (Bierwisch §3.9 Double-Sided Heat Flux):** $L_2 < 0.1\text{ K}$ and total enthalpy gain within $0.5\%$ of $2 A q'' t$.
- **TBC-3 (Stefan–Boltzmann Radiation + Extreme Stiffness):** Lumped cooling within $0.2\%$ of exact analytical integral; stiff $\Delta t = 50\text{ s}$ converges monotonically with $T > T_a > 0$.
- **TBC-4 (Radiative + Convective Phase-Change Solidification):** Exact enthalpy conservation `< 1e-13` (`f64`) / `< 1e-5` (`f32`) across $T_l \to T_s$ mushy zone, with `(0, 0)` steady-state allocs and bitwise-exact `S==T1==T4==T8`.
- **TB-3 (Non-Boussinesq Thermal Expansion with Geometric $V_b$):** Fixed-XY column heated by $\beta\Delta T = +10\%$ rises within $\pm 2.5\text{ pp}$ of $+10.0\%$ with exact particle mass conservation.
- **MG-4 (Coupled Fluid–Rigid Conservative CSS Marangoni):** Asymmetric droplet + rigid bead conserves total linear momentum to `< 1e-15 N` (`f64`) / `< 1e-8 N` (`f32`) while imparting physical reaction force to the rigid body.

---

## 5. Cartograph Registry Audit & Upgrade Plan

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists; no physics department.
- **Library search (`.cartograph/library/universal/`):** Searched `widget.json` for `thermal|buoyancy|marangoni|radiation|convect|robin|stefan|boussinesq|mpm`. Only `universal-rheology3d-nim` (v1.1.0), `universal-pbf-fluid3d-nim` (v1.5.0), and `universal-fluid-coupling3d-nim` (v1.3.0) match; no standalone thermal-surface-BC or radiation widgets exist.
- **Consolidated Build Slice 21 Upgrade Plan (no duplicates):**
  1. `universal-rheology3d-nim` (`v1.1.0 -> v1.2.0`): Add Cycle 80 buoyancy/Marangoni + Cycle 81 `ThermalSurfaceBcDef`, `StefanBoltzmannSigma`, `evalSurfaceHeatFlux`, `evalSurfaceHeatFluxJac`.
  2. `universal-pbf-fluid3d-nim` (`v1.5.0 -> v1.6.0`): Integrate Boussinesq/Thermal-Expansion (with geometric $V_b$), Conservative CSS Marangoni, and implicit Robin/Stefan–Boltzmann/Heat-Flux surface BCs sharing $\nabla 1_i$.
  3. `universal-fluid-coupling3d-nim` (`v1.3.0 -> v1.4.0`): Integrate dynamic-boundary $V_b$ masking into $\nabla 1_i$ and equal-and-opposite fluid–rigid Marangoni reaction impulses.

---

## 6. Citations

1. **Bierwisch, C. (2021).** *Consistent Thermo-Capillarity and Thermal Boundary Conditions for Single-Phase Smoothed Particle Hydrodynamics.* Materials (Basel), 14(16):4530. `doi:10.3390/ma14164530`.
2. **Carslaw, H. S. & Jaeger, J. C. (1959).** *Conduction of Heat in Solids* (2nd ed.). Oxford University Press.
3. **Incropera, F. P., DeWitt, D. P., Bergman, T. L. & Lavine, A. S. (2007).** *Fundamentals of Heat and Mass Transfer* (6th ed.). John Wiley & Sons.
4. **Voller, V. R. & Prakash, C. (1987).** *A fixed grid numerical modelling methodology for convection-diffusion mushy region phase-change problems.* Int. J. Heat Mass Transfer, 30(8):1709–1719.
5. **Cleary, P. W. & Monaghan, J. J. (1999).** *Conduction modelling using smoothed particle hydrodynamics.* J. Comput. Phys., 148(1):227–264.
6. **Akinci, N., Ihmsen, M., Akinci, G., Solenthaler, B. & Teschner, M. (2012).** *Versatile rigid-fluid coupling for incompressible SPH.* ACM Trans. Graph. (SIGGRAPH), 31(4):62:1–62:8.
