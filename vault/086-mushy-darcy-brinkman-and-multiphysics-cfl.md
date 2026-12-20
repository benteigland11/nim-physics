# 086 — Mushy-Zone Carman–Kozeny Darcy–Brinkman Drag & Multi-Physics Adaptive CFL

**Cycle:** 85 (Slot 1 — Build Slice 22 Research Part B)  
**Date:** 2026-12-19  
**Status:** Empirically verified on Nim 2.4.4 (`float64` & `float32`, `--mm:arc`, `-ffp-contract=off`)

---

## 1. Motivation & Scope

Build Slice 20 introduced latent-heat liquid fraction $f_l \in [0, 1]$ (`f.liquidFrac[i]`) and mushy-zone viscosity scaling (`tvkMushyZone`), while Slice 21 & Note 085 added thermal buoyancy, Conservative CSS Marangoni, and multi-phase liquid–liquid interfacial tension $\sigma_{\alpha\beta}(T)$. Two critical physical & numerical gaps remain for Slice 22:

1. **Mushy-Zone & Porous-Media Momentum Sink (Darcy–Forchheimer–Brinkman):** Viscosity amplification alone (`tvkMushyZone`) only damps *relative shear* between fluid particles—a completely solidified plug ($f_l = 0$) still translates freely under gravity unless anchored by a volumetric momentum sink against the dendritic/porous solid frame (Voller & Prakash 1987; Brent, Voller & Reid 1988). Similarly, porous rigid bodies (screens, filters, sponges, solidifying crusts) need momentum- and angular-momentum-conserving two-way Darcy–Forchheimer drag.
2. **Multi-Physics Adaptive CFL Controller:** `computeCflSubsteps` and `MultiPhysicsCoupler` Design A+ currently bound only advective + gravity speed ($\Delta t_{\text{adv}}$). When explicit surface tension / interfacial CSS ($\sigma_{\alpha\beta}$) or thermocapillary Marangoni ($\sigma_T \nabla_s T$) or strong thermal buoyancy ($\beta \Delta T g$) is active, advective-only CFL allows capillary waves to blow up catastrophically on stiff/light interfaces.

---

## 2. Theory & Numerical Formulations

### 2.1 Carman–Kozeny Mushy-Zone & Darcy–Forchheimer–Brinkman Law

In enthalpy–porosity solidification (Voller & Prakash 1987; Brent, Voller & Reid 1988) and general porous-media flow (Brinkman 1947; Whitaker 1996; Nield & Bejan 2017):
$$\rho \frac{D\mathbf{v}}{Dt} = -\nabla p + \mu_{\text{eff}} \nabla^2 \mathbf{v} + \rho \mathbf{g} - \rho \alpha_D (\mathbf{v} - \mathbf{v}_s) - \rho \beta_F |\mathbf{v} - \mathbf{v}_s|(\mathbf{v} - \mathbf{v}_s)$$
where:
- **Mushy-zone Carman–Kozeny rate:** $\alpha_D(f_l) = \frac{A_{\text{mush}}}{\rho} \frac{(1 - f_l)^2}{f_l^3 + \epsilon_{\text{mush}}}$, with $A_{\text{mush}} \in [10^4, 10^8]\,\text{kg}/(\text{m}^3\cdot\text{s})$ (Brent–Voller–Reid 1988 gallium: $A_{\text{mush}} = 1.6\times 10^6$, $\epsilon_{\text{mush}} = 10^{-3}$).
- **Porous-media Darcy–Forchheimer rates:** $\alpha_D = \frac{\mu}{\rho K}$ and $\beta_F = \frac{C_F}{\sqrt{K}}$ (permeability $K\,[\text{m}^2]$, Forchheimer inertial coefficient $C_F$).

### 2.2 Exact Citardauq Backward-Euler Solver for Nonlinear Darcy–Forchheimer

Explicit Euler diverges whenever $\Delta t\,\alpha_D > 2$ (which happens at $\Delta t \sim 10^{-6}\,\text{s}$ in solidified alloys). Solving the implicit Backward-Euler relative-velocity equation
$$\mathbf{u}^{n+1} - \mathbf{u}^n = -\Delta t\left(\alpha_D + \beta_F |\mathbf{u}^{n+1}|\right)\mathbf{u}^{n+1}$$
exploits collinearity ($\mathbf{u}^{n+1} = \frac{s_1}{s_0}\mathbf{u}^n$, $s_0 = |\mathbf{u}^n|$) to yield the unique, $L$-stable, cancellation-free **Citardauq closed-form root**:
$$s_1 = \frac{2 s_0}{a + \sqrt{a^2 + 4 b s_0}}, \qquad a = 1 + \Delta t\,\alpha_D, \quad b = \Delta t\,\beta_F$$
- Reduces identically to $s_1 = s_0 / (1 + \Delta t\,\alpha_D)$ when $\beta_F = 0$.
- Strictly dissipative ($0 \le s_1 \le s_0$) for all $\Delta t > 0, \alpha_D \ge 0, \beta_F \ge 0$ with **zero CFL penalty**.

### 2.3 Monolithic Darcy–Brinkman Diagonal Embedding (Zero Splitting Error)

**Key Trap Discovered:** Applying implicit Darcy drag via operator splitting *after* implicit viscosity PCG solves $(1 + \Delta t\,\alpha_D)(I - \Delta t\,\nu L)\mathbf{u} = \mathbf{u} + \Delta t\,\mathbf{g}$ in steady state, introducing a spurious cross-term $-\Delta t\,\alpha_D \nu L \mathbf{u}$ that distorts Brinkman boundary layers by $O(\Delta t\,\alpha_D)$ (**up to 42.6% error** at $\text{Da}=10^{-3}$).

**Fix:** Embed $+m_i\,\Delta t\,\alpha_{D,i}\,\mathbf{I}_3$ **directly into the diagonal** of the existing strictly-SPD implicit viscosity PCG matrix (both `pbf_solver.nim` and `multiphysics_world.nim` monolithic PCG):
- **Zero operator-splitting error** (exact steady-state Brinkman equation $(\alpha_D - \nu L)\mathbf{u} = \mathbf{g}$ for any $\Delta t$).
- **Strictly improves PCG conditioning** (stronger diagonal dominance; fewer iterations in `float32`).
- Nonlinear Forchheimer ($\beta_F > 0$) and standalone (non-viscous) mushy arrest use the exact Citardauq update.

### 2.4 Two-Way Momentum- & Angular-Momentum-Conserving Porous Fluid–Rigid Drag

For fluid particle $i$ (mass $m_i$) interacting with a dynamic porous rigid body $B$ (inverse mass $m_B^{-1}$, inverse inertia $\mathbf{I}_B^{-1}$, lever arm $\mathbf{r}_i = \mathbf{x}_i - \mathbf{x}_B$) along unit slip direction $\hat{\mathbf{u}} = \mathbf{u}_0 / |\mathbf{u}_0|$:
- **Generalized inverse mass (sequential GS):** $w_{\text{eff}} = m_i^{-1} + m_B^{-1} + (\mathbf{r}_i \times \hat{\mathbf{u}})^T \mathbf{I}_B^{-1} (\mathbf{r}_i \times \hat{\mathbf{u}})$.
- **Count-scaled parallel-safe Jacobi:** $w_{\text{eff},J} = m_i^{-1} + N_B\left(m_B^{-1} + (\mathbf{r}_i \times \hat{\mathbf{u}})^T \mathbf{I}_B^{-1} (\mathbf{r}_i \times \hat{\mathbf{u}})\right)$, where $N_B$ is the number of fluid particles coupled to body $B$.
- Scaling the implicit Citardauq rates by $s_w = m_i w_{\text{eff}}$ and applying equal-and-opposite impulse $\mathbf{J}_i = w_{\text{eff}}^{-1}(\mathbf{u}_1 - \mathbf{u}_0)$ to fluid particle $i$ and $-\mathbf{J}_i$ (torque $-\mathbf{r}_i \times \mathbf{J}_i$) to rigid body $B$ guarantees **machine-precision linear and angular momentum conservation** and **strict energy dissipation** ($\Delta E \le 0$) even when $m_{\text{fluid}} = 5 M_B$ and $\Delta t\,\alpha_D = 100$.

### 2.5 Multi-Physics Adaptive CFL Controller

Extending `computeCflSubsteps` (and `MultiPhysicsCoupler` Design A+) with associative, bitwise-deterministic IEEE-754 reductions:
1. **Buoyancy-augmented advective CFL:** $g_{\text{eff}} = |\mathbf{g}|\left(1 + \beta_{\max}\,\Delta T_{\max}\right)$, $v_{\text{eff}} = \max\left(\max(v_{\text{fluid}}, v_{\text{solid}}) + g_{\text{eff}}\,\Delta t,\; \sqrt{\Delta x\,g_{\text{eff}}}\right)$.
2. **Brackbill–Kothe–Zemach (1992) Capillary Wave CFL:**
   $$\Delta t_{\text{cap}} = C_{\text{cap}}\sqrt{\frac{\rho_{\min}\,h^3}{2\pi\,\sigma_{\max}}}$$
   (default $C_{\text{cap}} = 0.25$, $\sigma_{\max} = \max(\sigma_{\text{free}}, \max_{\alpha < \beta} \sigma_{\alpha\beta})$).
3. **Marangoni Thermocapillary Acceleration CFL:**
   $$\Delta t_{\text{mar}} = C_{\text{cap}}\sqrt{\frac{\rho_{\min}\,h^3}{|\sigma_T|_{\max}\,\Delta T_{\max}}}$$
4. **Zero CFL Penalty from Implicit Thermal & Implicit Darcy:** Because both thermal conduction/surface-BC PCG and Darcy–Brinkman drag are unconditionally stable implicit Backward Euler, neither inflates `nSub`.

---

## 3. Empirical Verification (Nim 2.4.4, `--mm:arc`, `-ffp-contract=off`)

All prototypes (`/tmp/proto_cycle85_darcy_cfl.nim` & `/tmp/proto_cycle85_brinkman_and_cfl.nim`) were compiled and executed in `-d:release` across both `float64` and `float32`:

### 3.1 Exp 1b — Steady-State 1D Darcy–Brinkman Channel ($\nu = 1.0, \Delta t = 0.05$)

| $\text{Da} = K/H^2$ | $\Delta t\,\alpha_D$ | Explicit max $|u|$ (5 steps) | Operator-Split $L_2$ err | Monolithic PCG $L_2$ err | PCG avg iters (f32: Split / Mono) |
|---:|---:|---:|---:|---:|---:|
| `0.100` | `0.5` | `9.69e-02` | `19.944%` | **`0.033%`** | `49.7 / 44.1` |
| `0.010` | `5.0` | `1.02e+01` (blowup) | `33.579%` | **`0.097%`** | `53.6 / 32.0` |
| `0.001` | `50.0` | `2.82e+05` (blowup) | `42.555%` | **`0.447%`** | `50.2 / 31.0` |

### 3.2 Exp 6 — 3D SPH Wendland C2 Darcy–Brinkman Channel ($n_y = 16$, Morris factor `2`)

| $\text{Da}$ | $\Delta t\,\alpha_D$ | Split $L_2$ err (`f64` / `f32`) | Monolithic $L_2$ err (`f64` / `f32`) |
|---:|---:|---:|---:|
| `0.010` | `5.0` | `26.554% / 26.554%` | **`9.999% / 9.999%`** |
| `0.002` | `25.0` | `33.433% / 33.433%` | **`9.079% / 9.079%`** |

*(The ~9% residual at $n_y = 16$ is the standard $0.5\Delta x$ boundary-particle wall offset; monolithic diagonal embedding cuts steady-state error by **2.66×–3.68×** in 3D SPH and **100×–600×** in 1D FD.)*

### 3.3 Exp 2 & 3 — Carman–Kozeny Solidification Arrest & Citardauq Darcy–Forchheimer

- **Brent–Voller–Reid Gallium ($A_{\text{mush}} = 1.6\times 10^6, \epsilon = 10^{-3}, \rho = 6093, \Delta t = 0.01$):**
  - $f_l = 1.00 \to \alpha_D = 0, |v_1| = 1.005\,\text{m/s}$; $f_l = 0.50 \to \alpha_D = 521\,\text{s}^{-1}, |v_1| = 0.1618\,\text{m/s}$; $f_l = 0.00 \to \alpha_D = 2.626\times 10^5\,\text{s}^{-1}, |v_1| = 3.825\times 10^{-4}\,\text{m/s}$.
  - Extreme `f32` stress ($A_{\text{mush}} = 10^8, \epsilon = 10^{-4}, \rho = 1000, f_l = 0$): $\alpha_D = 10^9\,\text{s}^{-1}$, $|v_1| = 1.000\times 10^{-6}\,\text{m/s}$, `finite = true` in both `f64` and `f32`.
- **Citardauq Darcy–Forchheimer Residual ($\beta_F \in [0, 100]$):**
  - Implicit residual `1.11e-16 .. 8.33e-16` (`f64`), `1.19e-07 .. 4.80e-07` (`f32`) with zero cancellation at $\beta_F = 10^{-12}$.
  - Terminal velocity under gravity: `relErr = 1.368e-15` (`f64`) / `8.395e-07` (`f32`).

### 3.4 Exp 4 — Two-Way Porous Fluid–Rigid Coupling ($N=64, \Delta t\,\alpha_D = 100, \beta_F = 5$)

| Regime & Mode | $|\Delta \mathbf{P}|$ (`f64` / `f32`) | $|\Delta \mathbf{L}|$ (`f64` / `f32`) | $\max \Delta E_{\text{step}}$ (`f64`) | Final $E_1 / E_0$ |
|---|---:|---:|---:|---:|
| Light fluid ($m_f = 0.5 M_B$) GS | `4.05e-15 / 2.46e-06` | `2.90e-15 / 4.46e-07` | `+6.66e-16` | `0.0649` |
| Light fluid ($m_f = 0.5 M_B$) Jacobi | `4.41e-15 / 4.81e-07` | `1.77e-15 / 7.05e-07` | `+0.00e+00` | `0.0649` |
| Heavy fluid ($m_f = 5.0 M_B$) GS | `7.12e-14 / 8.58e-06` | `7.44e-15 / 2.19e-06` | `+0.00e+00` | `0.6516` |
| Heavy fluid ($m_f = 5.0 M_B$) Jacobi | `1.47e-14 / 9.00e-06` | `4.80e-15 / 3.88e-06` | `+0.00e+00` | `0.6517` |

### 3.5 Exp 5 & 7 — Multi-Physics Capillary / Marangoni / Buoyancy CFL

- **Capillary Wave Stability ($\rho = 100, \sigma = 0.5, h = 0.01, \Delta t_{\text{frame}} = 1/60\,\text{s}$):**
  - $\omega_c = 393.7\,\text{rad/s}$, Symplectic Euler critical $\Delta t_{\text{crit}} = 5.079\,\text{ms}$, Brackbill $\Delta t_{\text{cap}}(C=0.25) = 1.410\,\text{ms} \implies n_{\text{sub}} = 12$.
  - **Advective-only CFL ($n_{\text{sub}} = 2$):** explodes to `max|eta|/eta0 = 6.225e+18` in 10 frames.
  - **Capillary-aware CFL ($n_{\text{sub}} = 12$):** stable `max|eta|/eta0 = 1.039` identically in `f64` & `f32`.
- **Cross-Precision Parity:** `nSub` is 100% identical between `f64` and `f32` across water droplet (`2`), molten solder (`2`), light-phase interface (`5`), and hot plume (`2`).

---

## 4. Cartograph Audit & Slice 22 Widget Upgrade Plan

Searched `.cartograph/library/` (`rg -l -i "darcy|kozeny|porous|mushy|brinkman|cfl|adaptive|capillary|marangoni|enthalpy" --glob "widget.json"`) and `.cartograph/departments/` (only `woodworking` department exists; no physics department). The 3 matching Nim widgets are our own:

1. `universal-rheology3d-nim` (**v1.2.0 → v1.3.0**): Add `DarcyPorousDef[T]`, `evalCarmanKozenyAlpha`, `solveImplicitDarcyForchheimer`, `evalInterfacialTension` (from Note 085), and `computeMultiPhysicsCflSubsteps`.
2. `universal-pbf-fluid3d-nim` (**v1.6.0 → v1.7.0**): Add `darcy: DarcyPorousDef[T]` to `PbfConfig` & `FluidPhaseDef`, monolithic Darcy–Brinkman diagonal embedding in `solveImplicitViscosity`, standalone Citardauq Darcy–Forchheimer pass, Hu–Adams volume-weighted multi-phase interfacial CSS Marangoni (Note 085), and opt-in capillary/Marangoni/buoyancy terms in `computeCflSubsteps`.
3. `universal-fluid-coupling3d-nim` (**v1.4.0 → v1.5.0**): Add monolithic Darcy–Brinkman diagonal embedding in `MultiPhysicsCoupler` viscous PCG, two-way momentum-conserving porous rigid drag (count-scaled Jacobi), and capillary/Marangoni/buoyancy terms in All-Paradigm Design A+ CFL.

---

## 5. Draft Build Slice 22 Invariant Gates (Part B — Darcy–Brinkman & Multi-Physics CFL)

- **DB-1 (Darcy–Brinkman Monolithic Channel Accuracy):** 3D SPH Darcy–Brinkman channel at $\text{Da} \in \{0.01, 0.002\}$ matches analytical $\cosh(y/\sqrt{K})$ profile with zero operator-splitting drift and strictly lower error than split Darcy.
- **DB-2 (Carman–Kozeny Solidification Arrest & Citardauq Exactness):** Mushy-zone arrest ($A_{\text{mush}} = 1.6\times 10^6, f_l: 1 \to 0$) damps solidified velocity to $< 10^{-3}\,\text{m/s}$ in 1 step with zero CFL penalty and `f32` finiteness up to $A_{\text{mush}} = 10^8$; Citardauq Darcy–Forchheimer terminal velocity matches analytical to $\le 10^{-12}$ (`f64`) / $\le 10^{-5}$ (`f32`).
- **DB-3 (Two-Way Porous Rigid Conservation & Dissipation):** Coupled porous fluid–rigid drag conserves $|\Delta \mathbf{P}|, |\Delta \mathbf{L}| \le 10^{-13}$ (`f64`) / $\le 10^{-5}$ (`f32`) with $\Delta E_{\text{step}} \le 0$ even at $m_f = 5 M_B$ and $\Delta t\,\alpha_D = 100$.
- **CFL-1 (Capillary / Marangoni / Buoyancy Adaptive CFL Stability & Determinism):** Stiff high-$\sigma$ capillary interface stays bounded under capillary-aware CFL (where advective-only CFL diverges), implicit Darcy does not inflate `nSub`, and `nSub` + final hashes are bitwise-identical across `ser == T1 == T4` with `0.00 allocs/step`.

---

## 6. References

1. V. R. Voller, C. Prakash, *"A fixed grid numerical modelling methodology for convection-diffusion mushy region phase-change problems,"* *Int. J. Heat Mass Transfer* **30**(8):1709–1719 (1987).
2. A. D. Brent, V. R. Voller, K. J. Reid, *"Enthalpy-porosity technique for modeling convection-diffusion phase change: Application to the melting of a pure metal,"* *Numer. Heat Transfer* **13**(3):297–318 (1988).
3. H. C. Brinkman, *"A calculation of the viscous force exerted by a flowing fluid on a dense swarm of particles,"* *Appl. Sci. Res.* **A1**:27–34 (1947).
4. D. A. Nield, A. Bejan, *Convection in Porous Media*, 5th ed., Springer (2017).
5. J. U. Brackbill, D. B. Kothe, C. Zemach, *"A continuum method for modeling surface tension,"* *J. Comput. Phys.* **100**(2):335–354 (1992).
6. J. P. Morris, *"Simulating surface tension with smoothed particle hydrodynamics,"* *Int. J. Numer. Methods Fluids* **33**(3):333–353 (2000).
