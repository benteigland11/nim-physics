# 078 — Thermal / Phase-Change SPH Rheology & Dense Cholesky Articulation Preconditioning

**Cycle:** 77 (Slot 1 — Research, Synthesis & Empirical Prototyping)  
**Target:** Build Slice 20 (Layer 6 Multi-Physics Extensions)  
**Compiler / Flags:** Nim 2.4.4, `--mm:arc -d:release --passC:-ffp-contract=off` (`float32` & `float64`)

---

## 1. Problem Statement & Motivation

Note 077 (`077-implicit-fluid-solid-viscosity-and-granular-dynamic-boundaries.md`) established monolithic SPD fluid–dynamic-solid implicit viscosity PCG and dynamic-boundary Macklin (2014) granular friction for Build Slice 20, leaving two research items before Cycle 78 pre-flight:

1. **Thermal & Phase-Change SPH Rheology on `FluidRheologyDef[T]`:** Melting/freezing materials (molten wax, solder, polymers, magma/lava, liquid metals) exhibit thermal diffusion across wide Fourier-number regimes ($\text{Fo} = \alpha \Delta t / \Delta x^2 \in [10^{-3}, 10^2]$), latent-heat absorption/release across a solidus–liquidus mushy zone $[T_{\text{sol}}, T_{\text{liq}}]$, two-way conductive heat exchange with static and dynamic solids, and $10^4\text{--}10^6\times$ viscosity contrast $\mu(T, f_l)$. Explicit thermal conduction blows up for high-$k$ metals/fine grids, while naive single-pass apparent-$c_p$ methods violate energy conservation by $30\text{--}64\%$ when particles cross $T_{\text{sol}}/T_{\text{liq}}$ in a single step.
2. **Dense $n_{\text{dof}} \times n_{\text{dof}}$ Cholesky Articulation Block Preconditioning:** Note 077 used simple diagonal preconditioning for the Featherstone articulation block inside monolithic fluid–solid viscous PCG. On multi-link lightweight chains ($4\text{--}16$ links, $\mu = 10^2\text{--}10^4\,\text{Pa}\cdot\text{s}$), strong inter-link kinematic coupling causes diagonal preconditioning to require $135\text{--}692$ PCG iterations, and mass-matrix-only preconditioning ($\mathbf{M}_{\text{art}}^{-1}$) degrades even further when viscous drag $\mathbf{D}_{\text{art}} \gg \mathbf{M}_{\text{art}}$.

---

## 2. Literature Synthesis

- **Cleary & Monaghan (1999)**, *"Conduction Modelling Using Smoothed Particle Hydrodynamics"*, J. Comput. Phys. 148(1):227–264 (`doi:10.1006/jcph.1998.6118`): Derives the harmonic-mean thermal conductivity SPH conduction operator (Eq. 20), ensuring continuous heat flux across discontinuous material interfaces ($k_i \neq k_j$) and exact pairwise thermal energy conservation.
- **Brookshaw (1985)**, *"A Method of Calculating Radiative Heat Diffusion in Particle Simulations"*, Proc. Astron. Soc. Aust. 6(2):207–210: Establishes the first-derivative SPH Laplacian identity $2 \int (T' - T)\frac{-\mathbf{r}\cdot\nabla W}{r^2}\,d^d\mathbf{x}' = \nabla^2 T$, avoiding noisy second derivatives of $W$.
- **Voller & Prakash (1987)**, *"A Fixed Grid Numerical Modelling Methodology for Convection-Diffusion Mushy Region Phase-Change Problems"*, Int. J. Heat Mass Transfer 30(8):1709–1719 (`doi:10.1016/0017-9310(87)90317-6`): Introduces the conservative enthalpy–porosity / enthalpy-iteration formulation for mushy-zone melting and solidification without front tracking.
- **Keiser, Adams, Gasser, Bazzi, Dutré, & Gross (2005)**, *"A Unified Lagrangian Approach to Solid-Fluid Animation"*, Eurographics/IEEE VGTC Symposium on Point-Based Graphics, pp. 125–148: Couples SPH heat conduction and temperature-dependent viscosity/plasticity for melting and solidifying objects.
- **Solenthaler, Schläfli, & Pajarola (2007)**, *"A Unified Particle Model for Fluid–Solid Interactions"*, Computer Animation and Virtual Worlds 18(1):69–82 (`doi:10.1002/cav.162`): Models phase transitions via per-particle temperature/enthalpy and smooth solid-fraction blending.
- **Weiler, Koschier, Brand, & Bender (2018)**, *"A Physically Consistent Implicit Viscosity Solver for SPH Fluids"*, Computer Graphics Forum 37(2):145–155 (`doi:10.1111/cgf.13349`): Provides the central-force SPD viscous conductance $\mathbf{K}_{ij}$ that cleanly absorbs temperature- and phase-dependent $\mu_{\text{eff}}(T, f_l)$.
- **Featherstone (2008)**, *Rigid Body Dynamics Algorithms*, Springer (Ch. 6, Composite Rigid Body Algorithm): Shows that the joint-space inertia matrix $\mathbf{M}(\mathbf{q})$ is linear in link spatial inertias $\mathbf{I}_l^{\text{sp}}$ — enabling exact $O(N_{\text{pairs}} + L\,n_{\text{dof}})$ assembly of $\mathbf{M}_{\text{art}} + \mathbf{D}_{\text{art}}$ by adding link-local $6\times 6$ viscous spatial conductance tensors $\mathbf{D}_l^{\text{sp}}$.

---

## 3. Mathematical Formulations

### 3.1 Cleary–Monaghan (1999) Harmonic-Mean SPH Thermal Conduction

For fluid–fluid pairs $(i,j)$ and fluid–boundary pairs $(i,b)$ with volumes $V_i = m_i / \rho_i$ and Akinci boundary volume $V_b = \Psi_b / \rho_{0,\text{ref}}$, define the symmetric non-negative pairwise thermal conductance (units $\text{W/K}$):
$$
g_{ij} = \frac{4 k_i k_j}{k_i + k_j}\, V_i V_j\, \frac{r_{ij}^2\,(-W'(r_{ij})/r_{ij})}{r_{ij}^2 + \epsilon^2} \ge 0, \qquad g_{ij} = g_{ji}, \qquad \epsilon^2 = 0.01\,h^2
$$
(Notice the factor $r_{ij}^2$ in the numerator relative to Weiler viscosity's $c_{ij}$, because scalar conduction has no outer product $\mathbf{x}_{ij}\mathbf{x}_{ij}^T$; dimensional check: $[k][V^2][r^2 (-W'/r)/(r^2+\epsilon^2)] = \text{W/(m}\cdot\text{K)} \cdot \text{m}^6 \cdot \text{m}^{-5} = \text{W/K}$.)

Discrete backward-Euler heat diffusion without phase change forms an SPD **M-matrix** graph Laplacian system:
$$
(\mathbf{C} + \Delta t\,\mathbf{L}_g + \Delta t\,\mathbf{G}_{\text{dir}})\,\Delta\mathbf{T} = \Delta t\,\big(-\mathbf{L}_g\mathbf{T}^n + \mathbf{G}_{\text{dir}}(T_{\text{wall}}\mathbf{1} - \mathbf{T}^n)\big), \qquad \mathbf{T}^{n+1} = \mathbf{T}^n + \Delta\mathbf{T}
$$
where $\mathbf{C} = \operatorname{diag}(m_i c_{p,i}) \succ 0$ and $(\mathbf{L}_g \mathbf{T})_i = \sum_j g_{ij}(T_i - T_j)$.
- **Discrete Maximum Principle (DMP):** Because $\mathbf{C} + \Delta t\mathbf{L}_g + \Delta t\mathbf{G}_{\text{dir}}$ is an M-matrix, its inverse is entrywise non-negative, guaranteeing $\min(\mathbf{T}^n, T_{\text{wall}}) \le T_i^{n+1} \le \max(\mathbf{T}^n, T_{\text{wall}})$ unconditionally for all $\Delta t > 0$.
- **Exact Discrete Thermal Energy Conservation:** For adiabatic or two-way coupled dynamic solids (lumped heat capacity $C_r = m_r c_{p,r}$ or per-vertex $C_v$), $\mathbf{1}^T \mathbf{L}_g = \mathbf{0}^T$, so $\sum_i m_i H_i + \sum_s C_s T_s$ is conserved to PCG tolerance.
- **Trap #1 (`float32` Kelvin-Offset Stalling):** Solving in absolute Kelvin $\mathbf{A}\mathbf{T}^{n+1} = \mathbf{C}\mathbf{T}^n$ scales $\|\mathbf{b}\| \propto 300\,\text{K}$, causing relative-residual PCG ($\|\mathbf{r}\|/\|\mathbf{b}\| < 10^{-5}$) to terminate at `0` iterations on small-$`\text{Fo}`$ steps in `float32`. Solving in **increment form** ($\Delta\mathbf{T}$) makes $\|\mathbf{b}\|$ proportional to the actual heat flux and completely offset-invariant.

### 3.2 Latent-Heat Enthalpy Bijection & Conservative Newton–Picard PCG

Define the continuous, monotone piecewise-linear specific enthalpy bijection $H \leftrightarrow (T, f_l, c_{\text{app}})$ over mushy band $[T_{\text{sol}}, T_{\text{liq}}]$ with $c_m = \frac{1}{2}(c_s + c_l)$, $H_s = c_s T_{\text{sol}}$, and $H_l = H_s + c_m(T_{\text{liq}} - T_{\text{sol}}) + L_f$:
$$
(T, f_l, c_{\text{app}}) = \begin{cases}
(H/c_s,\; 0,\; c_s), & H \le H_s, \\
\big(T_{\text{sol}} + f_l(T_{\text{liq}} - T_{\text{sol}}),\; \frac{H - H_s}{H_l - H_s},\; \frac{H_l - H_s}{\max(T_{\text{liq}} - T_{\text{sol}}, \Delta T_{\min})}\big), & H_s < H < H_l, \\
(T_{\text{liq}} + (H - H_l)/c_l,\; 1,\; c_l), & H \ge H_l.
\end{cases}
$$

To solve the nonlinear backward-Euler enthalpy balance $r_{H,i} = m_i(H_i - H_i^n) - \Delta t\,q_i(T(\mathbf{H})) = 0$ conservatively, linearize $H_i \approx H_i^{(k)} + c_{\text{app},i}^{(k)}\Delta T_i$ at outer Newton–Picard iteration $k$:
$$
\big(\mathbf{C}_{\text{app}}^{(k)} + \Delta t\,\mathbf{L}_g + \Delta t\,\mathbf{G}_{\text{dir}}\big)\,\Delta\mathbf{T}^{(k)} = -\mathbf{r}_H^{(k)}, \qquad H_i^{(k+1)} = H_i^{(k)} + c_{\text{app},i}^{(k)}\,\Delta T_i^{(k)}, \qquad T_i^{(k+1)} = T(H_i^{(k+1)}).
$$
- **Exact Conservation Without Explicit Post-Update (Trap #2):** Summing the linear system over all $i$ and using $\mathbf{1}^T \mathbf{L}_g = \mathbf{0}^T$ yields $\sum_i m_i(H_i^{(k+1)} - H_i^n) = \Delta t\sum_i g_{\text{wall},i}(T_{\text{wall}} - (T_i^{(k)} + \Delta T_i^{(k)}))$ directly. **Do NOT** follow Newton–Picard with an explicit flux overwrite $H_i \leftarrow H_i^n + \frac{\Delta t}{m_i}q_i(T^{(k+1)})$: at $\text{Fo} = 4.44$ in `float32`, an explicit post-update amplifies the $10^{-4}$ Newton residual by $\text{Fo} > 0.5$ into `NaN`. Without the explicit post-update, Newton–Picard is unconditionally stable and conservative to PCG tolerance for all $\text{Fo}$.

### 3.3 Temperature- & Phase-Dependent Viscosity $\mu(T, f_l)$

On top of `FluidRheologyDef[T]`, support three opt-in thermal viscosity laws feeding into Note 077's monolithic implicit viscous PCG:
1. **Arrhenius:** $\mu(T) = \operatorname{clamp}\big(\mu_{\text{ref}} \exp(\frac{E_a}{R}(\frac{1}{T} - \frac{1}{T_{\text{ref}}})),\; \mu_{\min},\; \mu_{\max}\big)$ (exponents clamped to $[-40, 40]$).
2. **Vogel–Fulcher–Tammann (VFT):** $\mu(T) = \operatorname{clamp}\big(\mu_0 \exp(\frac{B}{\max(T - T_{\text{VF}}, \Delta T_{\text{guard}})}),\; \mu_{\min},\; \mu_{\max}\big)$ (glassy polymers, molten glass, lava).
3. **Mushy-Zone Log-Power Blend + Solid Yield Stress:** With solid fraction $f_s = 1 - f_l \in [0,1]$,
   $$
   \mu_{\text{base}}(T, f_l) = \mu_{\text{liq}}(T)\cdot\left(\frac{\mu_{\text{solid}}}{\mu_{\text{liq}}(T)}\right)^{f_s^p}, \qquad \tau_y(f_l) = \tau_{y,\text{liq}} + \tau_{y,\text{solid}}\,f_s^q
   $$
   feeding directly into Papanastasiou Bingham/Herschel–Bulkley `evalEffectiveViscosity`.

### 3.4 Exact $O(N_{\text{pairs}} + L\,n_{\text{dof}})$ Assembly & Dense Cholesky for Articulation Block Preconditioning

In Note 077's monolithic fluid–articulation viscous system, the articulation diagonal block is $\mathbf{A}_{\text{art}} = \mathbf{M}_{\text{art}} + \mathbf{D}_{\text{art}} \in \mathbb{R}^{n_{\text{dof}}\times n_{\text{dof}}}$. Because every boundary particle $b$ on link $l$ has link-local velocity $\mathbf{v}_{b,\text{loc}} = \mathbf{v}_{l,\text{lin}} + \boldsymbol{\omega}_l \times \mathbf{r}_{b,\text{loc}}$, its rank-1 viscous energy is:
$$
\frac{1}{2} c_{ib} (\mathbf{x}_{ib,\text{loc}} \cdot \mathbf{v}_{b,\text{loc}})^2 = \frac{1}{2}\,\hat{\mathbf{v}}_l^T\,(c_{ib}\,\mathbf{h}_{ib}\mathbf{h}_{ib}^T)\,\hat{\mathbf{v}}_l, \qquad \mathbf{h}_{ib} = \begin{bmatrix} \mathbf{r}_{b,\text{loc}} \times \mathbf{x}_{ib,\text{loc}} \\ \mathbf{x}_{ib,\text{loc}} \end{bmatrix} \in \mathbb{R}^6.
$$
Accumulating $\mathbf{D}_l^{\text{sp}} = \sum_{i, b\in l} c_{ib}\,\mathbf{h}_{ib}\mathbf{h}_{ib}^T \in \mathbb{R}^{6\times 6}$ per link takes $O(N_{\text{pairs}})$ (21 multiply-adds per pair). Then $\mathbf{A}_{\text{art}}$ is **identically** the joint-space inertia matrix of the articulation with effective link spatial inertia $\mathbf{I}_l^{\text{eff}} = \mathbf{I}_l^{\text{sp}} + \mathbf{D}_l^{\text{sp}}$, assembled in $O(L\,n_{\text{dof}})$ independent of $N_{\text{pairs}}$ and factored via dense Cholesky $\mathbf{L}\mathbf{L}^T = \mathbf{A}_{\text{art}}$ ($\frac{1}{3}n_{\text{dof}}^3$ once per step; $n_{\text{dof}}^2$ per PCG iteration).

---

## 4. Empirical Nim Prototype Results (`float64` & `float32`)

### 4.1 Experiment 1 — 1D Sinusoidal Heat Diffusion ($N=64, \Delta x=1\,\text{mm}, t_{\text{end}}=1\,\text{s}, \Delta t=0.1\,\text{s}$)

| Regime | $\text{Fo}$ | Precision | Explicit $L_2$ | $\Delta T$-PCG $L_2$ | Avg PCG Iters | $|\Delta E|/E$ | DMP Viol. |
|---|---:|:---:|:---:|:---:|---:|---:|---:|
| Molten Wax | 0.011 | f64 / f32 | `8.45e-6` / `8.77e-6` | `8.56e-6` / `8.88e-6` | 1.0 / 1.0 | `3.46e-16` / `4.77e-9` | `0.0` / `0.0` |
| Water | 0.014 | f64 / f32 | `1.08e-5` / `1.12e-5` | `1.10e-5` / `1.14e-5` | 1.0 / 1.0 | `3.71e-16` / `9.54e-9` | `0.0` / `0.0` |
| Liquid Metal | 1.515 | f64 / f32 | `9.51e-5` / `1.42e-2` | `2.20e-3` / `2.20e-3` | 1.3 / 3.0 | `1.96e-16` / `5.56e-9` | `0.0` / `0.0` |
| High-$k$ Copper | 11.596 | f64 / f32 | `4.58e-1` / **BLOWUP** | `6.83e-2` / `6.84e-2` | 3.0 / 5.5 | `5.62e-16` / `2.38e-9` | `0.0` / `0.0` |

### 4.2 Experiment 2 — 1D Analytical Stefan Solidification ($\text{Ste}=0.5, t_{\text{end}}=200\,\text{s}, s_{\text{exact}}=6.93\,\text{mm}$)

| Grid ($\Delta x$, $\text{Fo}$) | Method | Precision | Front $s$ (mm) | Front Err | Energy Bal. Err | Avg Newt / PCG |
|---|---|:---:|---:|---:|---:|---:|
| $N=80$ ($0.50\,\text{mm}$, $\text{Fo}=1.11$) | Explicit Euler | f64 / f32 | ok | — | — | — |
| $N=80$ ($0.50\,\text{mm}$, $\text{Fo}=1.11$) | Apparent-$c_p$ (1-pass) | f64 / f32 | 7.02 / 7.02 | 1.31% | **`3.58e-1` (35.8%)** | 1.0 / — |
| $N=80$ ($0.50\,\text{mm}$, $\text{Fo}=1.11$) | **Newton–Picard PCG** | f64 / f32 | 6.58 / 6.58 | 4.99% | **`4.43e-13` / `1.83e-6`** | 2.07 / 12.5 (7.9) |
| $N=160$ ($0.25\,\text{mm}$, $\text{Fo}=4.44$) | Explicit Euler | f64 / f32 | **BLOWUP** | — | — | — |
| $N=160$ ($0.25\,\text{mm}$, $\text{Fo}=4.44$) | Apparent-$c_p$ (1-pass) | f64 / f32 | 7.07 / 7.07 | 2.01% | **`3.49e-1` (34.9%)** | 1.0 / — |
| $N=160$ ($0.25\,\text{mm}$, $\text{Fo}=4.44$) | **Newton–Picard PCG** | f64 / f32 | **6.76 / 6.76** | **2.40%** | **`1.92e-12` / `1.35e-7`** | 2.13 / 23.8 (16.2) |

Halving $\Delta x$ ($0.50 \to 0.25\,\text{mm}$) halves the front error ($4.99\% \to 2.40\%$, clean $O(\Delta x)$ convergence) while maintaining exact energy balance and unconditional stability well above the explicit CFL limit.

### 4.3 Experiment 3 & 4 — Constitutive $\mu(T, f_l)$ & 3D Solidifying Droplet on Cold Moving Rigid Plate

Constitutive audit (`f64` and `f32` agree to $\le 10^{-4}$ relative):
- $T=360\,\text{K}$ ($f_l=1.0$): Arrhenius `0.0410`, VFT `54.6711`, Mushy `0.0943 Pa·s` ($\tau_y = 0$).
- $T=330\,\text{K}$ ($f_l=0.5$): Arrhenius `0.0771`, VFT `3269.02`, Mushy `2.2608 Pa·s` ($\tau_y = 125\,\text{Pa}$).
- $T=325\,\text{K}$ ($f_l=0.0$): Arrhenius `0.0866`, VFT `8886.11`, Mushy `10000.0 Pa·s` ($\tau_y = 500\,\text{Pa}$).

3D coupled solidification ($N_f=48$ molten wax particles at $355\,\text{K}$, $N_b=36$ boundary particles on $m_R=0.01\,\text{kg}$ plate at $250\,\text{K}, v_x=1.0\,\text{m/s}$, 80 coupled steps = $40\,\text{s}$):
- **Viscosity contrast:** `[0.100, 10000.0] Pa·s` (**`1.0e+05×` contrast**), unconditionally stable.
- **Thermal state:** `avgT_fluid = 325.10 K`, `T_plate = 279.37 K`, `avg_f_l = 0.6232` (identical in `f64` and `f32`).
- **Exact two-way thermal energy conservation:** `max |dE_th|/E = 1.50e-13` (`f64`), `1.57e-7` (`f32`).
- **Exact linear momentum conservation:** `max |dP| = 1.40e-13` (`f64`), `2.69e-7` (`f32`).
- **Viscous locking:** fluid accelerates from `0.000` to `0.70785 m/s` toward equilibrium `v_eq = 0.79295 m/s` (`Vx_plate = 0.81517 m/s` in `f64`, `0.81519 m/s` in `f32`); avg PCG iters: `6.4` thermal / `23.4` viscous (`f64`), `3.1` thermal / `18.1` viscous (`f32`).

### 4.4 Experiment 5 — Dense $n_{\text{dof}}\times n_{\text{dof}}$ Cholesky Articulation Block Preconditioning

Floating-base alternating-axis chains ($m_{\text{base}}=0.03\,\text{kg}, m_{\text{link}}=0.02\,\text{kg}$, 3 boundary particles/link, $\Delta t = 1/240\,\text{s}$):

| Chain ($n_{\text{dof}}$) | $\mu$ (Pa·s) | Prec | `asm+chol` (µs) | `symErr` / `asmErr` | Diag Iters (ms) | Mass-Only Iters (ms) | **Full-Cholesky Iters (ms)** | Speedup vs Diag / Mass | `|dP|` / `|dL|` |
|---|---:|:---:|---:|:---:|---:|---:|---:|:---:|:---:|
| 4-link (9) | $10^2$ | f64 | 11.9 | `4.2e-17` / `2.8e-17` | 28 (0.076) | 20 (0.058) | **19 (0.055)** | 1.47× / 1.05× | `2.0e-12` / `4.2e-14` |
| 4-link (9) | $10^4$ | f64 | 6.4 | `8.9e-16` / `3.6e-15` | 81 (0.213) | 134 (0.388) | **64 (0.180)** | 1.27× / 2.09× | `5.5e-13` / `2.1e-14` |
| 8-link (13) | $10^2$ | f64 | 15.0 | `1.1e-16` / `4.4e-16` | 49 (0.292) | 27 (0.169) | **23 (0.146)** | 2.13× / 1.17× | `8.3e-12` / `1.3e-12` |
| 8-link (13) | $10^4$ | f64 | 15.6 | `7.1e-15` / `2.8e-14` | 161 (0.939) | 291 (1.763) | **103 (0.632)** | 1.56× / 2.83× | `2.2e-13` / `3.3e-13` |
| 16-link (21) | $10^2$ | f64 | 37.5 | `8.9e-16` / `8.9e-16` | 135 (1.694) | 48 (0.630) | **30 (0.400)** | **4.50×** / 1.60× | `9.4e-11` / `1.1e-10` |
| 16-link (21) | $10^4$ | f64 | 37.6 | `1.7e-13` / `1.1e-13` | 510 (6.406) | 715 (9.264) | **173 (2.273)** | **2.95× / 4.13×** | `7.9e-11` / `2.2e-11` |
| 4-link (9) | $10^2$ | f32 | 8.1 | `3.0e-8` / `1.2e-7` | 24 (0.069) | 14 (0.044) | **11 (0.038)** | 2.18× / 1.27× | `4.7e-7` / `1.2e-7` |
| 4-link (9) | $10^4$ | f32 | 6.5 | `9.5e-7` / `7.6e-6` | 84 (0.233) | 183 (0.535) | **50 (0.148)** | 1.68× / 3.66× | `1.9e-6` / `2.2e-7` |
| 8-link (13) | $10^2$ | f32 | 15.3 | `1.2e-7` / `1.2e-7` | 57 (0.357) | 20 (0.134) | **13 (0.091)** | **4.38×** / 1.54× | `1.4e-6` / `5.5e-7` |
| 8-link (13) | $10^4$ | f32 | 14.9 | `7.6e-6` / `1.5e-5` | 201 (1.233) | 349 (2.219) | **71 (0.458)** | **2.83× / 4.92×** | `3.0e-5` / `2.7e-5` |
| 16-link (21) | $10^2$ | f32 | 38.6 | `9.5e-7` / `4.8e-7` | 119 (1.599) | 33 (0.473) | **16 (0.237)** | **7.44×** / 2.06× | `2.3e-5` / `9.5e-6` |
| 16-link (21) | $10^4$ | f32 | 49.7 | `6.1e-5` / `6.1e-5` | 692 (9.385) | 780 (10.87) | **113 (1.579)** | **6.12× / 6.90×** | `3.7e-4` / `2.3e-4` |

**Key takeaway:** Mass-only preconditioning ($\mathbf{M}_{\text{art}}^{-1}$) actually **hurts** at $\mu = 10^4$ (715–780 iters vs 510–692 for Diagonal) because $\mathbf{D}_{\text{art}} \gg \mathbf{M}_{\text{art}}$ dominates the articulation spectrum. Full dense Cholesky of $(\mathbf{M}_{\text{art}} + \mathbf{D}_{\text{art}})$ via effective link spatial inertia $\mathbf{I}_l^{\text{eff}} = \mathbf{I}_l^{\text{sp}} + \mathbf{D}_l^{\text{sp}}$ wins in **100% of regimes**, cutting 16-link PCG iterations by **2.95×–7.44×** (and wall-clock time by **2.82×–6.75×**), with assembly+Cholesky overhead under **50 µs**!

---

## 5. Proposed Slice 20 API, Memory Layout & Determinism

- **`src/nim_physics/fluid/rheology.nim`** (and Cartograph `universal-rheology3d-nim` `v1.0.0 -> v1.1.0`):
  - Add `ThermalPhaseDef[T]`, `ThermalViscKind` (`tvkNone, tvkArrhenius, tvkVFT, tvkMushyBlend`), `ThermalViscDef[T]`.
  - Add pure `func` helpers: `enthalpyFromTemp`, `evalEnthalpyState`, `evalThermalViscosity`, and `clearyConductance(kI, kJ, volI, volJ, r2, negDwOverR, eps2)`.
  - Zero overhead when `tvkNone` / `conductivity <= 0` (opt-in defaults).
- **`src/nim_physics/fluid/pbf_solver.nim`** (and `universal-pbf-fluid3d-nim` `v1.4.0 -> v1.5.0`):
  - Add lazily-allocated per-particle SoA thermal arrays `enthalpy*, temp*, liquidFrac*: seq[T]` and PCG scratch (`thCapp, thRhs, thDeltaT, thR, thZ, thP, thAp, thInvDiag`), reserved only when thermal rheology is enabled (0 allocations in hot loop).
  - Determinism: scalar thermal PCG dot products use the same deterministic per-chunk `pcgChunkSums` binary reduction as Weiler viscosity PCG (`T=1 == T=4 == T=8`, bitwise invariant under `-ffp-contract=off`).
  - Pass thermal `temp` and `liquidFrac` into `evalThermalViscosity` right before computing `rheoMuEff` for Weiler / monolithic viscous PCG.
- **`src/nim_physics/fluid/multiphysics_world.nim`** (and `universal-fluid-coupling3d-nim` `v1.2.0 -> v1.3.0`):
  - Add opt-in lumped thermal state per rigid body (`rigidTemp, rigidHeatCap, rigidConductivity`) and static wall Dirichlet temperature (`staticWallTemp, staticWallConductivity`), coupled into the same Newton–Picard thermal PCG.
  - Use the exact link-local $6\times 6$ spatial conductance accumulation $\mathbf{D}_l^{\text{sp}}$ + $O(L\,n_{\text{dof}})$ assembly + dense Cholesky (`choleskyFactor`/`choleskySolve`, pre-allocated scratch buffers) for every articulation in Note 077's monolithic fluid–solid viscous PCG.

---

## 6. Proposed Slice 20 Invariant Test Gates

### Thermal & Phase-Change Gates (`TH-1..TH-6`)
- **`TH-1` (1D Analytical Diffusion & High-$\text{Fo}$ Stability):** Sinusoidal decay matches analytical $e^{-\alpha(2\pi/L)^2 t}$ with DMP violation `0.0` and $|\Delta E|/E < 10^{-14}$ (`f64`) / $< 10^{-7}$ (`f32`) at $\text{Fo} > 10$.
- **`TH-2` (Offset-Invariant `float32` Increment PCG):** Solving at $T_0 = 300\,\text{K}$ and $T_0 = 3000\,\text{K}$ produces identical $\Delta T$ convergence without stalling.
- **`TH-3` (1D Stefan Solidification Front & Latent-Heat Conservation):** Front position within `< 5%` at $N=80$ and `< 3%` at $N=160$, with $|\Delta E - Q_{\text{wall}}|/|Q_{\text{wall}}| < 10^{-10}$ (`f64`) / $< 10^{-5}$ (`f32`) at $\text{Fo} > 4$.
- **`TH-4` (Two-Way Fluid–Rigid Thermal Conservation):** Hot fluid + cold rigid body conserves $\sum m_i H_i + C_r T_r$ to $< 10^{-12}$ (`f64`) / $< 10^{-6}$ (`f32`) and equilibrates monotonically.
- **`TH-5` (Coupled Phase-Change Monolithic Viscosity $10^5\times$ Contrast):** Solidifying droplet on moving lightweight rigid plate stays unconditionally stable across $\mu \in [0.1, 10^4]\,\text{Pa}\cdot\text{s}$ with $|\Delta P| < 10^{-11}$ (`f64`) / $< 10^{-5}$ (`f32`).
- **`TH-6` (Determinism & Zero-Alloc):** Bitwise-identical `fluidStateHash` for `T=1 == T=4 == T=8` and 0 heap allocations in thermal+viscous hot loop (`-d:nimAllocStats`).

### Articulation Cholesky Preconditioning Gates (`ART-PRE-1..ART-PRE-4`)
- **`ART-PRE-1` (Exact Effective-Spatial-Inertia Assembly):** `|A_fast - A_matvec| < 1e-12` (`f64`) / `< 1e-4` (`f32`) and `|A - A^T| < 1e-12` (`f64`).
- **`ART-PRE-2` (Iteration & Wall-Clock Speedup):** Full-Cholesky cuts PCG iterations by $\ge 2.5\times$ on 16-link chains at $\mu \in \{10^2, 10^4\}$ vs Diagonal and Mass-Only.
- **`ART-PRE-3` (Momentum & Angular Momentum Conservation):** $|\Delta P|, |\Delta L| < 10^{-9}$ (`f64`) / $< 10^{-3}$ (`f32`) on floating 16-link chain at $\mu = 10^4$.
- **`ART-PRE-4` (Zero-Alloc Scratch Reuse):** Pre-allocated `linkDsp`, `aFull`, and `lFull` buffers perform 0 heap allocations per step.

---

## 7. Cartograph Widget Audit & Reuse / Upgrade Plan

- **Departments checked:** `.cartograph/departments/` contains only `woodworking` (no physics/fluid department).
- **Library search:** Searched all 36 Nim/modeling `widget.json` manifests under `.cartograph/library/` for `thermal|heat|diffus|phase|cholesky|pcg|enthalpy|arrhenius|stefan`. No standalone thermal/phase-change or dense-Cholesky Nim widget exists yet.
- **Inspected existing widgets (`src/`, `tests/`, `examples/`):**
  1. `universal-rheology3d-nim` (`v1.0.0`, `src/rheology3d_lib.nim`, `tests/test_rheology3d.nim`, `examples/example_usage.nim`): Pure-Nim generic `FluidRheologyDef[T]`, `papFactor`, `evalEffectiveViscosity`, `SymMat3[T]`. **Plan for Slice 20:** Upgrade `v1.0.0 -> v1.1.0` to add `ThermalPhaseDef[T]`, `ThermalViscDef[T]`, `enthalpyFromTemp`, `evalEnthalpyState`, `evalThermalViscosity`, and `clearyConductance`.
  2. `universal-pbf-fluid3d-nim` (`v1.4.0`, `src/pbf_fluid3d_lib.nim`): Generic XPBD-PBF + Weiler Block-Jacobi PCG + Macklin granular friction. **Plan for Slice 20:** Upgrade `v1.4.0 -> v1.5.0` to expose `rheoMuEff`/`rheoVol` cleanly and add opt-in implicit Newton–Picard enthalpy thermal PCG.
  3. `universal-fluid-coupling3d-nim` (`v1.2.0`, `src/fluid_coupling3d_lib.nim`): Generic Akinci deformable surface sampler, warm-start cache, multiphase XSPH/cohesion. **Plan for Slice 20:** Upgrade `v1.2.0 -> v1.3.0` to add monolithic SPD coupled fluid–solid viscous PCG (with $6\times 6$ rigid Cholesky and $n_{\text{dof}}\times n_{\text{dof}}$ articulation Cholesky via link-local $\mathbf{D}_l^{\text{sp}}$), two-way fluid–solid thermal coupling, and dynamic-boundary Macklin granular friction.
  4. `universal-featherstone-aba-nim`: Reused read-only for `Articulation[T]` spatial transforms and link inertias; no production deployment/release/merge modified.
