# 109 — Participating-Media Fluid Radiation: Beer–Lambert BVH Exchange, Symmetrized Hottel–Gebhart Networks & P1 Diffusion inside Monolithic SPD Thermal PCG

- **Cycle:** 108 (Slot 0 — Research, synthesis, and vault building; opening Build Slice 28 block, Cycles 108–111)
- **Date:** 2026-12-20
- **Prototype:** `vault/prototypes/cycle108_participating_media_radiation_proto.nim`
- **Builds on:** `vault/101-graybody-radiative-enclosure-exchange.md`, `vault/105-dynamic-bvh-view-factors.md`, `vault/108-slice27-build-results.md`

---

## 1. Motivation & Problem Statement

Build Slice 27 (`vault/108-slice27-build-results.md`) shipped dynamic BVH-accelerated 4D QMC radiative view factors (`src/nim_physics/fluid/view_factors.nim`, Cartograph `universal-view-factor3d-nim` v1.0.0) and active thermoelastic SNH coupling. However, radiation currently assumes a **transparent vacuum** ($\kappa_a = 0$) between surfaces: fluid particles in `PbfFluidSystem[T]` neither attenuate wall-to-wall rays nor emit/absorb volumetric thermal radiation, and optically thick fluids (molten metals, glass, slag, dense combustion/steam plumes) have no radiative diffusion channel inside the monolithic SPD thermal PCG (`applyCoupledThermalImplicitPcg`).

This note establishes the exact mathematical formulation, numerical traps, empirical Nim 2.4.4 verification, Cartograph reuse/upgrade plan, and Slice 28 API + invariant gates (`PMR-1..PMR-6`) for coupling **participating-media fluid radiation** into our existing dynamic BVH enclosure and monolithic SPD thermal PCG without sacrificing First-Law conservation, Second-Law entropy production, `(0, 0)` steady-state allocations, or bitwise determinism.

---

## 2. Authoritative Mathematical Formulation

### 2.1 Beer–Lambert Optical Path Integration & Exact Segment Telescoping

Consider $N$ diffuse gray surface patches $\{1, \dots, N\}$ (areas $A_i$, emissivities $\varepsilon_i \in [0, 1]$, reflectivities $\rho_i = 1 - \varepsilon_i$) enclosing a participating gray absorbing–emitting fluid partitioned into $M$ fluid zones (or spatial voxel/particle groups) with local absorption coefficient $\kappa_a(\mathbf{x}) \ge 0$ and extinction coefficient $\beta(\mathbf{x}) = \kappa_a(\mathbf{x}) + \sigma_s(\mathbf{x})(1 - g)$.

Along a 4D-QMC cosine-weighted hemisphere ray $r$ emitted from patch $i$ and intersecting patch $j$ at distance $t_{\text{hit}}$ (via our fixed-stack `raycastNoAlloc`), the cumulative optical depth is
$$\tau(s) = \int_0^s \kappa_a(\mathbf{x}(s'))\, ds', \qquad \tau_{\text{ray}} = \exp(-\tau_L), \qquad \alpha_{\text{ray}} = 1 - \exp(-\tau_L).$$

When the ray traverses ordered homogeneous segments $k = 1, \dots, K$ (e.g., via a 3D **Amanatides–Woo (1987) DDA** voxel march over a fluid-occupancy / $\kappa_a$ grid) with segment optical depths $\Delta\tau_k = \kappa_{m_k} \Delta s_k$ and prefix sums $\tau_{\text{cum}, k-1} = \sum_{r<k} \Delta\tau_r$:
$$\Delta\alpha_k = \exp(-\tau_{\text{cum}, k-1}) \cdot \bigl(1 - \exp(-\Delta\tau_k)\bigr).$$
This yields the **exact ray-level telescoping identity**
$$\sum_{k=1}^K \Delta\alpha_k + \exp(-\tau_L) \equiv 1, \qquad \Delta\alpha_k \ge 0, \quad \exp(-\tau_L) \ge 0,$$
attributing absorbed radiant energy to each participating fluid zone $m_k$ without subtraction cancellation.

Accumulating over $N_r$ QMC rays from patch $i$ (ray weight $w_r = A_i / N_r$):
$$\hat{S}^\tau_{ij} = \frac{A_i}{N_r} \sum_{r \to j} e^{-\tau_{L,r}}, \qquad \hat{S}_{i, g_m} = \frac{A_i}{N_r} \sum_r \sum_{k : m_k = m} \Delta\alpha_{r,k}, \qquad \hat{S}_{i, a} = \frac{A_i}{N_r} \sum_{r \to \text{amb}} e^{-\tau_{L,r}}.$$

### 2.2 Reciprocity & Closure Projection (Unified Vacuum + Participating Media)

By Helmholtz reciprocity of optical path $\int_i^j \kappa_a\,ds = \int_j^i \kappa_a\,ds$, the direct transmitted exchange area $\overline{s_i s_j} = A_i F_{ij} \bar{\tau}_{ij}$ is strictly symmetric ($\overline{s_i s_j} = \overline{s_j s_i} \ge 0$) and satisfies exact row closure:
$$\sum_{j=1}^N \overline{s_i s_j} + \sum_{m=1}^M \overline{s_i g_m} + \overline{s_i a} = A_i \qquad \forall i \in \{1, \dots, N\}.$$

Our projection `projectParticipatingClosure`:
1. Symmetrizes $S^{(0)}_{ij} = \frac{1}{2}(\hat{S}^\tau_{ij} + \hat{S}^\tau_{ji})$.
2. **Vacuum fallback ($\kappa_a = 0$ & closed enclosure):** When $\sum_{i,m} \hat{S}_{i,g_m} + \sum_i \hat{S}_{i,a} \le 10^{-30}$ and `closedEnclosure == true`, runs full symmetric Sinkhorn–Knopp to exact row sums $A_i$ (recovering Slice 26/27 vacuum behavior identically).
3. **Participating / open branch:** Applies symmetric sub-stochastic row scaling whenever any $\sum_j S_{ij} > A_i$, then scales each row's $(\hat{S}_{i,g_1}, \dots, \hat{S}_{i,g_M}, \hat{S}_{i,a})$ proportionally to fill $d_i = A_i - \sum_j \overline{s_i s_j} \ge 0$. This guarantees exact symmetry and exact closure to machine precision (`~2.2e-16` in `f64`).

### 2.3 Singularity-Free Symmetrized Hottel–Gebhart Total Exchange Areas ($\overline{SS}, \overline{SG}, \overline{GG}, \overline{SA}, \overline{GA}$)

Following Hottel's Zone Method (Hottel & Sarofim 1967; Modest *Radiative Heat Transfer*, Ch. 17; Howell–Mengüç–Siegel *Thermal Radiation Heat Transfer*, Ch. 11) and extending our Slice 26 singularity-free Cholesky formulation (`vault/101-graybody-radiative-enclosure-exchange.md`), let $A = \operatorname{diag}(A_i)$, $\varepsilon = \operatorname{diag}(\varepsilon_i)$, $R = \operatorname{diag}(\sqrt{1 - \varepsilon_i})$, $S^\tau = [\overline{s_i s_j}]$, $S_{sg} = [\overline{s_i g_m}]$, and $s_a = [\overline{s_i a}]$.

Define the incident irradiation vector $q_{\text{inc}, i} = A_i G_i$ and the scaled variable $x_i = (\sqrt{\rho_i} / A_i) q_{\text{inc}, i}$. Even when $\varepsilon_i = 1$ ($\rho_i = 0$), **no division by $\rho_i$ ever occurs**:
$$\underbrace{\bigl(A - R S^\tau R\bigr)}_{\mathbf{M} \succ 0 \text{ (strictly SPD)}} x = R \bigl(S^\tau \varepsilon E_b + S_{sg} E_g + s_a E_{ba}\bigr), \qquad q_{\text{inc}} = S^\tau \varepsilon E_b + S_{sg} E_g + s_a E_{ba} + S^\tau R x.$$

Proof of strict positive-definiteness of $\mathbf{M}$ for all $\mathbf{v} \ne \mathbf{0}$:
$$\mathbf{v}^T \mathbf{M} \mathbf{v} = \sum_i \left(\varepsilon_i \sum_j \overline{s_i s_j} + \sum_m \overline{s_i g_m} + \overline{s_i a}\right) v_i^2 + \frac{1}{2} \sum_{i,j} \overline{s_i s_j} \bigl(\sqrt{\rho_i} v_i - \sqrt{\rho_j} v_j\bigr)^2 > 0.$$
Notice that participating-media absorption ($\overline{s_i g_m} > 0$) **strictly improves the conditioning** of $\mathbf{M}$ compared to a vacuum enclosure.

From a single `float64`-promoted Cholesky factorization $\mathbf{M} = \mathbf{L}\mathbf{L}^T$, we obtain all exact symmetric total exchange areas:
$$\begin{aligned}
\overline{S_i S_j} &= \varepsilon_i \bigl(S^\tau + S^\tau R \mathbf{M}^{-1} R S^\tau\bigr)_{ij} \varepsilon_j = \overline{S_j S_i} \ge 0, \\
\overline{S_i G_m} &= \varepsilon_i \bigl(S_{sg} + S^\tau R \mathbf{M}^{-1} R S_{sg}\bigr)_{im} = \overline{G_m S_i} \ge 0, \\
\overline{G_m G_n}^{\text{refl}} &= \bigl(S_{sg}^T R \mathbf{M}^{-1} R S_{sg}\bigr)_{mn} = \overline{G_n G_m}^{\text{refl}} \ge 0, \\
\overline{S_i A} &= \varepsilon_i \bigl(s_a + S^\tau R \mathbf{M}^{-1} R s_a\bigr)_i \ge 0, \qquad
\overline{G_m A}^{\text{refl}} = \bigl(S_{sg}^T R \mathbf{M}^{-1} R s_a\bigr)_m \ge 0.
\end{aligned}$$

**Exact Conservation & Second-Law Guarantee:** Because $S^\tau \mathbf{1} + S_{sg} \mathbf{1} + s_a = A \mathbf{1}$, isothermal equilibrium ($E_{bi} = E_{gm} = E_{ba} = E_0$) gives $x = R \mathbf{1} \implies q_{\text{inc}} = A \mathbf{1} \implies Q_i \equiv 0$ and $Q_{g,m} \equiv 0$ identically, with row-sum identity $\sum_j \overline{S_i S_j} + \sum_m \overline{S_i G_m} + \overline{S_i A} = \varepsilon_i A_i$. Since every pairwise exchange area $W_{uv} \ge 0$ is symmetric, the net heat flow $Q_{uv} = \sigma W_{uv} (T_u^4 - T_v^4)$ satisfies exact First-Law conservation ($\sum Q = 0$) and exact Second-Law entropy production ($\dot{S}_{\text{gen}} = \sum_{(u,v)} \sigma W_{uv} (T_u^4 - T_v^4)(T_v^{-1} - T_u^{-1}) \ge 0$).

### 2.4 Optically-Thick P1 / Rosseland Fluid–Fluid Radiative Diffusion in Monolithic SPD PCG

In the optically-thick limit ($\tau_L = \beta L \gg 1$), the Rosseland / P1 diffusion flux is
$$\mathbf{q}_{\text{rad}} = -k_{\text{rad}}(T)\nabla T = -\frac{4 \sigma}{3 \beta_R} \nabla(T^4), \qquad k_{\text{rad}}(T) = \frac{16 \sigma T^3}{3 \beta_R}.$$

In our Cleary–Monaghan (1999) PBF/SPH neighbor graph, radiative diffusion between fluid particles $(i, j)$ takes the **exact conservative $T^4$ symmetric edge form**:
$$Q^{\text{rad,diff}}_{ij} = \sigma W^{\text{diff}}_{ij} (T_i^4 - T_j^4), \qquad W^{\text{diff}}_{ij} = V_i V_j \frac{4}{3 \beta_{ij}} \frac{-\mathbf{r}_{ij}\cdot\nabla W_{ij}}{r_{ij}^2 + \varepsilon^2} = W^{\text{diff}}_{ji} \ge 0,$$
where $\beta_{ij} = \frac{1}{2}(\beta_i + \beta_j)$ is the **arithmetic mean** of extinction coefficients (which is the exact harmonic mean of $k_{\text{rad}} \propto 1/\beta$, i.e. exact 1D series thermal resistance). With Marshak slip boundary resistance $R_w = \frac{1}{\varepsilon_w} - \frac{1}{2}$ at walls, the 1D parallel-plate P1 analytical flux is
$$\Psi_{\text{P1}}(\tau_L) = \frac{q''}{\sigma(T_1^4 - T_2^4)} = \frac{1}{\frac{1}{\varepsilon_1} + \frac{1}{\varepsilon_2} - 1 + \frac{3}{4}\tau_L}.$$

Crucially, **every radiative interaction** — surface–surface ($\overline{SS}$), surface–gas ($\overline{SG}$), wall-reflected gas–gas ($\overline{GG}^{\text{refl}}$), direct P1/Rosseland fluid–fluid diffusion ($W^{\text{diff}}_{ij}$), and ambient ($\overline{SA}, \overline{GA}$) — has the identical symmetric form $\sigma W_{uv}(T_u^4 - T_v^4)$ and enters `applyCoupledThermalImplicitPcg` via the **Symmetric Max-Tangent Majorant**:
$$G^{\text{rad}}_{uv} = 4 \sigma W_{uv} \max(T_u, T_v)^3 \implies \mathbf{A}_{\text{PCG}} \text{ is strictly SPD and monotonically contractive}.$$

---

## 3. Numerical & Physical Traps Caught and Solved

1. **Trap 1 — `std/math` lacks `expm1` & catastrophic `1 - exp(-tau)` cancellation at optically-thin $\tau \ll 1$:**
   - Nim 2.4.4 `std/math` does not export `expm1`. Meanwhile, naive `1 - exp(-tau)` loses **1.33%** accuracy at $\tau = 10^{-6}$ and **100%** accuracy (underflows to `0.0`) at $\tau = 10^{-8}$ in `float32` (and `1.08e-09` in `float64`).
   - **Fix:** Pure-Nim, zero-FFI `absorptanceSafe[T](tau)` using a 12-term Horner Taylor polynomial in `float64` for $\tau < 0.25$ (truncation error $< 0.25^{13}/13! \approx 2.4 \times 10^{-18} < \epsilon_{\text{f64}}$) and `1.0 - exp(-x)` for $\tau \ge 0.25$. Measured error drops to `0.00e+00` (`f64`) and `1.08e-09` (`f32`) at $\tau = 10^{-8}$ with zero C-header dependencies.
2. **Trap 2 — 1-Zone Lumped Gas Saturation at Optically-Thick $\tau_L \gg 1$:**
   - A single isothermal gas zone ($\overline{s_1 s_2} = A \cdot 2 E_3(\tau_L)$) is exact for a prescribed isothermal gas at all $\tau_L$, and accurate for radiative equilibrium at $\tau_L \lesssim 1$, **but saturates at $\Psi_{\text{1-zone}} \to \varepsilon / 2 = 0.40$** as $\tau_L \to \infty$ (for $\varepsilon_1=\varepsilon_2=0.8$) because one lumped temperature cannot represent the internal temperature gradient $T(x)$.
   - **Fix:** Couple multi-zone / per-particle **P1/Rosseland diffusion** ($W^{\text{diff}}_{ij}$) inside the monolithic SPD PCG; at $\tau_L = 10$, our 20-zone P1 network recovers $\Psi_{\text{P1}} = 0.111111$ to `2.273e-08` (`f64`) / `8.176e-07` (`f32`).
3. **Trap 3 — Asymmetric Gray-Plate Inter-Reflection Bias in Optically-Thin Radiative Equilibrium:**
   - For asymmetric walls ($\varepsilon_1 = 0.9, \varepsilon_2 = 0.3$) in an optically-thin slab ($\tau_L = 10^{-4}$), the reflection-free simplification $T_g^4 = (\varepsilon_1 T_1^4 + \varepsilon_2 T_2^4)/(\varepsilon_1 + \varepsilon_2)$ gives $935.414\text{ K}$, missing the true gray-enclosure equilibrium by `20.1 K` (`2.15%`). Multiple reflections off the shiny cold wall ($\rho_2 = 0.7$) boost the hot wall's weight to $\varepsilon_1(2 - \varepsilon_2)$, giving exact $T_g^4 = \frac{\varepsilon_1(2-\varepsilon_2) T_1^4 + \varepsilon_2(2-\varepsilon_1) T_2^4}{\varepsilon_1(2-\varepsilon_2) + \varepsilon_2(2-\varepsilon_1)} \implies 955.539092\text{ K}$, which our Hottel–Gebhart solver matches to `2.632e-06` (`955.536578 K`).
4. **Trap 4 — Vacuum Limit ($\kappa_a = 0$) Row-Closure Deficit in Sub-Stochastic Projection:**
   - In a closed vacuum enclosure ($\kappa_a = 0$), `rawSSg == 0` and `rawSAmb == 0`; sub-stochastic capping alone left `4.54e-03` QMC closure error on rows with $\sum_j S_{ij} < A_i$.
   - **Fix:** Automatic Sinkhorn–Knopp fallback when `closedEnclosure` and total raw remainder $\le 10^{-30}$, cutting vacuum closure error from `4.54e-03` to `5.32e-14` (`f64`) / `1.49e-08` (`f32`).
5. **Trap 5 — Multi-Scale Gas-vs-Wall Capacitance Stiffness ($C_g / C_w = 10^{-4}$):**
   - Jacobi diagonal preconditioning + Symmetric Max-Tangent Majorant inside the monolithic SPD PCG handles $10^4\times$ capacitance ratios with zero oscillation, `relFirstLaw = 4.109e-16` (`f64`) / `2.996e-08` (`f32`), and `(0, 0)` steady-state allocations.

---

## 4. Empirical Verification Results (`cycle108_participating_media_radiation_proto.nim`)

Compiled and executed on Nim 2.4.4 (`-d:release --passC:-ffp-contract=off` SSE2 and `-d:release --passC:-march=native --passC:-ffp-contract=off` AVX2, under both `--mm:arc` and `--mm:orc`, with `-d:nimAllocStats`, across `float64` and `float32`).

### 4.1 Test A — Parallel Gray Plates ($\varepsilon_1 = \varepsilon_2 = 0.8$, $T_1 = 1000\text{ K}$, $T_2 = 500\text{ K}$)

| $\tau_L = \kappa_a L$ | $2 E_3(\tau_L)$ | $\Psi_{\text{1-zone}}$ | $\Psi_{\text{P1,ana}}$ | $\Psi_{\text{P1,20z}}$ (`f64`) | RelErr `f64` | RelErr `f32` | RowCloseErr `f64` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.0000` | `1.000000` | `0.666667` | `0.666667` | `0.666667` | `0.000e+00` | `0.000e+00` | `1.110e-16` |
| `0.0001` | `0.999800` | `0.666622` | `0.666633` | `0.666633` | `2.927e-09` | `3.242e-07` | `1.110e-16` |
| `0.0100` | `0.980553` | `0.662331` | `0.663350` | `0.663350` | `2.942e-09` | `5.577e-08` | `0.000e+00` |
| `0.1000` | `0.832583` | `0.628395` | `0.634921` | `0.634921` | `3.076e-09` | `3.532e-08` | `1.110e-16` |
| `0.5000` | `0.443209` | `0.530279` | `0.533333` | `0.533333` | `3.718e-09` | `2.339e-07` | `0.000e+00` |
| `1.0000` | `0.219384` | `0.467252` | `0.444444` | `0.444444` | `4.589e-09` | `1.026e-07` | `0.000e+00` |
| `2.0000` | `0.060267` | `0.419056` | `0.333333` | `0.333333` | `6.455e-09` | `2.409e-07` | `0.000e+00` |
| `5.0000` | `0.001756` | `0.400562` | `0.190476` | `0.190476` | `1.243e-08` | `1.228e-08` | `0.000e+00` |
| `10.0000` | `0.000007` | `0.400002` | `0.111111` | `0.111111` | `2.273e-08` | `8.176e-07` | `1.110e-16` |

- **Asymmetric optically-thin radiative equilibrium** ($\varepsilon_1=0.9, \varepsilon_2=0.3, \tau_L=10^{-4}$): $T_g = 955.536578\text{ K}$ (`f64`) / `955.536574 K` (`f32`) vs exact gray inter-reflection $955.539092\text{ K}$ (`relErr = 2.632e-06` f64 / `2.636e-06` f32).

### 4.2 Test B — Beer–Lambert Cancellation (`absorptanceSafe` vs Naive `1 - exp(-tau)`)

| $\tau$ | Exact (`-cExpm1`) | Naive RelErr (`f64`) | Safe RelErr (`f64`) | Naive RelErr (`f32`) | Safe RelErr (`f32`) |
|---:|---:|---:|---:|---:|---:|
| `1.0e-02` | `9.950166e-03` | `5.40e-15` | `0.00e+00` | `5.30e-07` | `6.17e-08` |
| `1.0e-04` | `9.999500e-05` | `1.34e-14` | `1.36e-16` | `2.16e-04` | `1.28e-08` |
| `1.0e-06` | `9.999995e-07` | `1.59e-11` | `0.00e+00` | `1.33e-02` | `4.27e-08` |
| `1.0e-08` | `1.000000e-08` | `1.08e-09` | `0.00e+00` | `1.00e+00` | `1.08e-09` |

### 4.3 Test C — 3D 4D-QMC (Roberts R4) BVH Ray Beer–Lambert Integration (`4096` rays/patch)

| Benchmark | Measured (`float64`) | Measured (`float32`) |
|---|---|---|
| **C1 Cube ($\kappa_a = 0.0$)** | `avgAlpha=0.00000`, `recip=0.00e+00`, `close=5.32e-14` | `avgAlpha=0.00000`, `recip=0.00e+00`, `close=1.49e-08` |
| **C1 Cube ($\kappa_a = 0.1$)** | `avgAlpha=0.06379`, $L_{m,\text{eff}}=0.6591$ ($\to 4V/A=0.6667$), `recip=0.00e+00`, `close=2.22e-16` | `avgAlpha=0.06378`, $L_{m,\text{eff}}=0.6591$, `recip=0.00e+00`, `close=0.00e+00` |
| **C1 Cube ($\kappa_a = 1.0$)** | `avgAlpha=0.44614`, $L_{m,\text{eff}}=0.5909$ ($\approx 3.6V/A=0.6000$), `recip=0.00e+00`, `close=2.22e-16` | `avgAlpha=0.44614`, $L_{m,\text{eff}}=0.5908$, `recip=0.00e+00`, `close=7.45e-09` |
| **C1 Cube ($\kappa_a = 5.0$)** | `avgAlpha=0.84265`, $L_{m,\text{eff}}=0.3699$, `recip=0.00e+00`, `close=2.22e-16` | `avgAlpha=0.84265`, $L_{m,\text{eff}}=0.3699$, `recip=0.00e+00`, `close=2.41e-08` |
| **C2 Concentric Spheres ($R_1=0.5, R_2=1.0, \kappa_a=1$)** | $F_{12}\bar{\tau}=0.54954$, $F_{21}\bar{\tau}=0.13739$, ratio `4.00000`, `recip=0.00e+00`, `close=0.00e+00` | $F_{12}\bar{\tau}=0.54981$, $F_{21}\bar{\tau}=0.13745$, ratio `4.00000`, `recip=0.00e+00`, `close=0.00e+00` |
| **C3 Cube + Reflective Baffle ($\varepsilon=0.1$) + $4^3$ 2-Zone DDA (32,768 rays)** | `teleErr=3.33e-16`, `recip=0.00e+00`, `close=2.22e-16`, `2.95–3.04 Mrays/s`; Bot$\to$Z0=`0.6500`, Z1=`0.0043`; Top$\to$Z0=`0.0618`, Z1=`0.1758` | `teleErr=1.64e-07`, `recip=0.00e+00`, `close=1.30e-08`, `3.04–3.23 Mrays/s`; Bot$\to$Z0=`0.6501`, Z1=`0.0043`; Top$\to$Z0=`0.0618`, Z1=`0.1757` |

### 4.4 Tests D & E — Coupled Monolithic SPD PCG ($C_g / C_w = 10^{-4}$), Allocations & Bitwise Determinism

| Configuration | `AllocStats` (100 steps) | `relFirstLaw` | `minSGen` (J/K) | `avgPic` / `avgPcg` | Step Time | Determinism Hash |
|---|---:|---:|---:|---:|---:|---|
| `f64` ARC Release SSE2 | `(0, 0)` | `4.109e-16` | `4.168e+00` | `14.53` / `84.96` | `12.27 us/step` | `0x10dae9c1a71a7f9e` |
| `f64` ORC Release SSE2 | `(0, 0)` | `4.109e-16` | `4.168e+00` | `14.53` / `84.96` | `12.18 us/step` | `0x10dae9c1a71a7f9e` |
| `f64` ARC Release AVX2 | — | `4.109e-16` | `4.168e+00` | `14.53` / `84.96` | `16.27 us/step` | `0x10dae9c1a71a7f9e` |
| `f32` ARC Release SSE2 | `(0, 0)` | `2.996e-08` | `4.168e+00` | `7.44` / `36.04` | `5.57 us/step` | `0xb5a1a9d292b2a8d0` |
| `f32` ORC Release SSE2 | `(0, 0)` | `2.996e-08` | `4.168e+00` | `7.44` / `36.04` | `5.54 us/step` | `0xb5a1a9d292b2a8d0` |
| `f32` ARC Release AVX2 | — | `2.996e-08` | `4.168e+00` | `7.44` / `36.04` | `5.60 us/step` | `0xb5a1a9d292b2a8d0` |

**Exact bitwise determinism verified:** `ARC SSE2 == ORC SSE2 == ARC AVX2` in both `float64` (`0x10dae9c1a71a7f9e`) and `float32` (`0xb5a1a9d292b2a8d0`), with `(0, 0)` steady-state heap allocations.

---

## 5. Cartograph Registry Audit & Slice 28 Widget Plan

Full audit of `.cartograph/departments/` (10 widgets, woodworking only) and `.cartograph/library/universal/` confirmed **no existing participating-media, Beer–Lambert, Hottel–Gebhart gas-zone, or P1 radiative diffusion widget exists**. Relevant existing widgets inspected:

| Widget ID | Current Version | Slice 28 Role & Planned Upgrade |
|---|---|---|
| `universal-dynamic-bvh3d-nim` | `1.1.0` | Reuse as-is for dynamic radiative patch BVH (`raycastNoAlloc`). |
| `universal-onb3d-nim` | `1.0.0` | Reuse as-is for Duff et al. (2017) cosine-weighted hemisphere sampling. |
| `universal-view-factor3d-nim` | `1.0.0` | **Upgrade to `1.1.0`:** Add pure-Nim `absorptanceSafe`, uniform $\kappa_a$ & 3D Amanatides–Woo DDA heterogeneous voxel grid Beer–Lambert ray attenuation, `projectParticipatingClosure`, and `buildHottelGebhartZeroAlloc` ($\overline{SS}, \overline{SG}, \overline{GG}, \overline{SA}, \overline{GA}$). |
| `universal-rheology3d-nim` | `1.8.0` | **Upgrade to `1.9.0`:** Add `ParticipatingMediaDef[T]` (`pmkNone`, `pmkGrayUniform`, `pmkGrayVoxelDda`, `pmkP1Diffusion`), `absorptanceSafe`, `evalRosselandRadConductivity`, and `HottelZoneScratch`. |
| `universal-pbf-fluid3d-nim` | `1.10.0` | **Upgrade to `1.11.0`:** Add optional per-phase `extinctionBeta: T` / `absorptionKappa: T` for optically-thick P1/Rosseland fluid–fluid radiative diffusion ($W^{\text{diff}}_{ij}$) inside `applyThermalImplicitPcg`. |
| `universal-fluid-coupling3d-nim` | `1.10.0` | **Upgrade to `1.11.0`:** Add fluid-zone / per-particle radiative edge assembly ($\overline{SG}$ volume-weighted distribution + $\overline{GG}^{\text{refl}}$) into `applyCoupledThermalImplicitPcg`. |

---

## 6. Draft Slice 28 API & Numerical Invariant Test Gates (`PMR-1..PMR-6`)

### 6.1 Draft API (`rheology.nim`, `view_factors.nim`, `pbf_solver.nim`, `multiphysics_world.nim`)

- `rheology.nim`:
  - `ParticipatingMediaKind* = enum pmkNone, pmkGrayUniform, pmkGrayVoxelDda, pmkP1Diffusion`
  - `ParticipatingMediaDef*[T: SomeFloat] = object` (`kind`, `absorptionKappa`, `extinctionBeta`, `enableP1FluidDiffusion`)
  - `absorptanceSafe*[T: SomeFloat](tau: T): T`
  - `projectParticipatingClosureZeroAlloc*`, `buildHottelGebhartZeroAlloc*`
- `view_factors.nim`:
  - Extend `DynamicRadiativeEnclosure[T]` with optional `mediaKappa: T` or `voxelGrid: ptr VoxelMediaGrid[T]`, `mZones: int`, and output buffers `outSS`, `outSG`, `outGG`, `outSA`, `outGA` (bit-identical fast path when `mediaKappa == 0` and `voxelGrid == nil`).
- `multiphysics_world.nim`:
  - Map participating fluid zones (or volume-weighted fluid particle subsets) to symmetric radiative edges `(solid <-> fluid)` and `(fluid <-> fluid)` inside `applyCoupledThermalImplicitPcg` using the existing Symmetric Max-Tangent Majorant.

### 6.2 Numerical Invariant Test Gates for Build Slice 28

- **`PMR-1` (Parallel Plates & $E_3(\tau_L)$ / P1 Limit):** Across $\tau_L \in \{0, 10^{-4}, 0.01, 0.1, 0.5, 1, 2, 5, 10\}$, row closure $\le 10^{-14}$ (`f64`) / `1e-6` (`f32`); 20-zone P1 flux matches $\Psi_{\text{P1}}$ within `1e-7` (`f64`) / `1e-5` (`f32`); asymmetric optically-thin $T_g$ matches exact gray inter-reflection formula within `1e-5`.
- **`PMR-2` (`absorptanceSafe` Cancellation Guard):** At $\tau = 10^{-8}$, relative error vs exact $\le 10^{-14}$ (`f64`) / `1e-6` (`f32`).
- **`PMR-3` (3D QMC BVH + Heterogeneous DDA Cube, Spheres & Reflective Baffle):** Telescoping error $\le 10^{-14}$ (`f64`) / `1e-6` (`f32`), reciprocity `0.0`, closure $\le 10^{-12}$ (`f64`) / `1e-6` (`f32`), concentric-sphere ratio $F_{12}\bar{\tau}/(F_{21}\bar{\tau}) = (R_2/R_1)^2$ to `< 1e-4`, and vacuum $\kappa_a = 0$ bit-identical to Slice 27.
- **`PMR-4` (Monolithic SPD PCG Multi-Scale Conservation & Second Law):** At $C_g/C_w = 10^{-4}$ over 100 steps, `relFirstLaw <= 1e-14` (`f64`) / `1e-6` (`f32`) and `minSGen >= 0` on every step.
- **`PMR-5` (Zero Steady-State Allocations):** `(allocCount: 0, deallocCount: 0)` under `-d:nimAllocStats` for both `--mm:arc` and `--mm:orc`.
- **`PMR-6` (Bitwise Determinism):** `S == T1 == T4 == T8 == ARC == ORC == AVX2` identical 64-bit FNV-1a hashes in both `f64` and `f32`.

---

## 7. References

1. M. F. Modest, *Radiative Heat Transfer*, 3rd ed., Academic Press, 2013 (Ch. 10: Plane-Parallel Gray Medium & $E_3(\tau)$; Ch. 14: P1 & Rosseland Diffusion; Ch. 17: Hottel's Zone Method).
2. J. R. Howell, M. P. Mengüç, and R. Siegel, *Thermal Radiation Heat Transfer*, 7th ed., CRC Press, 2020 (Ch. 11: Exchange in Enclosures with Participating Media; Mean Beam Length $L_m \approx 3.6 V/A$).
3. H. C. Hottel and A. F. Sarofim, *Radiative Transfer*, McGraw-Hill, 1967.
4. M. A. Heaslet and R. F. Warming, "Radiative transport and wall temperature slip in an absorbing planar medium," *Int. J. Heat Mass Transfer* **8**(7), 979–994, 1965.
5. J. Amanatides and A. Woo, "A fast voxel traversal algorithm for ray tracing," *Eurographics '87*, 3–10, 1987.
