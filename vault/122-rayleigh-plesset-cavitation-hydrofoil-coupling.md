# Note 122 — Cycle 121 (Slot 1): Pressure-Driven Cavitation (Rayleigh–Plesset / Keller–Miksis / Schnerr–Sauer) & Hydrofoil Fluid–Rigid–Articulated Coupling

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 121 (Slot 1 — Research & Synthesis for Build Slice 31)  
**Target Build Slice:** Build Slice 31 (Cycle 123: Multi-Species NCG Mixture + Pressure-Driven Rayleigh–Plesset Cavitation)

---

## 1. Problem Statement & Motivation

Cycle 120 (Note 121) established multi-species gas–vapor mixtures, analytical-Newton Colburn–Hougen NCG condensation suppression, and Sander (2023) Henry's law dissolved/free gas partitioning ($f_{g,\text{free}}$). In marine hydrofoils, propellers, pumps, and cryogenic turbomachinery, local pressure drops below saturation vapor pressure $P_v(T)$ drive **cavitation**:
1. **Sheet/cloud cavity inception and growth** on low-pressure suction peaks ($-C_p > \sigma_{\text{cav}}$), seeded by Henry's law free-gas microbubbles ($f_{g,\text{free}}$).
2. **Violent bubble collapse and acoustic shock rebound** in pressure-recovery zones, cushioned by polytropic NCG compression $P_{g0}(R_0/R)^{3\gamma}$ and damped by liquid compressibility ($c_l$).
3. **Momentum- and angular-momentum-conserving collapse impulse coupling** onto rigid and articulated (`Articulation[T]`) hydrofoils and flaps.

A critical architectural challenge in Position-Based Fluids (PBF) is that the one-sided density constraint $C_i = \max(0, \rho_i/\rho_0 - 1) = 0$ produces Lagrange multipliers $\lambda_i \le 0$ that resolve **compressive** hydrostatic and impact pressures $P_{\text{pbf},i} = -\lambda_i/(V_0 \Delta t^2) \ge 0$, while clamping suction/tensile zones ($\rho_i \le \rho_0$) identically to zero. This note resolves PBF local pressure reconstruction, bubble ODE integration, continuum Schnerr–Sauer mass transfer, and exact $\Delta t$-invariant collapse impulse coupling.

---

## 2. Cartograph Registry & Library Audit

Audited `.cartograph/departments/` (only `woodworking` present; no physics department) and searched `.cartograph/library/` across all `widget.json` manifests for `cavitat|rayleigh|plesset|schnerr|zwart|hydrofoil|bubble|bernoulli`:
- **Result:** `NO_MATCHES` — no standalone cavitation, Rayleigh–Plesset, Keller–Miksis, or Schnerr–Sauer widgets exist in `.cartograph/library/`.
- **Reuse & Extension Strategy for Build Slice 31:** Extend the three existing `nim-physics` Cartograph widgets rather than creating redundant duplicates:
  - `universal-rheology3d-nim` (v1.11.0 -> v1.12.0): add `CavitationDef[T]`, `BubbleState[T]`, `BubbleStepResult[T]`, `stepBubbleAdaptiveRk4` (Rayleigh–Plesset & Keller–Miksis), and `stepSchnerrSauerLogistic` alongside Note 121's `NcgMixtureDef[T]` and saturation/Henry's law helpers.
  - `universal-pbf-fluid3d-nim` (v1.12.0 -> v1.13.0): add lazy zero-overhead cavitation state (`bubbleR`, `bubbleRDot`, `bubbleR0`, `bubblePGas0`, `cavAcImpulse`), suction-clamped PBF+Bernoulli pressure reconstruction, and per-substep cavitation evolution.
  - `universal-fluid-coupling3d-nim` (v1.13.0 -> v1.14.0): add central, energy-budgeted cavitation collapse impulse distribution onto dynamic rigid and articulated (`Articulation[T]`) boundary samples (following Trap 9 `artLinkImp` pre-flush and canonical ascending-index accumulation).

---

## 3. Physics & Mathematical Formulation

### 3.1 Suction-Clamped PBF + Bernoulli Local Pressure Reconstruction

In `PbfFluidSystem[T]`, the compressive gauge pressure from the PBF density Lagrange multiplier is already computed in `pbf_fluid3d_lib.nim` (line 1465) as:
$$P_{\text{pbf},i} = \max\!\left(0,\; -\frac{\lambda_i}{V_0\,\Delta t_{\text{sub}}^2}\right) \ge 0, \qquad V_0 = \frac{m_i}{\rho_{0,i}}$$
To recover sub-ambient dynamic suction over accelerating hydrofoil surfaces **without double-counting compressive stagnation or hydrostatic pressure**, we combine $P_{\text{pbf},i}$ with the **suction-only Bernoulli branch**:
$$P_i = \max\!\left(P_{\min},\; P_{\text{ref}} + P_{\text{pbf},i} + \beta_{\text{dyn}} \min\!\left(0,\; \frac{1}{2}\rho_l \left(U_{\text{ref}}^2 - |\mathbf{u}_i - \mathbf{u}_{\text{frame}}|^2\right)\right)\right)$$
- **Hydrostatic quiescence** ($U_{\text{ref}} = 0$, $\mathbf{u}_i = \mathbf{0}$): suction term is identically $0$, so $P_i = P_{\text{ref}} + P_{\text{pbf},i} \approx P_{\text{atm}} + \rho_l g h_i$.
- **Stagnation / pressure side** ($|\mathbf{u}_i - \mathbf{u}_{\text{frame}}| \le U_{\text{ref}}$): suction term is clamped to $0$; PBF's own $-\lambda_i/(V_0 \Delta t_{\text{sub}}^2)$ resolves impact and stagnation pressure with **zero double-counting**.
- **Hydrofoil suction peak** ($|\mathbf{u}_i - \mathbf{u}_{\text{frame}}| > U_{\text{ref}}$, where PBF sets $\lambda_i = 0$): $P_i = P_{\text{ref}} - \frac{1}{2}\rho_l (|\mathbf{u}_i - \mathbf{u}_{\text{frame}}|^2 - U_{\text{ref}}^2)$, dropping below $P_v(T_i)$ precisely when $-C_p > \sigma_{\text{cav}} = \frac{P_{\text{ref}} - P_v(T_i)}{\frac{1}{2}\rho_l U_{\text{ref}}^2}$.

### 3.2 Rayleigh–Plesset & Keller–Miksis Bubble Dynamics with NCG Polytropic Cushion

Let $P_B(R, \dot{R}) = P_v(T) + P_{g0}\left(\frac{R_0}{R}\right)^{3\gamma} - \frac{2\sigma}{R} - \frac{4\mu_l \dot{R}}{R}$, where $P_{g0}$ is seeded from Note 121's Henry's law free-gas exsolution $f_{g,\text{free}}$ (and $\gamma = 1.4$ adiabatic diatomic air or $\gamma = 1.0$ isothermal).

1. **Incompressible Rayleigh–Plesset (Plesset 1949; Brennen 1995 Eq. 2.12):**
   $$R \ddot{R} + \frac{3}{2}\dot{R}^2 = \frac{P_B(R, \dot{R}) - P_\infty(t)}{\rho_l}$$
   For pure vapor ($P_{g0} = 0$, $\mu_l = \sigma = 0$), collapse from $R_0$ to $0$ obeys the exact **Rayleigh (1917) collapse time**:
   $$\tau_R = \frac{\Gamma(5/6)\Gamma(1/2)}{\sqrt{6}\,\Gamma(4/3)}\, R_0 \sqrt{\frac{\rho_l}{P_\infty - P_v}} \approx 0.91468139\, R_0 \sqrt{\frac{\rho_l}{P_\infty - P_v}}$$
   For NCG-cushioned inviscid collapse ($P_{g0} > 0$, $\mu_l = \sigma = 0$), the ODE admits an **exact Hamiltonian first integral**:
   $$E_{\text{RP}}(R, \dot{R}) = 2\pi \rho_l R^3 \dot{R}^2 + \frac{4\pi}{3}(P_\infty - P_v) R^3 + \frac{4\pi P_{g0} R_0^{3\gamma}}{3(\gamma - 1)} R^{3(1-\gamma)} = \text{const} \quad (\gamma \ne 1)$$
   whose turning point $E_{\text{RP}}(R_{\min}, 0) = E_{\text{RP}}(R_0, 0)$ yields the exact analytical minimum rebound radius $R_{\min}$ and peak interior pressure $P_{\max} = P_{g0}(R_0/R_{\min})^{3\gamma}$.

2. **Compressible Keller–Miksis (1980) with Liquid Acoustic Radiation Damping:**
   $$\left(1 - \frac{\dot{R}}{c_l}\right) R \ddot{R} + \frac{3}{2}\left(1 - \frac{\dot{R}}{3 c_l}\right)\dot{R}^2 = \frac{1}{\rho_l}\left(1 + \frac{\dot{R}}{c_l}\right)(P_B - P_\infty) + \frac{R}{\rho_l c_l}\frac{dP_B}{dt}$$
   Moving the $-\frac{4\mu_l}{R}\ddot{R}$ term inside $\frac{dP_B}{dt}$ to the LHS gives an explicit, non-singular denominator $(1 - \text{Ma})R + \frac{4\mu_l}{\rho_l c_l}$ (with $\text{Ma} = \text{clamp}(\dot{R}/c_l, -0.85, 0.85)$), reducing identically to Rayleigh–Plesset as $c_l \to \infty$ while physically damping violent rebounds via acoustic radiation.

3. **Adaptive-Substep RK4 in `float64`:**
   Because collapse timescales near $R_{\min}$ drop to $\sim 10^{-7}\text{ s}$ while PBF substeps are $\sim 10^{-4}\text{–}10^{-3}\text{ s}$, `stepBubbleAdaptiveRk4` integrates in `float64` (for both `T = float64` and `T = float32` APIs) using the CFL-controlled internal step:
   $$h = \min\!\left(t_{\text{rem}},\; c_{\text{cfl}} \frac{R}{\max(|\dot{R}|, \sqrt{|P_B - P_\infty|/\rho_l})},\; c_{\text{cfl}}\sqrt{\frac{R}{|\ddot{R}|}}\right)$$
   with hard cap `maxSubsteps = 2048`, zero heap allocations, and deterministic execution.

### 3.3 Exact $\Delta t$-Invariant Acoustic Collapse Impulse Identity

The far-field acoustic pressure radiated by a collapsing/rebounding bubble at standoff distance $r$ is (Brennen 1995 Eq. 3.85):
$$P_{\text{ac}}(r, t) = \frac{\rho_l}{r}\left(2 R \dot{R}^2 + R^2 \ddot{R}\right) = \frac{\rho_l}{r}\frac{d}{dt}\left(R^2 \dot{R}\right)$$
**Key Numerical Discovery:** Naive endpoint sampling $P_{\text{ac}}(t_{n+1})\Delta t$ either misses the microsecond rebound shock spike completely or overshoots by orders of magnitude. Because $2 R \dot{R}^2 + R^2 \ddot{R} \equiv \frac{d}{dt}(R^2 \dot{R})$ is an **exact total time derivative**, integrating positive increments across internal RK4 substeps yields a **telescoping, $\Delta t$-invariant acoustic impulse per unit standoff distance**:
$$\mathcal{I}_{\text{ac}} = \sum_{k} \max\!\left(0,\; \rho_l \left(R_{k+1}^2 \dot{R}_{k+1} - R_k^2 \dot{R}_k\right)\right) \quad [\text{Pa}\cdot\text{m}\cdot\text{s}]$$
At a wall boundary particle $b$ at standoff $r_{\text{eff}} = \max(|\mathbf{x}_b - \mathbf{x}_i|, R_i, r_{\min})$ with effective area $A_{\text{eff}}$, the collapse impulse magnitude is $J_{\text{cav}} = (\mathcal{I}_{\text{ac}} / r_{\text{eff}}) A_{\text{eff}}$.

### 3.4 Exact Logistic Schnerr–Sauer (2001) Mass-Transfer Formulation

Schnerr & Sauer (2001) relate vapor volume fraction $\alpha_v$ to bubble number density $n_0$ and radius $R_b = \left(\frac{\alpha_v}{1-\alpha_v}\frac{3}{4\pi n_0}\right)^{1/3}$, giving volumetric mass transfer $\dot{m}_{\text{SS}} = \frac{\rho_v \rho_l}{\rho_m}\alpha_v(1-\alpha_v)\frac{3}{R_b}\dot{R}_{\text{asymp}}$ with $\dot{R}_{\text{asymp}} = \text{sgn}(P_v - P)\sqrt{\frac{2}{3}\frac{|P_v - P|}{\rho_l}}$.

**Algebraic Cancellation & Trap Avoided:** Substituting $\alpha_v = f_v \rho_m / \rho_v$ and $1 - \alpha_v = (1 - f_v)\rho_m / \rho_l$ into $\frac{Df_v}{Dt} = \dot{m}_{\text{SS}} / \rho_m$ cancels $\rho_v, \rho_l, \rho_m^2$ identically:
$$\frac{Df_v}{Dt} = f_v (1 - f_v)\,\frac{3}{R_b}\,\dot{R}_{\text{asymp}}$$
During prototype testing, a naive semi-implicit update omitting the $(1 - \alpha_v)$ factor in vaporization and the $f_v / \alpha_v$ density ratio slammed $f_v \to 1.0$, where $1 - \alpha_v = 0$ became a **dead absorbing boundary** preventing condensation in pressure-recovery zones. Using the exact logistic propagator (substepped 4$\times$ to track $R_b(\alpha_v)$) with nucleation floor $f_{\text{nuc}} = f_v(\alpha_{\text{nuc}})$ (seeded from Henry's law $\alpha_{\text{nuc}} = \max(\alpha_{\text{nuc,min}}, \alpha_{g,\text{free}})$):
$$f_v^{n+1} = \frac{f_{\text{work}}}{f_{\text{work}} + (1 - f_{\text{work}})\exp(-k h)}, \qquad k = \frac{3}{R_b}\dot{R}_{\text{asymp}}$$
guarantees $f_v \in [0, 1]$ unconditionally for any $\Delta t > 0$, eliminates absorbing-boundary lockup, and reproduces clean hydrofoil sheet-cavity growth and trailing-edge collapse.

### 3.5 Momentum- & Angular-Momentum-Conserving Hydrofoil Coupling (Rigid & Articulated)

For each cavitating fluid particle $i$ with positive acoustic impulse $\mathcal{I}_{\text{ac},i} > 0$ near dynamic boundary particle $b$ (rigid body or `Articulation[T]` link $(a, l)$):
1. **Central Impulse Line of Action:** Define $\hat{\mathbf{d}}_{ib} = (\mathbf{x}_b - \mathbf{x}_i)/|\mathbf{x}_b - \mathbf{x}_i|$ and $\mathbf{J}_{ib} = J_{\text{cav}} \hat{\mathbf{d}}_{ib}$.
2. **Energy-Budget Clamping:** Clamp $J_{\text{cav}}$ so the kinetic energy injected into the fluid–solid pair never exceeds the available bubble collapse work $E_{\text{cav,avail}} = \frac{4\pi}{3}\max(0, P_i - P_v)(R_{\text{prev}}^3 - R_{\min}^3)$ (or a conservative fraction $\eta_{\text{ac}} \le 1$).
3. **Equal-and-Opposite Application:**
   - Fluid particle $i$: $\mathbf{v}_i \leftarrow \mathbf{v}_i - \mathbf{J}_{ib} / m_i$.
   - Rigid body $B$: $\mathbf{v}_B \leftarrow \mathbf{v}_B + \mathbf{J}_{ib} / M_B$, $\boldsymbol{\omega}_B \leftarrow \boldsymbol{\omega}_B + \mathbf{I}_B^{-1}((\mathbf{x}_b - \mathbf{x}_{\text{com},B}) \times \mathbf{J}_{ib})$.
   - Articulated hydrofoil/flap link $(a, l)$: pre-flush pending `c.artLinkImp[a]` (Trap 9), accumulate `worldPointWrenchInLink(xW, x_b, +J_ib)` in canonical ascending `(i, b)` order, and flush via `arts[a].applyImpulseFullTree(l, impL)`.
4. **Exact Conservation:** Because $\mathbf{J}_{ib} \parallel (\mathbf{x}_b - \mathbf{x}_i)$, the internal couple $(\mathbf{x}_b - \mathbf{x}_i) \times \mathbf{J}_{ib} \equiv \mathbf{0}$, conserving **both total linear momentum $\mathbf{P}_{\text{tot}}$ and total angular momentum $\mathbf{L}_{\text{tot}}$ to machine precision**.

---

## 4. Empirical Nim 2.4.4 Verification Prototype Results

Executed in Nim 2.4.4 (`-d:release --mm:arc`) across both `float64` and `float32`:

### 4.1 Pure Rayleigh Collapse Time & Conservative RP Hamiltonian Energy
- **Pure Rayleigh Collapse** ($R_0 = 1\text{ mm}$, $P_\infty = 101325\text{ Pa}$, $P_v = 2338\text{ Pa}$, $\rho_l = 998.2\text{ kg/m}^3$):
  - Exact $\tau_R = 91.8522\ \mu\text{s}$; Numerical = $91.9000\ \mu\text{s}$ (`relErr = 5.204e-04` in both `float64` and `float32`, bounded by the $0.1\ \mu\text{s}$ outer polling chunk).
- **Conservative NCG-Cushioned Rebound** ($P_{g0} = 2000\text{ Pa}$, $\gamma = 1.4$, $\mu_l = \sigma = 0$, $250\ \mu\text{s} > 1$ full collapse+rebound):
  - Exact $R_{\min} = 79.769\ \mu\text{m}$; Numerical $R_{\min} = 79.769\ \mu\text{m}$ (`relErr = 1.722e-06` f64 / `2.237e-06` f32).
  - Max Hamiltonian energy drift `maxRelDE = 1.542e-07` (`float64`) / `7.503e-07` (`float32`).

### 4.2 Keller–Miksis Acoustic Radiation Damping & $\Delta t$-Invariant Collapse Impulse ($T = 200\ \mu\text{s}$)
Water ($c_l = 1482\text{ m/s}$, $\mu_l = 1.002\times 10^{-3}\text{ Pa}\cdot\text{s}$, $\sigma = 0.0728\text{ N/m}$, $R_0 = 1\text{ mm}$, $P_{g0} = 2000\text{ Pa}$):

| Outer $\Delta t$ (ms) | $\mathcal{I}_{\text{ac}}$ ($\text{Pa}\cdot\text{m}\cdot\text{s}$, f64) | $\mathcal{I}_{\text{ac}}$ (f32) | $R_{\min}$ ($\mu\text{m}$) | $P_{\max}$ (MPa) | $R_{\text{end}}$ ($\mu\text{m}$) | Internal Substeps |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.200` | `9.594499e-03` | `9.594500e-03` | `92.38` | `44.21` | `855.0` | `150` |
| `0.050` | `9.593950e-03` | `9.593951e-03` | `92.39` | `44.19` | `855.0` | `151` |
| `0.010` | `9.592623e-03` | `9.592624e-03` | `92.39` | `44.20` | `855.0` | `160` |
| `0.002` | `9.593493e-03` | `9.593495e-03` | `92.39` | `44.21` | `855.0` | `197` |

Across a **100$\times$ outer $\Delta t$ sweep**, the telescoping acoustic collapse impulse varies by **$< 0.02\%$** and matches between `float64` and `float32` to 6 significant digits; acoustic radiation damps the first rebound peak from $1000\ \mu\text{m}$ to $855.0\ \mu\text{m}$.

### 4.3 NCG Polytropic Cushioning Sweep ($R_0 = 1\text{ mm}$, $P_\infty = 1\text{ atm}$, Keller–Miksis)
| $P_{g0}$ (Pa) | $R_{\min}$ ($\mu\text{m}$) | Peak Interior $P_{\max}$ (MPa) | $\mathcal{I}_{\text{ac}}$ ($\text{Pa}\cdot\text{m}\cdot\text{s}$) |
| :---: | :---: | :---: | :---: |
| `500` | `40.15` | `365.954` | `8.2822e-03` |
| `2000` | `92.38` | `44.211` | `9.5945e-03` |
| `10000` | `274.50` | `2.283` | `9.4288e-03` |
| `40000` | `632.75` | `0.276` | `6.0549e-03` |

Increasing dissolved/free NCG pressure from $500\text{ Pa}$ to $40\text{ kPa}$ cushions collapse by **$1325\times$** in peak interior pressure ($366\text{ MPa} \to 0.276\text{ MPa}$).

### 4.4 Logistic Schnerr–Sauer Hydrofoil Streamline ($c = 0.1\text{ m}$, $U_\infty = 20\text{ m/s}$, $C_{p,\min} = -1.2$)
| $\sigma_{\text{cav}}$ | Regime | Max $\alpha_v$ | Peak Station $s/c$ | Max $f_v$ | Trailing-Edge $\alpha_v$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1.5` | Non-cavitating ($\sigma > -C_{p,\min}$) | `0.0000` | — | `0.000e+00` | `0.0000` |
| `1.0` | Incipient/Partial sheet cavity | `0.9998` | `0.34` | `7.478e-02` | `0.0000` |
| `0.6` | Developed sheet cavity | `1.0000` | `0.40` | `9.580e-01` | `0.0000` |
| `0.3` | Supercavitating sheet | `1.0000` | `0.44` | `9.996e-01` | `0.0000` |

### 4.5 Central Collapse Impulse Momentum & Angular Momentum Conservation
- `float64`: $|\Delta \mathbf{P}_{\text{tot}}| = 5.551\times 10^{-17}$, $|\Delta \mathbf{L}_{\text{tot}}| = 5.291\times 10^{-19}$.
- `float32`: $|\Delta \mathbf{P}_{\text{tot}}| = 2.983\times 10^{-08}$, $|\Delta \mathbf{L}_{\text{tot}}| = 6.985\times 10^{-10}$.

---

## 5. Next Steps (Cycle 122, Slot 2 — Build Slice 31 Pre-Flight Spec Freeze)

1. Unify Note 121 (NCG mixtures, saturation curves, analytical-Newton Colburn–Hougen, Henry's law, M-matrix species diffusion PCG) and Note 122 (suction-clamped PBF pressure, Keller–Miksis/Rayleigh–Plesset adaptive RK4, logistic Schnerr–Sauer, central energy-budgeted hydrofoil collapse impulse coupling) into frozen Build Slice 31 APIs.
2. Run a live end-to-end pre-flight prototype against `src/nim_physics` verifying zero steady-state allocations `(0, 0)` in ARC/ORC, bitwise-exact `S==T1==T4==T8==ARC==ORC==SSE2==AVX2` determinism, and all Slice 31 numerical gates (`NCG-1..4`, `CAV-1..5`, `REG-1`, `ALLOC-1`, `DET-1`).

---

## References
1. Rayleigh, Lord (1917). On the pressure developed in a liquid during the collapse of a spherical cavity. *Philosophical Magazine*, 34(200), 94–98.
2. Plesset, M. S. (1949). The dynamics of cavitation bubbles. *ASME Journal of Applied Mechanics*, 16, 277–282.
3. Keller, J. B., & Miksis, M. (1980). Bubble oscillations of large amplitude. *Journal of the Acoustical Society of America*, 68(2), 628–633.
4. Brennen, C. E. (1995). *Cavitation and Bubble Dynamics*. Oxford University Press (Chapter 2 & Chapter 3).
5. Schnerr, G. H., & Sauer, J. (2001). Physical and numerical modeling of unsteady cavitation dynamics. *Proc. 4th International Conference on Multiphase Flow (ICMF-2001)*, New Orleans, LA.
6. Zwart, P. J., Gerber, A. G., & Belamri, T. (2004). A two-phase flow model for predicting cavitation dynamics. *Proc. 5th International Conference on Multiphase Flow (ICMF-2004)*, Yokohama, Japan.
