# 114 — Vapor-Plume Buoyancy, Drift-Flux Drag, Subcooled Bulk Condensation & Slice 28 Optical Coupling (Cycle 113, Slot 1)

**Status:** Research & Live Prototype Complete (Build Slice 29 Research Part B)  
**Prototype:** `vault/prototypes/cycle113_vapor_plume_condensation_optical_proto.nim`  
**Companion Note:** `113-conjugate-boiling-and-nukiyama-pcg.md` (Slice 29 Part A: 3-phase enthalpy & Nukiyama SPD PCG)  
**Next:** Cycle 114 (Slot 2) — Build Slice 29 Pre-Flight Spec Freeze & Combined Live Prototype

---

## 1. Cartograph Audit

Checked `.cartograph/departments/` (`woodworking` only — no physics department) and searched `.cartograph/library/` (`widget.json` across all 32 `universal` widgets) for `boil|vapor|bubble|plume|drift|condens|buoyan|nukiyama|two-phase|multiphase|harmathy|void`.
- **No standalone vapor-plume / drift-flux / bubble-condensation / void-fraction optical widget exists.**
- **Matching Cartograph upgrade targets for Build Slice 29 (Slot 3):**
  1. `universal-rheology3d-nim` (**v1.9.0 -> v1.10.0**): add Part A 3-phase enthalpy + Nukiyama boiling AND Part B `VaporBuoyancyKind`, `VaporPlumeDef[T]`, `VaporOpticalDef[T]`, `evalVoidFraction`, `evalMixtureDensity`, `evalVaporBuoyancyAccel`, `evalHarmathyTerminalVel`, `evalSchillerNaumannCd`, `evalSchillerNaumannTerminalVel`, `evalCompositeBubbleTerminalVel`, `evalSchillerNaumannDragRate`, `evalCompositeDragRate`, `evalRanzMarshallH`, `evalInterfacialAreaDensity`, `evalVaporOpticalKappa`, `evalVaporOpticalBetaR`, and `evalFluxLimitedP1Conductance`.
  2. `universal-pbf-fluid3d-nim` (**v1.11.0 -> v1.12.0**): integrate opt-in vapor-plume buoyancy + semi-implicit drift-flux drag, symmetric Ranz–Marshall bulk condensation edges in monolithic thermal PCG, and per-particle flux-limited P1 `beta_R(alpha_v)`.
  3. `universal-fluid-coupling3d-nim` (**v1.11.0 -> v1.12.0**): integrate Positive-Majorant Nukiyama wall boiling edges and void-fraction-weighted optical voxel rasterization (`populateVoxelMediaGridFromVaporPbf`) with `kappaDirtyEps` dirty-threshold gating.

---

## 2. Physics Formulation & Key Traps Solved

### 2.1 PBF-Stable Void-Fraction Vapor Buoyancy (`alpha_v(f_v)`)
Directly scaling PBF particle rest density $\rho_0(f_v) = \rho_m(\alpha_v)$ across water's 1 atm density ratio ($\rho_l / \rho_v = 958.4 / 0.5977 = 1603.5$) triggers an instantaneous density constraint jump $C = \rho_l / \rho_v - 1 = 1602.48$, exploding the PBF solver and invalidating the fixed smoothing radius $h$.

Instead, keep the liquid-carrier PBF rest density $\rho_0 = \rho_l$ fixed and map thermodynamic vapor mass quality $f_v \in [0, 1]$ (from `evalEnthalpyState3`) to volumetric void fraction $\alpha_v \in [0, 1]$ via the slip-ratio drift-flux relation (Zuber & Findlay 1965; Zivi 1964; Ishii 1977):
$$\alpha_v(f_v; S) = \frac{f_v}{f_v + (1 - f_v) S \frac{\rho_v}{\rho_l}}, \qquad S \ge 1$$
where $S = 1$ is homogeneous equilibrium and $S = (\rho_l / \rho_v)^{1/3} \approx 11.70$ is the Zivi minimum-entropy-production slip ratio. Even $f_v = 10^{-3}$ (0.1% mass quality) produces $\alpha_v = 0.616135$ at $S = 1$ ($0.120596$ at Zivi slip).

Two unconditionally PBF-stable upward buoyancy modes are provided:
- **`vbkMixtureBoussinesq` (default):** $\mathbf{a}_b = -\alpha_v \frac{\rho_l - \rho_v}{\rho_l} \mathbf{g}$, strictly bounded by $|\mathbf{a}_b| \le (1 - \rho_v/\rho_l) g = 0.9994\,g$.
- **`vbkVirtualMass`:** $\mathbf{a}_b = -\frac{\alpha_v (\rho_l - \rho_v)}{\rho_m(\alpha_v) + C_{\text{vm}} \rho_l} \mathbf{g}$ (Auton 1987; Drew & Passman 1999). With spherical added mass $C_{\text{vm}} = 0.5$, $|\mathbf{a}_b|$ smoothly approaches the physical isolated-bubble acceleration limit $1.9963\,g$ instead of an unphysical $1602\,g$.

### 2.2 Harmathy / Schiller–Naumann Terminal Rise Velocity & Semi-Implicit Drag
- **Harmathy (1960) churn-turbulent distorted-bubble cap:**
  $$v_{\infty,\text{Harmathy}} = C_H \left(\frac{\sigma g (\rho_l - \rho_v)}{\rho_l^2}\right)^{1/4}, \qquad C_H = 1.53$$
  For saturated water at 1 atm ($\sigma = 0.0589\text{ N/m}$), $v_{\infty,\text{Harmathy}} = 0.239708\text{ m/s}$ (the classic $\sim 24\text{ cm/s}$ rise speed).
- **Schiller–Naumann (1933) spherical bubble/droplet drag:**
  $$C_D(Re) = \begin{cases} \frac{24}{Re}(1 + 0.15\,Re^{0.687}), & Re \le 1000 \\ 0.44, & Re > 1000 \end{cases}$$
  Terminal velocity $v_{\infty,\text{SN}}$ solves $C_D(Re_\infty) Re_\infty^2 = \frac{4}{3} Ar$ via Newton–Raphson.
- **Composite min-of-regimes with Richardson–Zaki / Ishii–Zuber (1979) swarm hindrance:**
  $$v_{\text{term}}(\alpha_v) = \min(v_{\infty,\text{SN}}, v_{\infty,\text{Harmathy}}) (1 - \alpha_v)^n$$
  and composite drag rate $\gamma_d = \max(\gamma_{\text{SN}}, |\mathbf{a}_b| |\mathbf{v}_{\text{rel}}| / v_{\text{term}}^2)$.
- **Trap 1 (Explicit Drag Blowup on Fine Bubbles):** For $d_b = 0.2\text{ mm}$ at $\Delta t = 0.01\text{ s}$, explicit Euler drag diverges (`explicitBlewUp = true`). Semi-implicit integration $\mathbf{v}^{n+1} = (\mathbf{v}^n + \Delta t\,\mathbf{a}_b) / (1 + \Delta t\,\gamma_d)$ is unconditionally stable and hits exact $v_{\infty,\text{SN}} = 0.03271392\text{ m/s}$ to `2.121e-16` (`f64`) / `1.139e-07` (`f32`). Pairwise antisymmetric impulse exchange preserves linear momentum to `4.337e-16` (`f64`) / `7.761e-08` (`f32`).

### 2.3 Subcooled Bulk Condensation in Monolithic SPD Thermal PCG
Rising vapor parcels ($f_v > 0$, $T_i \ge T_{\text{sat}}$) entering subcooled liquid ($T_j < T_{\text{sat}}$) couple through symmetric non-negative interfacial conductance (Ranz & Marshall 1952):
$$Nu_c = 2 + 0.6\,Re_b^{1/2} Pr_l^{1/3}, \qquad h_c = \frac{k_l}{d_b} Nu_c, \qquad a_i(\alpha_v) = \frac{6\,\alpha_v(1 - \alpha_v)}{d_b}$$
$$G_{ij}^{\text{cond}} = h_c\,a_i(\bar{\alpha}_{ij})\,V_{ij} \ge 0$$
- **Symmetry & SPD:** Because $G_{ij}^{\text{cond}} = G_{ji}^{\text{cond}} \ge 0$, condensation plugs directly into the monolithic SPD thermal PCG alongside Cleary–Monaghan conduction and P1 radiation, guaranteeing strict SPD-ness, exact First-Law enthalpy conservation, and monotone vapor collapse ($f_v$ non-increasing in subcooled contact).
- **Analytical verification:** Conduction-limited collapse ($Nu = 2$) of a $R_0 = 2\text{ mm}$ steam bubble at $\Delta T_{\text{sub}} = 20\text{ K}$ matches $R(t)/R_0 = \sqrt{1 - t/t_c}$ ($t_c = \rho_v L_v R_0^2 / (2 k_l \Delta T_{\text{sub}}) = 0.19868\text{ s}$) to `1.300e-04`.

### 2.4 Vapor-Fraction Optical Attenuation & Optically-Thin P1 Flux Limiter
- **Volume-fraction mixture absorption + bubbly interfacial scattering:**
  $$\kappa_a(\alpha_v) = (1 - \alpha_v)\kappa_{a,l} + \alpha_v \kappa_{a,v}, \qquad \beta_R(\alpha_v) = \max\!\big(\kappa_a(\alpha_v) + 4\,\sigma_{s,0}\,\alpha_v(1 - \alpha_v),\; \beta_{R,\min}\big)$$
- **Trap 2 (Optically-Thin P1 Rosseland Divergence):** When steam ($\kappa_{a,v} = 0.5\text{ m}^{-1}$) replaces opaque liquid water ($\kappa_{a,l} = 200\text{ m}^{-1}$), naive Rosseland diffusion $k_{\text{rad}} = 16\sigma T^3 / (3\beta_R)$ predicts $q_{\text{naive}} = 7560.50\text{ W}$ across a $2\text{ cm}$ gap ($600\text{ K} \to 400\text{ K}$), violating the Stefan–Boltzmann blackbody free-streaming bound ($q_{\text{BB}} = 58.9719\text{ W}$) by **`128.21x`**!
- **Cure (Symmetric Blackbody Flux-Limited P1 Conductance):**
  $$G_{ij}^{\text{P1,lim}} = \min\!\big(G_{ij}^{\text{P1}},\; \sigma (T_i + T_j)(T_i^2 + T_j^2) A_{ij}\big)$$
  Strictly symmetric and non-negative (SPD-safe), strictly respects $q_{\text{lim}} \le q_{\text{BB}}$ (`1.0000x q_BB`), and is bit-identical to standard Rosseland diffusion in optically thick liquid ($\beta_R = 500\text{ m}^{-1}$: `g_lim == g_naive = true`).
- **Voxel Media Rasterization & Dirty Gating:** Accumulating per-voxel $\bar{\alpha}_c$ in preallocated scratch buffers (`0` steady-state allocs) and gating BVH/DDA media rebuilds on $\max_c |\kappa_c - \kappa_c^{\text{prev}}| > \kappa_{\text{dirty}}$ cut rebuilds to `22/60` (`f64`) / `23/60` (`f32`) steps (**62–63% cache hit rate**) while column Beer–Lambert transmittance increased **$50.2\times$** as the vapor plume displaced opaque liquid.

---

## 3. Empirical Prototype Measurements (`cycle113_vapor_plume_condensation_optical_proto.nim`)

Verified across **`float64` & `float32`**, **`--mm:arc` & `--mm:orc`**, **SSE2 & `-march=native` (AVX2)** with `-ffp-contract=off`, and **`-d:nimAllocStats`**:

| Test / Metric | `float64` | `float32` | Gate / Reference |
|---|---|---|---|
| `alpha_v(1e-3)` ($S=1$ / Zivi $S=11.70$) | `0.616135` / `0.120596` | `0.616135` / `0.120596` | Exact drift-flux |
| Naive PBF rest-density jump $C$ | `1602.48` (explosion) | `1602.48` (explosion) | Cured by `vbkMixtureBoussinesq` (`0.9994 g`) / `vbkVirtualMass` (`1.9963 g`) |
| Harmathy $v_\infty$ (1 atm water) | `0.239708 m/s` | `0.239708 m/s` | Classic `~0.24 m/s` |
| Stiff drag ($d_b=0.2\text{ mm}, \Delta t=0.01\text{ s}$) | Explicit blows up; semi-imp `relErr=2.121e-16` | Explicit blows up; semi-imp `relErr=1.139e-07` | Exact analytical $v_{\infty,\text{SN}}$ |
| Pairwise drift-drag momentum conservation | `4.337e-16` | `7.761e-08` | Exact $\sum m_i \Delta v_i = 0$ |
| 3A Analytical bubble collapse ($R_0=2\text{ mm}, t_c=0.19868\text{ s}$) | `max |R-R_ex|/R0 = 1.300e-04` | `max |R-R_ex|/R0 = 1.300e-04` | Exact $\sqrt{1 - t/t_c}$ |
| 3B Bubbly collapse ($f_{v,0}=0.002$) First-Law / $T_{\text{eq}}$ | `3.380e-16` / `356.6619 K` (ex `356.6619 K`) | `4.196e-07` / `356.6619 K` (ex `356.6620 K`) | Monotone $f_v \to 0$ |
| 3B Two-phase eq ($f_{v,0}=0.050$) First-Law / $T_{\text{eq}}$ | `0.000e+00` / `373.153 K` | `0.000e+00` / `373.153 K` | Monotone residual $f_v > 0$ |
| 4 Optically-thin P1 trap vs flux limiter | `128.21x q_BB` -> `1.0000x q_BB` | `128.21x q_BB` -> `1.0000x q_BB` | Thick limit `g_lim == g_naive` |
| 5 End-to-end 60-step boiling column First-Law | `2.020e-16` | `3.642e-07` | Closed-system exact |
| 5 Steady-state heap allocs (ARC & ORC) | `(0, 0)` | `(0, 0)` | Zero-alloc hot path |
| 5 Cross-ISA/MM hash (`ARC+SSE2 == ORC+SSE2 == ARC+AVX2`) | `0x802217E5D306BDA6` | `0xB60BCD19A0FE3D80` | Bitwise identical |

---

## 4. Proposed Slice 29 Part B Test Gates (for Cycle 114 Pre-Flight Freeze)

- **`VPL-1` (Void Fraction & Buoyancy Bounds):** Monotonicity of $\alpha_v(f_v; S)$, steep $f_v=10^{-3}$ check, `vbkMixtureBoussinesq` ($\le g$) and `vbkVirtualMass` ($\le 2g$) bounds, zero PBF density blowup.
- **`VPL-2` (Harmathy / Schiller–Naumann Terminal Velocity & Stiff Drag):** Exact Harmathy ($0.2397\text{ m/s}$) and composite $d_b$ sweep, unconditional stability of semi-implicit drag on $d_b=0.2\text{ mm}$ at $\Delta t=0.01\text{ s}$, and pairwise linear momentum conservation.
- **`CND-1` (Analytical Bubble Collapse & Finite-Bath SPD Condensation):** $R(t)/R_0 = \sqrt{1-t/t_c}$ accuracy, monotone $f_v$ decay, exact finite-bath equilibrium in both full-collapse and two-phase regimes, and First-Law conservation inside monolithic SPD PCG.
- **`OPT-1` (Vapor Optical Attenuation & Flux-Limited P1):** Convex $\kappa_a(\alpha_v)$, blackbody bound compliance ($q_{\text{lim}} \le q_{\text{BB}}$) in optically thin steam, bit-identical Rosseland limit in optically thick liquid, and `kappaDirtyEps` voxel media refresh gating.
- **`REG-1 / ALLOC-1 / DET-1`:** Zero-overhead bit-identical Slice 28 regression when boiling/plume disabled, `(0, 0)` steady-state allocations under ARC & ORC, and bitwise `S==T1==T4==T8==ARC==ORC==AVX2` hashes.

---

## 5. References

1. Harmathy, T. Z. (1960). *Velocity of large drops and bubbles in media of infinite or restricted extent*. AIChE J., 6(2), 281–288.
2. Schiller, L., & Naumann, A. (1933). *Über die grundlegenden Berechnungen bei der Schwerkraftaufbereitung*. Z. Ver. Dtsch. Ing., 77, 318–320.
3. Zuber, N., & Findlay, J. A. (1965). *Average volumetric concentration in two-phase flow systems*. J. Heat Transfer, 87(4), 453–468.
4. Zivi, S. M. (1964). *Estimation of steady-state steam void-fraction by means of the principle of minimum entropy production*. J. Heat Transfer, 86(2), 247–251.
5. Ishii, M., & Zuber, N. (1979). *Drag coefficient and relative velocity in bubbly, droplet or particulate flows*. AIChE J., 25(5), 843–855.
6. Auton, T. R. (1987). *The lift force on a spherical body in a rotational flow* (and virtual mass $C_{\text{vm}}=1/2$). J. Fluid Mech., 183, 199–218.
7. Ranz, W. E., & Marshall, W. R. (1952). *Evaporation from drops*. Chem. Eng. Prog., 48(3–4), 141–146, 173–180.
8. Levermore, C. D., & Pomraning, G. C. (1981). *A flux-limited diffusion theory*. Astrophys. J., 248, 321–334.
